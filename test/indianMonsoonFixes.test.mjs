import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { sigmaInterfaces, R_DRY } from '../js/dynamics/sigmaCore.module.js';
import { MOIST_DEFAULTS, LATENT_HEAT, FUSION_HEAT, SUBCLOUD_LAYERS, saturationHumidity } from '../js/physics/moist.module.js';
import { createPrognosticAerosol } from '../js/physics/prognosticAerosol.module.js';
import { createLandSurface, soilColumn as buildSoilColumn } from '../js/physics/land.module.js';
import { createGeography, syntheticTopography, readTopography } from '../js/geography.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { withIceRecords } from '../js/snapshots.module.js';
import { PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import {
  physicsConstants, physicsFunctions, physicsKernel, physicsSurfaceKernel, radiationKernel, PHYSICS_KERNELS,
  pcapeConvergencePlume, unmixedTestParcelPlume, downdraftLfsPlume, cloudIcePlume,
  plumeRetype, shallowPlumeRetype, midLevelPlume, landCanopyKernels,
  deepStoreRain, virtualDensityKernels, relativeWindKernels,
} from '../js/gpu/physics.gpu.js';
import { prognosticAerosolKernels } from '../js/gpu/prognosticAerosol.gpu.js';
import { longwaveTableFor } from '../js/physics/longwave.module.js';
import { nearestLayer, STABILITY_SIGMA } from '../js/physics/radiation.module.js';

const N = 16;
const grid = new Grid(N);
const mesh = buildMesh(grid);
const C = mesh.nCells;
const levels = sigmaInterfaces('bl34');
const flatLand = createGeography(mesh, syntheticTopography(90, 180, () => 100), { landBridges: {}, seaStraits: {} });
const geo16 = readTopography('etopo1');

const JORDAN = [
  [1015, 26.3, 18.9], [1000, 25.4, 18.4], [950, 22.2, 16.6], [900, 19.6, 14.4], [850, 17.3, 12.4],
  [800, 14.8, 10.5], [750, 12.0, 8.8], [700, 8.9, 7.4], [650, 5.6, 6.0], [600, 1.8, 4.7],
  [550, -2.3, 3.6], [500, -6.9, 2.6], [450, -11.9, 1.8], [400, -17.3, 1.2], [350, -24.4, 0.66],
  [300, -32.4, 0.35], [250, -42.1, 0.14], [200, -54.0, 0.04], [175, -60.2, 0.02], [150, -67.2, 0.01],
  [125, -73.0, 0.005], [100, -73.3, 0.003], [70, -69, 0.003], [50, -62, 0.003], [30, -55, 0.003],
  [10, -45, 0.003], [1, -20, 0.003],
];

function jordan(p) {
  if (p >= 100 * JORDAN[0][0]) return { T: 273.15 + JORDAN[0][1], q: 1e-3 * JORDAN[0][2] };
  const x = Math.log(p);
  for (let n = 0; n < JORDAN.length - 1; n++) {
    const [p0, t0, q0] = JORDAN[n], [p1, t1, q1] = JORDAN[n + 1];
    if ((p <= 100 * p0 && p >= 100 * p1) || n === JORDAN.length - 2) {
      const f = Math.max(0, (x - Math.log(100 * p0)) / (Math.log(100 * p1) - Math.log(100 * p0)));
      return { T: 273.15 + t0 + f * (t1 - t0), q: 1e-3 * (q0 + f * (q1 - q0)) };
    }
  }
  return null;
}

function placeColumn(model, i, surfacePressure, profile) {
  const { K, C: nC, sigmaMid, exnerLayer, geopotential, g } = model.core.diagnostics;
  const [pi, theta, , , q, qc] = model.state;
  pi[i] = surfacePressure;
  for (let k = 0; k < K; k++) { theta[k * nC + i] = 300; q[k * nC + i] = 0; qc[k * nC + i] = 0; }
  for (let pass = 0; pass < 4; pass++) {
    model.core.diagnoseColumn(i, pi, theta, q, qc);
    for (let k = K - 1; k >= 0; k--) {
      const idx = k * nC + i, p = pi[i] * sigmaMid[k], z = geopotential[idx] / g;
      const air = profile(z, p);
      theta[idx] = air.T / exnerLayer[idx];
      q[idx] = air.q;
      qc[idx] = air.qc ?? 0;
    }
  }
  model.core.diagnoseColumn(i, pi, theta, q, qc);
}

function columnBudget(model, i) {
  const { K, C: nC, dSigma, g, cp, exnerLayer } = model.core.diagnostics;
  const [pi, theta, , , q, qc] = model.state;
  let enthalpy = 0, water = 0;
  for (let k = 0; k < K; k++) {
    const idx = k * nC + i, mass = pi[i] * dSigma[k] / g;
    enthalpy += (cp * theta[idx] * exnerLayer[idx] + LATENT_HEAT * q[idx]) * mass;
    water += (q[idx] + qc[idx]) * mass;
  }
  return { enthalpy, water };
}

function setSubcloudWarming(model, i, rateKPerDay, dt) {
  const { K, C: nC, exnerLayer } = model.core.diagnostics;
  const [, theta, , , q, qc] = model.state;
  const KL = Math.min(SUBCLOUD_LAYERS, K);
  for (let k = K - KL; k < K; k++) {
    const idx = k * nC + i;
    const T = theta[idx] * exnerLayer[idx];
    const Tv = T * (1 + 0.608 * Math.max(0, q[idx]) - Math.max(0, qc[idx]));
    model.moist.subcloudVirtual[(k - K + KL) * nC + i] = Tv - (rateKPerDay / 86400) * dt;
  }
}

test('defaults, option validation, default-off CPU bit-identity, snapshot preservation, and WGSL byte-identity', () => {
  assert.equal(MOIST_DEFAULTS.pcapeConvergence, false);
  assert.equal(MOIST_DEFAULTS.testParcelSubcloud, 'mixed');
  assert.equal(PHYSICS_DEFAULTS.pcapeConvergence, false);
  assert.equal(PHYSICS_DEFAULTS.testParcelSubcloud, 'mixed');
  assert.equal(PHYSICS_DEFAULTS.aridAerosolFix, false);
  assert.equal(PHYSICS_DEFAULTS.grassResistance, null);

  assert.throws(() => createModel(grid, { ocean: false, moist: { pcapeConvergence: 'yes' } }), /pcapeConvergence/);
  assert.throws(() => createModel(grid, { ocean: false, moist: { pcapeConvergence: 1 } }), /pcapeConvergence/);
  assert.throws(() => createModel(grid, { ocean: false, moist: { testParcelSubcloud: 'partial' } }), /testParcelSubcloud/);
  assert.throws(() => createModel(grid, { ocean: false, moist: { testParcelSubcloud: true } }), /testParcelSubcloud/);
  assert.throws(() => createModel(grid, { ocean: false, radiation: { aridAerosolFix: 'yes' } }), /aridAerosolFix/);
  assert.throws(() => createModel(grid, { ocean: false, radiation: { aerosol: 'flat', aridAerosolFix: true } }), /aridAerosolFix needs aerosol 'prognostic'/);
  assert.throws(() => createModel(grid, { ocean: false, radiation: { aerosol: 'mac', aridAerosolFix: true } }), /aridAerosolFix needs aerosol 'prognostic'/);
  assert.throws(() => createLandSurface(mesh, flatLand, { grassResistance: 0 }), /grassResistance/);
  assert.throws(() => createLandSurface(mesh, flatLand, { grassResistance: -45 }), /grassResistance/);
  assert.throws(() => createLandSurface(mesh, flatLand, { grassResistance: NaN }), /grassResistance/);
  assert.throws(() => createLandSurface(mesh, flatLand, { grassResistance: '45' }), /grassResistance/);

  const sigmaMid = Float64Array.from({ length: levels.length - 1 }, (_, k) => 0.5 * (levels[k] + levels[k + 1]));
  const physBase = {
    ...PHYSICS_DEFAULTS,
    R: R_DRY,
    kTop: 10,
    stratusLayer: nearestLayer(sigmaMid, PHYSICS_DEFAULTS.stratusSigma),
    stabilityLayer: nearestLayer(sigmaMid, STABILITY_SIGMA),
    longwaveTable: longwaveTableFor(levels, PHYSICS_DEFAULTS.longwaveLines),
    deepCapacity: 300,
    landed: true,
  };
  const physOff = {
    ...physBase,
    pcapeConvergence: false,
    testParcelSubcloud: 'mixed',
    aridAerosolFix: false,
    grassResistance: null,
  };

  assert.throws(() => physicsConstants({ ...physBase, pcapeConvergence: 1 }), /pcapeConvergence/);
  assert.throws(() => physicsConstants({ ...physBase, testParcelSubcloud: 'none' }), /testParcelSubcloud/);
  assert.throws(() => physicsConstants({ ...physBase, aridAerosolFix: 1 }), /aridAerosolFix/);
  assert.throws(() => physicsConstants({ ...physBase, aerosol: 'flat', aridAerosolFix: true }), /aridAerosolFix needs aerosol 'prognostic'/);
  assert.throws(() => physicsConstants({ ...physBase, grassResistance: 0 }), /grassResistance/);
  assert.throws(() => physicsConstants({ ...physBase, grassResistance: -10 }), /grassResistance/);

  assert.equal(physicsConstants(physOff), physicsConstants(physBase));
  assert.equal(physicsFunctions(physOff), physicsFunctions(physBase));
  assert.equal(physicsKernel(false, true, true, false, true), physicsKernel(false, true, true, false, true));
  assert.equal(physicsSurfaceKernel(false, false, null, false, true, physOff), physicsSurfaceKernel(false, false, null, false, true, physBase));
  assert.deepEqual(prognosticAerosolKernels(physOff), prognosticAerosolKernels(physBase));

  const runDefault = (extra = {}) => {
    const m = createModel(new Grid(N), { ocean: false, topography: geo16, levels, ...extra });
    const init = initializeState(m, {});
    for (let a = 0; a < init.length; a++) m.state[a].set(init[a]);
    m.land.initialize();
    for (let s = 0; s < 3; s++) m.step(1350);
    return m;
  };
  const a = runDefault({ land: { start: 'neutral' } });
  const b = runDefault({
    moist: { pcapeConvergence: false, testParcelSubcloud: 'mixed' },
    radiation: { aridAerosolFix: false },
    land: { start: 'neutral', grassResistance: null },
  });
  for (let s = 0; s < a.state.length; s++) assert.deepEqual(a.state[s], b.state[s], `state[${s}] bit-identity`);
  assert.deepEqual(a.land.serialize(), b.land.serialize(), 'land bit-identity');
  assert.deepEqual(a.aerosol.dust, b.aerosol.dust, 'dust bit-identity');
  assert.deepEqual(a.aerosol.smoke, b.aerosol.smoke, 'smoke bit-identity');
  assert.deepEqual(a.aerosol.fields, b.aerosol.fields, 'aerosol fields bit-identity');

  const restored = withIceRecords({}, { given: { land: { forestResistance: 200, grassResistance: 45, canopyInterception: true } } });
  assert.equal(restored.land.grassResistance, 45);
  assert.equal(restored.land.forestResistance, 200);
});

test('WGSL patchers match anchors cleanly across combinations and add zero private K-arrays', () => {
  const countKArrays = (code) => (code.match(/array<f32,\s*K>/g) || []).length;
  const basePlume = PHYSICS_KERNELS.adjustPlume;
  const withPcape = pcapeConvergencePlume(basePlume);
  const withUnmixed = unmixedTestParcelPlume(basePlume);
  const withBoth = unmixedTestParcelPlume(pcapeConvergencePlume(basePlume));
  assert.notEqual(withPcape, basePlume);
  assert.notEqual(withUnmixed, basePlume);
  assert.equal(countKArrays(withPcape), countKArrays(basePlume));
  assert.equal(countKArrays(withUnmixed), countKArrays(basePlume));
  assert.equal(countKArrays(withBoth), countKArrays(basePlume));
  assert.ok(withPcape.includes('D[D_PSD + k * C + i]') && withPcape.includes('pcapeQadv'));
  assert.ok(withUnmixed.includes('if (tbase > 0.0)'));

  let stacked = plumeRetype(basePlume);
  stacked = shallowPlumeRetype(stacked);
  stacked = midLevelPlume(stacked, true);
  stacked = cloudIcePlume(stacked, true);
  stacked = downdraftLfsPlume(stacked);
  stacked = pcapeConvergencePlume(stacked);
  stacked = unmixedTestParcelPlume(stacked);
  assert.ok(stacked.includes('pcapeQadv') && stacked.includes('if (tbase > 0.0)'));

  const layered = buildSoilColumn('layers');
  for (const grassResistance of [null, 45]) {
    for (const forestResistance of [null, 200]) {
      if (grassResistance === null && forestResistance === null) continue;
      const phys = {
        ...PHYSICS_DEFAULTS,
        deepCapacity: 300,
        forestResistance,
        grassResistance,
        canopyInterception: false,
        soilColumn: layered,
        virtualDensity: true,
        surfaceExchange: 'roughness',
        exchangeOptions: { seaIceTiles: 'two' },
      };
      const bodies = {
        radiation: radiationKernel(false, false, true, false, true),
        physics: physicsKernel(true, true, true, false, true),
        physicsSurface: physicsSurfaceKernel(false, true, layered, true, true, phys),
        adjustRain: deepStoreRain(PHYSICS_KERNELS.adjustRain),
        pblDiagnose: PHYSICS_KERNELS.pblDiagnose,
        mixMomentum: PHYSICS_KERNELS.mixMomentum,
      };
      Object.assign(bodies, relativeWindKernels(bodies));
      Object.assign(bodies, virtualDensityKernels(bodies));
      Object.assign(bodies, landCanopyKernels(bodies, phys));
      assert.ok(bodies.physics.includes('fn landWetness('));
      if (grassResistance !== null) assert.ok(bodies.physics.includes('45.0 * aero / fT'));
      else assert.ok(bodies.physics.includes('RSTOM * aero / fT'));
    }
  }

  const aerOff = prognosticAerosolKernels({ ...PHYSICS_DEFAULTS, aridAerosolFix: false });
  const aerOn = prognosticAerosolKernels({ ...PHYSICS_DEFAULTS, aridAerosolFix: true });
  assert.equal(aerOn.aerosolAdvect, aerOff.aerosolAdvect);
  assert.notEqual(aerOn.aerosolColumn, aerOff.aerosolColumn);
  assert.ok(aerOn.aerosolColumn.includes('4.50000000') && aerOn.aerosolColumn.includes('0.15 * understory'));
});

test('pcapeConvergence and testParcelSubcloud boost hot high-Bowen ascending land convection while staying bit-identical over warm ocean', () => {
  const dt = 900;
  const landTopo = syntheticTopography(90, 180, () => 100);
  const hotLandProfile = (z, p) => {
    const air = jordan(p);
    if (p > 86000) {
      const T = 307.5 * Math.pow(p / 100000, 0.2857);
      const q = 0.0195;
      return { T, q: Math.min(q, saturationHumidity(T, p)) };
    }
    return { T: air.T, q: Math.min(air.q, saturationHumidity(air.T, p)) };
  };

  const runLand = (moistOpts, psdMid = -0.15, warmingKPerDay = 1.1) => {
    const m = createModel(new Grid(N), { ocean: false, topography: landTopo, levels, moist: moistOpts });
    const { K, C: nC, geopotential, g, levels: lv } = m.core.diagnostics;
    placeColumn(m, 0, 100000, hotLandProfile);
    m.boundaryLayer.depth[0] = geopotential[(K - 1) * nC] / g + 1400;
    m.boundaryLayer.buoyancyFlux[0] = 0.004;
    m.radiation.sensibleHeat[0] = 120;
    m.radiation.evaporation[0] = 4e-5;
    m.radiation.mlmGate[0] = 0;
    for (let k = 1; k < K; k++) m.core.diagnostics.piSigmaDot[k * nC] = psdMid * 4 * lv[k] * (1 - lv[k]);
    setSubcloudWarming(m, 0, warmingKPerDay, dt);
    const before = columnBudget(m, 0);
    m.moist.adjust(m.state, 0, 1, dt);
    const after = columnBudget(m, 0);
    return {
      rain: m.moist.convectivePrecipitation[0],
      deep: { ...m.moist.deep },
      waterErr: Math.abs((after.water - before.water) + m.moist.rain[0]),
      enthalpyErr: Math.abs((after.enthalpy - before.enthalpy) - FUSION_HEAT * m.moist.convectiveSnow[0]) / before.enthalpy,
    };
  };

  const landOff = runLand({ pcapeConvergence: false, testParcelSubcloud: 'mixed' });
  const landUnmixed = runLand({ pcapeConvergence: false, testParcelSubcloud: 'unmixed' });
  const landPcape = runLand({ pcapeConvergence: true, testParcelSubcloud: 'mixed' });
  const landBoth = runLand({ pcapeConvergence: true, testParcelSubcloud: 'unmixed' });
  const landSubside = runLand({ pcapeConvergence: true, testParcelSubcloud: 'unmixed' }, 0.15);
  const landZeroPsd = runLand({ pcapeConvergence: true, testParcelSubcloud: 'unmixed' }, 0.0);

  assert.ok(landBoth.deep.deep, 'combined fix triggers deep convection');
  assert.ok(landBoth.rain > 3 * landOff.rain, `expected >3x convective rain boost on hot ascending land: off=${landOff.rain}, both=${landBoth.rain}`);
  assert.ok(landBoth.deep.baseFlux > 3 * landOff.deep.baseFlux, `baseFlux off=${landOff.deep.baseFlux}, both=${landBoth.deep.baseFlux}`);
  assert.ok(landPcape.deep.pcapeBoundary < landOff.deep.pcapeBoundary || (!landOff.deep.deep && landPcape.deep.deep));
  assert.ok(landUnmixed.deep.parcelDeep, 'unmixed test parcel reaches deep cloud depth');
  assert.equal(landSubside.deep.pcapeBoundary, landZeroPsd.deep.pcapeBoundary, 'subsidence gives zero pcapeQadv relief');
  assert.ok(landBoth.deep.pcapeBoundary < landZeroPsd.deep.pcapeBoundary, 'ascent relieves pcapeBoundary');
  assert.ok(landBoth.waterErr < 1e-10, `water conservation ${landBoth.waterErr}`);
  assert.ok(landBoth.enthalpyErr < 1e-6, `enthalpy conservation ${landBoth.enthalpyErr}`);

  const highLclProfile = (z, p) => {
    const air = jordan(p);
    if (p > 94000) {
      const T = 307.0 * Math.pow(p / 100000, 0.2857);
      return { T, q: Math.min(0.0145, saturationHumidity(T, p)) };
    }
    if (p > 78000) {
      const T = 307.8 * Math.pow(p / 100000, 0.2857);
      return { T, q: Math.min(0.005, saturationHumidity(T, p)) };
    }
    const T = air.T + 1.5 * Math.exp(-Math.pow((p - 75000) / 8000, 2));
    return { T, q: Math.min(0.95 * air.q, saturationHumidity(T, p)) };
  };
  const testParcelCase = (testParcelSubcloud) => {
    const m = createModel(new Grid(N), { ocean: false, topography: landTopo, levels, moist: { testParcelSubcloud } });
    const { K, C: nC, geopotential, g } = m.core.diagnostics;
    placeColumn(m, 0, 100000, highLclProfile);
    m.boundaryLayer.depth[0] = geopotential[(K - 1) * nC] / g + 2000;
    m.boundaryLayer.buoyancyFlux[0] = 0.004;
    m.radiation.sensibleHeat[0] = 120;
    m.radiation.evaporation[0] = 2e-5;
    m.radiation.mlmGate[0] = 0;
    m.moist.adjust(m.state, 0, 1, dt);
    return { parcelDeep: m.moist.deep.parcelDeep, deep: m.moist.deep.deep, baseFlux: m.moist.deep.baseFlux };
  };
  const mixedHighLcl = testParcelCase('mixed');
  const unmixedHighLcl = testParcelCase('unmixed');
  assert.equal(mixedHighLcl.parcelDeep, false, 'mixed subcloud entrainment kills test parcel on high-LCL hot profile');
  assert.equal(unmixedHighLcl.parcelDeep, true, 'unmixed subcloud test parcel survives to deep LFC');
  assert.equal(mixedHighLcl.deep, false);
  assert.equal(unmixedHighLcl.deep, true);
  assert.ok(unmixedHighLcl.baseFlux > 0);

  const runOcean = (moistOpts) => {
    const m = createModel(new Grid(N), { ocean: false, levels, moist: moistOpts });
    const { K, C: nC, geopotential, g, levels: lv } = m.core.diagnostics;
    placeColumn(m, 0, 101500, (z, p) => jordan(p));
    m.boundaryLayer.depth[0] = geopotential[(K - 1) * nC] / g + 700;
    m.boundaryLayer.buoyancyFlux[0] = 0.001;
    m.radiation.sensibleHeat[0] = 15;
    m.radiation.evaporation[0] = 5e-5;
    m.radiation.mlmGate[0] = 0;
    for (let k = 1; k < K; k++) m.core.diagnostics.piSigmaDot[k * nC] = -0.15 * 4 * lv[k] * (1 - lv[k]);
    m.moist.adjust(m.state, 0, 1, dt);
    return { rain: m.moist.convectivePrecipitation[0], deep: { ...m.moist.deep }, theta: Float64Array.from(m.state[1]), q: Float64Array.from(m.state[4]) };
  };
  const oceanOff = runOcean({ pcapeConvergence: false, testParcelSubcloud: 'mixed' });
  const oceanOn = runOcean({ pcapeConvergence: true, testParcelSubcloud: 'unmixed' });
  assert.equal(oceanOff.deep.deep, true);
  assert.equal(oceanOn.rain, oceanOff.rain, 'warm ocean convective rain bit-identical');
  assert.equal(oceanOn.deep.baseFlux, oceanOff.deep.baseFlux, 'warm ocean baseFlux bit-identical');
  assert.deepEqual(oceanOn.theta, oceanOff.theta, 'warm ocean theta bit-identical');
  assert.deepEqual(oceanOn.q, oceanOff.q, 'warm ocean q bit-identical');
});

test('aridAerosolFix suppresses dry cropland smoke and dust while preserving barren windy desert dust', () => {
  const m = createModel(new Grid(N), { ocean: false, topography: syntheticTopography(90, 180, () => 100), levels });
  const init = initializeState(m, {});
  for (let a = 0; a < init.length; a++) m.state[a].set(init[a]);
  m.state[2].fill(0);
  m.core.diagnostics.piSigmaDot.fill(0);
  m.state[3].fill(310);
  m.core.diagnose(m.state[0], m.state[1], m.state[4], m.state[5]);

  const soilCap = 300;
  const veg = new Float64Array(C);
  const canopy = new Float64Array(C);
  const soil = new Float64Array(C);
  const surf = new Float64Array(C);
  const snow = new Float64Array(C);
  const soilCarbon = new Float64Array(C);
  const wind = new Float64Array(C);

  veg[0] = 0.4; canopy[0] = 0.1; soil[0] = 0.05 * soilCap; wind[0] = 4.0;
  veg[1] = 0.4; canopy[1] = 0.1; soil[1] = 0.05 * soilCap; wind[1] = 6.0;
  veg[2] = 0.0; canopy[2] = 0.0; soil[2] = 0.02 * soilCap; wind[2] = 9.0;

  const landEnv = { vegetation: veg, canopy, soil, surface: surf, snow, soilCarbon, capacity: () => soilCap };
  const env = { landMask: m.geography.land, iceSheet: null, lakeCell: null, land: landEnv, seaIce: null, wind, boundaryLayer: null, rain: null };

  const aerOff = createPrognosticAerosol(m.mesh, m.core, { aridAerosolFix: false });
  const aerOn = createPrognosticAerosol(m.mesh, m.core, { aridAerosolFix: true });
  const dt = 3600;
  aerOff.step(m.state, dt, env);
  aerOn.step(m.state, dt, env);

  const bot = (m.core.K - 1) * C;
  assert.ok(aerOff.dust[bot + 0] > 0, 'default emits dust on cropland at 4 m/s');
  assert.equal(aerOn.dust[bot + 0], 0, 'aridAerosolFix eliminates cropland dust below 4.5 m/s');
  assert.ok(aerOn.smoke[bot + 0] < 0.20 * aerOff.smoke[bot + 0], `expected >80% smoke reduction on dry cropland: off=${aerOff.smoke[bot + 0]}, on=${aerOn.smoke[bot + 0]}`);
  assert.ok(aerOn.dust[bot + 1] < 0.55 * aerOff.dust[bot + 1], `expected strong dust reduction on vegetated cropland at 6 m/s: off=${aerOff.dust[bot + 1]}, on=${aerOn.dust[bot + 1]}`);
  assert.ok(aerOn.dust[bot + 2] > 0.9 * aerOff.dust[bot + 2], `expected strong desert dust preserved at 9 m/s: off=${aerOff.dust[bot + 2]}, on=${aerOn.dust[bot + 2]}`);
  assert.equal(aerOn.smoke[bot + 2], 0, 'barren desert emits zero smoke');
});

test('grassResistance increases evapotranspiration over grass cells while leaving forested and bare cells unchanged', () => {
  const mkLand = (opts = {}) => {
    const land = createLandSurface(mesh, flatLand, { start: 'neutral', ...opts });
    land.initialize();
    land.soil.fill(240);
    land.surface.fill(10);
    land.snow.fill(0);
    if (land.deepWater) land.deepWater.fill(200);
    land.vegetation[0] = 0.8; land.canopy[0] = 0.0;
    land.vegetation[1] = 0.8; land.canopy[1] = 0.8;
    land.vegetation[2] = 0.0; land.canopy[2] = 0.0;
    land.vegetation[3] = 0.8; land.canopy[3] = 0.4;
    return land;
  };

  const base = mkLand({ grassResistance: null });
  const grassLow = mkLand({ grassResistance: 45 });
  const both = mkLand({ forestResistance: 200, grassResistance: 45 });

  const aero = 0.015, T = 303;
  assert.ok(grassLow.wetness(0, aero, T) > base.wetness(0, aero, T) * 1.1, 'grass cell wetness increases with grassResistance 45');
  assert.ok(Math.abs(grassLow.wetness(1, aero, T) - base.wetness(1, aero, T)) < 1e-12, 'forested cell unchanged by grassResistance');
  assert.equal(grassLow.wetness(2, aero, T), base.wetness(2, aero, T), 'bare cell bit-identical');
  assert.ok(grassLow.wetness(3, aero, T) > base.wetness(3, aero, T), 'mixed cell wetness increases');
  assert.ok(both.wetness(3, aero, T) < grassLow.wetness(3, aero, T), 'forestResistance reduces tree share in mixed cell');

  const stepModel = (landOpts) => {
    const m = createModel(new Grid(N), { ocean: false, topography: syntheticTopography(90, 180, () => 100), levels, land: { start: 'neutral', ...landOpts } });
    const init = initializeState(m, {});
    for (let a = 0; a < init.length; a++) m.state[a].set(init[a]);
    m.state[3].fill(305);
    m.land.initialize();
    m.land.soil.fill(240);
    m.land.surface.fill(10);
    m.land.snow.fill(0);
    if (m.land.deepWater) m.land.deepWater.fill(200);
    m.land.vegetation[0] = 0.8; m.land.canopy[0] = 0.0;
    m.land.vegetation[1] = 0.8; m.land.canopy[1] = 0.8;
    m.land.vegetation[2] = 0.0; m.land.canopy[2] = 0.0;
    m.step(900);
    return Float64Array.from(m.radiation.evaporation);
  };
  const evapBase = stepModel({ grassResistance: null });
  const evapGrass = stepModel({ grassResistance: 45 });
  assert.ok(evapGrass[0] > evapBase[0] * 1.05, `grass evap should rise: base=${evapBase[0]}, grass45=${evapGrass[0]}`);
  assert.ok(Math.abs(evapGrass[1] - evapBase[1]) <= 1e-12 * Math.max(1, Math.abs(evapBase[1])), `forest evap unchanged: ${evapGrass[1]} vs ${evapBase[1]}`);
  assert.equal(evapGrass[2], evapBase[2], 'bare evap bit-identical');
});
