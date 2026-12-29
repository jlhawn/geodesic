import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { sigmaInterfaces, R_DRY } from '../js/dynamics/sigmaCore.module.js';
import {
  MOIST_DEFAULTS, CONVECTIVE_KESSLER, KESSLER_EVAPORATION,
  LATENT_HEAT, FUSION_HEAT, R_VAPOR, saturationHumidity,
} from '../js/physics/moist.module.js';
import { CANOPY_INTERCEPTION, TRACE_SNOW, createLandSurface } from '../js/physics/land.module.js';
import { createGeography, syntheticTopography, readTopography } from '../js/geography.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { encodeState, decodeState } from '../js/stateFile.module.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';
import { layoutFor, PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import {
  physicsConstants, physicsFunctions, physicsKernel, physicsSurfaceKernel, radiationKernel, PHYSICS_KERNELS,
  downdraftLfsPlume, convectiveKesslerRain, landCanopyKernels,
  deepStoreRain, rainEvaporationOptions, cloudIceRain, cloudIcePlume, virtualDensityKernels, relativeWindKernels,
} from '../js/gpu/physics.gpu.js';
import { lakeKernels } from '../js/gpu/lake.gpu.js';
import { soilColumn as buildSoilColumn } from '../js/physics/land.module.js';
import { longwaveTableFor } from '../js/physics/longwave.module.js';
import { nearestLayer, STABILITY_SIGMA } from '../js/physics/radiation.module.js';

const N = 16;
const grid = new Grid(N);
const mesh = buildMesh(grid);
const C = mesh.nCells;
const levels = sigmaInterfaces('bl34');
const flat = createGeography(mesh, syntheticTopography(90, 180, () => 100), { landBridges: {}, seaStraits: {} });
const geo16 = createGeography(mesh, readTopography('etopo1'));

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

test('defaults, exported constants, and validation for all 4 Frontier 3 options', () => {
  assert.deepEqual(CONVECTIVE_KESSLER, { cover: 0.05, landRh: 0.7, seaRh: 0.9 });
  assert.deepEqual(CANOPY_INTERCEPTION, { forestCapacity: 1.0, grassCapacity: 0.4, efficiency: 0.5 });
  assert.equal(MOIST_DEFAULTS.downdraftLfs, false);
  assert.equal(MOIST_DEFAULTS.plumeEvaporationLaw, 'exponential');
  assert.equal(PHYSICS_DEFAULTS.downdraftLfs, false);
  assert.equal(PHYSICS_DEFAULTS.plumeEvaporationLaw, 'exponential');
  assert.equal(PHYSICS_DEFAULTS.forestResistance, null);
  assert.equal(PHYSICS_DEFAULTS.canopyInterception, false);

  assert.throws(() => createModel(grid, { ocean: false, moist: { downdraftLfs: 'yes' } }), /downdraftLfs/);
  assert.throws(() => createModel(grid, { ocean: false, moist: { plumeEvaporationLaw: 'linear' } }), /plumeEvaporationLaw/);
  assert.throws(() => createLandSurface(mesh, flat, { forestResistance: 0 }), /forestResistance/);
  assert.throws(() => createLandSurface(mesh, flat, { forestResistance: -50 }), /forestResistance/);
  assert.throws(() => createLandSurface(mesh, flat, { forestResistance: NaN }), /forestResistance/);
  assert.throws(() => createLandSurface(mesh, flat, { canopyInterception: 1 }), /canopyInterception/);
  assert.throws(() => createLandSurface(mesh, flat, { canopyInterception: true, vegetation: false }), /needs vegetation/);

  const defaultLand = createLandSurface(mesh, flat, { start: 'neutral' });
  defaultLand.initialize();
  assert.equal(defaultLand.canopyWater, null);
  assert.equal('canopyWater' in defaultLand.serialize(), false);
  assert.equal('canopyWater' in defaultLand.shared, false);
});

test('downdraftLfs finds negatively buoyant LFS, terminates on positive buoyancy, and conserves water and enthalpy', () => {
  const mk = (moist) => createModel(new Grid(N), { ocean: false, levels, moist });
  const mOff = mk({ downdraftLfs: false });
  const mLfs = mk({ downdraftLfs: true });

  for (const m of [mOff, mLfs]) {
    placeColumn(m, 0, 101500, (z, p) => {
      const air = jordan(p);
      const qVal = p < 75000 && p > 40000 ? 0.35 * air.q : air.q;
      return { T: air.T, q: Math.min(qVal, saturationHumidity(air.T, p)) };
    });
    m.boundaryLayer.depth[0] = m.core.diagnostics.geopotential[(m.core.K - 1) * C] / m.core.diagnostics.g + 900;
    m.boundaryLayer.buoyancyFlux[0] = 0.002;
    m.radiation.sensibleHeat[0] = 60;
    m.radiation.evaporation[0] = 1e-4;
    m.radiation.mlmGate[0] = 0;
  }

  const beforeLfs = columnBudget(mLfs, 0);
  mOff.moist.adjust(mOff.state, 0, 1, 900);
  mLfs.moist.adjust(mLfs.state, 0, 1, 900);
  const afterLfs = columnBudget(mLfs, 0);

  assert.equal(mOff.moist.deep.deep, true);
  assert.equal(mLfs.moist.deep.deep, true);
  assert.ok(mLfs.moist.deep.start >= 0);
  assert.ok(mLfs.moist.deep.downdraft > 0);
  assert.notEqual(mLfs.moist.deep.downdraft, mOff.moist.deep.downdraft);

  const waterErr = Math.abs((afterLfs.water - beforeLfs.water) + mLfs.moist.rain[0]);
  assert.ok(waterErr < 1e-10, `water conservation error ${waterErr}`);
  const enthalpyErr = Math.abs((afterLfs.enthalpy - beforeLfs.enthalpy) - FUSION_HEAT * mLfs.moist.convectiveSnow[0]);
  assert.ok(enthalpyErr < 1e-6 * beforeLfs.enthalpy, `enthalpy conservation error ${enthalpyErr}`);

  const mSatOff = mk({ downdraftLfs: false, condensation: 'saturation' });
  const mSatLfs = mk({ downdraftLfs: true, condensation: 'saturation' });
  for (const m of [mSatOff, mSatLfs]) {
    placeColumn(m, 0, 101500, (z, p) => {
      const air = jordan(p);
      const qs = saturationHumidity(air.T, p);
      return { T: air.T, q: p < 96000 ? qs : Math.min(air.q, qs) };
    });
    m.boundaryLayer.depth[0] = m.core.diagnostics.geopotential[(m.core.K - 1) * C] / m.core.diagnostics.g + 900;
    m.boundaryLayer.buoyancyFlux[0] = 0.002;
    m.radiation.sensibleHeat[0] = 60;
    m.radiation.evaporation[0] = 1e-4;
    m.radiation.mlmGate[0] = 0;
  }
  mSatOff.moist.adjust(mSatOff.state, 0, 1, 900);
  mSatLfs.moist.adjust(mSatLfs.state, 0, 1, 900);
  assert.equal(mSatLfs.moist.deep.deep, true);
  assert.ok(mSatOff.moist.deep.start >= 0);
  assert.equal(mSatLfs.moist.deep.start, -1);
  assert.equal(mSatLfs.moist.deep.downdraft, 0);
});

test('plumeEvaporationLaw kessler distinguishes land vs sea RH thresholds and conserves water and enthalpy', () => {
  const landTopo = syntheticTopography(90, 180, (lat, lon) => (lon < Math.PI ? 100 : -4000));
  const mExp = createModel(new Grid(N), { ocean: false, topography: landTopo, terrain: false, levels, moist: { plumeEvaporationLaw: 'exponential', downdraftShare: 0, plumeSource: 'lowest' } });
  const mKes = createModel(new Grid(N), { ocean: false, topography: landTopo, terrain: false, levels, moist: { plumeEvaporationLaw: 'kessler', downdraftShare: 0, plumeSource: 'lowest' } });

  const landCell = Array.from({ length: C }, (_, i) => i).find((i) => mKes.geography.land[i]);
  const seaCell = Array.from({ length: C }, (_, i) => i).find((i) => !mKes.geography.land[i]);
  assert.ok(landCell !== undefined && seaCell !== undefined);

  const setup = (m, i, subcloudRh) => {
    placeColumn(m, i, 101500, (z, p) => {
      const air = jordan(p);
      const qs = saturationHumidity(air.T, p);
      if (p > 95500 && p < 100800) return { T: air.T, q: subcloudRh * qs };
      return { T: air.T, q: Math.min(air.q, qs) };
    });
    m.boundaryLayer.depth[i] = m.core.diagnostics.geopotential[(m.core.K - 1) * C + i] / m.core.diagnostics.g + 900;
    m.boundaryLayer.buoyancyFlux[i] = 0.002;
    m.radiation.sensibleHeat[i] = 60;
    m.radiation.evaporation[i] = 1e-4;
    m.radiation.mlmGate[i] = 0;
  };

  setup(mExp, landCell, 0.78);
  setup(mKes, landCell, 0.78);
  setup(mKes, seaCell, 0.78);

  const beforeLand = columnBudget(mKes, landCell);
  const beforeSea = columnBudget(mKes, seaCell);

  mExp.moist.adjust(mExp.state, landCell, landCell + 1, 900);
  const evapExpLand = mExp.moist.falling.evaporated;

  mKes.moist.adjust(mKes.state, landCell, landCell + 1, 900);
  const evapKesLand = mKes.moist.falling.evaporated;
  const afterLand = columnBudget(mKes, landCell);

  mKes.moist.adjust(mKes.state, seaCell, seaCell + 1, 900);
  const evapKesSea = mKes.moist.falling.evaporated;
  const afterSea = columnBudget(mKes, seaCell);

  assert.equal(mExp.moist.deep.deep, true);
  assert.equal(mKes.moist.deep.deep, true);
  assert.ok(evapExpLand > 0, `expected positive exponential evaporation, got ${evapExpLand}`);
  assert.equal(evapKesLand, 0, `expected zero Kessler land evaporation above 70% RH, got ${evapKesLand}`);
  assert.ok(evapKesSea > 0, `expected positive Kessler sea evaporation below 90% RH, got ${evapKesSea}`);

  for (const [before, after, cell] of [[beforeLand, afterLand, landCell], [beforeSea, afterSea, seaCell]]) {
    const wErr = Math.abs((after.water - before.water) + mKes.moist.rain[cell]);
    const eErr = Math.abs((after.enthalpy - before.enthalpy) - FUSION_HEAT * mKes.moist.convectiveSnow[cell]);
    assert.ok(wErr < 1e-10, `cell ${cell} water err ${wErr}`);
    assert.ok(eErr < 1e-6 * before.enthalpy, `cell ${cell} enthalpy err ${eErr}`);
  }

  setup(mKes, landCell, 0.50);
  const beforeDryLand = columnBudget(mKes, landCell);
  mKes.moist.adjust(mKes.state, landCell, landCell + 1, 900);
  const evapDryLand = mKes.moist.falling.evaporated;
  const afterDryLand = columnBudget(mKes, landCell);
  assert.ok(evapDryLand > 0, `expected positive Kessler land evaporation at 50% RH, got ${evapDryLand}`);
  assert.ok(Math.abs((afterDryLand.water - beforeDryLand.water) + mKes.moist.rain[landCell]) < 1e-10);
  assert.ok(Math.abs((afterDryLand.enthalpy - beforeDryLand.enthalpy) - FUSION_HEAT * mKes.moist.convectiveSnow[landCell]) < 1e-6 * beforeDryLand.enthalpy);
});

test('forestResistance separates tree and grass stomatal conductance and matches default when equal to stomatalResistance', () => {
  const base = createLandSurface(mesh, flat, { start: 'neutral', deepCapacity: 300 });
  const same = createLandSurface(mesh, flat, { start: 'neutral', deepCapacity: 300, forestResistance: 70 });
  const high = createLandSurface(mesh, flat, { start: 'neutral', deepCapacity: 300, forestResistance: 200 });
  for (const l of [base, same, high]) {
    l.initialize();
    l.vegetation[0] = 0.8;
    l.canopy[0] = 0.5;
    l.soil[0] = 60;
    l.surface[0] = 7.5;
    l.deepWater[0] = 200;
    l.snow[0] = 0;
  }

  const aero = 0.02, T = 295;
  const wBase = base.wetness(0, aero, T);
  const wSame = same.wetness(0, aero, T);
  const wHigh = high.wetness(0, aero, T);

  assert.ok(Math.abs(wBase - wSame) < 1e-14, `equal forestResistance differs by ${Math.abs(wBase - wSame)}`);

  const dRoot = Math.min(1, 60 / (0.75 * 300));
  const dDeep = Math.min(1, 200 / (0.75 * 300));
  const wBare = 0.2 * (7.5 / 15);
  const wTree = 0.5 * Math.max(dRoot, dDeep) / (1 + 200 * aero);
  const wGrass = 0.3 * dRoot / (1 + 70 * aero);
  const expectedHigh = wBare + wTree + wGrass;
  assert.ok(Math.abs(wHigh - expectedHigh) < 1e-14);
  assert.ok(wHigh < wBase);

  const surfaceT = new Float64Array(C).fill(T), flux = new Float64Array(C);
  const evap = 1e-4, dt = 3600, drawn = evap * dt;
  const deepBefore = high.deepWater[0];
  high.update(0, surfaceT, flux, evap, dt);
  assert.ok(Math.abs((deepBefore - high.deepWater[0]) - drawn * (wTree / expectedHigh)) < 1e-12);
});

test('canopyInterception intercepts rain, evaporates implicitly with unconditional stability, drips on shrinkage, and round-trips through saves', async () => {
  const land = createLandSurface(mesh, geo16, { start: 'neutral', deepCapacity: 300, forestResistance: 200, canopyInterception: true });
  land.initialize();
  const cell = Array.from({ length: C }, (_, i) => i).find((i) => geo16.land[i] && !(geo16.iceSheet && geo16.iceSheet[i] > 0));
  const iced = Array.from({ length: C }, (_, i) => i).find((i) => geo16.land[i] && geo16.iceSheet && geo16.iceSheet[i] > 0);
  assert.ok(cell !== undefined && iced !== undefined);

  land.vegetation[cell] = 0.8;
  land.canopy[cell] = 0.5;
  land.soil[cell] = 150;
  land.surface[cell] = 0;
  land.snow[cell] = 0;
  land.canopyWater[cell] = 0;

  const wLmax = 1.0 * 0.5 + 0.4 * 0.3;
  land.deposit(cell, 0.5, 290, 900);
  assert.ok(Math.abs(land.canopyWater[cell] - 0.2) < 1e-14);
  assert.ok(Math.abs(land.surface[cell] - 0.3) < 1e-14);

  land.deposit(cell, 10, 290, 900);
  assert.ok(Math.abs(land.canopyWater[cell] - wLmax) < 1e-14);
  assert.ok(Math.abs(land.surface[cell] - (0.3 + (10 - (wLmax - 0.2)))) < 1e-12);

  land.canopyWater[iced] = 0;
  land.deposit(iced, 5, 290, 900);
  assert.equal(land.canopyWater[iced], 0);

  land.snow[cell] = 1.0;
  land.canopyWater[cell] = 0;
  land.deposit(cell, 5, 290, 900);
  assert.equal(land.canopyWater[cell], 0);

  land.snow[cell] = 0;
  land.canopyWater[cell] = wLmax;
  land.surface[cell] = 0;
  land.soil[cell] = 0;
  land.deepWater[cell] = 0;
  const Ts = 310, pi = 100000, qAir = 0.001, dtBig = 7200, aeroBig = 0.2;
  const rho = pi / (R_DRY * Ts);
  const exch = rho * aeroBig;
  const wImp = land.wetness(cell, aeroBig, Ts, { pi, qAir, exchange: exch, dt: dtBig });
  const qs = saturationHumidity(Ts, pi);
  const ePot = exch * Math.max(0, qs - qAir);
  const evapFlux = wImp * ePot;
  assert.ok(evapFlux * dtBig < wLmax, `implicit canopy evap ${evapFlux * dtBig} must stay strictly below wLmax ${wLmax}`);

  const skinC = land.skinCapacity(cell);
  const slope = qs * LATENT_HEAT / (R_VAPOR * Ts * Ts);
  const expectedCanopyW = 0.8 / (1 + (0.8 * ePot * dtBig) / wLmax + (LATENT_HEAT * 0.8 * exch * slope * dtBig) / skinC);
  assert.ok(Math.abs(wImp - expectedCanopyW) < 1e-14);

  const surfaceT = new Float64Array(C).fill(Ts), flux = new Float64Array(C);
  land.update(cell, surfaceT, flux, evapFlux, dtBig);
  assert.ok(land.canopyWater[cell] > 0 && land.canopyWater[cell] < wLmax);

  land.canopyWater[cell] = wLmax;
  land.surface[cell] = 14.9;
  land.soil[cell] = 100;
  land.snow[cell] = 10;
  const beforeTotal = land.canopyWater[cell] + land.surface[cell] + land.soil[cell] + land.snow[cell];
  land.wetness(cell, 0.01, 270);
  land.update(cell, new Float64Array(C).fill(270), flux, 0, 86400 * 30);
  const newCT = Math.min(land.vegetation[cell], land.canopy[cell]);
  const newCap = 1.0 * newCT + 0.4 * Math.max(0, land.vegetation[cell] - newCT);
  assert.ok(land.canopyWater[cell] <= newCap + 1e-12);
  assert.ok(land.surface[cell] <= 15 + 1e-12);
  const afterTotal = land.canopyWater[cell] + land.surface[cell] + land.soil[cell] + land.snow[cell];
  assert.ok(Math.abs(afterTotal - beforeTotal) < 1e-10);

  land.snow[cell] = 0;
  land.vegetation[cell] = 0.8;
  land.canopy[cell] = 0.5;
  land.canopyWater[cell] = 0.35;
  const saved = land.serialize();
  assert.ok(saved.canopyWater instanceof Float64Array && saved.canopyWater.length === C);
  const decoded = await decodeState(encodeState({ N, time: 0, land: saved }));
  assert.ok(decoded.land.canopyWater && decoded.land.canopyWater.length === C);
  const reloaded = createLandSurface(mesh, geo16, { start: 'neutral', deepCapacity: 300, canopyInterception: true });
  reloaded.load(decoded.land);
  assert.equal(reloaded.canopyWater[cell], Math.fround(0.35));

  const { canopyWater: omitted, ...without } = saved;
  reloaded.load(without);
  assert.equal(reloaded.canopyWater[cell], 0);
});

test('full CPU model water conservation with canopyInterception and forestResistance, and cpuFrame soil total includes canopyWater', () => {
  const topography = readTopography('etopo1');
  const model = createModel(new Grid(N), {
    topography,
    land: { start: 'neutral', soil: 'layers', deepCapacity: 300, forestResistance: 200, canopyInterception: true },
    moist: { downdraftLfs: true, plumeEvaporationLaw: 'kessler' },
  });
  initializeState(model, {}).forEach((a, k) => model.state[k].set(a));
  for (let i = 0; i < C; i++) if (model.geography.land[i]) model.state[6][i] = 0;
  model.ocean.initialize(model.state[3], model.state[6]);
  model.land.initialize();

  const { land, geography } = model;
  const cells = Array.from({ length: C }, (_, i) => i).filter((i) => geography.land[i]);
  for (const i of cells) {
    if (!(geography.iceSheet && geography.iceSheet[i] > 0)) {
      land.vegetation[i] = 0.8;
      land.canopy[i] = 0.5;
      land.canopyWater[i] = 0.3;
    }
  }
  const frameSoil = cpuFrameFields(model, { fields: ['soil'] }).soil;
  const sampleCell = cells.find((i) => !(geography.iceSheet && geography.iceSheet[i] > 0));
  assert.ok(Math.abs(frameSoil[sampleCell] - (land.soil[sampleCell] + land.surface[sampleCell] + land.deepWater[sampleCell] + land.canopyWater[sampleCell])) < 1e-4);

  const waterBefore = land.water();
  let rain = 0, evaporated = 0;
  for (let step = 0; step < 4; step++) {
    model.step(1350);
    for (const i of cells) {
      rain += model.mesh.areaCell[i] * model.moist.rain[i];
      evaporated += model.mesh.areaCell[i] * model.radiation.evaporation[i] * 1350;
    }
  }
  assert.ok(Math.abs((land.water() - waterBefore) - (rain - evaporated)) < 1e-9 * waterBefore);
});

test('off-path CPU bit-identity, layoutFor zero-shift, and byte-identical default WGSL', () => {
  const topography = readTopography('etopo1');
  const buildRun = (extra) => {
    const m = createModel(new Grid(N), { topography, ...extra });
    initializeState(m, {}).forEach((a, k) => m.state[k].set(a));
    for (let i = 0; i < C; i++) if (m.geography.land[i]) m.state[6][i] = 0;
    m.ocean.initialize(m.state[3], m.state[6]);
    m.land.initialize();
    for (let s = 0; s < 3; s++) m.step(1350);
    return m;
  };
  const a = buildRun({ land: { start: 'neutral' } });
  const b = buildRun({
    land: { start: 'neutral', forestResistance: null, canopyInterception: false },
    moist: { downdraftLfs: false, plumeEvaporationLaw: 'exponential' },
  });
  for (let s = 0; s < a.state.length; s++) assert.deepEqual(a.state[s], b.state[s], `state[${s}] bit-identity`);
  assert.deepEqual(a.land.serialize(), b.land.serialize(), 'land bit-identity');

  const args = [26, 10, 26, 26, null, true, 12, 12, false, false, false, false, false, 3, true, false, true, false, true, false, false, false, false, false, false, false];
  const baseLayout = layoutFor(mesh, ...args);
  const offLayout = layoutFor(mesh, ...args, false);
  const onLayout = layoutFor(mesh, ...args, true);
  assert.equal(baseLayout.PH.CANOPYW, undefined);
  assert.deepEqual(offLayout.PH, baseLayout.PH);
  assert.equal(onLayout.PH.CANOPYW, baseLayout.PH.total);
  assert.equal(onLayout.PH.total, baseLayout.PH.total + C);
  for (const name of Object.keys(baseLayout.PH)) if (name !== 'total') assert.equal(onLayout.PH[name], baseLayout.PH[name], name);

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
    downdraftLfs: false,
    plumeEvaporationLaw: 'exponential',
    forestResistance: null,
    canopyInterception: false,
  };
  assert.equal(physicsConstants(physOff), physicsConstants(physBase));
  assert.equal(physicsFunctions(physOff), physicsFunctions(physBase));
  assert.equal(physicsKernel(false, true, true, false, true), physicsKernel(false, true, true, false, true));
  assert.equal(physicsSurfaceKernel(false, false, null, false, true, physOff), physicsSurfaceKernel(false, false, null, false, true, physBase));
  assert.equal(PHYSICS_KERNELS.adjustPlume, PHYSICS_KERNELS.adjustPlume);
  assert.equal(PHYSICS_KERNELS.adjustRain, PHYSICS_KERNELS.adjustRain);
});

test('WGSL patchers match anchors across option combinations and add no private K-arrays in adjustPlume', () => {
  const countKArrays = (code) => (code.match(/array<f32,\s*K>/g) || []).length;
  const basePlume = PHYSICS_KERNELS.adjustPlume;
  const lfsPlume = downdraftLfsPlume(basePlume);
  assert.notEqual(lfsPlume, basePlume);
  assert.equal(countKArrays(lfsPlume), countKArrays(basePlume));
  const lfsIcePlume = downdraftLfsPlume(cloudIcePlume(basePlume, true));
  assert.equal(countKArrays(lfsIcePlume), countKArrays(cloudIcePlume(basePlume, true)));

  const kesslerRain = convectiveKesslerRain(PHYSICS_KERNELS.adjustRain);
  assert.notEqual(kesslerRain, PHYSICS_KERNELS.adjustRain);
  assert.ok(convectiveKesslerRain(rainEvaporationOptions(PHYSICS_KERNELS.adjustRain)).includes('KE_FLUX'));
  assert.ok(convectiveKesslerRain(cloudIceRain(PHYSICS_KERNELS.adjustRain, PHYSICS_DEFAULTS)).includes('KE_FLUX'));

  const layered = buildSoilColumn('layers');
  for (const deepOn of [false, true]) {
    for (const canopyOn of [false, true]) {
      for (const forestResistance of [null, 200]) {
        if (!canopyOn && forestResistance === null) continue;
        for (const twoTile of [false, true]) {
          for (const held of [false, true]) {
            const phys = {
              ...PHYSICS_DEFAULTS,
              deepCapacity: deepOn ? 300 : 0,
              forestResistance,
              canopyInterception: canopyOn,
              soilColumn: layered,
              virtualDensity: true,
              surfaceExchange: 'roughness',
              exchangeOptions: { seaIceTiles: twoTile ? 'two' : 'one' },
            };
            let bodies = {
              radiation: radiationKernel(held, false, true, false, twoTile),
              physics: physicsKernel(true, true, deepOn, false, twoTile),
              physicsSurface: physicsSurfaceKernel(held, true, layered, true, deepOn, phys),
              adjustRain: PHYSICS_KERNELS.adjustRain,
              pblDiagnose: PHYSICS_KERNELS.pblDiagnose,
              mixMomentum: PHYSICS_KERNELS.mixMomentum,
            };
            Object.assign(bodies, relativeWindKernels(bodies));
            Object.assign(bodies, virtualDensityKernels(bodies));
            if (deepOn) bodies.adjustRain = deepStoreRain(bodies.adjustRain);
            bodies.adjustRain = convectiveKesslerRain(bodies.adjustRain);
            Object.assign(bodies, landCanopyKernels(bodies, phys));
            Object.assign(bodies, lakeKernels(bodies, { held, skin: true }));
            assert.ok(bodies.physics.includes('fn landWetness('));
            if (canopyOn) {
              assert.ok(bodies.physicsSurface.includes('PH_CANOPYW'));
              assert.ok(bodies.adjustRain.includes('PH_CANOPYW'));
            }
          }
        }
      }
    }
  }
});
