import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { createOcean, bioTransmitted, transmitted, MARINE_BIOLOGY, PENETRATION_DEPTH, runoffOutlets } from '../js/ocean/layered.module.js';
import { sigmaInterfaces, R_DRY } from '../js/dynamics/sigmaCore.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography, createGeography } from '../js/geography.module.js';
import { AEROSOL_FIELD, AEROSOL_FIELDS, TWOMEY_DROPLET, aerosolDropletRadius, aerosolInpFactor, aerosolPhaseExponent, aerosolComponents } from '../js/aerosol.module.js';
import { PROGNOSTIC_AEROSOL } from '../js/physics/prognosticAerosol.module.js';
import { encodeState, decodeState } from '../js/stateFile.module.js';
import { layoutFor, PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import { physicsConstants, physicsFunctions, layeredPass } from '../js/gpu/physics.gpu.js';
import { prognosticAerosolKernels } from '../js/gpu/prognosticAerosol.gpu.js';
import { nearestLayer, STABILITY_SIGMA } from '../js/physics/radiation.module.js';
import { longwaveTableFor } from '../js/physics/longwave.module.js';
import { iceExchangeOptions, DEFAULT_ICE_EXCHANGE } from '../js/physics/ice.module.js';
import { shelfBands } from './helpers/iceShelf.mjs';

const topography = syntheticTopography(90, 180, (lat, lon) => ((Math.cos(lon) > 0 && Math.abs(lat) < 1.0) || lat < -1.2 ? 300 : -4000));

test('bioTransmitted follows Manizza (2005) two-band visible + IR attenuation and monotonicity', () => {
  assert.ok(MARINE_BIOLOGY.chlMin === 0.03 && MARINE_BIOLOGY.chlMax === 5.0);
  for (const chl of [0.03, 0.05, 0.2, 1.0, 1.5, 5.0]) {
    const atZero = bioTransmitted(0, chl);
    assert.ok(Math.abs(atZero - 1) < 1e-4, `bioTransmitted(0, ${chl}) = ${atZero}`);
    assert.equal(bioTransmitted(PENETRATION_DEPTH, chl), 0);
    assert.equal(bioTransmitted(PENETRATION_DEPTH + 100, chl), 0);
    let prev = atZero;
    for (const z of [1, 5, 10, 25, 50, 100, 200, 300]) {
      const val = bioTransmitted(z, chl);
      assert.ok(val >= 0 && val <= prev, `non-monotonic in z at chl=${chl}, z=${z}`);
      prev = val;
    }
  }
  assert.equal(bioTransmitted(20, 0.001), bioTransmitted(20, 0.03));
  assert.equal(bioTransmitted(20, 20.0), bioTransmitted(20, 5.0));
  for (const z of [5, 15, 40, 100]) {
    let prev = bioTransmitted(z, 0.03);
    for (const chl of [0.05, 0.1, 0.3, 1.0, 1.5, 5.0]) {
      const val = bioTransmitted(z, chl);
      assert.ok(val < prev, `not decreasing in chl at z=${z}, chl=${chl}`);
      prev = val;
    }
  }
  const clearGyre = bioTransmitted(30, 0.05);
  const bloom = bioTransmitted(30, 1.5);
  assert.ok(clearGyre > 2.5 * bloom, `clear gyre (${clearGyre}) should penetrate much deeper than bloom (${bloom})`);
});

test('option validation rejects invalid biology and marineDms combinations', () => {
  const mesh = buildMesh(new Grid(8));
  assert.throws(() => createOcean(mesh, { biology: 'yes' }), /biology/);
  assert.throws(() => createModel(mesh, { ocean: false, radiation: { marineDms: 'yes' } }), /marineDms/);
  assert.throws(() => createModel(mesh, { ocean: false, radiation: { aerosol: 'mac', marineDms: true } }), /marineDms/);
  assert.throws(() => createModel(mesh, { ocean: false, radiation: { aerosol: 'flat', marineDms: true } }), /marineDms/);
  assert.throws(() => physicsConstants({ ...PHYSICS_DEFAULTS, R: R_DRY, marineDms: 'yes' }), /marineDms/);
  assert.throws(() => physicsConstants({ ...PHYSICS_DEFAULTS, R: R_DRY, aerosol: 'mac', marineDms: true }), /marineDms/);
  assert.throws(() => physicsConstants({ ...PHYSICS_DEFAULTS, R: R_DRY, aerosol: 'flat', marineDms: true }), /marineDms/);
});

test('ocean.biology simulates oligotrophic gyre, bloom, dark recharge, ice dormancy, shelf mask, and light energy conservation', () => {
  const mesh = buildMesh(new Grid(8));
  const C = mesh.nCells;
  const { raster, options } = shelfBands(0);
  const geo = createGeography(mesh, raster, { ...options, iceShelves: 'cavity' });
  const ocean = createOcean(mesh, { geography: geo, everySteps: 1, biology: true, shelfMelt: false, iceDrift: false });
  const L = ocean.layers;
  const openCells = [];
  let shelfCell = -1, landCell = -1;
  for (let i = 0; i < C; i++) {
    if (geo.cavity[i] && shelfCell < 0) shelfCell = i;
    else if (!ocean.cellOcean[i] && landCell < 0) landCell = i;
    else if (ocean.cellOcean[i] && !geo.cavity[i]) openCells.push(i);
  }
  assert.ok(openCells.length >= 4 && shelfCell >= 0 && landCell >= 0);
  const [gyre, bloom, dark, iceCell] = openCells;

  const surfaceT = new Float64Array(C).fill(288.15);
  surfaceT[gyre] = 299.15;
  surfaceT[bloom] = 278.15;
  surfaceT[dark] = 282.15;
  surfaceT[iceCell] = 271.35;
  const ice = new Float64Array(C);
  ice[iceCell] = 1.5;
  const conc = new Float64Array(C);
  conc[iceCell] = 1.0;
  ocean.useSeaIce(conc);
  const swdn = new Float64Array(C).fill(250);
  swdn[dark] = 0;
  ocean.useShortwave(swdn);
  ocean.initialize(surfaceT, ice, { concentration: conc });

  assert.equal(ocean.nutrients[landCell], 0);
  assert.equal(ocean.chlorophyll[landCell], 0);
  assert.equal(ocean.nutrients[shelfCell], 0);
  assert.equal(ocean.chlorophyll[shelfCell], 0);
  assert.ok(Math.abs(ocean.transmission[gyre] - bioTransmitted(ocean.h[gyre], ocean.chlorophyll[gyre])) < 1e-12);
  assert.ok(Math.abs(ocean.transmission[bloom] - bioTransmitted(ocean.h[bloom], ocean.chlorophyll[bloom])) < 1e-12);

  const setProfile = (i, fn) => {
    let z = 0;
    for (let k = 0; k < L; k++) {
      const n = k * C + i, hk = ocean.h[n];
      const [t, s] = fn(z + 0.5 * hk);
      ocean.Q[n] = hk * t;
      ocean.W[n] = hk * s;
      z += hk;
    }
  };
  setProfile(gyre, (z) => [z < 15 ? 300.15 : 294.15, z < 15 ? 34.8 : 36.2]);
  setProfile(bloom, (z) => [z < 65 ? 287.15 : 276.15, 34.5]);
  setProfile(dark, (z) => [z < 120 ? 281.15 : 277.15, 34.6]);
  setProfile(iceCell, (z) => [z < 80 ? 271.35 : 273.15, 34.2]);

  ocean.nutrients[gyre] = 0.04;
  ocean.chlorophyll[gyre] = 0.08;
  ocean.nutrients[bloom] = 0.85;
  ocean.chlorophyll[bloom] = 0.30;
  ocean.nutrients[dark] = 0.20;
  ocean.chlorophyll[dark] = 0.40;
  ocean.nutrients[iceCell] = 0.80;
  ocean.chlorophyll[iceCell] = 0.35;

  const darkN0 = ocean.nutrients[dark];
  const darkChl0 = ocean.chlorophyll[dark];
  const iceChl0 = ocean.chlorophyll[iceCell];
  const bloomChl0 = ocean.chlorophyll[bloom];

  const stress = new Float64Array(mesh.nEdges).fill(0.01);
  const flux = new Float64Array(C);
  ocean.readSurface(surfaceT, ice, conc);
  ocean.setStress(stress, ice, conc);
  for (let step = 0; step < 80; step++) {
    ocean.columnPhysics(21600);
  }

  assert.ok(ocean.chlorophyll[bloom] > bloomChl0 * 2.0, `bloom chl ${ocean.chlorophyll[bloom]} vs ${bloomChl0}`);
  assert.ok(ocean.nutrients[gyre] < 0.03, `oligotrophic gyre depleted nutrients ${ocean.nutrients[gyre]}`);
  assert.ok(ocean.chlorophyll[gyre] < 0.50, `oligotrophic gyre chl ${ocean.chlorophyll[gyre]} stayed low`);
  assert.ok(ocean.chlorophyll[bloom] > 2.5 * ocean.chlorophyll[gyre], `bloom ${ocean.chlorophyll[bloom]} >> gyre ${ocean.chlorophyll[gyre]}`);
  assert.ok(ocean.nutrients[dark] > darkN0 + 0.05, `dark cell recharged N: ${darkN0} -> ${ocean.nutrients[dark]}`);
  assert.ok(ocean.chlorophyll[dark] < darkChl0 * 0.5, `dark cell decayed chl: ${darkChl0} -> ${ocean.chlorophyll[dark]}`);
  assert.ok(ocean.chlorophyll[iceCell] < iceChl0 * 0.5, `ice-covered cell stayed dormant: ${iceChl0} -> ${ocean.chlorophyll[iceCell]}`);
  assert.equal(ocean.nutrients[shelfCell], 0);
  assert.equal(ocean.chlorophyll[shelfCell], 0);
  assert.equal(ocean.nutrients[landCell], 0);
  assert.equal(ocean.chlorophyll[landCell], 0);

  ocean.writeSurface(surfaceT, flux, 21600);
  assert.ok(ocean.transmission[gyre] > ocean.transmission[bloom], 'clear gyre transmits more shortwave past top layer than bloom');
  assert.ok(Math.abs(ocean.transmission[bloom] - bioTransmitted(ocean.h[bloom], ocean.chlorophyll[bloom])) < 1e-12);

  const heatBefore = (i) => {
    let q = 0;
    for (let k = 0; k < L; k++) q += ocean.Q[k * C + i];
    return q * ocean.rhoCp;
  };
  const hBeforeGyre = heatBefore(gyre);
  const hBeforeBloom = heatBefore(bloom);
  const depositedJ = 1.2e6;
  ocean.penetrated[gyre] = depositedJ;
  ocean.penetrated[bloom] = depositedJ;
  surfaceT[gyre] = ocean.T0[gyre];
  surfaceT[bloom] = ocean.T0[bloom];
  ocean.readSurface(surfaceT, ice, conc);
  const dHeatGyre = heatBefore(gyre) - hBeforeGyre;
  const dHeatBloom = heatBefore(bloom) - hBeforeBloom;
  assert.ok(Math.abs(dHeatGyre - depositedJ) < 1e-4, `gyre light conservation err ${Math.abs(dHeatGyre - depositedJ)}`);
  assert.ok(Math.abs(dHeatBloom - depositedJ) < 1e-4, `bloom light conservation err ${Math.abs(dHeatBloom - depositedJ)}`);
  assert.equal(ocean.penetrated[gyre], 0);
  assert.equal(ocean.penetrated[bloom], 0);
});

test('marineDms emits over sunlit open ocean, advects, scavenges, shrinks Twomey droplets, and never contaminates INP', () => {
  const mesh = buildMesh(new Grid(12));
  const C = mesh.nCells;
  const model = createModel(mesh, {
    topography,
    levels: sigmaInterfaces('bl48'),
    ocean: { biology: true, everySteps: 1, iceDrift: false },
    radiation: { aerosol: 'prognostic', marineDms: true, aerosolDroplet: true, cloudPhase: 'memory' },
    moist: { iceDeposition: true, depositionScaling: 'aerosol', bergeronScaling: 'inp' },
  });
  initializeState(model, {}).forEach((a, k) => model.state[k].set(a));
  const K = model.core.K, b = (K - 1) * C;
  const { land, iceSheet } = model.geography;
  for (let i = 0; i < C; i++) if (land[i]) model.state[6][i] = 0;
  model.ocean.initialize(model.state[3], model.state[6]);

  const landCell = [...Array(C).keys()].find((i) => land[i] && !iceSheet[i]);
  const seaCells = [...Array(C).keys()].filter((i) => !land[i] && Math.abs(mesh.latCell[i]) < 0.8);
  assert.ok(landCell !== undefined && seaCells.length >= 3);
  const [highChlSea, lowChlSea, iceSea] = seaCells;

  model.ocean.chlorophyll[highChlSea] = 2.0;
  model.ocean.chlorophyll[lowChlSea] = 0.05;
  model.ocean.chlorophyll[iceSea] = 2.0;
  model.state[3][highChlSea] = 280.15;
  model.state[3][lowChlSea] = 280.15;
  model.state[3][iceSea] = 271.35;
  model.state[6][highChlSea] = 0;
  model.state[6][lowChlSea] = 0;
  model.state[6][iceSea] = 2.0;
  model.seaIce.concentration[highChlSea] = 0;
  model.seaIce.concentration[lowChlSea] = 0;
  model.seaIce.concentration[iceSea] = 1.0;

  const wind = new Float64Array(C).fill(10);
  const rain = new Float64Array(C);
  const swdn = new Float64Array(C).fill(300);
  model.core.diagnose(model.state[0], model.state[1], model.state[4], model.state[5]);
  model.aerosol.step(model.state, 3600, {
    landMask: land, iceSheet, lakeCell: null, land: model.land, seaIce: model.seaIce,
    wind, boundaryLayer: null, rain, ocean: model.ocean, surfaceShortwave: swdn,
  });

  assert.ok(model.aerosol.dms[b + highChlSea] > 0, 'sunlit open ocean emits DMS');
  assert.ok(model.aerosol.dms[b + highChlSea] > 5 * model.aerosol.dms[b + lowChlSea], 'higher chlorophyll emits more DMS');
  assert.equal(model.aerosol.dms[b + landCell], 0, 'land emits zero DMS');
  assert.equal(model.aerosol.dms[b + iceSea], 0, 'fully ice-covered ocean emits zero DMS');
  assert.ok(model.aerosol.dmsDepth[highChlSea] > 0, 'dmsDepth positive over emitting sea cell');
  assert.ok(model.aerosol.fields[AEROSOL_FIELD.fineDepth * C + highChlSea] >= model.aerosol.dmsDepth[highChlSea] - 1e-12);

  const dmsBeforeRain = model.aerosol.dms[b + highChlSea];
  wind.fill(0);
  rain.fill(5.0);
  model.aerosol.step(model.state, 900, {
    landMask: land, iceSheet, lakeCell: null, land: model.land, seaIce: model.seaIce,
    wind, boundaryLayer: null, rain, ocean: model.ocean, surfaceShortwave: swdn,
  });
  assert.ok(model.aerosol.dms[b + highChlSea] < 0.25 * dmsBeforeRain, 'rain scrubs DMS');

  const f = new Float32Array(AEROSOL_FIELDS * 2);
  f[AEROSOL_FIELD.fineDepth * 2 + 0] = 0.005;
  f[AEROSOL_FIELD.coarseDepth * 2 + 0] = 0.02;
  f[AEROSOL_FIELD.coarseAbsorption * 2 + 0] = 0.003;
  f[AEROSOL_FIELD.fineDepth * 2 + 1] = 0.055;
  f[AEROSOL_FIELD.coarseDepth * 2 + 1] = 0.02;
  f[AEROSOL_FIELD.coarseAbsorption * 2 + 1] = 0.003;
  const dmsTau = 0.050;
  assert.equal(TWOMEY_DROPLET.dmsWeight, 2.0);
  const rNoDms = aerosolDropletRadius(f, 2, 0, false, 11.8, 0);
  const rWithDms = aerosolDropletRadius(f, 2, 1, false, 11.8, dmsTau);
  const rPlainFine = aerosolDropletRadius(f, 2, 1, false, 11.8, 0);
  assert.ok(rWithDms < rPlainFine, `DMS weight 2.0 (${rWithDms}) shrinks droplets more than plain fine weight 0.5 (${rPlainFine})`);
  assert.ok(rWithDms < rNoDms - 1.0, `DMS significantly shrinks marine droplet radius: ${rNoDms} -> ${rWithDms}`);

  const inpClean = aerosolInpFactor(f, 2, 0, 0.015, 0.003, 0);
  const inpDmsExcluded = aerosolInpFactor(f, 2, 1, 0.015, 0.003, dmsTau);
  assert.ok(Math.abs(inpDmsExcluded - inpClean) < 1e-6, `DMS must not raise aerosolInpFactor: ${inpClean} vs ${inpDmsExcluded}`);
  const expClean = aerosolPhaseExponent(f, 2, 0, 2.2, 0.015, 0.003, 0);
  const expDmsExcluded = aerosolPhaseExponent(f, 2, 1, 2.2, 0.015, 0.003, dmsTau);
  assert.ok(Math.abs(expDmsExcluded - expClean) < 1e-6, `DMS must not lower aerosolPhaseExponent: ${expClean} vs ${expDmsExcluded}`);

  const parts = aerosolComponents(
    Float32Array.of(0.005, 0.055), Float32Array.of(0.02, 0.02), Float32Array.of(0.003, 0.003), 2, null,
    { dms: Float32Array.of(0, dmsTau) },
  );
  assert.ok(Math.abs(parts.inp[0] - parts.inp[1]) < 1e-6, 'aerosolComponents excludes DMS from INP');
  assert.ok(parts.ccn[1] > parts.ccn[0] + 0.09, 'aerosolComponents includes DMS in CCN');
  assert.ok(parts.dropletRadius[1] < parts.dropletRadius[0] - 1.0);

  const runMoistDeposition = (extraDms) => {
    const m = createModel(mesh, {
      topography,
      ocean: false,
      levels: sigmaInterfaces('bl48'),
      radiation: { aerosol: 'prognostic', marineDms: true, cloudPhase: 'memory' },
      moist: { iceDeposition: true, depositionScaling: 'aerosol' },
    });
    initializeState(m, {}).forEach((a, k) => m.state[k].set(a));
    m.aerosol.dust.fill(0);
    m.aerosol.bio.fill(0);
    m.aerosol.smoke.fill(0);
    m.aerosol.dms.fill(extraDms);
    m.aerosol.syncOptics(m.state[0]);
    for (let k = 0; k < m.core.K; k++) {
      for (let i = 0; i < C; i++) {
        const idx = k * C + i;
        const p = m.state[0][i] * m.core.diagnostics.sigmaMid[k];
        if (p > 40000 && p < 70000) {
          m.state[1][idx] = 258 / m.core.diagnostics.exnerLayer[idx];
          m.state[5][idx] = 5e-4;
          m.moist.cloudIceShare[idx] = 0.2;
        }
      }
    }
    m.core.diagnose(m.state[0], m.state[1], m.state[4], m.state[5]);
    m.phases.adjust(0, C, 900);
    return Float64Array.from(m.moist.cloudIceShare);
  };
  const iceNoDms = runMoistDeposition(0);
  const iceHighDms = runMoistDeposition(1e-6);
  assert.deepEqual(iceHighDms, iceNoDms, 'depositionScaling aerosol cloudPhase memory is 100% immune to DMS');

  const standalone = createModel(mesh, {
    topography,
    ocean: false,
    levels: sigmaInterfaces('bl48'),
    radiation: { aerosol: 'prognostic', marineDms: true, aerosolDroplet: true },
  });
  initializeState(standalone, {}).forEach((a, k) => standalone.state[k].set(a));
  standalone.core.diagnose(standalone.state[0], standalone.state[1], standalone.state[4], standalone.state[5]);
  standalone.aerosol.step(standalone.state, 1800, {
    landMask: standalone.geography.land, iceSheet: standalone.geography.iceSheet, lakeCell: null,
    land: standalone.land, seaIce: standalone.seaIce, wind: new Float64Array(C).fill(8),
    boundaryLayer: null, rain: new Float64Array(C), ocean: null, surfaceShortwave: new Float64Array(C).fill(250),
  });
  assert.ok(standalone.aerosol.dms[b + highChlSea] > 0, 'standalone marineDms without ocean.biology uses SST fallback');
});

test('save/load binary round-trip preserves ocean.nutrients, ocean.chlorophyll, and aerosol.dms; legacy restart initializes cleanly', async () => {
  const mesh = buildMesh(new Grid(8));
  const C = mesh.nCells;
  const opts = {
    topography,
    levels: sigmaInterfaces('bl48'),
    ocean: { biology: true, everySteps: 1, iceDrift: false },
    radiation: { aerosol: 'prognostic', marineDms: true, aerosolDroplet: true },
  };
  const model = createModel(mesh, opts);
  initializeState(model, {}).forEach((a, k) => model.state[k].set(a));
  for (let i = 0; i < C; i++) if (model.geography.land[i]) model.state[6][i] = 0;
  model.ocean.initialize(model.state[3], model.state[6]);
  for (let s = 0; s < 3; s++) model.step(1350);

  const oceanSaved = model.ocean.serialize({ restart: true });
  assert.ok(oceanSaved.nutrients && oceanSaved.nutrients.length === C);
  assert.ok(oceanSaved.chlorophyll && oceanSaved.chlorophyll.length === C);
  assert.equal('river' in oceanSaved, false);
  const bytes = encodeState({
    N: 8,
    K: model.core.K,
    time: model.time,
    pi: model.state[0],
    prognosticDust: model.aerosol.dust,
    prognosticSalt: model.aerosol.salt,
    prognosticBio: model.aerosol.bio,
    prognosticSmoke: model.aerosol.smoke,
    prognosticDms: model.aerosol.dms,
    ocean: oceanSaved,
  });
  const decoded = await decodeState(bytes);

  const restored = createModel(mesh, opts);
  for (let a = 0; a < model.state.length; a++) restored.state[a].set(model.state[a]);
  restored.seaIce.concentration.set(model.seaIce.concentration);
  restored.ocean.load(decoded.ocean, restored.state[3], restored.state[6], restored.seaIce.concentration);
  restored.aerosol.load(decoded.prognosticDust, decoded.prognosticSalt, restored.state[0], decoded.prognosticBio, decoded.prognosticSmoke, decoded.prognosticDms);

  for (let i = 0; i < C; i++) {
    assert.ok(Math.abs(restored.ocean.nutrients[i] - model.ocean.nutrients[i]) < 1e-6);
    assert.ok(Math.abs(restored.ocean.chlorophyll[i] - model.ocean.chlorophyll[i]) < 1e-6);
    assert.ok(Math.abs(restored.aerosol.dmsDepth[i] - model.aerosol.dmsDepth[i]) < 1e-6);
  }
  for (let n = 0; n < model.aerosol.dms.length; n++) {
    assert.ok(Math.abs(restored.aerosol.dms[n] - model.aerosol.dms[n]) <= 1e-6 * Math.abs(model.aerosol.dms[n]) + 1e-18);
  }

  const legacyOcean = { ...decoded.ocean };
  delete legacyOcean.nutrients;
  delete legacyOcean.chlorophyll;
  delete legacyOcean.transmission;
  const legacy = createModel(mesh, opts);
  for (let a = 0; a < model.state.length; a++) legacy.state[a].set(model.state[a]);
  legacy.seaIce.concentration.set(model.seaIce.concentration);
  legacy.ocean.load(legacyOcean, legacy.state[3], legacy.state[6], legacy.seaIce.concentration);
  legacy.aerosol.load(decoded.prognosticDust, decoded.prognosticSalt, legacy.state[0], decoded.prognosticBio, decoded.prognosticSmoke, null);
  for (let i = 0; i < C; i++) {
    assert.ok(Number.isFinite(legacy.ocean.nutrients[i]) && Number.isFinite(legacy.ocean.chlorophyll[i]));
    if (legacy.ocean.cellOcean[i]) {
      assert.ok(legacy.ocean.nutrients[i] >= 0.08 && legacy.ocean.nutrients[i] <= 0.90);
      assert.ok(legacy.ocean.chlorophyll[i] >= 0.06 && legacy.ocean.chlorophyll[i] <= 0.40);
      assert.ok(Math.abs(legacy.ocean.transmission[i] - bioTransmitted(legacy.ocean.h[i], legacy.ocean.chlorophyll[i])) < 1e-12);
    }
    assert.equal(legacy.aerosol.dmsDepth[i], 0);
  }
});

test('default-off paths keep CPU bit-identity, PH layout, and WGSL shaders byte-identical', () => {
  const mesh = buildMesh(new Grid(8));
  const C = mesh.nCells;
  const levels = sigmaInterfaces('bl48');
  const run = (extra) => {
    const m = createModel(mesh, { topography, levels, ocean: { everySteps: 1, iceDrift: false, ...extra.ocean }, radiation: { ...extra.radiation } });
    initializeState(m, {}).forEach((a, k) => m.state[k].set(a));
    for (let i = 0; i < C; i++) if (m.geography.land[i]) m.state[6][i] = 0;
    m.ocean.initialize(m.state[3], m.state[6]);
    for (let s = 0; s < 2; s++) m.step(1350);
    return m;
  };
  const base = run({ ocean: {}, radiation: {} });
  const explicitOff = run({ ocean: { biology: false }, radiation: { marineDms: false } });
  for (let a = 0; a < base.state.length; a++) assert.deepEqual(explicitOff.state[a], base.state[a]);
  assert.deepEqual(explicitOff.ocean.Q, base.ocean.Q);
  assert.deepEqual(explicitOff.ocean.W, base.ocean.W);
  assert.deepEqual(explicitOff.ocean.transmission, base.ocean.transmission);
  assert.equal(explicitOff.ocean.nutrients, null);
  assert.equal(explicitOff.ocean.chlorophyll, null);
  assert.equal(explicitOff.ocean.river, null);
  assert.equal(explicitOff.aerosol.dms, undefined);
  assert.equal(explicitOff.aerosol.dmsDepth, undefined);
  assert.equal('nutrients' in explicitOff.ocean.serialize(), false);
  assert.equal('chlorophyll' in explicitOff.ocean.serialize(), false);
  assert.equal('river' in explicitOff.ocean.serialize(), false);
  assert.equal('nutrients' in explicitOff.ocean.restartArrays(), false);
  assert.equal('river' in explicitOff.ocean.restartArrays(), false);

  const K = 8;
  const plain = layoutFor(mesh, K);
  const off = layoutFor(mesh, K, ...new Array(28), false, false);
  assert.deepEqual(off.PH, plain.PH);
  assert.equal(plain.PH.CHL, undefined);
  assert.equal(plain.PH.DMS, undefined);
  assert.equal(plain.PH.DMSTAU, undefined);
  const withBio = layoutFor(mesh, K, ...new Array(28), true, false);
  assert.equal(withBio.PH.CHL, plain.PH.total);
  assert.equal(withBio.PH.total, plain.PH.total + C);
  const withDms = layoutFor(mesh, K, ...new Array(28), false, true);
  assert.equal(withDms.PH.DMS, plain.PH.total);
  assert.equal(withDms.PH.DMSTAU, plain.PH.total + K * C);
  assert.equal(withDms.PH.total, plain.PH.total + (K + 1) * C);

  const sigmaMid = Float64Array.from({ length: levels.length - 1 }, (_, k) => 0.5 * (levels[k] + levels[k + 1]));
  const physBase = {
    ...PHYSICS_DEFAULTS,
    R: R_DRY,
    kTop: 10,
    stratusLayer: nearestLayer(sigmaMid, PHYSICS_DEFAULTS.stratusSigma),
    stabilityLayer: nearestLayer(sigmaMid, STABILITY_SIGMA),
    longwaveTable: longwaveTableFor(levels, PHYSICS_DEFAULTS.longwaveLines),
    iceTransfer: iceExchangeOptions(DEFAULT_ICE_EXCHANGE),
  };
  const physOff = { ...physBase, oceanBiology: false, marineDms: false };
  assert.equal(physicsConstants(physBase), physicsConstants(physOff));
  assert.equal(physicsFunctions(physBase), physicsFunctions(physOff));
  assert.equal(layeredPass(physBase, false), layeredPass(physOff, false));
  assert.deepEqual(prognosticAerosolKernels(physBase), prognosticAerosolKernels(physOff));
  const offCode = physicsConstants(physBase) + physicsFunctions(physBase) + prognosticAerosolKernels(physBase).aerosolAdvect + prognosticAerosolKernels(physBase).aerosolColumn;
  assert.ok(!/PH_CHL|PH_DMS|PH_DMSTAU|colDms|tauDms/.test(offCode));

  const physDms = { ...physBase, aerosolDroplet: true, marineDms: true, oceanBiology: true };
  assert.ok(physicsFunctions(physDms).includes('PH_DMSTAU'));
  assert.ok(prognosticAerosolKernels(physDms).aerosolAdvect.includes('PH_DMS'));
  assert.ok(prognosticAerosolKernels(physDms).aerosolColumn.includes('PH_CHL'));
  assert.ok(prognosticAerosolKernels(physDms).aerosolColumn.includes('PH_DMSTAU'));
  const physStandalone = { ...physBase, marineDms: true, oceanBiology: false };
  assert.ok(!prognosticAerosolKernels(physStandalone).aerosolColumn.includes('PH_CHL'));
  assert.ok(PROGNOSTIC_AEROSOL.dmsEmission === 8.0e-14 && PROGNOSTIC_AEROSOL.dmsMec === 5000);
  assert.ok(transmitted(10, 'IB') > 0);
});

test('Ekman pumping recharges surface nutrients under equatorial easterly trade winds and stays zero in downwelling gyres', () => {
  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells, E = mesh.nEdges;
  const runWithTrades = (tauEast) => {
    const ocean = createOcean(mesh, { everySteps: 1, biology: true, shelfMelt: false, iceDrift: false });
    const surfaceT = new Float64Array(C).fill(293.15);
    const ice = new Float64Array(C);
    ocean.useShortwave(new Float64Array(C).fill(220));
    ocean.initialize(surfaceT, ice);
    for (let i = 0; i < C; i++) {
      let z = 0;
      for (let k = 0; k < ocean.layers; k++) {
        const n = k * C + i, hk = ocean.h[n];
        const t = z + 0.5 * hk < 50 ? 293.15 : 291.5;
        ocean.Q[n] = hk * t;
        ocean.W[n] = hk * 35;
        z += hk;
      }
      ocean.nutrients[i] = 0.015;
      ocean.chlorophyll[i] = 0.06;
    }
    const stress = new Float64Array(E);
    for (let e = 0; e < E; e++) {
      const a = mesh.cellsOnEdge[2 * e], b = mesh.cellsOnEdge[2 * e + 1];
      const lat = 0.5 * (mesh.latCell[a] + mesh.latCell[b]);
      const lon = Math.atan2(Math.sin(mesh.lonCell[a]) + Math.sin(mesh.lonCell[b]), Math.cos(mesh.lonCell[a]) + Math.cos(mesh.lonCell[b]));
      const ex = -Math.sin(lon), ey = Math.cos(lon);
      const tauZonal = tauEast * Math.cos(3 * lat);
      stress[e] = tauZonal * (ex * mesh.nEdge[3 * e] + ey * mesh.nEdge[3 * e + 1]);
    }
    ocean.readSurface(surfaceT, ice);
    ocean.setStress(stress, ice);
    for (let s = 0; s < 120; s++) ocean.columnPhysics(21600);
    let eqN = 0, eqC = 0, eqCount = 0, gyreN = 0, gyreC = 0, gyreCount = 0;
    for (let i = 0; i < C; i++) {
      const deg = Math.abs(mesh.latCell[i] * 180 / Math.PI);
      if (deg < 5) { eqN += ocean.nutrients[i]; eqC += ocean.chlorophyll[i]; eqCount++; }
      else if (deg > 22 && deg < 34) { gyreN += ocean.nutrients[i]; gyreC += ocean.chlorophyll[i]; gyreCount++; }
    }
    return { eqN: eqN / eqCount, eqC: eqC / eqCount, gyreN: gyreN / gyreCount, gyreC: gyreC / gyreCount };
  };
  const calm = runWithTrades(0);
  const trades = runWithTrades(-0.12);
  assert.ok(trades.eqC > 1.5 * calm.eqC, `equatorial trades should boost chl: ${trades.eqC} vs ${calm.eqC}`);
  assert.ok(trades.eqN > 1.5 * calm.eqN, `equatorial trades should recharge nutrients: ${trades.eqN} vs ${calm.eqN}`);
  assert.ok(trades.eqC > 1.8 * trades.gyreC, `equatorial upwelling (${trades.eqC}) >> subtropical downwelling gyre (${trades.gyreC})`);
});

test('continental-shelf nutrient recycling decays monotonically with depth and cuts off sharply at 350 m', () => {
  assert.equal(MARINE_BIOLOGY.shelfMinDepth, 50.0);
  assert.equal(MARINE_BIOLOGY.shelfMaxDepth, 350.0);
  assert.equal(MARINE_BIOLOGY.shelfSupplyDays, 20.0);
  assert.equal(MARINE_BIOLOGY.riverHalfMmPerDay, 30.0);
  assert.equal(MARINE_BIOLOGY.riverSupplyDays, 6.0);
  assert.equal(MARINE_BIOLOGY.riverPlumeWeight, 0.25);

  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells;
  const bathymetry = new Float64Array(C).fill(4000);
  bathymetry[0] = 80;
  bathymetry[1] = 200;
  bathymetry[2] = 360;
  bathymetry[3] = 4000;
  const ocean = createOcean(mesh, {
    bathymetry,
    everySteps: 1,
    biology: true,
    shelfMelt: false,
    iceDrift: false,
    backgroundLatitude: 'uniform',
    backgroundDiffusivity: 0,
    lmd94Viscosity: 0,
  });
  const surfaceT = new Float64Array(C).fill(295.15);
  const ice = new Float64Array(C);
  ocean.useShortwave(new Float64Array(C).fill(240));
  ocean.initialize(surfaceT, ice);
  for (let i = 0; i < C; i++) {
    for (let k = 0; k < ocean.layers; k++) {
      const n = k * C + i, hk = ocean.h[n];
      ocean.Q[n] = hk * 295.15;
      ocean.W[n] = hk * (k < 5 ? 34.0 : 36.0);
    }
    ocean.nutrients[i] = 0.02;
    ocean.chlorophyll[i] = 0.06;
  }
  ocean.readSurface(surfaceT, ice);
  ocean.setStress(new Float64Array(mesh.nEdges), ice);
  for (let s = 0; s < 80; s++) ocean.columnPhysics(21600);

  assert.ok(ocean.nutrients[0] > ocean.nutrients[1], `80 m N (${ocean.nutrients[0]}) > 200 m N (${ocean.nutrients[1]})`);
  assert.ok(ocean.nutrients[1] > ocean.nutrients[2], `200 m N (${ocean.nutrients[1]}) > 360 m N (${ocean.nutrients[2]})`);
  assert.ok(ocean.chlorophyll[0] > ocean.chlorophyll[1], `80 m chl (${ocean.chlorophyll[0]}) > 200 m chl (${ocean.chlorophyll[1]})`);
  assert.ok(ocean.chlorophyll[1] > ocean.chlorophyll[2], `200 m chl (${ocean.chlorophyll[1]}) > 360 m chl (${ocean.chlorophyll[2]})`);
  assert.ok(ocean.chlorophyll[0] > 2.0 * ocean.chlorophyll[3], `80 m shelf chl (${ocean.chlorophyll[0]}) >> 4000 m open ocean (${ocean.chlorophyll[3]})`);
  assert.equal(ocean.nutrients[2], ocean.nutrients[3]);
  assert.equal(ocean.chlorophyll[2], ocean.chlorophyll[3]);
});

test('river discharge boosts coastal mouth and 1-ring plume while excluding ice calving and oceanic P-E rain', () => {
  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells;
  const geo = createGeography(mesh, topography);
  const outlet = runoffOutlets(mesh, geo);
  let landJ = -1, mouth = -1, plumeCell = -1, farCell = -1;
  for (let j = 0; j < C; j++) {
    if (!geo.land[j] || outlet[j] < 0 || geo.land[outlet[j]]) continue;
    const mCell = outlet[j];
    let pCell = -1;
    const nbrs = new Set([mCell]);
    for (let m = 0; m < mesh.nEdgesOnCell[mCell]; m++) {
      const nb = mesh.cellsOnCell[mesh.maxEdges * mCell + m];
      nbrs.add(nb);
      if (!geo.land[nb] && pCell < 0) pCell = nb;
    }
    if (pCell >= 0) {
      for (let i = 0; i < C; i++) {
        if (!geo.land[i] && !nbrs.has(i)) { farCell = i; break; }
      }
      if (farCell >= 0) { landJ = j; mouth = mCell; plumeCell = pCell; break; }
    }
  }
  assert.ok(landJ >= 0 && mouth >= 0 && plumeCell >= 0 && farCell >= 0);

  const runScenario = ({ landRunoff = 0, landDischarge = 0, oceanRain = 0 }) => {
    const ocean = createOcean(mesh, {
      geography: geo,
      everySteps: 1,
      biology: true,
      shelfMelt: false,
      iceDrift: false,
      backgroundLatitude: 'uniform',
      backgroundDiffusivity: 0,
    });
    const surfaceT = new Float64Array(C).fill(295.15);
    const ice = new Float64Array(C);
    const flux = new Float64Array(C);
    ocean.useShortwave(new Float64Array(C).fill(240));
    ocean.initialize(surfaceT, ice);
    for (let i = 0; i < C; i++) {
      if (!ocean.cellOcean[i]) continue;
      for (let k = 0; k < ocean.layers; k++) {
        const n = k * C + i, hk = ocean.h[n];
        ocean.Q[n] = hk * 295.15;
        ocean.W[n] = hk * (k < 5 ? 34.0 : 36.0);
      }
      ocean.nutrients[i] = 0.02;
      ocean.chlorophyll[i] = 0.06;
    }
    const evap = new Float64Array(C);
    const rain = new Float64Array(C).fill(oceanRain);
    const runoff = new Float64Array(C);
    const discharge = new Float64Array(C);
    runoff[landJ] = landRunoff;
    discharge[landJ] = landDischarge;
    ocean.readSurface(surfaceT, ice);
    ocean.setStress(new Float64Array(mesh.nEdges), ice);
    let riverBeforeClear = 0, riverAfterClear = 0;
    for (let s = 0; s < 60; s++) {
      ocean.accumulate(evap, rain, 21600, runoff, discharge);
      if (s === 0) riverBeforeClear = ocean.river[mouth];
      ocean.columnPhysics(21600);
      ocean.writeSurface(surfaceT, flux, 21600);
      if (s === 0) riverAfterClear = ocean.river[mouth];
    }
    return {
      mouthN: ocean.nutrients[mouth],
      mouthC: ocean.chlorophyll[mouth],
      plumeN: ocean.nutrients[plumeCell],
      plumeC: ocean.chlorophyll[plumeCell],
      farN: ocean.nutrients[farCell],
      farC: ocean.chlorophyll[farCell],
      riverBeforeClear,
      riverAfterClear,
    };
  };

  const base = runScenario({});
  const river = runScenario({ landRunoff: 20 });
  const calving = runScenario({ landRunoff: 20, landDischarge: 20 });
  const rainOnly = runScenario({ oceanRain: 50 });

  assert.ok(river.riverBeforeClear > 0);
  assert.equal(river.riverAfterClear, 0);
  assert.ok(river.mouthN > river.plumeN && river.plumeN > river.farN, `river N decay: mouth=${river.mouthN} plume=${river.plumeN} far=${river.farN}`);
  assert.ok(river.mouthC > river.plumeC && river.plumeC > river.farC, `river chl decay: mouth=${river.mouthC} plume=${river.plumeC} far=${river.farC}`);
  assert.ok(river.mouthC > 2.5 * base.mouthC, `mouth chl ${river.mouthC} vs base ${base.mouthC}`);
  assert.ok(river.plumeC > 1.3 * base.plumeC, `1-ring plume chl ${river.plumeC} vs base ${base.plumeC}`);
  assert.equal(river.farN, base.farN);
  assert.equal(river.farC, base.farC);
  assert.equal(calving.riverBeforeClear, 0);
  assert.equal(calving.mouthN, base.mouthN);
  assert.equal(calving.mouthC, base.mouthC);
  assert.equal(calving.plumeN, base.plumeN);
  assert.equal(calving.plumeC, base.plumeC);
  assert.equal(rainOnly.riverBeforeClear, 0);
  assert.equal(rainOnly.mouthN, base.mouthN);
  assert.equal(rainOnly.mouthC, base.mouthC);
  assert.equal(rainOnly.farN, base.farN);
  assert.equal(rainOnly.farC, base.farC);
});
