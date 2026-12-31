import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { createSigmaCore, sigmaInterfaces, R_DRY } from '../js/dynamics/sigmaCore.module.js';
import { createMoistPhysics, MOIST_DEFAULTS, SUNDQVIST_LCRIT, saturationHumidity } from '../js/physics/moist.module.js';
import { createRadiation, nearestLayer, STABILITY_SIGMA } from '../js/physics/radiation.module.js';
import { createOcean, ICEBERG_MELT, icebergWeights, SALT_REFERENCE, LAYER_DENSITIES, LAYER_SALINITIES } from '../js/ocean/layered.module.js';
import { HYBRID_LAYERS } from '../js/ocean/column.module.js';
import { labelTemperature } from '../js/ocean/seawater.module.js';
import { FREEZING_POINT, iceExchangeOptions, DEFAULT_ICE_EXCHANGE } from '../js/physics/ice.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography, createGeography, encodeLandIce, decodeLandIce } from '../js/geography.module.js';
import { AEROSOL_FIELD, AEROSOL_FIELDS, TWOMEY_DROPLET, DMS_TWOMEY, aerosolDropletRadius, aerosolComponents } from '../js/aerosol.module.js';
import { layoutFor, PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import { physicsConstants, physicsFunctions, PHYSICS_KERNELS, layeredPass, bergeronRain, cloudIceRain, sundqvistRain } from '../js/gpu/physics.gpu.js';
import { oceanKernels, OCEAN_DEFAULTS } from '../js/gpu/layeredOcean.gpu.js';
import { longwaveTableFor } from '../js/physics/longwave.module.js';
import { withIceRecords } from '../js/snapshots.module.js';

function antarcticShelfSetup() {
  const rows = 90, cols = 180, points = 225, deg = 180 / Math.PI;
  const zone = (lat) => (lat < -76 ? 'grounded' : lat < -70 ? 'shelf' : 'sea');
  const raster = syntheticTopography(rows, cols, (lat) => ({ grounded: 500, shelf: 50, sea: -4000 })[zone(lat * deg)]);
  const pixels = (f) => Array.from({ length: rows * cols }, (_, n) => { const lat = 90 - (Math.floor(n / cols) + 0.5) * 180 / rows; return f(zone(lat)); });
  const count = pixels((z) => (z === 'sea' ? 0 : points));
  const index = Uint32Array.from(Array.from(count.keys()).filter((p) => count[p] > 0));
  const take = (Kind, arr) => Kind.from(index, (p) => arr[p]);
  const ice = decodeLandIce(encodeLandIce({
    rows, cols, points, index,
    count: take(Uint8Array, count),
    floating: take(Uint8Array, pixels((z) => (z === 'shelf' ? points : 0))),
    thickness: take(Uint16Array, pixels((z) => (z === 'grounded' ? 1500 : z === 'shelf' ? 400 : 0))),
    floatThickness: take(Uint16Array, pixels((z) => (z === 'shelf' ? 400 : 0))),
    floatSurface: take(Uint16Array, pixels((z) => (z === 'shelf' ? 50 : 0))),
    floatBed: take(Int16Array, pixels((z) => (z === 'shelf' ? -800 : 0))),
  }));
  return { raster, options: { landBridges: {}, seaStraits: {}, landIce: ice } };
}

const topography = syntheticTopography(90, 180, (lat, lon) => ((Math.cos(lon) > 0 && Math.abs(lat) < 0.9) || lat < -1.26 ? 300 : -4000));

function makeGpuPhys(extra = {}) {
  const levels = sigmaInterfaces('bl48');
  const sigmaMid = Float64Array.from({ length: levels.length - 1 }, (_, k) => 0.5 * (levels[k] + levels[k + 1]));
  return {
    ...PHYSICS_DEFAULTS,
    R: R_DRY,
    kTop: 10,
    stratusLayer: nearestLayer(sigmaMid, PHYSICS_DEFAULTS.stratusSigma),
    stabilityLayer: nearestLayer(sigmaMid, STABILITY_SIGMA),
    longwaveTable: longwaveTableFor(levels, PHYSICS_DEFAULTS.longwaveLines),
    iceTransfer: iceExchangeOptions(DEFAULT_ICE_EXCHANGE),
    ...extra,
  };
}

function makeOceanKernelOpts(extra = {}) {
  const table = HYBRID_LAYERS;
  const L = table.K;
  const rho = Array.from(table.densities);
  const labelS = rho.map((r) => { const j = LAYER_DENSITIES.indexOf(r); return j >= 0 ? LAYER_SALINITIES[j] : OCEAN_DEFAULTS.referenceS; });
  const labelT = rho.map((r, k) => Math.max(FREEZING_POINT, labelTemperature(r, labelS[k])));
  const C = 16, E = 48, V = 32;
  const OS = { OH: 0, OU: L * C, OQ: L * (C + E), OW: L * (2 * C + E), total: L * (3 * C + E) };
  const OD = {
    FLUX: 0, HEDGE: 100, AVORT: 200, QE: 300, DIVS: 400, BUOY: 500, GRADETA: 516, SLOW: 564, DEPTHEDGE: 612,
    ETA: 660, FRESH: 676, PREVT0: 692, PREVVOL: 708, ICED: 724, HEATIN: 740, SALTIN: 756, STRESS: 772,
    SURFT: 820, SURFICE: 836, SURFCONC: 852, T0: 868, S0: 884, RAINSEEN: 900, EMASK: 916, CMASK: 964,
    BATH: 980, FEDGE: 996, RUNOFFSEEN: 1044, DISCHARGESEEN: 1060, CALVED: 1076, DRAINSTART: 1092, DRAINCELL: 1109, DRAINW: 1125,
    EDDYK: 1141, PR: 1189, MIXED: 1289, BLD: 1305, DRIED: 1321, FCELL: 1337, SILL: 1353, SHELF: 1401,
    DRAFT: 1417, LOAD: 1433, LOADT: 1449, LOADS: 1465, LIQUIDUS: 1481, MELT: 1497, MELTSUM: 1513, DRAW: 1529,
    POOLS: 1545, UPWM: 1557, BEY: 1657, BED: 1753, MLED: 1849, MLEH: 1865, MLEB: 1881, MLEU: 1897, MLESCALE: 1913,
    BACKK: 1961, ISOK: 1977, HELD: 2077,
    ...(extra.bergActive ? { BERG: 2093 } : {}),
  };
  const B = { BCUR: 2200, BK1: 2264, BK2: 2328, BK3: 2392, BTRIALA: 2456, BTRIALB: 2520, BAVG: 2584 };
  return {
    ...OCEAN_DEFAULTS,
    table, L, C, E, V, OS, OD, B, rho, labelT, labelS, nu4: 1e10, omega: 7.2921e-5,
    restrat: null, plume: null, iso: null, isoCount: table.fixed, implicitStress: true, virtualAir: true,
    drift: null, lakes: false, seaFlow: false, iceTransfer: iceExchangeOptions(DEFAULT_ICE_EXCHANGE),
    ...extra,
  };
}

test('option validation, defaults, snapshots forwarding, CPU bit-identity, and exact WGSL string equality', () => {
  assert.equal(MOIST_DEFAULTS.autoconversionLaw, 'linear');
  assert.equal(PHYSICS_DEFAULTS.autoconversionLaw, 'linear');
  assert.equal(PHYSICS_DEFAULTS.dmsTwomey, false);
  assert.equal(OCEAN_DEFAULTS.icebergMelt, false);
  assert.equal(SUNDQVIST_LCRIT, 3e-4);
  assert.deepEqual(DMS_TWOMEY, { dmsWeight: 8.0, seaMinRadius: 8.5 });
  assert.equal(ICEBERG_MELT.fraction, 0.85);
  assert.equal(ICEBERG_MELT.coastalFraction, 0.15);

  const mesh = buildMesh(new Grid(8));
  const core = createSigmaCore(mesh, { levels: sigmaInterfaces('bl48') });
  assert.throws(() => createMoistPhysics(mesh, core, { autoconversionLaw: 'cubic' }), /autoconversionLaw/);
  assert.throws(() => createModel(mesh, { ocean: false, moist: { autoconversionLaw: 'bad' } }), /autoconversionLaw/);
  assert.throws(() => createRadiation(mesh, core, { dmsTwomey: 'yes' }), /dmsTwomey/);
  assert.throws(() => createRadiation(mesh, core, { aerosol: 'prognostic', marineDms: true, aerosolDroplet: false, dmsTwomey: true }), /dmsTwomey/);
  assert.throws(() => createRadiation(mesh, core, { aerosol: 'prognostic', marineDms: false, aerosolDroplet: true, dmsTwomey: true }), /dmsTwomey/);
  assert.throws(() => createModel(mesh, { ocean: false, radiation: { aerosol: 'prognostic', dmsTwomey: true } }), /dmsTwomey/);
  assert.throws(() => createOcean(mesh, { icebergMelt: 'yes' }), /icebergMelt/);
  assert.throws(() => createOcean(mesh, { icebergMelt: 1 }), /icebergMelt/);

  assert.throws(() => physicsConstants(makeGpuPhys({ autoconversionLaw: 'other' })), /autoconversionLaw/);
  assert.throws(() => physicsConstants(makeGpuPhys({ dmsTwomey: 1 })), /dmsTwomey/);
  assert.throws(() => physicsConstants(makeGpuPhys({ aerosol: 'prognostic', marineDms: true, aerosolDroplet: false, dmsTwomey: true })), /dmsTwomey/);
  assert.throws(() => physicsConstants(makeGpuPhys({ aerosol: 'prognostic', marineDms: false, aerosolDroplet: true, dmsTwomey: true })), /dmsTwomey/);

  const forwarded = withIceRecords({}, { given: { ocean: { icebergMelt: true } } });
  assert.equal(forwarded.ocean.icebergMelt, true);
  const untouched = withIceRecords({}, { given: { ocean: {} } });
  assert.equal('icebergMelt' in untouched.ocean, false);

  const runCpu = (extra) => {
    const m = createModel(mesh, {
      topography,
      levels: sigmaInterfaces('bl48'),
      ocean: { everySteps: 1, iceDrift: false, ...extra.ocean },
      radiation: { ...extra.radiation },
      moist: { ...extra.moist },
    });
    initializeState(m, {}).forEach((a, k) => m.state[k].set(a));
    for (let i = 0; i < mesh.nCells; i++) if (m.geography.land[i]) m.state[6][i] = 0;
    m.ocean.initialize(m.state[3], m.state[6]);
    for (let s = 0; s < 2; s++) m.step(1350);
    return m;
  };
  const defModel = runCpu({ moist: {}, radiation: {}, ocean: {} });
  const offModel = runCpu({ moist: { autoconversionLaw: 'linear' }, radiation: { dmsTwomey: false }, ocean: { icebergMelt: false } });
  for (let a = 0; a < defModel.state.length; a++) {
    assert.equal(Buffer.compare(Buffer.from(defModel.state[a].buffer), Buffer.from(offModel.state[a].buffer)), 0, `state[${a}] bit-identical`);
  }
  assert.equal(Buffer.compare(Buffer.from(defModel.ocean.Q.buffer), Buffer.from(offModel.ocean.Q.buffer)), 0);
  assert.equal(Buffer.compare(Buffer.from(defModel.ocean.W.buffer), Buffer.from(offModel.ocean.W.buffer)), 0);
  assert.equal(offModel.ocean.bergWeight, null);

  const plainLayout = layoutFor(mesh, 8);
  assert.deepEqual(layoutFor(mesh, 8, ...new Array(28), false, false).PH, plainLayout.PH);

  const basePhys = makeGpuPhys({});
  const offPhys = makeGpuPhys({ autoconversionLaw: 'linear', dmsTwomey: false });
  assert.equal(physicsConstants(basePhys), physicsConstants(offPhys));
  assert.equal(physicsFunctions(basePhys), physicsFunctions(offPhys));
  assert.equal(layeredPass(basePhys, false), layeredPass(offPhys, false));

  const dmsBase = makeGpuPhys({ aerosol: 'prognostic', aerosolDroplet: true, marineDms: true });
  const dmsOff = makeGpuPhys({ aerosol: 'prognostic', aerosolDroplet: true, marineDms: true, dmsTwomey: false });
  const dmsOn = makeGpuPhys({ aerosol: 'prognostic', aerosolDroplet: true, marineDms: true, dmsTwomey: true });
  assert.equal(physicsFunctions(dmsBase), physicsFunctions(dmsOff));
  assert.ok(physicsFunctions(dmsOn).includes('8.0 * dmsTau'));
  assert.ok(physicsFunctions(dmsOn).includes('8.5, 15.0'));
  assert.ok(!physicsFunctions(dmsOff).includes('8.0 * dmsTau'));

  const rainBf = bergeronRain(PHYSICS_KERNELS.adjustRain, 'inp');
  const rainSqBf = sundqvistRain(rainBf);
  assert.ok(rainSqBf.includes('uniformCover(qc, uniformWidth(cloudSat(temperature, sqP), sqP, pi))'));
  assert.ok(rainSqBf.includes('(bergeron / lifetime) * (1.0 - exp(-(sqR * sqR)))'));
  const rainMem = cloudIceRain(PHYSICS_KERNELS.adjustRain, basePhys);
  const rainSqMem = sundqvistRain(rainMem);
  assert.ok(rainSqMem.includes('uniformCover(qc, uniformWidth(cloudSat(sqT, sqP), sqP, pi))'));
  assert.ok(rainSqMem.includes('(1.0 / lifetime) * (1.0 - exp(-(sqR * sqR)))'));

  const ocBase = oceanKernels(makeOceanKernelOpts({}));
  const ocOff = oceanKernels(makeOceanKernelOpts({ icebergMelt: false, bergActive: false }));
  assert.equal(ocBase.head, ocOff.head);
  assert.equal(ocBase.oShelfBudget, ocOff.oShelfBudget);
  assert.equal(ocBase.oShelfCalving, ocOff.oShelfCalving);
  assert.equal(ocBase.oSalt, ocOff.oSalt);
  assert.ok(!ocBase.head.includes('O_BERG'));

  const ocOn = oceanKernels(makeOceanKernelOpts({ icebergMelt: true, bergActive: true }));
  assert.equal(ocBase.oShelfBudget, ocOn.oShelfBudget);
  assert.ok(ocOn.head.includes('O_BERG'));
  assert.ok(ocOn.oShelfCalving.includes('O_BERG') && ocOn.oShelfCalving.includes('0.85') && ocOn.oShelfCalving.includes('0.15'));
  assert.ok(ocOn.oSalt.includes('O_BERG') && ocOn.oSalt.includes('0.85') && ocOn.oSalt.includes('0.15'));
});

test('autoconversionLaw sundqvist strongly preserves thin liquid clouds while draining thick clouds in both ramp and memory phases', () => {
  const mesh = buildMesh(new Grid(16));
  const core = createSigmaCore(mesh, { levels: sigmaInterfaces('bl48') });
  const { K, C, dSigma, sigmaMid, cp, g, exnerLayer } = core.diagnostics;

  const runColumn = ({ autoconversionLaw, iceDeposition, qcValue, tempK }) => {
    const moist = createMoistPhysics(mesh, core, {
      autoconversionLaw,
      iceDeposition,
      bergeronAutoconversion: !iceDeposition,
      bergeronScaling: 'temperature',
      iceFall: iceDeposition ? 2.5 : null,
      stratiformLifetime: null,
      autoconversionFloor: 'none',
      rainEvaporation: 0,
      stratocumulusInversion: null,
      condensation: 'uniform',
      boundaryCondensation: 'uniform',
      iceSaturation: true,
    });
    const pi = new Float64Array(C).fill(100000);
    const theta = new Float64Array(K * C);
    const q = new Float64Array(K * C);
    const qc = new Float64Array(K * C);
    const kCloud = K - 10;
    for (let k = 0; k < K; k++) {
      const p = pi[0] * sigmaMid[k];
      const ex = Math.pow(p / 1e5, 287.05 / 1004);
      const T = k === kCloud ? tempK : 275 + (k - kCloud) * 0.5;
      theta[k * C] = T / ex;
      q[k * C] = k === kCloud ? saturationHumidity(T, p) : 0.4 * saturationHumidity(T, p);
      qc[k * C] = k === kCloud ? qcValue : 0;
    }
    core.diagnoseColumn(0, pi, theta, q, qc);
    if (iceDeposition) {
      moist.cloudIceShare.fill(0);
      moist.cloudIceShare[kCloud * C] = 0;
    }
    let waterBefore = 0, enthalpyBefore = 0;
    for (let k = 0; k < K; k++) {
      const idx = k * C, mass = pi[0] * dSigma[k] / g;
      waterBefore += mass * (q[idx] + qc[idx]);
      enthalpyBefore += mass * (cp * theta[idx] * exnerLayer[idx] + moist.latentHeat * q[idx]);
    }
    const rain = moist.autoconvertColumn(0, pi, theta, q, qc, 900);
    let waterAfter = 0, enthalpyAfter = 0;
    for (let k = 0; k < K; k++) {
      const idx = k * C, mass = pi[0] * dSigma[k] / g;
      waterAfter += mass * (q[idx] + qc[idx]);
      enthalpyAfter += mass * (cp * theta[idx] * exnerLayer[idx] + moist.latentHeat * q[idx]);
    }
    assert.ok(Math.abs(waterAfter + rain - waterBefore) <= 1e-12 * waterBefore);
    assert.ok(Math.abs(enthalpyAfter - enthalpyBefore) <= 1e-12 * enthalpyBefore);
    return { rain, qcLeft: qc[kCloud * C], converted: qcValue - qc[kCloud * C] };
  };

  for (const iceDeposition of [false, true]) {
    for (const thinQc of [3e-5, 5e-5, 6e-5]) {
      const lin = runColumn({ autoconversionLaw: 'linear', iceDeposition, qcValue: thinQc, tempK: 274 });
      const sq = runColumn({ autoconversionLaw: 'sundqvist', iceDeposition, qcValue: thinQc, tempK: 274 });
      assert.ok(sq.rain > 0 && sq.rain < lin.rain * 0.25, `iceDeposition=${iceDeposition} thin qc=${thinQc}: sq=${sq.rain} vs lin=${lin.rain}`);
      assert.ok(sq.qcLeft > lin.qcLeft, `iceDeposition=${iceDeposition} thin cloud preserved`);
    }

    const thickLin = runColumn({ autoconversionLaw: 'linear', iceDeposition, qcValue: 4e-4, tempK: 274 });
    const thickSq = runColumn({ autoconversionLaw: 'sundqvist', iceDeposition, qcValue: 4e-4, tempK: 274 });
    assert.ok(thickSq.rain > 0.75 * thickLin.rain, `iceDeposition=${iceDeposition} thick cloud drains strongly: sq=${thickSq.rain} vs lin=${thickLin.rain}`);
    assert.ok(thickSq.converted > 0.35 * 4e-4, `thick cloud loses substantial condensate`);
  }
});

test('dmsTwomey drops marine droplet radius toward 8.5-9.5 um under high DMS while leaving zero-DMS cells unchanged', () => {
  const C = 4;
  const f = new Float32Array(AEROSOL_FIELDS * C);
  const setCell = (i, fine, coarse, coarseAbs = 0.003) => {
    f[AEROSOL_FIELD.fineDepth * C + i] = fine;
    f[AEROSOL_FIELD.coarseDepth * C + i] = coarse;
    f[AEROSOL_FIELD.coarseAbsorption * C + i] = coarseAbs;
  };
  setCell(0, 0.005, 0.025);
  setCell(1, 0.014, 0.040);
  setCell(2, 0.014, 0.080);
  setCell(3, 0.050, 0.030, 0.085);

  const rZeroOff = aerosolDropletRadius(f, C, 0, false, 11.8, 0, false);
  const rZeroOn = aerosolDropletRadius(f, C, 0, false, 11.8, 0, true);
  assert.equal(rZeroOn, rZeroOff);
  assert.equal(aerosolDropletRadius(f, C, 0, false, 11.8, 0), rZeroOff);

  const rModOff = aerosolDropletRadius(f, C, 1, false, 11.8, 0.009, false);
  const rModOn = aerosolDropletRadius(f, C, 1, false, 11.8, 0.009, true);
  assert.ok(rModOn >= 8.5 && rModOn <= 9.5, `moderate salt + high DMS droplet radius ${rModOn}`);
  assert.ok(rModOn < rModOff - 1.2, `dmsTwomey shrinks droplets significantly: ${rModOff} -> ${rModOn}`);

  const rHighOff = aerosolDropletRadius(f, C, 2, false, 11.8, 0.009, false);
  const rHighOn = aerosolDropletRadius(f, C, 2, false, 11.8, 0.009, true);
  assert.equal(rHighOff, TWOMEY_DROPLET.seaRange[0]);
  assert.equal(rHighOn, DMS_TWOMEY.seaMinRadius);

  const rLandOff = aerosolDropletRadius(f, C, 3, true, 11.8, 0.009, false);
  const rLandOn = aerosolDropletRadius(f, C, 3, true, 11.8, 0.009, true);
  assert.ok(rLandOn <= rLandOff && rLandOn >= TWOMEY_DROPLET.landRange[0]);

  const fine = f.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C);
  const coarse = f.subarray(AEROSOL_FIELD.coarseDepth * C, (AEROSOL_FIELD.coarseDepth + 1) * C);
  const coarseAbs = f.subarray(AEROSOL_FIELD.coarseAbsorption * C, (AEROSOL_FIELD.coarseAbsorption + 1) * C);
  const dms = Float32Array.of(0, 0.009, 0.009, 0);
  const partsOff = aerosolComponents(fine, coarse, coarseAbs, C, null, { dms, dmsTwomey: false });
  const partsOn = aerosolComponents(fine, coarse, coarseAbs, C, null, { dms, dmsTwomey: true });
  assert.equal(partsOn.dropletRadius[0], partsOff.dropletRadius[0]);
  assert.ok(Math.abs(partsOn.dropletRadius[1] - rModOn) < 1e-5);
  assert.ok(Math.abs(partsOn.dropletRadius[2] - rHighOn) < 1e-5);

  const mesh = buildMesh(new Grid(8));
  const radColumn = (dmsTwomey) => {
    const m = createModel(mesh, {
      topography,
      ocean: false,
      levels: sigmaInterfaces('bl48'),
      radiation: { shortwave: 'layered', aerosol: 'prognostic', aerosolDroplet: true, marineDms: true, dmsTwomey, mixedLayerDeck: false },
    });
    initializeState(m, {}).forEach((a, k) => m.state[k].set(a));
    const seaCell = [...Array(mesh.nCells).keys()].find((i) => !m.geography.land[i]);
    const { K, C: nC, dSigma, sigmaMid, exnerLayer, g } = m.core.diagnostics;
    const [pi, theta, , surfaceT, q, qc] = m.state;
    qc.fill(0);
    const kLow = K - 6;
    const idx = kLow * nC + seaCell;
    const p = pi[seaCell] * sigmaMid[kLow];
    const T = 276;
    theta[idx] = T / exnerLayer[idx];
    q[idx] = saturationHumidity(T, p);
    qc[idx] = 0.08 / (pi[seaCell] * dSigma[kLow] / g);
    m.core.diagnoseColumn(seaCell, pi, theta, q, qc);
    m.aerosol.fields.fill(0);
    m.aerosol.fields[AEROSOL_FIELD.fineDepth * nC + seaCell] = 0.014;
    m.aerosol.fields[AEROSOL_FIELD.coarseDepth * nC + seaCell] = 0.040;
    m.aerosol.fields[AEROSOL_FIELD.coarseAbsorption * nC + seaCell] = 0.003;
    m.aerosol.dmsDepth[seaCell] = 0.009;
    m.radiation.column(seaCell, pi[seaCell], theta, surfaceT[seaCell], 5, undefined, { beam: 800, mu: 0.6 }, q[(K - 1) * nC + seaCell], q, qc, 0.06, 0.06, 1, undefined, 1, 500, 0, 500);
    return { reflected: m.radiation.budget.reflectedSolar, absorbed: m.radiation.budget.absorbedSolar };
  };
  const rBase = radColumn(false), rStrong = radColumn(true);
  assert.ok(rStrong.reflected > rBase.reflected + 5, `dmsTwomey brightens marine cloud: reflected ${rBase.reflected} -> ${rStrong.reflected}`);
  assert.ok(rStrong.absorbed < rBase.absorbed - 5);
});

test('ocean.icebergMelt distributes 85% of net southern calving across -72..-54 deep open ocean and conserves global salt and enthalpy to machine precision', () => {
  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells;
  const { raster, options } = antarcticShelfSetup();
  const geoWithShelves = createGeography(mesh, raster, { ...options, iceShelves: 'cavity' });
  const geoPlain = createGeography(mesh, topography, {});

  for (const [label, geography, shelfMelt, saltTiming] of [
    ['plain-before', geoPlain, false, 'before'],
    ['plain-after', geoPlain, false, 'after'],
    ['cavity-before', geoWithShelves, true, 'before'],
    ['cavity-after', geoWithShelves, true, 'after'],
  ]) {
    const ocOff = createOcean(mesh, { geography, everySteps: 1, iceDrift: false, shelfMelt, saltTiming, icebergMelt: false });
    const ocOn = createOcean(mesh, { geography, everySteps: 1, iceDrift: false, shelfMelt, saltTiming, icebergMelt: true });

    let weightNorm = 0, beltCount = 0;
    for (let i = 0; i < C; i++) {
      const latDeg = mesh.latCell[i] * 180 / Math.PI;
      const inBelt = ocOn.cellOcean[i] && !(geography.cavity && geography.cavity[i]) && latDeg > -72 && latDeg < -54 && ocOn.D[i] > 500;
      if (inBelt) {
        assert.ok(ocOn.bergWeight[i] > 0, `${label}: belt cell ${i} has positive weight`);
        beltCount++;
      } else {
        assert.equal(ocOn.bergWeight[i], 0, `${label}: non-belt cell ${i} has zero weight`);
      }
      weightNorm += mesh.areaCell[i] * ocOn.bergWeight[i];
    }
    assert.ok(beltCount > 5, `${label}: found ${beltCount} iceberg belt cells`);
    assert.ok(Math.abs(weightNorm - 1) < 1e-14, `${label}: normalized weight sum ${weightNorm}`);

    const surfaceT = new Float64Array(C).fill(275.15);
    const ice = new Float64Array(C);
    ocOff.initialize(surfaceT, ice);
    ocOn.initialize(surfaceT, ice);

    const runoff = new Float64Array(C);
    let totalSouthMass = 0, totalNorthMass = 0;
    for (let j = 0; j < C; j++) {
      if (ocOn.cellOcean[j]) continue;
      if (mesh.latCell[j] < -60 * Math.PI / 180) {
        runoff[j] = 10;
        totalSouthMass += mesh.areaCell[j] * runoff[j];
      } else if (mesh.latCell[j] > 20 * Math.PI / 180) {
        runoff[j] = 5;
        totalNorthMass += mesh.areaCell[j] * runoff[j];
      }
    }
    assert.ok(totalSouthMass > 0, `${label}: southern land discharge positive`);

    const totals = (oc) => {
      let salt = 0, enthalpy = 0;
      for (let k = 0; k < oc.layers; k++) {
        for (let i = 0; i < C; i++) {
          const n = k * C + i;
          salt += mesh.areaCell[i] * oc.W[n];
          enthalpy += mesh.areaCell[i] * oc.Q[n] * oc.rhoCp;
        }
      }
      return { salt, enthalpy };
    };

    const beforeOff = totals(ocOff);
    const beforeOn = totals(ocOn);
    const wBeforeOff = Float64Array.from(ocOff.W);
    const qBeforeOff = Float64Array.from(ocOff.Q);
    const wBeforeOn = Float64Array.from(ocOn.W);
    const qBeforeOn = Float64Array.from(ocOn.Q);

    ocOff.accumulate(null, null, 3600, runoff, runoff);
    ocOn.accumulate(null, null, 3600, runoff, runoff);

    let southDischarged = 0, northDischarged = 0;
    const coastalOutlets = [];
    for (let i = 0; i < C; i++) {
      if (ocOn.calved[i] > 0) {
        if (mesh.fCell[i] < 0) { southDischarged += mesh.areaCell[i] * ocOn.calved[i]; coastalOutlets.push(i); }
        else northDischarged += mesh.areaCell[i] * ocOn.calved[i];
      }
    }
    assert.ok(southDischarged > 0);

    if (shelfMelt) {
      for (let i = 0; i < C; i++) {
        if (geography.cavity && geography.cavity[i]) {
          ocOff.melted[i] = 2;
          ocOn.melted[i] = 2;
        }
      }
    }

    if (saltTiming === 'before') {
      for (let i = 0; i < C; i++) {
        if (ocOff.fresh[i] !== 0) { ocOff.W[i] = Math.max(0, ocOff.W[i] + SALT_REFERENCE * ocOff.fresh[i] / 1000); ocOff.fresh[i] = 0; }
        if (ocOn.fresh[i] !== 0) { ocOn.W[i] = Math.max(0, ocOn.W[i] + SALT_REFERENCE * ocOn.fresh[i] / 1000); ocOn.fresh[i] = 0; }
      }
      ocOff.shelfAndCalving();
      ocOn.shelfAndCalving();
    } else {
      ocOff.salt();
      ocOff.meltCalved();
      ocOn.salt();
      ocOn.meltCalved();
    }

    const afterOff = totals(ocOff);
    const afterOn = totals(ocOn);

    const expectedSaltDropOff = (SALT_REFERENCE / 1000) * (southDischarged * ocOff.shelfBudget.keep[0] + northDischarged * ocOff.shelfBudget.keep[1]);
    const expectedEnthalpyDropOff = 3.34e5 * (southDischarged * ocOff.shelfBudget.keep[0] + northDischarged * ocOff.shelfBudget.keep[1]);

    let saltDeltaOff = 0, saltDeltaOn = 0, enthalpyDeltaOff = 0, enthalpyDeltaOn = 0;
    for (let k = 0; k < ocOn.layers; k++) {
      for (let i = 0; i < C; i++) {
        const n = k * C + i;
        saltDeltaOff += mesh.areaCell[i] * (wBeforeOff[n] - ocOff.W[n]);
        saltDeltaOn += mesh.areaCell[i] * (wBeforeOn[n] - ocOn.W[n]);
        enthalpyDeltaOff += mesh.areaCell[i] * (qBeforeOff[n] - ocOff.Q[n]) * ocOff.rhoCp;
        enthalpyDeltaOn += mesh.areaCell[i] * (qBeforeOn[n] - ocOn.Q[n]) * ocOn.rhoCp;
      }
    }

    assert.ok(Math.abs(afterOn.salt - afterOff.salt) <= 1e-13 * beforeOn.salt, `${label}: global salt total conserved`);
    assert.ok(Math.abs(afterOn.enthalpy - afterOff.enthalpy) <= 1e-13 * beforeOn.enthalpy, `${label}: global enthalpy total conserved`);
    assert.ok(Math.abs(saltDeltaOn - saltDeltaOff) <= 1e-12 * Math.max(1, expectedSaltDropOff), `${label}: exact salt delta conservation (${saltDeltaOn} vs ${saltDeltaOff})`);
    assert.ok(Math.abs(enthalpyDeltaOn - enthalpyDeltaOff) <= 1e-12 * Math.max(1, expectedEnthalpyDropOff), `${label}: exact enthalpy delta conservation (${enthalpyDeltaOn} vs ${enthalpyDeltaOff})`);
    assert.ok(Math.abs(saltDeltaOn - expectedSaltDropOff) <= 1e-12 * Math.max(1, expectedSaltDropOff), `${label}: salt drop matches net calving`);
    assert.ok(Math.abs(enthalpyDeltaOn - expectedEnthalpyDropOff) <= 1e-12 * Math.max(1, expectedEnthalpyDropOff), `${label}: enthalpy drop matches L_f * net calving`);

    let beltFreshGain = 0, beltCoolGain = 0;
    const nonOutletBelt = [];
    for (let i = 0; i < C; i++) {
      if (ocOn.bergWeight[i] > 0 && !coastalOutlets.includes(i)) {
        nonOutletBelt.push(i);
        beltFreshGain += mesh.areaCell[i] * (ocOff.W[i] - ocOn.W[i]);
        beltCoolGain += mesh.areaCell[i] * (ocOff.Q[i] - ocOn.Q[i]) * ocOn.rhoCp;
      }
    }
    assert.ok(nonOutletBelt.length > 0);
    assert.ok(beltFreshGain > 0, `${label}: iceberg belt receives freshwater dilution`);
    assert.ok(beltCoolGain > 0, `${label}: iceberg belt receives latent heat cooling`);

    const netSouth = ocOn.shelfBudget.keep[0] * southDischarged;
    let totalBergSalt = 0, totalBergHeat = 0;
    for (let i = 0; i < C; i++) {
      if (ocOn.bergWeight[i] > 0 && !coastalOutlets.includes(i)) {
        const m = ICEBERG_MELT.fraction * netSouth * ocOn.bergWeight[i];
        const dW = ocOff.W[i] - ocOn.W[i];
        const dH = (ocOff.Q[i] - ocOn.Q[i]) * ocOn.rhoCp;
        assert.ok(Math.abs(dW - (SALT_REFERENCE / 1000) * m) <= 1e-12 * Math.max(1, ocOff.W[i]));
        assert.ok(Math.abs(dH - 3.34e5 * m) <= 1e-10 * Math.max(1, ocOff.Q[i] * ocOn.rhoCp));
        totalBergSalt += mesh.areaCell[i] * dW;
        totalBergHeat += mesh.areaCell[i] * dH;
      }
    }
    assert.ok(totalBergSalt > 0 && totalBergHeat > 0);
  }

  const shallowBed = Float64Array.from({ length: C }, (_, i) => (geoPlain.land[i] ? 0 : 300));
  const shallowOc = createOcean(mesh, { geography: geoPlain, bathymetry: shallowBed, minimumDepth: 50, everySteps: 1, iceDrift: false, shelfMelt: false, icebergMelt: true });
  for (let i = 0; i < C; i++) assert.equal(shallowOc.bergWeight[i], 0);
  const surfaceT = new Float64Array(C).fill(275.15);
  const ice = new Float64Array(C);
  shallowOc.initialize(surfaceT, ice);
  const shallowOff = createOcean(mesh, { geography: geoPlain, bathymetry: shallowBed, minimumDepth: 50, everySteps: 1, iceDrift: false, shelfMelt: false, icebergMelt: false });
  shallowOff.initialize(surfaceT, ice);
  const runoff = new Float64Array(C);
  for (let j = 0; j < C; j++) if (!shallowOc.cellOcean[j] && mesh.latCell[j] < -60 * Math.PI / 180) runoff[j] = 50;
  shallowOc.accumulate(null, null, 3600, runoff, runoff);
  shallowOff.accumulate(null, null, 3600, runoff, runoff);
  shallowOc.salt(); shallowOc.meltCalved();
  shallowOff.salt(); shallowOff.meltCalved();
  assert.deepEqual(shallowOc.W, shallowOff.W);
  assert.deepEqual(shallowOc.Q, shallowOff.Q);
});
