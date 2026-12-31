import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { R_DRY, sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { createRadiation, STABILITY_SIGMA, nearestLayer } from '../js/physics/radiation.module.js';
import { saturationHumidity, SUBCLOUD_LAYERS } from '../js/physics/moist.module.js';
import {
  createSeaIce, MELT_PONDS, MELT_PONDS_V2, MELTING_POINT, FREEZING_POINT,
  iceExchangeOptions,
} from '../js/physics/ice.module.js';
import { longwaveTableFor } from '../js/physics/longwave.module.js';
import { skinOptions } from '../js/physics/skin.module.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';
import { withIceRecords } from '../js/snapshots.module.js';
import { layoutFor, PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import { physicsConstants, physicsFunctions, physicsKernel, layeredPass } from '../js/gpu/physics.gpu.js';

const N = 16;
const DT = 1350;
const mesh = buildMesh(new Grid(N));
const C = mesh.nCells;

function near(a, b, tol, msg) {
  assert.ok(Math.abs(a - b) <= tol, `${msg}: ${a} vs ${b} (diff ${Math.abs(a - b)}, tol ${tol})`);
}

function makeGpuPhys(extra = {}) {
  const levels = sigmaInterfaces();
  const K = levels.length - 1;
  const sigmaMid = Float64Array.from({ length: K }, (_, k) => 0.5 * (levels[k] + levels[k + 1]));
  const phys = { ...PHYSICS_DEFAULTS, ...extra, R: R_DRY };
  phys.aerosolPhase = phys.aerosol === 'mac' || phys.aerosol === 'prognostic';
  Object.assign(phys, skinOptions({}, phys.surfaceExchange), { relativeWind: true });
  phys.deckResolved ??= phys.mixedLayerDeck && phys.prognosticHeight ? 'above' : 'added';
  phys.cloudColumns ??= phys.cloudCover === 'pdf' && phys.cloudOverlap === 'exponentialRandom';
  phys.cloudSpread ??= phys.cloudColumns ? 0.75 : 0;
  phys.longwaveTable ??= longwaveTableFor(levels, phys.longwaveLines);
  phys.iceTransfer = iceExchangeOptions(phys.iceExchange);
  phys.cumulusK0 = 16;
  phys.subcloudLayers = Math.min(SUBCLOUD_LAYERS, K);
  return { phys, kTop: 10, stratusLayer: nearestLayer(sigmaMid, phys.stratusSigma), stabilityLayer: nearestLayer(sigmaMid, STABILITY_SIGMA) };
}

describe('Arctic summer sea-ice fixes (CPU)', () => {
  test('defaults, option validation, snapshot preservation, and default-off CPU/WGSL bit-identity', () => {
    assert.deepEqual(MELT_PONDS_V2, {
      ...MELT_PONDS,
      maxFraction: 0.30,
      runoffMin: 0.40,
      runoffMax: 0.90,
      drainDays: 5,
      deepAlbedo: 0.25,
      opticalDepth: 0.15,
    });
    assert.equal(PHYSICS_DEFAULTS.overcastIceGate, false);
    assert.equal(PHYSICS_DEFAULTS.pondV2, false);
    assert.equal(PHYSICS_DEFAULTS.thinAlbedoCurve, false);

    const defIce = createSeaIce(mesh);
    assert.equal(defIce.pondV2, false);
    assert.equal(defIce.thinAlbedoCurve, false);

    assert.throws(() => createModel(new Grid(N), { ocean: false, radiation: { overcastIceGate: 'yes' } }), /overcastIceGate/);
    assert.throws(() => createSeaIce(mesh, { pondV2: 1 }), /pondV2/);
    assert.throws(() => createSeaIce(mesh, { thinAlbedoCurve: 'atan' }), /thinAlbedoCurve/);
    for (const [key, bad] of [['overcastIceGate', 1], ['pondV2', 'yes'], ['thinAlbedoCurve', null]]) {
      const { phys, kTop, stratusLayer, stabilityLayer } = makeGpuPhys({ [key]: bad });
      assert.throws(() => physicsConstants({ ...phys, kTop, stratusLayer, stabilityLayer }), new RegExp(key));
    }

    const snapOpts = withIceRecords({}, { given: { ice: { iceLight: true, meltPonds: true, pondV2: true, thinAlbedoCurve: true, categories: 5 } } });
    assert.equal(snapOpts.ice.iceLight, true);
    assert.equal(snapOpts.ice.meltPonds, true);
    assert.equal(snapOpts.ice.pondV2, true);
    assert.equal(snapOpts.ice.thinAlbedoCurve, true);
    assert.equal(snapOpts.ice.categories, 5);

    const plainLayout = layoutFor(mesh, 48);
    assert.equal(plainLayout.PH.PONDV, undefined);

    const sha = (s) => createHash('sha256').update(s).digest('hex');
    const base = makeGpuPhys({});
    const explicitOff = makeGpuPhys({ overcastIceGate: false, pondV2: false, thinAlbedoCurve: false });
    const baseConst = physicsConstants({ ...base.phys, kTop: base.kTop, stratusLayer: base.stratusLayer, stabilityLayer: base.stabilityLayer });
    const offConst = physicsConstants({ ...explicitOff.phys, kTop: explicitOff.kTop, stratusLayer: explicitOff.stratusLayer, stabilityLayer: explicitOff.stabilityLayer });
    assert.equal(baseConst, offConst);
    assert.equal(sha(baseConst), 'f4a6b61eb0fcc4ebcff74b0105dfb346f6ce12cecd2ce4a3862ae467cc3ea153');

    const baseFn = physicsFunctions(base.phys);
    const offFn = physicsFunctions(explicitOff.phys);
    assert.equal(baseFn, offFn);
    assert.equal(sha(baseFn), '09ab069316a21dfdd93f8bd2d43b3c3c5f73444c5be2c1b371dc65aad0986198');

    const baseLayered = layeredPass(base.phys, false);
    const offLayered = layeredPass(explicitOff.phys, false);
    assert.equal(baseLayered, offLayered);
    assert.equal(sha(baseLayered), 'cd4df9b5ddc2ec52e3635b2936a8498ab397f0c1610c7f69fc4f89e80a1f0d31');

    assert.equal(
      physicsKernel(false, true, false, true, false, false),
      physicsKernel(false, true, false, true, false, false, false),
    );
    const gateWgsl = physicsKernel(false, true, false, true, false, false, true);
    assert.ok(gateWgsl.includes('let stratiform = select(0.0, PH[PH_STRAT + i], PDF_COVER && BOUND_WIDTH);'));

    const pondV2Const = physicsConstants({ ...makeGpuPhys({ meltPonds: true, pondV2: true }).phys, kTop: base.kTop, stratusLayer: base.stratusLayer, stabilityLayer: base.stabilityLayer });
    assert.ok(pondV2Const.includes('const POND_MAXF: f32 = 0.3;'));
    assert.ok(pondV2Const.includes('const POND_RMIN: f32 = 0.4;'));
    assert.ok(pondV2Const.includes('const POND_DRAIN: f32 = 432000;'));
    assert.ok(pondV2Const.includes('const POND_DEEP: f32 = 0.25;'));
    assert.ok(pondV2Const.includes('const POND_TAU: f32 = 0.15;'));

    const thinOnlyFn = physicsFunctions(makeGpuPhys({ thinAlbedoCurve: true }).phys);
    assert.ok(thinOnlyFn.includes('let bare = water + (bareIce - water) * min(1.0, atan(4.0 * h) / atan(4.0 * FULLALB));'));
    const thinPondFn = physicsFunctions(makeGpuPhys({ meltPonds: true, thinAlbedoCurve: true }).phys);
    assert.ok(thinPondFn.includes('let unpond = water + (bareT - water) * min(1.0, atan(4.0 * h) / atan(4.0 * FULLALB));'));

    const runCpu = (opts) => {
      const m = createModel(new Grid(N), { levels: sigmaInterfaces('bl48'), ...opts });
      initializeState(m, {}).forEach((a, k) => m.state[k].set(a));
      m.ocean.initialize(m.state[3], m.state[6]);
      for (let s = 0; s < 3; s++) m.step(DT);
      return m.state;
    };
    const defState = runCpu({});
    const offState = runCpu({ radiation: { overcastIceGate: false }, ice: { pondV2: false, thinAlbedoCurve: false } });
    for (let s = 0; s < defState.length; s++) {
      assert.equal(Buffer.compare(Buffer.from(defState[s].buffer), Buffer.from(offState[s].buffer)), 0, `state[${s}] bit-identical`);
    }
  });

  test('overcastIceGate suppresses EIS overcast boost over sea ice (openSea === 0) while preserving open ocean (openSea > 0)', () => {
    const levels = sigmaInterfaces('bl48');
    const m = createModel(new Grid(N), { levels, ocean: false, radiation: { aerosol: 'flat', stratus: false } });
    const { core } = m;
    const { K, sigmaMid, exnerLayer } = core.diagnostics;
    const radOff = createRadiation(m.mesh, core, { aerosol: 'flat', stratus: false, boundaryCover: 'pdf', overcastIceGate: false });
    const radOn = createRadiation(m.mesh, core, { aerosol: 'flat', stratus: false, boundaryCover: 'pdf', overcastIceGate: true });

    const pi = new Float64Array(C).fill(101325);
    const theta = new Float64Array(K * C);
    const q = new Float64Array(K * C);
    const qc = new Float64Array(K * C);
    const i = 0;
    for (let k = 0; k < K; k++) {
      const p = pi[i] * sigmaMid[k];
      const ex = Math.pow(p / 1e5, R_DRY / 1004);
      const T = sigmaMid[k] > 0.90 ? 270 : 284 - 20 * (0.90 - sigmaMid[k]);
      theta[k * C + i] = T / ex;
      q[k * C + i] = 0.85 * saturationHumidity(T, p);
    }
    const kCloud = K - 3;
    const pCloud = pi[i] * sigmaMid[kCloud];
    const tCloud = theta[kCloud * C + i] * Math.pow(pCloud / 1e5, R_DRY / 1004);
    const qsCloud = saturationHumidity(tCloud, pCloud);
    q[kCloud * C + i] = 0.96 * qsCloud;
    qc[kCloud * C + i] = 8e-5;
    core.diagnose(pi, theta, q, qc);

    const runCol = (rad, openSea) => {
      rad.column(i, pi[i], theta, 271.5, 5, undefined, { beam: 500, mu: 0.45 }, q[(K - 1) * C + i], q, qc, 0.55, 0.55, 1, undefined, openSea, 400, 0, 400);
      return { ...rad.budget };
    };

    const iceOff = runCol(radOff, 0);
    const iceOn = runCol(radOn, 0);
    assert.equal(iceOff.stratiform, 0);
    assert.equal(iceOn.stratiform, 0);
    assert.ok(iceOff.cloudCover > 0.9, `default overcast boost pushes Arctic low cloud near overcast: ${iceOff.cloudCover}`);
    assert.ok(iceOn.cloudCover < iceOff.cloudCover - 0.25, `overcastIceGate suppresses boost over sea ice: ${iceOn.cloudCover} vs ${iceOff.cloudCover}`);
    assert.ok(iceOn.reflectedSolar < iceOff.reflectedSolar, `lower cloud cover over sea ice lowers SW reflection: ${iceOn.reflectedSolar} < ${iceOff.reflectedSolar}`);

    for (const openSea of [0.25, 1]) {
      const seaOff = runCol(radOff, openSea);
      const seaOn = runCol(radOn, openSea);
      assert.ok(seaOff.stratiform > 0.9, `strong EIS inversionShare over openSea=${openSea}: ${seaOff.stratiform}`);
      assert.equal(seaOn.stratiform, seaOff.stratiform);
      assert.equal(seaOn.cloudCover, seaOff.cloudCover);
      assert.equal(seaOn.reflectedSolar, seaOff.reflectedSolar);
      assert.equal(seaOn.outgoingLongwave, seaOff.outgoingLongwave);
      assert.equal(seaOn.absorbedSolar, seaOff.absorbedSolar);
    }
  });

  test('pondV2 caps pond fraction at 0.30, drains faster, preserves energy, and updates meltPond frame readback', () => {
    const seaV1 = createSeaIce(mesh, { meltPonds: true, pondV2: false, iceExchange: 'instant' });
    const seaV2 = createSeaIce(mesh, { meltPonds: true, pondV2: true, iceExchange: 'instant' });

    const ice1 = new Float64Array(C), T1 = new Float64Array(C);
    const ice2 = new Float64Array(C), T2 = new Float64Array(C);
    ice1[0] = 1.5; T1[0] = MELTING_POINT; seaV1.concentration[0] = 0.95;
    ice2[0] = 1.5; T2[0] = MELTING_POINT; seaV2.concentration[0] = 0.95;

    seaV1.pondVol[0] = 0.3; seaV1.pondLid[0] = 0;
    seaV2.pondVol[0] = 0.3; seaV2.pondLid[0] = 0;
    const ap1 = 0.50;
    const hp1 = Math.min(0.9 * 1.5, MELT_PONDS.aspect * ap1);
    const expectedV1 = (1 - ap1) * 0.64 + ap1 * (0.2 + (0.64 - 0.2) * Math.exp(-hp1 / 0.1));
    const ap2 = 0.30;
    const hp2 = Math.min(0.9 * 1.5, MELT_PONDS_V2.aspect * ap2);
    const expectedV2 = (1 - ap2) * 0.64 + ap2 * (0.25 + (0.64 - 0.25) * Math.exp(-hp2 / 0.15));
    near(seaV1.albedo(1.5, null, 0, 1, MELTING_POINT, seaV1.freshSnowAlbedo, 0), expectedV1, 1e-12, 'v1 capped at 0.50');
    near(seaV2.albedo(1.5, null, 0, 1, MELTING_POINT, seaV2.freshSnowAlbedo, 0), expectedV2, 1e-12, 'v2 capped at 0.30');
    assert.ok(expectedV2 > expectedV1 + 0.08, `pondV2 stays significantly brighter than v1 (${expectedV2} vs ${expectedV1})`);

    const m1 = createModel(new Grid(N), { ocean: false, ice: { meltPonds: true, pondV2: false } });
    const m2 = createModel(new Grid(N), { ocean: false, ice: { meltPonds: true, pondV2: true } });
    m1.state[6][0] = 1.5; m1.seaIce.pondVol[0] = 0.3; m1.seaIce.pondLid[0] = 0;
    m2.state[6][0] = 1.5; m2.seaIce.pondVol[0] = 0.3; m2.seaIce.pondLid[0] = 0;
    const f1 = cpuFrameFields(m1, { fields: ['meltPond'] });
    const f2 = cpuFrameFields(m2, { fields: ['meltPond'] });
    near(f1.meltPond[0], 0.50, 1e-6, 'cpuFrameFields meltPond v1 cap 0.50');
    near(f2.meltPond[0], 0.30, 1e-6, 'cpuFrameFields meltPond v2 cap 0.30');

    seaV1.pondVol[0] = 0; seaV2.pondVol[0] = 0;
    const flux = new Float64Array(C);
    flux[0] = 180;
    const E0 = seaV2.energy(T2[0], ice2[0], seaV2.snow[0], seaV2.concentration[0]);
    let totalFlux = 0;
    for (let s = 0; s < 120; s++) {
      seaV1.update(T1, ice1, flux, 0, DT);
      seaV2.update(T2, ice2, flux, 0, DT);
      totalFlux += flux[0] * DT;
      const apCur = Math.min(0.5, Math.sqrt(seaV2.pondVol[0] / MELT_PONDS_V2.aspect));
      assert.ok(apCur <= 0.30 + 1e-12, `pondV2 fraction stays <= 0.30: ${apCur}`);
    }
    assert.ok(seaV2.pondVol[0] > 0 && seaV2.pondVol[0] < seaV1.pondVol[0] * 0.7, `pondV2 holds less pond water under melt (${seaV2.pondVol[0]} vs ${seaV1.pondVol[0]})`);
    near(seaV2.energy(T2[0], ice2[0], seaV2.snow[0], seaV2.concentration[0]) - E0, totalFlux, 1e-6 * Math.abs(totalFlux), 'pondV2 energy conserved');

    seaV1.pondVol[1] = 0.05; seaV2.pondVol[1] = 0.05;
    ice1[1] = 1.0; T1[1] = MELTING_POINT; seaV1.concentration[1] = 0.9;
    ice2[1] = 1.0; T2[1] = MELTING_POINT; seaV2.concentration[1] = 0.9;
    flux[1] = 3.6;
    for (let s = 0; s < 64; s++) {
      seaV1.update(T1, ice1, flux, 1, DT);
      seaV2.update(T2, ice2, flux, 1, DT);
    }
    assert.ok(seaV2.pondVol[1] < seaV1.pondVol[1] * 0.92, `pondV2 drains faster than v1 (${seaV2.pondVol[1]} < ${seaV1.pondVol[1]})`);
  });

  test('thinAlbedoCurve raises thin-ice albedo (0.25-0.35 m) above linear while matching at 0 and >= fullAlbedoThickness', () => {
    for (const meltPonds of [false, true]) {
      const lin = createSeaIce(mesh, { meltPonds, thinAlbedoCurve: false });
      const curve = createSeaIce(mesh, { meltPonds, thinAlbedoCurve: true });
      const water = 0.06;
      const T = FREEZING_POINT - 5;

      assert.equal(curve.albedo(0, null, 0, 1, T, curve.freshSnowAlbedo, 0), water);
      assert.equal(curve.albedo(0, null, 0, 1, T, curve.freshSnowAlbedo, 0), lin.albedo(0, null, 0, 1, T, lin.freshSnowAlbedo, 0));

      for (const h of [0.25, 0.30, 0.35]) {
        const aLin = lin.albedo(h, null, 0, 1, T, lin.freshSnowAlbedo, 0);
        const aCurve = curve.albedo(h, null, 0, 1, T, curve.freshSnowAlbedo, 0);
        const expected = water + (0.62 - water) * (Math.atan(4 * h) / Math.atan(4 * 0.5));
        near(aCurve, expected, 1e-12, `meltPonds=${meltPonds} h=${h} arctan formula`);
        assert.ok(aCurve > aLin + 0.07, `meltPonds=${meltPonds} h=${h}: ${aCurve} > ${aLin}`);
      }

      for (const h of [0.50, 1.0, 2.5]) {
        const aLin = lin.albedo(h, null, 0, 1, T, lin.freshSnowAlbedo, 0);
        const aCurve = curve.albedo(h, null, 0, 1, T, curve.freshSnowAlbedo, 0);
        near(aCurve, aLin, 1e-12, `meltPonds=${meltPonds} h=${h} matches at >= fullAlbedoThickness`);
      }
    }
  });
});
