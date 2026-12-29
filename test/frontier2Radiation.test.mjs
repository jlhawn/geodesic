import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { R_DRY, sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { CLOUD_OPTICS, ICE_EC_RATIO, ICE_EC_MAX, LW_ICE_SCATTERING, STABILITY_SIGMA, iceRadius, cloudOptics, nearestLayer } from '../js/physics/radiation.module.js';
import { MOIST_DEFAULTS, CIRRUS_FALL_FLOOR, SUBCLOUD_LAYERS, cirrusFallFactor, placeCloudIce, saturationHumidity } from '../js/physics/moist.module.js';
import { PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import { physicsConstants, physicsFunctions, PHYSICS_KERNELS, layeredPass, cloudIceRain, cirrusFallRain, cloudPhaseKernels } from '../js/gpu/physics.gpu.js';
import { longwaveTableFor } from '../js/physics/longwave.module.js';
import { skinOptions } from '../js/physics/skin.module.js';
import { iceExchangeOptions } from '../js/physics/ice.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};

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

test('defaults and option validation for iceSizeFix, lwIceScattering, and cirrusFall', () => {
  assert.equal(ICE_EC_RATIO, 1.0315);
  assert.equal(ICE_EC_MAX, 130);
  assert.equal(LW_ICE_SCATTERING, 1.3);
  assert.equal(CIRRUS_FALL_FLOOR, 0.35);
  assert.equal(CLOUD_OPTICS.iceSizeFix, false);
  assert.equal(CLOUD_OPTICS.lwIceScattering, false);
  assert.equal(MOIST_DEFAULTS.cirrusFall, false);
  assert.equal(PHYSICS_DEFAULTS.iceSizeFix, false);
  assert.equal(PHYSICS_DEFAULTS.lwIceScattering, false);
  assert.equal(PHYSICS_DEFAULTS.cirrusFall, false);

  assert.throws(() => createModel(new Grid(16), { ocean: false, radiation: { iceSizeFix: 'yes' } }), /iceSizeFix/);
  assert.throws(() => createModel(new Grid(16), { ocean: false, radiation: { lwIceScattering: 1 } }), /lwIceScattering/);
  assert.throws(() => createModel(new Grid(16), { ocean: false, moist: { cirrusFall: 'yes' } }), /cirrusFall/);
  for (const [key, bad] of [['iceSizeFix', 1], ['lwIceScattering', 'on'], ['cirrusFall', null]]) {
    const { phys, kTop, stratusLayer, stabilityLayer } = makeGpuPhys({ [key]: bad });
    assert.throws(() => physicsConstants({ ...phys, kTop, stratusLayer, stabilityLayer }), new RegExp(key));
  }
});

test('option-off bit-identity: CPU state and default WGSL shader text are unchanged', () => {
  const runCpu = (opts) => {
    const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, ...opts });
    const init = initializeState(m, {});
    init.forEach((a, k) => m.state[k].set(a));
    const { K, C, dSigma, sigmaMid, exnerLayer, g } = m.core.diagnostics;
    m.core.diagnose(m.state[0], m.state[1], m.state[4], m.state[5]);
    for (let i = 0; i < C; i++) {
      for (let k = 0; k < K; k++) {
        const idx = k * C + i, T = m.state[1][idx] * exnerLayer[idx];
        if (T < 260 && k >= 6 && k <= K - 8) {
          m.state[5][idx] = 0.02 / (m.state[0][i] * dSigma[k] / g);
          m.state[4][idx] = saturationHumidity(T, m.state[0][i] * sigmaMid[k]);
        }
      }
    }
    m.step(300);
    m.step(300);
    return m.state;
  };
  const defState = runCpu({});
  const offState = runCpu({ radiation: { iceSizeFix: false, lwIceScattering: false }, moist: { cirrusFall: false } });
  for (let s = 0; s < defState.length; s++) {
    assert.equal(Buffer.compare(Buffer.from(defState[s].buffer), Buffer.from(offState[s].buffer)), 0, `state[${s}] bit-identical`);
  }

  const sha = (s) => createHash('sha256').update(s).digest('hex');
  const base = makeGpuPhys({});
  const explicitOff = makeGpuPhys({ iceSizeFix: false, lwIceScattering: false, cirrusFall: false });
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
  assert.equal(sha(PHYSICS_KERNELS.adjustRain), '5b90b0309dfeb9ab7deaf759f3483ce2cd808600c62f276bc9df294fee31cd0d');

  const on = makeGpuPhys({ cloudPhase: 'memory', iceDeposition: true, aerosolDroplet: true, correlatedSpread: true, cumulusSubcolumn: true, iceSizeFix: true, lwIceScattering: true, cirrusFall: true });
  const fnOn = physicsFunctions(on.phys);
  const lyrOn = layeredPass(on.phys, false);
  const rainMem = cirrusFallRain(cloudIceRain(PHYSICS_KERNELS.adjustRain, on.phys));
  const rainRamp = cirrusFallRain(PHYSICS_KERNELS.adjustRain);
  const memKernels = cloudPhaseKernels({ physics: PHYSICS_KERNELS.physics, radiation: PHYSICS_KERNELS.radiation, layered: lyrOn });
  assert.ok(fnOn.includes('fn cloudOpticsAt(') && fnOn.includes(`min(${ICE_EC_MAX}.0,`) && fnOn.includes(`${LW_ICE_SCATTERING} * (0.005 + 1.0 / crystal)`));
  assert.ok(memKernels.layered.includes('memoryShare(') && memKernels.layered.includes(`min(${ICE_EC_MAX}.0,`));
  assert.ok(rainMem.includes('fn cirrusFallScale(') && rainMem.includes('* cirrusFallScale(temperature);'));
  assert.ok(rainRamp.includes('fn cirrusFallScale(') && rainRamp.includes('* cirrusFallScale(temperature);'));
});

test('iceRadius and cloudOptics match Fu (1996) within 4% at -60 C and cap at ICE_EC_MAX', () => {
  const deCold = 31.1;
  const rOffCold = iceRadius(213.15);
  const rOnCold = iceRadius(213.15, { ...CLOUD_OPTICS, iceSizeFix: true });
  assert.ok(Math.abs(rOffCold - 0.5 * deCold) < 1e-12);
  assert.ok(Math.abs(rOnCold - deCold / ICE_EC_RATIO) < 1e-12);
  assert.ok(Math.abs(iceRadius(190, { iceSizeFix: true }) - rOnCold) < 1e-12);
  assert.equal(iceRadius(190, { iceSizeFix: true }), iceRadius(200, { iceSizeFix: true }));

  const rOffWarm = iceRadius(253.15);
  const rOnWarm = iceRadius(253.15, { ...CLOUD_OPTICS, iceSizeFix: true });
  assert.ok(Math.abs(rOffWarm - 73.55) < 1e-12);
  assert.equal(rOnWarm, ICE_EC_MAX);
  assert.equal(iceRadius(270, { iceSizeFix: true }), ICE_EC_MAX);

  const optOff = cloudOptics(213.15, false, { ...CLOUD_OPTICS, iceSizeFix: false });
  const optOn = cloudOptics(213.15, false, { ...CLOUD_OPTICS, iceSizeFix: true });
  const fu96Visible = 1000 * (-0.0000303 + 2.53 / deCold);
  const relErr = Math.abs(optOn.visible - fu96Visible) / fu96Visible;
  assert.ok(relErr < 0.04, `Fu (1996) match within 4%: ${optOn.visible.toFixed(2)} vs ${fu96Visible.toFixed(2)} (${(100 * relErr).toFixed(2)}%)`);
  assert.ok(optOn.visible < 0.6 * optOff.visible);
  assert.ok(optOn.solar < optOff.solar);
  assert.ok(optOn.infrared < optOff.infrared);
});

test('lwIceScattering scales ice infrared by 1.30x and leaves liquid unchanged', () => {
  const iceOff = cloudOptics(213.15, false, { ...CLOUD_OPTICS, iceSizeFix: true, lwIceScattering: false });
  const iceOn = cloudOptics(213.15, false, { ...CLOUD_OPTICS, iceSizeFix: true, lwIceScattering: true });
  assert.equal(iceOff.liquid, 0);
  assert.equal(iceOn.visible, iceOff.visible);
  assert.equal(iceOn.solar, iceOff.solar);
  assert.ok(Math.abs(iceOn.infrared / iceOff.infrared - LW_ICE_SCATTERING) < 1e-14);

  const liqOff = cloudOptics(280, false, { ...CLOUD_OPTICS, iceSizeFix: true, lwIceScattering: false });
  const liqOn = cloudOptics(280, false, { ...CLOUD_OPTICS, iceSizeFix: true, lwIceScattering: true });
  assert.equal(liqOff.liquid, 1);
  assert.equal(liqOn.infrared, liqOff.infrared);

  const mixOn = cloudOptics(250, true, { ...CLOUD_OPTICS, iceSizeFix: true, lwIceScattering: true }, undefined, 0.4);
  const crystal = iceRadius(250, { ...CLOUD_OPTICS, iceSizeFix: true });
  const expectedIr = CLOUD_OPTICS.diffusivity * 1000 * (0.4 * CLOUD_OPTICS.liquidInfrared + 0.6 * LW_ICE_SCATTERING * (0.005 + 1 / crystal));
  assert.ok(Math.abs(mixOn.infrared - expectedIr) < 1e-12);

  const columnBudget = (radiation) => {
    const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, radiation: { shortwave: 'layered', aerosol: 'flat', mixedLayerDeck: false, ...radiation } });
    const init = initializeState(m, {});
    init.forEach((a, k) => m.state[k].set(a));
    const [pi, theta, , surfaceT, q, qc] = m.state;
    const { K, C, dSigma, sigmaMid, exnerLayer, g } = m.core.diagnostics;
    pi[0] = 101325; surfaceT[0] = 300;
    qc.fill(0); q.fill(0);
    for (let k = 0; k < K; k++) {
      const p = pi[0] * sigmaMid[k];
      const T = Math.max(205, 300 - 0.0012 * (101325 - p));
      theta[k * C] = T / Math.pow(p / 1e5, 287 / 1004);
      q[k * C] = 0.5 * saturationHumidity(T, p);
    }
    m.core.diagnose(pi, theta, q, qc);
    let kCirrus = 0;
    for (let k = 0; k < K; k++) if (Math.abs(pi[0] * sigmaMid[k] - 20000) < Math.abs(pi[0] * sigmaMid[kCirrus] - 20000)) kCirrus = k;
    const mass = pi[0] * dSigma[kCirrus] / g;
    qc[kCirrus * C] = 0.015 / mass;
    q[kCirrus * C] = saturationHumidity(theta[kCirrus * C] * exnerLayer[kCirrus * C], pi[0] * sigmaMid[kCirrus]);
    m.core.diagnoseColumn(0, pi, theta, q, qc);
    m.radiation.column(0, pi[0], theta, surfaceT[0], 5, undefined, { beam: 1000, mu: 0.7 }, q[(K - 1) * C], q, qc, 0.06, 0.06, 1, undefined, 1, 500, 0, 500);
    return { ...m.radiation.budget };
  };
  const bBase = columnBudget({ iceSizeFix: false, lwIceScattering: false });
  const bSize = columnBudget({ iceSizeFix: true, lwIceScattering: false });
  const bBoth = columnBudget({ iceSizeFix: true, lwIceScattering: true });
  assert.ok(bSize.reflectedSolar < bBase.reflectedSolar, `iceSizeFix lowers cirrus SW reflectance: ${bSize.reflectedSolar} < ${bBase.reflectedSolar}`);
  assert.ok(bSize.outgoingLongwave > bBase.outgoingLongwave, `iceSizeFix alone increases cirrus OLR: ${bSize.outgoingLongwave} > ${bBase.outgoingLongwave}`);
  assert.ok(bBoth.outgoingLongwave < bSize.outgoingLongwave, `lwIceScattering increases cirrus LW emissivity (lowers OLR): ${bBoth.outgoingLongwave} < ${bSize.outgoingLongwave}`);
  assert.equal(bBoth.reflectedSolar, bSize.reflectedSolar);
});

test('cirrusFallFactor continuity, bounds, and exact water/enthalpy conservation', () => {
  assert.equal(cirrusFallFactor(235.15), 1);
  assert.equal(cirrusFallFactor(250), 1);
  assert.equal(cirrusFallFactor(273.15), 1);
  assert.ok(Math.abs(cirrusFallFactor(235.15 - 1e-6) - 1) < 1e-6);
  const fCold = cirrusFallFactor(213.15);
  assert.ok(Math.abs(fCold - 0.426251617289) < 1e-9, `factor at -60 C: ${fCold}`);
  assert.ok(Math.abs(cirrusFallFactor(190) - fCold) < 1e-12);
  assert.equal(cirrusFallFactor(190), cirrusFallFactor(200));
  assert.ok(cirrusFallFactor(230) > cirrusFallFactor(220) && cirrusFallFactor(220) > fCold);
  assert.equal(cirrusFallFactor(213.15, 253.15), CIRRUS_FALL_FLOOR);

  for (const iceDeposition of [false, true]) {
    const runCol = (cirrusFall, coldT) => {
      const m = createModel(new Grid(16), {
        levels: sigmaInterfaces('bl48'),
        ocean: false,
        radiation: { aerosol: 'flat', cloudPhase: iceDeposition ? 'memory' : 'ramp' },
        moist: { iceDeposition, cirrusFall, autoconversionRate: 0, cloudLifetime: 1e12, stratiformLifetime: 1e12, fogDroplets: null, fogDeposition: 0 },
      });
      const init = initializeState(m, {});
      init.forEach((a, k) => m.state[k].set(a));
      const [pi, theta, , , q, qc] = m.state;
      const { K, C, dSigma, sigmaMid, exnerLayer, cp, g } = m.core.diagnostics;
      pi[0] = 100000;
      qc.fill(0); q.fill(0);
      for (let k = 0; k < K; k++) {
        const p = pi[0] * sigmaMid[k];
        const T = Math.max(coldT, 285 - 0.001 * (100000 - p));
        theta[k * C] = T / Math.pow(p / 1e5, 287 / 1004);
        q[k * C] = 0.8 * saturationHumidity(T, p);
      }
      m.core.diagnose(pi, theta, q, qc);
      let kCloud = 0;
      for (let k = 0; k < K; k++) if (Math.abs(theta[k * C] * exnerLayer[k * C] - coldT) < Math.abs(theta[kCloud * C] * exnerLayer[kCloud * C] - coldT)) kCloud = k;
      const idx = kCloud * C;
      theta[idx] = coldT / exnerLayer[idx];
      q[idx] = saturationHumidity(coldT, pi[0] * sigmaMid[kCloud]);
      qc[idx] = 2e-4;
      m.core.diagnoseColumn(0, pi, theta, q, qc);
      if (iceDeposition) {
        m.moist.cloudIceShare.fill(0);
        m.moist.cloudIceShare[idx] = coldT <= 235.15 ? 1 : 0.5;
      }
      const budget = () => {
        let water = 0, enthalpy = 0;
        for (let k = 0; k < K; k++) {
          const j = k * C, mass = pi[0] * dSigma[k] / g;
          water += mass * (q[j] + qc[j]);
          enthalpy += mass * (cp * theta[j] * exnerLayer[j] + m.moist.latentHeat * q[j]);
        }
        return { water, enthalpy };
      };
      const before = budget();
      const rain = m.moist.autoconvertColumn(0, pi, theta, q, qc, 900);
      const after = budget();
      return { qcLeft: qc[idx], rain, before, after };
    };

    const coldOff = runCol(false, 210);
    const coldOn = runCol(true, 210);
    assert.ok(coldOn.qcLeft > coldOff.qcLeft, `iceDeposition=${iceDeposition} cirrusFall slows cold cirrus fallout: ${coldOn.qcLeft} > ${coldOff.qcLeft}`);
    assert.ok(Math.abs(coldOn.after.water + coldOn.rain - coldOn.before.water) < 1e-12 * coldOn.before.water, `water conserved (iceDeposition=${iceDeposition})`);
    assert.ok(Math.abs(coldOn.after.enthalpy - coldOn.before.enthalpy) < 1e-12 * coldOn.before.enthalpy, `enthalpy conserved (iceDeposition=${iceDeposition})`);

    const warmOff = runCol(false, 250);
    const warmOn = runCol(true, 250);
    assert.equal(warmOn.qcLeft, warmOff.qcLeft, `iceDeposition=${iceDeposition} unchanged at T >= 235.15 K`);
  }
});

test('GPU parity: N=16 CPU/GPU match for iceSizeFix, lwIceScattering, and cirrusFall', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const baseRad = { shortwave: 'layered', aerosol: 'prognostic', aerosolDroplet: true, correlatedSpread: true, cumulusSubcolumn: true };
  const cases = [
    ['memory+iceSizeFix', { radiation: { ...baseRad, cloudPhase: 'memory', iceSizeFix: true }, moist: { iceDeposition: true } }],
    ['memory+iceSizeFix+lwIceScattering', { radiation: { ...baseRad, cloudPhase: 'memory', iceSizeFix: true, lwIceScattering: true }, moist: { iceDeposition: true } }],
    ['memory+all3', { radiation: { ...baseRad, cloudPhase: 'memory', iceSizeFix: true, lwIceScattering: true }, moist: { iceDeposition: true, cirrusFall: true } }],
    ['ramp+all3', { radiation: { ...baseRad, cloudPhase: 'ramp', iceSizeFix: true, lwIceScattering: true }, moist: { iceDeposition: false, cirrusFall: true } }],
  ];
  for (const [label, extra] of cases) {
    const opts = { ocean: false, levels: sigmaInterfaces('bl48'), ...extra };
    const cpu = createModel(new Grid(16), opts);
    const gpu = await createGpuModel(new Grid(16), opts);
    const init = initializeState(cpu, {});
    init.forEach((a, k) => { cpu.state[k].set(a); gpu.state[k].set(a); });
    const { K, C, dSigma, sigmaMid, exnerLayer, g } = cpu.core.diagnostics;
    const K0 = gpu.moist.cumulusK0 ?? 0;
    cpu.core.diagnose(cpu.state[0], cpu.state[1], cpu.state[4], cpu.state[5]);
    for (let i = 0; i < C; i++) {
      for (let k = 0; k < K; k++) {
        const idx = k * C + i;
        const p = cpu.state[0][i] * sigmaMid[k];
        const T = cpu.state[1][idx] * exnerLayer[idx];
        cpu.aerosol.dust[idx] = 5e-9; gpu.aerosol.dust[idx] = 5e-9;
        cpu.aerosol.salt[idx] = 2e-8; gpu.aerosol.salt[idx] = 2e-8;
        if (p >= 12000 && p <= 35000 && T < 235) {
          const w = 0.015 / (cpu.state[0][i] * dSigma[k] / g);
          cpu.state[5][idx] = w; gpu.state[5][idx] = w;
          const qs = saturationHumidity(T, p);
          cpu.state[4][idx] = qs; gpu.state[4][idx] = qs;
        } else if (T > 240 && T < 270 && k >= K - 18) {
          const w = 0.03 / (cpu.state[0][i] * dSigma[k] / g);
          cpu.state[5][idx] = w; gpu.state[5][idx] = w;
          const qs = saturationHumidity(T, p);
          cpu.state[4][idx] = qs; gpu.state[4][idx] = qs;
        }
      }
      if (i % 3 === 0) {
        for (let k = Math.max(K0, K - 12); k <= K - 5; k++) {
          const mass = cpu.state[0][i] * dSigma[k] / g;
          cpu.moist.cumulusCover[k * C + i] = 0.02;
          cpu.moist.cumulusWater[k * C + i] = 0.2 / mass;
          gpu.moist.cumulusCover[(k - K0) * C + i] = 0.02;
          gpu.moist.cumulusWater[(k - K0) * C + i] = 0.2 / mass;
        }
      }
    }
    cpu.core.diagnose(cpu.state[0], cpu.state[1], cpu.state[4], cpu.state[5]);
    gpu.core.diagnose(gpu.state[0], gpu.state[1], gpu.state[4], gpu.state[5]);
    if (extra.moist.iceDeposition) {
      placeCloudIce(cpu, null);
      gpu.moist.cloudIceShare.set(cpu.moist.cloudIceShare);
    }
    cpu.step(300);
    gpu.load();
    await gpu.step(300);
    await gpu.settle();
    await gpu.sync();
    let maxCirrusTheta = 0, maxCirrusQc = 0, maxStableBlTheta = 0, maxTs = 0, sumSqTheta = 0, diffCells = 0, cirrusPoints = 0;
    for (let i = 0; i < C; i++) {
      maxTs = Math.max(maxTs, Math.abs(cpu.state[3][i] - gpu.state[3][i]));
      const sameBlDepth = Math.abs(cpu.boundaryLayer.depth[i] - gpu.boundaryLayer.depth[i]) < 1;
      let cellMax = 0;
      for (let k = 0; k < K; k++) {
        const idx = k * C + i;
        assert.ok(Number.isFinite(gpu.state[1][idx]), `${label} finite theta at ${idx}`);
        const dTh = Math.abs(cpu.state[1][idx] - gpu.state[1][idx]);
        const dQc = Math.abs(cpu.state[5][idx] - gpu.state[5][idx]);
        if (dTh > cellMax) cellMax = dTh;
        if (sameBlDepth && dTh > maxStableBlTheta) maxStableBlTheta = dTh;
        sumSqTheta += dTh * dTh;
        const p = cpu.state[0][i] * sigmaMid[k], T = cpu.state[1][idx] * exnerLayer[idx];
        if (p <= 40000 && T < 235) {
          cirrusPoints++;
          if (dTh > maxCirrusTheta) maxCirrusTheta = dTh;
          if (dQc > maxCirrusQc) maxCirrusQc = dQc;
        }
      }
      if (cellMax > 1e-2) diffCells++;
    }
    const rmsTheta = Math.sqrt(sumSqTheta / (K * C));
    console.log(`F2 parity ${label}: cirrusMaxTh=${maxCirrusTheta.toExponential(2)} K, cirrusMaxQc=${maxCirrusQc.toExponential(2)} (n=${cirrusPoints}), sameBlMaxTh=${maxStableBlTheta.toExponential(2)} K, rmsTheta=${rmsTheta.toExponential(2)} K, diffCells(>0.01K)=${diffCells}/${C}, maxTs=${maxTs.toExponential(2)} K`);
    assert.ok(cirrusPoints > 1000, `${label} exercised cirrus layers: ${cirrusPoints}`);
    assert.ok(maxCirrusTheta < 2e-3 && maxCirrusQc < 1e-6, `${label} cirrus parity failed: maxCirrusTheta=${maxCirrusTheta}, maxCirrusQc=${maxCirrusQc}`);
    assert.ok(maxStableBlTheta < 2e-3 && rmsTheta < 5e-3 && diffCells <= 2 && maxTs < 2e-2, `${label} parity failed: sameBlMaxTh=${maxStableBlTheta}, rmsTheta=${rmsTheta}, diffCells=${diffCells}, maxTs=${maxTs}`);
    gpu.destroy();
  }
});
