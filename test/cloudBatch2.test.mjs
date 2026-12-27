import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { saturationHumidity } from '../js/physics/moist.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};

test('overcastFix raises subsaturated low marine clouds under strong inversions instead of crushing them to 1%', () => {
  const mk = (overcastFix) => createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, radiation: { overcastFix, mixedLayerDeck: false, boundaryCover: 'pdf' } });
  const oldM = mk(false), newM = mk(true);
  const { K, C, sigmaMid, exnerLayer } = oldM.core.diagnostics;
  for (const m of [oldM, newM]) {
    const init = initializeState(m, {});
    init.forEach((a, idx) => m.state[idx].set(a));
    const [pi, theta, , surfaceT, q, qc] = m.state;
    m.core.diagnose(pi, theta, q, qc);
    for (let i = 0; i < C; i++) {
      surfaceT[i] = 288;
      for (let k = K - 10; k < K; k++) theta[k * C + i] = 288;
      for (let k = 0; k < K - 10; k++) theta[k * C + i] = 315;
      q.fill(0); qc.fill(0);
    }
    m.core.diagnose(pi, theta, q, qc);
    const kLow = K - 4;
    const pLow = pi[0] * sigmaMid[kLow], tLow = theta[kLow * C] * exnerLayer[kLow * C];
    const qsLow = saturationHumidity(tLow, pLow);
    for (let i = 0; i < C; i++) {
      q[(K - 1) * C + i] = 0.85 * saturationHumidity(theta[(K - 1) * C + i] * exnerLayer[(K - 1) * C + i], pi[i] * sigmaMid[K - 1]);
      q[kLow * C + i] = 0.96 * qsLow;
      qc[kLow * C + i] = 6e-5;
    }
    m.core.diagnose(pi, theta, q, qc);
    m.radiation.setTime(0);
    m.radiation.column(0, pi[0], theta, surfaceT[0], 5, undefined, undefined, q[(K - 1) * C], q, qc, 0.06, 0.06, 1, undefined, 1, 500, 0, 500);
  }
  const kLow = K - 4;
  const openCover = newM.radiation.layerCover[kLow];
  assert.ok(oldM.radiation.layerCover[kLow] < 0.1, `old cover crushed to ${oldM.radiation.layerCover[kLow]}`);
  assert.ok(openCover > 0.9, `fixed cover rose to ${openCover}`);
  const [piN, thetaN, , surfaceTN, qN, qcN] = newM.state;
  const kHigh = Math.floor(K / 2);
  assert.ok(piN[0] * sigmaMid[kHigh] < 60000, `kHigh pressure ${piN[0] * sigmaMid[kHigh]} Pa`);
  const qsHigh = saturationHumidity(thetaN[kHigh * C] * exnerLayer[kHigh * C], piN[0] * sigmaMid[kHigh]);
  qcN[kHigh * C] = 0.005 * qsHigh;
  qN[kHigh * C] = 0.90 * qsHigh;
  newM.radiation.column(0, piN[0], thetaN, surfaceTN[0], 5, undefined, undefined, qN[(K - 1) * C], qN, qcN, 0.06, 0.06, 1, undefined, 0, 500, 0, 500);
  assert.ok(Math.abs(newM.radiation.layerCover[kLow] - openCover) < 1e-12, `surface-agnostic low cover ${newM.radiation.layerCover[kLow]} vs ${openCover}`);
  assert.ok(newM.radiation.layerCover[kHigh] < 0.5, `high cloud not forced overcast by low inversion: ${newM.radiation.layerCover[kHigh]}`);
});

test('buoyancyLengthWind removes the discontinuity in turbulentCover across B0 = 0', () => {
  const evalCover = (buoyancyLengthWind, b0) => {
    const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, radiation: { buoyancyLengthWind, mixedLayerDeck: false, overcastWater: null } });
    const init = initializeState(m, {});
    init.forEach((a, idx) => m.state[idx].set(a));
    const [pi, theta, , surfaceT, q, qc] = m.state;
    const { K, C, sigmaMid, exnerLayer } = m.core.diagnostics;
    for (let k = K - 10; k < K; k++) {
      theta[k * C] = 288 + (K - 1 - k) * 0.4;
      const p = pi[0] * sigmaMid[k], T = theta[k * C] * exnerLayer[k * C];
      q[k * C] = 0.95 * saturationHumidity(T, p);
      qc[k * C] = 1e-4;
    }
    m.core.diagnose(pi, theta, q, qc);
    const buoy = new Float64Array(C).fill(b0), fric = new Float64Array(C).fill(0.35), top = new Float64Array(C).fill(1500), reg = new Int8Array(C).fill(1);
    m.radiation.useBoundaryLayer(reg, top, buoy, fric);
    m.radiation.setTime(0);
    m.radiation.column(0, pi[0], theta, surfaceT[0], 5, undefined, undefined, q[(K - 1) * C], q, qc, 0.06, 0.06, 1, undefined, 1, 800, 0, 1200);
    return m.radiation.layerCover[K - 5];
  };
  const oldPos = evalCover(false, 1e-9), oldNeg = evalCover(false, -1e-9);
  const newPos = evalCover(true, 1e-9), newNeg = evalCover(true, -1e-9);
  const newStab = evalCover(true, -5e-3);
  const oldConv = evalCover(false, 5e-3), newConv = evalCover(true, 5e-3);
  assert.ok(Math.abs(oldPos - oldNeg) > 0.15, `old jumps ${oldPos} -> ${oldNeg}`);
  assert.ok(Math.abs(newPos - newNeg) < 1e-5, `new continuous ${newPos} vs ${newNeg}`);
  assert.ok(newStab > newNeg, `Monin-Obukhov stable damping increases cover ${newStab} > ${newNeg}`);
  assert.ok(Math.abs(newConv - oldConv) < 0.02, `convective cover preserved ${newConv} vs ${oldConv}`);
});

test('correlatedSpread eliminates multi-layer cloud brightening across 1 vs 4 layers', () => {
  const swcre = (correlatedSpread, nLayers) => {
    const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, radiation: { correlatedSpread, mixedLayerDeck: false, cloudCover: 'pdf', boundaryCover: 'pdf', overcastWater: null, aerosol: 'flat' } });
    const init = initializeState(m, {});
    init.forEach((a, idx) => m.state[idx].set(a));
    const [pi, theta, , surfaceT, q, qc] = m.state;
    const { K, C, dSigma, sigmaMid, exnerLayer, g } = m.core.diagnostics;
    qc.fill(0);
    for (let k = 0; k < K; k++) theta[k * C] = 288 + (K - 1 - k) * 0.5;
    m.core.diagnose(pi, theta, q, qc);
    const totalPath = 0.15;
    for (let j = 0; j < nLayers; j++) {
      const k = K - 6 - j;
      const mass = pi[0] * dSigma[k] / g;
      qc[k * C] = (totalPath / nLayers) / mass;
      q[k * C] = saturationHumidity(theta[k * C] * exnerLayer[k * C], pi[0] * sigmaMid[k]);
    }
    m.core.diagnose(pi, theta, q, qc);
    m.radiation.column(0, pi[0], theta, surfaceT[0], 5, undefined, { beam: 680, mu: 0.5 }, q[(K - 1) * C], q, qc, 0.06, 0.06, 1, undefined, 1, 500, 0, 500);
    return m.radiation.budget.absorbedSolar - m.radiation.budget.clearAbsorbedSolar;
  };
  const oldDiff = Math.abs(swcre(false, 4) - swcre(false, 1));
  const newDiff = Math.abs(swcre(true, 4) - swcre(true, 1));
  assert.ok(oldDiff > 8, `old resolution shift ${oldDiff.toFixed(2)} W/m2`);
  assert.ok(newDiff < 2.5, `correlatedSpread cut shift to ${newDiff.toFixed(2)} W/m2`);
});

test('CPU and GPU match for every Batch 2 toggle individually and combined', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const cases = [
    ['overcastFix', { overcastFix: true }],
    ['buoyancyLengthWind', { buoyancyLengthWind: true }],
    ['deckSolarFix', { deckSolarFix: true }],
    ['deckFix', { deckFix: true }],
    ['correlatedSpread', { correlatedSpread: true }],
    ['all', { overcastFix: true, buoyancyLengthWind: true, deckSolarFix: true, deckFix: true, correlatedSpread: true }],
  ];
  for (const [label, extra] of cases) {
    const opts = { ocean: false, radiation: { shortwave: 'layered', aerosol: 'prognostic', aerosolDroplet: true, ...extra } };
    const cpu = createModel(new Grid(16), opts);
    const gpu = await createGpuModel(new Grid(16), opts);
    const init = initializeState(cpu, {});
    init.forEach((a, k) => { cpu.state[k].set(a); gpu.state[k].set(a); });
    const { K, C, dSigma, g } = cpu.core.diagnostics;
    for (let i = 0; i < C; i++) {
      for (let k = K - 6; k <= K - 3; k++) {
        const w = 0.04 / (cpu.state[0][i] * dSigma[k] / g);
        cpu.state[5][k * C + i] = w;
        gpu.state[5][k * C + i] = w;
      }
    }
    cpu.step(300);
    gpu.load();
    await gpu.step(300);
    await gpu.settle();
    await gpu.sync();
    let maxTheta = 0, maxTs = 0;
    for (let x = 0; x < K * C; x++) {
      assert.ok(Number.isFinite(gpu.state[1][x]), `${label} finite GPU theta at ${x}`);
      maxTheta = Math.max(maxTheta, Math.abs(cpu.state[1][x] - gpu.state[1][x]));
    }
    for (let i = 0; i < C; i++) maxTs = Math.max(maxTs, Math.abs(cpu.state[3][i] - gpu.state[3][i]));
    console.log(`Batch2 parity ${label}: maxTheta=${maxTheta.toExponential(2)} K, maxTs=${maxTs.toExponential(2)} K`);
    assert.ok(maxTheta < 0.05 && maxTs < 0.05, `${label} parity maxTheta=${maxTheta}, maxTs=${maxTs}`);
  }
});
