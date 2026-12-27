import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { createMixedLayer } from '../js/physics/mixedLayer.module.js';
import { createBoundaryLayer, REGIME } from '../js/physics/boundaryLayer.module.js';
import { iceVaporPressure, saturationHumidity } from '../js/physics/moist.module.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};

test('layered shortwave overcast direct beam stays within [0, surfaceShortwave] and nearInfraredRayleigh: 0 never yields NaN', () => {
  const m = createModel(new Grid(16), { ocean: false, radiation: { shortwave: 'layered', nearInfraredRayleigh: 0, aerosol: 'flat', cloudCover: 'step', cloudSpread: 0 } });
  const init = initializeState(m, {});
  init.forEach((a, k) => m.state[k].set(a));
  const [pi, theta, , surfaceT, q, qc] = m.state;
  const { K, C, dSigma, g } = m.core.diagnostics;
  m.core.diagnose(pi, theta, q, qc);
  q.fill(0);
  qc.fill(0);
  const kCloud = K - 4;
  for (let i = 0; i < C; i++) qc[kCloud * C + i] = 0.25 / (pi[i] * dSigma[kCloud] / g);
  m.radiation.setTime(0);
  for (let i = 0; i < C; i++) {
    if (!(m.radiation.cosZenith(i) > 0.05)) continue;
    m.radiation.column(i, pi[i], theta, surfaceT[i], 5, undefined, undefined, 0, q, qc, 0.06, 0.06, 1, undefined, 1, 500, 0, 500);
    const b = m.radiation.budget;
    assert.ok(Number.isFinite(b.absorbedSolar) && Number.isFinite(b.surfaceShortwave) && Number.isFinite(b.surfaceDirect), `finite at cell ${i}`);
    assert.ok(b.surfaceDirect >= 0 && b.surfaceDirect <= b.surfaceShortwave + 1e-12, `direct ${b.surfaceDirect} <= swdn ${b.surfaceShortwave}`);
    assert.ok(b.surfaceDirect < 1e-3 * b.surfaceShortwave + 1e-4, `overcast direct beam ${b.surfaceDirect} tiny vs swdn ${b.surfaceShortwave}`);
  }
});

test('transportMomentum preserves uniform wind when only one side of an edge has a downdraft', () => {
  const m = createModel(new Grid(16), { ocean: false });
  const { mesh, core, state, moist } = m;
  const { K, C, E } = core.diagnostics;
  const init = initializeState(m, {});
  init.forEach((a, k) => state[k].set(a));
  state[2].fill(15);
  const e = 0, a = mesh.cellsOnEdge[2 * e];
  for (let k = 0; k <= K; k++) { moist.momentum.up[k * C + a] = 0; moist.momentum.down[k * C + a] = 0; }
  for (let k = 0; k < K; k++) { moist.momentum.upKeep[k * C + a] = 1; moist.momentum.downKeep[k * C + a] = 1; }
  const start = K - 6;
  moist.momentum.downKeep[start * C + a] = 0;
  for (let k = start + 1; k < K; k++) {
    moist.momentum.down[k * C + a] = -0.05;
    moist.momentum.downKeep[k * C + a] = 0.9;
  }
  const diss = new Float64Array(K * E);
  moist.transportMomentum(state[0], state[2], 0, E, 300, diss);
  for (let k = 0; k < K; k++) {
    assert.ok(Math.abs(state[2][k * E + e] - 15) < 1e-12, `layer ${k} wind ${state[2][k * E + e]} stayed 15`);
    assert.equal(diss[k * E + e], 0);
  }
});

test('mixedLayer.step floors deepened depth at 1 m and total water at 0 under extreme subsidence', () => {
  const ml = createMixedLayer();
  const state = { h: 80, thetaL: 295, qt: 0.010 };
  const forcing = { surfacePressure: 101325, sensibleHeat: 10, evaporation: 1e-5, radiation: () => 50, subsidence: () => -0.5, absorbedSolar: () => 0, thetaLAbove: 305, qtAbove: 0.002 };
  const stepped = ml.step(state, forcing, 300);
  assert.ok(stepped.h >= 1 && Number.isFinite(stepped.thetaL) && stepped.qt >= 0 && Number.isFinite(stepped.qt));
});

test('moistBoundaryLayer skips lower cloud with net LW warming to find cooling deck above it', () => {
  const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false });
  const init = initializeState(m, {});
  init.forEach((a, k) => m.state[k].set(a));
  const [pi, theta, , surfaceT, q, qc] = m.state;
  const { K, C } = m.core.diagnostics;
  qc.fill(0);
  for (let i = 0; i < C; i++) {
    surfaceT[i] = 289;
    for (let k = K - 15; k < K; k++) { theta[k * C + i] = 290 + (K - 1 - k) * 0.6; q[k * C + i] = 0.006; }
    qc[(K - 4) * C + i] = 2e-5;
    qc[(K - 8) * C + i] = 3e-4;
  }
  m.core.diagnose(pi, theta, q, qc);
  const longwave = new Float64Array(K * C);
  for (let i = 0; i < C; i++) {
    longwave[(K - 4) * C + i] = 2;
    longwave[(K - 8) * C + i] = -40;
  }
  const bl = createBoundaryLayer(m.mesh, m.core, { diagnoseFirst: false, longwave });
  bl.diagnose(m.state);
  assert.equal(bl.cloudTopCooling[0], 40);
  assert.ok(bl.regime[0] === REGIME.COUPLED || bl.regime[0] === REGIME.DECOUPLED);
});

test('cpuFrameFields respects radiation seaDropletRadius and returns NaN for dropletRadius under aerosol flat', () => {
  const flat = createModel(new Grid(16), { ocean: false, radiation: { aerosol: 'flat' } });
  const initFlat = initializeState(flat, {});
  initFlat.forEach((a, k) => flat.state[k].set(a));
  const fFlat = cpuFrameFields(flat, { fields: ['dropletRadius'] });
  assert.ok(Number.isNaN(fFlat.dropletRadius[0]));

  const prog = createModel(new Grid(16), { ocean: false, radiation: { aerosol: 'prognostic', aerosolDroplet: true, seaDropletRadius: 14.0 } });
  const initProg = initializeState(prog, {});
  initProg.forEach((a, k) => prog.state[k].set(a));
  prog.aerosol.fields.fill(0);
  const fProg = cpuFrameFields(prog, { fields: ['dropletRadius'] });
  assert.ok(Math.abs(fProg.dropletRadius[0] - 15.0) < 1e-5, `got ${fProg.dropletRadius[0]}`);
});

test('GPU model exposes phaseExponent and matches CPU on layered overcast direct beam and dusty warm phaseSlope', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const opts = { ocean: false, radiation: { shortwave: 'layered', aerosol: 'prognostic', aerosolDroplet: true, seaDropletRadius: 14.0 } };
  const cpu = createModel(new Grid(16), opts);
  const gpu = await createGpuModel(new Grid(16), opts);
  assert.equal(gpu.moist.phaseExponent, cpu.moist.phaseExponent);
  const init = initializeState(cpu, {});
  init.forEach((a, k) => { cpu.state[k].set(a); gpu.state[k].set(a); });
  const { K, C, dSigma, g } = cpu.core.diagnostics;
  const kCloud = K - 4;
  for (let i = 0; i < C; i++) {
    cpu.state[5][kCloud * C + i] = 0.25 / (cpu.state[0][i] * dSigma[kCloud] / g);
    gpu.state[5][kCloud * C + i] = cpu.state[5][kCloud * C + i];
  }
  cpu.step(300);
  gpu.gpu.upload(gpu.state);
  await gpu.step(300);
  const gpuState = await gpu.gpu.download();
  let maxTheta = 0, maxU = 0;
  for (let x = 0; x < K * C; x++) {
    assert.ok(Number.isFinite(gpuState[1][x]), `finite GPU theta at ${x}`);
    maxTheta = Math.max(maxTheta, Math.abs(cpu.state[1][x] - gpuState[1][x]));
  }
  for (let x = 0; x < cpu.state[2].length; x++) maxU = Math.max(maxU, Math.abs(cpu.state[2][x] - gpuState[2][x]));
  assert.ok(maxTheta < 0.05 && maxU < 0.05, `CPU/GPU parity maxTheta=${maxTheta}, maxU=${maxU}`);
});
