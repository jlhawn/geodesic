import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { createOcean as createCpuOcean } from '../js/ocean/layered.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography } from '../js/geography.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { cloudSaturation, LATENT_HEAT } from '../js/physics/moist.module.js';
import { ADJUST_KERNELS } from '../js/gpu/physics.gpu.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuCore } = gpuAvailable ? await import('../js/gpu/core.gpu.js') : {};
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};

const topography = syntheticTopography(90, 180, (lat, lon) => (Math.cos(lon) > 0 && Math.abs(lat) < 1.2 ? 300 : -4000));
const BASE_OCEAN = { vertical: 'hybrid', everySteps: 1, iceDrift: false, iceExchange: 'instant' };
const N = 16, DT = 1350;

function stats(cpu, gpu, mask = null) {
  let maxDiff = 0, sumSq = 0, sumRef = 0;
  for (let x = 0; x < cpu.length; x++) {
    if (mask && !mask[x]) continue;
    const d = Math.abs(cpu[x] - gpu[x]);
    maxDiff = Math.max(maxDiff, d);
    sumSq += d * d; sumRef += cpu[x] * cpu[x];
  }
  return { maxDiff, rmsRel: Math.sqrt(sumSq / Math.max(sumRef, 1e-300)) };
}

function buildStress(mesh) {
  const stress = new Float64Array(mesh.nEdges);
  for (let e = 0; e < mesh.nEdges; e++) {
    const lon = Math.atan2(mesh.xEdge[3 * e + 1], mesh.xEdge[3 * e]);
    stress[e] = 0.08 * Math.sin(2 * mesh.latEdge[e]) * Math.cos(lon) + 0.01 * Math.sin(5 * lon);
  }
  return stress;
}

async function oceanParity(label, extraOptions, limits = { h: 2e-2, u: 2e-2, T: 3e-4, S: 5e-5, eta: 5e-3 }) {
  const options = { ...BASE_OCEAN, ...extraOptions };
  const cpuModel = createModel(new Grid(N), { topography });
  const init = initializeState(cpuModel, {});
  for (let a = 0; a < init.length; a++) cpuModel.state[a].set(init[a]);
  for (let i = 0; i < cpuModel.mesh.nCells; i++) if (cpuModel.geography.land[i]) cpuModel.state[6][i] = 0;
  const surfaceT = Float64Array.from(cpuModel.state[3]), ice = Float64Array.from(cpuModel.state[6]), stress = buildStress(cpuModel.mesh);
  const cpu = createCpuOcean(cpuModel.mesh, { geography: cpuModel.geography, ...options });
  const gpuModel = await createGpuModel(new Grid(N), { topography, ocean: options });
  const gpu = gpuModel.oceanEngine;
  const C = cpuModel.mesh.nCells;
  cpu.initialize(Float64Array.from(surfaceT), ice);
  gpu.initialize(Float64Array.from(surfaceT), ice);
  await gpu.upload({ ...cpu.serialize(), Q: cpu.Q, W: cpu.W, previousT0: cpu.T0, previousIceVolume: ice, fresh: new Float64Array(C), buoyancy: new Float64Array(C), flux: new Float64Array(C), capacity: cpu.capacity }, Float64Array.from(surfaceT), ice);
  const flux = new Float64Array(C);
  const wet = Array.from(cpu.h, (v) => v > 1);
  for (let step = 0; step < 3; step++) {
    cpu.advance(Float64Array.from(surfaceT), ice, flux, stress, DT);
    await gpu.advance(Float64Array.from(surfaceT), ice, stress, DT);
  }
  const Tcpu = Float64Array.from(cpu.Q, (q, n) => q / Math.max(1e-9, cpu.h[n]));
  const Scpu = Float64Array.from(cpu.W, (w, n) => w / Math.max(1e-9, cpu.h[n]));
  const a = { h: cpu.h, u: cpu.u, T: Tcpu, S: Scpu, eta: cpu.eta };
  const b = await gpu.download();
  for (const f of ['h', 'u', 'T', 'S', 'eta']) {
    const r = stats(a[f], b[f], f === 'T' || f === 'S' ? wet : null);
    assert.ok(r.rmsRel < limits[f], `${label} ${f} rmsRel ${r.rmsRel} >= ${limits[f]} (maxDiff ${r.maxDiff})`);
  }
}

test('GPU parity: moist iceFallMelt freezing + phaseExponent 2 + bergeronScaling iceFraction + marineStratiform', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl34');
  const moistOpts = { plumeEntrainmentLaw: 'gregory', iceFallMelt: 'freezing', phaseExponent: 2, aerosolPhase: false, bergeronAutoconversion: true, bergeronScaling: 'iceFraction', marineStratiform: true };
  const model = createModel(new Grid(16), { ocean: false, levels, moist: moistOpts });
  const { mesh, core } = model, { K, C, sigmaMid, dSigma, g, cp, exnerLayer } = core.diagnostics;
  const [pi, theta, , surfaceT, q, qc] = model.state;
  let seed = 42;
  const random = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; };
  for (let pass = 0; pass < 3; pass++) {
    core.diagnose(pi.fill(1e5), theta, q, qc);
    for (let i = 0; i < C; i++) for (let k = 0; k < K; k++) {
      const x = k * C + i, p = 1e5 * sigmaMid[k], T = Math.max(205, 290 - 6.5e-3 * 7400 * Math.log(1e5 / p));
      theta[x] = T / exnerLayer[x];
      if (pass === 0) { q[x] = (0.4 + 0.65 * random()) * cloudSaturation(T, p, true, 273.15, 235.15, {}, 2).qs; qc[x] = random() < 0.35 ? 2.5e-4 * random() : 0; }
    }
  }
  surfaceT.fill(285);
  for (const arr of model.state) for (let x = 0; x < arr.length; x++) arr[x] = Math.fround(arr[x]);
  core.diagnose(pi, theta, q, qc);
  const exner = Float64Array.from(exnerLayer);
  const budget = (th, qq, cc, i) => { let h = 0, w = 0; for (let k = 0; k < K; k++) { const x = k * C + i, m = pi[i] * dSigma[k] / g; h += (cp * th[x] * exner[x] + LATENT_HEAT * qq[x]) * m; w += (qq[x] + cc[x]) * m; } return { h, w }; };
  const before = Array.from({ length: C }, (_, i) => budget(theta, q, qc, i));
  const gpu = await createGpuCore(mesh, { levels, physics: { ...moistOpts, radiation: { phaseExponent: 2 } } });
  const { device, buffers, kernels } = gpu;
  gpu.upload(model.state);
  gpu.uploadPhysics({ mlmGate: model.radiation.mlmGate, concentration: model.seaIce.concentration });
  const dt = 600;
  device.queue.writeBuffer(buffers.P, 0, Float32Array.from([dt, 0, 1, 0, 0, 0, 0, 0]));
  const group = device.createBindGroup({ layout: kernels.adjustMix.getBindGroupLayout(0), entries: [buffers.MI, buffers.MF, buffers.LV, buffers.S, buffers.K1, buffers.D, buffers.P, buffers.PH].map((buffer, binding) => ({ binding, resource: { buffer } })) });
  const encoder = device.createCommandEncoder(), computePass = encoder.beginComputePass();
  for (const name of ADJUST_KERNELS) { computePass.setPipeline(kernels[name]); computePass.setBindGroup(0, group); computePass.dispatchWorkgroups(Math.ceil(C / 64)); }
  computePass.end();
  device.queue.submit([encoder.finish()]);
  const after = await gpu.download(), ph = await gpu.downloadPhysics();
  model.moist.precipitation.fill(0);
  model.phases.adjust(0, C, dt);
  let worstH = 0, worstW = 0, worstTheta = 0, worstQ = 0, worstQc = 0;
  for (let i = 0; i < C; i++) {
    const g1 = budget(after[1], after[4], after[5], i);
    worstH = Math.max(worstH, Math.abs(g1.h - before[i].h) / before[i].h);
    worstW = Math.max(worstW, Math.abs(g1.w + ph.STEPRAIN[i] - before[i].w) / before[i].w);
    for (let k = 0; k < K; k++) {
      const x = k * C + i;
      worstTheta = Math.max(worstTheta, Math.abs(theta[x] - after[1][x]));
      worstQ = Math.max(worstQ, Math.abs(q[x] - after[4][x]));
      worstQc = Math.max(worstQc, Math.abs(qc[x] - after[5][x]));
    }
  }
  assert.ok(worstH < 1e-6 && worstW < 2e-6, `GPU conservation h=${worstH} w=${worstW}`);
  assert.ok(worstTheta < 2e-3 && worstQ < 2e-6 && worstQc < 2e-7, `GPU/CPU parity theta=${worstTheta} q=${worstQ} qc=${worstQc}`);
});

test('GPU parity: MACv2 aerosolPhase supercooled liquid coupling', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl34');
  const runCase = async (radExtra, moistExtra) => {
    const radOpts = { aerosol: 'mac', stratus: true, clearSkyPass: true, ...radExtra };
    const moistOpts = { plumeEntrainmentLaw: 'gregory', iceFallMelt: 'freezing', ...moistExtra };
    const model = createModel(new Grid(16), { ocean: false, levels, radiation: radOpts, moist: moistOpts, surface: { exchange: 'roughness' } });
    initializeState(model, {}).forEach((values, a) => model.state[a].set(values));
    const { K, C, sigmaMid, exnerLayer } = model.core.diagnostics, [pi, theta, , , q, qc] = model.state;
    for (let k = 0; k < K; k++) {
      if (sigmaMid[k] < 0.45 || sigmaMid[k] > 0.85) continue;
      for (let i = 0; i < C; i++) {
        const x = k * C + i, T = theta[x] * exnerLayer[x];
        if (T < 273.15 && T > 235.15) {
          q[x] = cloudSaturation(T, pi[i] * sigmaMid[k], false, 273.15, 235.15, {}).qs;
          qc[x] = 2.5e-4;
        }
      }
    }
    model.time = 300 * 86400;
    const meanTheta = Float64Array.from({ length: K }, (_, k) => {
      let s = 0, a = 0;
      for (let i = 0; i < C; i++) { s += model.mesh.areaCell[i] * theta[k * C + i]; a += model.mesh.areaCell[i]; }
      return s / a;
    });
    const gpu = await createGpuCore(model.mesh, { levels, nu4: model.core.nu4, nu4Theta: model.core.nu4Theta, divergenceDamping: model.core.divergenceDamping, referenceTheta: meanTheta, physics: { ...radOpts, ...moistOpts, surfaceExchange: 'roughness' } });
    gpu.upload(model.state);
    gpu.uploadPhysics({});
    for (let n = 0; n < 3; n++) { const t = model.time; model.step(600); await gpu.stepModel(600, t); }
    const after = await gpu.download(), ph = await gpu.downloadPhysics();
    for (const buffer of Object.values(gpu.buffers)) buffer.destroy();
    return { model, after, ph };
  };
  const base = await runCase({ phaseExponent: 1, aerosolPhase: false }, { phaseExponent: 1, aerosolPhase: false });
  const aer = await runCase({ phaseExponent: 2.2, aerosolPhase: true }, { phaseExponent: 2.2, aerosolPhase: true });
  const { C } = aer.model.core.diagnostics;
  const thStat = stats(aer.model.state[1], aer.after[1]);
  const qStat = stats(aer.model.state[4], aer.after[4]);
  const qcStat = stats(aer.model.state[5], aer.after[5]);
  const reflStat = stats(aer.model.radiation.summed.reflectedSolar, aer.ph.REFLSUM.subarray(0, C));
  const areaMean = (arr) => { let s = 0, a = 0; for (let i = 0; i < C; i++) { s += aer.model.mesh.areaCell[i] * arr[i]; a += aer.model.mesh.areaCell[i]; } return s / a; };
  const cpuDeltaRefl = areaMean(aer.model.radiation.summed.reflectedSolar) - areaMean(base.model.radiation.summed.reflectedSolar);
  const gpuDeltaRefl = areaMean(aer.ph.REFLSUM) - areaMean(base.ph.REFLSUM);
  assert.ok(Math.abs(cpuDeltaRefl) > 0.5, `aerosolPhase should move supercooled cloud reflection on CPU (deltaRefl=${cpuDeltaRefl})`);
  assert.ok(Math.abs(gpuDeltaRefl - cpuDeltaRefl) < 0.05 * Math.abs(cpuDeltaRefl) + 0.05, `aerosolPhase deltaRefl GPU=${gpuDeltaRefl} vs CPU=${cpuDeltaRefl}`);
  assert.ok(thStat.rmsRel < 1e-4 && qStat.rmsRel < 2e-3 && qcStat.rmsRel < 5e-3 && reflStat.rmsRel < 2e-3, `aerosolPhase parity theta=${thStat.rmsRel} q=${qStat.rmsRel} qc=${qcStat.rmsRel} refl=${reflStat.rmsRel}`);
});

test('GPU parity: Priority 1 ocean (convectivePe centered + saltTiming before)', { skip: !gpuAvailable && 'webgpu not installed' }, () => oceanParity('P1', { convectivePe: 'centered', saltTiming: 'before' }));

test('GPU parity: Priority 3 ocean (deepLayerMinima compact + isoneutralLayers all + eddyStructure visbeck)', { skip: !gpuAvailable && 'webgpu not installed' }, () => oceanParity('P3', { deepLayerMinima: 'compact', isoneutralDiffusion: true, isoneutralLayers: 'all', eddyStructure: 'visbeck' }));

test('GPU parity: Priority 4 ocean (edgeThickness upwind)', { skip: !gpuAvailable && 'webgpu not installed' }, () => oceanParity('P4', { edgeThickness: 'upwind' }));

test('GPU parity: Priority 5 ocean (MLE waveSpeed latitude + residual mixed)', { skip: !gpuAvailable && 'webgpu not installed' }, () => oceanParity('P5', { mixedLayerRestratification: { coefficient: 50, waveSpeed: 'latitude', residual: 'mixed' } }));

test('GPU parity: all ocean dipole fixes combined', { skip: !gpuAvailable && 'webgpu not installed' }, () => oceanParity('ALL', {
  convectivePe: 'centered',
  saltTiming: 'before',
  deepLayerMinima: 'compact',
  isoneutralDiffusion: true,
  isoneutralLayers: 'all',
  eddyStructure: 'visbeck',
  edgeThickness: 'upwind',
  mixedLayerRestratification: { coefficient: 50, waveSpeed: 'latitude', residual: 'mixed' },
}));
