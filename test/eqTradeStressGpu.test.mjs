import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography } from '../js/geography.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};
const { getDevice, readRanges } = gpuAvailable ? await import('../js/gpu/device.module.js') : {};

const N = 16, DT = 900;
const topography = syntheticTopography(90, 180, (lat, lon) => (Math.cos(lon) > 0 && Math.abs(lat) < 1.2 ? 300 : -4000));

function stats(cpu, gpu, mask = null) {
  let maxDiff = 0, sumSq = 0, sumRef = 0, n = 0;
  for (let x = 0; x < cpu.length; x++) {
    if (mask && !mask[x]) continue;
    const d = Math.abs(cpu[x] - gpu[x]);
    maxDiff = Math.max(maxDiff, d);
    sumSq += d * d;
    sumRef += cpu[x] * cpu[x];
    n++;
  }
  return { maxDiff, rmsRel: Math.sqrt(sumSq / Math.max(sumRef, 1e-300)), rms: Math.sqrt(sumSq / Math.max(n, 1)) };
}

function preparePair(cpu, gpu) {
  const C = cpu.mesh.nCells;
  const init = initializeState(cpu, {});
  for (let a = 0; a < init.length; a++) {
    for (let x = 0; x < init[a].length; x++) init[a][x] = Math.fround(init[a][x]);
    cpu.state[a].set(init[a]);
    gpu.state[a].set(init[a]);
  }
  for (let i = 0; i < C; i++) {
    if (cpu.geography.land[i]) {
      cpu.state[6][i] = 0;
      gpu.state[6][i] = 0;
    }
  }
  cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
  const savedLand = cpu.land.serialize();
  cpu.land.load(savedLand, cpu.state[6], 0, cpu.state[3]);
  gpu.load({ ocean: false });
  gpu.ocean.load(cpu.ocean.serialize({ restart: true }), gpu.state[3], gpu.state[6]);
  gpu.land.load(savedLand, gpu.state[6], 0, gpu.state[3]);
}

test('default GPU model keeps exact WGSL digest 6e266ae50dd0fd31 when momentumPrandtl is off', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const sha = (text) => createHash('sha256').update(text).digest('hex').slice(0, 16);
  const { device } = await getDevice(), compile = device.createShaderModule;
  const modules = {};
  let n = 0;
  device.createShaderModule = (descriptor) => { modules[`${descriptor.label ?? 'anonymous'}#${n++}`] = sha(descriptor.code); return compile.call(device, descriptor); };
  let model;
  try {
    model = await createGpuModel(new Grid(N), {});
    assert.equal(model.boundaryLayer.momentumPrandtl, false);
  } finally {
    device.createShaderModule = compile;
    model?.destroy();
  }
  const listed = Object.entries(modules).sort(([a], [b]) => a.localeCompare(b));
  const digest = sha(listed.map(([name, code]) => `${name}:${code}`).join('\n'));
  assert.equal(listed.length, 89);
  assert.equal(digest, '6e266ae50dd0fd31');
});

test('CPU vs WebGPU parity for boundaryLayer.momentumPrandtl true and richardsonCritical 0.25 over 4 coupled steps', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const blOpts = { momentumPrandtl: true, richardsonCritical: 0.25 };
  const opts = { topography, levels, ocean: { everySteps: 1, iceDrift: false }, boundaryLayer: blOpts };
  const offOpts = { topography, levels, ocean: { everySteps: 1, iceDrift: false }, boundaryLayer: { momentumPrandtl: false, richardsonCritical: 0.25 } };
  const cpu = createModel(new Grid(N), opts);
  const gpu = await createGpuModel(new Grid(N), opts);
  const gpuOff = await createGpuModel(new Grid(N), offOpts);
  try {
    assert.equal(cpu.boundaryLayer.momentumPrandtl, true);
    assert.equal(gpu.boundaryLayer.momentumPrandtl, true);
    preparePair(cpu, gpu);
    const C = cpu.mesh.nCells, K = cpu.core.K;
    for (let a = 0; a < cpu.state.length; a++) gpuOff.state[a].set(cpu.state[a]);
    gpuOff.load({ ocean: false });
    gpuOff.ocean.load(cpu.ocean.serialize({ restart: true }), gpuOff.state[3], gpuOff.state[6]);
    gpuOff.land.load(cpu.land.serialize(), gpuOff.state[6], 0, gpuOff.state[3]);

    cpu.step(DT);
    await gpu.step(DT);
    await gpuOff.step(DT);
    await gpu.sync();
    await gpuOff.sync();

    const PH = gpu.gpu.layout.PH;
    const [gpuMix1, gpuMixH1, gpuBuoy1] = await readRanges(gpu.gpu.device, gpu.gpu.buffers.PH, [
      { offset: PH.MIX, length: K * C },
      { offset: PH.MIXH, length: K * C },
      { offset: PH.BUOY, length: C },
    ]);
    const [offMix1, offMixH1] = await readRanges(gpuOff.gpu.device, gpuOff.gpu.buffers.PH, [
      { offset: gpuOff.gpu.layout.PH.MIX, length: K * C },
      { offset: gpuOff.gpu.layout.PH.MIXH, length: K * C },
    ]);

    const rMix1 = stats(cpu.boundaryLayer.mixing, gpuMix1);
    const rMixH1 = stats(cpu.boundaryLayer.scalarMixing, gpuMixH1);
    assert.ok(rMix1.rmsRel < 2e-2, `step 1 mixing rmsRel=${rMix1.rmsRel} max=${rMix1.maxDiff}`);
    assert.ok(rMixH1.rmsRel < 2e-2, `step 1 scalarMixing rmsRel=${rMixH1.rmsRel} max=${rMixH1.maxDiff}`);

    let reduced = 0;
    for (let i = 0; i < C; i++) {
      if (!(gpuBuoy1[i] > 0)) continue;
      for (let k = cpu.boundaryLayer.kTop; k < K - 1; k++) {
        const idx = k * C + i;
        if (offMix1[idx] > 1e-4 && gpuMix1[idx] < 0.9 * offMix1[idx]) {
          reduced++;
          assert.ok(Math.abs(gpuMixH1[idx] - offMixH1[idx]) <= 1e-4 * Math.max(1, offMixH1[idx]), `step 1 scalarMixing shifted at i=${i} k=${k}`);
        }
      }
    }
    assert.ok(reduced > 0, 'expected momentum mixing reduction on convective GPU columns');

    for (let s = 1; s < 4; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();

    const [gpuMix4, gpuMixH4] = await readRanges(gpu.gpu.device, gpu.gpu.buffers.PH, [
      { offset: PH.MIX, length: K * C },
      { offset: PH.MIXH, length: K * C },
    ]);
    const rMix4 = stats(cpu.boundaryLayer.mixing, gpuMix4);
    const rMixH4 = stats(cpu.boundaryLayer.scalarMixing, gpuMixH4);
    assert.ok(rMix4.rmsRel < 5e-2, `step 4 mixing rmsRel=${rMix4.rmsRel}`);
    assert.ok(rMixH4.rmsRel < 5e-2, `step 4 scalarMixing rmsRel=${rMixH4.rmsRel}`);

    const rPi = stats(cpu.state[0], gpu.state[0]);
    const rTh = stats(cpu.state[1], gpu.state[1]);
    const rU = stats(cpu.state[2], gpu.state[2]);
    const rTs = stats(cpu.state[3], gpu.state[3]);
    const rQ = stats(cpu.state[4], gpu.state[4]);
    assert.ok(rPi.rmsRel < 1e-4, `pi rmsRel=${rPi.rmsRel}`);
    assert.ok(rTh.rmsRel < 5e-4, `theta rmsRel=${rTh.rmsRel}`);
    assert.ok(rU.rmsRel < 2e-2, `u rmsRel=${rU.rmsRel}`);
    assert.ok(rTs.rmsRel < 1e-3, `surfaceT rmsRel=${rTs.rmsRel}`);
    assert.ok(rQ.rmsRel < 1.5e-2, `q rmsRel=${rQ.rmsRel}`);
  } finally {
    gpu.destroy();
    gpuOff.destroy();
  }
});

test('CPU vs WebGPU parity for dry turbulence with momentumPrandtl true', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const opts = { topography, levels, ocean: { everySteps: 1, iceDrift: false }, boundaryLayer: { turbulence: 'dry', momentumPrandtl: true, richardsonCritical: 0.25 } };
  const cpu = createModel(new Grid(N), opts);
  const gpu = await createGpuModel(new Grid(N), opts);
  try {
    preparePair(cpu, gpu);
    const C = cpu.mesh.nCells, K = cpu.core.K;
    for (let s = 0; s < 2; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();
    const PH = gpu.gpu.layout.PH;
    const [gpuMix, gpuMixH] = await readRanges(gpu.gpu.device, gpu.gpu.buffers.PH, [
      { offset: PH.MIX, length: K * C },
      { offset: PH.MIXH, length: K * C },
    ]);
    assert.ok(stats(cpu.boundaryLayer.mixing, gpuMix).rmsRel < 3e-2);
    assert.ok(stats(cpu.boundaryLayer.scalarMixing, gpuMixH).rmsRel < 3e-2);
    assert.ok(stats(cpu.state[2], gpu.state[2]).rmsRel < 2e-2);
  } finally {
    gpu.destroy();
  }
});
