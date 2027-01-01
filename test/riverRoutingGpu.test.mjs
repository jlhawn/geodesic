import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography } from '../js/geography.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};
const { getDevice } = gpuAvailable ? await import('../js/gpu/device.module.js') : {};

const N = 16, DT = 900;
const topography = syntheticTopography(90, 180, (lat, lon) => (Math.cos(lon) > 0.15 && Math.abs(lat) < 1.1 ? Math.max(50, 1600 * (Math.cos(lon) - 0.15) * Math.cos(lat)) : -4000));

function stats(a, b) {
  let maxDiff = 0, sumSq = 0, sumRef = 0;
  for (let i = 0; i < a.length; i++) {
    const d = Math.abs(a[i] - b[i]);
    if (d > maxDiff) maxDiff = d;
    sumSq += d * d;
    sumRef += a[i] * a[i];
  }
  return { maxDiff, rmsRel: Math.sqrt(sumSq / Math.max(sumRef, 1e-300)) };
}

test('default GPU model preserves exact WGSL digest 6e266ae50dd0fd31 when riverRouting is off', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const sha = (text) => createHash('sha256').update(text).digest('hex').slice(0, 16);
  const { device } = await getDevice(), compile = device.createShaderModule;
  const modules = {};
  let n = 0;
  device.createShaderModule = (descriptor) => { modules[`${descriptor.label ?? 'anonymous'}#${n++}`] = sha(descriptor.code); return compile.call(device, descriptor); };
  let model;
  try {
    model = await createGpuModel(new Grid(N), {});
    assert.equal(model.oceanEngine.layout.OD.RIVSTOR, undefined);
  } finally {
    device.createShaderModule = compile;
    model?.destroy();
  }
  const listed = Object.entries(modules).sort(([a], [b]) => a.localeCompare(b));
  const digest = sha(listed.map(([name, code]) => `${name}:${code}`).join('\n'));
  assert.equal(listed.length, 89);
  assert.equal(digest, '6e266ae50dd0fd31');
});

test('CPU vs WebGPU parity for ocean.riverRouting with biology and frame discharge readback', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const opts = { topography, levels, ocean: { everySteps: 1, iceDrift: false, biology: true, riverRouting: true } };
  const cpu = createModel(new Grid(N), opts);
  const gpu = await createGpuModel(new Grid(N), opts);
  try {
    const C = cpu.mesh.nCells;
    const init = initializeState(cpu, {});
    for (let a = 0; a < init.length; a++) {
      for (let x = 0; x < init[a].length; x++) init[a][x] = Math.fround(init[a][x]);
      cpu.state[a].set(init[a]);
      gpu.state[a].set(init[a]);
    }
    for (let i = 0; i < C; i++) if (cpu.geography.land[i]) { cpu.state[6][i] = 0; gpu.state[6][i] = 0; }
    cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
    const net = cpu.ocean.riverNetwork;
    for (let k = 0; k < net.nLand; k++) cpu.ocean.riverStorage[net.order[k]] = Math.fround(1e9 * (1 + (k % 5)));
    const savedOcean = cpu.ocean.serialize({ restart: true });
    const savedLand = cpu.land.serialize();
    cpu.land.load(savedLand, cpu.state[6], 0, cpu.state[3]);
    gpu.load({ ocean: false });
    gpu.ocean.load(savedOcean, gpu.state[3], gpu.state[6]);
    gpu.land.load(savedLand, gpu.state[6], 0, gpu.state[3]);

    for (let s = 0; s < 6; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();

    const cFrame = cpuFrameFields(cpu, { fields: ['riverDischarge', 'chlorophyll'] });
    const gFrame = (await gpu.beginFrame({ fields: ['riverDischarge', 'chlorophyll'] })).fields;
    const gOcean = await gpu.oceanEngine.download();

    const rStor = stats(cpu.ocean.riverStorage, gOcean.riverStorage);
    const rDisch = stats(cFrame.riverDischarge, gFrame.riverDischarge);
    assert.ok(rStor.rmsRel < 5e-3, `riverStorage rmsRel=${rStor.rmsRel}`);
    assert.ok(rDisch.rmsRel < 5e-3, `riverDischarge rmsRel=${rDisch.rmsRel}`);

    let maxQ = 0;
    for (let i = 0; i < C; i++) maxQ = Math.max(maxQ, gFrame.riverDischarge[i]);
    assert.ok(maxQ > 1e4, `expected realistic discharge on GPU, got ${maxQ}`);
  } finally {
    gpu.destroy();
  }
});

test('CPU vs WebGPU parity for ocean.riverGroundwater baseflow and groundwater frame field', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const opts = { topography, levels, ocean: { everySteps: 1, iceDrift: false, biology: true, riverRouting: true, riverGroundwater: true } };
  const cpu = createModel(new Grid(N), opts);
  const gpu = await createGpuModel(new Grid(N), opts);
  try {
    const C = cpu.mesh.nCells;
    const init = initializeState(cpu, {});
    for (let a = 0; a < init.length; a++) {
      for (let x = 0; x < init[a].length; x++) init[a][x] = Math.fround(init[a][x]);
      cpu.state[a].set(init[a]);
      gpu.state[a].set(init[a]);
    }
    for (let i = 0; i < C; i++) if (cpu.geography.land[i]) { cpu.state[6][i] = 0; gpu.state[6][i] = 0; }
    cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
    const net = cpu.ocean.riverNetwork;
    for (let k = 0; k < net.nLand; k++) {
      const i = net.order[k];
      cpu.ocean.riverStorage[i] = Math.fround(5e8 * (1 + (k % 3)));
      cpu.ocean.riverGroundwater[i] = Math.fround(0.2 * cpu.mesh.areaCell[i] * (1 + (k % 4) * 0.5));
    }
    const savedOcean = cpu.ocean.serialize({ restart: true });
    const savedLand = cpu.land.serialize();
    cpu.land.load(savedLand, cpu.state[6], 0, cpu.state[3]);
    gpu.load({ ocean: false });
    gpu.ocean.load(savedOcean, gpu.state[3], gpu.state[6]);
    gpu.land.load(savedLand, gpu.state[6], 0, gpu.state[3]);

    for (let s = 0; s < 6; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();

    const cFrame = cpuFrameFields(cpu, { fields: ['riverDischarge', 'groundwater'] });
    const gFrame = (await gpu.beginFrame({ fields: ['riverDischarge', 'groundwater'] })).fields;
    const gOcean = await gpu.oceanEngine.download();

    const rGw = stats(cpu.ocean.riverGroundwater, gOcean.riverGroundwater);
    const rStor = stats(cpu.ocean.riverStorage, gOcean.riverStorage);
    const rDisch = stats(cFrame.riverDischarge, gFrame.riverDischarge);
    assert.ok(rGw.rmsRel < 1e-4, `riverGroundwater rmsRel=${rGw.rmsRel}`);
    assert.ok(rStor.rmsRel < 5e-3, `riverStorage rmsRel=${rStor.rmsRel}`);
    assert.ok(rDisch.rmsRel < 5e-3, `riverDischarge rmsRel=${rDisch.rmsRel}`);

    let landChecked = 0, seaChecked = 0;
    for (let i = 0; i < C; i++) {
      if (cpu.geography.land[i]) {
        assert.ok(Number.isFinite(gFrame.groundwater[i]) && gFrame.groundwater[i] > 100);
        assert.ok(Math.abs(cFrame.groundwater[i] - gFrame.groundwater[i]) / cFrame.groundwater[i] < 1e-4);
        landChecked++;
      } else {
        assert.ok(Number.isNaN(gFrame.groundwater[i]));
        seaChecked++;
      }
    }
    assert.ok(landChecked > 50 && seaChecked > 50);
  } finally {
    gpu.destroy();
  }
});
