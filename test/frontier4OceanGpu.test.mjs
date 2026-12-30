import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { createOcean as createCpuOcean, SALT_REFERENCE, displacedWeight } from '../js/ocean/layered.module.js';
import { inSituDensity, seawaterDensity } from '../js/ocean/seawater.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography, createGeography } from '../js/geography.module.js';
import { shelfBands } from './helpers/iceShelf.mjs';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};
const { getDevice } = gpuAvailable ? await import('../js/gpu/device.module.js') : {};

const N = 16, DT = 1350;
const topography = syntheticTopography(90, 180, (lat, lon) => (Math.cos(lon) > 0 && Math.abs(lat) < 1.2 ? 300 : -4000));
const BASE = { vertical: 'hybrid', everySteps: 1, iceDrift: false, iceExchange: 'instant' };

function stats(cpu, gpu, mask = null) {
  let maxDiff = 0, sumSq = 0, sumRef = 0, n = 0;
  for (let x = 0; x < cpu.length; x++) {
    if (mask && !mask[x]) continue;
    const d = Math.abs(cpu[x] - gpu[x]);
    maxDiff = Math.max(maxDiff, d);
    sumSq += d * d; sumRef += cpu[x] * cpu[x]; n++;
  }
  return { maxDiff, rmsRel: Math.sqrt(sumSq / Math.max(sumRef, 1e-300)), rms: Math.sqrt(sumSq / Math.max(n, 1)) };
}

function buildStress(mesh) {
  const stress = new Float64Array(mesh.nEdges);
  for (let e = 0; e < mesh.nEdges; e++) {
    const lon = Math.atan2(mesh.xEdge[3 * e + 1], mesh.xEdge[3 * e]);
    stress[e] = 0.08 * Math.sin(2 * mesh.latEdge[e]) * Math.cos(lon) + 0.01 * Math.sin(5 * lon);
  }
  return stress;
}

function cpuFields(ocean) {
  const T = Float64Array.from(ocean.Q, (q, n) => q / Math.max(1e-9, ocean.h[n]));
  const S = Float64Array.from(ocean.W, (w, n) => w / Math.max(1e-9, ocean.h[n]));
  return { h: ocean.h, u: ocean.u, T, S, eta: ocean.eta };
}

async function runParity(extra, { steps = 10, growIce = false } = {}) {
  const options = { ...BASE, ...extra };
  const cpuModel = createModel(new Grid(N), { topography });
  const init = initializeState(cpuModel, {});
  for (let a = 0; a < init.length; a++) cpuModel.state[a].set(init[a]);
  const mesh = cpuModel.mesh, C = mesh.nCells;
  for (let i = 0; i < C; i++) if (cpuModel.geography.land[i]) cpuModel.state[6][i] = 0;
  const surfaceT = Float64Array.from(cpuModel.state[3]);
  const ice = Float64Array.from(cpuModel.state[6]);
  const stress = buildStress(mesh);
  const cpu = createCpuOcean(mesh, { geography: cpuModel.geography, ...options });
  const gpuModel = await createGpuModel(new Grid(N), { topography, ocean: options });
  const gpu = gpuModel.oceanEngine;
  try {
    cpu.initialize(Float64Array.from(surfaceT), Float64Array.from(ice));
    await gpu.upload({
      ...cpu.serialize(), Q: cpu.Q, W: cpu.W, previousT0: cpu.T0,
      previousIceVolume: Float64Array.from(ice), fresh: new Float64Array(C),
      buoyancy: new Float64Array(C), flux: new Float64Array(C), capacity: cpu.capacity,
    }, Float64Array.from(surfaceT), Float64Array.from(ice));
    const flux = new Float64Array(C);
    for (let n = 0; n < steps; n++) {
      if (growIce) {
        for (let i = 0; i < C; i++) {
          if (!cpu.cellOcean[i]) continue;
          if (mesh.latCell[i] < -50 * Math.PI / 180) ice[i] += 0.08;
          else if (mesh.latCell[i] > 65 * Math.PI / 180 && ice[i] > 0.05) ice[i] -= 0.04;
        }
      }
      cpu.advance(Float64Array.from(surfaceT), Float64Array.from(ice), flux, stress, DT);
      await gpu.advance(Float64Array.from(surfaceT), Float64Array.from(ice), stress, DT);
    }
    const a = cpuFields(cpu), b = await gpu.download();
    const wet = Array.from(cpu.h, (v) => v > 1);
    const limits = { h: 1e-2, u: 2e-2, T: 1e-3, S: 2e-4, eta: 1e-2 };
    for (const f of ['h', 'u', 'T', 'S', 'eta']) {
      for (const v of b[f]) assert.ok(Number.isFinite(v), `${f} finite`);
      const r = stats(a[f], b[f], f === 'T' || f === 'S' ? wet : null);
      assert.ok(r.rmsRel < limits[f], `${JSON.stringify(extra)} ${f}: rmsRel ${r.rmsRel} >= ${limits[f]} (max ${r.maxDiff})`);
    }
    const cpuDiag = cpu.diagnostics(), gpuDiag = await gpu.diagnostics();
    assert.equal(gpuDiag.oceanDried, 0);
    assert.ok(Math.abs(cpuDiag.oceanSalinity - gpuDiag.oceanSalinity) < 1e-3);
  } finally {
    gpuModel.destroy();
  }
}

test('default GPU model keeps exact WGSL digest b60a561d91ae451f and allocates zero extra OD buffers when Frontier 4 options are off', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const sha = (text) => createHash('sha256').update(text).digest('hex').slice(0, 16);
  const { device } = await getDevice(), compile = device.createShaderModule;
  const modules = {};
  let n = 0;
  let plainOD, tbOD;
  device.createShaderModule = (descriptor) => { modules[`${descriptor.label ?? 'anonymous'}#${n++}`] = sha(descriptor.code); return compile.call(device, descriptor); };
  let model;
  try {
    model = await createGpuModel(new Grid(N), {});
    plainOD = model.oceanEngine.layout.OD;
  } finally {
    device.createShaderModule = compile;
    model?.destroy();
  }
  const listed = Object.entries(modules).sort(([a], [b]) => a.localeCompare(b));
  const digest = sha(listed.map(([name, code]) => `${name}:${code}`).join('\n'));
  assert.equal(listed.length, 85);
  assert.equal(digest, 'b60a561d91ae451f');
  assert.equal(plainOD.TB, undefined);

  const tbModel = await createGpuModel(new Grid(N), { ocean: { thermobaric: true } });
  try {
    tbOD = tbModel.oceanEngine.layout.OD;
    assert.ok(tbOD.TB !== undefined);
    assert.equal(tbOD.total - plainOD.total, tbModel.oceanEngine.layers * tbModel.oceanEngine.packing.C);
  } finally {
    tbModel.destroy();
  }
});

test('CPU/GPU parity at N=16 for brinePlume with saltTiming before and after', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  await runParity({ brinePlume: true, saltTiming: 'before' }, { steps: 8, growIce: true });
  await runParity({ brinePlume: true, saltTiming: 'after' }, { steps: 8, growIce: true });
});

test('CPU/GPU parity at N=16 for thermobaric', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  await runParity({ thermobaric: true }, { steps: 10 });
});

test('CPU/GPU parity at N=16 for brinePlume + thermobaric + thermobaricStability combined (before and after)', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  await runParity({ brinePlume: true, thermobaric: true, thermobaricStability: true, saltTiming: 'before' }, { steps: 10, growIce: true });
  await runParity({ brinePlume: true, thermobaric: true, thermobaricStability: true, saltTiming: 'after' }, { steps: 10, growIce: true });
});

test('CPU/GPU parity for thermobaric ice-shelf cavities and shelfLoadThermobaric conversion', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const { raster, options } = shelfBands(250);
  const setup = { topography: raster, geography: { ...options, iceShelves: 'cavity' }, ocean: { ...BASE, shelfMelt: false, thermobaric: true, thermobaricStability: true } };
  const cpuModel = createModel(new Grid(N), setup);
  const { mesh, geography } = cpuModel, C = mesh.nCells, E = mesh.nEdges;
  const cpu = createCpuOcean(mesh, { geography, ...setup.ocean });
  const gpuModel = await createGpuModel(new Grid(N), setup);
  const gpu = gpuModel.oceanEngine;
  try {
    const still = () => [271.65, 34.4];
    const skin = new Float64Array(C).fill(still()[0]), ice = new Float64Array(C), calm = new Float64Array(E), flux = new Float64Array(C);
    cpu.initialize(Float64Array.from(skin), ice);
    const saved = { ...cpu.serialize(), ...cpu.restartArrays(), flux: new Float64Array(C) };
    const L = cpu.layers;
    for (let i = 0; i < C; i++) {
      let sum = 0;
      for (let k = 0; k < L; k++) sum += saved.h[k * C + i];
      for (let k = 0; k < L; k++) {
        const n = k * C + i;
        if (sum > 0) saved.h[n] *= cpu.D[i] / sum;
        saved.Q[n] = saved.h[n] * still()[0]; saved.W[n] = saved.h[n] * still()[1];
        saved.T[n] = still()[0]; saved.S[n] = still()[1];
      }
      saved.eta[i] = 0; saved.previousT0[i] = still()[0];
      saved.shelfLoad[i] = geography.cavity[i] ? displacedWeight(geography.iceDraft[i], still, seawaterDensity) : 0;
    }
    delete saved.shelfLoadThermobaric;
    saved.u.fill(0);
    cpu.load(saved, Float64Array.from(skin), ice);
    gpu.upload(saved, Float64Array.from(skin), ice);
    for (let n = 0; n < 24; n++) {
      cpu.advance(Float64Array.from(skin), ice, flux, calm, 3600);
      await gpu.advance(Float64Array.from(skin), ice, calm, 3600);
    }
    const b = await gpu.download();
    const maxCpuU = cpu.u.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
    const maxGpuU = b.u.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
    assert.ok(maxCpuU < 1e-6 && maxGpuU < 1e-4, `cavity rest cpu ${maxCpuU} gpu ${maxGpuU}`);
    const ser = await gpu.serialize();
    assert.equal(ser.shelfLoadThermobaric, true);
  } finally {
    gpuModel.destroy();
  }
});
