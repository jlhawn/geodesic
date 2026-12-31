import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { createOcean as createCpuOcean } from '../js/ocean/layered.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography, encodeLandIce, decodeLandIce } from '../js/geography.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { saturationHumidity } from '../js/physics/moist.module.js';
import { AEROSOL_FIELD } from '../js/aerosol.module.js';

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

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};
const { getDevice } = gpuAvailable ? await import('../js/gpu/device.module.js') : {};

const N = 16, DT = 1350;
const topography = syntheticTopography(90, 180, (lat, lon) => ((Math.cos(lon) > 0 && Math.abs(lat) < 0.9) || lat < -1.26 ? 300 : -4000));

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

test('default GPU model preserves exact WGSL digest 6e266ae50dd0fd31 and allocates zero extra OD/PH buffers', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const sha = (text) => createHash('sha256').update(text).digest('hex').slice(0, 16);
  const { device } = await getDevice(), compile = device.createShaderModule;
  const modules = {};
  let n = 0;
  let plainOD, plainPH;
  device.createShaderModule = (descriptor) => { modules[`${descriptor.label ?? 'anonymous'}#${n++}`] = sha(descriptor.code); return compile.call(device, descriptor); };
  let model;
  try {
    model = await createGpuModel(new Grid(N), {});
    plainOD = model.oceanEngine.layout.OD;
    plainPH = model.gpu.layout.PH;
  } finally {
    device.createShaderModule = compile;
    model?.destroy();
  }
  const listed = Object.entries(modules).sort(([a], [b]) => a.localeCompare(b));
  const digest = sha(listed.map(([name, code]) => `${name}:${code}`).join('\n'));
  assert.equal(listed.length, 89);
  assert.equal(digest, '6e266ae50dd0fd31');
  assert.equal(plainOD.BERG, undefined);
  assert.equal(plainPH.DMSTAU, undefined);
});

test('CPU vs WebGPU parity for moist.autoconversionLaw sundqvist in ramp and memory phases', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  for (const [label, radiation, moist] of [
    ['ramp', { aerosol: 'prognostic', cloudPhase: 'ramp' }, { autoconversionLaw: 'sundqvist', iceDeposition: false }],
    ['memory', { aerosol: 'prognostic', cloudPhase: 'memory' }, { autoconversionLaw: 'sundqvist', iceDeposition: true }],
  ]) {
    const opts = { ocean: false, levels, radiation, moist };
    const cpu = createModel(new Grid(N), opts);
    const gpu = await createGpuModel(new Grid(N), opts);
    try {
      const init = initializeState(cpu, {});
      init.forEach((a, k) => { cpu.state[k].set(a); gpu.state[k].set(a); });
      const { K, C, sigmaMid, exnerLayer } = cpu.core.diagnostics;
      cpu.core.diagnose(cpu.state[0], cpu.state[1], cpu.state[4], cpu.state[5]);
      for (let i = 0; i < C; i++) {
        const kLow = K - 8, idx = kLow * C + i;
        const p = cpu.state[0][i] * sigmaMid[kLow];
        const T = 274;
        cpu.state[1][idx] = T / exnerLayer[idx]; gpu.state[1][idx] = T / exnerLayer[idx];
        const qs = saturationHumidity(T, p);
        cpu.state[4][idx] = qs; gpu.state[4][idx] = qs;
        const qc = i % 2 === 0 ? 5e-5 : 4e-4;
        cpu.state[5][idx] = qc; gpu.state[5][idx] = qc;
      }
      gpu.load();
      for (let s = 0; s < 3; s++) {
        cpu.step(300);
        await gpu.step(300);
      }
      await gpu.sync();
      const rQc = stats(cpu.state[5], gpu.state[5]);
      const rT = stats(cpu.state[1], gpu.state[1]);
      assert.ok(rQc.rmsRel < 5e-2, `${label} qc rmsRel ${rQc.rmsRel}`);
      assert.ok(rT.rmsRel < 5e-4, `${label} theta rmsRel ${rT.rmsRel}`);
    } finally {
      gpu.destroy();
    }
  }
});

test('CPU vs WebGPU parity for radiation.dmsTwomey with marineDms and aerosolDroplet', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const opts = {
    topography,
    levels,
    ocean: { everySteps: 1, iceDrift: false, biology: true },
    radiation: { shortwave: 'layered', aerosol: 'prognostic', marineDms: true, aerosolDroplet: true, dmsTwomey: true },
  };
  const cpu = createModel(new Grid(N), opts);
  const gpu = await createGpuModel(new Grid(N), opts);
  try {
    const C = cpu.mesh.nCells;
    const init = initializeState(cpu, {});
    for (let a = 0; a < init.length; a++) { cpu.state[a].set(init[a]); gpu.state[a].set(init[a]); }
    for (let i = 0; i < C; i++) if (cpu.geography.land[i]) { cpu.state[6][i] = 0; gpu.state[6][i] = 0; }
    cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
    const { K, sigmaMid, exnerLayer } = cpu.core.diagnostics;
    cpu.core.diagnose(cpu.state[0], cpu.state[1], cpu.state[4], cpu.state[5]);
    for (let i = 0; i < C; i++) {
      if (cpu.geography.land[i]) continue;
      const kLow = K - 6, idx = kLow * C + i;
      const T = cpu.state[1][idx] * exnerLayer[idx];
      cpu.state[4][idx] = saturationHumidity(T, cpu.state[0][i] * sigmaMid[kLow]);
      gpu.state[4][idx] = cpu.state[4][idx];
      cpu.state[5][idx] = 2e-4; gpu.state[5][idx] = 2e-4;
      cpu.aerosol.dms[(K - 1) * C + i] = 1e-8;
      gpu.aerosol.dms[(K - 1) * C + i] = 1e-8;
    }
    cpu.aerosol.syncOptics(cpu.state[0]);
    gpu.aerosol.syncOptics(gpu.state[0]);
    gpu.load({ ocean: false });
    gpu.ocean.load(cpu.ocean.serialize({ restart: true }), gpu.state[3], gpu.state[6]);
    gpu.land.load(cpu.land.serialize(), gpu.state[6], 0, gpu.state[3]);

    for (let s = 0; s < 3; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();
    const rAsr = stats(cpu.radiation.meanAbsorbedSolar, gpu.radiation.meanAbsorbedSolar);
    const rDms = stats(cpu.aerosol.dmsDepth, gpu.aerosol.dmsDepth);
    assert.ok(rAsr.rmsRel < 2e-2, `dmsTwomey ASR rmsRel ${rAsr.rmsRel}`);
    assert.ok(rDms.rmsRel < 5e-2, `dmsTwomey dmsDepth rmsRel ${rDms.rmsRel}`);
    const cpuFine = cpu.aerosol.fields.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C);
    const gpuFine = gpu.aerosol.fields.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C);
    assert.ok(stats(cpuFine, gpuFine, cpu.ocean.cellOcean).rmsRel < 5e-2);
  } finally {
    gpu.destroy();
  }
});

test('CPU vs WebGPU parity for ocean.icebergMelt with saltTiming before and after', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const { raster, options } = antarcticShelfSetup();
  for (const saltTiming of ['before', 'after']) {
    const setup = {
      topography: raster,
      geography: { ...options, iceShelves: 'cavity' },
      ocean: { everySteps: 1, iceDrift: false, iceExchange: 'instant', shelfMelt: true, saltTiming, icebergMelt: true },
    };
    const cpuModel = createModel(new Grid(N), setup);
    const { mesh, geography } = cpuModel, C = mesh.nCells, E = mesh.nEdges;
    const cpu = createCpuOcean(mesh, { geography, ...setup.ocean });
    const gpuModel = await createGpuModel(new Grid(N), setup);
    const gpu = gpuModel.oceanEngine;
    try {
      assert.ok(gpu.layout.OD.BERG !== undefined);
      const surfaceT = new Float64Array(C).fill(275.15);
      const ice = new Float64Array(C);
      const stress = new Float64Array(E);
      const flux = new Float64Array(C);
      cpu.initialize(Float64Array.from(surfaceT), Float64Array.from(ice));
      const runoff = new Float64Array(C);
      for (let j = 0; j < C; j++) if (!cpu.cellOcean[j] && mesh.latCell[j] < -60 * Math.PI / 180) runoff[j] = 10;
      cpu.accumulate(null, null, DT, runoff, runoff);
      await gpu.upload({
        ...cpu.serialize(), ...cpu.restartArrays(), flux: new Float64Array(C),
      }, Float64Array.from(surfaceT), Float64Array.from(ice));
      for (let s = 0; s < 3; s++) {
        if (s > 0) {
          cpu.accumulate(null, null, DT, runoff, runoff);
          gpu.putSection('FRESH', cpu.fresh);
          gpu.putSection('CALVED', cpu.calved);
        }
        cpu.advance(Float64Array.from(surfaceT), Float64Array.from(ice), flux, stress, DT);
        await gpu.advance(Float64Array.from(surfaceT), Float64Array.from(ice), stress, DT);
      }
      const down = await gpu.download();
      const cpuT = Float64Array.from(cpu.Q, (q, n) => q / Math.max(1e-9, cpu.h[n]));
      const cpuS = Float64Array.from(cpu.W, (w, n) => w / Math.max(1e-9, cpu.h[n]));
      const wet = Array.from(cpu.h, (v) => v > 1);
      const rT = stats(cpuT, down.T, wet);
      const rS = stats(cpuS, down.S, wet);
      assert.ok(rT.rmsRel < 1e-3, `icebergMelt ${saltTiming} T rmsRel ${rT.rmsRel}`);
      assert.ok(rS.rmsRel < 2e-4, `icebergMelt ${saltTiming} S rmsRel ${rS.rmsRel}`);
    } finally {
      gpuModel.destroy();
    }
  }
});
