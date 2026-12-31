import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { readTopography } from '../js/geography.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { saturationHumidity } from '../js/physics/moist.module.js';
import { startPlaceholders } from '../js/physics/land.module.js';
import { AEROSOL_FIELD } from '../js/aerosol.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};
const { getDevice } = gpuAvailable ? await import('../js/gpu/device.module.js') : {};

const N = 16;
const topography = readTopography('etopo1');
const levels = sigmaInterfaces('bl34');
const neutralCarbon = startPlaceholders().neutral.carbon;

const JORDAN = [
  [1015, 26.3, 18.9], [1000, 25.4, 18.4], [950, 22.2, 16.6], [900, 19.6, 14.4], [850, 17.3, 12.4],
  [800, 14.8, 10.5], [750, 12.0, 8.8], [700, 8.9, 7.4], [650, 5.6, 6.0], [600, 1.8, 4.7],
  [550, -2.3, 3.6], [500, -6.9, 2.6], [450, -11.9, 1.8], [400, -17.3, 1.2], [350, -24.4, 0.66],
  [300, -32.4, 0.35], [250, -42.1, 0.14], [200, -54.0, 0.04], [175, -60.2, 0.02], [150, -67.2, 0.01],
  [125, -73.0, 0.005], [100, -73.3, 0.003], [70, -69, 0.003], [50, -62, 0.003], [30, -55, 0.003],
  [10, -45, 0.003], [1, -20, 0.003],
];

function jordan(p) {
  if (p >= 100 * JORDAN[0][0]) return { T: 273.15 + JORDAN[0][1], q: 1e-3 * JORDAN[0][2] };
  const x = Math.log(p);
  for (let n = 0; n < JORDAN.length - 1; n++) {
    const [p0, t0, q0] = JORDAN[n], [p1, t1, q1] = JORDAN[n + 1];
    if ((p <= 100 * p0 && p >= 100 * p1) || n === JORDAN.length - 2) {
      const f = Math.max(0, (x - Math.log(100 * p0)) / (Math.log(100 * p1) - Math.log(100 * p0)));
      return { T: 273.15 + t0 + f * (t1 - t0), q: 1e-3 * (q0 + f * (q1 - q0)) };
    }
  }
  return null;
}

function seedHotTropics(model) {
  const { K, C, sigmaMid, exnerLayer } = model.core.diagnostics;
  const [pi, theta, , surfaceT, q, qc] = model.state;
  const lat = model.mesh.latCell, land = model.geography.land;
  for (let i = 0; i < C; i++) {
    if (Math.abs(lat[i]) > 0.55) continue;
    surfaceT[i] = land[i] ? 309.0 : 301.5;
    model.core.diagnoseColumn(i, pi, theta, q, qc);
    for (let k = K - 1; k >= 0; k--) {
      const idx = k * C + i, p = pi[i] * sigmaMid[k];
      const air = jordan(p);
      const qs = saturationHumidity(air.T, p);
      const extraT = land[i] && p > 86000 ? 6.0 * (p - 86000) / (100000 - 86000) : 0;
      const T = air.T + extraT;
      theta[idx] = T / exnerLayer[idx];
      q[idx] = Math.min(air.q, saturationHumidity(T, p));
      qc[idx] = 0;
    }
  }
}

function prepare(model) {
  const C = model.mesh.nCells, land = model.geography.land;
  const init = initializeState(model, {});
  for (let a = 0; a < init.length; a++) model.state[a].set(init[a]);
  for (let i = 0; i < C; i++) if (land[i]) model.state[6][i] = 0;
  seedHotTropics(model);
  if (model.load) model.load();
  model.ocean.initialize(model.state[3], model.state[6]);
  model.land.initialize();
  const each = (fn) => Float64Array.from({ length: C }, (_, i) => (land[i] ? fn(i) : 0));
  model.land.load({
    soil: each((i) => (i % 3 === 0 ? 15 : i % 3 === 1 ? 240 : 6)),
    surface: each((i) => (i % 3 === 1 ? 10 : 0.5)),
    deep: each((i) => (i % 3 === 1 ? 200 : 40)),
    snow: each((i) => (model.mesh.latCell[i] > 1.1 ? 4 : 0)),
    vegetation: each((i) => (i % 3 === 0 ? 0.4 : i % 3 === 1 ? 0.8 : 0.0)),
    canopy: each((i) => (i % 3 === 0 ? 0.1 : i % 3 === 1 ? (i % 2 ? 0.7 : 0.0) : 0.0)),
    soilCarbon: each(() => neutralCarbon),
    seasonLength: each(() => 0.8),
    seasonWarmth: each(() => 5),
    rainMean: each(() => 4),
    demandMean: each(() => 3),
    litterMean: each(() => 0.3),
    decayMean: each(() => 0.2),
    record: Float64Array.of(0, 4, 4),
  });
  return model;
}

const relRms = (a, b, keep = () => true) => {
  let dd = 0, bb = 0;
  for (let i = 0; i < a.length; i++) if (keep(i)) { const d = a[i] - b[i]; dd += d * d; bb += b[i] * b[i]; }
  return bb > 0 ? Math.sqrt(dd / bb) : Math.sqrt(dd);
};

test('default GPU model preserves exact WGSL digest 6e266ae50dd0fd31 and zero extra OD/PH slots', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const sha = (text) => createHash('sha256').update(text).digest('hex').slice(0, 16);
  const { device } = await getDevice(), compile = device.createShaderModule;
  const modules = {};
  let n = 0;
  device.createShaderModule = (descriptor) => { modules[`${descriptor.label ?? 'anonymous'}#${n++}`] = sha(descriptor.code); return compile.call(device, descriptor); };
  let model;
  try {
    model = await createGpuModel(new Grid(N), {});
  } finally {
    device.createShaderModule = compile;
    model?.destroy();
  }
  const listed = Object.entries(modules).sort(([a], [b]) => a.localeCompare(b));
  const digest = sha(listed.map(([name, code]) => `${name}:${code}`).join('\n'));
  assert.equal(listed.length, 89);
  assert.equal(digest, '6e266ae50dd0fd31');
});

test('CPU vs WebGPU parity for pcapeConvergence and testParcelSubcloud at N=16', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const opts = { topography, levels, moist: { pcapeConvergence: true, testParcelSubcloud: 'unmixed' } };
  const cpu = prepare(createModel(new Grid(N), opts));
  const gpu = prepare(await createGpuModel(new Grid(N), opts));
  try {
    for (let s = 0; s < 4; s++) { cpu.step(900); await gpu.step(900); }
    await gpu.sync();
    const thRms = relRms(gpu.state[1], cpu.state[1]);
    const qRms = relRms(gpu.state[4], cpu.state[4]);
    const tsRms = relRms(gpu.state[3], cpu.state[3]);
    const cpuDiag = cpu.diagnostics();
    const gpuDiag = await gpu.diagnostics();
    assert.ok(thRms < 5e-4, `theta relRms ${thRms}`);
    assert.ok(qRms < 1.5e-2, `q relRms ${qRms}`);
    assert.ok(tsRms < 1e-3, `Ts relRms ${tsRms}`);
    assert.ok(Math.abs(cpuDiag.precipitation - gpuDiag.precipitation) / Math.max(cpuDiag.precipitation, 1e-9) < 0.05);
  } finally {
    gpu.destroy();
  }
});

test('CPU vs WebGPU parity for radiation.aridAerosolFix at N=16', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const opts = { topography, levels, radiation: { aerosol: 'prognostic', aridAerosolFix: true } };
  const cpu = prepare(createModel(new Grid(N), opts));
  const gpu = prepare(await createGpuModel(new Grid(N), opts));
  try {
    for (let s = 0; s < 4; s++) { cpu.step(900); await gpu.step(900); }
    await gpu.sync();
    const C = cpu.mesh.nCells;
    const dustRms = relRms(gpu.aerosol.dust, cpu.aerosol.dust);
    const smokeRms = relRms(gpu.aerosol.smoke, cpu.aerosol.smoke);
    const fineRms = relRms(
      gpu.aerosol.fields.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C),
      cpu.aerosol.fields.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C),
    );
    const coarseRms = relRms(
      gpu.aerosol.fields.subarray(AEROSOL_FIELD.coarseDepth * C, (AEROSOL_FIELD.coarseDepth + 1) * C),
      cpu.aerosol.fields.subarray(AEROSOL_FIELD.coarseDepth * C, (AEROSOL_FIELD.coarseDepth + 1) * C),
    );
    assert.ok(dustRms < 1e-2, `dust relRms ${dustRms}`);
    assert.ok(smokeRms < 1e-2, `smoke relRms ${smokeRms}`);
    assert.ok(fineRms < 1e-2, `fineDepth relRms ${fineRms}`);
    assert.ok(coarseRms < 1e-2, `coarseDepth relRms ${coarseRms}`);
  } finally {
    gpu.destroy();
  }
});

test('CPU vs WebGPU parity for land.grassResistance at N=16', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const opts = { topography, levels, land: { forestResistance: 200, grassResistance: 45 } };
  const cpu = prepare(createModel(new Grid(N), opts));
  const gpu = prepare(await createGpuModel(new Grid(N), opts));
  try {
    const grown = (i) => cpu.geography.land[i] && !(cpu.geography.iceSheet && cpu.geography.iceSheet[i] > 0);
    for (let s = 0; s < 6; s++) { cpu.step(900); await gpu.step(900); }
    await gpu.sync();
    const saved = await gpu.land.serialize();
    const evapRms = relRms(gpu.radiation.evaporation, cpu.radiation.evaporation, grown);
    const soilRms = relRms(saved.soil, cpu.land.soil, grown);
    const tsRms = relRms(gpu.state[3], cpu.state[3], grown);
    assert.ok(evapRms < 2e-2, `evap relRms ${evapRms}`);
    assert.ok(soilRms < 5e-3, `soil relRms ${soilRms}`);
    assert.ok(tsRms < 1e-3, `Ts relRms ${tsRms}`);
  } finally {
    gpu.destroy();
  }
});

test('CPU vs WebGPU combined parity for all Indian Summer Monsoon fixes at N=16', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const opts = {
    topography,
    levels,
    moist: { pcapeConvergence: true, testParcelSubcloud: 'unmixed' },
    radiation: { aerosol: 'prognostic', aridAerosolFix: true },
    land: { grassResistance: 45 },
  };
  const cpu = prepare(createModel(new Grid(N), opts));
  const gpu = prepare(await createGpuModel(new Grid(N), opts));
  try {
    const grown = (i) => cpu.geography.land[i] && !(cpu.geography.iceSheet && cpu.geography.iceSheet[i] > 0);
    for (let s = 0; s < 6; s++) { cpu.step(900); await gpu.step(900); }
    await gpu.sync();
    const thRms = relRms(gpu.state[1], cpu.state[1]);
    const qRms = relRms(gpu.state[4], cpu.state[4]);
    const tsRms = relRms(gpu.state[3], cpu.state[3]);
    const dustRms = relRms(gpu.aerosol.dust, cpu.aerosol.dust);
    const smokeRms = relRms(gpu.aerosol.smoke, cpu.aerosol.smoke);
    const evapRms = relRms(gpu.radiation.evaporation, cpu.radiation.evaporation, grown);
    assert.ok(thRms < 1e-3, `theta relRms ${thRms}`);
    assert.ok(qRms < 2e-2, `q relRms ${qRms}`);
    assert.ok(tsRms < 2e-3, `Ts relRms ${tsRms}`);
    assert.ok(dustRms < 2e-2, `dust relRms ${dustRms}`);
    assert.ok(smokeRms < 2e-2, `smoke relRms ${smokeRms}`);
    assert.ok(evapRms < 3e-2, `evap relRms ${evapRms}`);
  } finally {
    gpu.destroy();
  }
});
