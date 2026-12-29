import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { readTopography } from '../js/geography.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { saturationHumidity } from '../js/physics/moist.module.js';
import { startPlaceholders } from '../js/physics/land.module.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};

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

function seedConvectiveTropics(model) {
  const { K, C, sigmaMid, exnerLayer } = model.core.diagnostics;
  const [pi, theta, , surfaceT, q, qc] = model.state;
  const lat = model.mesh.latCell;
  for (let i = 0; i < C; i++) {
    if (Math.abs(lat[i]) > 0.5) continue;
    surfaceT[i] = 301.5;
    model.core.diagnoseColumn(i, pi, theta, q, qc);
    for (let k = K - 1; k >= 0; k--) {
      const idx = k * C + i, p = pi[i] * sigmaMid[k];
      const air = jordan(p);
      const qs = saturationHumidity(air.T, p);
      const qVal = p < 75000 && p > 45000 ? 0.5 * air.q : p > 92000 && p < 98000 ? 0.72 * qs : air.q;
      theta[idx] = air.T / exnerLayer[idx];
      q[idx] = Math.min(qVal, qs);
      qc[idx] = 0;
    }
  }
}

function prepare(model, { convective = false, canopyInit = 0 } = {}) {
  const C = model.mesh.nCells, land = model.geography.land, iceSheet = model.geography.iceSheet;
  const init = initializeState(model, {});
  for (let a = 0; a < init.length; a++) model.state[a].set(init[a]);
  for (let i = 0; i < C; i++) if (land[i]) model.state[6][i] = 0;
  if (convective) seedConvectiveTropics(model);
  if (model.load) model.load();
  model.ocean.initialize(model.state[3], model.state[6]);
  model.land.initialize();
  const each = (fn) => Float64Array.from({ length: C }, (_, i) => (land[i] ? fn(i) : 0));
  const landState = {
    soil: each((i) => (i % 2 ? 260 : 60)),
    surface: each((i) => (i % 2 ? 12 : 2)),
    deep: each((i) => [40, 150, 220, 290][(i >> 1) % 4]),
    snow: each((i) => (model.mesh.latCell[i] > 1.05 ? 4 : 0)),
    vegetation: each(() => 0.8),
    canopy: each((i) => (i % 3 === 0 ? 0.65 : 0.25)),
    soilCarbon: each(() => neutralCarbon),
    seasonLength: each(() => 0.8),
    seasonWarmth: each(() => 5),
    rainMean: each(() => 4),
    demandMean: each(() => 3),
    litterMean: each(() => 0.3),
    decayMean: each(() => 0.2),
    record: Float64Array.of(0, 4, 4),
    ...(canopyInit > 0 ? { canopyWater: each((i) => (iceSheet && iceSheet[i] > 0 ? 0 : canopyInit)) } : {}),
  };
  model.land.load(landState);
  return model;
}

const maxDiff = (a, b, keep = () => true) => {
  let worst = 0;
  for (let i = 0; i < a.length; i++) if (keep(i)) worst = Math.max(worst, Math.abs(a[i] - b[i]));
  return worst;
};

const relRms = (a, b, keep = () => true) => {
  let dd = 0, bb = 0;
  for (let i = 0; i < a.length; i++) if (keep(i)) { const d = a[i] - b[i]; dd += d * d; bb += b[i] * b[i]; }
  return bb > 0 ? Math.sqrt(dd / bb) : Math.sqrt(dd);
};

test('Upgrade 1 GPU parity: downdraftLfs + plumeEvaporationLaw kessler at N=16', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const opts = { topography, levels, moist: { downdraftLfs: true, plumeEvaporationLaw: 'kessler' } };
  const cpu = prepare(createModel(new Grid(N), opts), { convective: true });
  const gpu = prepare(await createGpuModel(new Grid(N), opts), { convective: true });
  const C = cpu.mesh.nCells;

  for (let s = 0; s < 4; s++) { cpu.step(900); await gpu.step(900); }
  await gpu.sync();

  const cpuDiag = cpu.diagnostics();
  const gpuDiag = await gpu.diagnostics();
  await gpu.sync();

  const qRms = relRms(gpu.state[4], cpu.state[4]);
  const thRms = relRms(gpu.state[1], cpu.state[1]);
  const tsRms = relRms(gpu.state[3], cpu.state[3]);
  let cpuConvActive = 0, gpuConvActive = 0;
  for (let i = 0; i < C; i++) {
    assert.ok(Number.isFinite(gpu.state[3][i]) && Number.isFinite(gpu.moist.convectiveRain[i]));
    if (cpu.moist.convectiveRain[i] > 0.1) cpuConvActive++;
    if (gpu.moist.convectiveRain[i] > 0.1) gpuConvActive++;
  }
  console.log(`Upgrade 1 N=16 4 steps: theta relRms=${thRms.toExponential(2)}, q relRms=${qRms.toExponential(2)}, Ts relRms=${tsRms.toExponential(2)}, convActive cpu=${cpuConvActive} gpu=${gpuConvActive}, precip cpu=${(cpuDiag.precipitation * 86400).toFixed(3)} gpu=${(gpuDiag.precipitation * 86400).toFixed(3)} mm/d`);
  assert.ok(cpuConvActive > 20 && gpuConvActive > 20, `expected active deep convection: cpu=${cpuConvActive}, gpu=${gpuConvActive}`);
  assert.ok(thRms < 5e-4, `theta relRms ${thRms}`);
  assert.ok(qRms < 1.5e-2, `q relRms ${qRms}`);
  assert.ok(tsRms < 1e-3, `Ts relRms ${tsRms}`);
  assert.ok(Math.abs(cpuDiag.precipitation - gpuDiag.precipitation) / Math.max(cpuDiag.precipitation, 1e-9) < 0.05);
  gpu.destroy();
});

test('Upgrade 2 GPU parity: forestResistance + canopyInterception and save/reload roundtrip at N=16', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const landOpts = { deepCapacity: 300, forestResistance: 200, canopyInterception: true };
  const opts = { topography, levels, land: landOpts };
  const cpu = prepare(createModel(new Grid(N), opts), { convective: true, canopyInit: 0.4 });
  const gpu = prepare(await createGpuModel(new Grid(N), opts), { convective: true, canopyInit: 0.4 });
  const C = cpu.mesh.nCells;
  const grown = (i) => cpu.geography.land[i] && !(cpu.geography.iceSheet && cpu.geography.iceSheet[i] > 0);
  const count = Array.from({ length: C }, (_, i) => i).filter(grown).length;

  assert.ok(gpu.gpu.layout.PH.CANOPYW !== undefined);
  const loaded = await gpu.land.serialize();
  assert.ok(loaded.canopyWater && maxDiff(loaded.canopyWater, cpu.land.canopyWater) < 1e-6);

  cpu.step(900); await gpu.step(900); await gpu.sync();
  const after1 = await gpu.land.serialize();
  const step1Canopy = maxDiff(cpu.land.canopyWater, after1.canopyWater, grown);
  const step1Evap = relRms(gpu.radiation.evaporation, cpu.radiation.evaporation, grown);

  for (let s = 1; s < 8; s++) { cpu.step(900); await gpu.step(900); }
  await gpu.sync();
  const after8 = await gpu.land.serialize();
  const canopyRms = relRms(after8.canopyWater, cpu.land.canopyWater, grown);
  const evapRms = relRms(gpu.radiation.evaporation, cpu.radiation.evaporation, grown);
  const soilRms = relRms(after8.soil, cpu.land.soil, grown);
  const deepRms = relRms(after8.deep, cpu.land.deepWater, grown);

  let changed = 0;
  for (let i = 0; i < C; i++) {
    if (!grown(i)) { assert.equal(after8.canopyWater[i], 0); continue; }
    assert.ok(Number.isFinite(after8.canopyWater[i]) && after8.canopyWater[i] >= 0);
    if (Math.abs(after8.canopyWater[i] - 0.4) > 1e-3) changed++;
  }
  console.log(`Upgrade 2 N=16 (${count} grown cells): step1 canopyMax=${step1Canopy.toExponential(2)} evapRms=${step1Evap.toExponential(2)}; step8 canopyRms=${canopyRms.toExponential(2)} evapRms=${evapRms.toExponential(2)} soilRms=${soilRms.toExponential(2)} deepRms=${deepRms.toExponential(2)} changed=${changed}`);
  assert.ok(changed > 0.2 * count, `expected canopyWater to evolve in >20% of grown cells, got ${changed}/${count}`);
  assert.ok(step1Canopy < 5e-3, `step1 canopyMax ${step1Canopy}`);
  assert.ok(step1Evap < 2e-3, `step1 evapRms ${step1Evap}`);
  assert.ok(evapRms < 3e-2, `step8 evapRms ${evapRms}`);
  assert.ok(soilRms < 5e-3, `step8 soilRms ${soilRms}`);
  assert.ok(deepRms < 5e-3, `step8 deepRms ${deepRms}`);

  gpu.land.load(after8);
  const reloaded = await gpu.land.serialize();
  assert.equal(maxDiff(reloaded.canopyWater, after8.canopyWater), 0);

  const { canopyWater: omitted, ...without } = after8;
  gpu.land.load(without);
  const zeroed = await gpu.land.serialize();
  assert.equal(maxDiff(zeroed.canopyWater, new Float64Array(C)), 0);
  gpu.destroy();
});

test('Combined Frontier 3 GPU parity and frame soil total at N=16', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const opts = {
    topography,
    levels,
    moist: { downdraftLfs: true, plumeEvaporationLaw: 'kessler' },
    land: { deepCapacity: 300, forestResistance: 200, canopyInterception: true },
  };
  const cpu = prepare(createModel(new Grid(N), opts), { convective: true, canopyInit: 0.35 });
  const gpu = prepare(await createGpuModel(new Grid(N), opts), { convective: true, canopyInit: 0.35 });
  const grown = (i) => cpu.geography.land[i] && !(cpu.geography.iceSheet && cpu.geography.iceSheet[i] > 0);

  for (let s = 0; s < 6; s++) { cpu.step(900); await gpu.step(900); }
  await gpu.sync();

  const cpuFrame = cpuFrameFields(cpu, { fields: ['soil'] });
  const gpuFrame = await gpu.sampleFrame({ fields: ['soil'] });
  const frameSoilRms = relRms(gpuFrame.fields.soil, cpuFrame.soil, grown);

  const thRms = relRms(gpu.state[1], cpu.state[1]);
  const qRms = relRms(gpu.state[4], cpu.state[4]);
  const tsRms = relRms(gpu.state[3], cpu.state[3]);
  const saved = await gpu.land.serialize();
  const deepRms = relRms(saved.deep, cpu.land.deepWater, grown);
  console.log(`Combined N=16 6 steps: theta=${thRms.toExponential(2)} q=${qRms.toExponential(2)} Ts=${tsRms.toExponential(2)} deep=${deepRms.toExponential(2)} frameSoil=${frameSoilRms.toExponential(2)}`);
  assert.ok(thRms < 1e-3, `theta relRms ${thRms}`);
  assert.ok(qRms < 2e-2, `q relRms ${qRms}`);
  assert.ok(tsRms < 2e-3, `Ts relRms ${tsRms}`);
  assert.ok(deepRms < 5e-3, `deep relRms ${deepRms}`);
  assert.ok(frameSoilRms < 5e-3, `frameSoil relRms ${frameSoilRms}`);
  gpu.destroy();
});
