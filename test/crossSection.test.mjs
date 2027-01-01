import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography } from '../js/geography.module.js';
import { buildSlicePlan, sampleCrossSectionCpu, deriveCrossSection, createSectionAverager, ATMOS_PRESSURES, OCEAN_DEPTHS } from '../js/crossSection.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }

function testModelOptions() {
  const topography = syntheticTopography(90, 180, (lat, lon) => (Math.cos(lon) > 0.3 && Math.abs(lat) < 0.7 ? 800 : -3500));
  return { topography, terrain: true, ocean: { packed: true } };
}

test('cross-section CPU sampler computes Hadley, Walker, Meridian and Latitude slices with closed streamfunction and coupled ocean', () => {
  const opts = testModelOptions();
  const model = createModel(new Grid(8), opts);
  initializeState(model, {}).forEach((values, a) => model.state[a].set(values));
  model.ocean.initialize(model.state[3], model.state[6]);
  for (let i = 0; i < 4; i++) model.step(600);

  for (const spec of [
    { kind: 'hadley', nBins: 36, ocean: false },
    { kind: 'walker', nBins: 36, ocean: true },
    { kind: 'meridian', lon: -150, nBins: 36, ocean: true },
    { kind: 'latitude', lat: 30, nBins: 36, ocean: true },
  ]) {
    const plan = buildSlicePlan(model.mesh, spec, model.ocean);
    const raw = sampleCrossSectionCpu(model, plan);
    const sec = deriveCrossSection(raw, plan, model.time);
    assert.equal(sec.nBins, 36);
    assert.equal(sec.nP, ATMOS_PRESSURES.length);
    assert.equal(sec.u.length, 36 * ATMOS_PRESSURES.length);
    let finitePsi = 0;
    for (let b = 0; b < sec.nBins; b++) {
      if (Number.isFinite(sec.psi[b])) assert.ok(Math.abs(sec.psi[b]) < 1e-4, `${spec.kind} top psi closed at bin ${b}`);
      for (let k = 0; k < sec.nP; k++) if (Number.isFinite(sec.psi[k * sec.nBins + b])) finitePsi++;
    }
    assert.ok(finitePsi > 200, `${spec.kind} has finite streamfunction values (${finitePsi})`);
    if (spec.kind === 'hadley') {
      assert.equal(sec.ocean, null);
    } else {
      assert.ok(sec.ocean, `${spec.kind} includes coupled ocean`);
      assert.equal(sec.ocean.T.length, 36 * OCEAN_DEPTHS.length);
      let finiteOcn = 0;
      for (let i = 0; i < sec.ocean.T.length; i++) if (Number.isFinite(sec.ocean.T[i])) finiteOcn++;
      assert.ok(finiteOcn > 20, `${spec.kind} has finite ocean T (${finiteOcn})`);
    }
  }

  const plan = buildSlicePlan(model.mesh, { kind: 'walker', nBins: 36, ocean: true }, model.ocean);
  const avg = createSectionAverager();
  const r1 = sampleCrossSectionCpu(model, plan);
  const f1 = avg.fold(r1, plan, 86400, 5);
  const d1 = deriveCrossSection(f1.raw, plan, 86400);
  assert.notEqual(d1.u, f1.raw.atmos.u);
  assert.notEqual(d1.ocean.T, f1.raw.ocean.T);
  const f2 = avg.fold(r1, plan, 2 * 86400, 5);
  assert.equal(f2.samples, 2);
});

test('WebGPU cross-section kernel matches CPU sampler for Hadley atmosphere and Walker coupled atmosphere+ocean', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const { createGpuModel } = await import('../js/gpu/model.gpu.js');
  const opts = testModelOptions();
  const cpu = createModel(new Grid(8), opts);
  initializeState(cpu, {}).forEach((values, a) => cpu.state[a].set(values));
  cpu.ocean.initialize(cpu.state[3], cpu.state[6]);

  const gpu = await createGpuModel(new Grid(8), opts);
  for (let a = 0; a < cpu.state.length; a++) gpu.state[a].set(cpu.state[a]);
  gpu.load({ ocean: false });
  await gpu.settle();
  gpu.ocean.initialize(gpu.state[3], gpu.state[6]);
  await gpu.settle();

  try {
    for (const spec of [
      { kind: 'hadley', nBins: 24, ocean: false },
      { kind: 'walker', nBins: 24, ocean: true },
    ]) {
      const cpuPlan = buildSlicePlan(cpu.mesh, spec, cpu.ocean);
      const gpuPlan = buildSlicePlan(gpu.mesh, spec, gpu.oceanEngine ?? gpu.ocean);
      const cpuRaw = sampleCrossSectionCpu(cpu, cpuPlan);
      const gpuRaw = await gpu.sampleCrossSection(gpuPlan);
      const cpuSec = deriveCrossSection(cpuRaw, cpuPlan, 0);
      const gpuSec = deriveCrossSection(gpuRaw, gpuPlan, 0);

      let checked = 0;
      for (let i = 0; i < cpuSec.T.length; i++) {
        if (!Number.isFinite(cpuSec.T[i]) || !Number.isFinite(gpuSec.T[i])) continue;
        checked++;
        assert.ok(Math.abs(cpuSec.T[i] - gpuSec.T[i]) < 0.05, `${spec.kind} T[${i}]: ${cpuSec.T[i]} vs ${gpuSec.T[i]}`);
        assert.ok(Math.abs(cpuSec.u[i] - gpuSec.u[i]) < 0.05, `${spec.kind} u[${i}]: ${cpuSec.u[i]} vs ${gpuSec.u[i]}`);
        assert.ok(Math.abs(cpuSec.v[i] - gpuSec.v[i]) < 0.05, `${spec.kind} v[${i}]: ${cpuSec.v[i]} vs ${gpuSec.v[i]}`);
      }
      assert.ok(checked > 100, `${spec.kind} compared ${checked} atmosphere cells`);

      if (spec.ocean) {
        let oChecked = 0;
        for (let i = 0; i < cpuSec.ocean.T.length; i++) {
          if (!Number.isFinite(cpuSec.ocean.T[i]) || !Number.isFinite(gpuSec.ocean.T[i])) continue;
          oChecked++;
          assert.ok(Math.abs(cpuSec.ocean.T[i] - gpuSec.ocean.T[i]) < 0.05, `walker ocean T[${i}]: ${cpuSec.ocean.T[i]} vs ${gpuSec.ocean.T[i]}`);
          assert.ok(Math.abs(cpuSec.ocean.u[i] - gpuSec.ocean.u[i]) < 0.02, `walker ocean u[${i}]: ${cpuSec.ocean.u[i]} vs ${gpuSec.ocean.u[i]}`);
        }
        assert.ok(oChecked > 20, `walker compared ${oChecked} ocean cells`);
      }
    }
  } finally {
    gpu.destroy();
  }
});
