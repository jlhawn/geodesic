import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography } from '../js/geography.module.js';
import { sigmaInterfaces, R_DRY } from '../js/dynamics/sigmaCore.module.js';
import { saturationHumidity } from '../js/physics/moist.module.js';
import { MELTING_POINT, FREEZING_POINT } from '../js/physics/ice.module.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};
const { getDevice } = gpuAvailable ? await import('../js/gpu/device.module.js') : {};

const N = 16;
const DT = 1350;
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

test('default GPU model keeps exact WGSL digest 6e266ae50dd0fd31 and zero extra OD/PH slots', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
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
  assert.equal(plainPH.PONDV, undefined);
  assert.equal(plainPH.PONDL, undefined);
  assert.equal(plainOD.NUTR, undefined);
});

test('GPU parity: radiation.overcastIceGate suppresses EIS boost over sea ice and matches CPU', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const runPair = async (overcastIceGate) => {
    const opts = { ocean: false, levels, radiation: { aerosol: 'flat', stratus: false, boundaryCover: 'pdf', overcastFix: true, overcastIceGate } };
    const cpu = createModel(new Grid(N), opts);
    const gpu = await createGpuModel(new Grid(N), opts);
    try {
      const { K, C, sigmaMid } = cpu.core.diagnostics;
      const init = initializeState(cpu, {});
      for (let a = 0; a < init.length; a++) {
        for (let x = 0; x < init[a].length; x++) init[a][x] = Math.fround(init[a][x]);
        cpu.state[a].set(init[a]);
        gpu.state[a].set(init[a]);
      }
      for (let i = 0; i < C; i++) {
        const pi = 101325;
        cpu.state[0][i] = pi; gpu.state[0][i] = pi;
        const iced = cpu.mesh.latCell[i] > 0.6;
        cpu.state[6][i] = iced ? 1.5 : 0; gpu.state[6][i] = iced ? 1.5 : 0;
        cpu.seaIce.concentration[i] = iced ? 1 : 0; gpu.seaIce.concentration[i] = iced ? 1 : 0;
        cpu.state[3][i] = iced ? 268.0 : 275; gpu.state[3][i] = iced ? 268.0 : 275;
        for (let k = 0; k < K; k++) {
          const idx = k * C + i;
          const p = pi * sigmaMid[k];
          const ex = Math.pow(p / 1e5, R_DRY / 1004);
          const T = sigmaMid[k] > 0.84 ? 268 : 284 - 20 * (0.84 - sigmaMid[k]);
          const th = Math.fround(T / ex);
          const qs = saturationHumidity(T, p);
          const qv = Math.fround((k >= K - 12 && k <= K - 9 ? 0.90 : 0.80) * qs);
          const qcv = Math.fround(k >= K - 12 && k <= K - 9 ? 3e-5 : 0);
          cpu.state[1][idx] = th; gpu.state[1][idx] = th;
          cpu.state[4][idx] = qv; gpu.state[4][idx] = qv;
          cpu.state[5][idx] = qcv; gpu.state[5][idx] = qcv;
        }
      }
      cpu.time = 90 * 86400; gpu.time = 90 * 86400;
      gpu.load();
      cpu.step(600); await gpu.step(600);
      await gpu.sync();
      const ph = await gpu.gpu.downloadPhysics();
      return {
        C,
        lat: cpu.mesh.latCell,
        cpuSw: Float64Array.from(cpu.radiation.surfaceShortwave),
        gpuSw: Float64Array.from(ph.SWDN.subarray(0, C)),
        cpuTs: Float64Array.from(cpu.state[3]),
        gpuTs: Float64Array.from(gpu.state[3]),
        cpuTh: Float64Array.from(cpu.state[1]),
        gpuTh: Float64Array.from(gpu.state[1]),
      };
    } finally {
      gpu.destroy();
    }
  };
  const off = await runPair(false);
  const on = await runPair(true);
  const iceMask = Uint8Array.from({ length: on.C }, (_, i) => (on.lat[i] > 0.6 ? 1 : 0));
  const swStat = stats(on.cpuSw, on.gpuSw);
  const tsStat = stats(on.cpuTs, on.gpuTs);
  const thStat = stats(on.cpuTh, on.gpuTh);
  assert.ok(swStat.rmsRel < 5e-3, `overcastIceGate sw parity ${swStat.rmsRel}`);
  assert.ok(tsStat.maxDiff < 5e-2, `overcastIceGate ts parity ${tsStat.maxDiff}`);
  assert.ok(thStat.rmsRel < 2e-4, `overcastIceGate theta parity ${thStat.rmsRel}`);
  let cpuIceDelta = 0, gpuIceDelta = 0;
  for (let i = 0; i < on.C; i++) if (iceMask[i]) {
    cpuIceDelta += on.cpuSw[i] - off.cpuSw[i];
    gpuIceDelta += on.gpuSw[i] - off.gpuSw[i];
  }
  assert.ok(cpuIceDelta > 0 && gpuIceDelta > 0, `overcastIceGate raises sea-ice surface SW on both engines (${cpuIceDelta}, ${gpuIceDelta})`);
  assert.ok(Math.abs(gpuIceDelta - cpuIceDelta) < 0.05 * Math.abs(cpuIceDelta) + 1e-3);
});

for (const [label, extraOpts] of [
  ['pondV2', { ice: { meltPonds: true, pondV2: true } }],
  ['thinAlbedoCurve', { ice: { thinAlbedoCurve: true } }],
  ['thinAlbedoCurve + pondV2', { ice: { meltPonds: true, pondV2: true, thinAlbedoCurve: true } }],
  ['all 3 flags + 5-cat ITD', { radiation: { overcastIceGate: true }, ice: { meltPonds: true, pondV2: true, thinAlbedoCurve: true, categories: 5 } }],
]) {
  test(`GPU parity: ${label}`, { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
    const levels = sigmaInterfaces('bl48');
    const opts = { topography, levels, ocean: { everySteps: 1, iceDrift: false, iceExchange: 'turbulent' }, ...extraOpts };
    const cpu = createModel(new Grid(N), opts);
    const gpu = await createGpuModel(new Grid(N), opts);
    try {
      const C = cpu.mesh.nCells;
      const init = initializeState(cpu, {});
      for (const a of init) for (let x = 0; x < a.length; x++) a[x] = Math.fround(a[x]);
      const seed = (m) => {
        init.forEach((v, a) => m.state[a].set(v));
        for (let i = 0; i < C; i++) {
          if (m.geography.land[i]) { m.state[6][i] = 0; continue; }
          if (Math.abs(m.mesh.latCell[i]) > 1.0) {
            m.state[6][i] = Math.fround(i % 2 === 0 ? 0.30 : 1.2);
            m.state[3][i] = Math.fround(i % 2 === 0 ? FREEZING_POINT - 1 : MELTING_POINT);
            m.seaIce.concentration[i] = Math.fround(i % 3 === 0 ? 1.0 : 0.85);
            m.seaIce.snow[i] = 0;
          }
        }
        m.seaIce.load(m.state[6], m.seaIce.concentration, null, { surfaceT: m.state[3], snow: m.seaIce.snow });
        if (extraOpts.ice?.meltPonds) {
          for (let i = 0; i < C; i++) if (!m.geography.land[i] && m.state[6][i] > 0) {
            m.seaIce.pondVol[i] = Math.fround(0.25);
            m.seaIce.pondLid[i] = Math.fround(0.005);
          }
        }
        m.time = 90 * 86400;
      };
      seed(cpu); seed(gpu);
      cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
      const savedLand = cpu.land.serialize();
      cpu.land.load(savedLand, cpu.state[6], cpu.time, cpu.state[3]);
      gpu.load({ ocean: false });
      gpu.ocean.load(cpu.ocean.serialize({ restart: true }), gpu.state[3], gpu.state[6]);
      gpu.land.load(savedLand, gpu.state[6], gpu.time, gpu.state[3]);

      for (let s = 0; s < 3; s++) { cpu.step(DT); await gpu.step(DT); }
      const fields = ['albedo', 'meltPond'];
      const cAlbBefore = cpuFrameFields(cpu, { fields: ['albedo'] }).albedo;
      cpu.step(DT); await gpu.step(DT);
      await gpu.sync();
      const wet = cpu.ocean.cellOcean;
      const cFrame = cpuFrameFields(cpu, { fields });
      const gFrame = (await gpu.beginFrame({ fields })).fields;

      const rIce = stats(cpu.state[6], gpu.state[6], wet);
      const rTs = stats(cpu.state[3], gpu.state[3], wet);
      const rAlb = stats(cAlbBefore, gFrame.albedo, wet);
      assert.ok(rIce.maxDiff < 2e-2, `${label} ice maxDiff ${rIce.maxDiff}`);
      assert.ok(rTs.maxDiff < 0.2, `${label} surfaceT maxDiff ${rTs.maxDiff}`);
      assert.ok(rAlb.maxDiff < 2e-2, `${label} albedo maxDiff ${rAlb.maxDiff}`);

      if (extraOpts.ice?.meltPonds) {
        const rPv = stats(cpu.seaIce.pondVol, gpu.seaIce.pondVol, wet);
        const rPl = stats(cpu.seaIce.pondLid, gpu.seaIce.pondLid, wet);
        const rMp = stats(cFrame.meltPond, gFrame.meltPond, wet);
        assert.ok(rPv.maxDiff < 5e-3, `${label} pondVol maxDiff ${rPv.maxDiff}`);
        assert.ok(rPl.maxDiff < 5e-3, `${label} pondLid maxDiff ${rPl.maxDiff}`);
        assert.ok(rMp.maxDiff < 5e-3, `${label} meltPond overlay maxDiff ${rMp.maxDiff}`);
        let maxOverlay = 0;
        for (let i = 0; i < C; i++) maxOverlay = Math.max(maxOverlay, gFrame.meltPond[i]);
        assert.ok(maxOverlay > 0 && maxOverlay <= 0.30 + 1e-6, `${label} meltPond overlay capped at 0.30: ${maxOverlay}`);
      }
    } finally {
      gpu.destroy();
    }
  });
}
