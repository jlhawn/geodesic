import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography } from '../js/geography.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { AEROSOL_FIELD } from '../js/aerosol.module.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';
import { frameIsFinite } from '../js/frames.module.js';
import { encodeState, decodeState } from '../js/stateFile.module.js';
import { runoffOutlets } from '../js/ocean/layered.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};
const { getDevice } = gpuAvailable ? await import('../js/gpu/device.module.js') : {};

const N = 16, DT = 1350;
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

test('default GPU model keeps exact WGSL digest 6e266ae50dd0fd31 and zero extra OD/PH slots when biology and marineDms are off', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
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
  assert.equal(plainOD.NUTR, undefined);
  assert.equal(plainOD.CHL, undefined);
  assert.equal(plainOD.RIVER, undefined);
  assert.equal(plainPH.CHL, undefined);
  assert.equal(plainPH.DMS, undefined);
  assert.equal(plainPH.DMSTAU, undefined);
});

test('CPU vs WebGPU coupled parity for ocean.biology + radiation.marineDms + Twomey droplet coupling', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const oceanOpts = { everySteps: 1, iceDrift: false, biology: true };
  const radOpts = { aerosol: 'prognostic', marineDms: true, aerosolDroplet: true, cloudPhase: 'memory' };
  const moistOpts = { iceDeposition: true, depositionScaling: 'aerosol', bergeronScaling: 'inp' };
  const cpu = createModel(new Grid(N), { topography, levels, ocean: oceanOpts, radiation: radOpts, moist: moistOpts });
  const gpu = await createGpuModel(new Grid(N), { topography, levels, ocean: oceanOpts, radiation: radOpts, moist: moistOpts });
  try {
    const C = cpu.mesh.nCells;
    const init = initializeState(cpu, {});
    for (let a = 0; a < init.length; a++) { cpu.state[a].set(init[a]); gpu.state[a].set(init[a]); }
    for (let i = 0; i < C; i++) if (cpu.geography.land[i]) { cpu.state[6][i] = 0; gpu.state[6][i] = 0; }
    cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
    gpu.load({ ocean: false });
    gpu.ocean.load(cpu.ocean.serialize({ restart: true }), gpu.state[3], gpu.state[6]);
    gpu.land.load(cpu.land.serialize(), gpu.state[6], 0, gpu.state[3]);

    for (let s = 0; s < 2; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();
    const oceanMid = await gpu.oceanEngine.download();
    const phMid = await gpu.gpu.downloadPhysics();
    const wet = cpu.ocean.cellOcean;
    assert.ok(stats(cpu.ocean.nutrients, oceanMid.nutrients, wet).rmsRel < 1e-4);
    assert.ok(stats(cpu.ocean.chlorophyll, oceanMid.chlorophyll, wet).rmsRel < 1e-4);
    assert.ok(stats(cpu.aerosol.dms, gpu.aerosol.dms).rmsRel < 5e-3);
    assert.ok(stats(cpu.aerosol.dmsDepth, gpu.aerosol.dmsDepth).rmsRel < 2e-3);
    const cpuFineMid = cpu.aerosol.fields.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C);
    const gpuFineMid = gpu.aerosol.fields.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C);
    assert.ok(stats(cpuFineMid, gpuFineMid, wet).rmsRel < 2e-2);
    for (let i = 0; i < C; i++) {
      assert.ok(Math.abs(phMid.CHL[i] - oceanMid.chlorophyll[i]) < 1e-6, `PH_CHL mid mismatch at ${i}`);
    }

    for (let s = 2; s < 6; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();
    const oceanDown = await gpu.oceanEngine.download();
    const ph = await gpu.gpu.downloadPhysics();

    const rNutr = stats(cpu.ocean.nutrients, oceanDown.nutrients, wet);
    const rChl = stats(cpu.ocean.chlorophyll, oceanDown.chlorophyll, wet);
    assert.ok(rNutr.rmsRel < 2e-3, `nutrients rmsRel ${rNutr.rmsRel} max ${rNutr.maxDiff}`);
    assert.ok(rChl.rmsRel < 2e-3, `chlorophyll rmsRel ${rChl.rmsRel} max ${rChl.maxDiff}`);

    for (let i = 0; i < C; i++) {
      assert.ok(Math.abs(ph.CHL[i] - oceanDown.chlorophyll[i]) < 1e-6, `PH_CHL mirror mismatch at ${i}`);
    }

    const rDms = stats(cpu.aerosol.dms, gpu.aerosol.dms);
    const rSalt = stats(cpu.aerosol.salt, gpu.aerosol.salt);
    const rDmsTau = stats(cpu.aerosol.dmsDepth, gpu.aerosol.dmsDepth);
    const gpuFine = gpu.aerosol.fields.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C);
    assert.ok(rDms.rmsRel < Math.max(0.1, 2 * rSalt.rmsRel), `dms rmsRel ${rDms.rmsRel} vs salt ${rSalt.rmsRel}`);
    assert.ok(rDmsTau.rmsRel < 0.08, `dmsDepth rmsRel ${rDmsTau.rmsRel} max ${rDmsTau.maxDiff}`);
    for (let i = 0; i < C; i++) {
      if (wet[i]) assert.ok(gpuFine[i] + 1e-7 >= gpu.aerosol.dmsDepth[i], `fineDepth < dmsDepth at ${i}`);
    }

    let dmsMax = 0;
    for (let i = 0; i < C; i++) dmsMax = Math.max(dmsMax, gpu.aerosol.dmsDepth[i]);
    assert.ok(dmsMax > 0, 'GPU produced positive DMS optical depth');
  } finally {
    gpu.destroy();
  }
});

test('CPU vs WebGPU standalone marineDms without ocean.biology matches closely', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const oceanOpts = { everySteps: 1, iceDrift: false, biology: false };
  const radOpts = { aerosol: 'prognostic', marineDms: true, aerosolDroplet: true };
  const cpu = createModel(new Grid(N), { topography, levels, ocean: oceanOpts, radiation: radOpts });
  const gpu = await createGpuModel(new Grid(N), { topography, levels, ocean: oceanOpts, radiation: radOpts });
  try {
    const C = cpu.mesh.nCells;
    const init = initializeState(cpu, {});
    for (let a = 0; a < init.length; a++) { cpu.state[a].set(init[a]); gpu.state[a].set(init[a]); }
    for (let i = 0; i < C; i++) if (cpu.geography.land[i]) { cpu.state[6][i] = 0; gpu.state[6][i] = 0; }
    cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
    gpu.load({ ocean: false });
    gpu.ocean.load(cpu.ocean.serialize({ restart: true }), gpu.state[3], gpu.state[6]);
    gpu.land.load(cpu.land.serialize(), gpu.state[6], 0, gpu.state[3]);

    for (let s = 0; s < 4; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();
    assert.equal(gpu.gpu.layout.PH.CHL, undefined);
    const rDmsTau = stats(cpu.aerosol.dmsDepth, gpu.aerosol.dmsDepth);
    assert.ok(rDmsTau.rmsRel < 2e-2, `standalone dmsDepth rmsRel ${rDmsTau.rmsRel}`);
  } finally {
    gpu.destroy();
  }
});

test('GPU save/reload round-trip preserves ocean.nutrients, ocean.chlorophyll, and aerosol.dms cleanly', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const oceanOpts = { everySteps: 1, iceDrift: false, biology: true };
  const radOpts = { aerosol: 'prognostic', marineDms: true, aerosolDroplet: true };
  const a = await createGpuModel(new Grid(N), { topography, levels, ocean: oceanOpts, radiation: radOpts });
  const b = await createGpuModel(new Grid(N), { topography, levels, ocean: oceanOpts, radiation: radOpts });
  try {
    const C = a.mesh.nCells;
    const init = initializeState(a, {});
    for (let k = 0; k < init.length; k++) a.state[k].set(init[k]);
    for (let i = 0; i < C; i++) if (a.geography.land[i]) a.state[6][i] = 0;
    a.load();
    for (let s = 0; s < 4; s++) await a.step(DT);
    await a.sync();
    const oceanSaved = await a.ocean.serialize({ restart: true });
    const bytes = encodeState({
      N,
      K: a.core.K,
      time: a.time,
      pi: a.state[0],
      theta: a.state[1],
      u: a.state[2],
      surfaceT: a.state[3],
      q: a.state[4],
      qc: a.state[5],
      ice: a.state[6],
      concentration: a.seaIce.concentration,
      prognosticDust: a.aerosol.dust,
      prognosticSalt: a.aerosol.salt,
      prognosticBio: a.aerosol.bio,
      prognosticSmoke: a.aerosol.smoke,
      prognosticDms: a.aerosol.dms,
      aerosolFields: a.aerosol.fields,
      ocean: oceanSaved,
    });
    const decoded = await decodeState(bytes);

    ['pi', 'theta', 'u', 'surfaceT', 'q', 'qc', 'ice'].forEach((name, idx) => b.state[idx].set(decoded[name]));
    b.seaIce.concentration.set(decoded.concentration);
    b.aerosol.load(decoded.prognosticDust, decoded.prognosticSalt, b.state[0], decoded.prognosticBio, decoded.prognosticSmoke, decoded.prognosticDms);
    b.load({ ocean: false });
    b.ocean.load(decoded.ocean, b.state[3], b.state[6]);

    const downA = await a.oceanEngine.download();
    const downB = await b.oceanEngine.download();
    await b.sync();
    for (let i = 0; i < C; i++) {
      assert.ok(Math.abs(downB.nutrients[i] - downA.nutrients[i]) < 1e-6);
      assert.ok(Math.abs(downB.chlorophyll[i] - downA.chlorophyll[i]) < 1e-6);
      assert.ok(Math.abs(b.aerosol.dmsDepth[i] - a.aerosol.dmsDepth[i]) < 1e-6);
    }

    const legacyOcean = { ...decoded.ocean };
    delete legacyOcean.nutrients;
    delete legacyOcean.chlorophyll;
    b.ocean.load(legacyOcean, b.state[3], b.state[6]);
    const downLegacy = await b.oceanEngine.download();
    for (let i = 0; i < C; i++) {
      assert.ok(Number.isFinite(downLegacy.nutrients[i]) && Number.isFinite(downLegacy.chlorophyll[i]));
    }
  } finally {
    a.destroy();
    b.destroy();
  }
});

test('CPU and WebGPU frame readback expose dms, meltPond, canopyWater, chlorophyll, and nutrients cleanly', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const levels = sigmaInterfaces('bl48');
  const opts = {
    topography,
    levels,
    ocean: { everySteps: 1, iceDrift: false, biology: true },
    radiation: { aerosol: 'prognostic', marineDms: true, aerosolDroplet: true },
    ice: { meltPonds: true },
    land: { canopyInterception: true },
  };
  const cpu = createModel(new Grid(N), opts);
  const gpu = await createGpuModel(new Grid(N), opts);
  const plainGpu = await createGpuModel(new Grid(N), { topography, levels, ocean: { everySteps: 1, iceDrift: false } });
  try {
    const C = cpu.mesh.nCells;
    const init = initializeState(cpu, {});
    for (let a = 0; a < init.length; a++) { cpu.state[a].set(init[a]); gpu.state[a].set(init[a]); plainGpu.state[a].set(init[a]); }
    for (let i = 0; i < C; i++) {
      if (cpu.geography.land[i]) {
        cpu.state[6][i] = 0; gpu.state[6][i] = 0; plainGpu.state[6][i] = 0;
        cpu.land.vegetation[i] = 0.8;
        cpu.land.canopy[i] = 0.8;
        cpu.land.seasonLength[i] = 300;
        cpu.land.canopyWater[i] = 0.12;
      } else if (Math.abs(cpu.mesh.latCell[i]) > 1.1) {
        cpu.state[3][i] = 272.5; gpu.state[3][i] = 272.5;
        cpu.state[6][i] = 1.2; gpu.state[6][i] = 1.2;
        cpu.seaIce.concentration[i] = 0.9; gpu.seaIce.concentration[i] = 0.9;
        cpu.seaIce.pondVol[i] = 0.08; cpu.seaIce.pondLid[i] = 0.01;
        gpu.seaIce.pondVol[i] = 0.08; gpu.seaIce.pondLid[i] = 0.01;
      }
    }
    cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
    const savedLand = cpu.land.serialize();
    cpu.land.load(savedLand, cpu.state[6], 0, cpu.state[3]);
    gpu.load({ ocean: false });
    gpu.ocean.load(cpu.ocean.serialize({ restart: true }), gpu.state[3], gpu.state[6]);
    gpu.land.load(savedLand, gpu.state[6], 0, gpu.state[3]);
    plainGpu.load({ ocean: false });
    plainGpu.ocean.load(cpu.ocean.serialize({ restart: true }), plainGpu.state[3], plainGpu.state[6]);

    for (let s = 0; s < 2; s++) { cpu.step(DT); await gpu.step(DT); }
    const fields = ['dms', 'meltPond', 'canopyWater', 'chlorophyll', 'nutrients', 'soil'];
    const cFrame = cpuFrameFields(cpu, { fields });
    const gFrame = (await gpu.beginFrame({ fields })).fields;
    const gSample = (await gpu.sampleFrame({ fields })).fields;
    assert.ok(frameIsFinite(cFrame));
    assert.ok(frameIsFinite(gFrame));

    const wet = cpu.ocean.cellOcean;
    const land = cpu.geography.land;
    assert.ok(stats(cFrame.dms, gFrame.dms).rmsRel < 5e-3);
    assert.ok(stats(cFrame.chlorophyll, gFrame.chlorophyll, wet).rmsRel < 1e-4);
    assert.ok(stats(cFrame.nutrients, gFrame.nutrients, wet).rmsRel < 1e-4);
    assert.ok(stats(cFrame.canopyWater, gFrame.canopyWater, land).rmsRel < 2e-2);
    assert.ok(stats(cFrame.meltPond, gFrame.meltPond, wet).maxDiff < 5e-3);
    assert.ok(stats(gFrame.dms, gSample.dms).maxDiff < 1e-7);
    assert.ok(stats(gFrame.chlorophyll, gSample.chlorophyll, wet).maxDiff < 1e-6);
    assert.ok(stats(gFrame.meltPond, gSample.meltPond, wet).maxDiff < 1e-6);
    assert.ok(stats(gFrame.canopyWater, gSample.canopyWater, land).maxDiff < 1e-6);

    let maxDms = 0, maxPond = 0, maxCan = 0, maxChl = 0;
    for (let i = 0; i < C; i++) {
      maxDms = Math.max(maxDms, gFrame.dms[i]);
      maxPond = Math.max(maxPond, gFrame.meltPond[i]);
      maxCan = Math.max(maxCan, gFrame.canopyWater[i]);
      if (wet[i]) maxChl = Math.max(maxChl, gFrame.chlorophyll[i]);
      if (!wet[i]) assert.ok(Number.isNaN(gFrame.chlorophyll[i]) && Number.isNaN(gFrame.nutrients[i]));
    }
    assert.ok(maxDms > 0 && maxPond > 0 && maxCan > 0 && maxChl > 0, `maxes: dms=${maxDms} pond=${maxPond} can=${maxCan} chl=${maxChl}`);

    const offFrame = (await plainGpu.beginFrame({ fields })).fields;
    assert.ok(frameIsFinite(offFrame));
    for (let i = 0; i < C; i++) {
      assert.equal(offFrame.dms[i], 0);
      assert.equal(offFrame.meltPond[i], 0);
      assert.equal(offFrame.canopyWater[i], 0);
      assert.ok(Number.isNaN(offFrame.chlorophyll[i]) && Number.isNaN(offFrame.nutrients[i]));
    }
  } finally {
    gpu.destroy();
    plainGpu.destroy();
  }
});

test('CPU vs WebGPU coupled parity for continental-shelf and river-runoff nutrient supply', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const shelfRiverTopography = syntheticTopography(90, 180, (lat, lon) => {
    if (Math.cos(lon) > 0.35 && Math.abs(lat) < 1.0) return 300;
    if (Math.cos(lon) > -0.5 && Math.abs(lat) < 1.15) return -120;
    return -4000;
  });
  const levels = sigmaInterfaces('bl48');
  const oceanOpts = { everySteps: 1, iceDrift: false, biology: true };
  const cpu = createModel(new Grid(N), { topography: shelfRiverTopography, levels, ocean: oceanOpts });
  const gpu = await createGpuModel(new Grid(N), { topography: shelfRiverTopography, levels, ocean: oceanOpts });
  try {
    const C = cpu.mesh.nCells;
    const init = initializeState(cpu, {});
    for (let a = 0; a < init.length; a++) { cpu.state[a].set(init[a]); gpu.state[a].set(init[a]); }
    for (let i = 0; i < C; i++) {
      if (cpu.geography.land[i]) {
        cpu.state[6][i] = 0;
        gpu.state[6][i] = 0;
        cpu.land.soil[i] = cpu.land.capacity(i) + 20;
        if (cpu.land.deepWater) cpu.land.deepWater[i] = cpu.land.deepCapacity;
      }
    }
    cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
    const savedLand = cpu.land.serialize();
    cpu.land.load(savedLand, cpu.state[6], 0, cpu.state[3]);
    gpu.load({ ocean: false });
    gpu.ocean.load(cpu.ocean.serialize({ restart: true }), gpu.state[3], gpu.state[6]);
    gpu.land.load(savedLand, gpu.state[6], 0, gpu.state[3]);

    assert.ok(gpu.oceanEngine.layout.OD.RIVER !== undefined);
    const wet = cpu.ocean.cellOcean;
    const outlet = runoffOutlets(cpu.mesh, cpu.geography);
    const shelfMask = new Uint8Array(C);
    const mouthMask = new Uint8Array(C);
    let shelfCount = 0, deepCount = 0, mouthCount = 0;
    for (let i = 0; i < C; i++) {
      if (wet[i]) {
        if (cpu.ocean.D[i] < 300) { shelfMask[i] = 1; shelfCount++; }
        if (cpu.ocean.D[i] > 350) deepCount++;
      } else if (outlet[i] >= 0 && wet[outlet[i]]) {
        if (!mouthMask[outlet[i]]) mouthCount++;
        mouthMask[outlet[i]] = 1;
      }
    }
    assert.ok(shelfCount > 0 && deepCount > 0 && mouthCount > 0, `shelf=${shelfCount} deep=${deepCount} mouth=${mouthCount}`);

    for (let s = 0; s < 4; s++) {
      cpu.step(DT);
      await gpu.step(DT);
    }
    await gpu.sync();

    let maxRunoff = 0;
    for (let i = 0; i < C; i++) if (cpu.geography.land[i]) maxRunoff = Math.max(maxRunoff, cpu.land.runoff[i]);
    assert.ok(maxRunoff > 0, `expected positive land runoff, got ${maxRunoff}`);

    const oceanDown = await gpu.oceanEngine.download();
    const riverAfter = await gpu.oceanEngine.readSection('RIVER');
    for (let i = 0; i < C; i++) {
      assert.equal(riverAfter[i], 0, `OD.RIVER not cleared at cell ${i}`);
      assert.equal(cpu.ocean.river[i], 0, `CPU river not cleared at cell ${i}`);
    }

    const rNutrAll = stats(cpu.ocean.nutrients, oceanDown.nutrients, wet);
    const rChlAll = stats(cpu.ocean.chlorophyll, oceanDown.chlorophyll, wet);
    const rNutrShelf = stats(cpu.ocean.nutrients, oceanDown.nutrients, shelfMask);
    const rChlShelf = stats(cpu.ocean.chlorophyll, oceanDown.chlorophyll, shelfMask);
    const rNutrMouth = stats(cpu.ocean.nutrients, oceanDown.nutrients, mouthMask);
    const rChlMouth = stats(cpu.ocean.chlorophyll, oceanDown.chlorophyll, mouthMask);
    assert.ok(rNutrAll.rmsRel < 2e-3, `all nutrients rmsRel ${rNutrAll.rmsRel} max ${rNutrAll.maxDiff}`);
    assert.ok(rChlAll.rmsRel < 2e-3, `all chlorophyll rmsRel ${rChlAll.rmsRel} max ${rChlAll.maxDiff}`);
    assert.ok(rNutrShelf.rmsRel < 2e-3, `shelf nutrients rmsRel ${rNutrShelf.rmsRel} max ${rNutrShelf.maxDiff}`);
    assert.ok(rChlShelf.rmsRel < 2e-3, `shelf chlorophyll rmsRel ${rChlShelf.rmsRel} max ${rChlShelf.maxDiff}`);
    assert.ok(rNutrMouth.rmsRel < 2e-3, `mouth nutrients rmsRel ${rNutrMouth.rmsRel} max ${rNutrMouth.maxDiff}`);
    assert.ok(rChlMouth.rmsRel < 2e-3, `mouth chlorophyll rmsRel ${rChlMouth.rmsRel} max ${rChlMouth.maxDiff}`);
  } finally {
    gpu.destroy();
  }
});
