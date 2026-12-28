import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography } from '../js/geography.module.js';
import { aerosolComponents, aerosolDropletRadius, aerosolInpFactor, aerosolPhaseExponent, AEROSOL_FIELD, AEROSOL_FIELDS, climatologyOn, prognosticAerosolOn, spectralAerosolOn } from '../js/aerosol.module.js';
import { PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import { physicsConstants, physicsFunctions, layeredPass } from '../js/gpu/physics.gpu.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';
import { FIELDS, frameIsFinite } from '../js/frames.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }

const topography = syntheticTopography(90, 180, (lat, lon) => ((Math.cos(lon) > 0 && Math.abs(lat) < 1.0) || lat < -1.2 ? 300 : -4000));

test('prognostic aerosol helpers and INP Bergeron scaling validate options', () => {
  assert.equal(climatologyOn({ aerosol: 'prognostic' }), false);
  assert.equal(prognosticAerosolOn({ aerosol: 'prognostic' }), true);
  assert.equal(spectralAerosolOn({ aerosol: 'prognostic' }), true);
  assert.equal(spectralAerosolOn({ aerosol: 'mac' }), true);
  assert.equal(spectralAerosolOn({ aerosol: 'flat' }), false);

  const C = 2, fields = new Float32Array(AEROSOL_FIELDS * C);
  fields[AEROSOL_FIELD.fineDepth * C + 0] = 0.08;
  fields[AEROSOL_FIELD.coarseDepth * C + 0] = 0.25;
  fields[AEROSOL_FIELD.coarseAbsorption * C + 0] = 0.085;
  fields[AEROSOL_FIELD.fineDepth * C + 1] = 0.001;
  fields[AEROSOL_FIELD.coarseDepth * C + 1] = 0.06;
  fields[AEROSOL_FIELD.coarseAbsorption * C + 1] = 0.003;
  const dustyInp = aerosolInpFactor(fields, C, 0), cleanInp = aerosolInpFactor(fields, C, 1);
  assert.ok(dustyInp > 0.99, `dusty air INP factor ${dustyInp}`);
  assert.ok(cleanInp < 0.15, `clean ocean INP factor ${cleanInp}`);
  assert.ok(aerosolPhaseExponent(fields, C, 1, 2.2) > 2.0);
  assert.ok(aerosolPhaseExponent(fields, C, 0, 2.2) < 1.01);

  const mesh = buildMesh(new Grid(16));
  assert.throws(() => createModel(mesh, { radiation: { aerosol: 'magic' } }), /aerosol must be/);
  assert.throws(() => createModel(mesh, { moist: { bergeronScaling: 'magic' } }), /bergeronScaling/);
});

test('prognostic dust emits only on bare dry snow-free land, salt emits only on ice-free ocean, and rain scrubs both', () => {
  const mesh = buildMesh(new Grid(16));
  const model = createModel(mesh, { topography, ocean: false, levels: sigmaInterfaces('bl48'), radiation: { aerosol: 'prognostic' }, moist: { bergeronScaling: 'inp' } });
  initializeState(model, {}).forEach((a, k) => model.state[k].set(a));
  const C = mesh.nCells, K = model.core.K, { land, iceSheet } = model.geography;
  const desertCell = [...Array(C).keys()].find((i) => land[i] && !iceSheet[i]);
  const seaCell = [...Array(C).keys()].find((i) => !land[i] && Math.abs(mesh.latCell[i]) < 0.4);
  const iceCell = [...Array(C).keys()].find((i) => !land[i] && Math.abs(mesh.latCell[i]) > 1.2);
  assert.ok(desertCell !== undefined && seaCell !== undefined && iceCell !== undefined);

  model.land.vegetation.fill(0);
  model.land.canopy.fill(0);
  model.land.soilCarbon.fill(0);
  model.land.surface.fill(0);
  model.land.soil.fill(0);
  model.land.snow.fill(0);
  model.state[6][iceCell] = 2.0;
  model.seaIce.concentration[iceCell] = 1.0;

  const wind = new Float64Array(C).fill(10);
  const rain = new Float64Array(C);
  model.core.diagnose(model.state[0], model.state[1], model.state[4], model.state[5]);
  model.aerosol.step(model.state, 900, { landMask: land, iceSheet, lakeCell: null, land: model.land, seaIce: model.seaIce, wind, boundaryLayer: null, rain });

  const b = (K - 1) * C;
  assert.ok(model.aerosol.dust[b + desertCell] > 0, 'desert emits dust');
  assert.equal(model.aerosol.salt[b + desertCell], 0, 'land emits no salt');
  assert.ok(model.aerosol.salt[b + seaCell] > 0, 'open ocean emits sea salt');
  assert.equal(model.aerosol.dust[b + seaCell], 0, 'ocean emits no dust');
  assert.equal(model.aerosol.salt[b + iceCell], 0, 'full sea ice emits no salt');
  assert.ok(model.aerosol.fields[AEROSOL_FIELD.coarseDepth * C + desertCell] > 0);
  assert.ok(model.aerosol.fields[AEROSOL_FIELD.coarseAbsorption * C + desertCell] > 0.08);
  assert.ok(model.aerosol.fields[AEROSOL_FIELD.coarseAbsorption * C + seaCell] < 0.005);

  const dustBefore = model.aerosol.dust[b + desertCell];
  const saltBefore = model.aerosol.salt[b + seaCell];
  wind.fill(0);
  rain.fill(5.0);
  model.aerosol.step(model.state, 900, { landMask: land, iceSheet, lakeCell: null, land: model.land, seaIce: model.seaIce, wind, boundaryLayer: null, rain });
  assert.ok(model.aerosol.dust[b + desertCell] < 0.35 * dustBefore, 'rain scrubs dust');
  assert.ok(model.aerosol.salt[b + seaCell] < 0.15 * saltBefore, 'rain scrubs salt faster than dust');
});

test('canopy above snow, organic soil humus, and dry-warm wildfire smoke emit prognostically and scrub with rain', () => {
  const mesh = buildMesh(new Grid(16));
  const model = createModel(mesh, { topography, ocean: false, levels: sigmaInterfaces('bl48'), radiation: { aerosol: 'prognostic' }, moist: { bergeronScaling: 'inp' } });
  initializeState(model, {}).forEach((a, k) => model.state[k].set(a));
  const C = mesh.nCells, K = model.core.K, b = (K - 1) * C, { land, iceSheet } = model.geography;
  const landCells = [...Array(C).keys()].filter((i) => land[i] && !iceSheet[i]);
  assert.ok(landCells.length >= 5);
  const [borealCell, snowGrassCell, humusCell, fireCell, wetForestCell] = landCells;

  model.land.vegetation.fill(0);
  model.land.canopy.fill(0);
  model.land.soilCarbon.fill(0);
  model.land.surface.fill(0);
  model.land.soil.fill(150);
  model.land.snow.fill(0);

  model.land.canopy[borealCell] = 0.7;
  model.land.vegetation[borealCell] = 0.2;
  model.land.snow[borealCell] = 25;
  model.state[3][borealCell] = 268.15;

  model.land.canopy[snowGrassCell] = 0;
  model.land.vegetation[snowGrassCell] = 0.8;
  model.land.snow[snowGrassCell] = 25;
  model.state[3][snowGrassCell] = 268.15;

  model.land.canopy[humusCell] = 0;
  model.land.vegetation[humusCell] = 0;
  model.land.soilCarbon[humusCell] = 8.0;
  model.land.surface[humusCell] = 0;
  model.land.soil[humusCell] = 280;
  model.state[3][humusCell] = 282.15;

  model.land.canopy[fireCell] = 0.6;
  model.land.vegetation[fireCell] = 0.7;
  model.land.surface[fireCell] = 0;
  model.land.soil[fireCell] = 30;
  model.state[3][fireCell] = 302.15;

  model.land.canopy[wetForestCell] = 0.6;
  model.land.vegetation[wetForestCell] = 0.7;
  model.land.surface[wetForestCell] = 0;
  model.land.soil[wetForestCell] = 240;
  model.state[3][wetForestCell] = 302.15;

  const wind = new Float64Array(C).fill(8);
  const rain = new Float64Array(C);
  model.core.diagnose(model.state[0], model.state[1], model.state[4], model.state[5]);
  model.aerosol.step(model.state, 900, { landMask: land, iceSheet, lakeCell: null, land: model.land, seaIce: model.seaIce, wind, boundaryLayer: null, rain });

  assert.ok(model.aerosol.bio[b + borealCell] > 0, 'boreal canopy emits bio even under deep snow');
  assert.equal(model.aerosol.bio[b + snowGrassCell], 0, 'snow-buried grass emits no bio');
  assert.ok(model.aerosol.bio[b + humusCell] > 0, 'organic soil humus emits bio under wind even when root zone is wet');
  assert.equal(model.aerosol.smoke[b + borealCell], 0, 'snow-covered cold boreal forest emits no smoke');
  assert.equal(model.aerosol.smoke[b + wetForestCell], 0, 'wet forest emits no smoke');
  assert.ok(model.aerosol.smoke[b + fireCell] > 0, 'dry warm forest emits wildfire smoke');
  assert.ok(model.aerosol.fields[AEROSOL_FIELD.fineAbsorption * C + fireCell] > model.aerosol.fields[AEROSOL_FIELD.fineAbsorption * C + wetForestCell] + 0.02, 'smoke raises fine-mode absorption above wet forest');

  const smokeBefore = model.aerosol.smoke[b + fireCell];
  wind.fill(0);
  rain.fill(5.0);
  model.aerosol.step(model.state, 900, { landMask: land, iceSheet, lakeCell: null, land: model.land, seaIce: model.seaIce, wind, boundaryLayer: null, rain });
  assert.ok(model.aerosol.smoke[b + fireCell] < 0.45 * smokeBefore, 'rain scrubs smoke');
});

test('aerosolComponents and CPU frame fields separate dust, sea salt, smoke, and total AOD across prognostic, mac, and flat modes', () => {
  assert.ok('dust' in FIELDS && 'seaSalt' in FIELDS && 'smoke' in FIELDS && 'aerosol' in FIELDS && 'inp' in FIELDS && 'ccn' in FIELDS && 'dropletRadius' in FIELDS);
  const fine = Float32Array.of(0.22 * 0.40, 0.0, 0.22 * 0.30 + 0.08 + 0.12, 0.05);
  const coarse = Float32Array.of(0.78 * 0.40, 0.20, 0.78 * 0.30 + 0.15, 0.20);
  const coarseAbs = Float32Array.of(0.085, 0.003, (0.78 * 0.30 * 0.085 + 0.15 * 0.003) / (0.78 * 0.30 + 0.15), 0.12);
  const fineAbs = Float32Array.of(0.070, 0.040, (0.22 * 0.30 * 0.070 + 0.08 * 0.040 + 0.12 * 0.120) / (0.22 * 0.30 + 0.08 + 0.12), 0.040);
  const parts = aerosolComponents(fine, coarse, coarseAbs, 4, fineAbs);
  assert.ok(Math.abs(parts.dust[0] - 0.40) < 1e-5 && Math.abs(parts.seaSalt[0]) < 1e-6 && Math.abs(parts.smoke[0]) < 1e-6 && Math.abs(parts.aerosol[0] - 0.40) < 1e-5);
  assert.ok(Math.abs(parts.dust[1]) < 1e-6 && Math.abs(parts.seaSalt[1] - 0.20) < 1e-5 && Math.abs(parts.smoke[1]) < 1e-6 && Math.abs(parts.aerosol[1] - 0.20) < 1e-5);
  assert.ok(Math.abs(parts.dust[2] - 0.30) < 1e-5 && Math.abs(parts.seaSalt[2] - 0.15) < 1e-5 && Math.abs(parts.smoke[2] - 0.12) < 1e-5 && Math.abs(parts.aerosol[2] - 0.65) < 1e-5);
  assert.ok(parts.dust[3] <= parts.aerosol[3] + 1e-6 && parts.seaSalt[3] >= 0 && parts.smoke[3] >= 0);

  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells;
  const prog = createModel(mesh, { topography, ocean: false, levels: sigmaInterfaces('bl48'), radiation: { aerosol: 'prognostic' }, moist: { bergeronScaling: 'inp' } });
  initializeState(prog, {}).forEach((a, k) => prog.state[k].set(a));
  prog.land.vegetation.fill(0); prog.land.canopy.fill(0); prog.land.soilCarbon.fill(0); prog.land.surface.fill(0); prog.land.soil.fill(0); prog.land.snow.fill(0);
  const fireIdx = [...Array(C).keys()].find((i) => prog.geography.land[i] && !prog.geography.iceSheet[i]);
  prog.land.canopy[fireIdx] = 0.7; prog.land.vegetation[fireIdx] = 0.8; prog.state[3][fireIdx] = 302;
  prog.core.diagnose(prog.state[0], prog.state[1], prog.state[4], prog.state[5]);
  prog.aerosol.step(prog.state, 900, { landMask: prog.geography.land, iceSheet: prog.geography.iceSheet, lakeCell: null, land: prog.land, seaIce: prog.seaIce, wind: new Float64Array(C).fill(10), boundaryLayer: null, rain: new Float64Array(C) });
  const pf = cpuFrameFields(prog, { fields: ['dust', 'seaSalt', 'smoke', 'aerosol', 'inp', 'ccn', 'dropletRadius'] });
  assert.equal(frameIsFinite(pf), true);
  assert.ok(pf.dust.some((v) => v > 0) && pf.seaSalt.some((v) => v > 0) && pf.smoke.some((v) => v > 0) && pf.aerosol.some((v) => v > 0));
  assert.ok(pf.inp.some((v) => v > 0.01) && pf.ccn.some((v) => v > 0) && pf.dropletRadius.every((v) => v >= 8.5 && v <= 15));

  const mac = createModel(mesh, { topography, ocean: false, radiation: { aerosol: 'mac' } });
  initializeState(mac, {}).forEach((a, k) => mac.state[k].set(a));
  const mf = cpuFrameFields(mac, { fields: ['dust', 'seaSalt', 'smoke', 'aerosol'] });
  assert.equal(frameIsFinite(mf), true);
  assert.ok(mf.dust.some((v) => v > 0.01) && mf.seaSalt.some((v) => v > 0.01) && mf.aerosol.some((v) => v > 0.05));

  const flat = createModel(mesh, { topography, ocean: false, radiation: { aerosol: 'flat' } });
  initializeState(flat, {}).forEach((a, k) => flat.state[k].set(a));
  const ff = cpuFrameFields(flat, { fields: ['dust', 'seaSalt', 'smoke', 'aerosol'] });
  assert.equal(frameIsFinite(ff), true);
  assert.ok(ff.dust.every((v) => v === 0) && ff.seaSalt.every((v) => v === 0) && ff.smoke.every((v) => v === 0) && ff.aerosol.every((v) => v === 0));
});

test('CPU and GPU match on prognostic aerosols and INP-scaled Bergeron across normal and held radiation steps', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const { createGpuModel } = await import('../js/gpu/model.gpu.js');
  const mesh = buildMesh(new Grid(16));
  const opts = {
    topography,
    ocean: false,
    levels: sigmaInterfaces('bl48'),
    radiation: { aerosol: 'prognostic', radiationEvery: 2 },
    moist: { bergeronScaling: 'inp' },
  };
  const cpu = createModel(mesh, opts);
  const gpu = await createGpuModel(mesh, opts);
  const init = initializeState(cpu, {});
  const C = mesh.nCells, K = cpu.core.K;
  for (let a = 0; a < init.length; a++) { cpu.state[a].set(init[a]); gpu.state[a].set(init[a]); }
  for (const m of [cpu, gpu]) {
    for (let i = 0; i < C; i++) {
      m.land.vegetation[i] = i % 3 === 0 ? 0.8 : 0;
      m.land.canopy[i] = i % 3 === 0 ? 0.5 : 0;
      m.land.soilCarbon[i] = i % 2 === 0 ? 6.0 : 0;
      m.land.surface[i] = 0;
      m.land.soil[i] = 10;
      m.land.snow[i] = i % 6 === 0 ? 12 : 0;
      if (i % 3 === 0 && m.geography.land[i] && !m.geography.iceSheet[i]) m.state[3][i] = Math.max(m.state[3][i], 298);
      if (!m.geography.land[i] && Math.abs(mesh.latCell[i]) > 1.1) { m.state[6][i] = 1.2; m.seaIce.concentration[i] = 0.6; }
    }
    m.seaIce.load(m.state[6], m.seaIce.concentration);
  }
  cpu.core.diagnose(cpu.state[0], cpu.state[1], cpu.state[4], cpu.state[5]);
  gpu.core.diagnose(gpu.state[0], gpu.state[1], gpu.state[4], gpu.state[5]);
  cpu.aerosol.syncOptics(cpu.state[0]);
  gpu.aerosol.syncOptics(gpu.state[0]);
  gpu.load();

  cpu.step(900); await gpu.step(900);
  await gpu.settle(); await gpu.sync();
  let s1Dust = 0, s1Salt = 0, s1DustPeak = 0, s1SaltPeak = 0;
  for (let idx = 0; idx < K * C; idx++) {
    s1DustPeak = Math.max(s1DustPeak, cpu.aerosol.dust[idx]);
    s1SaltPeak = Math.max(s1SaltPeak, cpu.aerosol.salt[idx]);
    s1Dust = Math.max(s1Dust, Math.abs(gpu.aerosol.dust[idx] - cpu.aerosol.dust[idx]));
    s1Salt = Math.max(s1Salt, Math.abs(gpu.aerosol.salt[idx] - cpu.aerosol.salt[idx]));
  }
  assert.ok(s1Dust < 2e-3 * s1DustPeak, `step-1 dust parity ${s1Dust} vs ${s1DustPeak}`);
  assert.ok(s1Salt < 1e-4 * s1SaltPeak, `step-1 salt parity ${s1Salt} vs ${s1SaltPeak}`);

  for (let s = 1; s < 4; s++) { cpu.step(900); await gpu.step(900); }
  await gpu.settle();
  await gpu.sync();

  let maxDust = 0, maxSalt = 0, maxBio = 0, maxSmoke = 0, dustPeak = 0, saltPeak = 0, bioPeak = 0, smokePeak = 0, maxAer = 0, maxTs = 0, nans = 0;
  for (let idx = 0; idx < K * C; idx++) {
    const cd = cpu.aerosol.dust[idx], gd = gpu.aerosol.dust[idx];
    const cs = cpu.aerosol.salt[idx], gs = gpu.aerosol.salt[idx];
    const cb = cpu.aerosol.bio[idx], gb = gpu.aerosol.bio[idx];
    const ck = cpu.aerosol.smoke[idx], gk = gpu.aerosol.smoke[idx];
    if (!Number.isFinite(gd) || !Number.isFinite(gs) || !Number.isFinite(gb) || !Number.isFinite(gk)) nans++;
    assert.ok(gd >= 0 && gs >= 0 && gb >= 0 && gk >= 0, 'non-negative tracers on GPU');
    dustPeak = Math.max(dustPeak, cd);
    saltPeak = Math.max(saltPeak, cs);
    bioPeak = Math.max(bioPeak, cb);
    smokePeak = Math.max(smokePeak, ck);
    maxDust = Math.max(maxDust, Math.abs(gd - cd));
    maxSalt = Math.max(maxSalt, Math.abs(gs - cs));
    maxBio = Math.max(maxBio, Math.abs(gb - cb));
    maxSmoke = Math.max(maxSmoke, Math.abs(gk - ck));
  }
  for (let idx = 0; idx < AEROSOL_FIELDS * C; idx++) {
    const ca = cpu.aerosol.fields[idx], ga = gpu.aerosol.fields[idx];
    if (!Number.isFinite(ga)) nans++;
    maxAer = Math.max(maxAer, Math.abs(ga - ca));
  }
  for (let i = 0; i < C; i++) maxTs = Math.max(maxTs, Math.abs(gpu.state[3][i] - cpu.state[3][i]));
  console.log(`prognostic parity (1 step / 4 steps): s1Dust=${(100 * s1Dust / s1DustPeak).toFixed(5)}%, s1Salt=${(100 * s1Salt / s1SaltPeak).toFixed(5)}%, s4Dust=${(100 * maxDust / dustPeak).toFixed(4)}%, s4Salt=${(100 * maxSalt / saltPeak).toFixed(4)}%, s4Bio=${(100 * maxBio / bioPeak).toFixed(4)}%, s4Smoke=${(100 * maxSmoke / smokePeak).toFixed(4)}%, maxAer=${maxAer.toExponential(2)}, maxTs=${maxTs.toExponential(2)} K`);
  assert.equal(nans, 0);
  assert.ok(dustPeak > 1e-10 && saltPeak > 1e-11 && bioPeak > 1e-11 && smokePeak > 1e-11, 'dust, salt, bio, and smoke all actively generated');
  assert.ok(maxDust < 5e-3 * dustPeak, `dust parity ${maxDust} vs peak ${dustPeak}`);
  assert.ok(maxSalt < 5e-3 * saltPeak, `salt parity ${maxSalt} vs peak ${saltPeak}`);
  assert.ok(maxBio < 1e-2 * bioPeak, `bio parity ${maxBio} vs peak ${bioPeak}`);
  assert.ok(maxSmoke < 1e-2 * smokePeak, `smoke parity ${maxSmoke} vs peak ${smokePeak}`);
  assert.ok(maxAer < 1e-2, `aerosolFields parity ${maxAer}`);
  assert.ok(maxTs < 0.05, `surfaceT parity ${maxTs}`);

  const cpuAerFrame = cpuFrameFields(cpu, { fields: ['dust', 'seaSalt', 'smoke', 'aerosol', 'inp', 'ccn', 'dropletRadius'] });
  const gpuAerFrame = (await gpu.beginFrame({ fields: ['dust', 'seaSalt', 'smoke', 'aerosol', 'inp', 'ccn', 'dropletRadius'] })).fields;
  const gpuAerSample = (await gpu.sampleFrame({ fields: ['dust', 'seaSalt', 'smoke', 'aerosol', 'inp', 'ccn', 'dropletRadius'] })).fields;
  for (const name of ['dust', 'seaSalt', 'smoke', 'aerosol', 'inp', 'ccn', 'dropletRadius']) {
    let maxDiff = 0, maxSample = 0;
    for (let i = 0; i < C; i++) {
      maxDiff = Math.max(maxDiff, Math.abs(gpuAerFrame[name][i] - cpuAerFrame[name][i]));
      maxSample = Math.max(maxSample, Math.abs(gpuAerSample[name][i] - gpuAerFrame[name][i]));
    }
    assert.ok(maxDiff < 1e-3, `frame ${name} parity ${maxDiff}`);
    assert.ok(maxSample < 1e-6, `sample ${name} matches frame ${maxSample}`);
  }
  gpu.destroy();
});

test('aerosolDropletRadius scales cloud droplet size with CCN and validates options', () => {
  const C = 5, fields = new Float32Array(AEROSOL_FIELDS * C);
  fields[AEROSOL_FIELD.fineDepth * C + 0] = 0.002;
  fields[AEROSOL_FIELD.coarseDepth * C + 0] = 0.058;
  fields[AEROSOL_FIELD.coarseAbsorption * C + 0] = 0.003;
  fields[AEROSOL_FIELD.fineDepth * C + 1] = 0.004;
  fields[AEROSOL_FIELD.coarseDepth * C + 1] = 0.018;
  fields[AEROSOL_FIELD.coarseAbsorption * C + 1] = 0.003;
  fields[AEROSOL_FIELD.fineDepth * C + 2] = 0.14;
  fields[AEROSOL_FIELD.coarseDepth * C + 2] = 0.12;
  fields[AEROSOL_FIELD.coarseAbsorption * C + 2] = 0.085;
  fields[AEROSOL_FIELD.fineDepth * C + 3] = 0.04;
  fields[AEROSOL_FIELD.coarseDepth * C + 3] = 0.01;
  fields[AEROSOL_FIELD.coarseAbsorption * C + 3] = 0.05;
  fields[AEROSOL_FIELD.fineDepth * C + 4] = 0.45;
  fields[AEROSOL_FIELD.coarseDepth * C + 4] = 0.02;
  fields[AEROSOL_FIELD.coarseAbsorption * C + 4] = 0.05;

  const rSO = aerosolDropletRadius(fields, C, 0, false);
  const rTrop = aerosolDropletRadius(fields, C, 1, false);
  const rOutflow = aerosolDropletRadius(fields, C, 2, false);
  const rBoreal = aerosolDropletRadius(fields, C, 3, true);
  const rSmoke = aerosolDropletRadius(fields, C, 4, true);

  assert.ok(rSO > 10.5 && rSO < 11.4, `stormy Southern Ocean droplet radius ${rSO}`);
  assert.ok(rTrop > 13.5 && rTrop <= 15.0, `calm tropical ocean droplet radius ${rTrop}`);
  assert.ok(rOutflow >= 10.0 && rOutflow < rSO, `polluted outflow ocean droplet radius ${rOutflow}`);
  assert.ok(rBoreal > 11.8 && rBoreal <= 12.5, `clean boreal land droplet radius ${rBoreal}`);
  assert.ok(rSmoke >= 8.5 && rSmoke < 9.2, `smoky land droplet radius ${rSmoke}`);

  const mesh = buildMesh(new Grid(16));
  assert.throws(() => createModel(mesh, { radiation: { aerosol: 'flat', aerosolPhase: false, aerosolDroplet: true } }), /aerosolDroplet needs/);
  assert.throws(() => createModel(mesh, { radiation: { aerosol: 'prognostic', aerosolDroplet: 'yes' } }), /aerosolDroplet is true or false/);
  const base = { ...PHYSICS_DEFAULTS, R: 287 };
  assert.throws(() => physicsConstants({ ...base, aerosol: 'flat', aerosolPhase: false, aerosolDroplet: true }), /aerosolDroplet needs/);
  assert.throws(() => physicsConstants({ ...base, aerosolDroplet: 'yes' }), /aerosolDroplet is true or false/);
  assert.ok(!physicsFunctions(base).includes('aerosolDroplet'));
  assert.ok(!layeredPass(base, false).includes('aerosolDroplet'));
  const on = { ...base, aerosolDroplet: true };
  assert.ok(physicsFunctions(on).includes('fn aerosolDroplet(') && physicsFunctions(on).includes('let droplet = DROP_CELL;'));
  assert.ok(layeredPass(on, false).includes('aerosolDroplet(i, continental)'));
});

test('CPU and GPU match with aerosolDroplet enabled across layered and sequential shortwave', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const { createGpuModel } = await import('../js/gpu/model.gpu.js');
  for (const shortwave of ['layered', 'sequential']) {
    const mesh = buildMesh(new Grid(16));
    const C = mesh.nCells;
    const baseOpts = {
      topography,
      ocean: false,
      levels: sigmaInterfaces('bl48'),
      radiation: { aerosol: 'prognostic', shortwave, aerosolDroplet: true, radiationEvery: 2 },
      moist: { bergeronScaling: 'inp' },
    };
    const offOpts = { ...baseOpts, radiation: { ...baseOpts.radiation, aerosolDroplet: false } };
    const cpuOff = createModel(mesh, offOpts);
    const cpuOn = createModel(mesh, baseOpts);
    const gpuOn = await createGpuModel(mesh, baseOpts);
    const init = initializeState(cpuOn, {});
    const K = cpuOn.core.K, { sigmaMid, exnerLayer } = cpuOn.core.diagnostics;
    for (let k = 0; k < K; k++) {
      if (sigmaMid[k] < 0.72 || sigmaMid[k] > 0.92) continue;
      for (let i = 0; i < C; i++) {
        if (i % 2 !== 0) continue;
        init[5][k * C + i] = 3e-4;
      }
    }
    for (const m of [cpuOff, cpuOn, gpuOn]) {
      for (let a = 0; a < init.length; a++) m.state[a].set(init[a]);
      for (let i = 0; i < C; i++) {
        m.land.vegetation[i] = 0.5; m.land.canopy[i] = 0.4; m.land.soilCarbon[i] = 3; m.land.surface[i] = 0; m.land.soil[i] = 60; m.land.snow[i] = 0;
        if (!m.geography.land[i]) {
          m.aerosol.salt[(K - 1) * C + i] = Math.abs(mesh.latCell[i]) > 0.8 ? 8e-8 : 1.5e-8;
        } else {
          m.aerosol.bio[(K - 1) * C + i] = 1e-8;
        }
      }
      m.core.diagnose(m.state[0], m.state[1], m.state[4], m.state[5]);
      m.aerosol.syncOptics(m.state[0]);
    }
    gpuOn.load();
    for (let s = 0; s < 3; s++) { cpuOff.step(900); cpuOn.step(900); await gpuOn.step(900); }
    await gpuOn.settle();
    await gpuOn.sync();
    const ph = await gpuOn.gpu.downloadPhysics();
    let area = 0, swOff = 0, swOn = 0, swGpu = 0, maxTop = 0, maxTs = 0;
    for (let i = 0; i < C; i++) {
      const a = mesh.areaCell[i]; area += a;
      swOff += a * cpuOff.radiation.summed.absorbedSolar[i];
      swOn += a * cpuOn.radiation.summed.absorbedSolar[i];
      swGpu += a * ph.ABSSUM[i];
      maxTop = Math.max(maxTop, Math.abs(cpuOn.radiation.summed.absorbedSolar[i] - ph.ABSSUM[i]));
      maxTs = Math.max(maxTs, Math.abs(cpuOn.state[3][i] - gpuOn.state[3][i]));
    }
    swOff /= area; swOn /= area; swGpu /= area;
    const shiftCpu = swOn - swOff, shiftGpu = swGpu - swOff;
    console.log(`aerosolDroplet (${shortwave}): shiftCpu=${shiftCpu.toFixed(3)} W/m2, shiftGpu=${shiftGpu.toFixed(3)} W/m2, maxTop=${maxTop.toExponential(2)}, maxTs=${maxTs.toExponential(2)} K`);
    assert.ok(shiftCpu > 0.2, `aerosolDroplet warms clean clouds (${shiftCpu} W/m2)`);
    assert.ok(Math.abs(shiftGpu - shiftCpu) < 0.05 * Math.abs(shiftCpu) + 0.05, `GPU shift ${shiftGpu} vs CPU ${shiftCpu}`);
    assert.ok(maxTs < 0.05, `surfaceT parity ${maxTs}`);
    gpuOn.destroy();
  }
});
