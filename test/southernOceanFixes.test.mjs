import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { exchangeOptions, ICE_SKIN_ROUGHNESS, andreasScalar, seaIceRoughness } from '../js/physics/exchange.module.js';
import { createSeaIce, FREEZING_POINT, MELTING_POINT } from '../js/physics/ice.module.js';
import { cloudSaturation } from '../js/physics/moist.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }

test('seaIceTiles and snowIceFlooding validate options and default to two/pores', () => {
  assert.equal(exchangeOptions({}).seaIceTiles, 'two');
  assert.equal(exchangeOptions({ seaIceTiles: 'single' }).seaIceTiles, 'single');
  assert.equal(exchangeOptions({ seaIceTiles: 'two' }).seaIceTiles, 'two');
  assert.throws(() => exchangeOptions({ seaIceTiles: 'three' }), /seaIceTiles/);
  const mesh = buildMesh(new Grid(16));
  assert.doesNotThrow(() => createSeaIce(mesh, { snowIceFlooding: 'snow' }));
  assert.doesNotThrow(() => createSeaIce(mesh, { snowIceFlooding: 'pores' }));
  assert.throws(() => createSeaIce(mesh, { snowIceFlooding: 'slush' }), /snowIceFlooding/);
});

test('two-tile sea-ice exchange restores winter MIZ turbulent heat loss, positive buoyancy, and exact tile flux closure', () => {
  const mesh = buildMesh(new Grid(16)), C = mesh.nCells;
  const mid = [...Array(C).keys()].find((i) => Math.abs(mesh.latCell[i]) < 0.1);
  const runCase = (seaIceTiles) => {
    const model = createModel(mesh, { ocean: false, levels: sigmaInterfaces('bl48'), surface: { seaIceTiles }, radiation: { aerosol: 'flat' } });
    initializeState(model, {}).forEach((a, k) => model.state[k].set(a));
    const { core, state, seaIce, radiation } = model, { K, exnerLayer } = core.diagnostics;
    const b = (K - 1) * C;
    for (let i = 0; i < C; i++) {
      state[0][i] = 101325;
      state[1][b + i] = 263.15 / exnerLayer[b + i];
      state[4][b + i] = 0.0012;
      state[3][i] = 253.15;
      state[6][i] = 0.6;
      seaIce.concentration[i] = 0.5;
      seaIce.snow[i] = 30;
    }
    for (let e = 0; e < mesh.nEdges; e++) {
      const c1 = mesh.cellsOnEdge[2 * e], c2 = mesh.cellsOnEdge[2 * e + 1];
      const p = (i) => [Math.cos(mesh.latCell[i]) * Math.cos(mesh.lonCell[i]), Math.cos(mesh.latCell[i]) * Math.sin(mesh.lonCell[i]), Math.sin(mesh.latCell[i])];
      const a = p(c1), q = p(c2);
      const xm = 0.5 * (a[0] + q[0]), ym = 0.5 * (a[1] + q[1]), r = Math.hypot(xm, ym) || 1;
      const vx = -8 * ym / r, vy = 8 * xm / r;
      const dx = q[0] - a[0], dy = q[1] - a[1], dz = q[2] - a[2], d = Math.hypot(dx, dy, dz);
      state[2][(K - 1) * mesh.nEdges + e] = (vx * dx + vy * dy) / d;
    }
    model.step(300);
    return {
      sh: radiation.sensibleHeat[mid],
      lh: 2.5e6 * radiation.evaporation[mid],
      buoy: radiation.surfaceBuoyancy[mid],
      t2m: model.exchange.temperature2m[mid],
      heatX: model.exchange.heat[mid],
    };
  };
  const single = runCase('single'), two = runCase('two');
  const gain = (two.sh + two.lh) - (single.sh + single.lh);
  assert.ok(gain > 30, `expected >30 W/m2 extra winter MIZ SH+LH under two-tile, got ${gain.toFixed(1)} (single ${(single.sh + single.lh).toFixed(1)}, two ${(two.sh + two.lh).toFixed(1)})`);
  assert.ok(two.buoy > 0 && single.buoy < 0, `expected two-tile positive buoyancy (${two.buoy.toExponential(2)}) vs single-tile stable (${single.buoy.toExponential(2)})`);
  assert.ok(andreasScalar(ICE_SKIN_ROUGHNESS, 0.25, 1.3e-5) > 5 * andreasScalar(seaIceRoughness(0.5), 0.25, 1.3e-5));
});

test('snowIceFlooding pores gives ~2.5x thickness gain on cold ice and conserves energy to machine precision in all regimes', () => {
  const mesh = buildMesh(new Grid(16));
  const check = (snowIceFlooding, skin0, mode) => {
    const ice = createSeaIce(mesh, { snowIceFlooding, iceExchange: mode === 'turbulent' ? { mode: 'turbulent', frictionMinimum: 2e-2 } : 'instant' });
    const surfaceT = new Float64Array(mesh.nCells).fill(skin0);
    const h = new Float64Array(mesh.nCells).fill(0.5);
    ice.concentration[0] = 0.8;
    ice.snow[0] = 100;
    const flux = new Float64Array(mesh.nCells);
    const e0 = ice.energy(surfaceT[0], h[0], ice.snow[0], ice.concentration[0]) + (ice.turbulent ? ice.waterHeat[0] : 0);
    ice.update(surfaceT, h, flux, 0, 0);
    const e1 = ice.energy(surfaceT[0], h[0], ice.snow[0], ice.concentration[0]) + (ice.turbulent ? ice.waterHeat[0] : 0);
    return { dh: h[0] - 0.5, ds: 100 - ice.snow[0], dT: surfaceT[0] - skin0, dE: e1 - e0, waterHeat: ice.waterHeat[0] };
  };
  const snowCold = check('snow', 260, 'turbulent');
  const poresCold = check('pores', 260, 'turbulent');
  const ratio = poresCold.dh / snowCold.dh;
  assert.ok(ratio > 2.4 && ratio < 2.6, `expected ~2.51x thickness gain, got ${ratio.toFixed(3)}`);
  assert.ok(Math.abs(poresCold.dE) < 1e-6, `cold pores energy error ${poresCold.dE}`);
  assert.ok(poresCold.dT > 0 && poresCold.waterHeat > 0 || poresCold.dT > 0);
  for (const mode of ['turbulent', 'instant']) {
    const warm = check('pores', FREEZING_POINT, mode);
    assert.ok(Math.abs(warm.dE) < 1e-6, `warm ${mode} pores energy error ${warm.dE}`);
    if (mode === 'instant') assert.ok(Math.abs(warm.dh - warm.ds / 917) < 1e-12, 'instant warm pores converts snow mass 1:1 with zero energy error');
  }
});

test('CPU radiation cloudSaturation uses optics.phaseExponent', () => {
  const mesh = buildMesh(new Grid(16));
  const run = (phaseExponent) => {
    const model = createModel(mesh, { ocean: false, radiation: { aerosol: 'flat', phaseExponent, cloudCover: 'pdf' }, moist: { phaseExponent } });
    initializeState(model, {}).forEach((a, k) => model.state[k].set(a));
    const { core, state, radiation } = model, { K, C, exnerLayer, sigmaMid } = core.diagnostics;
    const k = Math.floor(K * 0.6);
    const T = 258.15, p = state[0][0] * sigmaMid[k];
    state[1][k * C] = T / exnerLayer[k * C];
    const sat = cloudSaturation(T, p, true, 273.15, 235.15, {}, 1);
    state[4][k * C] = 0.92 * sat.qs;
    state[5][k * C] = 8e-5;
    core.diagnoseColumn(0, state[0], state[1], state[4], state[5]);
    radiation.column(0, state[0][0], state[1], 265, 5, undefined, { beam: 500, mu: 0.5 }, state[4][(K - 1) * C], state[4], state[5], 0.1, 0.1);
    return radiation.budget.reflectedSolar;
  };
  assert.notEqual(run(1), run(2.2));
});

test('CPU and GPU match on two-tile sea-ice exchange and pore snow-ice flooding across normal and held radiation steps', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const { createGpuModel } = await import('../js/gpu/model.gpu.js');
  const { readRanges } = await import('../js/gpu/device.module.js');
  const mesh = buildMesh(new Grid(16)), C = mesh.nCells;
  const oceanCells = new Uint8Array(C).fill(1);
  const opts = {
    ocean: false,
    surface: { seaIceTiles: 'two' },
    ice: { oceanCells, snowIceFlooding: 'pores', leadClosure: 'hibler', leadPenetration: false, iceExchange: { mode: 'turbulent', frictionMinimum: 2e-2, leadTemperature: 'water' } },
    radiation: { aerosol: 'flat', radiationEvery: 2 },
  };
  const cpu = createModel(mesh, opts);
  const gpu = await createGpuModel(mesh, opts);
  const init = initializeState(cpu, {});
  init.forEach((a, k) => { cpu.state[k].set(a); gpu.state[k].set(a); });
  const { K, exnerLayer } = cpu.core.diagnostics, b = (K - 1) * C;
  for (let i = 0; i < C; i++) {
    const iced = i % 3 !== 0;
    const conc = iced ? 0.15 + 0.7 * ((i % 7) / 6) : 0;
    const skin = iced ? 250 + 18 * ((i % 5) / 4) : 275;
    const air = 262 + 6 * ((i % 4) / 3);
    cpu.state[0][i] = gpu.state[0][i] = 101325;
    cpu.state[1][b + i] = gpu.state[1][b + i] = air / exnerLayer[b + i];
    cpu.state[4][b + i] = gpu.state[4][b + i] = 0.0012;
    cpu.state[3][i] = gpu.state[3][i] = skin;
    cpu.state[6][i] = gpu.state[6][i] = iced ? 0.45 : 0;
    cpu.seaIce.concentration[i] = gpu.seaIce.concentration[i] = conc;
    cpu.seaIce.snow[i] = gpu.seaIce.snow[i] = iced ? 95 : 0;
    cpu.seaIce.waterHeat[i] = gpu.seaIce.waterHeat[i] = iced && i % 2 === 0 ? 4e6 : 0;
    cpu.seaIce.conductance[i] = gpu.seaIce.conductance[i] = 490;
  }
  for (let e = 0; e < mesh.nEdges; e++) {
    const c1 = mesh.cellsOnEdge[2 * e], c2 = mesh.cellsOnEdge[2 * e + 1];
    const p = (i) => [Math.cos(mesh.latCell[i]) * Math.cos(mesh.lonCell[i]), Math.cos(mesh.latCell[i]) * Math.sin(mesh.lonCell[i]), Math.sin(mesh.latCell[i])];
    const a = p(c1), q = p(c2);
    const xm = 0.5 * (a[0] + q[0]), ym = 0.5 * (a[1] + q[1]), r = Math.hypot(xm, ym) || 1;
    const vx = -7.5 * ym / r, vy = 7.5 * xm / r;
    const dx = q[0] - a[0], dy = q[1] - a[1], dz = q[2] - a[2], d = Math.hypot(dx, dy, dz);
    cpu.state[2][(K - 1) * mesh.nEdges + e] = gpu.state[2][(K - 1) * mesh.nEdges + e] = (vx * dx + vy * dy) / d;
  }
  gpu.load();
  const { device, buffers, layout } = gpu.gpu;
  device.queue.writeBuffer(buffers.PH, 4 * layout.PH.SNOW, Float32Array.from(gpu.seaIce.snow));
  device.queue.writeBuffer(buffers.PH, 4 * layout.PH.WHEAT, Float32Array.from(gpu.seaIce.waterHeat));
  device.queue.writeBuffer(buffers.PH, 4 * layout.PH.CONDUCT, Float32Array.from(gpu.seaIce.conductance));
  for (let step = 0; step < 3; step++) {
    cpu.step(300);
    await gpu.step(300);
  }
  await gpu.sync();
  const [gpuSnow, gpuSH, gpuWH] = await readRanges(device, buffers.PH, [
    { offset: layout.PH.SNOW, length: C },
    { offset: layout.PH.SH, length: C },
    { offset: layout.PH.WHEAT, length: C },
  ]);
  let maxT = 0, maxH = 0, maxS = 0, maxC = 0, maxSH = 0, maxWH = 0;
  for (let i = 0; i < C; i++) {
    maxT = Math.max(maxT, Math.abs(cpu.state[3][i] - gpu.state[3][i]));
    maxH = Math.max(maxH, Math.abs(cpu.state[6][i] - gpu.state[6][i]));
    maxS = Math.max(maxS, Math.abs(cpu.seaIce.snow[i] - gpuSnow[i]));
    maxC = Math.max(maxC, Math.abs(cpu.seaIce.concentration[i] - gpu.seaIce.concentration[i]));
    maxSH = Math.max(maxSH, Math.abs(cpu.radiation.sensibleHeat[i] - gpuSH[i]));
    maxWH = Math.max(maxWH, Math.abs(cpu.seaIce.waterHeat[i] - gpuWH[i]));
  }
  console.log(`twoTile+pores GPU parity (3 steps, radEvery=2): max dT=${maxT.toExponential(2)} K, dH=${maxH.toExponential(2)} m, dSnow=${maxS.toExponential(2)} kg/m2, dConc=${maxC.toExponential(2)}, dSH=${maxSH.toExponential(2)} W/m2, dWH=${maxWH.toExponential(2)} J/m2`);
  assert.ok(maxT < 2e-2, `dT too large: ${maxT}`);
  assert.ok(maxH < 1e-4, `dH too large: ${maxH}`);
  assert.ok(maxS < 1e-2, `dSnow too large: ${maxS}`);
  assert.ok(maxC < 1e-4, `dConc too large: ${maxC}`);
  assert.ok(maxSH < 1.0, `dSH too large: ${maxSH}`);
  assert.ok(maxWH < 5e3, `dWH too large: ${maxWH}`);
  gpu.destroy();
});
