import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { createOcean } from '../js/ocean/layered.module.js';
import { buildRiverNetwork, buildRiverNetworkFromGrid, accumulateDiagnosticDischarge, RIVER_DEFAULTS } from '../js/ocean/river.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { syntheticTopography, createGeography } from '../js/geography.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { cpuFrameFields } from '../js/cpuFrame.module.js';
import { toSnapshot, startOptions } from '../js/snapshots.module.js';

const N = 16;
const topography = syntheticTopography(90, 180, (lat, lon) => {
  if (Math.cos(lon) > 0.15 && Math.abs(lat) < 1.1) {
    const ridge = 1800 * Math.max(0, Math.cos(lon) - 0.15) * Math.cos(lat);
    const pit = Math.abs(lat - 0.2) < 0.2 && Math.abs(lon - 0.4) < 0.2 ? -400 : 0;
    return Math.max(50, ridge + pit);
  }
  return -4000;
});

test('buildRiverNetwork produces strictly adjacent cycle-free drainage DAG with exact upstream CSR', () => {
  const grid = new Grid(N);
  const mesh = buildMesh(grid);
  const geo = createGeography(mesh, topography);
  const net = buildRiverNetwork(mesh, geo);
  const C = mesh.nCells;

  assert.ok(net.nLand > 100);
  let totalEdges = 0;
  for (let i = 0; i < C; i++) {
    if (!geo.land[i]) {
      assert.equal(net.next[i], i);
      assert.equal(net.rate[i], 0);
      continue;
    }
    const dst = net.next[i];
    assert.ok(dst >= 0 && dst !== i);
    let adjacent = false;
    for (let m = 0; m < mesh.nEdgesOnCell[i]; m++) {
      if (mesh.cellsOnCell[mesh.maxEdges * i + m] === dst) adjacent = true;
    }
    assert.ok(adjacent, `land cell ${i} drains to non-adjacent cell ${dst}`);
    assert.ok(net.distance[i] > 1e4);
    assert.ok(net.speed[i] >= RIVER_DEFAULTS.minSpeed && net.speed[i] <= RIVER_DEFAULTS.maxSpeed);
    assert.ok(net.rate[i] > 0);
    totalEdges++;

    let cur = i, steps = 0;
    while (geo.land[cur] && steps <= C) {
      cur = net.next[cur];
      steps++;
    }
    assert.ok(!geo.land[cur], `cell ${i} failed to reach sea`);
  }
  assert.equal(net.upStart[C], totalEdges);
  assert.equal(net.upCells.length, totalEdges);

  const centres = new Float32Array(3 * C);
  const neighbours = new Int32Array(6 * C).fill(-1);
  for (let i = 0; i < C; i++) {
    centres[3 * i] = mesh.xCell[3 * i];
    centres[3 * i + 1] = mesh.xCell[3 * i + 1];
    centres[3 * i + 2] = mesh.xCell[3 * i + 2];
    for (let m = 0; m < mesh.nEdgesOnCell[i]; m++) neighbours[6 * i + m] = mesh.cellsOnCell[mesh.maxEdges * i + m];
  }
  const fromGrid = buildRiverNetworkFromGrid(centres, neighbours, geo.land, geo.elevation, mesh.radius);
  assert.deepEqual(fromGrid.next, net.next);
});

test('kinematic river routing delays runoff arrival across cells and conserves water mass to machine precision', () => {
  const mesh = buildMesh(new Grid(N));
  const geo = createGeography(mesh, topography);
  const ocean = createOcean(mesh, { geography: geo, biology: true, riverRouting: true });
  const C = mesh.nCells;
  const net = ocean.riverNetwork;

  let head = -1, maxHops = 0;
  for (let i = 0; i < C; i++) {
    if (!geo.land[i]) continue;
    let cur = i, hops = 0;
    while (geo.land[cur]) { cur = net.next[cur]; hops++; }
    if (hops > maxHops) { maxHops = hops; head = i; }
  }
  assert.ok(maxHops >= 3, `expected inland headwater at least 3 hops from sea, got ${maxHops}`);

  const path = [];
  for (let cur = head; geo.land[cur]; cur = net.next[cur]) path.push(cur);
  let mouth = path[path.length - 1];
  mouth = net.next[mouth];
  assert.ok(!geo.land[mouth]);

  const dt = 21600;
  const pulse = new Float64Array(C);
  pulse[head] = 100;
  const injectedVol = pulse[head] * mesh.areaCell[head] / RIVER_DEFAULTS.waterDensity;

  ocean.accumulate(null, null, dt, pulse, null);
  assert.equal(ocean.fresh[mouth], 0, 'inland pulse must not reach ocean mouth on step 1');
  assert.equal(ocean.river[mouth], 0, 'inland pulse must not reach biology mouth on step 1');
  assert.ok(Math.abs(ocean.riverStorage[head] - injectedVol) / injectedVol < 1e-12);

  const zero = new Float64Array(C);
  let peakHeadStep = 0, peakMidStep = 0, peakEndStep = 0;
  let maxHead = 0, maxMid = 0, maxEnd = 0;
  const mid = path[Math.floor(path.length / 2)];
  const end = path[path.length - 1];

  for (let s = 1; s <= 1200; s++) {
    ocean.accumulate(null, null, dt, zero, null);
    if (ocean.riverDischarge[head] > maxHead) { maxHead = ocean.riverDischarge[head]; peakHeadStep = s; }
    if (ocean.riverDischarge[mid] > maxMid) { maxMid = ocean.riverDischarge[mid]; peakMidStep = s; }
    if (ocean.riverDischarge[end] > maxEnd) { maxEnd = ocean.riverDischarge[end]; peakEndStep = s; }
  }

  assert.ok(peakHeadStep < peakMidStep && peakMidStep < peakEndStep, `expected flood wave propagation order: ${peakHeadStep} < ${peakMidStep} < ${peakEndStep}`);
  let storedVol = 0, seaVol = 0;
  for (let i = 0; i < C; i++) {
    storedVol += ocean.riverStorage[i];
    if (!geo.land[i]) seaVol += -ocean.fresh[i] * mesh.areaCell[i] / RIVER_DEFAULTS.waterDensity;
  }
  assert.ok(seaVol > 0.5 * injectedVol, `expected majority of pulse to reach sea: ${seaVol / injectedVol}`);
  assert.ok(Math.abs((storedVol + seaVol) - injectedVol) / injectedVol < 1e-12, `mass conservation error ${(storedVol + seaVol - injectedVol) / injectedVol}`);
  assert.ok(Math.abs(ocean.river[mouth] * mesh.areaCell[mouth] / RIVER_DEFAULTS.waterDensity - seaVol) / seaVol < 1e-12);

  const diagQ = accumulateDiagnosticDischarge(net, mesh.areaCell, Float32Array.from({ length: C }, (_, i) => (geo.land[i] ? 1e-5 : 0)));
  assert.ok(diagQ[end] > diagQ[head] && diagQ[mouth] === 0);
});

test('riverRouting default-off bit-identity, option validation, serialization, snapshot preservation, and frame field', () => {
  const levels = sigmaInterfaces('bl48');
  assert.throws(() => createOcean(buildMesh(new Grid(N)), { riverRouting: 'yes' }));

  const run = (oceanOpts) => {
    const m = createModel(new Grid(N), { topography, levels, ocean: { everySteps: 1, iceDrift: false, ...oceanOpts } });
    const init = initializeState(m, {});
    for (let a = 0; a < init.length; a++) m.state[a].set(init[a]);
    for (let i = 0; i < m.mesh.nCells; i++) if (m.geography.land[i]) m.state[6][i] = 0;
    m.ocean.initialize(m.state[3], m.state[6]);
    for (let s = 0; s < 2; s++) m.step(900);
    return m;
  };

  const def = run({});
  const off = run({ riverRouting: false });
  for (let a = 0; a < def.state.length; a++) {
    assert.equal(Buffer.compare(Buffer.from(def.state[a].buffer), Buffer.from(off.state[a].buffer)), 0);
  }

  const on = run({ biology: true, riverRouting: true });
  on.ocean.riverStorage[on.ocean.riverNetwork.order[0]] = 1e10;
  on.step(900);
  const frame = cpuFrameFields(on, { fields: ['riverDischarge'] });
  assert.equal(frame.riverDischarge.length, on.mesh.nCells);
  assert.ok(frame.riverDischarge[on.ocean.riverNetwork.order[0]] > 0);

  const saved = on.ocean.serialize({ restart: true });
  assert.ok(saved.riverStorage && saved.riverDischarge);
  const m2 = createModel(new Grid(N), { topography, levels, ocean: { everySteps: 1, iceDrift: false, biology: true, riverRouting: true } });
  m2.ocean.load(saved, on.state[3], on.state[6]);
  assert.equal(m2.ocean.riverStorage[on.ocean.riverNetwork.order[0]], on.ocean.riverStorage[on.ocean.riverNetwork.order[0]]);
  assert.equal(m2.ocean.riverDischarge[on.ocean.riverNetwork.order[0]], on.ocean.riverDischarge[on.ocean.riverNetwork.order[0]]);

  const snap = toSnapshot({ N, K: levels.length - 1, day: 1, time: 86400, terrain: true, options: {}, given: { ocean: { riverRouting: true, biology: true } } });
  const restored = startOptions(snap.meta.options, {});
  assert.equal(restored.ocean.riverRouting, true);
});
