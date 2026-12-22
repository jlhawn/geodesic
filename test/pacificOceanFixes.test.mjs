import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createOcean, RESTRATIFICATION, SALT_REFERENCE } from '../js/ocean/layered.module.js';
import { boundaryLayer, mixColumn, columnScratch, RH18_ENERGY, LANGMUIR_RESCALE } from '../js/ocean/column.module.js';
import { SEAWATER } from '../js/ocean/seawater.module.js';
import { createModel } from '../js/model.module.js';
import { syntheticTopography } from '../js/geography.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};

const RHO0 = SEAWATER.rho0, RHO_CP = RHO0 * 3996;

test('rh18 equatorial boundary layer caps total m* with Langmuir and eliminates f -> 0 thermocline over-warming while preserving mid-latitude summer MLD', () => {
  const K = 20, h = Float64Array.from([3, 3, 4, 5, 5, 5, 5, 10, 10, 10, 15, 15, 20, 20, 25, 25, 30, 30, 40, 40]);
  const makeT = () => {
    const T = new Float64Array(K); let z = 0;
    for (let k = 0; k < K; k++) { const zc = z + 0.5 * h[k]; T[k] = 273.15 + (zc < 25 ? 25 : 25 - 0.14 * (zc - 25)); z += h[k]; }
    return T;
  };
  const S = new Float64Array(K).fill(35), scratch = columnScratch(K), out = { kappa: new Float64Array(K), nu: new Float64Array(K) };
  const dt = 1800, ustar = Math.sqrt(0.06 / RHO0);
  const options = { mstarScheme: 'rh18', langmuirScheme: 'rescale', langmuir: 2, convectivePe: 'centered' };
  const T0 = makeT();
  const eqZero = boundaryLayer({ h, T: T0, S, K, ustar, f: 0, dt, buoyancy: 5e-7, ...options }, out.kappa, scratch);
  const eqFloor = boundaryLayer({ h, T: T0, S, K, ustar, f: RH18_ENERGY.fMin, dt, buoyancy: 5e-7, ...options }, out.kappa, scratch);
  assert.ok(Number.isFinite(eqZero.depth) && eqZero.energy <= RHO0 * dt * RH18_ENERGY.cap * LANGMUIR_RESCALE.cap * ustar ** 3 * (1 + 1e-9), `f=0 energy ${eqZero.energy}`);
  assert.ok(Math.abs(eqZero.depth - eqFloor.depth) < 2, `f=0 depth ${eqZero.depth.toFixed(1)} should stay close to fMin depth ${eqFloor.depth.toFixed(1)}`);

  const run10d = (latDeg) => {
    const T = makeT(), f = 2 * 7.2921e-5 * Math.sin(latDeg * Math.PI / 180);
    let dayBld = 0, dayN = 0;
    for (let s = 0; s < 10 * 48; s++) {
      const hr = ((s + 0.5) * dt / 3600) % 24;
      const sw = hr > 6 && hr < 18 ? 280 * Math.PI * Math.sin(Math.PI * (hr - 6) / 12) : 0;
      const r = mixColumn({ h, T, S: new Float64Array(K).fill(35), K, heat: -160 * dt / RHO_CP, light: sw * dt / RHO_CP, ustar, f, dt, options }, out, scratch);
      if (s >= 7 * 48 && hr >= 10 && hr <= 15) { dayBld += r.depth; dayN++; }
    }
    return { dayBld: dayBld / dayN, t45: T[8] - 273.15 };
  };
  const eq = run10d(0.5), mid = run10d(40);
  assert.ok(eq.t45 < 22.8, `equatorial 45 m temp ${eq.t45.toFixed(2)} C should avoid spurious thermocline warming`);
  assert.ok(mid.dayBld > 20, `mid-latitude 40 deg summer daytime BLD ${mid.dayBld.toFixed(1)} m should not collapse`);
});

test('shallow shelf preserves full bottom drag and barotropic SSH forcing across pinned layers', () => {
  const mesh = buildMesh(new Grid(8)), C = mesh.nCells, E = mesh.nEdges, DT = 600;
  const bathymetry = new Float64Array(C).fill(50);
  const ocean = createOcean(mesh, { bathymetry, everySteps: 1, eddyDiffusivity: 0, mixedLayerRestratification: false, iceDrift: false, closureHours: 0, bottomDrag: 3e-3, momentumDepth: 50 });
  ocean.initialize(new Float64Array(C).fill(290), new Float64Array(C));
  const L = ocean.layers, U0 = 0.5;
  for (let e = 0; e < E; e++) for (let k = 0; k < L; k++) ocean.u[k * E + e] = U0;
  const ke0 = () => {
    let sum = 0, hSum = 0;
    for (let e = 0; e < E; e++) {
      let heSum = 0, uSum = 0;
      for (let k = 0; k < L; k++) { const a = mesh.cellsOnEdge[2 * e], b = mesh.cellsOnEdge[2 * e + 1], he = 0.5 * (ocean.h[k * C + a] + ocean.h[k * C + b]); heSum += he; uSum += he * ocean.u[k * E + e]; }
      sum += Math.abs(uSum / heSum); hSum++;
    }
    return sum / hSum;
  };
  const before = ke0();
  ocean.phases.dynamics(DT);
  ocean.phases.shift();
  const after = ke0();
  const expectedDrop = 3e-3 * U0 * U0 * DT / 50;
  const actualDrop = before - after;
  assert.ok(actualDrop > 0.85 * expectedDrop && actualDrop < 1.15 * expectedDrop, `shelf drag drop ${actualDrop.toExponential(3)} vs expected ${expectedDrop.toExponential(3)}`);

  const wave = createOcean(mesh, { bathymetry, everySteps: 1, eddyDiffusivity: 0, mixedLayerRestratification: false, iceDrift: false, closureHours: 0, bottomDrag: 0 });
  wave.initialize(new Float64Array(C).fill(290), new Float64Array(C));
  for (let i = 0; i < C; i++) {
    const bump = 0.1 * Math.cos(mesh.lonCell[i]) * Math.cos(mesh.latCell[i]);
    wave.h[i] += bump;
    wave.Q[i] += bump * 290;
    wave.W[i] += bump * SALT_REFERENCE;
  }
  const stepDt = 60;
  wave.phases.dynamics(stepDt);
  wave.phases.shift();
  let sumRatio = 0, count = 0;
  for (let e = 0; e < E; e++) {
    const a = mesh.cellsOnEdge[2 * e], b = mesh.cellsOnEdge[2 * e + 1];
    const grad = 0.1 * (Math.cos(mesh.lonCell[b]) * Math.cos(mesh.latCell[b]) - Math.cos(mesh.lonCell[a]) * Math.cos(mesh.latCell[a])) / mesh.dcEdge[e];
    if (Math.abs(grad) < 1e-8) continue;
    const expectedU = -9.81 * grad * stepDt;
    sumRatio += wave.u[e] / expectedU;
    count++;
  }
  const meanRatio = sumRatio / count;
  assert.ok(meanRatio > 0.94 && meanRatio < 1.06, `barotropic SSH acceleration ratio ${meanRatio.toFixed(4)} should be ~1.0`);
});

test('default MLE uses residual mixed and keeps abyssal layers untouched', () => {
  assert.equal(RESTRATIFICATION.residual, 'mixed');
  assert.equal(RESTRATIFICATION.waveSpeed, 'latitude');
  const mesh = buildMesh(new Grid(16)), C = mesh.nCells;
  const ocean = createOcean(mesh, { everySteps: 1, eddyDiffusivity: 0, iceDrift: false, mixedLayerRestratification: { coefficient: 2000, decayDays: 0 } });
  ocean.initialize(new Float64Array(C).fill(288), new Float64Array(C));
  for (let i = 0; i < C; i++) {
    let top = 0;
    const t = 288 + 4 * Math.tanh((mesh.latCell[i] - 0.8) / 0.12);
    for (let k = 0; k < ocean.layers && top < 150; k++) { const n = k * C + i; ocean.Q[n] = ocean.h[n] * t; top += ocean.h[n]; }
  }
  ocean.boundaryDepths.fill(100);
  const hDeepBefore = Float64Array.from(ocean.h);
  ocean.phases.eddy(1350);
  let deepDrift = 0;
  for (let i = 0; i < C; i++) for (let k = 30; k < ocean.layers; k++) deepDrift = Math.max(deepDrift, Math.abs(ocean.h[k * C + i] - hDeepBefore[k * C + i]));
  assert.ok(deepDrift < 1e-12, `default MLE abyssal drift ${deepDrift}`);
});

test('virtual salt flux uses constant SALT_REFERENCE and conserves global ocean salt under spatially varying salinity', () => {
  const mesh = buildMesh(new Grid(16)), C = mesh.nCells, DT = 3600;
  const ocean = createOcean(mesh, { everySteps: 1, eddyDiffusivity: 0, mixedLayerRestratification: false, iceDrift: false });
  ocean.initialize(new Float64Array(C).fill(290), new Float64Array(C));
  for (let i = 0; i < C; i++) {
    const s = 30 + 8 * Math.sin(mesh.latCell[i]) ** 2;
    ocean.W[i] = ocean.h[i] * s;
  }
  const totalSalt = () => {
    let sum = 0;
    for (let k = 0; k < ocean.layers; k++) for (let i = 0; i < C; i++) sum += mesh.areaCell[i] * ocean.W[k * C + i];
    return sum;
  };
  const before = totalSalt();
  const evap = new Float64Array(C), rain = new Float64Array(C);
  let posArea = 0, negArea = 0;
  for (let i = 0; i < C; i++) if (Math.abs(mesh.latCell[i]) > 0.5) posArea += mesh.areaCell[i]; else negArea += mesh.areaCell[i];
  for (let i = 0; i < C; i++) {
    if (Math.abs(mesh.latCell[i]) > 0.5) evap[i] = 100 / DT * (negArea / posArea);
    else rain[i] = 100;
  }
  ocean.accumulate(evap, rain, DT);
  ocean.salt();
  const after = totalSalt();
  const relErr = Math.abs(after - before) / before;
  assert.ok(relErr < 1e-13, `global salt relative error ${relErr.toExponential(3)} under zero-net E-P with spatially varying S`);
});

test('GPU parity for equatorial rh18, shallow shelf barotropic/drag, default mixed MLE, pow guards, and constant-Sref salt', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const N = 16, DT = 1350;
  const topography = syntheticTopography(90, 180, (lat, lon) => (Math.abs(lat) < 0.4 ? -50 : Math.cos(lon) > 0.7 && Math.abs(lat) < 0.8 ? 300 : -3000));
  const options = { vertical: 'hybrid', everySteps: 1, mstarScheme: 'rh18', langmuirScheme: 'rescale', mixedLayerRestratification: true, iceDrift: false, iceExchange: 'instant', bottomDrag: 3e-3, momentumDepth: 50 };
  const cpuModel = createModel(new Grid(N), { topography, ocean: options });
  const mesh = cpuModel.mesh, C = mesh.nCells, E = mesh.nEdges;
  const cpu = createOcean(mesh, { geography: cpuModel.geography, ...options });
  const gpuModel = await createGpuModel(new Grid(N), { topography, ocean: options });
  const gpu = gpuModel.oceanEngine;
  const surfaceT = Float64Array.from(mesh.latCell, (lat) => 300 - 28 * Math.sin(lat) ** 2);
  const ice = Float64Array.from(mesh.latCell, (lat, i) => (!cpuModel.geography.land[i] && Math.abs(lat) > 1.2 ? 0.5 : 0));
  cpu.initialize(Float64Array.from(surfaceT), ice);
  for (let i = 0; i < C; i++) if (cpu.cellOcean[i]) cpu.W[i] = cpu.h[i] * (32 + 5 * Math.sin(mesh.latCell[i]) ** 2);
  gpu.initialize(Float64Array.from(surfaceT), ice);
  await gpu.upload({ ...cpu.serialize(), Q: cpu.Q, W: cpu.W, previousT0: cpu.T0, previousIceVolume: ice, fresh: new Float64Array(C), buoyancy: new Float64Array(C), flux: new Float64Array(C), capacity: cpu.capacity }, Float64Array.from(surfaceT), ice);
  const stress = new Float64Array(E);
  for (let e = 0; e < E; e++) stress[e] = Math.abs(mesh.latEdge[e]) < 0.15 ? 0 : 0.06 * Math.sin(2 * mesh.latEdge[e]);
  const flux = new Float64Array(C);
  const warmT = Float64Array.from(surfaceT, (t, i) => t + (Math.abs(mesh.latCell[i]) < 0.3 ? 0.4 : -0.1));
  const grownIce = Float64Array.from(ice, (v) => (v > 0 ? v + 0.05 : 0));
  for (let step = 0; step < 6; step++) {
    const tIn = step % 2 === 0 ? warmT : surfaceT;
    const iIn = step === 0 ? grownIce : ice;
    cpu.advance(Float64Array.from(tIn), iIn, flux, stress, DT);
    await gpu.advance(Float64Array.from(tIn), iIn, stress, DT);
  }
  const state = await gpu.download(), { boundaryDepths } = await gpu.restartArrays();
  let maxT = 0, maxS = 0, maxU = 0, maxEta = 0, maxBld = 0, sumBldSq = 0;
  for (let n = 0; n < state.h.length; n++) {
    assert.ok(Number.isFinite(state.h[n]) && Number.isFinite(state.T[n]) && Number.isFinite(state.S[n]), `finite tracer at ${n}`);
    if (cpu.h[n] > 1) {
      maxT = Math.max(maxT, Math.abs(state.T[n] - cpu.Q[n] / cpu.h[n]));
      maxS = Math.max(maxS, Math.abs(state.S[n] - cpu.W[n] / cpu.h[n]));
    }
  }
  for (let n = 0; n < state.u.length; n++) {
    assert.ok(Number.isFinite(state.u[n]), `finite u at ${n}`);
    maxU = Math.max(maxU, Math.abs(state.u[n] - cpu.u[n]));
  }
  for (let i = 0; i < C; i++) {
    assert.ok(Number.isFinite(state.eta[i]) && Number.isFinite(boundaryDepths[i]), `finite cell ${i}`);
    maxEta = Math.max(maxEta, Math.abs(state.eta[i] - cpu.eta[i]));
    const dBld = Math.abs(boundaryDepths[i] - cpu.boundaryDepths[i]);
    maxBld = Math.max(maxBld, dBld);
    sumBldSq += dBld * dBld;
  }
  const rmsBld = Math.sqrt(sumBldSq / C);
  console.log(`Pacific fixes GPU parity (6 steps, N=16): max dT=${maxT.toExponential(2)} K, dS=${maxS.toExponential(2)} psu, dU=${maxU.toExponential(2)} m/s, dEta=${maxEta.toExponential(2)} m, rms/max dBLD=${rmsBld.toExponential(2)}/${maxBld.toExponential(2)} m`);
  assert.ok(maxT < 5e-2, `max dT ${maxT}`);
  assert.ok(maxS < 1e-2, `max dS ${maxS}`);
  assert.ok(maxU < 2e-2, `max dU ${maxU}`);
  assert.ok(maxEta < 5e-3, `max dEta ${maxEta}`);
  assert.ok(rmsBld < 0.1 && maxBld < 3.0, `rms/max dBLD ${rmsBld}/${maxBld}`);
  gpuModel.destroy();
});
