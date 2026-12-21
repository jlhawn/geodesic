import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createSigmaCore, sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { createMoistPhysics, saturationHumidity, liquidFraction } from '../js/physics/moist.module.js';
import { liquidShare, cloudOptics, CLOUD_OPTICS } from '../js/physics/radiation.module.js';
import { physicsFunctions, PHYSICS_KERNELS, bergeronRain, freezingIceFallRain, marineStratiformRain, phaseCurveKernels } from '../js/gpu/physics.gpu.js';
import { convectiveAdjustment, columnScratch, HYBRID_LAYERS, COMPACT_HYBRID_LAYERS, labelBoundaries, targetInterfaces } from '../js/ocean/column.module.js';
import { aerosolPhaseExponent, AEROSOL_FIELDS } from '../js/aerosol.module.js';
import { createOcean, restratificationScale, restratificationOptions } from '../js/ocean/layered.module.js';
import { seawaterDensity } from '../js/ocean/seawater.module.js';

const close = (a, b, tol, label) => assert.ok(Math.abs(a - b) <= tol, `${label}: ${a} vs ${b} (tol ${tol})`);

test('convectivePe centered removes the coordinate-origin cabbeling artifact on a Southern Ocean WW-over-UCDW profile', () => {
  const K = 2, h = Float64Array.from([100, 10]), T0 = Float64Array.from([273.15 - 1.5, 273.15 + 1.5]);
  const target = seawaterDensity(T0[1], 34.65) + 1e-4;
  let lo = 34.0, hi = 35.0;
  for (let it = 0; it < 60; it++) { const mid = 0.5 * (lo + hi); if (seawaterDensity(T0[0], mid) < target) lo = mid; else hi = mid; }
  const S0 = Float64Array.from([0.5 * (lo + hi), 34.65]);
  const r0 = seawaterDensity(T0[0], S0[0]), r1 = seawaterDensity(T0[1], S0[1]);
  assert.ok(r0 > r1 && r0 - r1 < 2e-4, `barely unstable WW-over-UCDW profile: drho=${r0 - r1}`);
  const raw = convectiveAdjustment(h, Float64Array.from(T0), Float64Array.from(S0), K, columnScratch(K), { convectivePe: 'raw' });
  const cen = convectiveAdjustment(h, Float64Array.from(T0), Float64Array.from(S0), K, columnScratch(K), { convectivePe: 'centered' });
  assert.ok(raw.released > 150, `raw cabbeling artifact ${raw.released}`);
  assert.ok(cen.released > 0 && cen.released < 1, `centered PE release ${cen.released}`);
  const expected = 9.81 * (55 - 50) * 100 * (r0 - 1025) + 9.81 * (55 - 105) * 10 * (r1 - 1025);
  close(cen.released, expected, 1e-9, 'exact centered Boussinesq PE');

  const hDeep = Float64Array.from([1000, 100, 10]);
  const TDeep = Float64Array.from([273.15 - 1.8, 273.15 - 1.5, 273.15 + 1.5]);
  const SDeep = Float64Array.from([33.5, S0[0], 34.65]);
  const cenDeep = convectiveAdjustment(hDeep, Float64Array.from(TDeep), Float64Array.from(SDeep), 3, columnScratch(3), { convectivePe: 'centered' });
  close(cenDeep.interior, cen.released, 1e-9, 'centered PE invariant to depth offset');
});

test('iceFallMelt freezing keeps falling cloud ice as condensate in sub-freezing layers instead of melting it to rain', () => {
  const mesh = buildMesh(new Grid(16));
  const core = createSigmaCore(mesh, { interfaces: sigmaInterfaces('bl48') });
  const C = mesh.nCells, E = mesh.nEdges, K = core.K;
  const runCase = (iceFallMelt) => {
    const moist = createMoistPhysics(mesh, core, { iceFallMelt, phaseExponent: 1, aerosolPhase: false, bergeronAutoconversion: false, autoconversionRate: 0, cloudLifetime: 1e12, stratiformLifetime: null, autoconversionFloor: 'none', rainEvaporation: 0, stratocumulusInversion: null, condensation: 'saturation', boundaryCondensation: 'saturation', iceSaturation: false });
    const pi = new Float64Array(C).fill(100000), u = new Float64Array(K * E);
    const theta = new Float64Array(K * C), q = new Float64Array(K * C), qc = new Float64Array(K * C);
    for (let k = 0; k < K; k++) {
      const p = 100000 * core.sigmaMid[k], ex = (p / 100000) ** (287.05 / 1004);
      const T = k <= K - 10 ? 255 : 268;
      const qs = saturationHumidity(T, p);
      for (let i = 0; i < C; i++) {
        theta[k * C + i] = T / ex;
        q[k * C + i] = qs;
        qc[k * C + i] = k === K - 10 ? 1e-3 : 0;
      }
    }
    moist.adjust([pi, theta, u, null, q, qc], 0, 1, 600);
    return { rain: moist.rain[0], lowerQc: qc[(K - 9) * C] };
  };
  const ramp = runCase('ramp'), freezing = runCase('freezing');
  assert.ok(ramp.rain > 0, `ramp prematurely rained ${ramp.rain}`);
  assert.ok(freezing.rain < ramp.rain * 0.05, `freezing suppresses sub-freezing rain (${freezing.rain} vs ${ramp.rain})`);
  assert.ok(freezing.lowerQc > ramp.lowerQc * 2.5, `freezing retains cloud condensate (${freezing.lowerQc} vs ${ramp.lowerQc})`);
});

test('saltTiming before applies meltwater stratification before columnPhysics and conserves total ocean salt', () => {
  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells, E = mesh.nEdges;
  const totalSalt = (oc) => {
    let s = 0;
    for (let k = 0; k < oc.layers; k++) for (let i = 0; i < C; i++) s += mesh.areaCell[i] * oc.W[k * C + i];
    return s;
  };
  const runCase = (saltTiming) => {
    const oc = createOcean(mesh, { everySteps: 1, iceDrift: false, saltTiming, mstarScheme: 'rh18', langmuirScheme: 'rescale' });
    const surfaceT = new Float64Array(C).fill(274.15);
    const ice = new Float64Array(C).fill(0.5);
    const flux = new Float64Array(C);
    const stress = new Float64Array(E).fill(0.05);
    oc.initialize(surfaceT, ice);
    oc.accumulate(null, new Float64Array(C).fill(50), 3600);
    oc.advance(surfaceT, ice, flux, stress, 3600);
    return { salt: totalSalt(oc), mld: oc.mixedDepths[0], bld: oc.boundaryDepths[0] };
  };
  const after = runCase('after'), before = runCase('before');
  assert.ok(before.bld < after.bld, `saltTiming before preserves freshwater stratification (${before.bld} vs ${after.bld})`);
  assert.ok(Math.abs(before.salt - after.salt) / after.salt < 1e-4, `total salt conserved (${before.salt} vs ${after.salt})`);
});

test('phaseExponent 2 keeps supercooled liquid high at -10 to -15 C and brightens cloudOptics while reaching 0 at -38 C', () => {
  const fLin10 = liquidFraction(263.15, 273.15, 235.15, 1);
  const fSup10 = liquidFraction(263.15, 273.15, 235.15, 2);
  const fSup38 = liquidFraction(235.15, 273.15, 235.15, 2);
  assert.ok(fSup10 > 0.92 && fSup10 > fLin10 + 0.15, `supercooled at -10C: ${fSup10} vs ${fLin10}`);
  close(fSup38, 0, 1e-12, '0 at -38 C');
  close(liquidShare(263.15, { ...CLOUD_OPTICS, phaseExponent: 2 }), fSup10, 1e-12, 'radiation liquidShare matches moist');
  const oLin = cloudOptics(258.15, false, { ...CLOUD_OPTICS, phaseExponent: 1 });
  const oSup = cloudOptics(258.15, false, { ...CLOUD_OPTICS, phaseExponent: 2 });
  assert.ok(oSup.solar > oLin.solar * 1.15, `supercooled optics brighter at -15C (${oSup.solar} vs ${oLin.solar})`);
});

test('bergeronScaling iceFraction preserves warm mixed-phase clouds while keeping cold anvil conversion active', () => {
  const mesh = buildMesh(new Grid(16));
  const core = createSigmaCore(mesh, { interfaces: sigmaInterfaces('bl48') });
  const C = mesh.nCells, E = mesh.nEdges, K = core.K;
  const runAt = (tempK, bergeronScaling, phaseExponent = 2) => {
    const moist = createMoistPhysics(mesh, core, { bergeronAutoconversion: true, bergeronScaling, phaseExponent, iceFall: null, stratiformLifetime: null, autoconversionFloor: 'none', rainEvaporation: 0, stratocumulusInversion: null, condensation: 'saturation', boundaryCondensation: 'saturation', iceSaturation: false });
    const pi = new Float64Array(C).fill(100000), u = new Float64Array(K * E);
    const theta = new Float64Array(K * C), q = new Float64Array(K * C), qc = new Float64Array(K * C);
    for (let k = 0; k < K; k++) {
      const p = 100000 * core.sigmaMid[k], ex = (p / 100000) ** (287.05 / 1004);
      const qs = saturationHumidity(tempK, p);
      for (let i = 0; i < C; i++) { theta[k * C + i] = tempK / ex; q[k * C + i] = qs; qc[k * C + i] = k === K - 8 ? 3e-4 : 0; }
    }
    moist.adjust([pi, theta, u, null, q, qc], 0, 1, 600);
    return moist.rain[0];
  };
  const warmTemp = runAt(263.15, 'temperature'), warmIce = runAt(263.15, 'iceFraction');
  const coldTemp = runAt(235.15, 'temperature'), coldIce = runAt(235.15, 'iceFraction');
  assert.ok(warmIce < warmTemp * 0.6, `iceFraction protects -10C cloud (${warmIce} vs ${warmTemp})`);
  close(coldIce, coldTemp, 1e-12, 'identical at -38C full ice');
});

test('marineStratiform keeps open-ocean BL clouds on stratiformLifetime without sea ice, and GPU WGSL patchers apply cleanly', () => {
  const mesh = buildMesh(new Grid(16));
  const core = createSigmaCore(mesh, { interfaces: sigmaInterfaces('bl48') });
  const C = mesh.nCells, E = mesh.nEdges, K = core.K;
  const runCase = (marineStratiform) => {
    const boundaryTop = new Float64Array(C).fill(2000), boundaryRegime = new Uint8Array(C).fill(2);
    const land = new Uint8Array(C).fill(0);
    const moist = createMoistPhysics(mesh, core, { marineStratiform, boundaryTop, boundaryRegime, land, bergeronAutoconversion: false, iceFall: null, autoconversionRate: 0, autoconversionFloor: 'none', rainEvaporation: 0, stratocumulusInversion: null, condensation: 'saturation', boundaryCondensation: 'saturation', iceSaturation: false });
    const pi = new Float64Array(C).fill(100000), u = new Float64Array(K * E);
    const theta = new Float64Array(K * C), q = new Float64Array(K * C), qc = new Float64Array(K * C);
    for (let k = 0; k < K; k++) {
      const p = 100000 * core.sigmaMid[k], ex = (p / 100000) ** (287.05 / 1004);
      const T = 275 + (K - 1 - k) * 0.5;
      const qs = saturationHumidity(T, p);
      for (let i = 0; i < C; i++) { theta[k * C + i] = T / ex; q[k * C + i] = k === K - 4 ? qs : 0; qc[k * C + i] = k === K - 4 ? 1e-4 : 0; }
    }
    moist.adjust([pi, theta, u, null, q, qc], 0, 1, 600);
    return moist.rain[0];
  };
  const off = runCase(false), on = runCase(true);
  assert.ok(on > 0 && on < off * 0.45, `marineStratiform cuts decoupled marine BL autoconversion (${on} vs ${off})`);

  const fns = physicsFunctions({ aerosol: 'none', phaseExponent: 2 });
  assert.ok(fns.includes('fn phaseLiquid(') && fns.includes('fn phaseSlope('));
  let rain = bergeronRain(PHYSICS_KERNELS.adjustRain, true);
  rain = freezingIceFallRain(rain);
  rain = marineStratiformRain(rain);
  const patched = phaseCurveKernels({ adjustRain: rain, adjustPlume: PHYSICS_KERNELS.adjustPlume });
  assert.ok(patched.adjustRain.includes('phaseLiquid(') && patched.adjustPlume.includes('phaseSlope(t)'));
});

test('deepLayerMinima compact reduces Southern Ocean z-clamping depth while keeping K=58 and tropical stratification', () => {
  assert.equal(COMPACT_HYBRID_LAYERS.K, HYBRID_LAYERS.K);
  assert.equal(COMPACT_HYBRID_LAYERS.fixed, HYBRID_LAYERS.fixed);
  assert.deepEqual(Array.from(COMPACT_HYBRID_LAYERS.densities), Array.from(HYBRID_LAYERS.densities));
  const measureFirstFree = (table) => {
    const K = table.K, D = 4000, h = new Float64Array(K), rho = new Float64Array(K), out = new Float64Array(K + 1), weight = new Float64Array(K + 1);
    const boundaries = labelBoundaries(table.densities), scratch = columnScratch(K);
    const profileRho = (z) => {
      const T = z < 120 ? 272.2 : z < 500 ? 272.2 + (z - 120) / 380 * 1.4 : 273.6 - Math.min(1, (z - 500) / 3500) * 1.6;
      const S = z < 120 ? 33.4 : z < 500 ? 33.4 + (z - 120) / 380 * 0.95 : 34.35 + Math.min(1, (z - 500) / 3500) * 0.45;
      return seawaterDensity(T, S);
    };
    for (let k = 0; k < K; k++) h[k] = D / K;
    for (let it = 0; it < 20; it++) {
      let z = 0;
      for (let k = 0; k < K; k++) { rho[k] = profileRho(z + 0.5 * h[k]); z += h[k]; }
      targetInterfaces('hybrid', { h, rho, K, depth: D, table, boundaries }, out, weight, scratch);
      for (let k = 0; k < K; k++) h[k] = out[k + 1] - out[k];
    }
    let firstFree = K, zFirstFree = D;
    for (let k = table.fixed + 1; k < K; k++) if (weight[k] > 0.5) { firstFree = k; zFirstFree = out[k]; break; }
    return { firstFree, zFirstFree, deepestMin: table.depths[K] };
  };
  const def = measureFirstFree(HYBRID_LAYERS), cmp = measureFirstFree(COMPACT_HYBRID_LAYERS);
  assert.ok(cmp.deepestMin < def.deepestMin * 0.4, `compact cumulative floor much shallower (${cmp.deepestMin} vs ${def.deepestMin})`);
  assert.ok(cmp.zFirstFree < def.zFirstFree * 0.65, `compact unlocks SO isopycnals shallower (${cmp.zFirstFree} vs ${def.zFirstFree})`);
});

test('isoneutralLayers all activates isoneutral rotation below k=12 and conserves total heat and salt', () => {
  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells, E = mesh.nEdges;
  const runCase = (isoneutralLayers) => {
    const oc = createOcean(mesh, { everySteps: 1, iceDrift: false, eddyDiffusivity: 0, mixedLayerRestratification: false, isoneutralDiffusion: true, isoneutralLayers, lateralDiffusionSpeed: 0.05 });
    const surfaceT = new Float64Array(C), ice = new Float64Array(C), flux = new Float64Array(C), stress = new Float64Array(E);
    for (let i = 0; i < C; i++) surfaceT[i] = 272.5 + 1.5 * Math.sin(mesh.latCell[i]);
    oc.initialize(surfaceT, ice);
    const L = oc.layers;
    for (let i = 0; i < C; i++) {
      const lat = mesh.latCell[i];
      for (let k = 0; k < L; k++) {
        const hk = oc.h[k * C + i];
        const Tk = 280 - 0.12 * k + 1.5 * Math.sin(lat);
        const Sk = 34.2 + 0.015 * k + 0.15 * Math.sin(lat);
        oc.Q[k * C + i] = hk * Tk;
        oc.W[k * C + i] = hk * Sk;
      }
    }
    const totals = () => {
      let q = 0, w = 0;
      for (let k = 0; k < L; k++) for (let i = 0; i < C; i++) { q += mesh.areaCell[i] * oc.Q[k * C + i]; w += mesh.areaCell[i] * oc.W[k * C + i]; }
      return { q, w };
    };
    const before = totals();
    oc.phases.dynamics(1800);
    const afterDyn = totals();
    oc.phases.rescale();
    oc.phases.regrid(1800);
    const beforeCol = totals();
    oc.phases.column(1800);
    const afterCol = totals();
    let maxDeepIso = 0;
    for (let k = 12; k < Math.min(L - 1, 45); k++) {
      const row = oc.isoKappa;
      if (row && (k + 1) * C <= row.length) for (let i = 0; i < C; i++) maxDeepIso = Math.max(maxDeepIso, row[k * C + i]);
    }
    return { before, afterDyn, beforeCol, afterCol, maxDeepIso, qSlice: Float64Array.from(oc.Q.subarray(15 * C, 16 * C)) };
  };
  const fixed = runCase('fixed'), all = runCase('all');
  assert.equal(fixed.maxDeepIso, 0, 'fixed has no isoKappa below k=12');
  assert.ok(all.maxDeepIso > 0, `all populates isoKappa below k=12 (${all.maxDeepIso})`);
  close(all.afterDyn.q, all.before.q, Math.abs(all.before.q) * 1e-13 + 1e-6, 'dynamics heat conserved under isoneutralLayers all');
  close(all.afterDyn.w, all.before.w, Math.abs(all.before.w) * 1e-13 + 1e-6, 'dynamics salt conserved under isoneutralLayers all');
  close(all.afterCol.q, all.beforeCol.q, Math.abs(all.beforeCol.q) * 1e-13 + 1e-6, 'column heat conserved under isoneutralLayers all');
  close(all.afterCol.w, all.beforeCol.w, Math.abs(all.beforeCol.w) * 1e-13 + 1e-6, 'column salt conserved under isoneutralLayers all');
  let diff = 0;
  for (let i = 0; i < C; i++) diff = Math.max(diff, Math.abs(all.qSlice[i] - fixed.qSlice[i]));
  assert.ok(diff > 1e-6, `layer 15 tracer tendency differs under isoneutralLayers all (${diff})`);
});

test('eddyStructure visbeck modulates GM transport by isopycnal slope and conserves water, heat, and salt', () => {
  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells, E = mesh.nEdges;
  const runCase = (eddyStructure, tilt) => {
    const oc = createOcean(mesh, { everySteps: 1, iceDrift: false, eddyDiffusivity: 1000, eddyStructure, mixedLayerRestratification: false });
    const surfaceT = new Float64Array(C), ice = new Float64Array(C), flux = new Float64Array(C), stress = new Float64Array(E);
    for (let i = 0; i < C; i++) surfaceT[i] = 285 + tilt * Math.sin(mesh.latCell[i]);
    oc.initialize(surfaceT, ice);
    const L = oc.layers;
    const totals = () => {
      let h = 0, q = 0, w = 0;
      for (let k = 0; k < L; k++) for (let i = 0; i < C; i++) {
        h += mesh.areaCell[i] * oc.h[k * C + i];
        q += mesh.areaCell[i] * oc.Q[k * C + i];
        w += mesh.areaCell[i] * oc.W[k * C + i];
      }
      return { h, q, w };
    };
    oc.phases.regrid(1800);
    const before = totals();
    oc.phases.eddy(1800);
    const after = totals();
    const fluxes = new Float64Array(oc.shared.eddyFlux);
    let maxFlux = 0;
    for (let n = 0; n < fluxes.length; n++) maxFlux = Math.max(maxFlux, Math.abs(fluxes[n]));
    return { before, after, maxFlux };
  };
  const flatUni = runCase('uniform', 0.2), flatVis = runCase('visbeck', 0.2);
  const steepUni = runCase('uniform', 12), steepVis = runCase('visbeck', 12);
  assert.ok(flatVis.maxFlux < flatUni.maxFlux, `visbeck damps flat-slope GM (${flatVis.maxFlux} vs ${flatUni.maxFlux})`);
  assert.ok(steepVis.maxFlux / steepUni.maxFlux > flatVis.maxFlux / flatUni.maxFlux, 'visbeck boosts steep/flat GM ratio');
  close(steepVis.after.h, steepVis.before.h, Math.abs(steepVis.before.h) * 1e-12 + 1e-6, 'water conserved under visbeck');
  close(steepVis.after.q, steepVis.before.q, Math.abs(steepVis.before.q) * 1e-11 + 1e-6, 'heat conserved under visbeck');
  close(steepVis.after.w, steepVis.before.w, Math.abs(steepVis.before.w) * 1e-11 + 1e-6, 'salt conserved under visbeck');
});

test('edgeThickness upwind eliminates phantom depth collapse across baroclinic fronts, unblocks dense plumes, and conserves water, heat, and salt', () => {
  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells, E = mesh.nEdges;
  const runFront = (edgeThickness) => {
    const oc = createOcean(mesh, { everySteps: 1, iceDrift: false, eddyDiffusivity: 0, mixedLayerRestratification: false, edgeThickness, flatDepth: 4000 });
    const surfaceT = new Float64Array(C), ice = new Float64Array(C);
    for (let i = 0; i < C; i++) surfaceT[i] = mesh.latCell[i] > 0 ? 290 : 274;
    oc.initialize(surfaceT, ice);
    const L = oc.layers;
    for (let i = 0; i < C; i++) {
      const warm = mesh.latCell[i] > 0;
      let rem = 4000;
      for (let k = 0; k < L; k++) {
        const hk = k === 30 && warm ? 1500 : k === 50 && !warm ? 1500 : 10;
        oc.h[k * C + i] = hk;
        rem -= hk;
      }
      oc.h[(L - 1) * C + i] += rem;
      for (let k = 0; k < L; k++) {
        const hk = oc.h[k * C + i];
        oc.Q[k * C + i] = hk * (276 + (warm ? 8 : 0) - 0.1 * k);
        oc.W[k * C + i] = hk * 34.8;
      }
    }
    let frontEdge = -1;
    for (let e = 0; e < E; e++) {
      const a = mesh.cellsOnEdge[2 * e], b = mesh.cellsOnEdge[2 * e + 1];
      if ((mesh.latCell[a] > 0) !== (mesh.latCell[b] > 0)) { frontEdge = e; break; }
    }
    const a = mesh.cellsOnEdge[2 * frontEdge], b = mesh.cellsOnEdge[2 * frontEdge + 1];
    const denseSide = mesh.latCell[a] <= 0 ? a : b;
    const thinSide = denseSide === a ? b : a;
    oc.u[50 * E + frontEdge] = denseSide === a ? 0.5 : -0.5;
    oc.prepare(oc.state);
    let depthAtFront = 0;
    for (let k = 0; k < L; k++) depthAtFront += oc.hEdge[k * E + frontEdge];
    const dhOut = [new Float64Array(L * C), new Float64Array(L * E), new Float64Array(L * C), new Float64Array(L * C)];
    oc.tendency(oc.state, dhOut, 0);
    const plumeGain = dhOut[0][50 * C + thinSide];
    const totals = () => {
      let h = 0, q = 0, w = 0;
      for (let k = 0; k < L; k++) for (let i = 0; i < C; i++) {
        h += mesh.areaCell[i] * oc.h[k * C + i];
        q += mesh.areaCell[i] * oc.Q[k * C + i];
        w += mesh.areaCell[i] * oc.W[k * C + i];
      }
      return { h, q, w };
    };
    const before = totals();
    oc.phases.dynamics(600);
    const afterDyn = totals();
    oc.phases.rescale();
    oc.phases.shift();
    oc.phases.regrid(600);
    const beforeCol = totals();
    oc.phases.column(600);
    const afterCol = totals();
    return { depthAtFront, plumeGain, before, afterDyn, beforeCol, afterCol, dried: oc.diagnostics().oceanDried };
  };
  const minRun = runFront('min'), upRun = runFront('upwind');
  assert.ok(minRun.depthAtFront < 2600, `min collapses front depthEdge (${minRun.depthAtFront})`);
  close(upRun.depthAtFront, 4000, 1e-6, 'upwind preserves full 4000 m front depthEdge');
  assert.ok(upRun.plumeGain > minRun.plumeGain * 10, `upwind unblocks dense plume (${upRun.plumeGain} vs ${minRun.plumeGain})`);
  assert.equal(upRun.dried, 0, 'no dried layers under upwind');
  close(upRun.afterDyn.h, upRun.before.h, Math.abs(upRun.before.h) * 1e-13 + 1e-6, 'dynamics water conserved under upwind');
  close(upRun.afterDyn.q, upRun.before.q, Math.abs(upRun.before.q) * 1e-13 + 1e-6, 'dynamics heat conserved under upwind');
  close(upRun.afterDyn.w, upRun.before.w, Math.abs(upRun.before.w) * 1e-13 + 1e-6, 'dynamics salt conserved under upwind');
  close(upRun.afterCol.q, upRun.beforeCol.q, Math.abs(upRun.beforeCol.q) * 1e-13 + 1e-6, 'column heat conserved under upwind');
  close(upRun.afterCol.w, upRun.beforeCol.w, Math.abs(upRun.beforeCol.w) * 1e-13 + 1e-6, 'column salt conserved under upwind');
});

test('mixedLayerRestratification waveSpeed latitude cuts high-latitude deformation scale ~2x while matching tropics', () => {
  const mesh = buildMesh(new Grid(16));
  const fixed = restratificationScale(mesh, restratificationOptions({ waveSpeed: 'fixed' }));
  const byLat = restratificationScale(mesh, restratificationOptions({ waveSpeed: 'latitude' }));
  let eqMaxDiff = 0, midRatios = [], polarRatios = [];
  for (let e = 0; e < mesh.nEdges; e++) {
    const deg = Math.abs(mesh.latEdge[e]) * 180 / Math.PI;
    if (deg < 3) eqMaxDiff = Math.max(eqMaxDiff, Math.abs(byLat[e] - fixed[e]) / fixed[e]);
    if (deg > 55 && deg < 65) midRatios.push(byLat[e] / fixed[e]);
    if (deg > 72 && deg < 80) polarRatios.push(byLat[e] / fixed[e]);
  }
  const mean = (xs) => xs.reduce((a, b) => a + b, 0) / xs.length;
  assert.ok(eqMaxDiff < 0.01, `tropics unchanged (${eqMaxDiff})`);
  const r60 = mean(midRatios), r75 = mean(polarRatios);
  assert.ok(r60 > 0.45 && r60 < 0.58, `60 deg ratio ~0.51 (${r60})`);
  assert.ok(r75 > 0.34 && r75 < 0.45, `75 deg ratio ~0.39 (${r75})`);
});

test('mixedLayerRestratification residual mixed eliminates abyssal return-flow leakage and conserves water, heat, and salt', () => {
  const mesh = buildMesh(new Grid(16));
  const C = mesh.nCells, E = mesh.nEdges;
  const runCase = (residual, eddyDiffusivity) => {
    const oc = createOcean(mesh, { everySteps: 1, iceDrift: false, eddyDiffusivity, mixedLayerRestratification: { coefficient: 2000, decayDays: 0, residual } });
    const surfaceT = new Float64Array(C), ice = new Float64Array(C);
    for (let i = 0; i < C; i++) surfaceT[i] = 280 + 8 * Math.sin(mesh.latCell[i]);
    oc.initialize(surfaceT, ice);
    oc.boundaryDepths.fill(60);
    const L = oc.layers;
    const totals = () => {
      let h = 0, q = 0, w = 0;
      for (let k = 0; k < L; k++) for (let i = 0; i < C; i++) {
        h += mesh.areaCell[i] * oc.h[k * C + i];
        q += mesh.areaCell[i] * oc.Q[k * C + i];
        w += mesh.areaCell[i] * oc.W[k * C + i];
      }
      return { h, q, w };
    };
    const before = totals();
    oc.phases.eddy(3600);
    const after = totals();
    const fluxes = new Float64Array(oc.shared.eddyFlux);
    let maxAbyss = 0, maxSurface = 0;
    for (let e = 0; e < E; e++) {
      maxSurface = Math.max(maxSurface, Math.abs(fluxes[e]));
      for (let k = 35; k < L; k++) maxAbyss = Math.max(maxAbyss, Math.abs(fluxes[k * E + e]));
    }
    return { before, after, maxAbyss, maxSurface };
  };
  const col = runCase('column', 0), mix = runCase('mixed', 0), both = runCase('mixed', 1000);
  assert.ok(col.maxAbyss > 100, `column leaks clipped MLE into abyss (${col.maxAbyss})`);
  assert.ok(mix.maxAbyss < col.maxAbyss * 1e-10, `mixed confines clipped MLE out of abyss (${mix.maxAbyss} vs ${col.maxAbyss})`);
  assert.ok(mix.maxSurface > 0, `mixed keeps active surface MLE (${mix.maxSurface})`);
  for (const [label, r] of [['mixed MLE', mix], ['mixed MLE+GM', both]]) {
    close(r.after.h, r.before.h, Math.abs(r.before.h) * 1e-13 + 1e-6, `water conserved under ${label}`);
    close(r.after.q, r.before.q, Math.abs(r.before.q) * 1e-13 + 1e-6, `heat conserved under ${label}`);
    close(r.after.w, r.before.w, Math.abs(r.before.w) * 1e-13 + 1e-6, `salt conserved under ${label}`);
  }
});

test('aerosolPhase keeps pristine marine clouds supercooled while dusty air stays near linear phase ramp', () => {
  const C = 2, fields = new Float32Array(AEROSOL_FIELDS * C);
  fields[0] = 0.01; fields[C + 0] = 0.05; fields[3 * C + 0] = 0.003;
  fields[1] = 0.08; fields[C + 1] = 0.08; fields[3 * C + 1] = 0.05;
  const pClean = aerosolPhaseExponent(fields, C, 0, 2.2);
  const pDusty = aerosolPhaseExponent(fields, C, 1, 2.2);
  assert.ok(pClean > 1.75 && pClean < 1.95, `pristine SO exponent ~1.82 (${pClean})`);
  assert.ok(pDusty > 1.0 && pDusty < 1.05, `dusty NH/tropical exponent ~1.02 (${pDusty})`);
  const fns = physicsFunctions({ aerosol: 'mac', phaseExponent: 2.2, aerosolPhase: true });
  assert.ok(fns.includes('fn setAerosolPhase(') && fns.includes('PHASE_EXP_CELL'));
  const patched = phaseCurveKernels({ adjustPlume: PHYSICS_KERNELS.adjustPlume, adjustRain: PHYSICS_KERNELS.adjustRain }, true);
  assert.ok(patched.adjustPlume.includes('setAerosolPhase(i);') && patched.adjustRain.includes('setAerosolPhase(i);'));
});
