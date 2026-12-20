import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createSigmaCore, sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { createMoistPhysics, saturationHumidity } from '../js/physics/moist.module.js';
import { convectiveAdjustment, columnScratch } from '../js/ocean/column.module.js';
import { createOcean } from '../js/ocean/layered.module.js';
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
    const moist = createMoistPhysics(mesh, core, { iceFallMelt, bergeronAutoconversion: false, autoconversionRate: 0, cloudLifetime: 1e12, stratiformLifetime: null, autoconversionFloor: 'none', rainEvaporation: 0, stratocumulusInversion: null, condensation: 'saturation', boundaryCondensation: 'saturation', iceSaturation: false });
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
