import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { topographyFromInt16, createGeography } from '../js/geography.module.js';
import {
  SEAWATER, THERMOBARIC, THERMOBARIC_EXPANSION, THERMOBARIC_CONTRACTION,
  seawaterDensity, thermalExpansion, halineContraction, thermobaricSlope, inSituDensity, salinityForDensity,
} from '../js/ocean/seawater.module.js';
import { columnScratch, convectiveAdjustment, boundaryLayer, interiorMixing, mixColumn } from '../js/ocean/column.module.js';
import { createOcean, BRINE_PLUME, brinePlumeOptions, displacedWeight, SALT_REFERENCE } from '../js/ocean/layered.module.js';
import { DT, DEG, mesh, C, E, hybridOcean, maxSpeed } from './helpers/layered.mjs';
import { shelfBands } from './helpers/iceShelf.mjs';

test('brinePlumeOptions validates defaults, custom overrides and invalid inputs', () => {
  assert.equal(brinePlumeOptions(false), null);
  assert.equal(brinePlumeOptions(null), null);
  assert.equal(brinePlumeOptions(undefined), null);
  assert.deepEqual(brinePlumeOptions(true), BRINE_PLUME);
  assert.deepEqual(brinePlumeOptions({ fraction: 1, exponent: 0 }), { ...BRINE_PLUME, fraction: 1, exponent: 0 });
  for (const bad of [
    { fraction: 0 }, { fraction: -0.1 }, { fraction: 1.01 }, { fraction: NaN },
    { exponent: -0.5 }, { exponent: Infinity },
    { densityExcess: 0 }, { densityExcess: -0.01 },
    { maxDepth: 0 }, { maxDepth: -10 },
  ]) {
    assert.throws(() => brinePlumeOptions(bad));
  }
});

test('brinePlume conserves salt, follows Nguyen (2009) F(z), respects halocline zP, maxDepth, melt, fresh, shelves and rh18 saltIn', () => {
  const { raster, options } = shelfBands(0);
  const geo = createGeography(mesh, raster, { ...options, iceShelves: 'cavity' });
  const plume = { fraction: 0.7, exponent: 5, densityExcess: 0.05, maxDepth: 500 };
  const ocean = createOcean(mesh, { geography: geo, everySteps: 1, brinePlume: plume, shelfMelt: false, mstarScheme: 'rh18' });
  const L = ocean.layers;
  const openCells = [];
  let shelfCell = -1;
  for (let i = 0; i < C; i++) {
    if (geo.cavity[i] && shelfCell < 0) shelfCell = i;
    else if (ocean.cellOcean[i] && !geo.cavity[i]) openCells.push(i);
  }
  assert.ok(openCells.length >= 4 && shelfCell >= 0);

  const [arctic, southern, capped, melting] = openCells;
  const surfaceT = new Float64Array(C).fill(273.15);
  const ice0 = new Float64Array(C);
  ice0[melting] = 1.0;
  ocean.initialize(surfaceT, ice0);

  const setUniformGrid = (i, profile) => {
    const H = ocean.D[i] + ocean.eta[i];
    const dz = H / L;
    let z = 0;
    for (let k = 0; k < L; k++) {
      const n = k * C + i;
      const [t, s] = profile(z + 0.5 * dz, k);
      ocean.h[n] = dz;
      ocean.Q[n] = dz * t;
      ocean.W[n] = dz * s;
      z += dz;
    }
  };
  setUniformGrid(arctic, (z) => [271.5, z < 150 ? 32.5 : 34.5]);
  setUniformGrid(southern, () => [271.5, 34.2]);
  setUniformGrid(capped, (z) => [271.5, 34.0 + 1e-4 * z]);
  setUniformGrid(melting, () => [271.5, 34.0]);

  const saltBefore = (i) => {
    let s = 0;
    for (let k = 0; k < L; k++) s += ocean.W[k * C + i];
    return s;
  };
  const colWBefore = (i) => Float64Array.from({ length: L }, (_, k) => ocean.W[k * C + i]);

  const beforeArctic = colWBefore(arctic);
  const beforeSouthern = colWBefore(southern);
  const beforeCapped = colWBefore(capped);
  const beforeMelting = colWBefore(melting);
  const beforeShelf = colWBefore(shelfCell);

  const ice1 = Float64Array.from(ice0);
  ice1[arctic] = 0.2;
  ice1[southern] = 0.2;
  ice1[capped] = 0.2;
  ice1[melting] = 0.8;
  ice1[shelfCell] = 0.2;

  ocean.fresh[arctic] = -10;
  ocean.fresh[southern] = 5;
  ocean.readSurface(surfaceT, ice1);

  const grownGrow = 0.2 * 917 / 1000;
  const brineGrow = (SALT_REFERENCE - 5) * grownGrow;
  const expectedSaltInArctic = SALT_REFERENCE * (-10) / 1000 + (1 - plume.fraction) * brineGrow;
  assert.ok(Math.abs(ocean.saltIn[arctic] - expectedSaltInArctic) < 1e-12);
  const grownMelt = -0.2 * 917 / 1000;
  const expectedSaltInMelt = (SALT_REFERENCE - 5) * grownMelt;
  assert.ok(Math.abs(ocean.saltIn[melting] - expectedSaltInMelt) < 1e-12);

  ocean.salt();

  const expectedDeltaArctic = SALT_REFERENCE * (-10) / 1000 + brineGrow;
  const actualDeltaArctic = saltBefore(arctic) - beforeArctic.reduce((a, b) => a + b, 0);
  assert.ok(Math.abs(actualDeltaArctic - expectedDeltaArctic) < 1e-11);

  const expectedDeltaSouthern = SALT_REFERENCE * 5 / 1000 + brineGrow;
  const actualDeltaSouthern = saltBefore(southern) - beforeSouthern.reduce((a, b) => a + b, 0);
  assert.ok(Math.abs(actualDeltaSouthern - expectedDeltaSouthern) < 1e-11);

  const actualDeltaCapped = saltBefore(capped) - beforeCapped.reduce((a, b) => a + b, 0);
  assert.ok(Math.abs(actualDeltaCapped - brineGrow) < 1e-11);

  const dzArctic = ocean.h[arctic];
  let deepArctic = 0, deepSouthern = 0;
  for (let k = 0; k < L; k++) {
    const z = k * dzArctic;
    const dArctic = ocean.W[k * C + arctic] - beforeArctic[k];
    const dSouthern = ocean.W[k * C + southern] - beforeSouthern[k];
    if (z > 250) deepArctic += dArctic;
    if (z > 250 && z < 550) deepSouthern += dSouthern;
    if (z > 500 + dzArctic) assert.equal(dSouthern, 0);
  }
  assert.equal(deepArctic, 0);
  assert.ok(deepSouthern > 0.3 * plume.fraction * brineGrow);

  const dzCapped = ocean.h[capped];
  let maxDepthIdx = 0;
  for (let k = 0; k < L; k++) if (ocean.W[k * C + capped] - beforeCapped[k] > 0) maxDepthIdx = k;
  assert.ok(maxDepthIdx * dzCapped < plume.maxDepth + 1e-9);
  assert.ok((maxDepthIdx + 1) * dzCapped >= plume.maxDepth - 1e-9);

  for (let k = 1; k < L; k++) assert.equal(ocean.W[k * C + melting], beforeMelting[k]);
  assert.ok(Math.abs((ocean.W[melting] - beforeMelting[0]) - expectedSaltInMelt) < 1e-11);

  for (let k = 0; k < L; k++) assert.equal(ocean.W[k * C + shelfCell], beforeShelf[k]);
});

test('thermobaric EOS functions match finite differences of inSituDensity', () => {
  const t = 274.15, s = 34.5, z = 2500, eps = 1e-4;
  assert.equal(inSituDensity(t, s, 0), seawaterDensity(t, s));
  assert.equal(inSituDensity(t, s, z), seawaterDensity(t, s) + thermobaricSlope(t, s) * z);
  const alphaFD = -(inSituDensity(t + eps, s, z) - inSituDensity(t - eps, s, z)) / (2 * eps * SEAWATER.rho0);
  const betaFD = (inSituDensity(t, s + eps, z) - inSituDensity(t, s - eps, z)) / (2 * eps * SEAWATER.rho0);
  assert.ok(Math.abs(alphaFD - (thermalExpansion(t, s) + THERMOBARIC_EXPANSION * z)) < 1e-11);
  assert.ok(Math.abs(betaFD - (halineContraction(t, s) - THERMOBARIC_CONTRACTION * z)) < 1e-11);
  assert.ok(THERMOBARIC.mu1 > 0 && THERMOBARIC.mu2 > 0);
});

test('thermobaricStability triggers deep thermobaric convection, keeps centered PE origin-free, and updates boundaryLayer and interiorMixing', () => {
  const K = 2;
  const cold = 272.15, warm = 275.15, fresh = 34.0;
  const salty = salinityForDensity(seawaterDensity(cold, fresh) + 0.005, warm);
  const hDeep = Float64Array.of(2000, 500);

  for (const convectivePe of ['centered', 'raw']) {
    for (const thermobaricStability of [false, true]) {
      const T = Float64Array.of(cold, warm), S = Float64Array.of(fresh, salty);
      const { released } = convectiveAdjustment(hDeep, T, S, K, columnScratch(K), { thermobaricStability, convectivePe });
      if (!thermobaricStability) {
        assert.deepEqual([T[0], T[1]], [cold, warm]);
        assert.equal(released, 0);
      } else {
        assert.ok(Math.abs(T[0] - (2000 * cold + 500 * warm) / 2500) < 1e-9);
        assert.equal(T[1], T[0]);
        assert.equal(S[1], S[0]);
        assert.ok(released > 0);
      }
    }
  }

  for (const interiorShear of ['lmd94', 'pp81']) {
    for (const thermobaricStability of [false, true]) {
      const kappa = new Float64Array(K), nu = new Float64Array(K);
      interiorMixing({ h: hDeep, T: Float64Array.of(cold, warm), S: Float64Array.of(fresh, salty), K, thermobaricStability, interiorShear, convectiveDiffusivity: 0.1 }, kappa, nu, columnScratch(K));
      if (thermobaricStability) assert.equal(kappa[0], 0.1);
      else assert.ok(kappa[0] < 1e-3);
    }
  }

  const Tshallow = Float64Array.of(cold, warm), Sshallow = Float64Array.of(fresh, salty);
  convectiveAdjustment(Float64Array.of(50, 500), Tshallow, Sshallow, K, columnScratch(K), { thermobaricStability: true });
  assert.deepEqual([Tshallow[0], Tshallow[1]], [cold, warm]);

  const Tdraft = Float64Array.of(cold, warm), Sdraft = Float64Array.of(fresh, salty);
  const draftRes = convectiveAdjustment(Float64Array.of(50, 500), Tdraft, Sdraft, K, columnScratch(K), { thermobaricStability: true }, 1950);
  assert.ok(Math.abs(Tdraft[0] - Tdraft[1]) < 1e-9 && draftRes.released > 0);

  const Tunif = Float64Array.of(cold, cold), Sunif = Float64Array.of(fresh, fresh);
  const unifRes = convectiveAdjustment(Float64Array.of(500, 1500), Tunif, Sunif, K, columnScratch(K), { thermobaricStability: true, convectivePe: 'centered' }, 400);
  assert.equal(unifRes.released, 0);

  const hBL = Float64Array.of(100, 100, 100, 100);
  const TBL = Float64Array.of(274.5, 274.0, 273.5, 273.0);
  const SBL = Float64Array.of(34.5, 34.5, 34.5, 34.5);
  const kOff = new Float64Array(4), kOn = new Float64Array(4);
  const blOff = boundaryLayer({ h: hBL, T: TBL, S: SBL, K: 4, top: 2000, ustar: 0.02, f: 1e-4, dt: 3600, thermobaricStability: false }, kOff, columnScratch(4));
  const blOn = boundaryLayer({ h: hBL, T: TBL, S: SBL, K: 4, top: 2000, ustar: 0.02, f: 1e-4, dt: 3600, thermobaricStability: true }, kOn, columnScratch(4));
  assert.ok(blOn.depth < blOff.depth);

  const Tmix = Float64Array.of(cold, warm), Smix = Float64Array.of(fresh, salty);
  const km = new Float64Array(2), nm = new Float64Array(2);
  mixColumn({ h: Float64Array.of(50, 500), T: Tmix, S: Smix, K: 2, top: 1950, ustar: 0, f: 1e-4, dt: 3600, options: { thermobaricStability: true } }, { kappa: km, nu: nm }, columnScratch(2));
  assert.ok(Math.abs(Tmix[0] - Tmix[1]) < 1e-6);
});

test('thermobaric keeps a seamount at rest and drives flow across a deep compensated front', () => {
  for (const options of [{ thermobaric: true }, { thermobaric: true, thermobaricStability: true, brinePlume: true }]) {
    const { ocean, surfaceT, ice, flux, calm } = hybridOcean(options, (lat, lon) => 4000 - 3500 * Math.exp(-((lat / (8 * DEG)) ** 2 + (lon / (8 * DEG)) ** 2)));
    for (let n = 0; n < 64; n++) ocean.advance(surfaceT, ice, flux, calm, DT);
    const speed = maxSpeed(ocean);
    assert.ok(speed < 0.01, `seamount speed ${speed}`);
  }

  const runFront = (thermobaric) => {
    const { ocean, surfaceT, ice, flux, calm } = hybridOcean({ thermobaric });
    const L = ocean.layers, cold = (i) => Math.cos(mesh.lonCell[i]) < 0, { h, Q, W } = ocean;
    for (let i = 0; i < C; i++) {
      if (!cold(i)) continue;
      let top = 0;
      for (let k = 0; k < L; k++) {
        const n = k * C + i, hv = h[n];
        if (hv > 1 && top + 0.5 * hv > 1500) {
          const t = Q[n] / hv, s = W[n] / hv, colder = t - 2;
          Q[n] = hv * colder;
          W[n] = hv * salinityForDensity(seawaterDensity(t, s), colder);
        }
        top += hv;
      }
    }
    for (let n = 0; n < 4; n++) ocean.advance(surfaceT, ice, flux, calm, DT);
    let fastest = 0, towardWarm = 0, count = 0, aligned = 0;
    for (let e = 0; e < E; e++) {
      const a = mesh.cellsOnEdge[2 * e], b = mesh.cellsOnEdge[2 * e + 1];
      if (cold(a) === cold(b)) continue;
      const sign = cold(a) ? 1 : -1;
      let topA = 0, topB = 0;
      for (let k = 0; k < L; k++) {
        const ha = h[k * C + a], hb = h[k * C + b], uk = ocean.u[k * E + e];
        if (ha > 1 && hb > 1 && 0.5 * (topA + topB) + 0.25 * (ha + hb) > 1700) {
          fastest = Math.max(fastest, Math.abs(uk));
          towardWarm += sign * uk;
          if (sign * uk > 0) aligned++;
          count++;
        }
        topA += ha; topB += hb;
      }
    }
    return { fastest, mean: towardWarm / count, share: aligned / count };
  };
  const off = runFront(false), on = runFront(true);
  assert.ok(off.fastest < 1e-3, `off fastest ${off.fastest}`);
  assert.ok(on.mean > 2e-3 && on.share > 0.9, `on mean ${on.mean}, share ${on.share}`);
});

test('thermobaric ice-shelf cavities stay at rest and convert shelfLoadThermobaric across save/load', () => {
  const { raster, options } = shelfBands(250);
  const geo = createGeography(mesh, raster, { ...options, iceShelves: 'cavity' });
  const still = () => [271.65, 34.4];
  const runShelf = (thermobaric, savedInput = null) => {
    const ocean = createOcean(mesh, { geography: geo, everySteps: 1, shelfMelt: false, thermobaric });
    const L = ocean.layers, ice = new Float64Array(C), calm = new Float64Array(E), flux = new Float64Array(C);
    const skin = new Float64Array(C).fill(still()[0]);
    if (savedInput) {
      ocean.load(savedInput, skin, ice);
    } else {
      ocean.initialize(skin, ice);
      const saved = { ...ocean.serialize(), ...ocean.restartArrays(), flux: new Float64Array(C) };
      for (let i = 0; i < C; i++) {
        let sum = 0;
        for (let k = 0; k < L; k++) sum += saved.h[k * C + i];
        for (let k = 0; k < L; k++) {
          const n = k * C + i;
          if (sum > 0) saved.h[n] *= ocean.D[i] / sum;
          saved.Q[n] = saved.h[n] * still()[0]; saved.W[n] = saved.h[n] * still()[1];
          saved.T[n] = still()[0]; saved.S[n] = still()[1];
        }
        saved.eta[i] = 0; saved.previousT0[i] = still()[0];
        if (saved.shelfLoad) saved.shelfLoad[i] = geo.cavity[i] ? displacedWeight(geo.iceDraft[i], still, thermobaric ? inSituDensity : seawaterDensity) : 0;
      }
      saved.u.fill(0);
      ocean.load(saved, skin, ice);
    }
    const serialized = ocean.serialize();
    assert.equal(!!serialized.shelfLoadThermobaric, thermobaric);
    for (let n = 0; n < 48; n++) ocean.advance(skin, ice, flux, calm, 3600);
    return { speed: maxSpeed(ocean), serialized };
  };
  const plain = runShelf(false);
  const tb = runShelf(true);
  const convertedToTb = runShelf(true, plain.serialized);
  const convertedFromTb = runShelf(false, tb.serialized);
  assert.ok(tb.speed < 1e-6, `tb shelf rest ${tb.speed}`);
  assert.ok(convertedToTb.speed < 1e-6, `converted to tb shelf rest ${convertedToTb.speed}`);
  assert.ok(convertedFromTb.speed < 1e-6, `converted from tb shelf rest ${convertedFromTb.speed}`);
});

test('CPU ocean with all Frontier 4 options conserves water, heat and salt without drying for both saltTimings', () => {
  for (const saltTiming of ['before', 'after']) {
    const { ocean, surfaceT, ice, flux, calm } = hybridOcean({ brinePlume: true, thermobaric: true, thermobaricStability: true, saltTiming, eddyDiffusivity: 1000 });
    const L = ocean.layers;
    const totals = () => {
      let vol = 0, salt = 0;
      for (let i = 0; i < C; i++) {
        if (!ocean.cellOcean[i]) continue;
        const a = mesh.areaCell[i];
        for (let k = 0; k < L; k++) { const n = k * C + i; vol += a * ocean.h[n]; salt += a * ocean.W[n]; }
      }
      return { vol, salt };
    };
    const start = totals();
    let expectedSaltAdded = 0;
    for (let n = 0; n < 8; n++) {
      for (let i = 0; i < C; i++) {
        if (mesh.latCell[i] < -55 * DEG && ocean.cellOcean[i]) {
          ice[i] += 0.05;
          expectedSaltAdded += mesh.areaCell[i] * (SALT_REFERENCE - 5) * 0.05 * 917 / 1000;
        }
      }
      ocean.advance(surfaceT, ice, flux, calm, DT);
    }
    const end = totals();
    assert.ok(Math.abs(end.vol - start.vol) / start.vol < 1e-10);
    assert.ok(Math.abs((end.salt - start.salt) - expectedSaltAdded) / Math.abs(start.salt) < 1e-10);
    assert.equal(ocean.diagnostics().oceanDried, 0);
  }
});

test('default CPU ocean 16-step state on real topography is bit-identical to master baseline', () => {
  const topo = topographyFromInt16(readFileSync(new URL('../data/topography_0p25.bin', import.meta.url)).buffer);
  const m = createModel(new Grid(16), { topography: topo });
  const init = initializeState(m, {});
  for (let a = 0; a < init.length; a++) m.state[a].set(init[a]);
  for (let step = 0; step < 16; step++) m.step(1350);
  const h = createHash('sha256');
  for (const arr of [m.ocean.h, m.ocean.u, m.ocean.Q, m.ocean.W, m.ocean.eta, m.ocean.mixedDepths, m.ocean.boundaryDepths]) {
    h.update(Buffer.from(arr.buffer, arr.byteOffset, arr.byteLength));
  }
  assert.equal(h.digest('hex'), 'c82c51c17082aa4f823d44692c7c70ad626d97a01bd7d5281cd12f6d735da304');
});
