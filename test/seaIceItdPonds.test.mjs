import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { buildMesh } from '../js/mesh.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import {
  createSeaIce, FREEZING_POINT, MELTING_POINT, MELT_PONDS, ICE_ITD_BOUNDS, itdRemap,
  iceExchangeOptions, DEFAULT_ICE_EXCHANGE, SNOW_AGEING,
} from '../js/physics/ice.module.js';
import { ridgeCategories, ICE_DRIFT, ICE_REMNANT } from '../js/ocean/iceDrift.module.js';
import { createOcean } from '../js/ocean/layered.module.js';
import { encodeState, decodeState } from '../js/stateFile.module.js';
import { layoutFor, PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import { physicsConstants, physicsFunctions, seaSurfaceWgsl, snowOnSea, physicsKernel, radiationKernel, physicsSurfaceKernel } from '../js/gpu/physics.gpu.js';
import { driftSections, iceDriftHead, iceDriftKernels } from '../js/gpu/iceDrift.gpu.js';

const skipGpu = process.env.SKIP_GPU === '1';
let gpuAvailable = false;
if (!skipGpu) {
  try { await import('webgpu'); gpuAvailable = true; } catch { gpuAvailable = false; }
}
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};
const { createForcedOcean } = gpuAvailable ? await import('../js/gpu/forcing.gpu.js') : {};
const { readRanges } = gpuAvailable ? await import('../js/gpu/device.module.js') : {};

const N = 16;
const DT = 1350;
const mesh = buildMesh(new Grid(N));
const C = mesh.nCells;

function near(a, b, tol, msg) {
  assert.ok(Math.abs(a - b) <= tol, `${msg}: ${a} vs ${b} (diff ${Math.abs(a - b)}, tol ${tol})`);
}

function checkAggregateInvariant(sea, ice, surfaceT, i, tol = 1e-11) {
  let A = 0, V = 0, S = 0, E = 0;
  for (let n = 0; n < sea.categories; n++) {
    const idx = n * C + i, an = sea.catArea[idx], vn = sea.catVol[idx], sn = sea.catSnow[idx], Tn = sea.catSkin[idx];
    assert.ok(an >= 0 && vn >= 0 && sn >= 0, `cell ${i} cat ${n} non-negative`);
    if (an > 0) {
      const hn = vn / an;
      assert.ok(hn >= ICE_ITD_BOUNDS[n] - 1e-12 && hn < ICE_ITD_BOUNDS[n + 1] + 1e-12, `cell ${i} cat ${n} thickness ${hn} in [${ICE_ITD_BOUNDS[n]}, ${ICE_ITD_BOUNDS[n + 1]})`);
      A += an; V += vn; S += sn; E += an * sea.skinHeatCapacity * (Tn - FREEZING_POINT);
    }
  }
  near(sea.concentration[i], A, tol, `cell ${i} aggregate A`);
  if (A > 0) {
    near(ice[i], V / A, tol, `cell ${i} aggregate h`);
    near(sea.snow[i], S / A, tol, `cell ${i} aggregate snow`);
    near(surfaceT[i], FREEZING_POINT + E / (A * sea.skinHeatCapacity), tol, `cell ${i} aggregate T`);
  } else {
    assert.equal(ice[i], 0, `cell ${i} empty ice`);
    assert.equal(sea.snow[i], 0, `cell ${i} empty snow`);
  }
}

describe('CPU: sea-ice ITD and melt ponds', () => {
  test('constants, defaults, and option validation', () => {
    assert.deepEqual(MELT_PONDS, {
      aspect: 0.8, maxFraction: 0.5, runoffMin: 0.15, runoffMax: 0.85,
      drainDays: 10, refreezeDays: 7, opticalDepth: 0.1, lidFull: 0.05,
      snowMask: 5, deepAlbedo: 0.2, whiteAlbedo: 0.64,
    });
    assert.deepEqual(ICE_ITD_BOUNDS, [0, 0.6445072, 1.3914335, 2.4701794, 4.5672879, Infinity]);
    const def = createSeaIce(mesh);
    assert.equal(def.categories, 1);
    assert.equal(def.meltPonds, false);
    assert.equal(def.pondVol, null);
    assert.equal(def.pondLid, null);
    assert.equal(def.catArea, null);
    assert.equal(def.catVol, null);
    assert.equal(def.catSnow, null);
    assert.equal(def.catSkin, null);
    assert.equal('pondVol' in def.shared, false);
    assert.equal('catArea' in def.shared, false);
    assert.throws(() => createSeaIce(mesh, { categories: 3 }), /1 or 5/);
    assert.throws(() => createSeaIce(mesh, { categories: 0 }), /1 or 5/);
    assert.throws(() => createSeaIce(mesh, { categories: 5, iceLight: true, brineReservoir: true }), /brineReservoir/);
    assert.throws(() => createSeaIce(mesh, { meltPonds: 'yes' }), /true or false/);
  });

  test('off-path WGSL and layout byte-identity', () => {
    const plain = layoutFor(mesh, 8);
    const explicitOff = layoutFor(mesh, 8, 0, 0, 0, null, false, 0, 0, false, false, false, false, false, 0, false, false, false, false, false, false, false, false, false, false, false, false, false, false, 1);
    assert.deepEqual(plain.PH, explicitOff.PH);
    assert.equal(plain.PH.PONDV, undefined);
    assert.equal(plain.PH.PONDL, undefined);
    assert.equal(plain.PH.CATA, undefined);
    const withPonds = layoutFor(mesh, 8, ...new Array(26), true, 1);
    assert.equal(withPonds.PH.PONDV, plain.PH.total);
    assert.equal(withPonds.PH.PONDL, plain.PH.total + C);
    assert.equal(withPonds.PH.total, plain.PH.total + 2 * C);
    const withCats = layoutFor(mesh, 8, ...new Array(26), false, 5);
    assert.equal(withCats.PH.CATA, plain.PH.total);
    assert.equal(withCats.PH.CATV, plain.PH.total + 5 * C);
    assert.equal(withCats.PH.CATS, plain.PH.total + 10 * C);
    assert.equal(withCats.PH.CATT, plain.PH.total + 15 * C);
    assert.equal(withCats.PH.total, plain.PH.total + 20 * C);

    const physDef = { ...PHYSICS_DEFAULTS, kTop: 0, stratusLayer: 6, stabilityLayer: 5, R: 287.05, iceTransfer: iceExchangeOptions(DEFAULT_ICE_EXCHANGE) };
    const physOff = { ...physDef, meltPonds: false, categories: 1 };
    assert.equal(physicsConstants(physDef), physicsConstants(physOff));
    assert.equal(physicsFunctions(physDef), physicsFunctions(physOff));
    assert.equal(seaSurfaceWgsl(physDef), seaSurfaceWgsl(physOff));
    assert.equal(physicsKernel(false, false, false, true, false), physicsKernel(false, false, false, true, false, false));
    assert.equal(radiationKernel(false, false, false, false, false), radiationKernel(false, false, false, false, false, false));
    assert.equal(physicsSurfaceKernel(false, false, null, false, false, physDef), physicsSurfaceKernel(false, false, null, false, false, physOff));
    assert.equal(snowOnSea('x'), snowOnSea('x', 1));
    assert.ok(!/POND_|PH_POND|ITD_|PH_CAT/.test(physicsConstants(physDef) + physicsFunctions(physDef) + seaSurfaceWgsl(physDef)));

    const E = mesh.nEdges;
    assert.deepEqual(driftSections(C, E, false), driftSections(C, E, false, false, 1));
    const thermo = { skinHeatCapacity: 2e5, iceDensity: 917, latentHeatFusion: 3.34e5, freshSnowAlbedo: SNOW_AGEING.freshSnowAlbedo };
    const headBase = { options: ICE_DRIFT, waterDensity: 1026, thermo, minimumConcentration: 0.01, removal: { concentration: 0.01, volume: 1e-4 }, remnant: ICE_REMNANT, freezing: FREEZING_POINT, implicitStress: false, given: false, brine: false };
    assert.equal(iceDriftHead(headBase), iceDriftHead({ ...headBase, meltPonds: false, categories: 1 }));
    const kBase = { K: '@compute @workgroup_size(64) fn main() {\n', idx: '0', options: ICE_DRIFT, third: true, brine: false, turbulent: true };
    assert.deepEqual(iceDriftKernels(kBase), iceDriftKernels({ ...kBase, meltPonds: false, categories: 1 }));

    const mDef = createModel(new Grid(N), {}), mOff = createModel(new Grid(N), { ice: { meltPonds: false, categories: 1 } });
    for (const m of [mDef, mOff]) {
      initializeState(m, {}).forEach((v, a) => m.state[a].set(v));
      m.ocean.initialize(m.state[3], m.state[6]);
      for (let s = 0; s < 4; s++) m.step(DT);
    }
    for (let a = 0; a < mDef.state.length; a++) assert.deepEqual(Array.from(mDef.state[a]), Array.from(mOff.state[a]), `state[${a}] bit-identical`);
    assert.deepEqual(Array.from(mDef.seaIce.concentration), Array.from(mOff.seaIce.concentration));
  });

  test('meltPonds albedo formula, geometry, evolution, and energy conservation', () => {
    const sea = createSeaIce(mesh, { meltPonds: true, iceExchange: 'instant' });
    const ice = new Float64Array(C), surfaceT = new Float64Array(C);
    ice[0] = 1.5; surfaceT[0] = MELTING_POINT; sea.concentration[0] = 0.8;
    const unponded = sea.albedo(ice[0], null, 0, 1, MELTING_POINT, sea.freshSnowAlbedo, 0);
    near(unponded, MELT_PONDS.whiteAlbedo, 1e-12, 'bare unponded melting ice is white ice 0.64');

    sea.pondVol[0] = 0.1; sea.pondLid[0] = 0;
    const ap = Math.min(0.5, Math.sqrt(0.1 / 0.8));
    const hp = Math.min(0.9 * 1.5, 0.8 * ap);
    const aPondOpen = 0.2 + (0.64 - 0.2) * Math.exp(-hp / 0.1);
    const expectedPonded = (1 - ap) * 0.64 + ap * aPondOpen;
    const ponded = sea.albedo(ice[0], null, 0, 1, MELTING_POINT, sea.freshSnowAlbedo, 0);
    near(ponded, expectedPonded, 1e-12, 'bare ponded ice albedo');
    assert.ok(ponded < unponded - 0.1, 'ponds darken bare ice substantially');

    const masked = sea.albedo(ice[0], null, 5, 1, MELTING_POINT, 0.85, 0);
    const noPondSnow = 0.64 + (5 / 20) * (0.85 - 0.64);
    near(masked, noPondSnow, 1e-12, '5 kg/m2 snow masks melt ponds completely');

    sea.pondLid[0] = 0.05;
    near(sea.albedo(ice[0], null, 0, 1, MELTING_POINT, sea.freshSnowAlbedo, 0), 0.64, 1e-12, '5 cm skim lid restores white ice albedo');

    sea.pondVol[0] = 0; sea.pondLid[0] = 0;
    ice[0] = 1.5; surfaceT[0] = MELTING_POINT; sea.concentration[0] = 0.85; sea.snow[0] = 10;
    const flux = new Float64Array(C);
    const E0 = sea.energy(surfaceT[0], ice[0], sea.snow[0], sea.concentration[0]);
    let totalFlux = 0;
    flux[0] = 160;
    for (let s = 0; s < 120; s++) {
      sea.update(surfaceT, ice, flux, 0, DT);
      totalFlux += flux[0] * DT;
      if (ice[0] > 0) {
        const aP = Math.min(0.5, Math.sqrt(sea.pondVol[0] / 0.8));
        const hP = Math.min(0.9 * ice[0], 0.8 * aP);
        assert.ok(sea.pondVol[0] <= aP * hP + 1e-12, 'pond volume within geometric bound');
        assert.ok(sea.pondLid[0] <= hP + 1e-12, 'pond lid within pond depth');
      }
    }
    const peakVp = sea.pondVol[0];
    assert.ok(peakVp > 0.01, `summer melt fills melt ponds: Vp = ${peakVp}`);
    assert.equal(sea.pondLid[0], 0, 'no skim lid during active melt');

    flux[0] = -120;
    for (let s = 0; s < 200; s++) {
      sea.update(surfaceT, ice, flux, 0, DT);
      totalFlux += flux[0] * DT;
    }
    assert.ok(sea.pondLid[0] > 0.01, `autumn cooling grows skim lid: h_lid = ${sea.pondLid[0]}`);
    assert.ok(sea.pondVol[0] < peakVp, `deep cold decays pond volume: ${sea.pondVol[0]} < ${peakVp}`);
    const E1 = sea.energy(surfaceT[0], ice[0], sea.snow[0], sea.concentration[0]);
    near(E1 - E0, totalFlux, 1e-6 * Math.abs(totalFlux), 'energy conserved exactly with meltPonds');

    flux[0] = 2000;
    for (let s = 0; s < 400 && ice[0] > 0; s++) sea.update(surfaceT, ice, flux, 0, DT);
    assert.equal(ice[0], 0, 'melted away');
    assert.equal(sea.pondVol[0], 0, 'meltAway zeroes pondVol');
    assert.equal(sea.pondLid[0], 0, 'meltAway zeroes pondLid');
  });

  test('itdRemap exact conservation of A, V, S, E under growth, melt, and out-of-bounds sweep', () => {
    const a = Float64Array.from([0.2, 0.25, 0.2, 0.15, 0.1]);
    const hOld = Float64Array.from([0.35, 1.0, 1.9, 3.4, 5.8]);
    const v = Float64Array.from(a, (an, n) => an * (hOld[n] + (n < 3 ? 0.12 : 0.04)));
    const s = Float64Array.from(a, (an, n) => an * (10 + 5 * n));
    const e = Float64Array.from(a, (an, n) => an * 2e5 * (-5 - n));
    const sum = (arr) => arr.reduce((x, y) => x + y, 0);
    const [A0, V0, S0, E0] = [sum(a), sum(v), sum(s), sum(e)];
    itdRemap(a, v, s, e, hOld);
    near(sum(a), A0, 1e-14, 'growth remap A');
    near(sum(v), V0, 1e-14, 'growth remap V');
    near(sum(s), S0, 1e-14, 'growth remap S');
    near(sum(e), E0, 1e-9, 'growth remap E');
    for (let n = 0; n < 5; n++) if (a[n] > 0) {
      const hn = v[n] / a[n];
      assert.ok(hn >= ICE_ITD_BOUNDS[n] && hn < ICE_ITD_BOUNDS[n + 1], `growth bin ${n} h=${hn}`);
    }

    const hOld2 = Float64Array.from(a, (an, n) => (an > 0 ? v[n] / an : 0));
    for (let n = 0; n < 5; n++) if (a[n] > 0) v[n] = a[n] * Math.max(0.05, hOld2[n] - 0.18);
    const [A1, V1, S1, E1] = [sum(a), sum(v), sum(s), sum(e)];
    itdRemap(a, v, s, e, hOld2);
    near(sum(a), A1, 1e-14, 'melt remap A');
    near(sum(v), V1, 1e-14, 'melt remap V');
    near(sum(s), S1, 1e-14, 'melt remap S');
    near(sum(e), E1, 1e-9, 'melt remap E');
    for (let n = 0; n < 5; n++) if (a[n] > 0) {
      const hn = v[n] / a[n];
      assert.ok(hn >= ICE_ITD_BOUNDS[n] && hn < ICE_ITD_BOUNDS[n + 1], `melt bin ${n} h=${hn}`);
    }

    const aOob = Float64Array.from([0.4, 0.3, 0, 0, 0.2]);
    const vOob = Float64Array.from([0.4 * 2.0, 0.3 * 0.2, 0, 0, 0.2 * 1.0]);
    const sOob = Float64Array.from([4, 3, 0, 0, 2]);
    const eOob = Float64Array.from([-1e6, -2e6, 0, 0, -5e5]);
    const [Ao, Vo, So, Eo] = [sum(aOob), sum(vOob), sum(sOob), sum(eOob)];
    itdRemap(aOob, vOob, sOob, eOob, null);
    near(sum(aOob), Ao, 1e-14, 'oob sweep A');
    near(sum(vOob), Vo, 1e-14, 'oob sweep V');
    near(sum(sOob), So, 1e-14, 'oob sweep S');
    near(sum(eOob), Eo, 1e-9, 'oob sweep E');
    for (let n = 0; n < 5; n++) if (aOob[n] > 0) {
      const hn = vOob[n] / aOob[n];
      assert.ok(hn >= ICE_ITD_BOUNDS[n] && hn < ICE_ITD_BOUNDS[n + 1], `oob bin ${n} h=${hn}`);
    }
  });

  test('5-category ITD: load fallback, growth signature, no Hibler on Cat 1-4, Cat 0 melt-out, deposit, and exact energy conservation', () => {
    const sea5 = createSeaIce(mesh, { categories: 5, iceExchange: 'turbulent' });
    const sea1 = createSeaIce(mesh, { categories: 1, iceExchange: 'turbulent' });
    const ice5 = new Float64Array(C), T5 = new Float64Array(C).fill(260);
    const ice1 = new Float64Array(C), T1 = new Float64Array(C).fill(260);

    ice5[0] = 1.8; sea5.snow[0] = 15;
    sea5.load(ice5, Float64Array.from({ length: C }, (_, i) => (i === 0 ? 0.9 : 0)), null, { surfaceT: T5 });
    assert.equal(sea5.catArea[2 * C + 0], 0.9, '1.8 m placed in Cat 2 [1.39, 2.47)');
    assert.equal(sea5.catArea[0], 0);
    checkAggregateInvariant(sea5, ice5, T5, 0);

    const fCat = [0.25, 0.25, 0.25, 0.15, 0.10];
    const hCat = [0.25, 1.0, 1.8, 3.2, 5.5];
    let Vinit = 0;
    for (let n = 0; n < 5; n++) {
      sea5.catArea[n * C + 1] = fCat[n];
      sea5.catVol[n * C + 1] = fCat[n] * hCat[n];
      sea5.catSnow[n * C + 1] = 0;
      sea5.catSkin[n * C + 1] = 260;
      Vinit += fCat[n] * hCat[n];
    }
    ice5[1] = Vinit; sea5.concentration[1] = 1; T5[1] = 260;
    ice1[1] = Vinit; sea1.concentration[1] = 1; T1[1] = 260;
    const flux = new Float64Array(C);
    flux[1] = -80;
    for (let s = 0; s < 200; s++) {
      sea5.update(T5, ice5, flux, 1, DT);
      sea1.update(T1, ice1, flux, 1, DT);
    }
    assert.ok(ice5[1] * sea5.concentration[1] > ice1[1] * sea1.concentration[1], `5-cat ITD grows more volume than 1-cat of equal mean thickness (${ice5[1]} vs ${ice1[1]})`);
    checkAggregateInvariant(sea5, ice5, T5, 1);

    const seaMelt = createSeaIce(mesh, { categories: 5, iceExchange: 'instant' });
    const iceM = new Float64Array(C), Tm = new Float64Array(C).fill(MELTING_POINT);
    iceM[2] = 2.0; seaMelt.load(iceM, Float64Array.from({ length: C }, (_, i) => (i === 2 ? 0.8 : 0)), null, { surfaceT: Tm });
    const fluxM = new Float64Array(C); fluxM[2] = 150;
    for (let s = 0; s < 20; s++) seaMelt.update(Tm, iceM, fluxM, 2, DT);
    near(seaMelt.concentration[2], 0.8, 1e-12, 'Cat 2 vertical melt loses ZERO area (no Hibler on Cat 1-4)');
    assert.ok(iceM[2] < 2.0, 'Cat 2 thinned vertically');

    iceM[3] = 0.2; Tm[3] = MELTING_POINT;
    seaMelt.catArea[0 * C + 3] = 0.8; seaMelt.catVol[0 * C + 3] = 0.16; seaMelt.catSkin[0 * C + 3] = MELTING_POINT;
    seaMelt.concentration[3] = 0.8;
    fluxM[3] = 150;
    seaMelt.update(Tm, iceM, fluxM, 3, DT);
    assert.ok(seaMelt.concentration[3] < 0.8, `Cat 0 vertical melt loses area via Lipscomb linear PDF: ${seaMelt.concentration[3]}`);
    checkAggregateInvariant(seaMelt, iceM, Tm, 3);

    const seaCons = createSeaIce(mesh, { categories: 5, meltPonds: true, iceExchange: 'turbulent' });
    const iceC = new Float64Array(C), Tc = new Float64Array(C).fill(262);
    for (let n = 0; n < 5; n++) {
      seaCons.catArea[n * C + 4] = 0.16;
      seaCons.catVol[n * C + 4] = 0.16 * hCat[n];
      seaCons.catSnow[n * C + 4] = 0.16 * 12;
      seaCons.catSkin[n * C + 4] = 260 + n * 1.5;
    }
    seaCons.concentration[4] = 0.8;
    let Vc0 = 0, Ec0 = 0;
    for (let n = 0; n < 5; n++) { Vc0 += seaCons.catVol[n * C + 4]; Ec0 += seaCons.catArea[n * C + 4] * seaCons.skinHeatCapacity * (seaCons.catSkin[n * C + 4] - FREEZING_POINT); }
    iceC[4] = Vc0 / 0.8; seaCons.snow[4] = 12; Tc[4] = FREEZING_POINT + Ec0 / (0.8 * seaCons.skinHeatCapacity);
    seaCons.conductance[4] = 400;
    seaCons.holdWater(4, FREEZING_POINT + 0.4);
    const totalEnergy = () => seaCons.energy(Tc[4], iceC[4], seaCons.snow[4], seaCons.cover(4, iceC[4])) + seaCons.waterHeat[4];
    const Etot0 = totalEnergy();
    const fluxC = new Float64Array(C);
    let netFlux = 0;
    for (let s = 0; s < 160; s++) {
      fluxC[4] = s < 80 ? 120 : -110;
      seaCons.update(Tc, iceC, fluxC, 4, DT, 15, 180, 0.4);
      netFlux += fluxC[4] * DT;
      checkAggregateInvariant(seaCons, iceC, Tc, 4, 1e-9);
    }
    near(totalEnergy() - Etot0, netFlux, 1e-6 * Math.abs(netFlux), '5-cat + meltPonds + turbulent exact energy conservation');

    const beforeV = iceC[4] * seaCons.concentration[4], beforeS = seaCons.snow[4] * seaCons.concentration[4];
    const deposited = seaCons.deposit(4, 10, 265, iceC, Tc);
    assert.equal(deposited, true);
    checkAggregateInvariant(seaCons, iceC, Tc, 4, 1e-9);
    near(seaCons.snow[4] * seaCons.concentration[4] - beforeS, seaCons.concentration[4] * 10, 1e-12, 'deposit snow per unit ice area');
    near(iceC[4] * seaCons.concentration[4] - beforeV, (1 - seaCons.concentration[4]) * 10 / 917, 1e-12, 'deposit lead snow freezes proportionally');
  });

  test('Lipscomb (2007) ridging closes A > 1 -> 1.0, conserves V and E, splits snow 0.5, and drift conserves ponds and categories', () => {
    const a = Float64Array.from([0.3, 0.4, 0.3, 0.2, 0.1]);
    const h = Float64Array.from([0.2, 1.0, 1.8, 3.2, 5.5]);
    const v = Float64Array.from(a, (an, n) => an * h[n]);
    const s = Float64Array.from(a, (an) => an * 20);
    const e = Float64Array.from(a, (an, n) => an * 2e5 * (-4 - n));
    const sum = (arr) => arr.reduce((x, y) => x + y, 0);
    const [V0, S0, E0] = [sum(v), sum(s), sum(e)];
    const a0Before = a[0], a4Before = a[4];
    const sDrop = ridgeCategories(a, v, s, e, 1);
    near(sum(a), 1, 1e-11, 'ridging closes total area to 1.0');
    near(sum(v), V0, 1e-13, 'ridging conserves volume');
    near(sum(e), E0, 1e-9, 'ridging conserves skin enthalpy');
    near(sum(s) + sDrop, S0, 1e-13, 'ridging conserves total snow + dropped snow');
    assert.ok(sDrop > 0, 'ridging drops half of ridged snow');
    assert.ok(a[0] < a0Before, 'thinnest category participates preferentially');
    assert.ok(a[4] >= a4Before, 'thickest category gains ridged ice');
    for (let n = 0; n < 5; n++) if (a[n] > 0) {
      const hn = v[n] / a[n];
      assert.ok(hn >= ICE_ITD_BOUNDS[n] && hn < ICE_ITD_BOUNDS[n + 1], `ridged bin ${n} h=${hn}`);
    }

    const ocean = createOcean(mesh, { iceDrift: { rheology: 'frozen' }, iceExchange: 'turbulent' });
    const sea = createSeaIce(mesh, { categories: 5, meltPonds: true, heatCapacity: ocean.capacity, oceanCells: ocean.cellOcean, iceExchange: 'turbulent' });
    ocean.useSeaIce(sea.concentration, sea);
    const ice = new Float64Array(C), surfaceT = new Float64Array(C).fill(FREEZING_POINT);
    for (let i = 0; i < C; i++) {
      if (mesh.latCell[i] > 60 * Math.PI / 180) {
        sea.catArea[0 * C + i] = 0.45; sea.catVol[0 * C + i] = 0.45 * 0.25; sea.catSnow[0 * C + i] = 0.45 * 10; sea.catSkin[0 * C + i] = 266;
        sea.catArea[1 * C + i] = 0.50; sea.catVol[1 * C + i] = 0.50 * 1.0; sea.catSnow[1 * C + i] = 0.50 * 15; sea.catSkin[1 * C + i] = 262;
        sea.concentration[i] = 0.95;
        ice[i] = (sea.catVol[0 * C + i] + sea.catVol[1 * C + i]) / 0.95;
        sea.snow[i] = (sea.catSnow[0 * C + i] + sea.catSnow[1 * C + i]) / 0.95;
        surfaceT[i] = (0.45 * 266 + 0.50 * 262) / 0.95;
        sea.pondVol[i] = 0.05; sea.pondLid[i] = 0.01;
        sea.holdWater(i, FREEZING_POINT + 0.2);
      }
    }
    ocean.initialize(surfaceT, ice);
    const drift = ocean.iceDrift;
    for (let eIdx = 0; eIdx < mesh.nEdges; eIdx++) {
      const ca = mesh.cellsOnEdge[2 * eIdx], cb = mesh.cellsOnEdge[2 * eIdx + 1];
      drift.velocity[eIdx] = 0.8 * Math.sign(mesh.latCell[cb] - mesh.latCell[ca]);
    }
    const globals = () => {
      let vol = 0, pv = 0, pl = 0, en = 0;
      for (let i = 0; i < C; i++) {
        const w = mesh.areaCell[i], A = sea.cover(i, ice[i]);
        vol += w * A * ice[i];
        pv += w * A * sea.pondVol[i];
        pl += w * A * sea.pondLid[i];
        en += w * (sea.energy(surfaceT[i], ice[i], sea.snow[i], A) + sea.waterHeat[i]);
      }
      return { vol, pv, pl, en };
    };
    const g0 = globals();
    for (let step = 0; step < 5; step++) drift.transport({ surfaceT, ice, concentration: sea.concentration, dt: 43200 });
    const g1 = globals();
    assert.ok(drift.count.closures > 0, `convergence triggered ridging closures (${drift.count.closures})`);
    near(g1.vol, g0.vol, 1e-10 * g0.vol, 'global ice volume conserved across 5-cat drift + ridging');
    near(g1.pv, g0.pv, 1e-10 * g0.pv, 'global pond volume conserved across drift');
    near(g1.pl, g0.pl, 1e-10 * g0.pl, 'global pond lid conserved across drift');
    near(g1.en, g0.en, 1e-9 * Math.abs(g0.en), 'global ice+snow+waterHeat energy conserved across ridging snow drop');
    for (let i = 0; i < C; i++) if (ice[i] > 0) {
      assert.ok(sea.concentration[i] <= 1 + 1e-12, `cell ${i} concentration <= 1`);
      checkAggregateInvariant(sea, ice, surfaceT, i, 1e-9);
    }

    const oceanInst = createOcean(mesh, { iceDrift: { rheology: 'frozen' }, iceExchange: 'instant' });
    const seaInst = createSeaIce(mesh, { categories: 5, heatCapacity: oceanInst.capacity, oceanCells: oceanInst.cellOcean, iceExchange: 'instant' });
    oceanInst.useSeaIce(seaInst.concentration, seaInst);
    const iceI = new Float64Array(C), surfI = new Float64Array(C).fill(FREEZING_POINT);
    for (let i = 0; i < C; i++) {
      if (mesh.latCell[i] > 60 * Math.PI / 180) {
        seaInst.catArea[0 * C + i] = 0.45; seaInst.catVol[0 * C + i] = 0.45 * 0.25; seaInst.catSnow[0 * C + i] = 0.45 * 10; seaInst.catSkin[0 * C + i] = 266;
        seaInst.catArea[1 * C + i] = 0.50; seaInst.catVol[1 * C + i] = 0.50 * 1.0; seaInst.catSnow[1 * C + i] = 0.50 * 15; seaInst.catSkin[1 * C + i] = 262;
        seaInst.concentration[i] = 0.95;
        iceI[i] = (seaInst.catVol[0 * C + i] + seaInst.catVol[1 * C + i]) / 0.95;
        seaInst.snow[i] = (seaInst.catSnow[0 * C + i] + seaInst.catSnow[1 * C + i]) / 0.95;
        surfI[i] = (0.45 * 266 + 0.50 * 262) / 0.95;
      }
    }
    oceanInst.initialize(surfI, iceI);
    const driftI = oceanInst.iceDrift;
    for (let eIdx = 0; eIdx < mesh.nEdges; eIdx++) {
      const ca = mesh.cellsOnEdge[2 * eIdx], cb = mesh.cellsOnEdge[2 * eIdx + 1];
      driftI.velocity[eIdx] = 0.8 * Math.sign(mesh.latCell[cb] - mesh.latCell[ca]);
    }
    const instDt = 43200;
    let eI0 = 0;
    for (let i = 0; i < C; i++) eI0 += mesh.areaCell[i] * seaInst.energy(surfI[i], iceI[i], seaInst.snow[i], seaInst.cover(i, iceI[i]));
    driftI.transport({ surfaceT: surfI, ice: iceI, concentration: seaInst.concentration, dt: instDt });
    assert.ok(driftI.count.closures > 0, 'instant ridging closures');
    let eI1 = 0, fluxTerm = 0;
    for (let i = 0; i < C; i++) {
      eI1 += mesh.areaCell[i] * seaInst.energy(surfI[i], iceI[i], seaInst.snow[i], seaInst.cover(i, iceI[i]));
      fluxTerm += mesh.areaCell[i] * seaInst.oceanFlux[i] * instDt;
    }
    assert.ok(fluxTerm < 0, 'dropped snow enthalpy cools oceanFlux under instant exchange');
    near(eI1 + fluxTerm, eI0, 1e-9 * Math.abs(eI0), 'instant exchange ridging energy conserved via oceanFlux');
  });

  test('CPU state restart roundtrip bit-for-bit with meltPonds and categories: 5', async () => {
    const opts = { ocean: { iceExchange: 'turbulent' }, ice: { meltPonds: true, categories: 5 } };
    const m1 = createModel(new Grid(N), opts);
    initializeState(m1, {}).forEach((v, a) => m1.state[a].set(v));
    m1.ocean.initialize(m1.state[3], m1.state[6]);
    for (let s = 0; s < 4; s++) m1.step(DT);
    const bytes = encodeState({
      N, K: m1.core.K, day: m1.time / 86400, time: m1.time,
      pi: m1.state[0], theta: m1.state[1], u: m1.state[2], surfaceT: m1.state[3], q: m1.state[4], qc: m1.state[5], ice: m1.state[6],
      concentration: m1.seaIce.concentration,
      pondVol: m1.seaIce.pondVol, pondLid: m1.seaIce.pondLid,
      catArea: m1.seaIce.catArea, catVol: m1.seaIce.catVol, catSnow: m1.seaIce.catSnow, catSkin: m1.seaIce.catSkin,
    }, { f64: ['pi', 'theta', 'u', 'surfaceT', 'q', 'qc', 'ice', 'concentration', 'pondVol', 'pondLid', 'catArea', 'catVol', 'catSnow', 'catSkin'] });
    const dec = await decodeState(bytes);
    const m2 = createModel(new Grid(N), opts);
    ['pi', 'theta', 'u', 'surfaceT', 'q', 'qc', 'ice'].forEach((k, a) => m2.state[a].set(dec[k]));
    m2.seaIce.load(m2.state[6], dec.concentration, null, dec);
    assert.deepEqual(Array.from(m2.seaIce.pondVol), Array.from(m1.seaIce.pondVol));
    assert.deepEqual(Array.from(m2.seaIce.pondLid), Array.from(m1.seaIce.pondLid));
    assert.deepEqual(Array.from(m2.seaIce.catArea), Array.from(m1.seaIce.catArea));
    assert.deepEqual(Array.from(m2.seaIce.catVol), Array.from(m1.seaIce.catVol));
    assert.deepEqual(Array.from(m2.seaIce.catSnow), Array.from(m1.seaIce.catSnow));
    assert.deepEqual(Array.from(m2.seaIce.catSkin), Array.from(m1.seaIce.catSkin));
  });
});

describe('GPU: sea-ice ITD and melt ponds parity and restart', { skip: (!gpuAvailable || skipGpu) && (skipGpu ? 'SKIP_GPU=1' : 'webgpu not installed') }, () => {
  test('forcing.gpu.js refuses categories > 1', async () => {
    const model = await createGpuModel(new Grid(N), { ice: { categories: 5, leadPenetration: false } });
    try {
      assert.throws(() => createForcedOcean(model), /categories/);
    } finally { model.destroy(); }
  });

  for (const [label, iceOpts] of [
    ['meltPonds: true', { meltPonds: true }],
    ['categories: 5', { categories: 5 }],
    ['meltPonds: true + categories: 5', { meltPonds: true, categories: 5 }],
  ]) {
    test(`CPU/GPU coupled parity for ${label}`, async () => {
      const options = { ocean: { iceExchange: 'turbulent' }, ice: iceOpts };
      const cpu = createModel(new Grid(N), options);
      const gpu = await createGpuModel(new Grid(N), options);
      try {
        const init = initializeState(cpu, {});
        for (const a of init) for (let k = 0; k < a.length; k++) a[k] = Math.fround(a[k]);
        const seed = (m) => {
          init.forEach((v, a) => m.state[a].set(v));
          m.seaIce.load(m.state[6], null, null, { surfaceT: m.state[3], snow: m.seaIce.snow });
          if (iceOpts.categories === 5) {
            for (let i = 0; i < C; i++) if (m.state[6][i] > 0) {
              const h0 = m.state[6][i];
              m.seaIce.catArea[0 * C + i] = 0.25; m.seaIce.catVol[0 * C + i] = 0.25 * 0.35; m.seaIce.catSnow[0 * C + i] = 0.25 * 4; m.seaIce.catSkin[0 * C + i] = Math.fround(268);
              m.seaIce.catArea[1 * C + i] = 0.35; m.seaIce.catVol[1 * C + i] = 0.35 * 1.0; m.seaIce.catSnow[1 * C + i] = 0.35 * 8; m.seaIce.catSkin[1 * C + i] = Math.fround(264);
              m.seaIce.catArea[2 * C + i] = 0.25; m.seaIce.catVol[2 * C + i] = 0.25 * Math.max(1.5, h0); m.seaIce.catSnow[2 * C + i] = 0.25 * 12; m.seaIce.catSkin[2 * C + i] = Math.fround(260);
              m.seaIce.catArea[3 * C + i] = 0; m.seaIce.catVol[3 * C + i] = 0; m.seaIce.catSnow[3 * C + i] = 0; m.seaIce.catSkin[3 * C + i] = Math.fround(FREEZING_POINT);
              m.seaIce.catArea[4 * C + i] = 0; m.seaIce.catVol[4 * C + i] = 0; m.seaIce.catSnow[4 * C + i] = 0; m.seaIce.catSkin[4 * C + i] = Math.fround(FREEZING_POINT);
              const A = 0.85;
              const V = m.seaIce.catVol[0 * C + i] + m.seaIce.catVol[1 * C + i] + m.seaIce.catVol[2 * C + i];
              const S = m.seaIce.catSnow[0 * C + i] + m.seaIce.catSnow[1 * C + i] + m.seaIce.catSnow[2 * C + i];
              const E = 0.25 * 268 + 0.35 * 264 + 0.25 * 260;
              m.seaIce.concentration[i] = A;
              m.state[6][i] = V / A;
              m.seaIce.snow[i] = S / A;
              m.state[3][i] = E / A;
            }
          }
          if (iceOpts.meltPonds) {
            for (let i = 0; i < C; i++) if (m.state[6][i] > 0) { m.seaIce.pondVol[i] = Math.fround(0.06); m.seaIce.pondLid[i] = Math.fround(0.01); }
          }
          m.time = 90 * 86400;
        };
        seed(cpu); seed(gpu);
        cpu.ocean.initialize(cpu.state[3], cpu.state[6]);
        gpu.load();
        for (let s = 0; s < 6; s++) { cpu.step(DT); await gpu.step(DT); }
        await gpu.sync();
        let maxIce = 0, maxConc = 0, maxT = 0, maxPv = 0, maxPl = 0, maxCatA = 0, maxCatV = 0;
        for (let i = 0; i < C; i++) {
          assert.ok(Number.isFinite(gpu.state[6][i]) && Number.isFinite(gpu.state[3][i]), `finite cell ${i}`);
          maxIce = Math.max(maxIce, Math.abs(cpu.state[6][i] - gpu.state[6][i]));
          maxConc = Math.max(maxConc, Math.abs(cpu.seaIce.concentration[i] - gpu.seaIce.concentration[i]));
          maxT = Math.max(maxT, Math.abs(cpu.state[3][i] - gpu.state[3][i]));
          if (iceOpts.meltPonds) {
            maxPv = Math.max(maxPv, Math.abs(cpu.seaIce.pondVol[i] - gpu.seaIce.pondVol[i]));
            maxPl = Math.max(maxPl, Math.abs(cpu.seaIce.pondLid[i] - gpu.seaIce.pondLid[i]));
          }
          if (iceOpts.categories === 5) {
            for (let n = 0; n < 5; n++) {
              maxCatA = Math.max(maxCatA, Math.abs(cpu.seaIce.catArea[n * C + i] - gpu.seaIce.catArea[n * C + i]));
              maxCatV = Math.max(maxCatV, Math.abs(cpu.seaIce.catVol[n * C + i] - gpu.seaIce.catVol[n * C + i]));
            }
          }
        }
        assert.ok(maxIce < 2e-2, `${label}: ice diff ${maxIce}`);
        assert.ok(maxConc < 2e-2, `${label}: conc diff ${maxConc}`);
        assert.ok(maxT < 0.2, `${label}: T diff ${maxT}`);
        if (iceOpts.meltPonds) {
          assert.ok(maxPv < 5e-3, `${label}: pondVol diff ${maxPv}`);
          assert.ok(maxPl < 5e-3, `${label}: pondLid diff ${maxPl}`);
        }
        if (iceOpts.categories === 5) {
          assert.ok(maxCatA < 2e-2, `${label}: catArea diff ${maxCatA}`);
          assert.ok(maxCatV < 2e-2, `${label}: catVol diff ${maxCatV}`);
        }
      } finally { gpu.destroy(); }
    });
  }

  test('GPU restart roundtrip bit-for-bit with meltPonds: true and categories: 5', async () => {
    const options = { ocean: { iceExchange: 'turbulent', everySteps: 4 }, ice: { meltPonds: true, categories: 5 } };
    const hostFields = (m) => Object.entries({
      ...Object.fromEntries(m.state.map((values, a) => [`state${a}`, values])),
      concentration: m.seaIce.concentration, pondVol: m.seaIce.pondVol, pondLid: m.seaIce.pondLid,
      catArea: m.seaIce.catArea, catVol: m.seaIce.catVol, catSnow: m.seaIce.catSnow, catSkin: m.seaIce.catSkin,
      windSpeed: m.surface.windSpeed, seaFlow: m.seaFlow,
      ...Object.fromEntries(['mlmSubsidence', 'mlmHeight', 'mlmGate', 'meanAbsorbedSolar', 'meanOutgoingLongwave', 'meanPlanetaryAlbedo', 'meanShortwaveCloudEffect', 'meanLongwaveCloudEffect', 'evaporation'].map((name) => [name, m.radiation[name]])),
      ...Object.fromEntries(['convectiveRain', 'largeScaleRain', 'cumulusCover', 'cumulusWater', 'subcloudVirtual'].map((name) => [name, m.moist[name]])),
      ...Object.fromEntries(['depth', 'mixingTop', 'regime', 'buoyancyFlux'].map((name) => [`boundary.${name}`, m.boundaryLayer[name]])),
      ...(m.exchange ? { exchangeWind: m.exchange.wind, ...(m.exchange.fixed ? {} : { exchangeHeat: m.exchange.heat }) } : {}),
      ...(m.skin ? { warmLayer: m.skin.warm, coolSkin: m.skin.cool } : {}),
      ...(m.moist.cloudIceShare ? { cloudIceShare: m.moist.cloudIceShare } : {}),
      ...(m.aerosol?.prognostic ? { dust: m.aerosol.dust, salt: m.aerosol.salt, bio: m.aerosol.bio, smoke: m.aerosol.smoke, aerosolFields: m.aerosol.fields } : {}),
    }).filter(([, values]) => values);
    const start = async () => {
      const m = await createGpuModel(new Grid(N), options);
      initializeState(m, {}).forEach((v, a) => m.state[a].set(v));
      m.seaIce.load(m.state[6], null, null, { surfaceT: m.state[3], snow: m.seaIce.snow });
      m.load();
      return m;
    };
    const whole = await start();
    const first = await start();
    let resumed = null;
    try {
      const gcd = (a, b) => (b ? gcd(b, a % b) : a);
      const { radiationEvery, dragEvery, oceanEvery } = whole.cadence;
      const every = [radiationEvery, dragEvery, oceanEvery].reduce((a, b) => (a * b) / gcd(a, b));
      const n = every * Math.ceil(4 / every);
      for (let s = 0; s < 2 * n; s++) await whole.step(DT);
      await whole.sync();
      for (let s = 0; s < n; s++) await first.step(DT);
      await first.sync();
      const [snowSaved, snowAlbSaved] = await readRanges(first.gpu.device, first.gpu.buffers.PH, [
        { offset: first.gpu.layout.PH.SNOW, length: C },
        { offset: first.gpu.layout.PH.SNOWALB, length: C },
      ]);
      const savedHost = Object.fromEntries(hostFields(first).map(([name, values]) => [name, Float64Array.from(values)]));
      const oceanSaved = await first.ocean.serialize({ restart: true });
      const freshSaved = await first.readFreshwater();
      resumed = await createGpuModel(new Grid(N), options);
      for (const [name, values] of hostFields(resumed)) values.set(savedHost[name]);
      resumed.seaIce.snow.set(snowSaved);
      resumed.seaIce.snowAlbedo.set(snowAlbSaved);
      resumed.time = first.time;
      resumed.load({ ocean: false });
      resumed.ocean.load(oceanSaved, resumed.state[3], resumed.state[6]);
      resumed.writeFreshwater(freshSaved);
      for (let s = 0; s < n; s++) await resumed.step(DT);
      await resumed.sync();
      assert.deepEqual(Array.from(resumed.state[6]), Array.from(whole.state[6]));
      assert.deepEqual(Array.from(resumed.seaIce.pondVol), Array.from(whole.seaIce.pondVol));
      assert.deepEqual(Array.from(resumed.seaIce.pondLid), Array.from(whole.seaIce.pondLid));
      assert.deepEqual(Array.from(resumed.seaIce.catArea), Array.from(whole.seaIce.catArea));
      assert.deepEqual(Array.from(resumed.seaIce.catVol), Array.from(whole.seaIce.catVol));
      assert.deepEqual(Array.from(resumed.seaIce.catSnow), Array.from(whole.seaIce.catSnow));
      assert.deepEqual(Array.from(resumed.seaIce.catSkin), Array.from(whole.seaIce.catSkin));
    } finally {
      whole.destroy(); first.destroy(); resumed?.destroy();
    }
  });
});
