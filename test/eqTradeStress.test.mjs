import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { createBoundaryLayer } from '../js/physics/boundaryLayer.module.js';
import { initializeState, equilibriumProfile } from '../js/physics/init.module.js';
import { sigmaInterfaces, R_DRY } from '../js/dynamics/sigmaCore.module.js';
import { longwaveTableFor } from '../js/physics/longwave.module.js';
import { iceExchangeOptions } from '../js/physics/ice.module.js';
import { nearestLayer, STABILITY_SIGMA } from '../js/physics/radiation.module.js';
import { PHYSICS_DEFAULTS } from '../js/gpu/core.gpu.js';
import { physicsConstants, physicsFunctions, PHYSICS_KERNELS, boundaryLayerDiagnosis } from '../js/gpu/physics.gpu.js';
import { encodeState, decodeState } from '../js/stateFile.module.js';
import { startOptions } from '../js/snapshots.module.js';
import { headerOptions, rebuiltOptions } from '../scripts/stateOptions.mjs';
import { unreadOptions } from '../scripts/optionEnvironment.mjs';
import { PREVIOUS_BOUNDARY_LAYER } from './helpers/previousDefaults.mjs';

function gpuPhysicsOptions(extra = {}) {
  const levels = sigmaInterfaces('bl48');
  const K = levels.length - 1;
  const sigmaMid = Float64Array.from({ length: K }, (_, k) => 0.5 * (levels[k] + levels[k + 1]));
  const phys = { ...PHYSICS_DEFAULTS, ...extra, R: R_DRY };
  phys.deckResolved ??= phys.mixedLayerDeck && phys.prognosticHeight ? 'above' : 'added';
  phys.cloudColumns ??= phys.cloudCover === 'pdf' && phys.cloudOverlap === 'exponentialRandom';
  phys.cloudSpread ??= phys.cloudColumns ? 0.75 : 0;
  phys.longwaveTable ??= longwaveTableFor(levels, phys.longwaveLines);
  phys.iceTransfer = iceExchangeOptions(phys.iceExchange);
  let kTop = 0;
  while (kTop < K - 1 && sigmaMid[kTop] <= phys.searchTop) kTop++;
  return { ...phys, kTop, stratusLayer: nearestLayer(sigmaMid, phys.stratusSigma), stabilityLayer: nearestLayer(sigmaMid, STABILITY_SIGMA) };
}

function marineColumn(boundaryLayerOptions, { unstable = true, surfaceWind = 7, cooling = 0 } = {}) {
  const model = createModel(new Grid(16), { ocean: false, boundaryLayer: { diagnoseFirst: false, ...boundaryLayerOptions } });
  const { core, mesh, radiation, state } = model;
  const { K, C, E, g, geopotential, exnerLayer, sigmaMid, R, cp } = core.diagnostics;
  const init = initializeState(model, { profile: equilibriumProfile(model) });
  for (let a = 0; a < init.length; a++) state[a].set(init[a]);
  const [pi, theta, u, surfaceT, q, qc] = state;
  core.diagnose(pi, theta, q, qc);
  for (let i = 0; i < C; i++) {
    const zb = geopotential[(K - 1) * C + i] / g;
    for (let k = 0; k < K; k++) {
      const x = k * C + i, z = geopotential[x] / g - zb;
      theta[x] = unstable
        ? 299.5 - 5e-4 * Math.min(z, 600) + 1.5e-3 * Math.max(0, Math.min(z, 1200) - 600) + 5e-3 * Math.max(0, z - 1200)
        : 299.5 + 4e-3 * z;
      q[x] = 0.015 * Math.exp(-z / 2200);
      qc[x] = cooling > 0 && z > 700 && z < 1400 ? 3e-4 : 0;
    }
    surfaceT[i] = unstable ? 301.5 : 297.0;
  }
  for (let k = 0; k < K; k++) {
    for (let e = 0; e < E; e++) {
      const lon = Math.atan2(mesh.xEdge[3 * e + 1], mesh.xEdge[3 * e]);
      const eastDotN = -Math.sin(lon) * mesh.nEdge[3 * e] + Math.cos(lon) * mesh.nEdge[3 * e + 1];
      u[k * E + e] = -(surfaceWind + (k < K - 1 ? 2 : 0)) * eastDotN;
    }
  }
  core.diagnose(pi, theta, q, qc);
  if (model.exchange) model.exchange.wind.fill(surfaceWind);
  radiation.longwave.fill(0);
  for (let i = 0; i < C; i++) {
    const b = (K - 1) * C + i;
    const rho = pi[i] * sigmaMid[K - 1] / (R * theta[b] * exnerLayer[b]);
    const sh = unstable ? 25 : -20;
    const evap = unstable ? 6e-5 : 0;
    radiation.sensibleHeat[i] = sh;
    radiation.evaporation[i] = evap;
    radiation.surfaceBuoyancy[i] = g / theta[b] * (sh / (rho * cp * exnerLayer[b]) + 0.61 * theta[b] * evap / rho);
    if (cooling > 0) {
      for (let k = 0; k < K; k++) {
        if (qc[k * C + i] > 0) radiation.longwave[k * C + i] = -cooling;
      }
    }
  }
  return model;
}

const sameBits = (a, b) => a.length === b.length && a.every((v, idx) => Object.is(v, b[idx]));

test('momentumPrandtl validates boolean on CPU and GPU helpers and preserves default-off CPU bit-identity and exact WGSL strings', () => {
  const base = createModel(new Grid(16), { ocean: false });
  assert.equal(base.boundaryLayer.momentumPrandtl, false);
  const { mesh, core } = base;
  for (const bad of ['true', 1, 0, null, {}]) {
    assert.throws(() => createBoundaryLayer(mesh, core, { diagnoseFirst: false, momentumPrandtl: bad }), /momentumPrandtl is true or false/);
    assert.throws(() => physicsConstants(gpuPhysicsOptions({ momentumPrandtl: bad })), /momentumPrandtl is true or false/);
    assert.throws(() => boundaryLayerDiagnosis(PHYSICS_KERNELS.pblDiagnose, { momentumPrandtl: bad }), /momentumPrandtl is true or false/);
  }

  for (const turbulence of ['moist', 'dry']) {
    const a = marineColumn({ turbulence });
    const b = marineColumn({ turbulence, momentumPrandtl: false });
    a.boundaryLayer.diagnose(a.state);
    b.boundaryLayer.diagnose(b.state);
    assert.ok(sameBits(a.boundaryLayer.mixing, b.boundaryLayer.mixing), `${turbulence} mixing default bit-identity`);
    assert.ok(sameBits(a.boundaryLayer.scalarMixing, b.boundaryLayer.scalarMixing), `${turbulence} scalarMixing default bit-identity`);
  }

  const stepDefault = createModel(new Grid(16), { ocean: false });
  const stepFalse = createModel(new Grid(16), { ocean: false, boundaryLayer: { momentumPrandtl: false } });
  const init = initializeState(stepDefault, {});
  for (let a = 0; a < init.length; a++) {
    stepDefault.state[a].set(init[a]);
    stepFalse.state[a].set(init[a]);
  }
  for (let s = 0; s < 3; s++) {
    stepDefault.step(900);
    stepFalse.step(900);
  }
  for (let a = 0; a < stepDefault.state.length; a++) {
    assert.ok(sameBits(stepDefault.state[a], stepFalse.state[a]), `state[${a}] default bit-identity`);
  }

  const physOff = gpuPhysicsOptions();
  const physFalse = gpuPhysicsOptions({ momentumPrandtl: false });
  const physTrue = gpuPhysicsOptions({ momentumPrandtl: true });
  assert.equal(physicsConstants(physFalse), physicsConstants(physOff));
  assert.equal(physicsConstants(physTrue), physicsConstants(physOff));
  assert.equal(physicsFunctions(physFalse), physicsFunctions(physOff));
  assert.equal(physicsFunctions(physTrue), physicsFunctions(physOff));
  assert.ok(!physicsConstants(physOff).includes('BL_MPRANDTL'));

  const rawPbl = PHYSICS_KERNELS.pblDiagnose;
  assert.equal(boundaryLayerDiagnosis(rawPbl, {}), boundaryLayerDiagnosis(rawPbl, { momentumPrandtl: false }));
  assert.equal(boundaryLayerDiagnosis(rawPbl, PREVIOUS_BOUNDARY_LAYER), rawPbl);
  assert.equal(boundaryLayerDiagnosis(rawPbl, { ...PREVIOUS_BOUNDARY_LAYER, momentumPrandtl: false }), rawPbl);

  for (const opts of [{ momentumPrandtl: true }, { ...PREVIOUS_BOUNDARY_LAYER, momentumPrandtl: true }]) {
    const wgsl = boundaryLayerDiagnosis(rawPbl, opts);
    assert.ok(wgsl.includes('fn blNeutralPrandtl('));
    assert.ok(wgsl.includes('mScale = blNeutralPrandtl('));
    assert.ok(wgsl.includes('1.0 / prandtl - mScale'));
  }
});

test('unstable tropical marine column: momentumPrandtl true reduces mixing by Pr0/Pr while keeping scalarMixing identical within 1e-12', () => {
  for (const turbulence of ['moist', 'dry']) {
    const off = marineColumn({ turbulence, momentumPrandtl: false });
    const on = marineColumn({ turbulence, momentumPrandtl: true });
    assert.equal(on.boundaryLayer.momentumPrandtl, true);
    off.boundaryLayer.diagnose(off.state);
    on.boundaryLayer.diagnose(on.state);

    const { K, C, g, cp, geopotential, exnerLayer, exnerLower } = off.core.diagnostics;
    const thetaV = off.core.arrays.thetaV;
    let checked = 0;
    for (let i = 0; i < C; i++) {
      const b0 = off.boundaryLayer.buoyancyFlux[i];
      const ustar = off.boundaryLayer.friction[i];
      const base = (K - 1) * C + i;
      const zb = geopotential[base] / g;
      const h = off.boundaryLayer.depth[i] - zb;
      const lift = cp * thetaV[base] * (exnerLower[base] - exnerLayer[base]) / g;
      const hp = h + lift;
      assert.ok(b0 > 0 && h > 200, `expected unstable marine column, got b0=${b0}, h=${h}`);

      const mixed = Math.cbrt(ustar ** 3 + 0.6 * b0 * hp);
      const pr0 = Math.pow(1 + 1.5 * 0.4 * b0 * hp / ustar ** 3, -1 / 6);
      const pr = pr0 + 7.2 * 0.4 * 0.1 * Math.cbrt(b0 * hp) / mixed;
      const expectedScale = pr0 / pr;
      assert.ok(expectedScale > 0.3 && expectedScale < 0.9, `expected momentum scaling in (0.3, 0.9), got ${expectedScale}`);
      if (Math.abs(off.mesh.latCell[i]) < 0.35) {
        assert.ok(expectedScale > 0.55 && expectedScale < 0.75, `expected ~30-35% tropical trade reduction, got ${expectedScale}`);
      }

      for (let k = off.boundaryLayer.kTop; k < K - 1; k++) {
        const idx = k * C + i;
        const z = 0.5 * (geopotential[idx] + geopotential[idx + C]) / g - zb;
        const mOff = off.boundaryLayer.mixing[idx];
        const mOn = on.boundaryLayer.mixing[idx];
        const sOff = off.boundaryLayer.scalarMixing[idx];
        const sOn = on.boundaryLayer.scalarMixing[idx];

        assert.ok(Math.abs(sOn - sOff) <= 1e-12 * Math.max(1, Math.abs(sOff)), `${turbulence} cell ${i} k=${k} scalarMixing diff ${Math.abs(sOn - sOff)}`);
        if (z < h && mOff > 0) {
          const ratio = mOn / mOff;
          assert.ok(Math.abs(ratio - expectedScale) < 1e-12, `${turbulence} cell ${i} k=${k} ratio=${ratio} expected=${expectedScale}`);
          checked++;
        } else {
          assert.equal(mOn, mOff, `${turbulence} cell ${i} k=${k} entrainment/above-h mixing unchanged`);
        }
      }
    }
    assert.ok(checked > C, `expected multiple mixed interfaces checked for ${turbulence}, got ${checked}`);
  }

  const offCloud = marineColumn({ turbulence: 'moist', momentumPrandtl: false }, { cooling: 40 });
  const onCloud = marineColumn({ turbulence: 'moist', momentumPrandtl: true }, { cooling: 40 });
  offCloud.boundaryLayer.diagnose(offCloud.state);
  onCloud.boundaryLayer.diagnose(onCloud.state);
  const { K, C } = offCloud.core.diagnostics;
  let activeCloud = 0;
  for (let i = 0; i < C; i++) {
    if (offCloud.boundaryLayer.radiativeVelocity[i] > 0) activeCloud++;
    for (let k = offCloud.boundaryLayer.kTop; k < K - 1; k++) {
      const idx = k * C + i;
      const sOff = offCloud.boundaryLayer.scalarMixing[idx];
      const sOn = onCloud.boundaryLayer.scalarMixing[idx];
      assert.ok(Math.abs(sOn - sOff) <= 1e-12 * Math.max(1, Math.abs(sOff)));
      assert.ok(onCloud.boundaryLayer.mixing[idx] <= offCloud.boundaryLayer.mixing[idx] + 1e-12);
    }
  }
  assert.ok(activeCloud > 0, 'expected active radiative cloud-top mixing');
});

test('stable/neutral columns and capped velocityScale leave mixing and scalarMixing bit-identical with momentumPrandtl true', () => {
  for (const turbulence of ['moist', 'dry']) {
    const off = marineColumn({ turbulence, momentumPrandtl: false }, { unstable: false });
    const on = marineColumn({ turbulence, momentumPrandtl: true }, { unstable: false });
    off.boundaryLayer.diagnose(off.state);
    on.boundaryLayer.diagnose(on.state);
    for (let i = 0; i < off.mesh.nCells; i++) assert.ok(off.boundaryLayer.buoyancyFlux[i] <= 0);
    assert.ok(sameBits(off.boundaryLayer.mixing, on.boundaryLayer.mixing), `${turbulence} stable mixing bit-identical`);
    assert.ok(sameBits(off.boundaryLayer.scalarMixing, on.boundaryLayer.scalarMixing), `${turbulence} stable scalarMixing bit-identical`);
  }

  for (const turbulence of ['moist', 'dry']) {
    const off = marineColumn({ turbulence, velocityScale: 'capped', momentumPrandtl: false }, { unstable: true });
    const on = marineColumn({ turbulence, velocityScale: 'capped', momentumPrandtl: true }, { unstable: true });
    off.boundaryLayer.diagnose(off.state);
    on.boundaryLayer.diagnose(on.state);
    assert.ok(sameBits(off.boundaryLayer.mixing, on.boundaryLayer.mixing), `${turbulence} capped mixing bit-identical`);
  }
});

test('BOUNDARY_LAYER momentumPrandtl and richardsonCritical flow through spinup optionEnvironment, headerOptions, stateFile, and snapshots restore', async () => {
  const spinupUrl = new URL('../scripts/spinup.mjs', import.meta.url);
  assert.deepEqual(unreadOptions(spinupUrl, { BOUNDARY_LAYER: '{"momentumPrandtl":true,"richardsonCritical":0.25}' }), []);

  const blOpts = { momentumPrandtl: true, richardsonCritical: 0.25 };
  const records = headerOptions({ boundaryLayer: blOpts });
  assert.equal(records.options.boundaryLayer.momentumPrandtl, true);
  assert.equal(records.options.boundaryLayer.richardsonCritical, 0.25);
  assert.equal(records.given.boundaryLayer.momentumPrandtl, true);
  assert.equal(records.given.boundaryLayer.richardsonCritical, 0.25);

  const model = createModel(new Grid(16), { ocean: false, physics: false });
  const [pi, theta] = initializeState(model, {});
  const decoded = await decodeState(encodeState({ N: 16, K: model.core.K, day: 0, time: 0, terrain: false, ...records, pi, theta }));
  assert.deepEqual(decoded.options.boundaryLayer, records.options.boundaryLayer);
  assert.deepEqual(decoded.given.boundaryLayer, records.given.boundaryLayer);

  const restored = startOptions(decoded.options, {});
  assert.equal(restored.boundaryLayer.momentumPrandtl, true);
  assert.equal(restored.boundaryLayer.richardsonCritical, 0.25);

  const rebuilt = rebuiltOptions(decoded);
  assert.equal(rebuilt.boundaryLayer.momentumPrandtl, true);
  assert.equal(rebuilt.boundaryLayer.richardsonCritical, 0.25);
});
