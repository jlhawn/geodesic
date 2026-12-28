import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { saturationHumidity, MOIST_DEFAULTS } from '../js/physics/moist.module.js';
import { REGIME } from '../js/physics/boundaryLayer.module.js';
import { sigmaInterfaces, VIRTUAL_FACTOR } from '../js/dynamics/sigmaCore.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};

test('T3.2: moist.adjust re-diagnoses thetaV and geopotential after condenseColumn', () => {
  const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, moist: { autoconversionRate: 0, cloudLifetime: 1e12, stratiformLifetime: 1e12 } });
  const init = initializeState(m, {});
  init.forEach((a, idx) => m.state[idx].set(a));
  const [pi, theta, , , q, qc] = m.state;
  const { K, C, sigmaMid, exnerLayer } = m.core.diagnostics;
  for (let k = 0; k < K; k++) theta[k * C] = 285 + (K - 1 - k) * 0.8;
  q.fill(0); qc.fill(0);
  m.core.diagnose(pi, theta, q, qc);
  const k = K - 4, idx = k * C;
  const qs = saturationHumidity(theta[idx] * exnerLayer[idx], pi[0] * sigmaMid[k]);
  q[idx] = qs + 2e-3;
  m.core.diagnoseColumn(0, pi, theta, q, qc);
  const tvBefore = m.core.arrays.thetaV[idx];
  m.moist.adjust(m.state, 0, 1, 900);
  const expectedTv = theta[idx] * (1 + VIRTUAL_FACTOR * q[idx] - qc[idx]);
  assert.ok(Math.abs(expectedTv - tvBefore) > 0.2, 'condensation changed thetaV');
  assert.ok(Math.abs(m.core.arrays.thetaV[idx] - expectedTv) < 1e-6, `thetaV updated after condensation: ${m.core.arrays.thetaV[idx]} vs ${expectedTv}`);
});

test('T3.3: phases.adjust saves subcloudVirtual after snowfall fusion and dry convective adjustment', () => {
  const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, radiation: { shortwave: 'layered', aerosol: 'flat' } });
  const init = initializeState(m, {});
  init.forEach((a, idx) => m.state[idx].set(a));
  const [pi, theta, , , q, qc] = m.state;
  const { K, C, exnerLayer } = m.core.diagnostics;
  m.core.diagnose(pi, theta, q, qc);
  theta[(K - 1) * C] = theta[(K - 2) * C] + 4;
  m.phases.adjust(0, 1, 900);
  const KL = m.moist.subcloudLayers;
  for (let k = K - KL; k < K; k++) {
    const idx = k * C;
    const expected = theta[idx] * exnerLayer[idx] * (1 + VIRTUAL_FACTOR * Math.max(0, q[idx]) - Math.max(0, qc[idx]));
    const saved = m.moist.subcloudVirtual[(k - K + KL) * C];
    assert.ok(Math.abs(saved - expected) < 1e-10, `layer ${k} saved ${saved} matches post-adjustment Tv ${expected}`);
  }
});

test('T3.4: deep plume surface excess sink spreads across the 50 hPa source stack with exact conservation', () => {
  const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, moist: { downdraftShare: 0 } });
  const init = initializeState(m, {});
  init.forEach((a, idx) => m.state[idx].set(a));
  const [pi, theta, u, surfaceT, q, qc] = m.state;
  const { K, C, dSigma, sigmaMid, exnerLayer, cp, g } = m.core.diagnostics;
  pi[0] = 101325;
  surfaceT[0] = 303;
  for (let k = 0; k < K; k++) {
    const p = pi[0] * sigmaMid[k];
    const T = p > 85000 ? 300 - 0.0005 * (101325 - p) : p > 20000 ? 292 - 0.0012 * (85000 - p) : 200;
    theta[k * C] = T / Math.pow(p / 1e5, 287 / 1004);
    q[k * C] = (p > 90000 ? 0.90 : p > 50000 ? 0.65 : 0.30) * saturationHumidity(T, p);
    qc[k * C] = 0;
  }
  m.core.diagnose(pi, theta, q, qc);
  m.boundaryLayer.depth[0] = m.core.diagnostics.geopotential[(K - 1) * C] / g + 600;
  m.boundaryLayer.buoyancyFlux[0] = 5e-3;
  m.boundaryLayer.friction[0] = 0.3;
  m.radiation.sensibleHeat[0] = 200;
  m.radiation.evaporation[0] = 1.2e-4;
  m.radiation.mlmGate[0] = 0;
  const qBefore = Float64Array.from({ length: K }, (_, k) => q[k * C]);
  const thBefore = Float64Array.from({ length: K }, (_, k) => theta[k * C]);
  const enthalpyOf = () => {
    let h = 0, w = 0;
    for (let k = 0; k < K; k++) {
      const idx = k * C, mass = pi[0] * dSigma[k] / g;
      h += mass * (cp * theta[idx] * exnerLayer[idx] + m.moist.latentHeat * q[idx]);
      w += mass * (q[idx] + qc[idx]);
    }
    return { h, w };
  };
  const before = enthalpyOf();
  const rain = m.moist.plumeColumn(0, pi, theta, q, qc, 900, u);
  const after = enthalpyOf();
  const kSrc = m.moist.momentum.source[0];
  assert.ok(m.moist.deep.deep && m.moist.deep.rooted && kSrc < K - 1, `deep rooted multi-layer source kSrc=${kSrc}`);
  assert.ok(m.moist.deep.excessT > 0 && m.moist.deep.excessQ > 0, `nonzero excessT=${m.moist.deep.excessT} excessQ=${m.moist.deep.excessQ}`);
  const dqSrc = q[kSrc * C] - qBefore[kSrc];
  const dqBot = q[(K - 1) * C] - qBefore[K - 1];
  assert.ok(dqBot < 0, `bottom layer shares the drying sink: dqBot=${dqBot}`);
  assert.ok(Math.abs(dqSrc - dqBot) < 1e-3, `source stack drying is well-distributed: dqSrc=${dqSrc.toExponential(2)} vs dqBot=${dqBot.toExponential(2)}`);
  assert.ok(Math.abs(after.w + rain - before.w) < 1e-10 * before.w, `water conserved: ${after.w + rain - before.w}`);
  assert.ok(Math.abs(after.h - before.h) < 1e-9 * before.h, `enthalpy conserved: ${after.h - before.h}`);
  assert.ok(Number.isFinite(thBefore[0]));
});

test('T3.6a: smoothStandDown decays mlmGate through gateMemory instead of hard-zeroing', () => {
  const run = (smoothStandDown) => {
    const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, radiation: { smoothStandDown, cumulusCeiling: 100, gateMemory: 86400 } });
    const init = initializeState(m, {});
    init.forEach((a, idx) => m.state[idx].set(a));
    const [pi, theta, , surfaceT, q, qc] = m.state;
    const { K, C } = m.core.diagnostics;
    for (let k = 0; k < K - 6; k++) theta[k * C] = 315;
    for (let k = K - 6; k < K; k++) theta[k * C] = 288;
    m.core.diagnose(pi, theta, q, qc);
    m.boundaryLayer.regime[0] = REGIME.SURFACE;
    m.radiation.mlmGate[0] = 0.8;
    m.radiation.setTime(0);
    m.radiation.column(0, pi[0], theta, surfaceT[0], 5, undefined, undefined, q[(K - 1) * C], q, qc, 0.06, 0.06, 1, undefined, 1, 500, 900, 500);
    return m.radiation.mlmGate[0];
  };
  const hard = run(false), smooth = run(true);
  assert.equal(hard, 0, 'default stands down immediately');
  assert.ok(smooth > 0.78 && smooth < 0.80, `smoothStandDown decays gradually: ${smooth}`);
});

test('T3.6d: longCloudShare ramps smoothly across small cumulusBaseFlux without a cliff at 0+', () => {
  const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false });
  const init = initializeState(m, {});
  init.forEach((a, idx) => m.state[idx].set(a));
  const [pi, theta, , , q, qc] = m.state;
  const { K, C, geopotential, exnerLayer, g } = m.core.diagnostics;
  m.core.diagnose(pi, theta, q, qc);
  const k = K - 5, z = geopotential[k * C] / g, dt = 600;
  theta[k * C] = 290 / exnerLayer[k * C];
  const runFlux = (bf) => {
    qc.fill(0);
    qc[k * C] = 1e-4;
    m.boundaryLayer.regime[0] = REGIME.COUPLED;
    m.boundaryLayer.mixingTop[0] = z + 200;
    m.moist.cumulusBaseFlux[0] = bf;
    m.moist.cumulusTop[0] = 50000;
    m.moist.autoconvertColumn(0, pi, theta, q, qc, dt, null, 0);
    return qc[k * C];
  };
  const q0 = runFlux(0), qTiny = runFlux(1e-5), qHalf = runFlux(5e-4), qFull = runFlux(1e-3), qBig = runFlux(1e-2);
  assert.ok(Math.abs(q0 - qTiny) < 0.05 * Math.abs(q0 - qFull), `continuous near 0+: q0=${q0}, qTiny=${qTiny}, qFull=${qFull}`);
  assert.ok(q0 > qHalf && qHalf > qFull, `monotonic ramp: ${q0} > ${qHalf} > ${qFull}`);
  assert.ok(Math.abs(qFull - qBig) < 1e-18, `saturated above 1e-3: ${qFull} vs ${qBig}`);
  assert.ok(Math.abs(q0 - 1e-4 * Math.exp(-dt / MOIST_DEFAULTS.stratiformLifetime)) < 1e-18);
});

test('T3.5: cumulusSubcolumn eliminates variance-poisoning darkening and preserves solar energy conservation', () => {
  const evalColumn = (cumulusSubcolumn, withCumulus) => {
    const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, radiation: { shortwave: 'layered', aerosol: 'flat', cumulusSubcolumn, correlatedSpread: true, mixedLayerDeck: false, overcastWater: null } });
    const init = initializeState(m, {});
    init.forEach((a, idx) => m.state[idx].set(a));
    const [pi, theta, , surfaceT, q, qc] = m.state;
    const { K, C, dSigma, sigmaMid, exnerLayer, g } = m.core.diagnostics;
    qc.fill(0);
    for (let k = 0; k < K; k++) theta[k * C] = 285 + (K - 1 - k) * 0.6;
    m.core.diagnose(pi, theta, q, qc);
    for (let k = K - 6; k <= K - 4; k++) {
      const mass = pi[0] * dSigma[k] / g;
      qc[k * C] = (0.10 / 3) / mass;
      q[k * C] = saturationHumidity(theta[k * C] * exnerLayer[k * C], pi[0] * sigmaMid[k]);
    }
    if (withCumulus) {
      for (let k = K - 14; k <= K - 9; k++) {
        const mass = pi[0] * dSigma[k] / g;
        m.moist.cumulusCover[k * C] = 0.002;
        m.moist.cumulusWater[k * C] = 0.5 / mass;
      }
    }
    m.core.diagnose(pi, theta, q, qc);
    m.radiation.column(0, pi[0], theta, surfaceT[0], 5, undefined, { beam: 1000, mu: 0.8 }, q[(K - 1) * C], q, qc, 0.06, 0.06, 1, undefined, 1, 500, 0, 500);
    return { ...m.radiation.budget };
  };
  const oldNoCu = evalColumn(false, false), oldWithCu = evalColumn(false, true);
  const newNoCu = evalColumn(true, false), newWithCu = evalColumn(true, true);
  assert.ok(oldWithCu.absorbedSolar - oldNoCu.absorbedSolar > 5, `old path shows fake darkening: dASR=${(oldWithCu.absorbedSolar - oldNoCu.absorbedSolar).toFixed(1)}`);
  assert.ok(newWithCu.absorbedSolar - newNoCu.absorbedSolar < 0, `cumulusSubcolumn reflects extra sunlight instead of darkening: dASR=${(newWithCu.absorbedSolar - newNoCu.absorbedSolar).toFixed(2)}`);
  assert.ok(newWithCu.absorbedSolar - newNoCu.absorbedSolar > -5, `cumulusSubcolumn matches 0.2% footprint magnitude: dASR=${(newWithCu.absorbedSolar - newNoCu.absorbedSolar).toFixed(2)}`);
  assert.ok(Math.abs(newWithCu.absorbedSolar + newWithCu.reflectedSolar - newWithCu.insolation) < 1e-6, `solar energy conserved: ${newWithCu.absorbedSolar + newWithCu.reflectedSolar} vs ${newWithCu.insolation}`);
});

test('T3.5: cumulusSubcolumn removes LW emissivity smearing for thin resolved cloud + compact cumulus', () => {
  const evalOlr = (cumulusSubcolumn, withCumulus) => {
    const m = createModel(new Grid(16), { levels: sigmaInterfaces('bl48'), ocean: false, radiation: { shortwave: 'layered', aerosol: 'flat', cumulusSubcolumn, mixedLayerDeck: false, cloudCover: 'pdf', boundaryCover: 'pdf', overcastWater: null } });
    const init = initializeState(m, {});
    init.forEach((a, idx) => m.state[idx].set(a));
    const [pi, theta, , surfaceT, q, qc] = m.state;
    const { K, C, dSigma, sigmaMid, exnerLayer, g } = m.core.diagnostics;
    qc.fill(0); q.fill(0);
    for (let k = 0; k < K; k++) theta[k * C] = 290 + (K - 1 - k) * 0.4;
    surfaceT[0] = 300;
    m.core.diagnose(pi, theta, q, qc);
    const k = 28, mass = pi[0] * dSigma[k] / g;
    qc[k * C] = 1e-3 / mass;
    q[k * C] = 0.99 * saturationHumidity(theta[k * C] * exnerLayer[k * C], pi[0] * sigmaMid[k]);
    if (withCumulus) {
      m.moist.cumulusCover[k * C] = 0.03;
      m.moist.cumulusWater[k * C] = 0.5 / mass;
    }
    m.core.diagnose(pi, theta, q, qc);
    m.radiation.column(0, pi[0], theta, surfaceT[0], 5, undefined, { beam: 0, mu: 0 }, q[(K - 1) * C], q, qc, 0.06, 0.06, 1, undefined, 1, 500, 0, 500);
    return m.radiation.budget.outgoingLongwave;
  };
  const oldDiff = evalOlr(false, false) - evalOlr(false, true);
  const newDiff = evalOlr(true, false) - evalOlr(true, true);
  assert.ok(oldDiff > 1.2, `old path smears cumulus LW across thin resolved sheet: dOLR=-${oldDiff.toFixed(2)}`);
  assert.ok(newDiff > 0 && newDiff < 0.5 * oldDiff, `cumulusSubcolumn removes LW smearing: old=-${oldDiff.toFixed(2)} vs new=-${newDiff.toFixed(2)}`);
});

test('CPU and GPU match for Batch 3a, cumulusSubcolumn, and combined Batch 2 + Batch 3', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const cases = [
    ['batch3a', { smoothStandDown: true }, 2.0],
    ['cumulusSubcolumn', { cumulusSubcolumn: true }, 2.0],
    ['allBatch2And3', { overcastFix: true, buoyancyLengthWind: true, deckFix: true, correlatedSpread: true, smoothStandDown: true, cumulusSubcolumn: true, deckReference: 'interpolate' }, 0.0],
    ['allBatch2And3Conv', { overcastFix: true, buoyancyLengthWind: true, deckFix: true, correlatedSpread: true, smoothStandDown: true, cumulusSubcolumn: true, deckReference: 'interpolate' }, 2.0],
  ];
  for (const [label, extra, bump] of cases) {
    const opts = { ocean: false, radiation: { shortwave: 'layered', aerosol: 'prognostic', aerosolDroplet: true, ...extra } };
    const cpu = createModel(new Grid(16), opts);
    const gpu = await createGpuModel(new Grid(16), opts);
    const init = initializeState(cpu, {});
    init.forEach((a, k) => { cpu.state[k].set(a); gpu.state[k].set(a); });
    const { K, C, dSigma, g } = cpu.core.diagnostics;
    const K0 = gpu.moist.cumulusK0 ?? 0;
    for (let i = 0; i < C; i++) {
      for (let k = K - 6; k <= K - 3; k++) {
        const w = 0.04 / (cpu.state[0][i] * dSigma[k] / g);
        cpu.state[5][k * C + i] = w;
        gpu.state[5][k * C + i] = w;
      }
      if (i % 3 === 0) {
        for (let k = Math.max(K0, K - 10); k <= K - 5; k++) {
          const mass = cpu.state[0][i] * dSigma[k] / g;
          cpu.moist.cumulusCover[k * C + i] = 0.02;
          cpu.moist.cumulusWater[k * C + i] = 0.25 / mass;
          gpu.moist.cumulusCover[(k - K0) * C + i] = 0.02;
          gpu.moist.cumulusWater[(k - K0) * C + i] = 0.25 / mass;
        }
      }
      if (bump > 0) {
        cpu.state[1][(K - 1) * C + i] += bump;
        gpu.state[1][(K - 1) * C + i] += bump;
      }
    }
    cpu.step(300);
    gpu.load();
    await gpu.step(300);
    await gpu.settle();
    await gpu.sync();
    let maxTheta = 0, maxTs = 0, sumSq = 0, diffCells = 0;
    for (let i = 0; i < C; i++) {
      let cellMax = 0;
      for (let k = 0; k < K; k++) {
        const x = k * C + i;
        assert.ok(Number.isFinite(gpu.state[1][x]), `${label} finite GPU theta at ${x}`);
        const d = Math.abs(cpu.state[1][x] - gpu.state[1][x]);
        if (d > cellMax) cellMax = d;
        if (d > maxTheta) maxTheta = d;
        sumSq += d * d;
      }
      if (cellMax > 0.01) diffCells++;
      maxTs = Math.max(maxTs, Math.abs(cpu.state[3][i] - gpu.state[3][i]));
    }
    const rmsTheta = Math.sqrt(sumSq / (K * C));
    console.log(`Batch3 parity ${label}: maxTheta=${maxTheta.toExponential(2)} K, rmsTheta=${rmsTheta.toExponential(2)} K, diffCells(>0.01K)=${diffCells}/${C}, maxTs=${maxTs.toExponential(2)} K`);
    assert.ok(rmsTheta < 0.01 && diffCells <= (bump > 0 ? 2 : 0) && maxTs < 0.05, `${label} parity maxTheta=${maxTheta}, rmsTheta=${rmsTheta}, diffCells=${diffCells}, maxTs=${maxTs}`);
  }
});
