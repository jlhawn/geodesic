import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Grid } from '../js/grid.module.js';
import { createModel } from '../js/model.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { sigmaInterfaces } from '../js/dynamics/sigmaCore.module.js';
import { DEPOSITION_INP, MOIST_DEFAULTS, depositionGrowth, placeCloudIce, saturationHumidity } from '../js/physics/moist.module.js';

let gpuAvailable = true;
try { await import('webgpu'); } catch { gpuAvailable = false; }
const { createGpuModel } = gpuAvailable ? await import('../js/gpu/model.gpu.js') : {};

test('depositionScaling defaults to fixed and validates options', () => {
  assert.equal(MOIST_DEFAULTS.depositionScaling, 'fixed');
  assert.equal(MOIST_DEFAULTS.depositionInpScale, 1);
  assert.throws(() => createModel(new Grid(16), { ocean: false, moist: { iceDeposition: true, depositionScaling: 'bad' } }), /depositionScaling/);
  assert.throws(() => createModel(new Grid(16), { ocean: false, moist: { iceDeposition: true, depositionInpScale: 0 } }), /depositionInpScale/);
  assert.throws(() => createModel(new Grid(16), { ocean: false, moist: { iceDeposition: true, depositionInpScale: -1 } }), /depositionInpScale/);
});

test('Tier 2 #1: boundary-layer mixing conserves and preserves cloudIceShare through phases.adjust', () => {
  const m = createModel(new Grid(16), {
    levels: sigmaInterfaces('bl48'),
    ocean: false,
    radiation: { aerosol: 'flat', cloudPhase: 'memory' },
    moist: { iceDeposition: true, iceFall: 0, autoconversionRate: 0, cloudLifetime: 1e12, stratiformLifetime: 1e12, fogDroplets: null, fogDeposition: 0 },
  });
  const init = initializeState(m, {});
  init.forEach((a, k) => m.state[k].set(a));
  const [pi, theta, , surfaceT, q, qc] = m.state;
  const { K, C, dSigma, sigmaMid, exnerLayer, g } = m.core.diagnostics;
  pi.fill(1e5);
  surfaceT.fill(260);
  for (let k = 0; k < K; k++) {
    const idx = k * C, p = pi[0] * sigmaMid[k];
    const T = k >= K - 6 ? 255 + (k - (K - 6)) * 0.6 : Math.max(215, 255 - (K - 6 - k) * 1.2);
    theta[idx] = T / Math.pow(p / 1e5, 287 / 1004);
    q[idx] = saturationHumidity(T, p);
    qc[idx] = k >= K - 6 ? 2e-4 : 0;
  }
  m.core.diagnose(pi, theta, q, qc);
  m.moist.cloudIceShare.fill(0);
  for (let k = K - 6; k < K; k++) m.moist.cloudIceShare[k * C] = 0.65;
  const coeff = m.boundaryLayer.scalarMixing || m.boundaryLayer.mixing;
  coeff.fill(0);
  for (let k = K - 6; k < K - 1; k++) {
    m.boundaryLayer.mixing[k * C] = 2.0;
    if (m.boundaryLayer.scalarMixing) m.boundaryLayer.scalarMixing[k * C] = 2.0;
  }
  const iceBefore = Float64Array.from({ length: K }, (_, k) => m.moist.cloudIceShare[k * C] * qc[k * C]);
  const massBefore = iceBefore.reduce((sum, x, k) => sum + x * pi[0] * dSigma[k] / g, 0);
  const directIce = new Float64Array(K * C);
  for (let k = 0; k < K; k++) directIce[k * C] = iceBefore[k];
  const thCopy = Float64Array.from(theta), qCopy = Float64Array.from(q), qcCopy = Float64Array.from(qc);
  m.boundaryLayer.mixColumn(0, pi, thCopy, qCopy, qcCopy, 900, directIce);
  let massAfterMix = 0;
  for (let k = 0; k < K; k++) massAfterMix += directIce[k * C] * pi[0] * dSigma[k] / g;
  assert.ok(Math.abs(massAfterMix - massBefore) < 1e-13 * massBefore, `BL mix conserves ice mass: ${massAfterMix} vs ${massBefore}`);
  assert.ok(qcCopy[(K - 3) * C] === 0 && directIce[(K - 3) * C] > 1e-4, `BL mix zeroes qc while keeping ice mass: ${directIce[(K - 3) * C]}`);

  m.phases.adjust(0, 1, 900);
  let surviving = 0;
  for (let k = K - 6; k < K; k++) {
    const idx = k * C;
    if (qc[idx] > 1e-5 && m.moist.cloudIceShare[idx] > 0.4) surviving++;
  }
  assert.ok(surviving >= 4, `BL mixed-phase layers retain glaciated fraction after phases.adjust: ${surviving}/6 layers > 0.4`);
});

test('3D prognostic INP scales ice deposition across clean ocean vs dusty/biogenic air and ignores sea salt', () => {
  const buildRun = (dustVal, bioVal, smokeVal, saltVal, inpMult = 1) => {
    const m = createModel(new Grid(16), {
      levels: sigmaInterfaces('bl48'),
      ocean: false,
      radiation: { aerosol: 'prognostic', cloudPhase: 'memory' },
      moist: { iceDeposition: true, depositionScaling: 'aerosol', depositionInpScale: inpMult, iceFall: 0, autoconversionRate: 0, cloudLifetime: 1e12, stratiformLifetime: 1e12 },
    });
    const init = initializeState(m, {});
    init.forEach((a, k) => m.state[k].set(a));
    const [pi, theta, , , q, qc] = m.state;
    const { K, C, sigmaMid, exnerLayer, R } = m.core.diagnostics;
    pi.fill(1e5);
    m.core.diagnose(pi, theta, q, qc);
    let k = 0;
    for (let j = 0; j < K; j++) if (Math.abs(sigmaMid[j] - 0.6) < Math.abs(sigmaMid[k] - 0.6)) k = j;
    const idx = k * C, p = pi[0] * sigmaMid[k], T = 255;
    theta[idx] = T / exnerLayer[idx];
    q[idx] = saturationHumidity(T, p);
    qc.fill(0);
    qc[idx] = 1e-4;
    m.core.diagnoseColumn(0, pi, theta, q, qc);
    m.aerosol.dust.fill(0); m.aerosol.bio.fill(0); m.aerosol.smoke.fill(0); m.aerosol.salt.fill(0);
    m.aerosol.dust[idx] = dustVal;
    m.aerosol.bio[idx] = bioVal;
    m.aerosol.smoke[idx] = smokeVal;
    m.aerosol.salt[idx] = saltVal;
    m.moist.cloudIceShare.fill(0);
    m.moist.autoconvertColumn(0, pi, theta, q, qc, 900);
    const rho = p / (R * T);
    return { ice: m.moist.cloudIceShare[idx], rho, T, p };
  };
  const clean = buildRun(0, 0, 0, 0);
  const salty = buildRun(0, 0, 0, 1e-6);
  const nhDust = buildRun(DEPOSITION_INP.ref / (clean.rho * DEPOSITION_INP.dustWeight), 0, 0, 0);
  const bioRich = buildRun(0, DEPOSITION_INP.ref / (clean.rho * DEPOSITION_INP.bioWeight), 0, 0);
  const smokeRich = buildRun(0, 0, DEPOSITION_INP.ref / (clean.rho * DEPOSITION_INP.smokeWeight), 0);
  const extreme = buildRun(1e-4, 0, 0, 0);
  const scaled = buildRun(0.5 * DEPOSITION_INP.ref / (clean.rho * DEPOSITION_INP.dustWeight), 0, 0, 0, 2);

  assert.equal(clean.ice, salty.ice, 'sea salt does not act as INP');
  assert.ok(nhDust.ice > 5 * clean.ice, `NH dust (${nhDust.ice.toExponential(3)}) glaciates >5x faster than clean Southern Ocean (${clean.ice.toExponential(3)})`);
  assert.ok(Math.abs(nhDust.ice - bioRich.ice) < 1e-14 * nhDust.ice, 'equal extinction of bio matches dust');
  assert.ok(Math.abs(nhDust.ice - smokeRich.ice) < 1e-14 * nhDust.ice, 'equal extinction of smoke matches dust');
  assert.ok(Math.abs(nhDust.ice - scaled.ice) < 1e-14 * nhDust.ice, 'depositionInpScale multiplies extinction linearly');
  const cappedExpected = depositionGrowth(clean.T, clean.p, 0, 1e-4, 1, 900, 0, 287, DEPOSITION_INP.cap);
  assert.ok(extreme.ice > nhDust.ice && extreme.ice <= 1e-4 && cappedExpected > 0, `extreme plume caps cleanly at ${DEPOSITION_INP.cap}x`);
});

test('CPU and GPU match for prognostic-INP memory clouds alone and combined with Batch 2 + Batch 3 + cumulusSubcolumn', { skip: !gpuAvailable && 'webgpu not installed' }, async () => {
  const cases = [
    ['memoryInpB2', {
      radiation: { shortwave: 'layered', aerosol: 'prognostic', aerosolDroplet: true, overcastFix: true, buoyancyLengthWind: true, deckFix: true, correlatedSpread: true, cloudPhase: 'memory' },
      moist: { iceDeposition: true, depositionScaling: 'aerosol' },
    }],
    ['memoryInpB23Subcol', {
      radiation: { shortwave: 'layered', aerosol: 'prognostic', aerosolDroplet: true, overcastFix: true, buoyancyLengthWind: true, deckFix: true, correlatedSpread: true, smoothStandDown: true, cumulusSubcolumn: true, deckReference: 'interpolate', cloudPhase: 'memory' },
      moist: { iceDeposition: true, depositionScaling: 'aerosol', depositionInpScale: 1.5 },
    }],
  ];
  for (const [label, extra] of cases) {
    const opts = { ocean: false, levels: sigmaInterfaces('bl48'), ...extra };
    const cpu = createModel(new Grid(16), opts);
    const gpu = await createGpuModel(new Grid(16), opts);
    const init = initializeState(cpu, {});
    init.forEach((a, k) => { cpu.state[k].set(a); gpu.state[k].set(a); });
    const { K, C, dSigma, sigmaMid, exnerLayer, g } = cpu.core.diagnostics;
    const K0 = gpu.moist.cumulusK0 ?? 0;
    cpu.core.diagnose(cpu.state[0], cpu.state[1], cpu.state[4], cpu.state[5]);
    for (let i = 0; i < C; i++) {
      const lat = cpu.mesh.latCell[i];
      const south = lat < 0;
      for (let k = 0; k < K; k++) {
        const idx = k * C + i;
        const dust = south ? 1e-11 : 1.5e-8;
        const bio = south ? 2e-12 : 2e-9;
        const smoke = south ? 0 : 5e-10;
        const salt = 3e-8;
        cpu.aerosol.dust[idx] = dust; gpu.aerosol.dust[idx] = dust;
        cpu.aerosol.bio[idx] = bio; gpu.aerosol.bio[idx] = bio;
        cpu.aerosol.smoke[idx] = smoke; gpu.aerosol.smoke[idx] = smoke;
        cpu.aerosol.salt[idx] = salt; gpu.aerosol.salt[idx] = salt;
        const T = cpu.state[1][idx] * exnerLayer[idx];
        if (T > 240 && T < 270 && k >= K - 18) {
          const w = 0.03 / (cpu.state[0][i] * dSigma[k] / g);
          cpu.state[5][idx] = w;
          gpu.state[5][idx] = w;
          const qs = saturationHumidity(T, cpu.state[0][i] * sigmaMid[k]);
          cpu.state[4][idx] = qs;
          gpu.state[4][idx] = qs;
        }
      }
      if (i % 3 === 0) {
        for (let k = Math.max(K0, K - 12); k <= K - 5; k++) {
          const mass = cpu.state[0][i] * dSigma[k] / g;
          cpu.moist.cumulusCover[k * C + i] = 0.02;
          cpu.moist.cumulusWater[k * C + i] = 0.2 / mass;
          gpu.moist.cumulusCover[(k - K0) * C + i] = 0.02;
          gpu.moist.cumulusWater[(k - K0) * C + i] = 0.2 / mass;
        }
      }
    }
    cpu.core.diagnose(cpu.state[0], cpu.state[1], cpu.state[4], cpu.state[5]);
    gpu.core.diagnose(gpu.state[0], gpu.state[1], gpu.state[4], gpu.state[5]);
    placeCloudIce(cpu, null);
    gpu.moist.cloudIceShare.set(cpu.moist.cloudIceShare);
    cpu.step(300);
    gpu.load();
    await gpu.step(300);
    await gpu.settle();
    await gpu.sync();
    let maxTheta = 0, maxTs = 0, maxIce = 0, sumSqIce = 0, nIce = 0;
    let northMeanIce = 0, northCount = 0, southMeanIce = 0, southCount = 0;
    for (let i = 0; i < C; i++) {
      maxTs = Math.max(maxTs, Math.abs(cpu.state[3][i] - gpu.state[3][i]));
      for (let k = 0; k < K; k++) {
        const idx = k * C + i;
        maxTheta = Math.max(maxTheta, Math.abs(cpu.state[1][idx] - gpu.state[1][idx]));
        const dIce = Math.abs(cpu.moist.cloudIceShare[idx] - gpu.moist.cloudIceShare[idx]);
        maxIce = Math.max(maxIce, dIce);
        if (cpu.state[5][idx] > 1e-5 && cpu.moist.cloudIceShare[idx] > 0 && cpu.moist.cloudIceShare[idx] < 1) {
          sumSqIce += dIce * dIce;
          nIce++;
          if (cpu.mesh.latCell[i] > 0) { northMeanIce += cpu.moist.cloudIceShare[idx]; northCount++; }
          else { southMeanIce += cpu.moist.cloudIceShare[idx]; southCount++; }
        }
      }
    }
    const rmsIce = nIce > 0 ? Math.sqrt(sumSqIce / nIce) : 0;
    console.log(`${label}: maxTheta=${maxTheta.toExponential(2)} K, maxTs=${maxTs.toExponential(2)} K, maxIce=${maxIce.toExponential(2)}, rmsIce=${rmsIce.toExponential(2)} (n=${nIce}), NH=${(northMeanIce / Math.max(1, northCount)).toFixed(4)} vs SH=${(southMeanIce / Math.max(1, southCount)).toFixed(4)}`);
    assert.ok(maxTheta < 2e-2, `${label} maxTheta=${maxTheta}`);
    assert.ok(maxTs < 2e-2, `${label} maxTs=${maxTs}`);
    assert.ok(rmsIce < 2e-3, `${label} rmsIce=${rmsIce}`);
    assert.ok(nIce > 50, `${label} exercised mixed-phase memory layers: ${nIce}`);
    assert.ok(northMeanIce / northCount > southMeanIce / southCount, `${label} dusty NH glaciates more than clean SH`);
    gpu.destroy();
  }
});
