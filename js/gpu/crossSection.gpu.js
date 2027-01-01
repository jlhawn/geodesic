import { storageBuffer, emptyBuffer, readRanges, createKernel } from './device.module.js';
import { MAX_EDGES } from './meshTables.gpu.js';
import { ATMOS_PRESSURES, OCEAN_DEPTHS } from '../crossSection.module.js';
import { HEAT_REFERENCE } from '../ocean/layered.module.js';
import { R_DRY, CP_DRY, P0, GRAVITY } from '../dynamics/sigmaCore.module.js';

const KAPPA = R_DRY / CP_DRY;

function atmosKernelCode(gpu) {
  const L = gpu.layout;
  return `
const C: i32 = ${L.C};
const E: i32 = ${L.E};
const K: i32 = ${L.K};
const MAXE: i32 = ${MAX_EDGES};
const EOC: i32 = ${L.MI.EOC};
const ESC: i32 = ${L.MI.ESC};
const F_AREA: i32 = ${L.MF.AREA};
const F_DC: i32 = ${L.MF.DC};
const F_DV: i32 = ${L.MF.DV};
const F_NEDGE: i32 = ${L.MF.NEDGE};
const F_PHIS: i32 = ${L.MF.PHIS};
const L_SM: i32 = ${L.LV.SM};
const S_PI: i32 = ${L.S.PI};
const S_TH: i32 = ${L.S.TH};
const S_U: i32 = ${L.S.U};
const S_Q: i32 = ${L.S.Q};
const S_QC: i32 = ${L.S.QC};
const KAPPA: f32 = ${KAPPA};
const P0: f32 = ${P0.toFixed(1)};
const GRAV: f32 = ${GRAVITY};
const NP: i32 = ${ATMOS_PRESSURES.length};

@group(0) @binding(0) var<storage, read> MI: array<i32>;
@group(0) @binding(1) var<storage, read> MF: array<f32>;
@group(0) @binding(2) var<storage, read> LV: array<f32>;
@group(0) @binding(3) var<storage, read> S: array<f32>;
@group(0) @binding(4) var<storage, read> BOUNDS: array<i32>;
@group(0) @binding(5) var<storage, read> CELLS: array<i32>;
@group(0) @binding(6) var<storage, read> BASIS: array<f32>;
@group(0) @binding(7) var<storage, read> PLEV: array<f32>;
@group(0) @binding(8) var<storage, read_write> OUT: array<f32>;

fn qsatAt(t: f32, p: f32) -> f32 {
  let es = 611.2 * exp(17.67 * (t - 273.15) / max(1.0, t - 29.65));
  return 0.622 * es / max(p - 0.378 * es, 1.0);
}

fn cellWind(i: i32, k: i32) -> vec3<f32> {
  var w = vec3<f32>(0.0, 0.0, 0.0);
  for (var m = 0; m < MAXE; m++) {
    let e = MI[EOC + MAXE * i + m];
    let s = f32(MI[ESC + MAXE * i + m]);
    let coeff = abs(s) * 0.5 * MF[F_DC + e] * MF[F_DV + e] * S[S_U + k * E + e];
    w += coeff * vec3<f32>(MF[F_NEDGE + 3 * e], MF[F_NEDGE + 3 * e + 1], MF[F_NEDGE + 3 * e + 2]);
  }
  return w / MF[F_AREA + i];
}

@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let nBins = i32(PLEV[NP]);
  let tid = i32(id.x);
  if (tid >= nBins * NP) { return; }
  let pIdx = tid / nBins;
  let b = tid - pIdx * nBins;
  let start = BOUNDS[b];
  let end = BOUNDS[b + 1];
  let pTarget = PLEV[pIdx] * 100.0;

  var wSum = 0.0; var uSum = 0.0; var vSum = 0.0;
  var tSum = 0.0; var thSum = 0.0; var rhSum = 0.0; var qcSum = 0.0;
  var areaSum = 0.0; var psSum = 0.0; var elevSum = 0.0;

  for (var idx = start; idx < end; idx++) {
    let i = CELLS[idx];
    let a = MF[F_AREA + i];
    let pi = S[S_PI + i];
    if (pIdx == 0) {
      areaSum += a;
      psSum += a * pi;
      elevSum += a * (MF[F_PHIS + i] / GRAV);
    }
    if (pTarget > pi) { continue; }
    var k = 0;
    while (k < K - 2 && pi * LV[L_SM + k + 1] < pTarget) { k++; }
    let pk = pi * LV[L_SM + k];
    let pk1 = pi * LV[L_SM + k + 1];
    let frac = clamp((log(pTarget) - log(pk)) / max(1e-6, log(pk1) - log(pk)), 0.0, 1.0);
    let w0 = cellWind(i, k);
    let w1 = cellWind(i, k + 1);
    let w = w0 + frac * (w1 - w0);
    let base = 6 * i;
    let uEast = w.x * BASIS[base] + w.y * BASIS[base + 1] + w.z * BASIS[base + 2];
    let vNorth = w.x * BASIS[base + 3] + w.y * BASIS[base + 4] + w.z * BASIS[base + 5];
    let n0 = k * C + i;
    let n1 = n0 + C;
    let thVal = S[S_TH + n0] + frac * (S[S_TH + n1] - S[S_TH + n0]);
    let tVal = thVal * pow(pTarget / P0, KAPPA);
    let qVal = S[S_Q + n0] + frac * (S[S_Q + n1] - S[S_Q + n0]);
    let qcVal = max(0.0, S[S_QC + n0] + frac * (S[S_QC + n1] - S[S_QC + n0]));
    let rhVal = clamp(qVal / qsatAt(tVal, pTarget), 0.0, 1.5);
    wSum += a;
    uSum += a * uEast;
    vSum += a * vNorth;
    tSum += a * tVal;
    thSum += a * thVal;
    rhSum += a * rhVal;
    qcSum += a * qcVal;
  }

  let stride = nBins * NP;
  let inv = select(0.0, 1.0 / wSum, wSum > 0.0);
  OUT[0 * stride + tid] = uSum * inv;
  OUT[1 * stride + tid] = vSum * inv;
  OUT[2 * stride + tid] = tSum * inv;
  OUT[3 * stride + tid] = thSum * inv;
  OUT[4 * stride + tid] = rhSum * inv;
  OUT[5 * stride + tid] = qcSum * inv;
  OUT[6 * stride + tid] = wSum;
  if (pIdx == 0) {
    let sBase = 7 * stride;
    OUT[sBase + b] = select(-1.0, psSum / areaSum, areaSum > 0.0);
    OUT[sBase + nBins + b] = select(0.0, elevSum / areaSum, areaSum > 0.0);
  }
}
`;
}

function oceanKernelCode(ocean) {
  const { OS, MI, MF } = ocean.layout;
  const L = ocean.layers;
  const nC = ocean.packing.C;
  const nE = ocean.packing.E;
  return `
const OC: i32 = ${nC};
const OE: i32 = ${nE};
const OL: i32 = ${L};
const MAXE: i32 = ${MAX_EDGES};
const EOC: i32 = ${MI.EOC};
const ESC: i32 = ${MI.ESC};
const F_AREA: i32 = ${MF.AREA};
const F_DC: i32 = ${MF.DC};
const F_DV: i32 = ${MF.DV};
const F_NEDGE: i32 = ${MF.NEDGE};
const OS_H: i32 = ${OS.OH};
const OS_U: i32 = ${OS.OU};
const OS_Q: i32 = ${OS.OQ};
const TREF: f32 = ${HEAT_REFERENCE.toFixed(2)};
const NZ: i32 = ${OCEAN_DEPTHS.length};

@group(0) @binding(0) var<storage, read> MI: array<i32>;
@group(0) @binding(1) var<storage, read> MF: array<f32>;
@group(0) @binding(2) var<storage, read> S: array<f32>;
@group(0) @binding(3) var<storage, read> BOUNDS: array<i32>;
@group(0) @binding(4) var<storage, read> CELLS: array<i32>;
@group(0) @binding(5) var<storage, read> OBASIS: array<f32>;
@group(0) @binding(6) var<storage, read> ZLEV: array<f32>;
@group(0) @binding(7) var<storage, read_write> OUT: array<f32>;

@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let nBins = i32(ZLEV[NZ]);
  let tid = i32(id.x);
  if (tid >= nBins * NZ) { return; }
  let zIdx = tid / nBins;
  let b = tid - zIdx * nBins;
  let start = BOUNDS[b];
  let end = BOUNDS[b + 1];
  let zTarget = ZLEV[zIdx];

  var wSum = 0.0; var tSum = 0.0; var uSum = 0.0; var vSum = 0.0;
  var dSum = 0.0; var aSum = 0.0;

  for (var idx = start; idx < end; idx++) {
    let i = CELLS[idx];
    let a = MF[F_AREA + i];
    var top = 0.0;
    var layer = -1;
    var totalD = 0.0;
    for (var k = 0; k < OL; k++) {
      let hk = S[OS_H + k * OC + i];
      if (layer < 0 && zTarget < top + hk) { layer = k; }
      if (layer < 0) { top += hk; }
      totalD += hk;
    }
    if (zIdx == 0) {
      dSum += a * totalD;
      aSum += a;
    }
    if (layer < 0) { continue; }
    let hk = S[OS_H + layer * OC + i];
    if (hk <= 1e-6) { continue; }
    let tempC = S[OS_Q + layer * OC + i] / hk + TREF - 273.15;
    var w = vec3<f32>(0.0, 0.0, 0.0);
    for (var m = 0; m < MAXE; m++) {
      let e = MI[EOC + MAXE * i + m];
      let s = f32(MI[ESC + MAXE * i + m]);
      let coeff = abs(s) * 0.5 * MF[F_DC + e] * MF[F_DV + e] * S[OS_U + layer * OE + e];
      w += coeff * vec3<f32>(MF[F_NEDGE + 3 * e], MF[F_NEDGE + 3 * e + 1], MF[F_NEDGE + 3 * e + 2]);
    }
    w = w / a;
    let base = 6 * i;
    let uEast = w.x * OBASIS[base] + w.y * OBASIS[base + 1] + w.z * OBASIS[base + 2];
    let vNorth = w.x * OBASIS[base + 3] + w.y * OBASIS[base + 4] + w.z * OBASIS[base + 5];
    wSum += a;
    tSum += a * tempC;
    uSum += a * uEast;
    vSum += a * vNorth;
  }

  let stride = nBins * NZ;
  let inv = select(0.0, 1.0 / wSum, wSum > 0.0);
  OUT[0 * stride + tid] = tSum * inv;
  OUT[1 * stride + tid] = uSum * inv;
  OUT[2 * stride + tid] = vSum * inv;
  OUT[3 * stride + tid] = wSum;
  if (zIdx == 0) {
    OUT[4 * stride + b] = select(0.0, dSum / aSum, aSum > 0.0);
  }
}
`;
}

export function createGpuCrossSection(gpu, gpuOcean = null) {
  const { device, mesh } = gpu;
  const C = mesh.nCells;
  const basis = new Float32Array(6 * C);
  for (let i = 0; i < C; i++) {
    const lat = mesh.latCell[i], lon = mesh.lonCell[i];
    const sLat = Math.sin(lat), cLat = Math.cos(lat);
    const sLon = Math.sin(lon), cLon = Math.cos(lon);
    basis[6 * i] = -sLon;
    basis[6 * i + 1] = cLon;
    basis[6 * i + 2] = 0;
    basis[6 * i + 3] = -sLat * cLon;
    basis[6 * i + 4] = -sLat * sLon;
    basis[6 * i + 5] = cLat;
  }
  const basisBuf = storageBuffer(device, basis);
  const atmosKernel = createKernel(device, atmosKernelCode(gpu), 'atmosCrossSection');

  let oceanBasisBuf = null;
  let oceanKernel = null;
  if (gpuOcean && gpuOcean.buffers && gpuOcean.packing) {
    const nC = gpuOcean.packing.C;
    const oBasis = new Float32Array(6 * nC);
    for (let s = 0; s < gpuOcean.packing.cells.length; s++) {
      const i = gpuOcean.packing.cells[s];
      for (let c = 0; c < 6; c++) oBasis[6 * s + c] = basis[6 * i + c];
    }
    oceanBasisBuf = storageBuffer(device, oBasis);
    oceanKernel = createKernel(device, oceanKernelCode(gpuOcean), 'oceanCrossSection');
  }

  let cachedKey = null;
  let aBoundsBuf = null, aCellsBuf = null, pLevBuf = null, aOutBuf = null;
  let oBoundsBuf = null, oCellsBuf = null, zLevBuf = null, oOutBuf = null;

  function releasePlan() {
    for (const buf of [aBoundsBuf, aCellsBuf, pLevBuf, aOutBuf, oBoundsBuf, oCellsBuf, zLevBuf, oOutBuf]) {
      if (buf) buf.destroy();
    }
    aBoundsBuf = aCellsBuf = pLevBuf = aOutBuf = oBoundsBuf = oCellsBuf = zLevBuf = oOutBuf = null;
    cachedKey = null;
  }

  function ensurePlan(plan) {
    if (cachedKey === plan.key) return;
    releasePlan();
    cachedKey = plan.key;
    const { nBins, nP, nZ, atmos, ocean } = plan;
    aBoundsBuf = storageBuffer(device, atmos.bounds);
    aCellsBuf = storageBuffer(device, atmos.cells);
    const pArr = new Float32Array(nP + 1);
    pArr.set(ATMOS_PRESSURES);
    pArr[nP] = nBins;
    pLevBuf = storageBuffer(device, pArr);
    aOutBuf = emptyBuffer(device, 4 * (7 * nBins * nP + 2 * nBins));

    if (oceanKernel && ocean) {
      oBoundsBuf = storageBuffer(device, ocean.bounds);
      oCellsBuf = storageBuffer(device, ocean.cells);
      const zArr = new Float32Array(nZ + 1);
      zArr.set(OCEAN_DEPTHS);
      zArr[nZ] = nBins;
      zLevBuf = storageBuffer(device, zArr);
      oOutBuf = emptyBuffer(device, 4 * (4 * nBins * nZ + nBins));
    }
  }

  async function sample(plan) {
    ensurePlan(plan);
    const { nBins, nP, nZ, atmos, ocean } = plan;
    const hasOcean = Boolean(oceanKernel && ocean && oOutBuf);
    const encoder = device.createCommandEncoder();
    const pass = encoder.beginComputePass();
    atmosKernel.run(pass, [gpu.buffers.MI, gpu.buffers.MF, gpu.buffers.LV, gpu.buffers.S, aBoundsBuf, aCellsBuf, basisBuf, pLevBuf, aOutBuf], nBins * nP);
    if (hasOcean) {
      oceanKernel.run(pass, [gpuOcean.buffers.MI, gpuOcean.buffers.MF, gpuOcean.buffers.S, oBoundsBuf, oCellsBuf, oceanBasisBuf, zLevBuf, oOutBuf], nBins * nZ);
    }
    pass.end();
    device.queue.submit([encoder.finish()]);

    const aLen = 7 * nBins * nP + 2 * nBins;
    const reads = [readRanges(device, aOutBuf, [{ offset: 0, length: aLen }])];
    if (hasOcean) reads.push(readRanges(device, oOutBuf, [{ offset: 0, length: 4 * nBins * nZ + nBins }]));
    const [aViews, oViews] = await Promise.all(reads);
    const aRaw = aViews[0];
    const stride = nBins * nP;
    const u = new Float32Array(stride), v = new Float32Array(stride), T = new Float32Array(stride);
    const theta = new Float32Array(stride), rh = new Float32Array(stride), qc = new Float32Array(stride);
    const weight = new Float32Array(stride);
    for (let k = 0; k < stride; k++) {
      const w = aRaw[6 * stride + k];
      weight[k] = w;
      if (w > 0) {
        u[k] = aRaw[0 * stride + k];
        v[k] = aRaw[1 * stride + k];
        T[k] = aRaw[2 * stride + k];
        theta[k] = aRaw[3 * stride + k];
        rh[k] = aRaw[4 * stride + k];
        qc[k] = aRaw[5 * stride + k];
      } else {
        u[k] = v[k] = T[k] = theta[k] = rh[k] = qc[k] = NaN;
      }
    }
    const ps = new Float32Array(nBins), elev = new Float32Array(nBins);
    const sBase = 7 * stride;
    for (let b = 0; b < nBins; b++) {
      const pVal = aRaw[sBase + b];
      ps[b] = pVal > 0 ? pVal : NaN;
      elev[b] = aRaw[sBase + nBins + b];
    }

    let oceanOut = null;
    if (hasOcean && oViews) {
      const oRaw = oViews[0];
      const oStride = nBins * nZ;
      const oT = new Float32Array(oStride), oU = new Float32Array(oStride), oV = new Float32Array(oStride), oW = new Float32Array(oStride);
      for (let k = 0; k < oStride; k++) {
        const w = oRaw[3 * oStride + k];
        oW[k] = w;
        if (w > 0) {
          oT[k] = oRaw[0 * oStride + k];
          oU[k] = oRaw[1 * oStride + k];
          oV[k] = oRaw[2 * oStride + k];
        } else {
          oT[k] = oU[k] = oV[k] = NaN;
        }
      }
      const bed = new Float32Array(nBins);
      const oFrac = new Float32Array(nBins);
      for (let b = 0; b < nBins; b++) {
        bed[b] = oRaw[4 * oStride + b];
        const aCount = atmos.bounds[b + 1] - atmos.bounds[b];
        const oCount = ocean.bounds[b + 1] - ocean.bounds[b];
        oFrac[b] = aCount > 0 ? oCount / aCount : 0;
      }
      oceanOut = { T: oT, u: oU, v: oV, weight: oW, bed, oceanFraction: oFrac, depths: OCEAN_DEPTHS };
    }

    return {
      atmos: { u, v, T, theta, rh, qc, weight, ps, elev, pressures: ATMOS_PRESSURES },
      ocean: oceanOut,
    };
  }

  function destroy() {
    releasePlan();
    basisBuf.destroy();
    if (oceanBasisBuf) oceanBasisBuf.destroy();
  }

  return { sample, destroy };
}
