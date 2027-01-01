import { R_DRY, CP_DRY, P0, GRAVITY } from './dynamics/sigmaCore.module.js';
import { saturationHumidity } from './physics/moist.module.js';

const KAPPA = R_DRY / CP_DRY;

export const ATMOS_PRESSURES = Float32Array.from([
  10, 20, 30, 50, 70, 100, 125, 150, 175, 200, 225, 250,
  300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800,
  850, 900, 925, 950, 975, 1000,
]);

export const OCEAN_DEPTHS = Float32Array.from([
  5, 15, 25, 35, 50, 65, 80, 100, 120, 140, 160, 180,
  200, 225, 250, 275, 300, 330, 360, 400, 450, 500,
]);

export const DEFAULT_CROSS_SECTION = {
  kind: 'hadley',
  lon: -150,
  lat: 0,
  nBins: 72,
  ocean: true,
};

const EARTH_RADIUS = 6.371e6;
const DEG = Math.PI / 180;

export function normalizeSliceSpec(spec = {}) {
  const kind = ['hadley', 'walker', 'meridian', 'latitude'].includes(spec.kind) ? spec.kind : 'hadley';
  const lon = Number.isFinite(spec.lon) ? ((((spec.lon + 180) % 360) + 360) % 360) - 180 : -150;
  const lat = Number.isFinite(spec.lat) ? Math.max(-80, Math.min(80, spec.lat)) : 0;
  const nBins = Math.max(24, Math.min(144, Math.round(spec.nBins || 72)));
  const ocean = spec.ocean !== false && kind !== 'hadley';
  return { kind, lon, lat, nBins, ocean };
}

export function sliceKey(spec) {
  const s = normalizeSliceSpec(spec);
  return `${s.kind}:${Math.round(s.lon)}:${Math.round(s.lat)}:${s.nBins}:${s.ocean ? 1 : 0}`;
}

function wrapDeg(d) {
  return ((((d + 180) % 360) + 360) % 360) - 180;
}

function packBins(nBins, lists) {
  const bounds = new Int32Array(nBins + 1);
  let total = 0;
  for (let b = 0; b < nBins; b++) {
    bounds[b] = total;
    total += lists[b].length;
  }
  bounds[nBins] = total;
  const cells = new Int32Array(Math.max(1, total));
  let at = 0;
  for (let b = 0; b < nBins; b++) {
    const list = lists[b];
    for (let j = 0; j < list.length; j++) cells[at++] = list[j];
  }
  return { bounds, cells, total };
}

export function buildSlicePlan(mesh, rawSpec, ocean = null) {
  const spec = normalizeSliceSpec(rawSpec);
  const { kind, lon, lat, nBins } = spec;
  const C = mesh.nCells;
  const { latCell, lonCell } = mesh;
  const atmosLists = Array.from({ length: nBins }, () => []);
  const xCenters = new Float32Array(nBins);
  let lonOrigin = 60;
  let bandHalfDeg = 10;

  if (kind === 'hadley' || kind === 'meridian') {
    for (let b = 0; b < nBins; b++) xCenters[b] = -90 + ((b + 0.5) * 180) / nBins;
    const baseHalf = kind === 'meridian' ? 7.5 : 180;
    for (let i = 0; i < C; i++) {
      const latDeg = latCell[i] / DEG;
      if (kind === 'meridian') {
        const dLon = Math.abs(wrapDeg(lonCell[i] / DEG - lon));
        const half = Math.min(180, baseHalf / Math.max(0.22, Math.cos(latCell[i])));
        if (dLon > half) continue;
      }
      const b = Math.max(0, Math.min(nBins - 1, Math.floor(((latDeg + 90) / 180) * nBins)));
      atmosLists[b].push(i);
    }
  } else {
    lonOrigin = 60;
    const targetLat = kind === 'walker' ? 0 : lat;
    bandHalfDeg = kind === 'walker' ? 10 : 6;
    for (let b = 0; b < nBins; b++) {
      const deg = lonOrigin + ((b + 0.5) * 360) / nBins;
      xCenters[b] = deg > 180 ? deg - 360 : deg;
    }
    for (let i = 0; i < C; i++) {
      const latDeg = latCell[i] / DEG;
      if (Math.abs(latDeg - targetLat) > bandHalfDeg) continue;
      const lonDeg = (lonCell[i] / DEG + 360) % 360;
      const shifted = (lonDeg - lonOrigin + 360) % 360;
      const b = Math.max(0, Math.min(nBins - 1, Math.floor((shifted / 360) * nBins)));
      atmosLists[b].push(i);
    }
  }

  const atmos = packBins(nBins, atmosLists);
  let oceanPlan = null;
  if (spec.ocean && ocean && ocean.cellOcean) {
    const oceanLists = Array.from({ length: nBins }, () => []);
    const cellAt = ocean.packing?.cellAt ?? null;
    for (let b = 0; b < nBins; b++) {
      for (const i of atmosLists[b]) {
        if (!ocean.cellOcean[i]) continue;
        oceanLists[b].push(cellAt ? cellAt[i] : i);
      }
    }
    oceanPlan = packBins(nBins, oceanLists);
  }

  return {
    key: sliceKey(spec),
    spec,
    nBins,
    nP: ATMOS_PRESSURES.length,
    nZ: OCEAN_DEPTHS.length,
    xCenters,
    lonOrigin,
    bandHalfDeg,
    atmos,
    ocean: oceanPlan,
  };
}

function reconstructCellWind(mesh, uEdge, i, k, E) {
  const maxE = mesh.maxEdges;
  const nE = mesh.nEdgesOnCell[i];
  const { edgesOnCell, dcEdge, dvEdge, nEdge, areaCell } = mesh;
  let wx = 0, wy = 0, wz = 0;
  for (let m = 0; m < nE; m++) {
    const e = edgesOnCell[maxE * i + m];
    const w = 0.5 * dcEdge[e] * dvEdge[e] * uEdge[k * E + e];
    wx += w * nEdge[3 * e];
    wy += w * nEdge[3 * e + 1];
    wz += w * nEdge[3 * e + 2];
  }
  const invA = 1 / areaCell[i];
  wx *= invA; wy *= invA; wz *= invA;
  const lat = mesh.latCell[i], lon = mesh.lonCell[i];
  const sLat = Math.sin(lat), cLat = Math.cos(lat);
  const sLon = Math.sin(lon), cLon = Math.cos(lon);
  const uEast = -sLon * wx + cLon * wy;
  const vNorth = -sLat * cLon * wx - sLat * sLon * wy + cLat * wz;
  return [uEast, vNorth];
}

export function sampleCrossSectionCpu(model, plan) {
  const { mesh, core, state } = model;
  const { K, C, E } = core.diagnostics;
  const [piArr, thetaArr, uArr, , qArr, qcArr] = state;
  const sigmaMid = core.sigmaMid;
  const phis = model.surfaceGeopotential;
  const { nBins, nP, nZ, atmos, ocean: oceanPlan } = plan;

  const u = new Float32Array(nBins * nP);
  const v = new Float32Array(nBins * nP);
  const T = new Float32Array(nBins * nP);
  const theta = new Float32Array(nBins * nP);
  const rh = new Float32Array(nBins * nP);
  const qc = new Float32Array(nBins * nP);
  const weight = new Float32Array(nBins * nP);
  const ps = new Float32Array(nBins);
  const elev = new Float32Array(nBins);

  for (let b = 0; b < nBins; b++) {
    const start = atmos.bounds[b], end = atmos.bounds[b + 1];
    let areaSum = 0, psSum = 0, elevSum = 0;
    for (let idx = start; idx < end; idx++) {
      const i = atmos.cells[idx];
      const a = mesh.areaCell[i];
      const pi = piArr[i];
      areaSum += a;
      psSum += a * pi;
      if (phis) elevSum += a * (phis[i] / GRAVITY);
    }
    ps[b] = areaSum > 0 ? psSum / areaSum : NaN;
    elev[b] = areaSum > 0 ? elevSum / areaSum : 0;

    for (let pIdx = 0; pIdx < nP; pIdx++) {
      const pTarget = ATMOS_PRESSURES[pIdx] * 100;
      let wSum = 0, uSum = 0, vSum = 0, tSum = 0, thSum = 0, rhSum = 0, qcSum = 0;
      for (let idx = start; idx < end; idx++) {
        const i = atmos.cells[idx];
        const pi = piArr[i];
        if (pTarget > pi) continue;
        let k = 0;
        while (k < K - 2 && pi * sigmaMid[k + 1] < pTarget) k++;
        const pk = pi * sigmaMid[k], pk1 = pi * sigmaMid[k + 1];
        const frac = Math.max(0, Math.min(1, (Math.log(pTarget) - Math.log(pk)) / (Math.log(pk1) - Math.log(pk))));
        const [u0, v0] = reconstructCellWind(mesh, uArr, i, k, E);
        const [u1, v1] = reconstructCellWind(mesh, uArr, i, k + 1, E);
        const n0 = k * C + i, n1 = n0 + C;
        const th0 = thetaArr[n0], th1 = thetaArr[n1];
        const thVal = th0 + frac * (th1 - th0);
        const tVal = thVal * Math.pow(pTarget / P0, KAPPA);
        const qVal = qArr[n0] + frac * (qArr[n1] - qArr[n0]);
        const qcVal = qcArr[n0] + frac * (qcArr[n1] - qcArr[n0]);
        const rhVal = Math.min(1.5, Math.max(0, qVal / saturationHumidity(tVal, pTarget)));
        const a = mesh.areaCell[i];
        wSum += a;
        uSum += a * (u0 + frac * (u1 - u0));
        vSum += a * (v0 + frac * (v1 - v0));
        tSum += a * tVal;
        thSum += a * thVal;
        rhSum += a * rhVal;
        qcSum += a * Math.max(0, qcVal);
      }
      const out = pIdx * nBins + b;
      weight[out] = wSum;
      if (wSum > 0) {
        u[out] = uSum / wSum;
        v[out] = vSum / wSum;
        T[out] = tSum / wSum;
        theta[out] = thSum / wSum;
        rh[out] = rhSum / wSum;
        qc[out] = qcSum / wSum;
      } else {
        u[out] = v[out] = T[out] = theta[out] = rh[out] = qc[out] = NaN;
      }
    }
  }

  let oceanOut = null;
  const oc = model.oceanEngine ?? model.ocean;
  if (oceanPlan && oc && oc.h && oc.Q && oc.u) {
    const L = oc.layers;
    const oT = new Float32Array(nBins * nZ);
    const oU = new Float32Array(nBins * nZ);
    const oV = new Float32Array(nBins * nZ);
    const oW = new Float32Array(nBins * nZ);
    const bed = new Float32Array(nBins);
    const oFrac = new Float32Array(nBins);
    for (let b = 0; b < nBins; b++) {
      const aCount = atmos.bounds[b + 1] - atmos.bounds[b];
      const oStart = oceanPlan.bounds[b], oEnd = oceanPlan.bounds[b + 1];
      oFrac[b] = aCount > 0 ? (oEnd - oStart) / aCount : 0;
      let dSum = 0, aSum = 0;
      for (let idx = oStart; idx < oEnd; idx++) {
        const i = oceanPlan.cells[idx];
        const a = mesh.areaCell[i];
        let depth = 0;
        for (let k = 0; k < L; k++) depth += oc.h[k * C + i];
        dSum += a * depth;
        aSum += a;
      }
      bed[b] = aSum > 0 ? dSum / aSum : 0;

      for (let zIdx = 0; zIdx < nZ; zIdx++) {
        const zTarget = OCEAN_DEPTHS[zIdx];
        let wSum = 0, tSum = 0, uSum = 0, vSum = 0;
        for (let idx = oStart; idx < oEnd; idx++) {
          const i = oceanPlan.cells[idx];
          let top = 0, layer = -1;
          for (let k = 0; k < L; k++) {
            const hk = oc.h[k * C + i];
            if (zTarget < top + hk) { layer = k; break; }
            top += hk;
          }
          if (layer < 0) continue;
          const hk = oc.h[layer * C + i];
          if (!(hk > 1e-6)) continue;
          const a = mesh.areaCell[i];
          const [uo, vo] = reconstructCellWind(mesh, oc.u, i, layer, E);
          wSum += a;
          tSum += a * (oc.Q[layer * C + i] / hk - 273.15);
          uSum += a * uo;
          vSum += a * vo;
        }
        const out = zIdx * nBins + b;
        oW[out] = wSum;
        if (wSum > 0) {
          oT[out] = tSum / wSum;
          oU[out] = uSum / wSum;
          oV[out] = vSum / wSum;
        } else {
          oT[out] = oU[out] = oV[out] = NaN;
        }
      }
    }
    oceanOut = { T: oT, u: oU, v: oV, weight: oW, bed, oceanFraction: oFrac, depths: OCEAN_DEPTHS };
  }

  return {
    atmos: { u, v, T, theta, rh, qc, weight, ps, elev, pressures: ATMOS_PRESSURES },
    ocean: oceanOut,
  };
}

export function deriveCrossSection(raw, plan, time = 0) {
  const { spec, nBins, nP, nZ, xCenters, bandHalfDeg } = plan;
  const { u, v, T, theta, rh, qc, weight, ps, elev } = raw.atmos;
  const isMeridional = spec.kind === 'hadley' || spec.kind === 'meridian';
  const psi = new Float32Array(nBins * nP);
  const flowX = new Float32Array(nBins * nP);
  const flowP = new Float32Array(nBins * nP);
  const pPa = Float64Array.from(ATMOS_PRESSURES, (p) => p * 100);

  const flowField = new Float32Array(nBins * nP);
  if (isMeridional) {
    for (let k = 0; k < nP; k++) {
      for (let b = 0; b < nBins; b++) flowField[k * nBins + b] = v[k * nBins + b];
    }
  } else {
    for (let k = 0; k < nP; k++) {
      let meanU = 0, wSum = 0;
      for (let b = 0; b < nBins; b++) {
        const idx = k * nBins + b;
        if (Number.isFinite(u[idx]) && weight[idx] > 0) {
          meanU += u[idx] * weight[idx];
          wSum += weight[idx];
        }
      }
      const barU = wSum > 0 ? meanU / wSum : 0;
      for (let b = 0; b < nBins; b++) {
        const idx = k * nBins + b;
        flowField[idx] = Number.isFinite(u[idx]) ? u[idx] - barU : NaN;
      }
    }
  }

  const bandWidthM = isMeridional ? 0 : EARTH_RADIUS * (2 * bandHalfDeg * DEG);
  for (let b = 0; b < nBins; b++) {
    let kBot = -1;
    for (let k = nP - 1; k >= 0; k--) {
      if (Number.isFinite(flowField[k * nBins + b])) { kBot = k; break; }
    }
    if (kBot < 1) {
      for (let k = 0; k < nP; k++) psi[k * nBins + b] = NaN;
      continue;
    }
    const scale = isMeridional
      ? (2 * Math.PI * EARTH_RADIUS * Math.max(0.02, Math.cos(xCenters[b] * DEG))) / (GRAVITY * 1e9)
      : bandWidthM / (GRAVITY * 1e9);

    const col = new Float64Array(nP);
    col[0] = 0;
    for (let k = 1; k <= kBot; k++) {
      const f0 = Number.isFinite(flowField[(k - 1) * nBins + b]) ? flowField[(k - 1) * nBins + b] : 0;
      const f1 = Number.isFinite(flowField[k * nBins + b]) ? flowField[k * nBins + b] : 0;
      col[k] = col[k - 1] + 0.5 * (f0 + f1) * (pPa[k] - pPa[k - 1]) * scale;
    }
    const pSpan = pPa[kBot] - pPa[0];
    const residual = col[kBot];
    for (let k = 0; k < nP; k++) {
      if (k > kBot || !Number.isFinite(flowField[k * nBins + b])) {
        psi[k * nBins + b] = NaN;
      } else {
        psi[k * nBins + b] = col[k] - residual * ((pPa[k] - pPa[0]) / pSpan);
      }
    }
  }

  if (spec.kind === 'hadley') {
    for (let k = 0; k < nP; k++) {
      psi[k * nBins + 0] = 0;
      psi[k * nBins + (nBins - 1)] = 0;
    }
  }

  const periodicX = !isMeridional;
  const dx = isMeridional ? (180 / nBins) * DEG : (360 / nBins) * DEG;
  for (let k = 0; k < nP; k++) {
    const kUp = Math.max(0, k - 1);
    const kDn = Math.min(nP - 1, k + 1);
    const dp = Math.max(100, pPa[kDn] - pPa[kUp]);
    for (let b = 0; b < nBins; b++) {
      const idx = k * nBins + b;
      if (!Number.isFinite(psi[idx])) { flowX[idx] = NaN; flowP[idx] = NaN; continue; }
      const pUp = Number.isFinite(psi[kUp * nBins + b]) ? psi[kUp * nBins + b] : 0;
      const pDn = Number.isFinite(psi[kDn * nBins + b]) ? psi[kDn * nBins + b] : 0;
      const bL = b > 0 ? b - 1 : (periodicX ? nBins - 1 : 0);
      const bR = b < nBins - 1 ? b + 1 : (periodicX ? 0 : nBins - 1);
      const pL = Number.isFinite(psi[k * nBins + bL]) ? psi[k * nBins + bL] : 0;
      const pR = Number.isFinite(psi[k * nBins + bR]) ? psi[k * nBins + bR] : 0;
      const spanX = (bR === bL ? 1 : (b === 0 || b === nBins - 1) && !periodicX ? 1 : 2) * dx;
      const dPsiDp = (pDn - pUp) / dp;
      const dPsiDx = (pR - pL) / spanX;
      const scale = isMeridional
        ? (2 * Math.PI * EARTH_RADIUS * Math.max(0.08, Math.cos(xCenters[b] * DEG))) / (GRAVITY * 1e9)
        : bandWidthM / (GRAVITY * 1e9);
      flowX[idx] = dPsiDp / scale;
      flowP[idx] = -dPsiDx / scale;
    }
  }

  let oceanOut = null;
  if (raw.ocean) {
    const oT = raw.ocean.T;
    const oU = raw.ocean.u;
    const oV = raw.ocean.v;
    const thermocline20 = new Float32Array(nBins).fill(NaN);
    for (let b = 0; b < nBins; b++) {
      for (let z = 1; z < nZ; z++) {
        const t0 = oT[(z - 1) * nBins + b], t1 = oT[z * nBins + b];
        if (!Number.isFinite(t0) || !Number.isFinite(t1)) continue;
        if ((t0 >= 20 && t1 <= 20) || (t0 <= 20 && t1 >= 20)) {
          const frac = Math.abs(t1 - t0) > 1e-4 ? (20 - t0) / (t1 - t0) : 0.5;
          thermocline20[b] = OCEAN_DEPTHS[z - 1] + frac * (OCEAN_DEPTHS[z] - OCEAN_DEPTHS[z - 1]);
          break;
        }
      }
    }
    oceanOut = {
      T: Float32Array.from(oT),
      u: Float32Array.from(oU),
      v: Float32Array.from(oV),
      bed: Float32Array.from(raw.ocean.bed),
      oceanFraction: Float32Array.from(raw.ocean.oceanFraction),
      thermocline20,
      depths: OCEAN_DEPTHS,
    };
  }

  return {
    time,
    spec,
    nBins,
    nP,
    nZ,
    xCenters,
    pressures: ATMOS_PRESSURES,
    u: Float32Array.from(u),
    v: Float32Array.from(v),
    T: Float32Array.from(T),
    theta: Float32Array.from(theta),
    rh: Float32Array.from(rh),
    qc: Float32Array.from(qc),
    ps: Float32Array.from(ps),
    elev: Float32Array.from(elev),
    psi,
    flowX,
    flowP,
    ocean: oceanOut,
  };
}

export function createSectionAverager() {
  let key = null;
  let startTime = -Infinity;
  let lastTime = -Infinity;
  let samples = 0;
  let acc = null;

  function reset() { key = null; startTime = -Infinity; lastTime = -Infinity; samples = 0; acc = null; }

  function fold(raw, plan, time, tauDays = 90) {
    if (plan.key !== key || time < lastTime) {
      key = plan.key;
      startTime = time;
      lastTime = time;
      samples = 1;
      acc = {
        atmos: {
          u: Float32Array.from(raw.atmos.u),
          v: Float32Array.from(raw.atmos.v),
          T: Float32Array.from(raw.atmos.T),
          theta: Float32Array.from(raw.atmos.theta),
          rh: Float32Array.from(raw.atmos.rh),
          qc: Float32Array.from(raw.atmos.qc),
          weight: Float32Array.from(raw.atmos.weight),
          ps: Float32Array.from(raw.atmos.ps),
          elev: Float32Array.from(raw.atmos.elev),
          pressures: raw.atmos.pressures,
        },
        ocean: raw.ocean ? {
          T: Float32Array.from(raw.ocean.T),
          u: Float32Array.from(raw.ocean.u),
          v: Float32Array.from(raw.ocean.v),
          weight: Float32Array.from(raw.ocean.weight),
          bed: Float32Array.from(raw.ocean.bed),
          oceanFraction: Float32Array.from(raw.ocean.oceanFraction),
          depths: raw.ocean.depths,
        } : null,
      };
      return { raw: acc, samples, spanDays: 0, tauDays };
    }
    const dt = Math.max(0, time - lastTime);
    if (dt <= 0) return { raw: acc, samples, spanDays: Math.max(0, lastTime - startTime) / 86400, tauDays };
    lastTime = time;
    samples++;
    const tau = Math.max(86400, tauDays * 86400);
    const keep = Math.exp(-dt / tau);
    const alpha = Math.max(1 / samples, 1 - keep);
    const blend = (dst, src) => {
      for (let i = 0; i < dst.length; i++) {
        const s = src[i];
        if (!Number.isFinite(s)) continue;
        dst[i] = Number.isFinite(dst[i]) ? dst[i] * (1 - alpha) + s * alpha : s;
      }
    };
    for (const k of ['u', 'v', 'T', 'theta', 'rh', 'qc', 'weight', 'ps', 'elev']) blend(acc.atmos[k], raw.atmos[k]);
    if (acc.ocean && raw.ocean) {
      for (const k of ['T', 'u', 'v', 'weight', 'bed', 'oceanFraction']) blend(acc.ocean[k], raw.ocean[k]);
    }
    return { raw: acc, samples, spanDays: Math.max(0, lastTime - startTime) / 86400, tauDays };
  }

  return { fold, reset, get samples() { return samples; } };
}
