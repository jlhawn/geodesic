import { AEROSOL_FIELD, AEROSOL_FIELDS, HEIGHT_RANGE } from '../aerosol.module.js';

export const PROGNOSTIC_AEROSOL = {
  dustEmission: 1.7e-11,
  dustWindThreshold: 2.5,
  dustSettle: 5.0e-4,
  dustDryDep: 4.0e-4,
  dustScavenge: 0.25,
  dustMec: 650,
  dustFineShare: 0.22,
  dustFineAbs: 0.070,
  dustFineAsy: 0.72,
  dustCoarseAbs: 0.085,
  dustCoarseAsy: 0.80,
  saltEmission: 6.0e-14,
  saltWindPower: 3.41,
  saltSettle: 1.5e-3,
  saltDryDep: 8.0e-4,
  saltScavenge: 0.5,
  saltMec: 3000,
  saltAbs: 0.003,
  saltAsy: 0.75,
  bioEmission: 1.6e-10,
  bioCanopyEmission: 2.8e-10,
  bioCanopyWindGain: 0.08,
  humusEmission: 2.5e-12,
  humusScale: 6.0,
  bioSettle: 2.0e-4,
  bioDryDep: 3.0e-4,
  bioScavenge: 0.30,
  bioMec: 4000,
  bioAbs: 0.040,
  bioAsy: 0.66,
  smokeEmission: 6.0e-10,
  smokeSoilThreshold: 0.40,
  smokeSettle: 1.5e-4,
  smokeDryDep: 2.5e-4,
  smokeScavenge: 0.25,
  smokeMec: 5000,
  smokeAbs: 0.120,
  smokeAsy: 0.62,
  dmsEmission: 8.0e-14,
  dmsChlRef: 0.4,
  dmsSettle: 1.0e-4,
  dmsDryDep: 2.0e-4,
  dmsScavenge: 0.35,
  dmsMec: 5000,
  dmsAbs: 0.003,
  dmsAsy: 0.72,
  surfDryCap: 3.75,
  soilDryShare: 0.90,
  snowMask: 2.0,
  scavengeMinSigma: 0.15,
};

function solveThomas(n, upper, lower, rhs, gain) {
  let denominator = 1 + upper[0] + lower[0];
  let gainBelow = -lower[0] / denominator;
  let rhsBelow = rhs[0] / denominator;
  gain[0] = gainBelow;
  rhs[0] = rhsBelow;
  for (let j = 1; j < n; j++) {
    denominator = 1 + upper[j] + lower[j] + upper[j] * gainBelow;
    gainBelow = -lower[j] / denominator;
    rhsBelow = (rhs[j] + upper[j] * rhsBelow) / denominator;
    gain[j] = gainBelow;
    rhs[j] = rhsBelow;
  }
  let next = rhsBelow;
  for (let m = 0; m < n - 1; m++) {
    const j = n - 2 - m;
    next = rhs[j] - gain[j] * next;
    rhs[j] = next;
  }
}

export function createPrognosticAerosol(mesh, core, options = {}) {
  const o = { ...PROGNOSTIC_AEROSOL, marineDms: false, aridAerosolFix: false, ...options };
  if (typeof o.marineDms !== 'boolean') throw new Error(`marineDms is true or false, not ${o.marineDms}`);
  if (typeof o.aridAerosolFix !== 'boolean') throw new Error(`aridAerosolFix is true or false, not ${o.aridAerosolFix}`);
  const marineDms = o.marineDms, aridAerosolFix = o.aridAerosolFix;
  const dustThreshold = aridAerosolFix ? 4.5 : o.dustWindThreshold;
  const dustDryShare = aridAerosolFix ? 0.35 : o.soilDryShare;
  const dustEmis = aridAerosolFix ? o.dustEmission * 2.2 : o.dustEmission;
  const { K, C, E, dSigma, sigmaMid, cp, R, g, exnerLayer, exnerLower, geopotential, piSigmaDot } = core.diagnostics;
  const { thetaV } = core.arrays;
  const { nEdgesOnCell, edgesOnCell, cellsOnEdge, edgeSignOnCell, dvEdge, areaCell, maxEdges } = mesh;
  const dust = new Float64Array(K * C);
  const salt = new Float64Array(K * C);
  const bio = new Float64Array(K * C);
  const smoke = new Float64Array(K * C);
  const dms = marineDms ? new Float64Array(K * C) : null;
  const dustNext = new Float64Array(K * C);
  const saltNext = new Float64Array(K * C);
  const bioNext = new Float64Array(K * C);
  const smokeNext = new Float64Array(K * C);
  const dmsNext = marineDms ? new Float64Array(K * C) : null;
  const fields = new Float32Array(AEROSOL_FIELDS * C);
  const dmsDepth = marineDms ? new Float32Array(C) : null;
  const colDust = new Float64Array(K), colSalt = new Float64Array(K), colBio = new Float64Array(K), colSmoke = new Float64Array(K);
  const colDms = marineDms ? new Float64Array(K) : null;
  const upper = new Float64Array(K), lower = new Float64Array(K), gain = new Float64Array(K);
  const hMin = HEIGHT_RANGE[0], hMax = HEIGHT_RANGE[1];

  function writeOptics(i, piVal) {
    const bottom = (K - 1) * C + i;
    const surface = geopotential[bottom] - cp * thetaV[bottom] * (exnerLower[bottom] - exnerLayer[bottom]);
    let dustMass = 0, dustZ = 0, saltMass = 0, saltZ = 0, bioMass = 0, bioZ = 0, smokeMass = 0, smokeZ = 0, dmsMass = 0, dmsZ = 0;
    for (let k = 0; k < K; k++) {
      const idx = k * C + i;
      const mass = piVal * dSigma[k] / g;
      const zKm = Math.max(0, (geopotential[idx] - surface) / (1000 * g));
      const dm = mass * Math.max(0, dust[idx]);
      const sm = mass * Math.max(0, salt[idx]);
      const bm = mass * Math.max(0, bio[idx]);
      const km = mass * Math.max(0, smoke[idx]);
      dustMass += dm; dustZ += dm * zKm;
      saltMass += sm; saltZ += sm * zKm;
      bioMass += bm; bioZ += bm * zKm;
      smokeMass += km; smokeZ += km * zKm;
      if (marineDms) {
        const mm = mass * Math.max(0, dms[idx]);
        dmsMass += mm; dmsZ += mm * zKm;
      }
    }
    const tauDust = o.dustMec * dustMass;
    const tauSalt = o.saltMec * saltMass;
    const tauBio = o.bioMec * bioMass;
    const tauSmoke = o.smokeMec * smokeMass;
    const hDust = Math.min(hMax, Math.max(hMin, dustMass > 1e-12 ? dustZ / dustMass : 1.5));
    const hSalt = Math.min(hMax, Math.max(hMin, saltMass > 1e-12 ? saltZ / saltMass : 0.8));
    const hBio = Math.min(hMax, Math.max(hMin, bioMass > 1e-12 ? bioZ / bioMass : 1.6));
    const hSmoke = Math.min(hMax, Math.max(hMin, smokeMass > 1e-12 ? smokeZ / smokeMass : 2.0));
    const fineDustTau = o.dustFineShare * tauDust;
    const coarseDustTau = (1 - o.dustFineShare) * tauDust;
    const coarseTau = coarseDustTau + tauSalt;
    if (marineDms) {
      const tauDms = o.dmsMec * dmsMass;
      const hDms = Math.min(hMax, Math.max(hMin, dmsMass > 1e-12 ? dmsZ / dmsMass : 1.0));
      const fineTau = fineDustTau + tauBio + tauSmoke + tauDms;
      dmsDepth[i] = tauDms;
      fields[AEROSOL_FIELD.fineDepth * C + i] = fineTau;
      fields[AEROSOL_FIELD.coarseDepth * C + i] = coarseTau;
      fields[AEROSOL_FIELD.fineAbsorption * C + i] = fineTau > 1e-9 ? (fineDustTau * o.dustFineAbs + tauBio * o.bioAbs + tauSmoke * o.smokeAbs + tauDms * o.dmsAbs) / fineTau : o.bioAbs;
      fields[AEROSOL_FIELD.coarseAbsorption * C + i] = coarseTau > 1e-9 ? (coarseDustTau * o.dustCoarseAbs + tauSalt * o.saltAbs) / coarseTau : o.saltAbs;
      fields[AEROSOL_FIELD.fineAsymmetry * C + i] = fineTau > 1e-9 ? (fineDustTau * o.dustFineAsy + tauBio * o.bioAsy + tauSmoke * o.smokeAsy + tauDms * o.dmsAsy) / fineTau : o.bioAsy;
      fields[AEROSOL_FIELD.coarseAsymmetry * C + i] = coarseTau > 1e-9 ? (coarseDustTau * o.dustCoarseAsy + tauSalt * o.saltAsy) / coarseTau : o.saltAsy;
      fields[AEROSOL_FIELD.fineHeight * C + i] = fineTau > 1e-9 ? (fineDustTau * hDust + tauBio * hBio + tauSmoke * hSmoke + tauDms * hDms) / fineTau : hBio;
      fields[AEROSOL_FIELD.coarseHeight * C + i] = coarseTau > 1e-9 ? (coarseDustTau * hDust + tauSalt * hSalt) / coarseTau : hSalt;
    } else {
      const fineTau = fineDustTau + tauBio + tauSmoke;
      fields[AEROSOL_FIELD.fineDepth * C + i] = fineTau;
      fields[AEROSOL_FIELD.coarseDepth * C + i] = coarseTau;
      fields[AEROSOL_FIELD.fineAbsorption * C + i] = fineTau > 1e-9 ? (fineDustTau * o.dustFineAbs + tauBio * o.bioAbs + tauSmoke * o.smokeAbs) / fineTau : o.bioAbs;
      fields[AEROSOL_FIELD.coarseAbsorption * C + i] = coarseTau > 1e-9 ? (coarseDustTau * o.dustCoarseAbs + tauSalt * o.saltAbs) / coarseTau : o.saltAbs;
      fields[AEROSOL_FIELD.fineAsymmetry * C + i] = fineTau > 1e-9 ? (fineDustTau * o.dustFineAsy + tauBio * o.bioAsy + tauSmoke * o.smokeAsy) / fineTau : o.bioAsy;
      fields[AEROSOL_FIELD.coarseAsymmetry * C + i] = coarseTau > 1e-9 ? (coarseDustTau * o.dustCoarseAsy + tauSalt * o.saltAsy) / coarseTau : o.saltAsy;
      fields[AEROSOL_FIELD.fineHeight * C + i] = fineTau > 1e-9 ? (fineDustTau * hDust + tauBio * hBio + tauSmoke * hSmoke) / fineTau : hBio;
      fields[AEROSOL_FIELD.coarseHeight * C + i] = coarseTau > 1e-9 ? (coarseDustTau * hDust + tauSalt * hSalt) / coarseTau : hSalt;
    }
  }

  function syncOptics(pi) {
    for (let i = 0; i < C; i++) writeOptics(i, pi ? pi[i] : 101325);
  }

  function advect(pi, u, dt) {
    for (let i = 0; i < C; i++) {
      const area = areaCell[i], nEdges = nEdgesOnCell[i], edgeBase = maxEdges * i, piHere = pi[i];
      for (let k = 0; k < K; k++) {
        const idx = k * C + i, ds = dSigma[k], m0 = piHere * ds;
        let outFlow = 0, inFlow = 0, inDust = 0, inSalt = 0, inBio = 0, inSmoke = 0, inDms = 0;
        const row = k * C, uRow = k * E;
        for (let m = 0; m < nEdges; m++) {
          const e = edgesOnCell[edgeBase + m];
          const c0 = cellsOnEdge[2 * e], c1 = cellsOnEdge[2 * e + 1];
          const j = c0 === i ? c1 : c0;
          const uOut = edgeSignOnCell[edgeBase + m] * u[uRow + e];
          const flux = 0.5 * (piHere + pi[j]) * uOut * dvEdge[e] / area * ds * dt;
          if (flux > 0) {
            outFlow += flux;
          } else if (flux < 0) {
            const amt = -flux;
            inFlow += amt;
            inDust += amt * dust[row + j];
            inSalt += amt * salt[row + j];
            inBio += amt * bio[row + j];
            inSmoke += amt * smoke[row + j];
            if (marineDms) inDms += amt * dms[row + j];
          }
        }
        const fTop = k > 0 ? piSigmaDot[k * C + i] * dt : 0;
        const fBot = k < K - 1 ? piSigmaDot[(k + 1) * C + i] * dt : 0;
        if (fTop > 0) {
          inFlow += fTop;
          inDust += fTop * dust[idx - C];
          inSalt += fTop * salt[idx - C];
          inBio += fTop * bio[idx - C];
          inSmoke += fTop * smoke[idx - C];
          if (marineDms) inDms += fTop * dms[idx - C];
        } else if (fTop < 0) {
          outFlow += -fTop;
        }
        if (fBot > 0) {
          outFlow += fBot;
        } else if (fBot < 0) {
          const amt = -fBot;
          inFlow += amt;
          inDust += amt * dust[idx + C];
          inSalt += amt * salt[idx + C];
          inBio += amt * bio[idx + C];
          inSmoke += amt * smoke[idx + C];
          if (marineDms) inDms += amt * dms[idx + C];
        }
        const keep = Math.max(0, m0 - outFlow);
        const denom = keep + inFlow;
        if (denom > 0) {
          dustNext[idx] = Math.max(0, (keep * dust[idx] + inDust) / denom);
          saltNext[idx] = Math.max(0, (keep * salt[idx] + inSalt) / denom);
          bioNext[idx] = Math.max(0, (keep * bio[idx] + inBio) / denom);
          smokeNext[idx] = Math.max(0, (keep * smoke[idx] + inSmoke) / denom);
          if (marineDms) dmsNext[idx] = Math.max(0, (keep * dms[idx] + inDms) / denom);
        } else {
          dustNext[idx] = dust[idx];
          saltNext[idx] = salt[idx];
          bioNext[idx] = bio[idx];
          smokeNext[idx] = smoke[idx];
          if (marineDms) dmsNext[idx] = dms[idx];
        }
      }
    }
  }

  function step(state, dt, env) {
    const [pi, theta, u, surfaceT] = state;
    const { landMask, iceSheet, lakeCell, land, seaIce, wind, boundaryLayer, rain, ocean, chlorophyll: chlInput, surfaceShortwave } = env;
    const chlArr = chlInput ?? (ocean && ocean.biology && ocean.chlorophyll ? ocean.chlorophyll : null);
    advect(pi, u, dt);
    const mix = boundaryLayer ? (boundaryLayer.scalarMixing ?? boundaryLayer.mixing) : null;
    const ustarArr = boundaryLayer ? boundaryLayer.friction : null;
    const kTop = boundaryLayer ? boundaryLayer.kTop : 0;
    const nMix = K - kTop;
    const soilCap = land ? (land.capacity ? land.capacity() : (land.bucketCapacity ?? 300)) : 300;
    for (let i = 0; i < C; i++) {
      const piVal = pi[i];
      for (let k = 0; k < K; k++) {
        colDust[k] = dustNext[k * C + i];
        colSalt[k] = saltNext[k * C + i];
        colBio[k] = bioNext[k * C + i];
        colSmoke[k] = smokeNext[k * C + i];
        if (marineDms) colDms[k] = dmsNext[k * C + i];
      }
      const onLand = !!(landMask && landMask[i]);
      const onIceSheet = !!(iceSheet && iceSheet[i]);
      const onLake = !!(lakeCell && lakeCell[i]);
      const w = wind ? wind[i] : 0;
      const mBot = piVal * dSigma[K - 1] / g;
      if (onLand && !onIceSheet && land) {
        const veg = land.vegetation ? land.vegetation[i] : 0;
        const canopy = land.vegetation ? (land.canopy ? land.canopy[i] : veg) : 0;
        const soilC = land.soilCarbon ? land.soilCarbon[i] : 0;
        const surf = land.surface ? land.surface[i] : 0;
        const soil = land.soil ? land.soil[i] : 0;
        const snow = land.snow ? land.snow[i] : 0;
        const fSnow = Math.max(0, 1 - snow / o.snowMask);
        const fDrySkin = Math.max(0, 1 - surf / o.surfDryCap);
        const soilFill = Math.min(1, Math.max(0, soil / soilCap));
        const wCap = Math.min(w, 15);
        if (w > dustThreshold && fSnow > 0) {
          const wTerm = w * w * (w - dustThreshold);
          const fBare0 = Math.max(0, 1 - veg);
          const fBare = aridAerosolFix ? fBare0 * fBare0 : fBare0;
          const fDry = fDrySkin * Math.max(0, 1 - soil / (dustDryShare * soilCap));
          const eDust = dustEmis * fBare * fDry * fSnow * wTerm;
          colDust[K - 1] += eDust * dt / mBot;
          if (soilC > 0 && fDrySkin > 0) {
            const fHumus = Math.min(1, soilC / o.humusScale);
            const fOpen = Math.max(0, 1 - canopy);
            const eHumus = o.humusEmission * fHumus * fOpen * fDrySkin * fSnow * wTerm;
            colBio[K - 1] += eHumus * dt / mBot;
          }
        }
        if (canopy > 0) {
          const fTempCanopy = Math.min(1.5, Math.max(0.20, (surfaceT[i] - 260.15) / 28));
          const eCanopy = o.bioCanopyEmission * canopy * fTempCanopy * (1 + o.bioCanopyWindGain * wCap);
          colBio[K - 1] += eCanopy * dt / mBot;
        }
        const understory = Math.max(0, veg - canopy);
        if (understory > 0 && fSnow > 0) {
          const fTempGrass = Math.min(1.5, Math.max(0.15, (surfaceT[i] - 268.15) / 25));
          const fMoistGrass = 0.5 + 0.8 * soilFill;
          const eGrass = o.bioEmission * understory * fSnow * fTempGrass * fMoistGrass;
          colBio[K - 1] += eGrass * dt / mBot;
        }
        const fuel = aridAerosolFix ? canopy + 0.15 * understory : canopy + 0.5 * understory;
        if (fuel > 0 && fSnow > 0 && fDrySkin > 0) {
          const fWarm = Math.min(1.5, Math.max(0, (surfaceT[i] - 285.15) / 15));
          const fDryRoot = aridAerosolFix
            ? Math.min(1, Math.max(0, (0.35 - soilFill) / 0.35)) * Math.min(1, soilFill / 0.10)
            : Math.min(1, Math.max(0, (o.smokeSoilThreshold - soilFill) / o.smokeSoilThreshold));
          if (fWarm > 0 && fDryRoot > 0) {
            const eSmoke = o.smokeEmission * fuel * fSnow * fWarm * fDryRoot * fDryRoot * fDrySkin * (0.4 + 0.12 * wCap);
            colSmoke[K - 1] += eSmoke * dt / mBot;
          }
        }
      } else if (!onLand && !onLake && w > 0) {
        const conc = seaIce ? seaIce.concentration[i] : 0;
        const open = Math.max(0, 1 - conc);
        const eSalt = o.saltEmission * open * Math.pow(w, o.saltWindPower);
        colSalt[K - 1] += eSalt * dt / mBot;
        if (marineDms) {
          const chl = chlArr ? Math.max(0.03, chlArr[i]) / o.dmsChlRef : Math.min(1, Math.max(0.12, (293.15 - surfaceT[i]) / 18));
          const swdn = surfaceShortwave ? Math.max(0, surfaceShortwave[i]) : 0;
          const fSun = Math.min(1.5, Math.max(0.05, swdn / 120));
          const fCold = 1 + 0.8 * Math.min(1, Math.max(0, (285.15 - surfaceT[i]) / 12));
          const wCap = Math.min(w, 18);
          const eDms = o.dmsEmission * open * Math.pow(chl, 0.7) * fCold * fSun * wCap * wCap;
          colDms[K - 1] += eDms * dt / mBot;
        }
      }
      if (mix && nMix > 1) {
        let hasMix = false;
        for (let j = 0; j < nMix; j++) {
          const k = kTop + j;
          const mass = piVal * dSigma[k] / g;
          const up = j > 0 ? dt * mix[(k - 1) * C + i] / mass : 0;
          const dn = k < K - 1 ? dt * mix[k * C + i] / mass : 0;
          upper[j] = up; lower[j] = dn;
          if (up > 0 || dn > 0) hasMix = true;
        }
        if (hasMix) {
          solveThomas(nMix, upper, lower, colDust.subarray(kTop, K), gain);
          solveThomas(nMix, upper, lower, colSalt.subarray(kTop, K), gain);
          solveThomas(nMix, upper, lower, colBio.subarray(kTop, K), gain);
          solveThomas(nMix, upper, lower, colSmoke.subarray(kTop, K), gain);
          if (marineDms) solveThomas(nMix, upper, lower, colDms.subarray(kTop, K), gain);
        }
      }
      const ustar = ustarArr ? ustarArr[i] : 0;
      let fallDust = 0, fallSalt = 0, fallBio = 0, fallSmoke = 0, fallDms = 0;
      for (let k = 0; k < K; k++) {
        const idx = k * C + i;
        const mass = piVal * dSigma[k] / g;
        const T = theta[idx] * exnerLayer[idx];
        const rho = piVal * sigmaMid[k] / (R * T);
        const qd = Math.max(0, colDust[k]) + fallDust / mass;
        const qs = Math.max(0, colSalt[k]) + fallSalt / mass;
        const qb = Math.max(0, colBio[k]) + fallBio / mass;
        const qk = Math.max(0, colSmoke[k]) + fallSmoke / mass;
        const vD = k === K - 1 ? o.dustSettle + o.dustDryDep * ustar : o.dustSettle;
        const vS = k === K - 1 ? o.saltSettle + o.saltDryDep * ustar : o.saltSettle;
        const vB = k === K - 1 ? o.bioSettle + o.bioDryDep * ustar : o.bioSettle;
        const vK = k === K - 1 ? o.smokeSettle + o.smokeDryDep * ustar : o.smokeSettle;
        const fD = 1 - Math.exp(-vD * rho * dt / mass);
        const fS = 1 - Math.exp(-vS * rho * dt / mass);
        const fB = 1 - Math.exp(-vB * rho * dt / mass);
        const fK = 1 - Math.exp(-vK * rho * dt / mass);
        fallDust = qd * mass * fD;
        fallSalt = qs * mass * fS;
        fallBio = qb * mass * fB;
        fallSmoke = qk * mass * fK;
        colDust[k] = qd * (1 - fD);
        colSalt[k] = qs * (1 - fS);
        colBio[k] = qb * (1 - fB);
        colSmoke[k] = qk * (1 - fK);
        if (marineDms) {
          const qm = Math.max(0, colDms[k]) + fallDms / mass;
          const vM = k === K - 1 ? o.dmsSettle + o.dmsDryDep * ustar : o.dmsSettle;
          const fM = 1 - Math.exp(-vM * rho * dt / mass);
          fallDms = qm * mass * fM;
          colDms[k] = qm * (1 - fM);
        }
      }
      const stepRain = rain ? Math.max(0, rain[i]) : 0;
      if (stepRain > 0) {
        const keepD = Math.exp(-o.dustScavenge * stepRain);
        const keepS = Math.exp(-o.saltScavenge * stepRain);
        const keepB = Math.exp(-o.bioScavenge * stepRain);
        const keepK = Math.exp(-o.smokeScavenge * stepRain);
        const keepM = marineDms ? Math.exp(-o.dmsScavenge * stepRain) : 1;
        for (let k = 0; k < K; k++) {
          if (sigmaMid[k] >= o.scavengeMinSigma) {
            colDust[k] *= keepD;
            colSalt[k] *= keepS;
            colBio[k] *= keepB;
            colSmoke[k] *= keepK;
            if (marineDms) colDms[k] *= keepM;
          }
        }
      }
      for (let k = 0; k < K; k++) {
        dust[k * C + i] = Math.max(0, colDust[k]);
        salt[k * C + i] = Math.max(0, colSalt[k]);
        bio[k * C + i] = Math.max(0, colBio[k]);
        smoke[k * C + i] = Math.max(0, colSmoke[k]);
        if (marineDms) dms[k * C + i] = Math.max(0, colDms[k]);
      }
      writeOptics(i, piVal);
    }
  }

  function load(savedDust, savedSalt, pi = null, savedBio = null, savedSmoke = null, savedDms = null) {
    if (savedDust && savedDust.length === dust.length) dust.set(savedDust); else dust.fill(0);
    if (savedSalt && savedSalt.length === salt.length) salt.set(savedSalt); else salt.fill(0);
    if (savedBio && savedBio.length === bio.length) bio.set(savedBio); else bio.fill(0);
    if (savedSmoke && savedSmoke.length === smoke.length) smoke.set(savedSmoke); else smoke.fill(0);
    if (marineDms) { if (savedDms && savedDms.length === dms.length) dms.set(savedDms); else dms.fill(0); }
    syncOptics(pi);
  }

  syncOptics(null);
  return { prognostic: true, dust, salt, bio, smoke, ...(marineDms ? { dms, dmsDepth, marineDms: true } : {}), fields, options: o, step, syncOptics, load, update: () => false };
}
