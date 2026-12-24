import { AEROSOL_FIELD, HEIGHT_RANGE } from '../aerosol.module.js';
import { PROGNOSTIC_AEROSOL } from '../physics/prognosticAerosol.module.js';

const x = (v) => { if (!Number.isFinite(v)) throw new Error(`prognostic aerosol constant holds ${v}`); return v.toPrecision(9); };

export function prognosticAerosolKernels(o) {
  const p = { ...PROGNOSTIC_AEROSOL, ...(o.prognosticAerosol || {}) };
  const soilCap = o.vegetation !== false ? (o.rootZoneCapacity ?? 300) : (o.bucketCapacity ?? 150);
  const aerosolAdvect = `
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let dt = P[0];
  let area = MF[F_AREA + i];
  let nEdges = MI[NEC + i];
  let edgeBase = MAXE * i;
  let piHere = IN[S_PI + i];
  let kc = K * C;
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let ds = LV[L_DS + k];
    let m0 = piHere * ds;
    var outFlow = 0.0; var inFlow = 0.0; var inDust = 0.0; var inSalt = 0.0; var inBio = 0.0;
    let row = k * C; let uRow = k * E;
    for (var m = 0; m < MAXE; m++) {
      if (m >= nEdges) { break; }
      let slot = edgeBase + m;
      let e = MI[EOC + slot];
      let j = MI[COC + slot];
      let uOut = f32(MI[ESC + slot]) * IN[S_U + uRow + e];
      let flux = 0.5 * (piHere + IN[S_PI + j]) * uOut * MF[F_DV + e] / area * ds * dt;
      if (flux > 0.0) {
        outFlow += flux;
      } else if (flux < 0.0) {
        let amt = -flux;
        inFlow += amt;
        inDust += amt * PH[PH_DUST + row + j];
        inSalt += amt * PH[PH_SALT + row + j];
        inBio += amt * PH[PH_BIO + row + j];
      }
    }
    var fTop = 0.0; if (k > 0) { fTop = D[D_PSD + k * C + i] * dt; }
    var fBot = 0.0; if (k < K - 1) { fBot = D[D_PSD + (k + 1) * C + i] * dt; }
    if (fTop > 0.0) {
      inFlow += fTop;
      inDust += fTop * PH[PH_DUST + idx - C];
      inSalt += fTop * PH[PH_SALT + idx - C];
      inBio += fTop * PH[PH_BIO + idx - C];
    } else if (fTop < 0.0) {
      outFlow += -fTop;
    }
    if (fBot > 0.0) {
      outFlow += fBot;
    } else if (fBot < 0.0) {
      let amt = -fBot;
      inFlow += amt;
      inDust += amt * PH[PH_DUST + idx + C];
      inSalt += amt * PH[PH_SALT + idx + C];
      inBio += amt * PH[PH_BIO + idx + C];
    }
    let keep = max(0.0, m0 - outFlow);
    let denom = keep + inFlow;
    if (denom > 0.0) {
      OUT[idx] = max(0.0, (keep * PH[PH_DUST + idx] + inDust) / denom);
      OUT[kc + idx] = max(0.0, (keep * PH[PH_SALT + idx] + inSalt) / denom);
      OUT[2 * kc + idx] = max(0.0, (keep * PH[PH_BIO + idx] + inBio) / denom);
    } else {
      OUT[idx] = PH[PH_DUST + idx];
      OUT[kc + idx] = PH[PH_SALT + idx];
      OUT[2 * kc + idx] = PH[PH_BIO + idx];
    }
  }
}`;

  const solveArr = (arr) => `{
      var gain: array<f32, K>;
      var denominator = 1.0 + upper[0] + lower[0];
      var gainBelow = -lower[0] / denominator;
      var rhsBelow = ${arr}[KTOP] / denominator;
      gain[0] = gainBelow; ${arr}[KTOP] = rhsBelow;
      for (var j = 1; j < nMix; j++) {
        denominator = 1.0 + upper[j] + lower[j] + upper[j] * gainBelow;
        gainBelow = -lower[j] / denominator;
        rhsBelow = (${arr}[KTOP + j] + upper[j] * rhsBelow) / denominator;
        gain[j] = gainBelow; ${arr}[KTOP + j] = rhsBelow;
      }
      var next = rhsBelow;
      for (var m = 0; m < nMix - 1; m++) {
        let j = nMix - 2 - m;
        next = ${arr}[KTOP + j] - gain[j] * next;
        ${arr}[KTOP + j] = next;
      }
    }`;

  const aerosolColumn = `
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let dt = P[0];
  let pi = IN[S_PI + i];
  let kc = K * C;
  var colDust: array<f32, K>;
  var colSalt: array<f32, K>;
  var colBio: array<f32, K>;
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    colDust[k] = OUT[idx];
    colSalt[k] = OUT[kc + idx];
    colBio[k] = OUT[2 * kc + idx];
  }
  let landVal = PH[PH_LAND + i];
  let onLand = landVal > 0.5;
  let onIceSheet = landVal > 1.5;
  let onLake = landVal < -0.5;
  let w = PH[PH_XWIND + i];
  let mBot = pi * LV[L_DS + K - 1] / GRAV;
  if (onLand && !onIceSheet) {
    let veg = select(0.0, PH[PH_VEG + i], VEGETATED);
    let surf = PH[PH_SURF + i];
    let soil = PH[PH_SOIL + i];
    let snow = PH[PH_SNOW + i];
    let fSnow = max(0.0, 1.0 - snow / ${x(p.snowMask)});
    if (w > ${x(p.dustWindThreshold)}) {
      let fBare = max(0.0, 1.0 - veg);
      let fDry = max(0.0, 1.0 - surf / ${x(p.surfDryCap)}) * max(0.0, 1.0 - soil / ${x(p.soilDryShare * soilCap)});
      let eDust = ${x(p.dustEmission)} * fBare * fDry * fSnow * w * w * (w - ${x(p.dustWindThreshold)});
      colDust[K - 1] += eDust * dt / mBot;
    }
    if (veg > 0.0 && fSnow > 0.0) {
      let fTemp = clamp((IN[S_TS + i] - 268.15) / 25.0, 0.15, 1.5);
      let eBio = ${x(p.bioEmission)} * veg * fSnow * fTemp;
      colBio[K - 1] += eBio * dt / mBot;
    }
  } else if (!onLand && !onLake && w > 0.0) {
    let open = max(0.0, 1.0 - PH[PH_CONC + i]);
    let eSalt = ${x(p.saltEmission)} * open * pow(w, ${x(p.saltWindPower)});
    colSalt[K - 1] += eSalt * dt / mBot;
  }
  let nMix = K - KTOP;
  if (nMix > 1) {
    var upper: array<f32, K>;
    var lower: array<f32, K>;
    var hasMix = false;
    for (var j = 0; j < nMix; j++) {
      let k = KTOP + j;
      let mass = pi * LV[L_DS + k] / GRAV;
      var up = 0.0; if (j > 0) { up = dt * PH[PH_MIXS + (k - 1) * C + i] / mass; }
      var dn = 0.0; if (k < K - 1) { dn = dt * PH[PH_MIXS + k * C + i] / mass; }
      upper[j] = up; lower[j] = dn;
      if (up > 0.0 || dn > 0.0) { hasMix = true; }
    }
    if (hasMix) {
      ${solveArr('colDust')}
      ${solveArr('colSalt')}
      ${solveArr('colBio')}
    }
  }
  let ustar = PH[PH_USTAR + i];
  var fallDust = 0.0; var fallSalt = 0.0; var fallBio = 0.0;
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
    let T = IN[S_TH + idx] * D[D_EXM + idx];
    let rho = pi * LV[L_SM + k] / (RGAS * T);
    let qd = max(0.0, colDust[k]) + fallDust / mass;
    let qs = max(0.0, colSalt[k]) + fallSalt / mass;
    let qb = max(0.0, colBio[k]) + fallBio / mass;
    let vD = select(${x(p.dustSettle)}, ${x(p.dustSettle)} + ${x(p.dustDryDep)} * ustar, k == K - 1);
    let vS = select(${x(p.saltSettle)}, ${x(p.saltSettle)} + ${x(p.saltDryDep)} * ustar, k == K - 1);
    let vB = select(${x(p.bioSettle)}, ${x(p.bioSettle)} + ${x(p.bioDryDep)} * ustar, k == K - 1);
    let fD = 1.0 - exp(-vD * rho * dt / mass);
    let fS = 1.0 - exp(-vS * rho * dt / mass);
    let fB = 1.0 - exp(-vB * rho * dt / mass);
    fallDust = qd * mass * fD;
    fallSalt = qs * mass * fS;
    fallBio = qb * mass * fB;
    colDust[k] = qd * (1.0 - fD);
    colSalt[k] = qs * (1.0 - fS);
    colBio[k] = qb * (1.0 - fB);
  }
  let stepRain = max(0.0, PH[PH_STEPRAIN + i]);
  if (stepRain > 0.0) {
    let keepD = exp(-${x(p.dustScavenge)} * stepRain);
    let keepS = exp(-${x(p.saltScavenge)} * stepRain);
    let keepB = exp(-${x(p.bioScavenge)} * stepRain);
    for (var k = 0; k < K; k++) {
      if (LV[L_SM + k] >= ${x(p.scavengeMinSigma)}) {
        colDust[k] *= keepD;
        colSalt[k] *= keepS;
        colBio[k] *= keepB;
      }
    }
  }
  let bottom = (K - 1) * C + i;
  let surface = D[D_GEO + bottom] + LV[L_GABS + K - 1] - CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom]);
  var dustMass = 0.0; var dustZ = 0.0; var saltMass = 0.0; var saltZ = 0.0; var bioMass = 0.0; var bioZ = 0.0;
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let dOut = max(0.0, colDust[k]);
    let sOut = max(0.0, colSalt[k]);
    let bOut = max(0.0, colBio[k]);
    PH[PH_DUST + idx] = dOut;
    PH[PH_SALT + idx] = sOut;
    PH[PH_BIO + idx] = bOut;
    let mass = pi * LV[L_DS + k] / GRAV;
    let zKm = max(0.0, (D[D_GEO + idx] + LV[L_GABS + k] - surface) / (1000.0 * GRAV));
    let dm = mass * dOut; let sm = mass * sOut; let bm = mass * bOut;
    dustMass += dm; dustZ += dm * zKm;
    saltMass += sm; saltZ += sm * zKm;
    bioMass += bm; bioZ += bm * zKm;
  }
  let tauDust = ${x(p.dustMec)} * dustMass;
  let tauSalt = ${x(p.saltMec)} * saltMass;
  let tauBio = ${x(p.bioMec)} * bioMass;
  let hDust = clamp(select(1.5, dustZ / dustMass, dustMass > 1e-12), ${x(HEIGHT_RANGE[0])}, ${x(HEIGHT_RANGE[1])});
  let hSalt = clamp(select(0.8, saltZ / saltMass, saltMass > 1e-12), ${x(HEIGHT_RANGE[0])}, ${x(HEIGHT_RANGE[1])});
  let hBio = clamp(select(1.6, bioZ / bioMass, bioMass > 1e-12), ${x(HEIGHT_RANGE[0])}, ${x(HEIGHT_RANGE[1])});
  let fineDustTau = ${x(p.dustFineShare)} * tauDust;
  let fineTau = fineDustTau + tauBio;
  let coarseDustTau = ${x(1 - p.dustFineShare)} * tauDust;
  let coarseTau = coarseDustTau + tauSalt;
  PH[PH_AER + ${AEROSOL_FIELD.fineDepth} * C + i] = fineTau;
  PH[PH_AER + ${AEROSOL_FIELD.coarseDepth} * C + i] = coarseTau;
  PH[PH_AER + ${AEROSOL_FIELD.fineAbsorption} * C + i] = select(${x(p.bioAbs)}, (fineDustTau * ${x(p.dustFineAbs)} + tauBio * ${x(p.bioAbs)}) / fineTau, fineTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.coarseAbsorption} * C + i] = select(${x(p.saltAbs)}, (coarseDustTau * ${x(p.dustCoarseAbs)} + tauSalt * ${x(p.saltAbs)}) / coarseTau, coarseTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.fineAsymmetry} * C + i] = select(${x(p.bioAsy)}, (fineDustTau * ${x(p.dustFineAsy)} + tauBio * ${x(p.bioAsy)}) / fineTau, fineTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.coarseAsymmetry} * C + i] = select(${x(p.saltAsy)}, (coarseDustTau * ${x(p.dustCoarseAsy)} + tauSalt * ${x(p.saltAsy)}) / coarseTau, coarseTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.fineHeight} * C + i] = select(hBio, (fineDustTau * hDust + tauBio * hBio) / fineTau, fineTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.coarseHeight} * C + i] = select(hSalt, (coarseDustTau * hDust + tauSalt * hSalt) / coarseTau, coarseTau > 1e-9);
}`;
  return { aerosolAdvect, aerosolColumn };
}
