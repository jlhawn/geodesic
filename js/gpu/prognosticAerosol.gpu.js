import { AEROSOL_FIELD, HEIGHT_RANGE } from '../aerosol.module.js';
import { PROGNOSTIC_AEROSOL } from '../physics/prognosticAerosol.module.js';

const x = (v) => { if (!Number.isFinite(v)) throw new Error(`prognostic aerosol constant holds ${v}`); return v.toPrecision(9); };

export function prognosticAerosolKernels(o) {
  const p = { ...PROGNOSTIC_AEROSOL, ...(o.prognosticAerosol || {}) };
  const soilCap = o.vegetation !== false ? (o.rootZoneCapacity ?? 300) : (o.bucketCapacity ?? 150);
  const dmsOn = !!o.marineDms;
  const aridFix = !!o.aridAerosolFix;
  const dustThreshold = aridFix ? 4.5 : p.dustWindThreshold;
  const dustDryShare = aridFix ? 0.35 : p.soilDryShare;
  const dustEmis = aridFix ? p.dustEmission * 2.2 : p.dustEmission;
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
    var outFlow = 0.0; var inFlow = 0.0; var inDust = 0.0; var inSalt = 0.0; var inBio = 0.0; var inSmoke = 0.0;${dmsOn ? ' var inDms = 0.0;' : ''}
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
        inSmoke += amt * PH[PH_SMOKE + row + j];${dmsOn ? '\n        inDms += amt * PH[PH_DMS + row + j];' : ''}
      }
    }
    var fTop = 0.0; if (k > 0) { fTop = D[D_PSD + k * C + i] * dt; }
    var fBot = 0.0; if (k < K - 1) { fBot = D[D_PSD + (k + 1) * C + i] * dt; }
    if (fTop > 0.0) {
      inFlow += fTop;
      inDust += fTop * PH[PH_DUST + idx - C];
      inSalt += fTop * PH[PH_SALT + idx - C];
      inBio += fTop * PH[PH_BIO + idx - C];
      inSmoke += fTop * PH[PH_SMOKE + idx - C];${dmsOn ? '\n      inDms += fTop * PH[PH_DMS + idx - C];' : ''}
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
      inSmoke += amt * PH[PH_SMOKE + idx + C];${dmsOn ? '\n      inDms += amt * PH[PH_DMS + idx + C];' : ''}
    }
    let keep = max(0.0, m0 - outFlow);
    let denom = keep + inFlow;
    if (denom > 0.0) {
      OUT[idx] = max(0.0, (keep * PH[PH_DUST + idx] + inDust) / denom);
      OUT[kc + idx] = max(0.0, (keep * PH[PH_SALT + idx] + inSalt) / denom);
      OUT[2 * kc + idx] = max(0.0, (keep * PH[PH_BIO + idx] + inBio) / denom);
      OUT[3 * kc + idx] = max(0.0, (keep * PH[PH_SMOKE + idx] + inSmoke) / denom);${dmsOn ? '\n      OUT[4 * kc + idx] = max(0.0, (keep * PH[PH_DMS + idx] + inDms) / denom);' : ''}
    } else {
      OUT[idx] = PH[PH_DUST + idx];
      OUT[kc + idx] = PH[PH_SALT + idx];
      OUT[2 * kc + idx] = PH[PH_BIO + idx];
      OUT[3 * kc + idx] = PH[PH_SMOKE + idx];${dmsOn ? '\n      OUT[4 * kc + idx] = PH[PH_DMS + idx];' : ''}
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
  var colSmoke: array<f32, K>;${dmsOn ? '\n  var colDms: array<f32, K>;' : ''}
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    colDust[k] = OUT[idx];
    colSalt[k] = OUT[kc + idx];
    colBio[k] = OUT[2 * kc + idx];
    colSmoke[k] = OUT[3 * kc + idx];${dmsOn ? '\n    colDms[k] = OUT[4 * kc + idx];' : ''}
  }
  let landVal = PH[PH_LAND + i];
  let onLand = landVal > 0.5;
  let onIceSheet = landVal > 1.5;
  let onLake = landVal < -0.5;
  let w = PH[PH_XWIND + i];
  let mBot = pi * LV[L_DS + K - 1] / GRAV;
  if (onLand && !onIceSheet) {
    let veg = select(0.0, PH[PH_VEG + i], VEGETATED);
    let canopy = select(0.0, PH[PH_CANOPY + i], VEGETATED);
    let soilC = select(0.0, PH[PH_SOILC + i], VEGETATED);
    let surf = PH[PH_SURF + i];
    let soil = PH[PH_SOIL + i];
    let snow = PH[PH_SNOW + i];
    let fSnow = max(0.0, 1.0 - snow / ${x(p.snowMask)});
    let fDrySkin = max(0.0, 1.0 - surf / ${x(p.surfDryCap)});
    let soilFill = clamp(soil / ${x(soilCap)}, 0.0, 1.0);
    let wCap = min(w, 15.0);
    if (w > ${x(dustThreshold)} && fSnow > 0.0) {
      let wTerm = w * w * (w - ${x(dustThreshold)});
      ${aridFix ? 'let fBare0 = max(0.0, 1.0 - veg);\n      let fBare = fBare0 * fBare0;' : 'let fBare = max(0.0, 1.0 - veg);'}
      let fDry = fDrySkin * max(0.0, 1.0 - soil / ${x(dustDryShare * soilCap)});
      let eDust = ${x(dustEmis)} * fBare * fDry * fSnow * wTerm;
      colDust[K - 1] += eDust * dt / mBot;
      if (soilC > 0.0 && fDrySkin > 0.0) {
        let fHumus = min(1.0, soilC / ${x(p.humusScale)});
        let fOpen = max(0.0, 1.0 - canopy);
        let eHumus = ${x(p.humusEmission)} * fHumus * fOpen * fDrySkin * fSnow * wTerm;
        colBio[K - 1] += eHumus * dt / mBot;
      }
    }
    if (canopy > 0.0) {
      let fTempCanopy = clamp((IN[S_TS + i] - 260.15) / 28.0, 0.20, 1.5);
      let eCanopy = ${x(p.bioCanopyEmission)} * canopy * fTempCanopy * (1.0 + ${x(p.bioCanopyWindGain)} * wCap);
      colBio[K - 1] += eCanopy * dt / mBot;
    }
    let understory = max(0.0, veg - canopy);
    if (understory > 0.0 && fSnow > 0.0) {
      let fTempGrass = clamp((IN[S_TS + i] - 268.15) / 25.0, 0.15, 1.5);
      let fMoistGrass = 0.5 + 0.8 * soilFill;
      let eGrass = ${x(p.bioEmission)} * understory * fSnow * fTempGrass * fMoistGrass;
      colBio[K - 1] += eGrass * dt / mBot;
    }
    ${aridFix ? 'let fuel = canopy + 0.15 * understory;' : 'let fuel = canopy + 0.5 * understory;'}
    if (fuel > 0.0 && fSnow > 0.0 && fDrySkin > 0.0) {
      let fWarm = clamp((IN[S_TS + i] - 285.15) / 15.0, 0.0, 1.5);
      ${aridFix ? 'let fDryRoot = clamp((0.35 - soilFill) / 0.35, 0.0, 1.0) * min(1.0, soilFill / 0.10);' : `let fDryRoot = clamp((${x(p.smokeSoilThreshold)} - soilFill) / ${x(p.smokeSoilThreshold)}, 0.0, 1.0);`}
      if (fWarm > 0.0 && fDryRoot > 0.0) {
        let eSmoke = ${x(p.smokeEmission)} * fuel * fSnow * fWarm * fDryRoot * fDryRoot * fDrySkin * (0.4 + 0.12 * wCap);
        colSmoke[K - 1] += eSmoke * dt / mBot;
      }
    }
  } else if (!onLand && !onLake && w > 0.0) {
    let open = max(0.0, 1.0 - PH[PH_CONC + i]);
    let eSalt = ${x(p.saltEmission)} * open * pow(w, ${x(p.saltWindPower)});
    colSalt[K - 1] += eSalt * dt / mBot;${dmsOn ? `
    let chl = ${o.oceanBiology ? `max(0.03, PH[PH_CHL + i]) / ${x(p.dmsChlRef)}` : 'clamp((293.15 - IN[S_TS + i]) / 18.0, 0.12, 1.0)'};
    let swdn = max(0.0, PH[PH_SWDN + i]);
    let fSun = clamp(swdn / 120.0, 0.05, 1.5);
    let fCold = 1.0 + 0.8 * clamp((285.15 - IN[S_TS + i]) / 12.0, 0.0, 1.0);
    let wCap = min(w, 18.0);
    let eDms = ${x(p.dmsEmission)} * open * pow(chl, 0.7) * fCold * fSun * wCap * wCap;
    colDms[K - 1] += eDms * dt / mBot;` : ''}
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
      ${solveArr('colSmoke')}${dmsOn ? `\n      ${solveArr('colDms')}` : ''}
    }
  }
  let ustar = PH[PH_USTAR + i];
  var fallDust = 0.0; var fallSalt = 0.0; var fallBio = 0.0; var fallSmoke = 0.0;${dmsOn ? ' var fallDms = 0.0;' : ''}
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
    let T = IN[S_TH + idx] * D[D_EXM + idx];
    let rho = pi * LV[L_SM + k] / (RGAS * T);
    let qd = max(0.0, colDust[k]) + fallDust / mass;
    let qs = max(0.0, colSalt[k]) + fallSalt / mass;
    let qb = max(0.0, colBio[k]) + fallBio / mass;
    let qk = max(0.0, colSmoke[k]) + fallSmoke / mass;
    let vD = select(${x(p.dustSettle)}, ${x(p.dustSettle)} + ${x(p.dustDryDep)} * ustar, k == K - 1);
    let vS = select(${x(p.saltSettle)}, ${x(p.saltSettle)} + ${x(p.saltDryDep)} * ustar, k == K - 1);
    let vB = select(${x(p.bioSettle)}, ${x(p.bioSettle)} + ${x(p.bioDryDep)} * ustar, k == K - 1);
    let vK = select(${x(p.smokeSettle)}, ${x(p.smokeSettle)} + ${x(p.smokeDryDep)} * ustar, k == K - 1);
    let fD = 1.0 - exp(-vD * rho * dt / mass);
    let fS = 1.0 - exp(-vS * rho * dt / mass);
    let fB = 1.0 - exp(-vB * rho * dt / mass);
    let fK = 1.0 - exp(-vK * rho * dt / mass);
    fallDust = qd * mass * fD;
    fallSalt = qs * mass * fS;
    fallBio = qb * mass * fB;
    fallSmoke = qk * mass * fK;
    colDust[k] = qd * (1.0 - fD);
    colSalt[k] = qs * (1.0 - fS);
    colBio[k] = qb * (1.0 - fB);
    colSmoke[k] = qk * (1.0 - fK);${dmsOn ? `
    let qm = max(0.0, colDms[k]) + fallDms / mass;
    let vM = select(${x(p.dmsSettle)}, ${x(p.dmsSettle)} + ${x(p.dmsDryDep)} * ustar, k == K - 1);
    let fM = 1.0 - exp(-vM * rho * dt / mass);
    fallDms = qm * mass * fM;
    colDms[k] = qm * (1.0 - fM);` : ''}
  }
  let stepRain = max(0.0, PH[PH_STEPRAIN + i]);
  if (stepRain > 0.0) {
    let keepD = exp(-${x(p.dustScavenge)} * stepRain);
    let keepS = exp(-${x(p.saltScavenge)} * stepRain);
    let keepB = exp(-${x(p.bioScavenge)} * stepRain);
    let keepK = exp(-${x(p.smokeScavenge)} * stepRain);${dmsOn ? `\n    let keepM = exp(-${x(p.dmsScavenge)} * stepRain);` : ''}
    for (var k = 0; k < K; k++) {
      if (LV[L_SM + k] >= ${x(p.scavengeMinSigma)}) {
        colDust[k] *= keepD;
        colSalt[k] *= keepS;
        colBio[k] *= keepB;
        colSmoke[k] *= keepK;${dmsOn ? '\n        colDms[k] *= keepM;' : ''}
      }
    }
  }
  let bottom = (K - 1) * C + i;
  let surface = D[D_GEO + bottom] + LV[L_GABS + K - 1] - CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom]);
  var dustMass = 0.0; var dustZ = 0.0; var saltMass = 0.0; var saltZ = 0.0; var bioMass = 0.0; var bioZ = 0.0; var smokeMass = 0.0; var smokeZ = 0.0;${dmsOn ? ' var dmsMass = 0.0; var dmsZ = 0.0;' : ''}
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let dOut = max(0.0, colDust[k]);
    let sOut = max(0.0, colSalt[k]);
    let bOut = max(0.0, colBio[k]);
    let kOut = max(0.0, colSmoke[k]);${dmsOn ? '\n    let mOut = max(0.0, colDms[k]);' : ''}
    PH[PH_DUST + idx] = dOut;
    PH[PH_SALT + idx] = sOut;
    PH[PH_BIO + idx] = bOut;
    PH[PH_SMOKE + idx] = kOut;${dmsOn ? '\n    PH[PH_DMS + idx] = mOut;' : ''}
    let mass = pi * LV[L_DS + k] / GRAV;
    let zKm = max(0.0, (D[D_GEO + idx] + LV[L_GABS + k] - surface) / (1000.0 * GRAV));
    let dm = mass * dOut; let sm = mass * sOut; let bm = mass * bOut; let km = mass * kOut;${dmsOn ? ' let mm = mass * mOut;' : ''}
    dustMass += dm; dustZ += dm * zKm;
    saltMass += sm; saltZ += sm * zKm;
    bioMass += bm; bioZ += bm * zKm;
    smokeMass += km; smokeZ += km * zKm;${dmsOn ? '\n    dmsMass += mm; dmsZ += mm * zKm;' : ''}
  }
  let tauDust = ${x(p.dustMec)} * dustMass;
  let tauSalt = ${x(p.saltMec)} * saltMass;
  let tauBio = ${x(p.bioMec)} * bioMass;
  let tauSmoke = ${x(p.smokeMec)} * smokeMass;${dmsOn ? `\n  let tauDms = ${x(p.dmsMec)} * dmsMass;` : ''}
  let hDust = clamp(select(1.5, dustZ / dustMass, dustMass > 1e-12), ${x(HEIGHT_RANGE[0])}, ${x(HEIGHT_RANGE[1])});
  let hSalt = clamp(select(0.8, saltZ / saltMass, saltMass > 1e-12), ${x(HEIGHT_RANGE[0])}, ${x(HEIGHT_RANGE[1])});
  let hBio = clamp(select(1.6, bioZ / bioMass, bioMass > 1e-12), ${x(HEIGHT_RANGE[0])}, ${x(HEIGHT_RANGE[1])});
  let hSmoke = clamp(select(2.0, smokeZ / smokeMass, smokeMass > 1e-12), ${x(HEIGHT_RANGE[0])}, ${x(HEIGHT_RANGE[1])});${dmsOn ? `\n  let hDms = clamp(select(1.0, dmsZ / dmsMass, dmsMass > 1e-12), ${x(HEIGHT_RANGE[0])}, ${x(HEIGHT_RANGE[1])});` : ''}
  let fineDustTau = ${x(p.dustFineShare)} * tauDust;
  let fineTau = fineDustTau + tauBio + tauSmoke${dmsOn ? ' + tauDms' : ''};
  let coarseDustTau = ${x(1 - p.dustFineShare)} * tauDust;
  let coarseTau = coarseDustTau + tauSalt;${dmsOn ? '\n  PH[PH_DMSTAU + i] = tauDms;' : ''}
  PH[PH_AER + ${AEROSOL_FIELD.fineDepth} * C + i] = fineTau;
  PH[PH_AER + ${AEROSOL_FIELD.coarseDepth} * C + i] = coarseTau;
  PH[PH_AER + ${AEROSOL_FIELD.fineAbsorption} * C + i] = select(${x(p.bioAbs)}, (fineDustTau * ${x(p.dustFineAbs)} + tauBio * ${x(p.bioAbs)} + tauSmoke * ${x(p.smokeAbs)}${dmsOn ? ` + tauDms * ${x(p.dmsAbs)}` : ''}) / fineTau, fineTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.coarseAbsorption} * C + i] = select(${x(p.saltAbs)}, (coarseDustTau * ${x(p.dustCoarseAbs)} + tauSalt * ${x(p.saltAbs)}) / coarseTau, coarseTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.fineAsymmetry} * C + i] = select(${x(p.bioAsy)}, (fineDustTau * ${x(p.dustFineAsy)} + tauBio * ${x(p.bioAsy)} + tauSmoke * ${x(p.smokeAsy)}${dmsOn ? ` + tauDms * ${x(p.dmsAsy)}` : ''}) / fineTau, fineTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.coarseAsymmetry} * C + i] = select(${x(p.saltAsy)}, (coarseDustTau * ${x(p.dustCoarseAsy)} + tauSalt * ${x(p.saltAsy)}) / coarseTau, coarseTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.fineHeight} * C + i] = select(hBio, (fineDustTau * hDust + tauBio * hBio + tauSmoke * hSmoke${dmsOn ? ' + tauDms * hDms' : ''}) / fineTau, fineTau > 1e-9);
  PH[PH_AER + ${AEROSOL_FIELD.coarseHeight} * C + i] = select(hSalt, (coarseDustTau * hDust + tauSalt * hSalt) / coarseTau, coarseTau > 1e-9);
}`;
  return { aerosolAdvect, aerosolColumn };
}
