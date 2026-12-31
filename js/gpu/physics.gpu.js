import { MINIMUM_CONCENTRATION, MINIMUM_VOLUME, MELTING_POINT, COVER_GRAIN, seaIceRemoval, ICE_LIGHT, pondedIceAlbedo, iceExchangeOptions, MELT_PONDS, MELT_PONDS_V2, ICE_ITD_BOUNDS } from '../physics/ice.module.js';
import { MID_MONTH_DAY_OF_YEAR, DAY_OF_YEAR_AT_ZERO, YEAR as CALENDAR_YEAR } from '../monthCalendar.module.js';
import { DARKENING_WETNESS, TRACE_SNOW, LLOYD_TAYLOR, MIAMI, CANOPY_INTERCEPTION, startPlaceholders } from '../physics/land.module.js';
import { MIXED_LAYER_DEFAULTS, DYCOMS_LONGWAVE } from '../physics/mixedLayer.module.js';
import { DEFAULT_SHORTWAVE, DECK_CLOUD_LEVELS, UNDECIDED, VISIBLE_PATH, TRACE_CHAIN_FLOOR, REFERENCE_PRESSURE, REFERENCE_RESISTANCE, ICE_EC_RATIO, ICE_EC_MAX, LW_ICE_SCATTERING, lognormalNodes } from '../physics/radiation.module.js';
import { VIRTUAL_FACTOR } from '../dynamics/sigmaCore.module.js';
import { CLEAR_AIR, DECK_OPEN, DECK_CLOSED, CUMULUS_FLOOR, CUMULUS_TRACE, DEEP_REFERENCE, DEEP_CLOUD_DEPTH, IFS_ENTRAINMENT, TEST_PARCEL, DEPARTURE, IFS_PRECIPITATION, RETIRED_OPTIONS, FUSION_HEAT, DEPOSITION, DEPOSITION_INP, BECHTOLD, SOURCE_EXCESS, KESSLER_EVAPORATION, CONVECTIVE_KESSLER, MID_LEVEL, RAIN_COVER_FLOOR, CIRRUS_FALL_FLOOR, SUNDQVIST_LCRIT, fogConstants, rainCeilingHumidity } from '../physics/moist.module.js';
import { ENTRAINMENT_DEFAULTS, CLOUD_TOP_DEFAULTS, DIAGNOSE_FIRST } from '../physics/boundaryLayer.module.js';
import { LONGWAVE_TABLE as DEFAULT_LONGWAVE_TABLE, LONGWAVE_CONSTANTS, GAS_MOLAR, longwaveCores, LONGWAVE_CORES, CORE_EDGES, CORE_FACTOR_POINTS, coreFactors } from '../physics/longwave.module.js';
import { OZONE_GRID, OZONE_PROFILES } from '../physics/ozoneTable.module.js';
import { SUMMER_DAY } from '../physics/ozone.module.js';
import { OZONE_SHARES, OZONE_COEFFICIENTS, VISIBLE_VAPOR, VAPOR_COEFFICIENTS, VAPOR_WEIGHTS, OXYGEN, CO2_COEFFICIENT, STP_DEPTH, OZONE_CM_ATM, SCALING_PRESSURE, SCALING_EXPONENT, NEAR_INFRARED_BANDS, NEAR_INFRARED_P_REF, NEAR_INFRARED_MOLAR, VISIBLE_VAPOR_BANDS } from '../physics/shortwaveGases.module.js';
import { exchangeConstants, EXCHANGE_WGSL, EXCHANGE_TWO_TILE_WGSL } from './exchange.gpu.js';
import { EXCHANGE_DEFAULTS } from '../physics/exchange.module.js';
import { SKIN, SEA_RHO_CP } from '../physics/skin.module.js';
import { layeredKernel, LAYERED_SLOTS } from './layered.gpu.js';
import { soilConstants, soilStep, SOIL_SKIN } from './soil.gpu.js';
import { AEROSOL_PHASE_SCALE, PROGNOSTIC_PHASE_SCALE, SALT_ABSORPTION_FLOOR, DUST_COARSE_ABSORPTION, TWOMEY_DROPLET, DMS_TWOMEY } from '../aerosol.module.js';
import { aerosolConstants, aerosolLight, macProfiles, macGasAbove } from './aerosol.gpu.js';

/*
 * The column physics of the model as WGSL, one thread per column (or per
 * edge for momentum mixing), sharing the core's bindings and layouts:
 * the three-band gray radiation with clouds, the stratocumulus deck
 * (the EIS fit or the mixed-layer model) and the zenith/diffuse
 * surface reflection, bulk surface fluxes, the zero-layer sea ice and
 * its concentration, the boundary-layer diagnosis, and the adjustment
 * phase — boundary-layer mixing by the implicit tridiagonal solve,
 * saturation adjustment, the shallow and deep convective plume,
 * autoconversion and the rain's fall, the filler and the dry convective adjustment. Each is a line-by-line port of the JavaScript module it
 * names; the physics reads the Exner ratios the last RK4 stage left in
 * the diagnostic buffer, as the CPU does, and the adjustment
 * re-diagnoses the column first. The adjustment is three kernels
 * (ADJUST_KERNELS): the mixing and first saturation, the plumes, and the
 * rest, which takes the plume's rain from PH's CU fields. The cloud water's shortwave absorption
 * sits behind the constant CLOUD_SW, in the two-stream and in a pass of
 * its own for the mixed layer's sunlight, so that with
 * cloudSolarAbsorption 0 the kernel compiles to the purely scattering
 * one bit for bit: the shader compiler reassociates, and sharing terms
 * between the two changes the rounding.
 */
const skinConstants = (o) => `const WARM_LAYER: bool = ${!!o.warmLayer}; const COOL_SKIN: bool = ${!!o.coolSkin}; const WL_D: f32 = ${o.warmLayerDepth}; const WL_NU: f32 = ${o.warmLayerProfile}; const WL_LA: f32 = ${o.warmLayerLangmuir}; const WL_CAP: f32 = ${o.warmLayerCap};
const WL_R: f32 = ${o.skinLight[0]}; const WL_Z1: f32 = ${o.skinLight[1]}; const WL_Z2: f32 = ${o.skinLight[2]}; const SEA_RHOCP: f32 = ${SEA_RHO_CP}; const SEA_RHO: f32 = ${SKIN.waterDensity};
const SKIN_KARMAN: f32 = ${SKIN.karman}; const SKIN_GRAV: f32 = ${SKIN.gravity}; const SKIN_NU: f32 = ${SKIN.viscosity}; const SKIN_K: f32 = ${SKIN.conductivity}; const SKIN_USTAR_FLOOR: f32 = ${SKIN.ustarFloor}; const SKIN_FIRST_DEPTH: f32 = ${SKIN.firstDepth}; const SKIN_MAX_DEPTH: f32 = ${SKIN.maxDepth}; const SKIN_COOL_CAP: f32 = ${SKIN.coolCap};
const SKIN_BIGC: f32 = ${16 * SKIN.gravity * SKIN.specificHeat * (SKIN.waterDensity * SKIN.viscosity) ** 3 / (SKIN.conductivity * SKIN.conductivity)};
`;

/*
 * The sea's skin (physics/skin.module.js, the CPU's createSkin): skinAdded
 * gives the atmosphere T_slab + s ΔT_w − ΔT_c over open water, and
 * skinStep advances PH_WARM and PH_COOL after the slab's own update, or
 * clears both where the cell had or now has ice.
 */
export const SKIN_WGSL = `fn skinExpansion(t: f32) -> f32 { return max(1e-5, 2.1e-5 * pow(max(0.01, t - 273.15 + 3.2), 0.79)); }
fn skinAdded(i: i32, onLand: bool, ice: f32, t: f32) -> f32 {
  if (onLand || ice > 0.0) { return t; }
  var warm = 0.0;
  if (WARM_LAYER) {
    let h0 = PH[PH_CAP + i] / SEA_RHOCP; let d = min(WL_D, h0);
    warm = (1.0 - WL_NU * d / ((WL_NU + 1.0) * h0)) * PH[PH_WARM + i];
  }
  return t + warm - PH[PH_COOL + i];
}
fn skinStep(i: i32, iceBefore: f32, iceAfter: f32, nonSolar: f32, solar: f32, ustarAir: f32, rhoAir: f32, slabT: f32, capacity: f32, dt: f32) {
  if (iceBefore > 0.0 || iceAfter > 0.0) { PH[PH_WARM + i] = 0.0; PH[PH_COOL + i] = 0.0; return; }
  let alpha = skinExpansion(slabT);
  let usw = max(SKIN_USTAR_FLOOR, ustarAir * sqrt(rhoAir / SEA_RHO));
  if (WARM_LAYER) {
    let d = min(WL_D, capacity / SEA_RHOCP);
    let wlFlux = nonSolar + (1.0 - (WL_R * exp(-d / WL_Z1) + (1.0 - WL_R) * exp(-d / WL_Z2))) * solar;
    let wlZeta = d * SKIN_KARMAN * SKIN_GRAV * alpha * wlFlux / (SEA_RHOCP * usw * usw * usw);
    var wlPhi = 1.0;
    if (wlZeta >= 0.0) { wlPhi = 1.0 + (5.0 * wlZeta + 4.0 * wlZeta * wlZeta) / (1.0 + 3.0 * wlZeta + 0.25 * wlZeta * wlZeta); } else { wlPhi = 1.0 / sqrt(1.0 - 16.0 * wlZeta); }
    let wlNext = (PH[PH_WARM + i] + dt * wlFlux * (WL_NU + 1.0) / (WL_NU * d * SEA_RHOCP)) / (1.0 + dt * (WL_NU + 1.0) * SKIN_KARMAN * usw * WL_LA / (d * wlPhi));
    PH[PH_WARM + i] = min(WL_CAP, max(0.0, wlNext));
  }
  if (COOL_SKIN) {
    let ua = max(SKIN_USTAR_FLOOR, ustarAir);
    let csBig = SKIN_BIGC / (rhoAir * rhoAir);
    var csDelta = SKIN_FIRST_DEPTH; var csLoss = 0.0;
    for (var n = 0; n < 2; n++) {
      let csShare = 0.065 + 11.0 * csDelta - 6.6e-5 / csDelta * (1.0 - exp(-csDelta / 8e-4));
      csLoss = -(nonSolar + csShare * solar);
      var csLambda = 6.0;
      if (alpha * csLoss > 0.0) { csLambda = 6.0 / pow(1.0 + pow(csBig * alpha * csLoss / (ua * ua * ua * ua), 0.75), 1.0 / 3.0); }
      csDelta = min(SKIN_MAX_DEPTH, csLambda * SKIN_NU / usw);
    }
    PH[PH_COOL + i] = min(SKIN_COOL_CAP, max(0.0, csLoss * csDelta / SKIN_K));
  }
}
`;

const NIR_SHIELDED_STUB = `fn nirShielded(i: i32, pi: f32, magnification: f32, top: i32, shieldAt: i32) -> vec4<f32> { return vec4<f32>(0.0, 0.0, 0.0, 0.0); }
`;

// nearInfrared 'bands' (js/physics/shortwaveGases.module.js's nearInfraredBands) unrolled, every band's
// terms summed in scalars: solarGases's per-layer shares, nirBandsColumn's column total and the
// reflected beam's climb in nearInfraredUpward, which takes the beam's magnification as down.x.
function nearInfraredWgsl(o) {
  const mixing = { co2: o.carbonDioxide * NEAR_INFRARED_MOLAR.co2, ch4: o.methane * NEAR_INFRARED_MOLAR.ch4, o2: OXYGEN.mixingRatio * NEAR_INFRARED_MOLAR.o2 };
  const x = (v) => { if (!Number.isFinite(v)) throw new Error(`the near-infrared table holds ${v}`); return v.toPrecision(9); };
  const gasesOf = (band) => Object.entries(band.gases).map(([gas, par], g) => ({ gas, par, g, self: gas === 'h2o' && par.self > 0, w0: 1 - par.w.reduce((a, b) => a + b, 0) }));
  const increments = (band) => gasesOf(band).map(({ gas, par, g, self }) => [`let v${g} = log(sqrt(a.p2 + ${x(par.pD * par.pD)}) / ${x(NEAR_INFRARED_P_REF)});`,
    ...par.k.map((k, j) => `let d${g}_${j} = ${x(k)} * ${gas === 'h2o' ? 'a.vapour' : `${x(mixing[gas])} * a.dry`} * exp(${x(par.n[j])} * v${g} + ${x(par.t[j])} * a.dT);`),
    ...(self ? [`let d${g}_s = ${x(par.self)} * a.vapourE * exp(${x(par.selfT)} * a.lnT);`] : [])].join(' ')).join(' ');
  const names = (band) => gasesOf(band).flatMap(({ par, g, self }) => [...par.k.map((_, j) => `${g}_${j}`), ...(self ? [`${g}_s`] : [])]);
  const declare = (band, prefix) => names(band).map((n) => `var ${prefix}${n} = 0.0;`).join(' ');
  const add = (band, prefix) => names(band).map((n) => `${prefix}${n} += d${n};`).join(' ');
  const vapour = (gas, t) => (gas === 'h2o' ? `(1.0 - VAPOR_ABS * (1.0 - (${t})))` : `(${t})`);
  const down = (band, m) => gasesOf(band).map(({ gas, par, g, self, w0 }) => vapour(gas, [self ? `${x(w0)} * exp(-${m} * s${g}_s)` : x(w0),
    ...par.w.map((w, j) => `${x(w)} * exp(-${m} * (s${g}_${j}${self ? ` + s${g}_s` : ''}))`)].join(' + '))).join(' * ');
  const up = (band, m, s) => gasesOf(band).map(({ gas, par, g, self, w0 }) => vapour(gas, [self ? `${x(w0)} * exp(-(${m} * c${g}_s + DIFFUSE_PATH * (c${g}_s - ${s(`${g}_s`)})))` : x(w0),
    ...par.w.map((w, j) => `${x(w)} * exp(-(${m} * (c${g}_${j}${self ? ` + c${g}_s` : ''}) + DIFFUSE_PATH * (c${g}_${j} - ${s(`${g}_${j}`)}${self ? ` + c${g}_s - ${s(`${g}_s`)}` : ''})))`)].join(' + '))).join(' * ');
  const sums = (band, prefix) => `${declare(band, prefix)}
    for (var k = 0; k < K; k++) { let a = nirAir(i, k, pi); ${increments(band)} ${add(band, prefix)} }`;
  const through = (band, X) => gasesOf(band).map(({ gas, par, g, self, w0 }) => vapour(gas, [self ? `${x(w0)} * exp(-(${X(`${g}_s`)}))` : x(w0),
    ...par.w.map((w, j) => `${x(w)} * exp(-(${X(`${g}_${j}`)}${self ? ` + ${X(`${g}_s`)}` : ''}))`)].join(' + '))).join(' * ');
  const shielded = o.vaporShielding !== 'cloudTop' ? NIR_SHIELDED_STUB : `fn nirShielded(i: i32, pi: f32, magnification: f32, top: i32, shieldAt: i32) -> vec4<f32> {
  var shieldA: array<f32, K>; var shieldB: array<f32, K>; var sums = vec4<f32>(0.0, 0.0, 0.0, 0.0);
${NEAR_INFRARED_BANDS.map((band) => `  {
    ${declare(band, 'c')} ${declare(band, 't')}
    for (var k = 0; k < K; k++) { let a = nirAir(i, k, pi); ${increments(band)} ${add(band, 'c')} if (k < top) { ${add(band, 't')} } }
    ${declare(band, 's')}
    var passedTop = 0.0; var tripTop = 0.0; var passedBefore = 1.0; var tripBefore = 1.0; var reflectedBefore = 1.0;
    for (var l = 0; l <= K; l++) {
      if (l > 0) { let a = nirAir(i, l - 1, pi); ${increments(band)} ${add(band, 's')} }
      if (l >= top) {
        let passed = ${through(band, (n) => `magnification * t${n} + DIFFUSE_PATH * (s${n} - t${n})`)};
        let trip = ${through(band, (n) => `magnification * t${n} + DIFFUSE_PATH * (2.0 * c${n} - t${n} - s${n})`)};
        if (l == top) { passedTop = passed; tripTop = trip; }
        if (l > top) { shieldA[l - 1] += ${x(band.share)} * (passedBefore - passed); shieldB[l - 1] += ${x(band.share)} * (trip - tripBefore); }
        passedBefore = passed; tripBefore = trip;
      }
      if (l <= top) {
        let reflected = ${through(band, (n) => `magnification * t${n} + DIFFUSE_PATH * (t${n} - s${n})`)};
        if (l > 0) { shieldA[l - 1] += ${x(band.share)} * (reflected - reflectedBefore); }
        reflectedBefore = reflected;
      }
    }
    let straight = ${through(band, (n) => `magnification * c${n}`)}; let climbed = ${through(band, (n) => `magnification * c${n} + DIFFUSE_PATH * (c${n} - t${n})`)};
    sums += ${x(band.share)} * vec4<f32>(passedTop - straight, straight - climbed, passedTop - passedBefore, tripBefore - tripTop);
  }`).join('\n')}
  for (var k = 0; k < K; k++) { OUT[shieldAt + k * C + i] = shieldA[k]; OUT[shieldAt + (K + k) * C + i] = shieldB[k]; }
  return sums;
}
`;
  return {
    down: NEAR_INFRARED_BANDS.map((band) => `  {
    ${declare(band, 's')}
    for (var k = 0; k < K; k++) {
      let a = nirAir(i, k, pi); ${increments(band)} ${add(band, 's')}
      nir[k] += ${x(band.share)} * (1.0 - ${down(band, 'magnification')});
    }
  }`).join('\n'),
    functions: `struct NirAir { vapour: f32, dry: f32, p2: f32, dT: f32, lnT: f32, vapourE: f32 }
fn nirAir(i: i32, k: i32, pi: f32) -> NirAir {
  let idx = k * C + i; let p = pi * LV[L_SM + k]; let mass = pi * LV[L_DS + k] / GRAV; let q = max(0.0, IN[S_Q + idx]); let t = IN[S_TH + idx] * D[D_EXM + idx];
  return NirAir(q * mass, mass * max(0.0, 1.0 - q), p * p, t - 250.0, log(296.0 / t), q * mass * (q * p / (0.622 + 0.378 * q)) / ${x(NEAR_INFRARED_P_REF)});
}
fn nirBandsColumn(i: i32, pi: f32, magnification: f32) -> f32 {
  var total = 0.0;
${NEAR_INFRARED_BANDS.map((band) => `  {
    ${sums(band, 's')}
    total += ${x(band.share)} * (1.0 - ${down(band, 'magnification')});
  }`).join('\n')}
  return total;
}
fn nearInfraredUpward(i: i32, pi: f32, down: vec3<f32>, upwardAt: i32) -> f32 {
  let magnification = down.x; var climb: array<f32, K>; var loss = 0.0;
${NEAR_INFRARED_BANDS.map((band) => `  {
    ${sums(band, 'c')}
    ${declare(band, 's')}
    let start = ${up(band, 'magnification', () => '0.0')};
    var before = start;
    for (var k = 0; k < K; k++) {
      let a = nirAir(i, k, pi); ${increments(band)} ${add(band, 's')}
      let through = ${up(band, 'magnification', (n) => `s${n}`)};
      climb[k] += ${x(band.share)} * (through - before);
      before = through;
    }
    loss += ${x(band.share)} * (before - start);
  }`).join('\n')}
  for (var k = 0; k < K; k++) { OUT[upwardAt + k * C + i] = climb[k]; }
  return loss;
}
${shielded}`,
  };
}

// solarGases, solarGasTotals and nearInfraredUpward, with the near infrared of `nir` (nearInfraredWgsl) when given.
const solarGasFunctions = (nir, shield, mac = false) => `fn solarGases(i: i32, pi: f32, mu: f32, layerOzoneAt: i32, ozoneTakenAt: i32, gasTakenAt: i32, nirTakenAt: i32) -> vec4<f32> {
  let magnification = 35.0 / sqrt(1224.0 * mu * mu + 1.0);
${nir ? `  var nir: array<f32, K>;\n${nir.down}\n` : ''}  var ozone = 0.0; var vapour = 0.0; var oxygen = 0.0; var co2 = 0.0;
  for (var k = 0; k < K; k++) {
    let idx = k * C + i; let p = pi * LV[L_SM + k]; let mass = pi * LV[L_DS + k] / GRAV; let q = max(0.0, IN[S_Q + idx]);
    let scaling = pow(p / SCALE_P, SCALE_N) * magnification; let dry = mass * max(0.0, 1.0 - q);
    ozone += OUT[layerOzoneAt + idx] * magnification;
    vapour += q * mass * 0.1 * scaling * (1.0 + 0.00135 * (IN[S_TH + idx] * D[D_EXM + idx] - 240.0));
    oxygen += O2_PATH * dry * scaling; co2 += CO2_PATH * dry * scaling;
    OUT[ozoneTakenAt + idx] = ozoneAbsorb(ozone);
    OUT[gasTakenAt + idx] = VAPOR_ABS * visibleVapour(vapour) + ${nir ? 'nir[k]' : 'nearInfraredGases(vapour, oxygen, co2)'};${nir && shield ? '\n    OUT[nirTakenAt + idx] = nir[k];' : mac ? `\n    OUT[nirTakenAt + idx] = ${nir ? 'nir[k]' : 'nearInfraredGases(vapour, oxygen, co2)'};` : ''}
  }
  return ${nir ? 'vec4<f32>(VAPOR_ABS * visibleVapour(vapour), magnification, 0.0, 0.0)' : 'vec4<f32>(VAPOR_ABS * visibleVapour(vapour), vapour, oxygen, co2)'};
}
fn solarGasTotals(i: i32, pi: f32, mu: f32, layerOzoneAt: i32) -> vec3<f32> {
  let magnification = 35.0 / sqrt(1224.0 * mu * mu + 1.0);
  var ozone = 0.0; var vapour = 0.0; var oxygen = 0.0; var co2 = 0.0;
  for (var k = 0; k < K; k++) {
    let idx = k * C + i; let p = pi * LV[L_SM + k]; let mass = pi * LV[L_DS + k] / GRAV; let q = max(0.0, IN[S_Q + idx]);
    let scaling = pow(p / SCALE_P, SCALE_N) * magnification; let dry = mass * max(0.0, 1.0 - q);
    ozone += OUT[layerOzoneAt + idx] * magnification;
    vapour += q * mass * 0.1 * scaling * (1.0 + 0.00135 * (IN[S_TH + idx] * D[D_EXM + idx] - 240.0));
    oxygen += O2_PATH * dry * scaling; co2 += CO2_PATH * dry * scaling;
  }
  return vec3<f32>(VAPOR_ABS * visibleVapour(vapour), ozoneAbsorb(ozone), VAPOR_ABS * visibleVapour(vapour) + ${nir ? 'nirBandsColumn(i, pi, magnification)' : 'nearInfraredGases(vapour, oxygen, co2)'});
}
${nir ? nir.functions : `fn nearInfraredUpward(i: i32, pi: f32, down: vec3<f32>, upwardAt: i32) -> f32 {
  var vapour = down.x; var oxygen = down.y; var co2 = down.z;
  var before = nearInfraredGases(vapour, oxygen, co2); var loss = 0.0;
  for (var k = K - 1; k >= 0; k--) {
    let idx = k * C + i; let p = pi * LV[L_SM + k]; let mass = pi * LV[L_DS + k] / GRAV; let q = max(0.0, IN[S_Q + idx]);
    let scaling = pow(p / SCALE_P, SCALE_N) * DIFFUSE_PATH; let dry = mass * max(0.0, 1.0 - q);
    vapour += q * mass * 0.1 * scaling * (1.0 + 0.00135 * (IN[S_TH + idx] * D[D_EXM + idx] - 240.0));
    oxygen += O2_PATH * dry * scaling; co2 += CO2_PATH * dry * scaling;
    let through = nearInfraredGases(vapour, oxygen, co2);
    OUT[upwardAt + idx] = through - before;
    loss += through - before;
    before = through;
  }
  return loss;
}
${NIR_SHIELDED_STUB}`}`;

export function physicsConstants(o) {
  if (o.cloudPhase !== undefined && o.cloudPhase !== 'ramp' && o.cloudPhase !== 'memory') throw new Error(`cloudPhase must be 'ramp' or 'memory', not ${o.cloudPhase}`);
  if (o.iceFallMelt !== undefined && o.iceFallMelt !== 'ramp' && o.iceFallMelt !== 'freezing') throw new Error(`iceFallMelt must be 'ramp' or 'freezing', not ${o.iceFallMelt}`);
  if (o.bergeronScaling !== undefined && o.bergeronScaling !== 'temperature' && o.bergeronScaling !== 'iceFraction' && o.bergeronScaling !== 'inp') throw new Error(`bergeronScaling must be 'temperature', 'iceFraction' or 'inp', not ${o.bergeronScaling}`);
  if (o.marineStratiform !== undefined && typeof o.marineStratiform !== 'boolean') throw new Error(`marineStratiform must be true or false, not ${o.marineStratiform}`);
  if (o.autoconversionLaw !== undefined && o.autoconversionLaw !== 'linear' && o.autoconversionLaw !== 'sundqvist') throw new Error(`autoconversionLaw must be 'linear' or 'sundqvist', not ${o.autoconversionLaw}`);
  if (o.phaseExponent !== undefined && !(o.phaseExponent > 0 && Number.isFinite(o.phaseExponent))) throw new Error(`phaseExponent must be a positive finite number, not ${o.phaseExponent}`);
  const spectralAerosol = o.aerosol === 'mac' || o.aerosol === 'prognostic';
  const aerosolPhase = o.aerosolPhase === undefined ? spectralAerosol : o.aerosolPhase;
  if (typeof aerosolPhase !== 'boolean') throw new Error(`aerosolPhase is true or false, not ${aerosolPhase}`);
  if (aerosolPhase && !spectralAerosol) throw new Error("aerosolPhase needs aerosol 'mac' or 'prognostic'");
  const aerosolDroplet = o.aerosolDroplet ?? false;
  if (typeof aerosolDroplet !== 'boolean') throw new Error(`aerosolDroplet is true or false, not ${aerosolDroplet}`);
  if (aerosolDroplet && !spectralAerosol) throw new Error("aerosolDroplet needs aerosol 'mac' or 'prognostic'");
  const marineDms = o.marineDms ?? false;
  if (typeof marineDms !== 'boolean') throw new Error(`marineDms is true or false, not ${marineDms}`);
  if (marineDms && o.aerosol !== 'prognostic') throw new Error("marineDms needs aerosol 'prognostic'");
  const dmsTwomey = o.dmsTwomey ?? false;
  if (typeof dmsTwomey !== 'boolean') throw new Error(`dmsTwomey is true or false, not ${dmsTwomey}`);
  if (dmsTwomey && (!aerosolDroplet || !marineDms)) throw new Error('dmsTwomey needs aerosolDroplet and marineDms');
  const aridAerosolFix = o.aridAerosolFix ?? false;
  if (typeof aridAerosolFix !== 'boolean') throw new Error(`aridAerosolFix is true or false, not ${aridAerosolFix}`);
  if (aridAerosolFix && o.aerosol !== 'prognostic') throw new Error("aridAerosolFix needs aerosol 'prognostic'");
  for (const name of ['overcastFix', 'overcastIceGate', 'buoyancyLengthWind', 'deckSolarFix', 'deckFix', 'correlatedSpread', 'iceSizeFix', 'lwIceScattering', 'cirrusFall', 'pondV2', 'thinAlbedoCurve']) {
    if (o[name] !== undefined && typeof o[name] !== 'boolean') throw new Error(`${name} is true or false, not ${o[name]}`);
  }
  if (o.cloudPhase === 'memory' && (o.cloudScattering != null || o.cloudAbsorption != null)) throw new Error("cloudPhase 'memory' needs the optics of cloudOptics, not a gray cloudScattering or cloudAbsorption");
  if (o.cloudPhase === 'memory' && !o.iceDeposition) throw new Error("cloudPhase 'memory' needs iceDeposition: the memory is the share of each layer's cloud that is ice");
  if (o.plumeEntrainmentLaw !== 'ifs' && o.plumeEntrainmentLaw !== 'gregory') throw new Error(`plumeEntrainmentLaw must be 'ifs' or 'gregory', not ${o.plumeEntrainmentLaw}`);
  if (o.plumeConversion !== 'sundqvist' && o.plumeConversion !== 'zhangMcFarlane') throw new Error(`plumeConversion must be 'sundqvist' or 'zhangMcFarlane', not ${o.plumeConversion}`);
  if (o.plumePhase !== 'mixed' && o.plumePhase !== 'liquid') throw new Error(`plumePhase must be 'mixed' or 'liquid', not ${o.plumePhase}`);
  if (o.convectionType !== 'testParcel' && o.convectionType !== 'cloudDepth' && o.convectionType !== 'top') throw new Error(`convectionType must be 'testParcel', 'cloudDepth' or 'top', not ${o.convectionType}`);
  if (typeof o.convectionRetype !== 'boolean') throw new Error(`convectionRetype must be true or false, not ${o.convectionRetype}`);
  if (typeof o.midLevelConvection !== 'boolean') throw new Error(`midLevelConvection must be true or false, not ${o.midLevelConvection}`);
  if (typeof o.shallowRetype !== 'boolean') throw new Error(`shallowRetype must be true or false, not ${o.shallowRetype}`);
  if (typeof o.downdraftLfs !== 'boolean') throw new Error(`downdraftLfs must be true or false, not ${o.downdraftLfs}`);
  if (o.plumeEvaporationLaw !== 'exponential' && o.plumeEvaporationLaw !== 'kessler') throw new Error(`plumeEvaporationLaw must be 'exponential' or 'kessler', not ${o.plumeEvaporationLaw}`);
  if (o.forestResistance !== null && !(typeof o.forestResistance === 'number' && Number.isFinite(o.forestResistance) && o.forestResistance > 0)) throw new Error(`forestResistance must be null or a resistance above 0 s/m, not ${o.forestResistance}`);
  if (o.grassResistance !== null && !(typeof o.grassResistance === 'number' && Number.isFinite(o.grassResistance) && o.grassResistance > 0)) throw new Error(`grassResistance must be null or a resistance above 0 s/m, not ${o.grassResistance}`);
  if (typeof o.canopyInterception !== 'boolean') throw new Error(`canopyInterception must be true or false, not ${o.canopyInterception}`);
  if (o.canopyInterception && !o.vegetation) throw new Error('canopyInterception needs vegetation');
  if (o.stratusIndex !== 'eis' && o.stratusIndex !== 'ectei') throw new Error(`stratusIndex must be 'eis' or 'ectei', not ${o.stratusIndex}`);
  if (!((o.countergradient ?? 0) >= 0)) throw new Error(`countergradient must be 0 or more, not ${o.countergradient}`);
  if (!['capped', 'holtslagBoville'].includes(o.velocityScale ?? 'holtslagBoville')) throw new Error(`velocityScale must be 'capped' or 'holtslagBoville', not ${o.velocityScale}`);
  if (o.momentumPrandtl !== undefined && typeof o.momentumPrandtl !== 'boolean') throw new Error(`boundaryLayer.momentumPrandtl is true or false, not ${JSON.stringify(o.momentumPrandtl)}`);
  const m = { ...MIXED_LAYER_DEFAULTS, cloudLevels: DECK_CLOUD_LEVELS, ...o.mixedLayer };
  if (m.closure !== 'radiative' && m.closure !== 'buoyancy') throw new Error(`closure must be 'radiative' or 'buoyancy', not ${m.closure}`);
  if (m.drizzle) throw new Error('the GPU mixed-layer deck runs without drizzle');
  if (o.cloudOverlap !== 'maximum' && o.cloudOverlap !== 'maximumRandom' && o.cloudOverlap !== 'exponentialRandom') throw new Error(`cloudOverlap must be 'maximum', 'maximumRandom' or 'exponentialRandom', not ${o.cloudOverlap}`);
  const darkening = o.soilDarkening === true ? 'surface' : o.soilDarkening;
  if (darkening !== false && !DARKENING_WETNESS[darkening]) throw new Error(`soilDarkening is 'surface', 'rootZone' or false, not ${o.soilDarkening}`);
  const wetting = o.darkeningWetness ?? DARKENING_WETNESS[darkening || 'surface'];
  if (!(o.treelineWarmth[1] > o.treelineWarmth[0])) throw new Error(`treelineWarmth must rise from its first to its second temperature, not ${o.treelineWarmth}`);
  if (!(o.forestAridity[1] > o.forestAridity[0])) throw new Error(`forestAridity must rise from its first to its second index, not ${o.forestAridity}`);
  if (!(o.overcastInversion?.[1] > o.overcastInversion?.[0])) throw new Error(`overcastInversion must rise from its first to its second EIS, not ${o.overcastInversion}`);
  if (o.deckSlab !== 'fraction' && o.deckSlab !== 'midpoint') throw new Error(`deckSlab must be 'fraction' or 'midpoint', not ${o.deckSlab}`);
  if (typeof o.cumulusMemory !== 'number' || !(o.cumulusMemory >= 0 && o.cumulusMemory < Infinity)) throw new Error(`cumulusMemory must be a time in seconds, 0 or more, not ${o.cumulusMemory}`);
  if (o.deckReference !== 'interpolate' && o.deckReference !== 'layer') throw new Error(`deckReference must be 'interpolate' or 'layer', not ${o.deckReference}`);
  const deckInversion = o.deckInversion ?? 'grid', deckCloud = o.deckCloud ?? 'sigma';
  if (deckInversion !== 'grid' && deckInversion !== 'subgrid') throw new Error(`deckInversion must be 'grid' or 'subgrid', not ${deckInversion}`);
  if (deckCloud !== 'sigma' && deckCloud !== 'top') throw new Error(`deckCloud must be 'sigma' or 'top', not ${deckCloud}`);
  if (deckInversion === 'subgrid' && !(o.mixedLayerDeck && o.prognosticHeight)) throw new Error(`deckInversion 'subgrid' needs the mixed-layer deck with its prognostic height`);
  if (deckCloud === 'top' && !o.mixedLayerDeck) throw new Error(`deckCloud 'top' needs the mixed-layer deck`);
  const deckResolved = o.deckResolved ?? 'added';
  if (deckResolved !== 'added' && deckResolved !== 'above') throw new Error(`deckResolved must be 'added' or 'above', not ${deckResolved}`);
  if (deckResolved === 'above' && !(o.mixedLayerDeck && o.prognosticHeight)) throw new Error(`deckResolved 'above' needs the mixed-layer deck with its prognostic height`);
  if (o.deckRest !== 'depth' && o.deckRest !== 'inversion' && o.deckRest !== 'regime') throw new Error(`deckRest must be 'depth', 'inversion' or 'regime', not ${o.deckRest}`);
  if (typeof (o.deckReentry ?? true) !== 'boolean') throw new Error(`deckReentry is true or false, not ${o.deckReentry}`);
  if (![0, 1, 2].includes(o.subsidenceSmoothing)) throw new Error(`subsidenceSmoothing must be 0, 1 or 2, not ${o.subsidenceSmoothing}`);
  for (const retired of RETIRED_OPTIONS) if (retired in o) throw new Error(`${retired} belongs to the retired Betts–Miller convection; the plume is the only scheme`);
  if (o.cumulusSource !== 'mean' && o.cumulusSource !== 'lowest') throw new Error(`cumulusSource must be 'mean' or 'lowest', not ${o.cumulusSource}`);
  if (o.cumulusAscent !== 'buoyant' && o.cumulusAscent !== 'kinetic') throw new Error(`cumulusAscent must be 'buoyant' or 'kinetic', not ${o.cumulusAscent}`);
  if (o.cumulusAscent === 'kinetic' && o.cumulusOvershoot !== 'kinetic') throw new Error(`cumulusAscent 'kinetic' needs cumulusOvershoot 'kinetic', whose w² carries the plume`);
  if (o.stratocumulusInversion != null && !Number.isFinite(o.stratocumulusInversion)) throw new Error(`stratocumulusInversion must be null or an estimated inversion strength in K, not ${o.stratocumulusInversion}`);
  if (o.cumulusEntrainmentHeight != null && !(Number.isFinite(o.cumulusEntrainmentHeight) && o.cumulusEntrainmentHeight > 0)) throw new Error(`cumulusEntrainmentHeight must be null or a factor above 0, not ${o.cumulusEntrainmentHeight}`);
  if (o.plumeClosure !== 'maximum' && o.plumeClosure !== 'separate' && o.plumeClosure !== 'cape') throw new Error(`plumeClosure must be 'maximum', 'separate' or 'cape', not ${o.plumeClosure}`);
  if (o.plumeCapeParcel !== 'plume' && o.plumeCapeParcel !== 'undilute') throw new Error(`plumeCapeParcel must be 'plume' or 'undilute', not ${o.plumeCapeParcel}`);
  if (o.plumeSource !== 'mean' && o.plumeSource !== 'lowest') throw new Error(`plumeSource must be 'mean' or 'lowest', not ${o.plumeSource}`);
  if (o.plumeConsumption !== 'all' && o.plumeConsumption !== 'buoyant') throw new Error(`plumeConsumption must be 'all' or 'buoyant', not ${o.plumeConsumption}`);
  if (o.plumeSourceDepth !== 'surface50' && o.plumeSourceDepth !== 'boundaryLayer') throw new Error(`plumeSourceDepth must be 'surface50' or 'boundaryLayer', not ${o.plumeSourceDepth}`);
  if (o.excessVelocity !== 'surfaceLayer' && o.excessVelocity !== 'convective') throw new Error(`excessVelocity must be 'surfaceLayer' or 'convective', not ${o.excessVelocity}`);
  if (o.capeClosure !== 'bechtold' && o.capeClosure !== 'threshold') throw new Error(`capeClosure must be 'bechtold' or 'threshold', not ${o.capeClosure}`);
  if (o.pcapeBoundary !== 'positive' && o.pcapeBoundary !== 'signed') throw new Error(`pcapeBoundary must be 'positive' or 'signed', not ${o.pcapeBoundary}`);
  if (!(o.pcapeMinimum >= 0 && o.pcapeMinimum <= 1)) throw new Error(`pcapeMinimum must be a fraction from 0 to 1, not ${o.pcapeMinimum}`);
  if (o.pcapeMinimumOver !== 'all' && o.pcapeMinimumOver !== 'land') throw new Error(`pcapeMinimumOver must be 'all' or 'land', not ${o.pcapeMinimumOver}`);
  if (o.pcapeTimescale !== 'surface' && o.pcapeTimescale !== 'sea') throw new Error(`pcapeTimescale must be 'surface' or 'sea', not ${o.pcapeTimescale}`);
  if (typeof o.pcapeConvergence !== 'boolean') throw new Error(`pcapeConvergence must be true or false, not ${o.pcapeConvergence}`);
  if (o.testParcelSubcloud !== 'mixed' && o.testParcelSubcloud !== 'unmixed') throw new Error(`testParcelSubcloud must be 'mixed' or 'unmixed', not ${o.testParcelSubcloud}`);
  if (o.plumeDeparture !== 'surface' && o.plumeDeparture !== 'elevated' && o.plumeDeparture !== 'elevatedStable') throw new Error(`plumeDeparture must be 'surface', 'elevated' or 'elevatedStable', not ${o.plumeDeparture}`);
  if (o.plumeDeparture !== 'surface' && !(o.convectionType === 'testParcel' && o.capeClosure === 'bechtold')) throw new Error(`plumeDeparture '${o.plumeDeparture}' needs convectionType 'testParcel' and capeClosure 'bechtold'`);
  if (o.condensation !== 'uniform' && o.condensation !== 'saturation') throw new Error(`condensation must be 'uniform' or 'saturation', not ${o.condensation}`);
  if (o.autoconversionFloor !== 'lowest' && o.autoconversionFloor !== 'boundaryLayer' && o.autoconversionFloor !== 'mixingTop' && o.autoconversionFloor !== 'none') throw new Error(`autoconversionFloor must be 'lowest', 'boundaryLayer', 'mixingTop' or 'none', not ${o.autoconversionFloor}`);
  if (o.fogDroplets !== null && !(Array.isArray(o.fogDroplets) && o.fogDroplets.length === 2 && o.fogDroplets.every((n) => Number.isFinite(n) && n > 0))) throw new Error(`fogDroplets must be null or [continental, sea] droplet numbers above 0 per cm³, not ${JSON.stringify(o.fogDroplets)}`);
  if (!(Number.isFinite(o.fogDeposition) && o.fogDeposition >= 0)) throw new Error(`fogDeposition must be an efficiency of 0 or more, not ${o.fogDeposition}`);
  if (!(Number.isFinite(o.fogDepositionLimit) && o.fogDepositionLimit > 0)) throw new Error(`fogDepositionLimit must be a speed above 0 in m/s, not ${o.fogDepositionLimit}`);
  if (o.rainEvaporationLaw !== 'deficit' && o.rainEvaporationLaw !== 'kessler' && o.rainEvaporationLaw !== 'cloudsc') throw new Error(`rainEvaporationLaw must be 'deficit', 'kessler' or 'cloudsc', not ${o.rainEvaporationLaw}`);
  if (o.rainCover !== 'overlap' && !(Number.isFinite(o.rainCover) && o.rainCover > 0 && o.rainCover <= 1)) throw new Error(`rainCover must be 'overlap' or a share above 0 and at most 1, not ${o.rainCover}`);
  if (o.rainEvaporationCeiling != null && !(Number.isFinite(o.rainEvaporationCeiling) && o.rainEvaporationCeiling >= 0 && o.rainEvaporationCeiling <= 1)) throw new Error(`rainEvaporationCeiling must be null or a relative humidity from 0 to 1, not ${o.rainEvaporationCeiling}`);
  if (o.traceCloudPath != null && !(Number.isFinite(o.traceCloudPath) && o.traceCloudPath > 0 && o.traceCloudPath <= VISIBLE_PATH)) throw new Error(`traceCloudPath must be null or an in-cloud water path above 0 and at most ${VISIBLE_PATH} kg/m², not ${o.traceCloudPath}`);
  const fog = fogConstants(o.fogDroplets);
  if (o.boundaryCondensation !== 'cloudLayer' && o.boundaryCondensation !== 'uniform' && o.boundaryCondensation !== 'saturation') throw new Error(`boundaryCondensation must be 'cloudLayer', 'uniform' or 'saturation', not ${o.boundaryCondensation}`);
  const entrainment = { ...ENTRAINMENT_DEFAULTS, ...o.entrainment };
  const cloudTop = { ...CLOUD_TOP_DEFAULTS, ...o.cloudTop };
  if (o.turbulence !== 'moist' && o.turbulence !== 'dry') throw new Error(`turbulence must be 'moist' or 'dry', not ${o.turbulence}`);
  if (o.boundaryCover !== 'variance' && o.boundaryCover !== 'pdf') throw new Error(`boundaryCover must be 'variance' or 'pdf', not ${o.boundaryCover}`);
  if (o.deckRegime !== 'inversion' && o.deckRegime !== 'boundaryLayer') throw new Error(`deckRegime must be 'inversion' or 'boundaryLayer', not ${o.deckRegime}`);
  const moistTurbulence = o.turbulence === 'moist';
  if (o.longwaveScheme !== 'correlated' && o.longwaveScheme !== 'gray') throw new Error(`longwaveScheme must be 'correlated' or 'gray', not ${o.longwaveScheme}`);
  if (o.longwaveOverlap !== 'exponentialRandom' && o.longwaveOverlap !== 'random') throw new Error(`longwaveOverlap must be 'exponentialRandom' or 'random', not ${o.longwaveOverlap}`);
  if (o.solarGases !== 'clirad' && o.solarGases !== 'lacisHansen') throw new Error(`solarGases must be 'clirad' or 'lacisHansen', not ${o.solarGases}`);
  if (o.nearInfrared !== 'clirad' && o.nearInfrared !== 'bands') throw new Error(`nearInfrared must be 'clirad' or 'bands', not ${o.nearInfrared}`);
  if (o.vaporShielding !== 'none' && o.vaporShielding !== 'cloudTop') throw new Error(`vaporShielding must be 'none' or 'cloudTop', not ${o.vaporShielding}`);
  const shielding = o.vaporShielding === 'cloudTop';
  const nir = o.nearInfrared === 'bands' ? nearInfraredWgsl(o) : null;
  const mac = o.aerosol === 'mac' || o.aerosol === 'prognostic';
  if ((o.aerosol ?? 'flat') !== 'flat' && !mac) throw new Error(`aerosol must be 'flat', 'mac' or 'prognostic', not ${o.aerosol}`);
  if (mac && o.solarGases !== 'clirad') throw new Error(`aerosol 'mac' needs solarGases 'clirad', not ${o.solarGases}: give aerosol: 'flat' to use it`);
  if (mac && shielding) throw new Error(`aerosol 'mac' does not run with vaporShielding 'cloudTop': give aerosol: 'flat' to use it`);
  if (o.ozoneProfile) throw new Error('the GPU radiation takes its ozone from its climatology, not an ozoneProfile');
  if (o.ozone !== 'afgl' && o.ozone !== 'idealized') throw new Error(`ozone must be 'afgl' or 'idealized', not ${o.ozone}`);
  if (o.orbit !== 'circular' && o.orbit !== 'kepler') throw new Error(`orbit must be 'circular' or 'kepler', not ${o.orbit}`);
  const LONGWAVE_TABLE = o.longwaveTable ?? DEFAULT_LONGWAVE_TABLE, points = LONGWAVE_TABLE.points, LW_CORED = longwaveCores(LONGWAVE_TABLE), LW_NP = LW_CORED ? 6 + LONGWAVE_CORES.length : 6, LW_NODES = CORE_EDGES.length - 1, f32 = (values) => `array<f32, ${values.length}>(${values.map((v) => v.toPrecision(9)).join(', ')})`;
  const rayleigh = o.rayleighDepth != null ? [[1, o.rayleighDepth]] : o.rayleighBands;
  if (!(rayleigh.length >= 1 && rayleigh.length <= 3 && Math.abs(rayleigh.reduce((sum, [w]) => sum + w, 0) - 1) < 1e-9 && rayleigh.every(([w, tau]) => w > 0 && tau >= 0))) throw new Error(`rayleighBands must be one to three [weight, depth] pairs whose weights sum to 1, not ${JSON.stringify(rayleigh)}`);
  const visibleSum = (term) => rayleigh.map(([w, tau]) => `${w} * ${term(`${tau / REFERENCE_PRESSURE} * light.y + light.z`)}`).join(' + ');
  const scatters = rayleigh.some(([, tau]) => tau > 0) || o.nearInfraredRayleigh > 0 || o.landAerosol > 0 || o.seaAerosol > 0 || mac;
  if (shielding && !(o.solarGases === 'clirad' && o.nearInfrared === 'bands' && o.upwardAbsorption && scatters && (o.cloudCover !== 'pdf' || o.cloudOverlap === 'exponentialRandom'))) throw new Error(`vaporShielding 'cloudTop' needs solarGases 'clirad', nearInfrared 'bands', upwardAbsorption, Rayleigh scattering or aerosol and, under cloudCover 'pdf', cloudOverlap 'exponentialRandom'`);
  const shortwaveScheme = o.shortwave ?? DEFAULT_SHORTWAVE;
  if (shortwaveScheme !== 'sequential' && shortwaveScheme !== 'layered') throw new Error(`shortwave must be 'sequential' or 'layered', not ${shortwaveScheme}`);
  const layering = shortwaveScheme === 'layered';
  if (layering && !(o.solarGases === 'clirad' && o.nearInfrared === 'bands' && scatters && !shielding && o.cloudScattering == null && o.vaporAbsorption === 1)) throw new Error(`shortwave 'layered' needs solarGases 'clirad', nearInfrared 'bands', Rayleigh scattering or aerosol, vaporShielding 'none', no gray cloudScattering and vaporAbsorption 1`);
  const mp = o.pondV2 ? MELT_PONDS_V2 : MELT_PONDS;
  return `
${solarGasFunctions(nir, shielding, mac)}fn visibleStreams(cloudDepth: f32, keep: f32, mu: f32, adir: f32, adif: f32, light: ${mac ? 'vec4<f32>' : 'vec3<f32>'}) -> vec4<f32> { return ${visibleSum((depth) => `stream(cloudDepth + ${depth}, keep, mu, adir, adif)`)}; }
fn visibleEscape(cloudDepth: f32, keep: f32, mu: f32, adir: f32, adif: f32, light: ${mac ? 'vec4<f32>' : 'vec3<f32>'}) -> f32 { return ${visibleSum((depth) => `streamEscape(cloudDepth + ${depth}, keep, mu, adir, adif)`)}; }
fn visibleReflection(cloudDepth: f32, keep: f32, mu: f32, light: ${mac ? 'vec4<f32>' : 'vec3<f32>'}) -> f32 { return ${visibleSum((depth) => `reflection(cloudDepth + ${depth}, keep, mu)`)}; }
const MOIST_BL: bool = ${moistTurbulence}; const CT_THRESH: f32 = ${cloudTop.threshold}; const CT_HMAX: f32 = ${cloudTop.maximumHeight}; const CT_PERT: f32 = ${cloudTop.perturbation}; const CT_PROFILE: f32 = ${cloudTop.profile}; const CT_EXCESS: f32 = ${cloudTop.excess}; const CT_TOLERANCE: f32 = ${cloudTop.tolerance}; const CT_CUMULUS: f32 = ${cloudTop.cumulusDepth}; const CT_CAPPED: bool = ${!!cloudTop.cumulusCapped};
const BL_A2: f32 = ${entrainment.evaporativeEnhancement}; const BL_AMAX: f32 = ${entrainment.maximumEfficiency}; const BL_TAPER: bool = ${!!entrainment.taper}; const BL_JUMP2: bool = ${entrainment.jumpLayers > 1};
const VARIANCE_COVER: bool = ${moistTurbulence && o.boundaryCover === 'variance'}; const VAR_FLOOR: f32 = ${o.varianceFloor}; const VAR_SCALE: f32 = ${o.varianceScale}; const MIX_LENGTH: f32 = ${o.mixingLength}; const STABLE_LENGTH: f32 = ${o.stableMixingLength}; const VAR_WATER: bool = ${o.varianceCover === 'water'}; const BUOY_LENGTH: f32 = ${o.buoyancyLength ?? 0}; const BUOY_WIND: bool = ${!!o.buoyancyLengthWind}; const VIRTUAL: f32 = ${VIRTUAL_FACTOR};
const MLM_BL_GATE: bool = ${o.deckRegime === 'boundaryLayer'}; const MLM_BYPASS: bool = ${!!o.deckBypass};
const S0: f32 = ${o.solarConstant}; const KEPLER: bool = ${o.orbit === 'kepler'}; fn sunDistance() -> f32 { return select(1.0, P[8], KEPLER); } const STEFAN: f32 = 5.670374419e-8; const LHEAT: f32 = ${o.latentHeat}; const EPSILON: f32 = 0.622; const RVAP: f32 = ${o.R / 0.622};
const PDF_COVER: bool = ${o.cloudCover === 'pdf'}; const VISIBLE_PATH: f32 = ${VISIBLE_PATH}; const RHC: f32 = ${o.criticalHumidity}; const RHC_BL: f32 = ${o.boundaryCriticalHumidity}; const COVER_FLOOR: f32 = ${o.coverFloor ?? 0.01}; const BOUND_WIDTH: bool = ${o.overcastWater != null}; const OVERCAST_WATER: f32 = ${o.overcastWater ?? 0}; const OVERCAST_FIX: bool = ${!!o.overcastFix}; const LOW_CLOUD_P: f32 = 68000.0; const OVERCAST_EIS: f32 = ${o.overcastInversion[0]}; const OVERCAST_RAMP: f32 = ${o.overcastInversion[1] - o.overcastInversion[0]}; const RANDOM_OVERLAP: bool = ${o.cloudOverlap === 'maximumRandom'}; const EXP_OVERLAP: bool = ${o.cloudOverlap === 'exponentialRandom'}; const DECOR_LEN: f32 = ${o.decorrelationLength}; const DECOR_SLOPE: f32 = ${o.decorrelationSlope};
const COLUMNS: bool = ${!!o.cloudColumns}; const SPREAD: f32 = ${o.cloudSpread ?? 0}; const SPREAD2: f32 = ${(o.cloudSpread ?? 0) ** 2}; const CORR_SPREAD: bool = ${!!o.correlatedSpread}; const DECK_SOLAR_FIX: bool = ${!!o.deckSolarFix}; const DECK_FIX: bool = ${!!o.deckFix}; const SMOOTH_STAND_DOWN: bool = ${!!o.smoothStandDown}; const CU_SUBCOL: bool = ${!!o.cumulusSubcolumn};
fn transmitted(depth: f32) -> f32 { return ${lognormalNodes((o.cloudSpread ?? 0) ** 2).map(([x, w]) => `${w} * exp(-depth * ${x})`).join(' + ')}; }
const CLOUD_ABS: f32 = ${o.cloudAbsorption ?? 0}; const CLOUD_SCAT: f32 = ${o.cloudScattering ?? 0}; const GRAY_LW: bool = ${o.cloudAbsorption != null}; const GRAY_SW: bool = ${o.cloudScattering != null};
const LIQUID_T: f32 = ${o.liquidTemperature}; const ICE_T: f32 = ${o.iceTemperature}; const DROP_SEA: f32 = ${o.seaDropletRadius}; const DROP_LAND: f32 = ${o.landDropletRadius}; const LIQUID_IR: f32 = ${o.liquidInfrared}; const IR_DIFFUSIVITY: f32 = ${o.diffusivity}; const ICE_WARMEST: f32 = ${o.iceFitWarmest}; const ICE_COLDEST: f32 = ${o.iceFitColdest};
const CLOUD_SW: f32 = ${o.cloudSolarAbsorption}; const WINDOW: f32 = ${o.window}; const GAS_FRAC: f32 = ${o.gasFraction};
const STRATUS: bool = ${!!o.stratus}; const ECTEI: bool = ${o.stratusIndex === 'ectei'}; const STRATUS_SCALE: f32 = ${o.stratusScale}; const STRATUS_MAX: f32 = ${o.stratusWaterMax}; const STRATUS_K: i32 = ${o.stratusLayer}; const STABILITY_K: i32 = ${o.stabilityLayer};
const VAPOR_FRAC: f32 = ${1 - o.window - o.gasFraction}; const OZONE_ABS: f32 = ${o.ozoneAbsorption}; const VAPOR_ABS: f32 = ${o.vaporAbsorption}; const CEX: f32 = ${o.exchangeCoefficient};
const VCOUP: f32 = ${o.vaporCoupling}; const COUPLED: bool = ${o.vaporCoupling > 0}; const SKYLIGHT: f32 = ${o.skylight}; const DIFFUSE_MU: f32 = 0.6; const CLEAR_SKY: bool = ${!!o.clearSkyPass};
const LW_CORRELATED: bool = ${o.longwaveScheme === 'correlated'}; const LW_CHAIN: bool = ${o.longwaveOverlap === 'exponentialRandom'}; const TRACE_CHAIN: bool = ${o.traceCloudPath != null}; const TRACE_PATH: f32 = ${o.traceCloudPath ?? 0}; const TRACE_FLOOR: f32 = ${TRACE_CHAIN_FLOOR}; const SOLAR_CLIRAD: bool = ${o.solarGases === 'clirad'}; const NG: i32 = ${points.length}; const LW_D: f32 = ${LONGWAVE_CONSTANTS.diffusivity}; const LW_PREF: f32 = ${LONGWAVE_CONSTANTS.pRef};
const LW_TSELF: f32 = ${LONGWAVE_TABLE.tSelf}; const LW_TCO2: f32 = ${LONGWAVE_TABLE.tCo2}; const LW_NO3: f32 = ${LONGWAVE_TABLE.nO3};
const LW_DH2O: f32 = ${LONGWAVE_TABLE.dopplerH2o ?? 0}; const LW_DCO2: f32 = ${LONGWAVE_TABLE.dopplerCo2 ?? 0}; const LW_DO3: f32 = ${LONGWAVE_TABLE.dopplerO3 ?? 0};
const LW_CH2O: f32 = ${LONGWAVE_TABLE.dopplerCoreH2o ?? 1}; const LW_CCO2: f32 = ${LONGWAVE_TABLE.dopplerCoreCo2 ?? 1}; const LW_CO3: f32 = ${LONGWAVE_TABLE.dopplerCoreO3 ?? 1};
const CO2_MASS: f32 = ${o.carbonDioxide * GAS_MOLAR.co2 / GAS_MOLAR.air}; const CH4_MASS: f32 = ${o.methane * GAS_MOLAR.ch4 / GAS_MOLAR.air}; const N2O_MASS: f32 = ${o.nitrousOxide * GAS_MOLAR.n2o / GAS_MOLAR.air};
const LW_K: array<f32, ${LW_NP * points.length}> = ${f32(points.flatMap((row) => (LW_CORED ? [...row.slice(0, 6), ...row.slice(11, 11 + LONGWAVE_CORES.length)] : row.slice(0, 6))))};
fn longwavePaths(i: i32, k: i32, pi: f32, T: f32, ozone: f32) -> array<f32, ${LW_NP}> {
  let idx = k * C + i; let p = pi * LV[L_SM + k]; let mass = pi * LV[L_DS + k] / GRAV; let q = max(0.0, IN[S_Q + idx]);
  let scale = p / LW_PREF; let vapour = q * mass; let dry = max(0.0, 1.0 - q) * mass * scale;
  let co2 = max(0.0, 1.0 - q) * mass * sqrt(p * p + LW_DCO2 * LW_DCO2) / LW_PREF;
${LW_CORED ? `  let lh = log2(0.8325546 * p / LW_CH2O); let lc = log2(0.8325546 * p / LW_CCO2); let lo = log2(0.8325546 * p / LW_CO3);
  let carbon = CO2_MASS * max(0.0, 1.0 - q) * mass * exp(LW_TCO2 * (T - 250.0)); let oz = ozone * OZ_KG;
` : ''}  return array<f32, ${LW_NP}>(vapour * sqrt(p * p + LW_DH2O * LW_DH2O) / LW_PREF, vapour * (q * p / (0.622 + 0.378 * q)) * exp(LW_TSELF * (1.0 / T - 1.0 / 296.0)), CO2_MASS * co2 * exp(LW_TCO2 * (T - 250.0)),
    ozone * OZ_KG * pow(sqrt(p * p + LW_DO3 * LW_DO3) / LW_PREF, LW_NO3), CH4_MASS * dry, N2O_MASS * dry${LW_CORED ? `,
    ${[['vapour', 'lh'], ['carbon', 'lc'], ['oz', 'lo']].flatMap(([path, la]) => Array.from({ length: LW_NODES }, (_, j) => `${path} * coreFactor(${j}, ${la})`)).join(', ')}` : ''});
}
${LW_CORED ? `const LW_CF: array<f32, ${LW_NODES * CORE_FACTOR_POINTS}> = ${f32(Array.from(coreFactors()))};
fn coreFactor(j: i32, logA: f32) -> f32 { let u = clamp((logA + 10.0) * 3.0, 0.0, ${CORE_FACTOR_POINTS - 1}.0); let i = min(i32(u), ${CORE_FACTOR_POINTS - 2}); let r = j * ${CORE_FACTOR_POINTS} + i; return mix(LW_CF[r], LW_CF[r + 1], u - f32(i)); }
` : ''}fn longwaveDepth(g: i32, row: array<f32, ${LW_NP}>) -> f32 {
  let r = ${LW_NP} * g;
  return LW_D * (${Array.from({ length: LW_NP }, (_, j) => `LW_K[r${j ? ` + ${j}` : ''}] * row[${j}]`).join(' + ')});
}
const LW_PLANCK: array<f32, ${5 * points.length}> = ${f32(points.flatMap((row) => row.slice(6, 11)))};
const OZ_AFGL: bool = ${o.ozone === 'afgl'}; const OZ_N: i32 = ${OZONE_GRID.points}; const OZ_LOW: f32 = ${OZONE_GRID.lowest}; const OZ_STEP: f32 = ${Math.log(OZONE_GRID.highest / OZONE_GRID.lowest) / (OZONE_GRID.points - 1)}; const OZ_SUMMER: f32 = ${SUMMER_DAY / 365};
const OZ_TABLE: array<f32, ${5 * OZONE_GRID.points}> = ${f32(OZONE_PROFILES.flat())};
const OZ_P: array<f32, ${OZONE_GRID.points}> = ${f32(Array.from({ length: OZONE_GRID.points }, (_, j) => OZONE_GRID.lowest * Math.exp(Math.log(OZONE_GRID.highest / OZONE_GRID.lowest) / (OZONE_GRID.points - 1) * j)))};
const OZ_EQ: f32 = ${o.ozoneColumn[0]}; const OZ_POLE: f32 = ${o.ozoneColumn[1]}; const OZ_KG: f32 = ${OZONE_CM_ATM}; const VIS_O3: f32 = ${(OZONE_SHARES[6] * OZONE_COEFFICIENTS[6] + OZONE_SHARES[7] * OZONE_COEFFICIENTS[7]) / (OZONE_SHARES[6] + OZONE_SHARES[7])};
const O3_SHARE: array<f32, 8> = ${f32(OZONE_SHARES)}; const O3_COEF: array<f32, 8> = ${f32(OZONE_COEFFICIENTS)};
const H2O_K: array<f32, 10> = ${f32(VAPOR_COEFFICIENTS)}; const H2O_W: array<f32, 10> = ${f32(VAPOR_WEIGHTS)};
const VIS_H2O_S: f32 = ${VISIBLE_VAPOR.share}; const VIS_H2O_K: f32 = ${VISIBLE_VAPOR.coefficient}; const VAP_STRENGTH: f32 = ${o.vaporStrength}; const VIS_STRENGTH: f32 = ${nir ? VISIBLE_VAPOR_BANDS : o.vaporStrength};
const O2_SHARE: f32 = ${OXYGEN.share}; const O2_K: f32 = ${OXYGEN.coefficient}; const O2_PATH: f32 = ${OXYGEN.mixingRatio * STP_DEPTH}; const CO2_PATH: f32 = ${o.carbonDioxide * STP_DEPTH}; const CO2_SW_K: f32 = ${CO2_COEFFICIENT};
const SCALE_P: f32 = ${SCALING_PRESSURE}; const SCALE_N: f32 = ${SCALING_EXPONENT};
const SHIELD: bool = ${shielding}; const SCATTER: bool = ${scatters}; const NIR_RAY: f32 = ${o.nearInfraredRayleigh / REFERENCE_PRESSURE}; const UPWARD: bool = ${!!o.upwardAbsorption}; const DIFFUSE_PATH: f32 = ${5 / 3}; const VIS_FRAC: f32 = ${o.visibleFraction}; const LAND_AER: f32 = ${o.landAerosol}; const SEA_AER: f32 = ${o.seaAerosol}; const AER_ABS: f32 = ${1 - o.aerosolAlbedo}; const AER_SCAT: f32 = ${(1 - o.aerosolAsymmetry) * o.aerosolAlbedo};
const ALB_ICE: f32 = ${o.iceAlbedo}; const FULLALB: f32 = ${o.fullAlbedoThickness}; const ALB_DIF_WATER: f32 = ${o.diffuseWaterAlbedo}; const ALB_ICEMELT: f32 = ${o.iceAlbedoPhases ? pondedIceAlbedo(o) : o.meltingIceAlbedo}; const ICE_MELTRANGE: f32 = ${o.iceMeltingRange};
const AGEING: bool = ${!!o.snowAgeing}; const ALB_FRESH: f32 = ${o.freshSnowAlbedo}; const SNOW_COLDAGE: f32 = ${o.coldSnowAgeing}; const SNOW_MELTAGE: f32 = ${o.meltingSnowAgeing}; const SNOW_REFRESH: f32 = ${o.refreshSnowfall}; const WETSNOW: f32 = ${o.wetSnowRange}; const AGE_ACT: f32 = ${o.ageingActivation}; const ICE_SNOWFLOOR: f32 = ${o.iceSnowFloor};${o.iceAlbedoPhases ? `
const ICE_DRYFLOOR: f32 = ${o.iceDrySnowFloor}; const ICE_WETFLOOR: f32 = ${o.iceMeltingSnowFloor};
fn phasedSnow(albedo: f32, T: f32, dt: f32, melting: bool) -> f32 {
  let days = dt / 86400.0;
  if (melting) { return min(albedo, ICE_WETFLOOR + (albedo - ICE_WETFLOOR) * exp(-SNOW_MELTAGE * days)); }
  var pace = 1.0;
  if (AGE_ACT > 0.0) { pace = min(1.0, exp(AGE_ACT * (T - MELTING) / (MELTING * T))); }
  return min(albedo, max(ICE_DRYFLOOR, albedo - SNOW_COLDAGE * pace * days));
}` : ''}
const ALB_ICESNOW: f32 = ${o.iceSnowAlbedo}; const FULLSNOW_ICE: f32 = ${o.iceFullSnow}; const KSNOW: f32 = ${o.snowConductivity}; const RHOSNOW: f32 = ${o.snowDensity}; const RHOICE: f32 = ${o.iceDensity}; const RHOWATER: f32 = ${o.waterDensity};
const FREEZING: f32 = 271.35; const MELTING: f32 = 273.15; const SKINC: f32 = ${o.skinHeatCapacity}; const COND: f32 = ${o.conductivity}; const HMIN: f32 = ${o.minimumThickness}; const LATENT_ICE: f32 = ${o.iceDensity * o.latentHeatFusion};
const LEADC: f32 = ${o.leadClosing}; const LEADX: f32 = ${o.leadExchange};${(o.iceTransfer && o.iceTransfer.turbulent) || (o.areaLossFactor !== undefined && o.areaLossFactor !== 1) ? ` const AREA_LOSS: f32 = ${o.areaLossFactor ?? 1};` : ''} const MIN_CONC: f32 = ${MINIMUM_CONCENTRATION}; const MIN_VOLUME: f32 = ${MINIMUM_VOLUME}; const GONE_CONC: f32 = ${seaIceRemoval(!!o.keepSmallIce).concentration}; const GONE_VOLUME: f32 = ${seaIceRemoval(!!o.keepSmallIce).volume}; const PENETRATING: bool = ${!!o.penetration};${iceExchangeOptions(o.iceExchange).turbulent ? turbulentConstants(iceExchangeOptions(o.iceExchange)) : ''}${o.iceLight ? `
const I0_CLEAR: f32 = ${ICE_LIGHT.clear}; const I0_CLOUDY: f32 = ${ICE_LIGHT.cloudy}; const ICE_EXT: f32 = ${ICE_LIGHT.extinction}; const ICE_TOP: f32 = ${ICE_LIGHT.surfaceLayer};${o.brineReservoir ? ` const BRINE_SHARE: f32 = ${ICE_LIGHT.reservoirShare};` : ''}` : ''}${o.meltPonds ? `
const POND_ASPECT: f32 = ${mp.aspect}; const POND_MAXF: f32 = ${mp.maxFraction}; const POND_RMIN: f32 = ${mp.runoffMin}; const POND_RSPAN: f32 = ${mp.runoffMax - mp.runoffMin}; const POND_DRAIN: f32 = ${mp.drainDays * 86400}; const POND_REFREEZE: f32 = ${mp.refreezeDays * 86400}; const POND_TAU: f32 = ${mp.opticalDepth}; const POND_LIDFULL: f32 = ${mp.lidFull}; const POND_SNOWMASK: f32 = ${mp.snowMask}; const POND_DEEP: f32 = ${mp.deepAlbedo}; const POND_WHITE: f32 = ${mp.whiteAlbedo};` : ''}${(o.categories ?? 1) > 1 ? `
const ITD_BOUNDS: array<f32, 5> = array<f32, 5>(${ICE_ITD_BOUNDS.slice(0, 5).map(wgslFloat).join(', ')});` : ''}
${o.warmLayer || o.coolSkin ? skinConstants(o) : ''}const AUTO_T: f32 = ${o.autoconversionThreshold}; const AUTO_R: f32 = ${o.autoconversionRate}; const CLOUD_LIFE: f32 = ${o.cloudLifetime}; const UPPER_LIFE: f32 = ${o.upperCloudLifetime ?? o.cloudLifetime}; const UPPER_SPLIT: bool = ${o.upperCloudLifetime != null}; const STRAT_LIFE: f32 = ${o.stratiformLifetime ?? o.cloudLifetime}; const STRAT_SPLIT: bool = ${o.stratiformLifetime != null};
const RAIN_EVAP: f32 = ${o.rainEvaporation}; const RAIN_KESSLER: bool = ${o.rainEvaporationLaw === 'kessler'}; const RAIN_CLOUDSC: bool = ${o.rainEvaporationLaw === 'cloudsc'}; const RAIN_OVERLAP: bool = ${o.rainCover === 'overlap' && (o.rainEvaporationLaw !== 'deficit' || o.rainEvaporationCeiling != null)}; const RAIN_FLOOR: f32 = ${RAIN_COVER_FLOOR}; const RAIN_COVER: f32 = ${o.rainCover === 'overlap' ? 0 : o.rainCover}; const RAIN_CEILING: bool = ${o.rainCover === 'overlap' ? o.rainEvaporationCeiling != null : rainCeilingHumidity(o.rainEvaporationCeiling, o.rainCover) < 1}; const RAIN_RH: f32 = ${o.rainCover === 'overlap' ? o.rainEvaporationCeiling ?? 1 : rainCeilingHumidity(o.rainEvaporationCeiling, o.rainCover)}; const KE_RATE: f32 = ${KESSLER_EVAPORATION.rate}; const KE_FLUX: f32 = ${KESSLER_EVAPORATION.flux}; const KE_EXP: f32 = ${KESSLER_EVAPORATION.exponent}; const KE_SHAFT: f32 = ${KESSLER_EVAPORATION.cloudsc};
const UNIFORM: bool = ${o.condensation === 'uniform'}; const BL_UNIFORM: bool = ${o.boundaryCondensation === 'uniform'}; const BL_CLOUDLAYER: bool = ${o.boundaryCondensation === 'cloudLayer' && moistTurbulence}; const ICE_SAT: bool = ${!!o.iceSaturation}; const NUCLEATION: bool = ${!!o.iceNucleation && !!o.iceSaturation}; const LFUSION: f32 = ${FUSION_HEAT}; const RHC_SURF: f32 = ${o.surfaceCriticalHumidity}; const RHC_TOP: f32 = ${o.topCriticalHumidity}; const RHC_EXP: f32 = ${o.criticalExponent};
const ICE_FALL: bool = ${o.iceFall != null}; const FALL_C: f32 = ${o.iceFall ?? 0}; const FALL_EXP: f32 = ${o.iceFallExponent};
const FOG: bool = ${o.fogDroplets !== null}; const FOG_SETTLE_LAND: f32 = ${fog.settleLand}; const FOG_SETTLE_SEA: f32 = ${fog.settleSea}; const FOG_KK_LAND: f32 = ${fog.drizzleLand}; const FOG_KK_SEA: f32 = ${fog.drizzleSea}; const FOG_THIRDS: f32 = 0.6666666666666666;
const FOG_DEP: bool = ${o.fogDeposition > 0 && o.surfaceExchange === 'roughness' && !!o.implicitDrag}; const FOG_E: f32 = ${o.fogDeposition}; const FOG_VMAX: f32 = ${o.fogDepositionLimit};
const AUTO_BL: bool = ${o.autoconversionFloor === 'boundaryLayer'}; const AUTO_MIX: bool = ${o.autoconversionFloor === 'mixingTop'}; const CLEAR_AIR: f32 = ${CLEAR_AIR}; const CIN_MAX: f32 = ${o.inhibitionThreshold}; const SHALLOW_TOP: f32 = ${o.shallowTop};
const DECK_VETO: bool = ${o.deckVeto !== false}; const COUPLED_VETO: bool = ${!!o.coupledVeto && o.turbulence !== 'dry'}; const SC_SWITCH: bool = ${o.stratocumulusInversion != null}; const SC_INVERSION: f32 = ${o.stratocumulusInversion ?? 0}; const EVAP_IN_CLOUD: bool = ${!!o.evaporationInCloud}; const AUTO_NONE: bool = ${o.autoconversionFloor === 'none'};
const DECK_OPEN: f32 = ${DECK_OPEN}; const DECK_CLOSED: f32 = ${DECK_CLOSED}; const PARCEL_VIRT: f32 = ${o.virtualBuoyancy === false ? 0 : 'VIRT'};
const CU_FLOOR: f32 = ${CUMULUS_FLOOR}; const CU_K0: i32 = ${o.cumulusK0 ?? 0}; const CU_C: f32 = ${o.cumulusClosure}; const CU_EPS: f32 = ${o.cumulusEntrainment}; const CU_DEL: f32 = ${o.cumulusDetrainment}; const CU_SOURCE: f32 = ${o.cumulusSourceDepth}; const CU_LOSS: f32 = ${o.cumulusBoundaryLoss};
const CU_FRIC: f32 = ${o.cumulusFriction}; const CU_OVER: f32 = ${o.cumulusOvershoot === 'kinetic' ? 1 : o.cumulusOvershoot}; const CU_KINETIC: bool = ${o.cumulusOvershoot === 'kinetic'}; const CU_WU: f32 = ${o.cumulusUpdraft}; const CU_RAIN: bool = ${o.cumulusRain != null}; const CU_RAIN_Q: f32 = ${o.cumulusRain ?? 0}; const CU_LOWEST: bool = ${o.cumulusSource === 'lowest'};
const CU_CARRY: bool = ${o.cumulusAscent === 'kinetic'}; const CU_BY_Z: bool = ${o.cumulusEntrainmentHeight != null}; const CU_EPS_Z: f32 = ${o.cumulusEntrainmentHeight ?? 0};
const CU_LOADING: f32 = ${o.virtualBuoyancy === false ? 0 : 1}; const CU_CLOUD: bool = ${o.cumulusCloud !== false && o.cloudCover === 'pdf'}; const CU_MEMORY: f32 = ${o.cumulusMemory}; const CU_TRACE: f32 = ${CUMULUS_TRACE};
const PL_SEPARATE: bool = ${o.plumeClosure === 'separate' && o.convectionType === 'top'}; const PL_BY_DEPTH: bool = ${o.convectionType === 'cloudDepth'}; const PL_PARCEL: bool = ${o.convectionType === 'testParcel'}; const PL_MIXED: bool = ${o.plumePhase === 'mixed'}; const PL_SUNDQVIST: bool = ${o.plumeConversion === 'sundqvist'}; const SQ_C00: f32 = ${IFS_PRECIPITATION.conversion}; const SQ_LIQ: f32 = ${IFS_PRECIPITATION.liquidFactor}; const SQ_CRIT: f32 = ${IFS_PRECIPITATION.critical}; const SQ_SEA: f32 = ${IFS_PRECIPITATION.seaThreshold}; const SQ_LAND: f32 = ${IFS_PRECIPITATION.landThreshold}; const SQ_BF: f32 = ${IFS_PRECIPITATION.bergeron}; const SQ_ICE: f32 = ${IFS_PRECIPITATION.ice}; const SQ_SPEED: f32 = ${IFS_PRECIPITATION.speed}; const SQ_VSCALE: f32 = ${IFS_PRECIPITATION.velocityScale}; const TP_EPS: f32 = ${TEST_PARCEL.entrainment}; const TP_REMOVE: f32 = ${TEST_PARCEL.removal}; const PL_IFS: bool = ${o.plumeEntrainmentLaw === 'ifs'}; const IFS_EPS: f32 = ${IFS_ENTRAINMENT.entrainment}; const IFS_RH: f32 = ${IFS_ENTRAINMENT.humidity}; const IFS_DEL: f32 = ${IFS_ENTRAINMENT.detrainment}; const IFS_DRH: f32 = ${IFS_ENTRAINMENT.detrainmentHumidity}; const IFS_DRAG: f32 = ${IFS_ENTRAINMENT.drag}; const DEEP_DEPTH: f32 = ${DEEP_CLOUD_DEPTH}; const PL_RELAXED: bool = ${o.plumeClosure !== 'maximum'}; const PL_LOWEST: bool = ${o.plumeSource === 'lowest'}; const PL_UNDILUTE: bool = ${o.plumeCapeParcel === 'undilute'}; const PL_W0: f32 = ${o.plumeVelocity}; const PL_ACC: f32 = ${o.plumeAcceleration}; const PL_DRAG: f32 = ${o.plumeDrag}; const PL_EPS: f32 = ${o.plumeEntrainment}; const PL_FLOOR: f32 = ${o.plumeEntrainmentFloor}; const PL_GROWTH: f32 = ${o.plumeMassGrowth};
const PL_MOMENTUM: bool = ${!!o.plumeMomentum}; const PL_RETYPE: bool = ${o.convectionRetype === true && o.convectionType === 'testParcel'}; const PL_BUOYANT_F: bool = ${o.plumeConsumption === 'buoyant'}; const PL_RAIN_RATE: f32 = ${o.plumeRainRate}; const PL_RAIN_Q: f32 = ${o.plumeRainThreshold}; const PL_EVAP: f32 = ${o.plumeRainEvaporation}; const DD_SHARE: f32 = ${o.downdraftShare}; const DD_EPS: f32 = ${o.downdraftEntrainment}; const PL_CAPE: f32 = ${o.plumeCape}; const PL_TAU: f32 = ${o.plumeRelaxation}; const DEEP_REFERENCE: f32 = ${DEEP_REFERENCE};
const PL_SURFACE50: bool = ${o.plumeSourceDepth === 'surface50'}; const EX_COEF: f32 = ${SOURCE_EXCESS.coefficient}; const EX_T: f32 = ${SOURCE_EXCESS.temperature}; const EX_Q: f32 = ${SOURCE_EXCESS.humidity};
const EX_LAYER: bool = ${o.excessVelocity === 'surfaceLayer'}; const EX_SCALE: f32 = ${SOURCE_EXCESS.scale}; const EX_STAB: f32 = ${SOURCE_EXCESS.layer}; const EX_KARMAN: f32 = ${SOURCE_EXCESS.karman}; const EX_USTAR: f32 = ${SOURCE_EXCESS.friction}; const EX_VIRT: f32 = ${SOURCE_EXCESS.virtual};
const PL_ELEVATED: bool = ${o.plumeDeparture !== 'surface'}; const PL_STABLE: bool = ${o.plumeDeparture === 'elevatedStable'}; const DEP_DEPTH: f32 = ${DEPARTURE.depth}; const DEP_DT: f32 = ${DEPARTURE.temperature}; const DEP_DQ: f32 = ${DEPARTURE.humidity}; const DEP_OWN: bool = ${DEPARTURE.reference === 'departure'};
const PL_BECHTOLD: bool = ${o.capeClosure === 'bechtold'}; const BT_POSITIVE: bool = ${o.pcapeBoundary === 'positive'}; const BT_MINIMUM: f32 = ${o.pcapeMinimum}; const BT_LAND_MINIMUM: bool = ${o.pcapeMinimumOver === 'land'}; const BT_SEA: bool = ${o.pcapeTimescale === 'sea'}; const BT_SCALE: f32 = ${BECHTOLD.resolution / BECHTOLD.reference}; const BT_SHORT: f32 = ${BECHTOLD.shortest}; const BT_LONG: f32 = ${BECHTOLD.longest}; const BT_WIND: f32 = ${BECHTOLD.boundaryWind}; const BT_TSTAR: f32 = ${BECHTOLD.temperatureScale}; const SUB_K: i32 = ${o.subcloudLayers ?? 0};
const BL_ENTRAIN: bool = ${entrainment.efficiency > 0 || entrainment.shear > 0}; const BL_SUBSIDENCE: bool = ${!!entrainment.subsidence}; const BL_A: f32 = ${entrainment.efficiency}; const BL_AS: f32 = ${entrainment.shear}; const BL_WEMAX: f32 = ${entrainment.cap}; const BL_BMIN: f32 = ${entrainment.jumpFloor}; const BL_ONSET: f32 = ${entrainment.shearOnset}; const RIC: f32 = ${o.richardsonCritical}; const KARMAN: f32 = ${o.vonKarman}; const STABILITY: bool = ${o.stability ? 'true' : 'false'}; const KTOP: i32 = ${o.kTop}; const BL_CG: f32 = ${o.countergradient ?? 0}; const BL_HB: bool = ${o.velocityScale === 'holtslagBoville'};
const LANDED: bool = ${!!o.landed}; const LANDC: f32 = ${o.landHeatCapacity}; const BUCKET: f32 = ${o.bucketCapacity}; const WETT: f32 = ${o.wetnessThreshold}; const ALB_LAND: f32 = ${o.landAlbedo}; const VEGETATED: bool = ${!!o.vegetation}; const ALB_BARE: f32 = ${o.bareAlbedo}; const ALB_VEG: f32 = ${o.vegetatedAlbedo}; const DARKENING: bool = ${darkening !== false}; const DARK_SURFACE: bool = ${darkening === 'surface'}; const ALB_WETSOIL: f32 = ${o.wetSoilAlbedo}; const DARK_FROM: f32 = ${wetting[0]}; const DARK_SPAN: f32 = ${wetting[1] - wetting[0]}; const ROOTCAP: f32 = ${o.rootZoneCapacity};
const MLM_DECK: bool = ${!!o.mixedLayerDeck}; const STRATUS_SOLAR: bool = ${!!o.stratusSolar}; const MLM_SUBSIDENCE: f32 = ${o.stratusSubsidence}; const MLM_MININV: f32 = ${o.minimumInversion}; const MLM_CEILINV: f32 = ${o.ceilingInversion ?? o.minimumInversion}; const MLM_MEMORY: f32 = ${o.subsidenceMemory};
const MLM_LEVELS: i32 = ${m.cloudLevels}; const MLM_NODES: i32 = ${m.cloudLevels + 1}; const MLM_BUOYANCY: bool = ${m.closure === 'buoyancy'}; const MLM_DELTA: f32 = 1.0 / EPSILON - 1.0; const MLM_LC: f32 = LHEAT / CP;
const MLM_A1: f32 = ${m.entrainmentEfficiency}; const MLM_A2: f32 = ${m.evaporativeEnhancement}; const MLM_AMAX: f32 = ${m.maximumEfficiency}; const MLM_WEMAX: f32 = ${m.maximumEntrainment}; const MLM_MINJUMP: f32 = ${m.minimumJump};
const MLM_ONSET: f32 = ${m.decouplingOnset}; const MLM_DRATIO: f32 = ${m.decoupledRatio}; const MLM_DCOVER: f32 = ${m.decoupledCover}; const DYC_F0: f32 = ${DYCOMS_LONGWAVE.F0}; const DYC_F1: f32 = ${DYCOMS_LONGWAVE.F1}; const DYC_K: f32 = ${DYCOMS_LONGWAVE.kappa};
const MLM_PASSES: i32 = ${o.subsidenceSmoothing}; const MLM_FRACTION: bool = ${o.deckSlab === 'fraction'}; const MLM_INTERPOLATE: bool = ${o.deckReference === 'interpolate'}; const MLM_PROGNOSTIC: bool = ${o.prognosticHeight ? 'true' : 'false'}; const MLM_GATEMEM: f32 = ${o.gateMemory}; const MLM_UNDECIDED: f32 = ${UNDECIDED}; const MLM_HMEM: f32 = ${m.heightMemory}; const MLM_HMAX: f32 = ${m.maximumHeight}; const MLM_REST_INVERSION: bool = ${o.deckRest !== 'depth'}; const MLM_REST_REGIME: bool = ${o.deckRest === 'regime' && moistTurbulence}; const MLM_REENTRY: bool = ${!!o.deckReentry}; const MLM_CUCEIL: f32 = ${o.cumulusCeiling}; const MLM_SUBGRID: bool = ${deckInversion === 'subgrid'}; const DECK_TOP: bool = ${deckCloud === 'top'}; const DECK_ABOVE: bool = ${deckResolved === 'above'};
const ALB_ICESHEET: f32 = ${o.iceSheetAlbedo}; const ICE_BALANCE: bool = ${!!o.iceSheetBalance}; const SNOWCAP: f32 = ${o.snowCap}; const ALB_BAREICE: f32 = ${o.bareIceAlbedo}; const SURFCAP: f32 = ${o.surfaceCapacity}; const PERCT: f32 = ${o.percolationTime}; const RSTOM: f32 = ${o.stomatalResistance}; const GROWCOLD: f32 = ${o.growthColdest}; const GROWWARM: f32 = ${o.growthWarmest}; const VEG_DRY: f32 = ${o.dryWetness}; const VEG_WET: f32 = ${o.wetWetness}; const VEG_GROW: f32 = ${o.growthTime}; const VEG_DECLINE: f32 = ${o.declineTime}; const VEG_SNOW: f32 = ${o.snowDeclineTime}; const ALB_SNOW: f32 = ${o.snowAlbedo}; const FULLSNOW: f32 = ${o.fullSnow}; const LFUS: f32 = ${o.latentHeatFusion};
const ALB_OLDSNOW: f32 = ${o.oldSnowAlbedo}; const MASKED: bool = ${!!o.snowMasking && !!o.vegetation}; const ALB_FOREST: f32 = ${o.forestSnowAlbedo}; const CLOSED_CANOPY: f32 = ${o.closedCanopy}; const CANOPY_MEM: f32 = ${o.canopyMemory};
const TREELINE: bool = ${!!o.treeline}; const SEASON_C: f32 = ${o.seasonThreshold}; const SEASON_K: f32 = ${MELTING_POINT + o.seasonThreshold}; const SEASON_SHORTEST: f32 = ${o.minimumSeason / 365}; const SEASON_MEM: f32 = ${o.seasonMemory}; const TREE_LO: f32 = ${o.treelineWarmth[0]}; const TREE_SPAN: f32 = ${o.treelineWarmth[1] - o.treelineWarmth[0]}; const TREE_GROW: f32 = ${o.treeGrowthTime}; const TREE_DECLINE: f32 = ${o.treeDeclineTime};
const REF_RESIST: f32 = ${REFERENCE_RESISTANCE}; const GATED: bool = ${!!o.treeline && !!o.treeMoisture}; const MOIST_MEM: f32 = ${o.moistureMemory}; const ARID_LO: f32 = ${o.forestAridity[0]}; const ARID_SPAN: f32 = ${o.forestAridity[1] - o.forestAridity[0]};
const GRASSY: bool = ${!!o.grassland && !!o.vegetation}; const ALB_FORESTV: f32 = ${o.forestAlbedo}; const ALB_GRASS: f32 = ${o.grassAlbedo}; const GRASS_SNOW: f32 = ${o.grassSnowDarkening};
const HUMIC: bool = ${!!o.soilCarbon && !!o.vegetation}; const ALB_MINERAL: f32 = ${o.mineralAlbedo}; const ALB_HUMUS: f32 = ${o.humusAlbedo}; const HUMUS_SCALE: f32 = ${100 / (o.topsoilMass * o.organicScale)};
const LITTER_IN: f32 = ${o.litterInput}; const LITTER_TREE: f32 = ${o.treeLitter}; const LITTER_GRASS: f32 = ${o.grassLitter}; const DECAY_RATE: f32 = ${1 / o.soilTurnover}; const DECAY_WILT: f32 = ${o.decompositionWilting}; const DECAY_OPT: f32 = ${0.5 * (1 + o.decompositionWilting)}; const CARBON_ACC: f32 = ${o.carbonAcceleration};
const LT_E: f32 = ${LLOYD_TAYLOR.activation}; const LT_REF: f32 = ${1 / LLOYD_TAYLOR.reference}; const LT_T0: f32 = ${LLOYD_TAYLOR.offset}; const MIAMI_A: f32 = ${MIAMI[0]}; const MIAMI_B: f32 = ${MIAMI[1]};
const HELD_SHARE: f32 = ${startPlaceholders(o).neutral.share}; const HELD_NEUTRAL_C: f32 = ${startPlaceholders(o).neutral.carbon}; const HELD_GREEN_C: f32 = ${startPlaceholders(o).green.carbon};
${exchangeConstants(o)}${o.soilColumn ? `\n${soilConstants(o.soilColumn)}` : ''}${mac ? aerosolConstants(o) : ''}${o.deepCapacity > 0 ? `\nconst DEEPCAP: f32 = ${o.deepCapacity};` : ''}`;
}

const MEMORY_OPTICS = [`fn cloudOptics(T: f32, continental: bool) -> vec2<f32> {
  let liquid = clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
`, `fn cloudOptics(T: f32, continental: bool) -> vec2<f32> { return cloudOpticsAt(T, continental, clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0)); }
fn cloudOpticsAt(T: f32, continental: bool, liquid: f32) -> vec2<f32> {
`];
const PHASE_RE = /clamp\(\(([^()]+) - ICE_T\) \/ \(LIQUID_T - ICE_T\), 0\.0, 1\.0\)/g;
function applyPhaseCurve(text) {
  return text.replace(PHASE_RE, 'phaseLiquid($1)');
}
export const physicsFunctions = (o) => {
  let text = o.aerosol === 'mac' || o.aerosol === 'prognostic' ? aerosolLight(PHYSICS_FUNCTIONS) : PHYSICS_FUNCTIONS;
  if (o.iceSizeFix) text = patchOnce(text, [
    '  let crystal = 0.5 * (326.3 + c * (12.42 + c * (0.197 + c * 0.0012)));',
    `  let crystal = min(${ICE_EC_MAX}.0, (326.3 + c * (12.42 + c * (0.197 + c * 0.0012))) / ${ICE_EC_RATIO});`,
  ], 'physics functions');
  if (o.lwIceScattering) text = patchOnce(text, [
    '  let infrared = IR_DIFFUSIVITY * 1000.0 * (liquid * LIQUID_IR + (1.0 - liquid) * (0.005 + 1.0 / crystal));',
    `  let infrared = IR_DIFFUSIVITY * 1000.0 * (liquid * LIQUID_IR + (1.0 - liquid) * ${LW_ICE_SCATTERING} * (0.005 + 1.0 / crystal));`,
  ], 'physics functions');
  if (o.cloudPhase === 'memory') text = patchOnce(text, MEMORY_OPTICS, 'physics functions');
  if (o.phaseExponent !== undefined && o.phaseExponent !== 1) {
    const p = wgslFloat(o.phaseExponent);
    const prognostic = o.aerosol === 'prognostic';
    const spectralAerosol = o.aerosol === 'mac' || prognostic;
    const aerosolPhase = o.aerosolPhase === undefined ? spectralAerosol : o.aerosolPhase;
    if (aerosolPhase) {
      const dm = wgslFloat(o.phaseExponent - 1), sc = wgslFloat(prognostic ? PROGNOSTIC_PHASE_SCALE : AEROSOL_PHASE_SCALE);
      const fineExpr = o.marineDms ? 'max(0.0, macField(0, i) - max(0.0, PH[PH_DMSTAU + i]))' : 'macField(0, i)';
      const inpExpr = prognostic ? `${fineExpr} + 10.0 * macField(1, i) * max(0.0, macField(3, i) - ${wgslFloat(SALT_ABSORPTION_FLOOR)})` : 'macField(0, i) + 10.0 * macField(1, i) * macField(3, i)';
      text = `var<private> PHASE_EXP_CELL: f32 = 1.0;\nfn setAerosolPhase(i: i32) { let inp = ${inpExpr}; PHASE_EXP_CELL = 1.0 + ${dm} * exp(-inp / ${sc}); }\nfn phaseLiquid(T: f32) -> f32 { let u = clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0); return 1.0 - pow(1.0 - u, PHASE_EXP_CELL); }\nfn phaseSlope(T: f32) -> f32 { let span = 1.0 / (LIQUID_T - ICE_T); let u = clamp((T - ICE_T) * span, 0.0, 1.0); let base = max(0.0, 1.0 - u); let e = PHASE_EXP_CELL - 1.0; if (base <= 0.0) { return select(0.0, PHASE_EXP_CELL * span, e == 0.0); } return PHASE_EXP_CELL * pow(base, e) * span; }\n` + applyPhaseCurve(text);
    } else {
      text = `fn phaseLiquid(T: f32) -> f32 { let u = clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0); return 1.0 - pow(1.0 - u, ${p}); }\nfn phaseSlope(T: f32) -> f32 { let span = 1.0 / (LIQUID_T - ICE_T); let u = clamp((T - ICE_T) * span, 0.0, 1.0); let base = max(0.0, 1.0 - u); if (base <= 0.0) { return 0.0; } return ${p} * pow(base, ${wgslFloat(o.phaseExponent - 1)}) * span; }\n` + applyPhaseCurve(text);
    }
  }
  if (o.bergeronScaling === 'inp') {
    const prognostic = o.aerosol === 'prognostic';
    const spectralAerosol = o.aerosol === 'mac' || prognostic;
    const sc = wgslFloat(prognostic ? PROGNOSTIC_PHASE_SCALE : AEROSOL_PHASE_SCALE);
    const fineExpr = o.marineDms ? 'max(0.0, macField(0, i) - max(0.0, PH[PH_DMSTAU + i]))' : 'macField(0, i)';
    text = (spectralAerosol ? `fn aerosolInp(i: i32) -> f32 { let inp = ${fineExpr} + 10.0 * macField(1, i) * max(0.0, macField(3, i) - ${wgslFloat(SALT_ABSORPTION_FLOOR)}); return 1.0 - exp(-inp / ${sc}); }\n` : 'fn aerosolInp(i: i32) -> f32 { return 1.0; }\n') + text;
  }
  if (o.aerosolDroplet && (o.aerosol === 'mac' || o.aerosol === 'prognostic')) {
    const t = TWOMEY_DROPLET, span = wgslFloat(DUST_COARSE_ABSORPTION - SALT_ABSORPTION_FLOOR);
    const dmsW = o.dmsTwomey ? DMS_TWOMEY.dmsWeight : t.dmsWeight;
    const seaMinR = o.dmsTwomey ? DMS_TWOMEY.seaMinRadius : t.seaRange[0];
    text = `var<private> DROP_CELL: f32 = DROP_SEA;
fn aerosolDroplet(i: i32, continental: bool) -> f32 {
  let fine = max(0.0, macField(0, i));
  let coarse = max(0.0, macField(1, i));
  let dustShare = clamp((macField(3, i) - ${wgslFloat(SALT_ABSORPTION_FLOOR)}) / ${span}, 0.0, 1.0);
${o.marineDms ? `  let dmsTau = max(0.0, PH[PH_DMSTAU + i]);
  let ccn = coarse * (1.0 - dustShare) + ${wgslFloat(t.fineWeight)} * max(0.0, fine - dmsTau) + ${wgslFloat(dmsW)} * dmsTau;` : `  let ccn = coarse * (1.0 - dustShare) + ${wgslFloat(t.fineWeight)} * fine;`}
  if (continental) { return clamp(${wgslFloat(t.landBase)} * pow(${wgslFloat(t.landRef)} / max(${wgslFloat(t.landMin)}, ccn), ${wgslFloat(t.landExp)}), ${wgslFloat(t.landRange[0])}, ${wgslFloat(t.landRange[1])}); }
  return clamp(DROP_SEA * pow(${wgslFloat(t.seaRef)} / max(${wgslFloat(t.seaMin)}, ccn), ${wgslFloat(t.seaExp)}), ${wgslFloat(seaMinR)}, ${wgslFloat(t.seaRange[1])});
}
fn setAerosolDroplet(i: i32) { DROP_CELL = aerosolDroplet(i, PH[PH_LAND + i] > 0.5 && !(PH[PH_LAND + i] > 1.5)); }
` + patchOnce(text, ['let droplet = select(DROP_SEA, DROP_LAND, continental);', 'let droplet = DROP_CELL;'], 'aerosolDroplet');
  }
  if (o.thinAlbedoCurve) text = patchOnce(text, [
    '  let bare = water + (bareIce - water) * min(1.0, h / FULLALB);',
    '  let bare = water + (bareIce - water) * min(1.0, atan(4.0 * h) / atan(4.0 * FULLALB));',
  ], 'physics functions');
  if (o.meltPonds) {
    text += `
fn pondCoverAlbedo(h: f32, water: f32, snow: f32, T: f32, snowAlbedo: f32, vp: f32, lid: f32) -> f32 {
  if (h <= 0.0) { return water; }
  let bareT = ALB_ICE + (POND_WHITE - ALB_ICE) * clamp((T - MELTING + ICE_MELTRANGE) / ICE_MELTRANGE, 0.0, 1.0);
  let unpond = water + (bareT - water) * ${o.thinAlbedoCurve ? 'min(1.0, atan(4.0 * h) / atan(4.0 * FULLALB))' : 'min(1.0, h / FULLALB)'};
  let ap = min(POND_MAXF, sqrt(max(0.0, vp) / POND_ASPECT));
  let hp = min(0.9 * h, POND_ASPECT * ap);
  let apEff = ap * max(0.0, 1.0 - snow / POND_SNOWMASK);
  let aPondOpen = POND_DEEP + (unpond - POND_DEEP) * exp(-hp / POND_TAU);
  let aPondEff = aPondOpen + (unpond - aPondOpen) * min(1.0, lid / POND_LIDFULL);
  let snowPart = unpond + min(1.0, snow / FULLSNOW_ICE) * (select(ALB_ICESNOW, snowAlbedo, AGEING) - unpond);
  return (1.0 - apEff) * snowPart + apEff * aPondEff;
}
fn evolvePond(i: i32, dm: f32, T: f32, hCur: f32, Aold: f32, Anew: f32, dt: f32) {
  let r = POND_RMIN + POND_RSPAN * (1.0 - Aold);
  var vp = PH[PH_PONDV + i] + (1.0 - r) * dm;
  var lid = PH[PH_PONDL + i];
  if (T < MELTING - 0.5) {
    if (T < MELTING - 2.0) { vp *= exp(-dt / POND_REFREEZE); }
    let ap0 = min(POND_MAXF, sqrt(max(0.0, vp) / POND_ASPECT));
    let hp0 = min(0.9 * hCur, POND_ASPECT * ap0);
    lid = select(0.0, min(hp0, lid + COND * (MELTING - T) / (LATENT_ICE * max(lid, 0.01)) * dt), vp > 0.0);
  } else {
    lid = max(0.0, lid - dm);
    let hClamp = clamp(hCur, 0.2, 1.5);
    vp *= exp(-dt / (POND_DRAIN * hClamp));
  }
  let ap = min(POND_MAXF, sqrt(max(0.0, vp) / POND_ASPECT));
  let hp = min(0.9 * hCur, POND_ASPECT * ap);
  vp = min(vp, ap * hp);
  lid = min(lid, hp);
  if (Anew > Aold && Anew > 0.0) { let sc = Aold / Anew; vp *= sc; lid *= sc; }
  PH[PH_PONDV + i] = vp;
  PH[PH_PONDL + i] = lid;
}`;
  }
  if ((o.categories ?? 1) > 1) {
    text += `
fn itdBracket(h: f32) -> u32 {
  for (var n: u32 = 0u; n < 4u; n++) { if (h < ITD_BOUNDS[n + 1u]) { return n; } }
  return 4u;
}
fn cat0MeltOut(hOld: f32, delta: f32) -> f32 {
  if (!(delta > 0.0 && hOld > 0.0)) { return 0.0; }
  let H1 = ITD_BOUNDS[1u];
  let hm = min(hOld, H1);
  if (hm <= H1 / 3.0) {
    let L = 3.0 * hm; let x = min(delta, L) / L;
    return 2.0 * x - x * x;
  }
  if (hm >= 2.0 * H1 / 3.0) {
    let xL = 3.0 * hm - 2.0 * H1;
    if (delta <= xL) { return 0.0; }
    let L = H1 - xL; let x = select(1.0, min(delta - xL, L) / L, L > 0.0);
    return x * x;
  }
  let x = min(delta, H1) / H1; let r = hm / H1;
  return x * (4.0 - 6.0 * r + (6.0 * r - 3.0) * x);
}
fn linearPdfTransfer(aD: f32, vD: f32, sD: f32, eD: f32, xL: f32, xR: f32, u1: f32, u2: f32) -> vec4<f32> {
  let W = xR - xL;
  if (!(aD > 0.0 && W > 0.0)) { return vec4<f32>(0.0); }
  let etaM = vD / aD - xL;
  if (!(etaM > 0.0 && etaM < W)) { return vec4<f32>(0.0); }
  var etaL = 0.0; var etaR = W; var g0 = 0.0; var g1 = 0.0;
  if (etaM <= W / 3.0) {
    etaR = 3.0 * etaM; g0 = 2.0 / etaR; g1 = -2.0 / (etaR * etaR);
  } else if (etaM >= 2.0 * W / 3.0) {
    etaL = 3.0 * etaM - 2.0 * W; let L = W - etaL; g0 = -2.0 * etaL / (L * L); g1 = 2.0 / (L * L);
  } else {
    g0 = (4.0 * W - 6.0 * etaM) / (W * W); g1 = (12.0 * etaM - 6.0 * W) / (W * W * W);
  }
  let p1 = max(u1, etaL); let p2 = min(u2, etaR);
  if (!(p2 > p1)) { return vec4<f32>(0.0); }
  let dp = p2 - p1; let dp2 = p2 * p2 - p1 * p1; let dp3 = p2 * p2 * p2 - p1 * p1 * p1;
  let da = min(aD, max(0.0, aD * (g0 * dp + 0.5 * g1 * dp2)));
  let dv = min(vD, max(0.0, xL * da + aD * (0.5 * g0 * dp2 + (1.0 / 3.0) * g1 * dp3)));
  let f = da / aD;
  return vec4<f32>(da, dv, f * sD, f * eD);
}
fn itdRemap(a: ptr<function, array<f32, 5>>, v: ptr<function, array<f32, 5>>, s: ptr<function, array<f32, 5>>, e: ptr<function, array<f32, 5>>, hOld: array<f32, 5>) {
  var dh: array<f32, 5>;
  for (var n: u32 = 0u; n < 5u; n++) { dh[n] = select(0.0, (*v)[n] / (*a)[n] - hOld[n], (*a)[n] > 0.0 && hOld[n] > 0.0); }
  var Hnew: array<f32, 5>;
  Hnew[0u] = 0.0;
  var mono = true;
  for (var k: u32 = 1u; k < 5u; k++) {
    let leftOn = (*a)[k - 1u] > 0.0 && hOld[k - 1u] > 0.0;
    let rightOn = (*a)[k] > 0.0 && hOld[k] > 0.0;
    var dH = 0.0;
    if (leftOn && rightOn) {
      let span = hOld[k] - hOld[k - 1u];
      let raw = select(0.5 * (dh[k - 1u] + dh[k]), dh[k - 1u] + (ITD_BOUNDS[k] - hOld[k - 1u]) / span * (dh[k] - dh[k - 1u]), span > 1.0e-12);
      dH = clamp(raw, min(dh[k - 1u], dh[k]), max(dh[k - 1u], dh[k]));
    } else if (leftOn) { dH = dh[k - 1u]; }
    else if (rightOn) { dH = dh[k]; }
    Hnew[k] = ITD_BOUNDS[k] + dH;
    let upperBound = select(1.0e30, ITD_BOUNDS[min(k + 1u, 4u)], k < 4u);
    if (!(Hnew[k] > Hnew[k - 1u] && Hnew[k] > ITD_BOUNDS[k - 1u] && Hnew[k] < upperBound)) { mono = false; }
  }
  if (mono) {
    var da: array<f32, 5>; var dv: array<f32, 5>; var ds: array<f32, 5>; var de: array<f32, 5>;
    for (var n: u32 = 0u; n < 5u; n++) { da[n] = 0.0; dv[n] = 0.0; ds[n] = 0.0; de[n] = 0.0; }
    for (var k: u32 = 1u; k < 5u; k++) {
      if (Hnew[k] > ITD_BOUNDS[k]) {
        let d = k - 1u; let r = k; let xL = Hnew[k - 1u]; let xR = Hnew[k];
        let t = linearPdfTransfer((*a)[d], (*v)[d], (*s)[d], (*e)[d], xL, xR, max(0.0, ITD_BOUNDS[k] - xL), xR - xL);
        da[d] -= t.x; dv[d] -= t.y; ds[d] -= t.z; de[d] -= t.w;
        da[r] += t.x; dv[r] += t.y; ds[r] += t.z; de[r] += t.w;
      } else if (Hnew[k] < ITD_BOUNDS[k]) {
        let d = k; let r = k - 1u; let xL = Hnew[k]; let hD = select(0.0, (*v)[d] / (*a)[d], (*a)[d] > 0.0);
        let xR = select(Hnew[min(k + 1u, 4u)], 3.0 * hD - 2.0 * xL, d == 4u);
        let t = linearPdfTransfer((*a)[d], (*v)[d], (*s)[d], (*e)[d], xL, xR, 0.0, min(xR - xL, ITD_BOUNDS[k] - xL));
        da[d] -= t.x; dv[d] -= t.y; ds[d] -= t.z; de[d] -= t.w;
        da[r] += t.x; dv[r] += t.y; ds[r] += t.z; de[r] += t.w;
      }
    }
    for (var n: u32 = 0u; n < 5u; n++) {
      (*a)[n] = max(0.0, (*a)[n] + da[n]); (*v)[n] = max(0.0, (*v)[n] + dv[n]);
      (*s)[n] = max(0.0, (*s)[n] + ds[n]); (*e)[n] += de[n];
    }
  }
  var na: array<f32, 5>; var nv: array<f32, 5>; var ns: array<f32, 5>; var ne: array<f32, 5>;
  for (var n: u32 = 0u; n < 5u; n++) { na[n] = 0.0; nv[n] = 0.0; ns[n] = 0.0; ne[n] = 0.0; }
  for (var n: u32 = 0u; n < 5u; n++) {
    if ((*a)[n] > 0.0) {
      let m = itdBracket((*v)[n] / (*a)[n]);
      na[m] += (*a)[n]; nv[m] += (*v)[n]; ns[m] += (*s)[n]; ne[m] += (*e)[n];
    } else if ((*v)[n] != 0.0 || (*s)[n] != 0.0 || (*e)[n] != 0.0) {
      na[n] += (*a)[n]; nv[n] += (*v)[n]; ns[n] += (*s)[n]; ne[n] += (*e)[n];
    }
  }
  for (var n: u32 = 0u; n < 5u; n++) { (*a)[n] = na[n]; (*v)[n] = nv[n]; (*s)[n] = ns[n]; (*e)[n] = ne[n]; }
}
fn iceCellAlbedo(i: i32, h: f32, water: f32, snow: f32, T: f32, snowAlbedo: f32) -> f32 {
  if (h <= 0.0) { return water; }
${o.meltPonds ? '  let vp = PH[PH_PONDV + i]; let lid = PH[PH_PONDL + i];\n' : ''}  var sumA = 0.0; var sumAlb = 0.0;
  for (var n: u32 = 0u; n < 5u; n++) {
    let idx = i32(n) * C + i;
    let an = PH[PH_CATA + idx];
    if (an > 0.0) {
      sumA += an;
      sumAlb += an * ${o.meltPonds ? 'pondCoverAlbedo(PH[PH_CATV + idx] / an, water, PH[PH_CATS + idx] / an, PH[PH_CATT + idx], snowAlbedo, vp, lid)' : 'surfaceAlbedo(PH[PH_CATV + idx] / an, water, PH[PH_CATS + idx] / an, PH[PH_CATT + idx], snowAlbedo)'};
    }
  }
  if (sumA > 0.0) { return sumAlb / sumA; }
  return ${o.meltPonds ? 'pondCoverAlbedo(h, water, snow, T, snowAlbedo, vp, lid)' : 'surfaceAlbedo(h, water, snow, T, snowAlbedo)'};
}`;
  } else if (o.meltPonds) {
    text += `
fn iceCellAlbedo(i: i32, h: f32, water: f32, snow: f32, T: f32, snowAlbedo: f32) -> f32 {
  return pondCoverAlbedo(h, water, snow, T, snowAlbedo, PH[PH_PONDV + i], PH[PH_PONDL + i]);
}`;
  }
  return text;
};
export const PHYSICS_FUNCTIONS = `
fn esat(T: f32) -> f32 { return 611.2 * exp(17.67 * (T - 273.15) / (T - 29.65)); }
fn qsat(T: f32, p: f32) -> f32 { let es = esat(T); let dry = p - (1.0 - EPSILON) * es; return select(1.0, EPSILON * es / dry, dry > 0.0); }
fn smallRate(x: f32) -> f32 { return select(1.0 - exp(-x), x * (1.0 - 0.5 * x), x < 1e-3); }
fn cloudSat(T: f32, p: f32) -> vec2<f32> {
  let alpha = select(1.0, clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0), ICE_SAT);
  var es = esat(T);
  if (alpha < 1.0) { es = alpha * es + (1.0 - alpha) * 611.21 * exp(22.587 * (T - 273.16) / (T + 0.7)); }
  let dry = p - (1.0 - EPSILON) * es;
  let qs = select(1.0, EPSILON * es / dry, dry > 0.0);
  return vec2<f32>(qs, qs * (LHEAT + (1.0 - alpha) * LFUSION) / (RVAP * T * T));
}
fn criticalProfile(p: f32, ps: f32) -> f32 { return RHC_TOP + (RHC_SURF - RHC_TOP) * exp(1.0 - pow(ps / p, RHC_EXP)); }
fn uniformWidth(s: vec2<f32>, p: f32, ps: f32) -> f32 {
  let rhc = criticalProfile(p, ps);
  return (1.0 - rhc) * s.x / (1.0 + LHEAT * s.y / CP);
}
fn plumeSeen(seen: f32, cu: vec2<f32>, mass: f32) -> f32 {
  if (!PDF_COVER || !(cu.y * mass > 0.0)) { return seen; }
  return max(seen, cu.x * smallRate(cu.y * mass / (cu.x * VISIBLE_PATH)));
}
fn uniformCover(qc: f32, b: f32) -> f32 {
  if (qc >= b) { return 1.0; }
  if (qc > 0.0) { return sqrt(qc / b); }
  return 0.0;
}
fn openWaterAlbedo(mu: f32) -> f32 { return 0.026 / (pow(mu, 1.7) + 0.065) + 0.15 * (mu - 0.1) * (mu - 0.5) * (mu - 1.0); }
fn surfaceAlbedo(h: f32, water: f32, snow: f32, T: f32, snowAlbedo: f32) -> f32 {
  if (h <= 0.0) { return water; }
  let bareIce = ALB_ICE + (ALB_ICEMELT - ALB_ICE) * clamp((T - MELTING + ICE_MELTRANGE) / ICE_MELTRANGE, 0.0, 1.0);
  let bare = water + (bareIce - water) * min(1.0, h / FULLALB);
  return bare + (select(ALB_ICESNOW, snowAlbedo, AGEING) - bare) * min(1.0, snow / FULLSNOW_ICE);
}
fn agedSnow(albedo: f32, T: f32, dt: f32, floor: f32) -> f32 {
  let days = dt / 86400.0;
  if (T >= MELTING - WETSNOW) { return floor + (albedo - floor) * exp(-SNOW_MELTAGE * days); }
  var pace = 1.0;
  if (AGE_ACT > 0.0) { pace = min(1.0, exp(AGE_ACT * (T - MELTING) / (MELTING * T))); }
  return max(floor, albedo - SNOW_COLDAGE * pace * days);
}
fn refreshedSnow(albedo: f32, fall: f32) -> f32 { return albedo + min(1.0, fall / SNOW_REFRESH) * (ALB_FRESH - albedo); }
fn cellWind(i: i32, k: i32) -> vec3<f32> {
  var w = vec3<f32>(0.0, 0.0, 0.0);
  for (var m = 0; m < MAXE; m++) {
    let e = MI[EOC + MAXE * i + m];
    let s = abs(f32(MI[ESC + MAXE * i + m])) * 0.5 * MF[F_DC + e] * MF[F_DV + e] * IN[S_U + k * E + e];
    w += s * vec3<f32>(MF[F_NEDGE + 3 * e], MF[F_NEDGE + 3 * e + 1], MF[F_NEDGE + 3 * e + 2]);
  }
  return w / MF[F_AREA + i];
}
fn edgeWind(i: i32, k: i32) -> vec3<f32> {
  var w = vec3<f32>(0.0, 0.0, 0.0);
  for (var m = 0; m < MAXE; m++) {
    let e = MI[EOC + MAXE * i + m];
    let s = abs(f32(MI[ESC + MAXE * i + m])) * 0.5 * MF[F_DC + e] * MF[F_DV + e] * IN[S_U + k * E + e];
    w += s * vec3<f32>(MF[F_NEDGE + 3 * e], MF[F_NEDGE + 3 * e + 1], MF[F_NEDGE + 3 * e + 2]);
  }
  return w / MF[F_AREA + i];
}
struct Band { up: f32, down: f32, flux: array<f32, K> }
fn band(fraction: f32, eps: array<f32, K>, temperature: array<f32, K>, netFlux: array<f32, K>, surfaceEmission: f32) -> Band {
  var net = netFlux;
  var down = 0.0;
  for (var k = 0; k < K; k++) {
    let t = temperature[k]; let e = eps[k];
    let emitted = fraction * e * STEFAN * t * t * t * t;
    net[k] += e * down - 2.0 * emitted;
    down = down * (1.0 - e) + emitted;
  }
  var up = fraction * surfaceEmission;
  for (var m = 0; m < K; m++) {
    let k = K - 1 - m;
    let t = temperature[k]; let e = eps[k];
    let emitted = fraction * e * STEFAN * t * t * t * t;
    net[k] += e * up;
    up = up * (1.0 - e) + emitted;
  }
  return Band(up, down, net);
}
fn ozoneAbsorb(path: f32) -> f32 {
  var a = 0.0;
  for (var b = 0; b < 8; b++) { a += O3_SHARE[b] * relaxedFraction(O3_COEF[b] * path); }
  return a;
}
fn visibleVapour(path: f32) -> f32 { return VIS_H2O_S * relaxedFraction(VIS_H2O_K * VIS_STRENGTH * path); }
fn nearInfraredGases(vapour: f32, oxygen: f32, co2: f32) -> f32 {
  var a = 0.0;
  for (var j = 0; j < 10; j++) { a += H2O_W[j] * relaxedFraction(H2O_K[j] * VAP_STRENGTH * vapour); }
  return VAPOR_ABS * a + O2_SHARE * relaxedFraction(O2_K * sqrt(oxygen)) + CO2_SW_K * sqrt(co2);
}
fn ozoneColumnAt(i: i32) -> f32 { let s = sin(MF[F_LAT + i]); return OZ_EQ + (OZ_POLE - OZ_EQ) * s * s; }
fn ozoneWeightsAt(i: i32) -> array<f32, 5> {
  let lat = MF[F_LAT + i]; let a = abs(lat) * 57.29577951308232;
  let summer = 0.5 * (1.0 + cos(6.283185307179586 * (P[1] - OZ_SUMMER)) * select(1.0, -1.0, lat < 0.0));
  let polar = clamp((a - 45.0) / 15.0, 0.0, 1.0); let middle = clamp((a - 15.0) / 30.0, 0.0, 1.0) * (1.0 - polar);
  return array<f32, 5>(1.0 - middle - polar, middle * summer, middle * (1.0 - summer), polar * summer, polar * (1.0 - summer));
}
fn ozoneAboveAt(p: f32, w: array<f32, 5>) -> f32 {
  if (!(p > 0.0)) { return 0.0; }
  let j = min(OZ_N - 2, i32(floor(log(p / OZ_LOW) / OZ_STEP)));
  var column = 0.0;
  if (j < 0) { for (var r = 0; r < 5; r++) { column += w[r] * OZ_TABLE[r * OZ_N]; } return column * p / OZ_LOW; }
  let t = (p - OZ_P[j]) / (OZ_P[j + 1] - OZ_P[j]);
  for (var r = 0; r < 5; r++) { let b = r * OZ_N + j; column += w[r] * (OZ_TABLE[b] + (OZ_TABLE[b + 1] - OZ_TABLE[b]) * t); }
  return column;
}
fn columnOzone(i: i32, pi: f32, layersAt: i32) -> f32 {
  if (!OZ_AFGL) { let column = ozoneColumnAt(i); for (var k = 0; k < K; k++) { OUT[layersAt + k * C + i] = column * LV[L_OZS + k]; } return column; }
  let w = ozoneWeightsAt(i); var above = 0.0;
  for (var k = 0; k < K; k++) { let below = ozoneAboveAt(pi * LV[L_SL + k], w); OUT[layersAt + k * C + i] = below - above; above = below; }
  return above;
}
fn planckShare(g: i32, t: f32) -> f32 {
  let b = 5 * g;
  return LW_PLANCK[b] + t * (LW_PLANCK[b + 1] + t * (LW_PLANCK[b + 2] + t * (LW_PLANCK[b + 3] + t * LW_PLANCK[b + 4])));
}
fn condensationLevel(T: f32, q: f32, p: f32) -> vec2<f32> {
  let e = q * p / (EPSILON + (1.0 - EPSILON) * q);
  let y = log(e / 611.2);
  let dewPoint = (273.15 * 17.67 - 29.65 * y) / (17.67 - y);
  if (dewPoint >= T) { return vec2<f32>(T, p); }
  let lclT = 1.0 / (1.0 / (dewPoint - 56.0) + log(T / dewPoint) / 800.0) + 56.0;
  return vec2<f32>(lclT, p * pow(lclT / T, 1.0 / KAPPA));
}
fn moistAdiabat(T: f32, qs: f32) -> f32 { return GRAV / CP * (1.0 + LHEAT * qs / (RGAS * T)) / (1.0 + LHEAT * LHEAT * qs / (CP * RVAP * T * T)); }
fn inversionStrength(stability: f32, lowerT: f32, upperT: f32, depth: f32) -> f32 {
  let T = 0.5 * (lowerT + upperT);
  return stability - (GRAV / CP - moistAdiabat(T, qsat(T, 85000.0))) * depth;
}
fn entrainmentIndex(inversion: f32, lowerQ: f32, upperQ: f32) -> f32 { return inversion - 0.23 * LHEAT / CP * (lowerQ - upperQ); }
fn deckWater(lclT: f32, lclP: f32, thickness: f32) -> f32 {
  if (thickness <= 0.0) { return 0.0; }
  let qs = qsat(lclT, lclP);
  let lapse = lclP / (RGAS * lclT) * qs * (LHEAT * moistAdiabat(lclT, qs) / (RVAP * lclT * lclT) - GRAV / (RGAS * lclT));
  return min(STRATUS_MAX, STRATUS_SCALE * 0.5 * lapse * thickness * thickness);
}
fn cloudOptics(T: f32, continental: bool) -> vec2<f32> {
  let liquid = clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
  let droplet = select(DROP_SEA, DROP_LAND, continental);
  let c = clamp(T - 273.15, ICE_COLDEST, ICE_WARMEST);
  let crystal = 0.5 * (326.3 + c * (12.42 + c * (0.197 + c * 0.0012)));
  let liquidVisible = 1500.0 / droplet; let iceVisible = 1000.0 * (3.448e-3 + 2.431 / crystal);
  let solar = liquid * (1.0 - (0.829 + 2.482e-3 * droplet)) * liquidVisible + (1.0 - liquid) * (1.0 - (0.7661 + 5.851e-4 * crystal)) * iceVisible;
  let infrared = IR_DIFFUSIVITY * 1000.0 * (liquid * LIQUID_IR + (1.0 - liquid) * (0.005 + 1.0 / crystal));
  return vec2<f32>(select(solar, CLOUD_SCAT, GRAY_SW), select(infrared, CLOUD_ABS, GRAY_LW));
}
fn cloudKeep(path: f32) -> f32 {
  if (CLOUD_SW > 0.0) { return exp(-CLOUD_SW * path); }
  return 1.0;
}
fn erfApprox(x: f32) -> f32 {
  let t = 1.0 / (1.0 + 0.3275911 * abs(x));
  let y = 1.0 - t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429)))) * exp(-x * x);
  return select(y, -y, x < 0.0);
}
fn varianceCover(deficit: f32, spread: f32) -> f32 {
  if (!(spread > 0.0)) { return select(select(0.5, 0.0, deficit < 0.0), 1.0, deficit > 0.0); }
  return 0.5 * (1.0 + erfApprox(deficit / (1.4142135623730951 * spread)));
}
fn heldCover(water: f32, spread: f32) -> f32 {
  if (!(spread > 0.0)) { return select(0.0, 1.0, water > 0.0); }
  let ratio = water / spread;
  var x = ratio;
  for (var n = 0; n < 8; n++) {
    let below = 0.5 * (1.0 + erfApprox(x / 1.4142135623730951));
    x = max(-6.0, x - (x * below + exp(-0.5 * x * x) * 0.3989422804014327 - ratio) / max(below, 1e-30));
  }
  return 0.5 * (1.0 + erfApprox(x / 1.4142135623730951));
}
fn turbulentCover(i: i32, k: i32, pi: f32, mixTop: f32, mixedDepth: f32) -> f32 {
  let bottom = (K - 1) * C + i; let idx = k * C + i; let ex = D[D_EXM + idx];
  let water = max(0.0, IN[S_QC + idx]); let total = max(0.0, IN[S_Q + idx]) + water;
  let level = IN[S_TH + idx] - LHEAT * water / (CP * ex); let liquidT = level * ex;
  let saturated = cloudSat(liquidT, pi * LV[L_SM + k]); let qs = saturated.x; let slope = saturated.y;
  let a = 1.0 / (1.0 + LHEAT / CP * slope);
  let zk = D[D_GEO + idx] + LV[L_GABS + k]; let zs = D[D_GEO + bottom] + LV[L_GABS + K - 1];
  let thetaVirtual = IN[S_TH + idx] * (1.0 + VIRTUAL * max(0.0, IN[S_Q + idx]) - water);
  var gradientQ = 0.0; var gradientL = 0.0; var gradientV = 0.0; var n = 0.0;
  if (k > 0) {
    let jdx = idx - C; let zj = D[D_GEO + jdx] + LV[L_GABS + k - 1];
    if (!((zj - zs) / GRAV >= mixTop)) {
      let jWater = max(0.0, IN[S_QC + jdx]); let dz = (zj - zk) / GRAV;
      gradientQ += (max(0.0, IN[S_Q + jdx]) + jWater - total) / dz;
      gradientL += (IN[S_TH + jdx] - LHEAT * jWater / (CP * D[D_EXM + jdx]) - level) / dz;
      gradientV += (IN[S_TH + jdx] * (1.0 + VIRTUAL * max(0.0, IN[S_Q + jdx]) - jWater) - thetaVirtual) / dz;
      n += 1.0;
    }
  }
  if (k < K - 1) {
    let jdx = idx + C; let zj = D[D_GEO + jdx] + LV[L_GABS + k + 1];
    let jWater = max(0.0, IN[S_QC + jdx]); let dz = (zj - zk) / GRAV;
    gradientQ += (max(0.0, IN[S_Q + jdx]) + jWater - total) / dz;
    gradientL += (IN[S_TH + jdx] - LHEAT * jWater / (CP * D[D_EXM + jdx]) - level) / dz;
    gradientV += (IN[S_TH + jdx] * (1.0 + VIRTUAL * max(0.0, IN[S_Q + jdx]) - jWater) - thetaVirtual) / dz;
    n += 1.0;
  }
  if (n > 1.0) { gradientQ /= n; gradientL /= n; gradientV /= n; }
  let z = zk / GRAV;
  let buoyancy = PH[PH_BUOY + i];
  var length: f32;
  if (BUOY_WIND) {
    let uStar = PH[PH_USTAR + i];
    let zeta = select(0.0, -0.4 * z * buoyancy / (uStar * uStar * uStar), buoyancy < 0.0 && uStar > 0.0);
    let phim = select(5.0 + zeta, 1.0 + 5.0 * zeta, zeta <= 1.0);
    length = 0.4 * z / (phim + 0.4 * z / MIX_LENGTH);
    if (BUOY_LENGTH > 0.0 && gradientV > 0.0) {
      let zAbove = (zk - zs) / GRAV;
      let ue = select(0.0, uStar * max(0.0, 1.0 - zAbove / mixTop), mixTop > 0.0);
      let wm3 = ue * ue * ue + max(0.0, buoyancy) * max(0.0, mixedDepth);
      let wm = select(0.0, pow(wm3, 1.0 / 3.0), wm3 > 0.0);
      length = min(length, BUOY_LENGTH * wm * sqrt(thetaVirtual / (GRAV * gradientV)));
    }
  } else {
    let asymptote = select(STABLE_LENGTH, MIX_LENGTH, buoyancy > 0.0);
    length = 0.4 * z / (1.0 + 0.4 * z / asymptote);
    if (BUOY_LENGTH > 0.0 && gradientV > 0.0 && buoyancy > 0.0) {
      let wm3 = buoyancy * max(0.0, mixedDepth);
      let wm = select(0.0, pow(wm3, 1.0 / 3.0), wm3 > 0.0);
      length = min(length, BUOY_LENGTH * wm * sqrt(thetaVirtual / (GRAV * gradientV)));
    }
  }
  let spread = max(VAR_FLOOR * qs, VAR_SCALE * length * a * abs(gradientQ - ex * slope * gradientL));
  if (VAR_WATER) { return heldCover(water, spread); }
  return varianceCover(a * (total - qs), spread);
}
fn layerCover(idx: i32, k: i32, bottom: i32, pi: f32, water: f32, mixedDepth: f32, stratiform: f32, mixTop: f32) -> f32 {
  if (!PDF_COVER || !(water > 0.0)) { return 1.0; }
  let height = (D[D_GEO + idx] + LV[L_GABS + k] - D[D_GEO + bottom] - LV[L_GABS + K - 1]) / GRAV;
  let inside = height < mixedDepth;
  if (VARIANCE_COVER && height < mixTop) {
    let fv = clamp(turbulentCover(idx - k * C, k, pi, mixTop, mixedDepth), COVER_FLOOR, 1.0);
    if (!(stratiform > 0.0) || (OVERCAST_FIX && !(pi * LV[L_SM + k] > LOW_CLOUD_P))) { return fv; }
    return (1.0 - stratiform) * fv + stratiform * overcastCover(idx, k, pi, RHC_BL);
  }
  let qsl = qsat(IN[S_TH + idx] * D[D_EXM + idx], pi * LV[L_SM + k]); let condensate = max(0.0, IN[S_QC + idx]);
  let excess = max(0.0, IN[S_Q + idx]) + condensate - qsl;
  var rhc = select(RHC, RHC_BL, inside);
  let width = (1.0 - rhc) * qsl;
  var f = clamp((excess + width) / (2.0 * width), COVER_FLOOR, 1.0);
  if (UNIFORM) {
    let pressure = pi * LV[L_SM + k];
    f = clamp(uniformCover(condensate, uniformWidth(cloudSat(IN[S_TH + idx] * D[D_EXM + idx] - LHEAT * condensate / CP, pressure), pressure, pi)), COVER_FLOOR, 1.0);
    rhc = criticalProfile(pressure, pi);
  }
  if (!(stratiform > 0.0) || (OVERCAST_FIX && !(pi * LV[L_SM + k] > LOW_CLOUD_P))) { return f; }
  return (1.0 - stratiform) * f + stratiform * overcastCover(idx, k, pi, rhc);
}
fn overcastCover(idx: i32, k: i32, pi: f32, rhc: f32) -> f32 {
  let pressure = pi * LV[L_SM + k]; let condensate = max(0.0, IN[S_QC + idx]); let total = max(0.0, IN[S_Q + idx]) + condensate;
  if (UNIFORM) {
    let s = cloudSat(IN[S_TH + idx] * D[D_EXM + idx] - LHEAT * condensate / CP, pressure);
    let a = 1.0 / (1.0 + LHEAT * s.y / CP);
    let bound = min(a * (1.0 - rhc) * s.x, max(condensate, OVERCAST_WATER));
    if (OVERCAST_FIX) { return clamp(uniformCover(condensate, bound), COVER_FLOOR, 1.0); }
    return clamp((a * (total - s.x) + bound) / (2.0 * bound), COVER_FLOOR, 1.0);
  }
  let qs = qsat(IN[S_TH + idx] * D[D_EXM + idx], pressure);
  let bound = min((1.0 - rhc) * qs, max(condensate, OVERCAST_WATER));
  return clamp((total - qs + bound) / (2.0 * bound), COVER_FLOOR, 1.0);
}
fn stratiformShare(i: i32, bottom: i32, pi: f32) -> f32 {
  if (!(IN[S_Q + bottom] > 0.0)) { return 0.0; }
  let upper = STABILITY_K * C + i; let lowerT = IN[S_TH + bottom] * D[D_EXM + bottom];
  let lcl = condensationLevel(lowerT, IN[S_Q + bottom], pi * LV[L_SM + K - 1]);
  let base = max(0.0, CP * (lowerT - lcl.x) / GRAV);
  let height = (D[D_GEO + upper] - D[D_GEO + bottom] + LV[L_GABS + STABILITY_K] - LV[L_GABS + K - 1]) / GRAV;
  let inversion = inversionStrength(IN[S_TH + upper] - IN[S_TH + bottom], lowerT, IN[S_TH + upper] * D[D_EXM + upper], height - base);
  return clamp((inversion - OVERCAST_EIS) / OVERCAST_RAMP, 0.0, 1.0);
}
fn overlap(seen: f32, last: bool, blocks: ptr<function, vec3<f32>>) {
  if (seen > 0.0) { (*blocks).x = max((*blocks).x, seen); }
  if ((*blocks).x > 0.0 && (!(seen > 0.0) || last)) { (*blocks).y *= 1.0 - (*blocks).x; (*blocks).z = max((*blocks).z, (*blocks).x); (*blocks).x = 0.0; }
}
fn overlapCover(blocks: vec3<f32>, layered: vec2<f32>) -> f32 {
  if (!PDF_COVER) { return 0.0; }
  if (EXP_OVERLAP) { return layered.x; }
  return select(blocks.z, 1.0 - blocks.y, RANDOM_OVERLAP);
}
fn overlapAlpha(i: i32, k: i32) -> f32 {
  if (k == 0) { return 0.0; }
  let dz = (D[D_GEO + (k - 1) * C + i] + LV[L_GABS + k - 1] - D[D_GEO + k * C + i] - LV[L_GABS + k]) / GRAV;
  return exp(-dz / (DECOR_LEN - DECOR_SLOPE * abs(MF[F_LAT + i]) * 57.29577951308232));
}
fn overlapLayer(seen: f32, alpha: f32, layered: ptr<function, vec2<f32>>) {
  let previous = (*layered).y;
  if (previous < 1.0) {
    let pair = alpha * max(previous, seen) + (1.0 - alpha) * (previous + seen - previous * seen);
    (*layered).x = 1.0 - (1.0 - (*layered).x) * (1.0 - pair) / (1.0 - previous);
  } else { (*layered).x = 1.0; }
  (*layered).y = seen;
}
fn shortwave(cloudDepth: f32, keep: f32, mu: f32, adir: f32, adif: f32, light: vec3<f32>) -> vec4<f32> {
  if (!SCATTER) { return stream(cloudDepth, keep, mu, adir, adif); }
  return light.x * visibleStreams(cloudDepth, keep, mu, adir, adif, light) + (1.0 - light.x) * stream(cloudDepth + NIR_RAY * light.y, keep, mu, adir, adif);
}
fn streamEscape(cloudDepth: f32, keep: f32, mu: f32, adir: f32, adif: f32) -> f32 {
  let s = stream(cloudDepth, keep, mu, adir, adif);
  let reflectance = select(0.0, cloudDepth / (cloudDepth + 2.0 * mu), mu > 0.0 && cloudDepth > 0.0);
  return 1.0 - s.x - keep * reflectance - s.w;
}
fn reflection(cloudDepth: f32, keep: f32, mu: f32) -> f32 { return select(0.0, keep * cloudDepth / (cloudDepth + 2.0 * mu), mu > 0.0 && cloudDepth > 0.0); }
fn escapes(cloudDepth: f32, keep: f32, mu: f32, adir: f32, adif: f32, light: vec3<f32>) -> vec3<f32> {
  if (!SCATTER) { let rest = streamEscape(cloudDepth, keep, mu, adir, adif); return vec3<f32>(light.x * rest, (1.0 - light.x) * rest, light.x * reflection(cloudDepth, keep, mu)); }
  return vec3<f32>(light.x * visibleEscape(cloudDepth, keep, mu, adir, adif, light), (1.0 - light.x) * streamEscape(cloudDepth + NIR_RAY * light.y, keep, mu, adir, adif), light.x * visibleReflection(cloudDepth, keep, mu, light));
}
fn columnsShortwave(depth: f32, path: f32, variance: f32, mu: f32, adir: f32, adif: f32, light: vec3<f32>) -> vec4<f32> {
  if (!(variance > 0.0)) { return shortwave(depth, cloudKeep(path), mu, adir, adif, light); }
  let s = sqrt(log(1.0 + variance)); let h = 0.5 * s * s;
  let a = exp(-2.3344142183389778 * s - h); let b = exp(-0.7419637843027259 * s - h); let c = exp(0.7419637843027259 * s - h); let d = exp(2.3344142183389778 * s - h);
  return 0.0458758547680685 * (shortwave(depth * a, cloudKeep(path * a), mu, adir, adif, light) + shortwave(depth * d, cloudKeep(path * d), mu, adir, adif, light))
    + 0.45412414523193156 * (shortwave(depth * b, cloudKeep(path * b), mu, adir, adif, light) + shortwave(depth * c, cloudKeep(path * c), mu, adir, adif, light));
}
fn columnsEscapes(depth: f32, path: f32, variance: f32, mu: f32, adir: f32, adif: f32, light: vec3<f32>) -> vec3<f32> {
  if (!(variance > 0.0)) { return escapes(depth, cloudKeep(path), mu, adir, adif, light); }
  let s = sqrt(log(1.0 + variance)); let h = 0.5 * s * s;
  let a = exp(-2.3344142183389778 * s - h); let b = exp(-0.7419637843027259 * s - h); let c = exp(0.7419637843027259 * s - h); let d = exp(2.3344142183389778 * s - h);
  return 0.0458758547680685 * (escapes(depth * a, cloudKeep(path * a), mu, adir, adif, light) + escapes(depth * d, cloudKeep(path * d), mu, adir, adif, light))
    + 0.45412414523193156 * (escapes(depth * b, cloudKeep(path * b), mu, adir, adif, light) + escapes(depth * c, cloudKeep(path * c), mu, adir, adif, light));
}
fn deckedShortwave(resolved: f32, columns: vec3<f32>, deckDepth: f32, deck: f32, mu: f32, adir: f32, adif: f32, light: vec3<f32>) -> vec4<f32> {
  var sw = (1.0 - resolved) * columnsShortwave(deckDepth, deck, SPREAD2, mu, adir, adif, light);
  if (resolved > 0.0) {
    let depth = columns.x + deckDepth;
    sw += resolved * columnsShortwave(depth, columns.y + deck, (columns.z * columns.x * columns.x + SPREAD2 * deckDepth * deckDepth) / (depth * depth), mu, adir, adif, light);
  }
  return sw;
}
fn deckedEscapes(resolved: f32, columns: vec3<f32>, deckDepth: f32, deck: f32, mu: f32, adir: f32, adif: f32, light: vec3<f32>) -> vec3<f32> {
  var esc = (1.0 - resolved) * columnsEscapes(deckDepth, deck, SPREAD2, mu, adir, adif, light);
  if (resolved > 0.0) {
    let depth = columns.x + deckDepth;
    esc += resolved * columnsEscapes(depth, columns.y + deck, (columns.z * columns.x * columns.x + SPREAD2 * deckDepth * deckDepth) / (depth * depth), mu, adir, adif, light);
  }
  return esc;
}
struct Shielded { sw: vec4<f32>, esc: vec3<f32>, split: vec4<f32> }
fn shieldedShortwave(cloudDepth: f32, keep: f32, mu: f32, adir: f32, adif: f32, light: vec3<f32>, gap: vec4<f32>, scale: f32) -> Shielded {
  let depth = cloudDepth + NIR_RAY * light.y;
  let rest = stream(depth, keep, mu, adir * (1.0 - gap.x - gap.z), adif * (1.0 - gap.y - gap.w));
  let direct = rest.z; let diffuse = rest.y - rest.z; let upward = rest.y - rest.x; let reflecting = adir * direct + adif * diffuse;
  let passedDirect = (1.0 - gap.x) * direct; let passedDiffuse = (1.0 - gap.y) * diffuse; let weight = (1.0 - light.x) * scale;
  let reflected = reflection(depth, keep, mu); let escaping = 1.0 - rest.x - reflected - rest.w;
  var result: Shielded;
  result.sw = light.x * visibleStreams(cloudDepth, keep, mu, adir, adif, light) + weight * vec4<f32>((1.0 - adir) * passedDirect + (1.0 - adif) * passedDiffuse, passedDirect + passedDiffuse, passedDirect, rest.w);
  result.esc = vec3<f32>(light.x * visibleEscape(cloudDepth, keep, mu, adir, adif, light), 0.0, light.x * visibleReflection(cloudDepth, keep, mu, light));
  result.split = vec4<f32>(direct, diffuse, reflected, select(0.0, escaping * reflecting / upward, reflecting > 0.0 && upward > 0.0));
  return result;
}
fn shieldedColumns(depth: f32, path: f32, variance: f32, mu: f32, adir: f32, adif: f32, light: vec3<f32>, gap: vec4<f32>, scale: f32) -> Shielded {
  if (!(variance > 0.0)) { return shieldedShortwave(depth, cloudKeep(path), mu, adir, adif, light, gap, scale); }
  let s = sqrt(log(1.0 + variance)); let h = 0.5 * s * s;
  let a = exp(-2.3344142183389778 * s - h); let b = exp(-0.7419637843027259 * s - h); let c = exp(0.7419637843027259 * s - h); let d = exp(2.3344142183389778 * s - h);
  let ra = shieldedShortwave(depth * a, cloudKeep(path * a), mu, adir, adif, light, gap, scale); let rb = shieldedShortwave(depth * b, cloudKeep(path * b), mu, adir, adif, light, gap, scale);
  let rc = shieldedShortwave(depth * c, cloudKeep(path * c), mu, adir, adif, light, gap, scale); let rd = shieldedShortwave(depth * d, cloudKeep(path * d), mu, adir, adif, light, gap, scale);
  var result: Shielded;
  result.sw = 0.0458758547680685 * (ra.sw + rd.sw) + 0.45412414523193156 * (rb.sw + rc.sw);
  result.esc = 0.0458758547680685 * (ra.esc + rd.esc) + 0.45412414523193156 * (rb.esc + rc.esc);
  result.split = 0.0458758547680685 * (ra.split + rd.split) + 0.45412414523193156 * (rb.split + rc.split);
  return result;
}
fn columnMoments(cover: f32, inside: vec4<f32>, outside: vec4<f32>) -> vec3<f32> {
  let depth = inside.y + outside.y; let mean = depth / cover;
  if (!(mean > 1e-6)) { return vec3<f32>(0.0, 0.0, 0.0); }
  return vec3<f32>(mean, (inside.w + outside.w) / cover, min(1e4, max(0.0, (inside.z + outside.z) / depth / mean - 1.0)));
}
fn clearLight(beam: f32, mu: f32, ozoneHeating: f32, incident: f32, pi: f32, aerosol: f32) -> vec4<f32> {
  let visible = max(0.0, VIS_FRAC * beam - ozoneHeating);
  var taken = 0.0;
  if (mu > 0.0 && aerosol > 0.0) { taken = visible * (1.0 - exp(-AER_ABS * aerosol * 35.0 / sqrt(1224.0 * mu * mu + 1.0))); }
  let left = incident - taken;
  return vec4<f32>(taken, select(0.0, min(1.0, (visible - taken) / left), left > 0.0), pi, AER_SCAT * aerosol);
}
fn stream(cloudDepth: f32, keep: f32, mu: f32, adir: f32, adif: f32) -> vec4<f32> {
  let reflectance = select(0.0, cloudDepth / (cloudDepth + 2.0 * mu), mu > 0.0 && cloudDepth > 0.0);
  var direct = (1.0 - SKYLIGHT) * select(1.0, exp(-cloudDepth / mu), cloudDepth > 0.0 && mu > 0.0);
  var diffuse = 1.0 - reflectance - direct;
  var returned = select(0.0, cloudDepth / (cloudDepth + 2.0 * DIFFUSE_MU), cloudDepth > 0.0);
  if (CLOUD_SW > 0.0) { direct *= keep; diffuse *= keep; returned *= keep; }
  let upward = adir * direct + adif * diffuse;
  let reflections = returned * upward / (1.0 - adif * returned);
  return vec4<f32>((1.0 - adir) * direct + (1.0 - adif) * (diffuse + reflections), direct + diffuse + reflections, direct, (1.0 - keep) * (1.0 + upward / (1.0 - adif * returned)));
}
fn moistLapse(temperature: f32, pressure: f32) -> f32 {
  let qs = qsat(temperature, pressure);
  return (RGAS * temperature + LHEAT * qs) / (CP + LHEAT * LHEAT * EPSILON * qs / (RGAS * temperature * temperature));
}
fn saturatedTemperature(energy: f32, pressure: f32, guess: f32) -> f32 {
  var t = guess;
  for (var n = 0; n < 4; n++) {
    let qs = qsat(t, pressure);
    t -= (CP * t + LHEAT * qs - energy) / (CP + LHEAT * LHEAT * qs / (RVAP * t * t));
  }
  return t;
}
fn relaxedSeries(x: f32) -> f32 { return x * (1.0 - 0.5 * x * (1.0 - x / 3.0 * (1.0 - 0.25 * x))); }
fn relaxedFraction(x: f32) -> f32 {
  if (x < 1e-2) { return relaxedSeries(x); }
  return 1.0 - exp(-x);
}
// both forms, no branch: the longwave's neighbouring columns straddle the cutoff often enough that branching costs more
fn relaxedFractionBoth(x: f32) -> f32 { return select(1.0 - exp(-x), relaxedSeries(x), x < 1e-2); }
`;

/*
 * The mixed-layer deck of radiation.module.js and mixedLayer.module.js
 * (drizzle off), line by line except where single precision needs
 * another form: the Newton iterations stop at a single-precision
 * tolerance, cloud base solves ln(q_s/q_t) = 0, the step advances θ_l and
 * q_t by the jump form θ_l' = θ_l + dt (w_e Δθ_l + H)/h' of the same flux
 * update, and the running means of the subsidence and the gate and the
 * carried height's relaxation move by 1 − e^(−dt/memory) from its series
 * when that is small. The heights are above the surface, as the core's
 * geopotential here excludes the terrain's, so the deck's mlmTop is its
 * h itself.
 */
const MIXED_LAYER_WGSL = `
struct MlmAir { T: f32, ql: f32, qv: f32, qs: f32, dqs: f32 }
struct MlmState { h: f32, thetaL: f32, qt: f32 }
struct MlmOut { lwp: f32, cover: f32, entrainment: f32, jump: f32, heat: f32, water: f32 }
struct MlmDeck { ok: bool, cover: f32, water: f32, entrainment: f32, top: f32, layer: f32, share: f32, home: f32, replaced: f32 }
struct MlmJump { layer: i32, share: f32, height: f32, thetaL: f32, qt: f32 }
struct MlmSun { incident: f32, mu: f32, adir: f32, adif: f32, path: f32, layer: f32, clear: f32, light: vec3<f32>, depth: f32, unit: f32, rate: f32, continental: bool }
fn mlmFinite(x: f32) -> bool { return (bitcast<u32>(x) & 0x7f800000u) != 0x7f800000u; }
fn mlmFresh(x: f32) -> f32 {
  if (x < 1e-2) { return x * (1.0 - 0.5 * x * (1.0 - x / 3.0 * (1.0 - 0.25 * x))); }
  return 1.0 - exp(-x);
}
fn mlmRest(i: i32, resting: f32, dt: f32) {
  let h = PH[PH_MLMH + i];
  if (!(h > 0.0)) { return; }
  var settled = resting;
  if (MLM_HMEM > 0.0) { settled = h + (resting - h) * mlmFresh(dt / MLM_HMEM); }
  PH[PH_MLMH + i] = settled;
}
fn mlmPressure(x: f32) -> f32 { return P0 * pow(x, 1.0 / KAPPA); }
fn mlmSlope(T: f32, p: f32) -> f32 {
  let e = esat(T); let dry = p - (1.0 - EPSILON) * e;
  return EPSILON * p * e * 17.67 * 243.5 / ((T - 29.65) * (T - 29.65) * dry * dry);
}
fn mlmSaturate(thetaL: f32, qt: f32, x: f32) -> MlmAir {
  let p = mlmPressure(x); let Tl = thetaL * x;
  var qs = qsat(Tl, p);
  if (qt <= qs) { return MlmAir(Tl, 0.0, qt, qs, mlmSlope(Tl, p)); }
  var T = Tl + MLM_LC * (qt - qs) / (1.0 + MLM_LC * mlmSlope(Tl, p));
  for (var it = 0; it < 30; it++) {
    qs = qsat(T, p);
    let step = (T - Tl - MLM_LC * (qt - qs)) / (1.0 + MLM_LC * mlmSlope(T, p));
    T -= step;
    if (abs(step) < 1e-6 * T) { break; }
  }
  qs = qsat(T, p);
  let ql = max(0.0, qt - qs);
  return MlmAir(T, ql, qt - ql, qs, mlmSlope(T, p));
}
fn mlmVirtual(a: MlmAir, x: f32) -> f32 { return a.T / x * (1.0 + MLM_DELTA * a.qv - a.ql); }
fn mlmCloudBase(thetaL: f32, qt: f32, piS: f32) -> f32 {
  var x = piS;
  for (var it = 0; it < 50; it++) {
    let T = thetaL * x; let p = mlmPressure(x); let e = esat(T); let dry = p - (1.0 - EPSILON) * e;
    let qs = EPSILON * e / dry;
    let dlnT = 17.67 * 243.5 / ((T - 29.65) * (T - 29.65)) * p / dry;
    let derivative = dlnT * thetaL - p / (KAPPA * x) / dry;
    let step = log(qs / qt) / derivative;
    x -= step;
    if (abs(step) < 1e-6) { break; }
  }
  return x;
}
fn mlmRadiation(below: f32, above: f32) -> f32 { return DYC_F0 * exp(-DYC_K * above) + DYC_F1 * exp(-DYC_K * below); }
fn mlmAbsorbed(sun: MlmSun, lwp: f32) -> f32 {
  let water = min(STRATUS_MAX, lwp);
  if (!(water > 0.0) || !(sun.incident > 0.0)) { return 0.0; }
  let total = sun.path + water;
  let sw = shortwave(select(sun.depth + sun.unit * water, CLOUD_SCAT * total, GRAY_SW), cloudKeep(total), sun.mu, sun.adir, sun.adif, sun.light);
  return sun.incident * sw.w / total * (sun.layer + water) - sun.clear;
}
fn mlmDiagnose(s: MlmState, ps: f32, sensible: f32, evaporation: f32, thetaAbove: f32, qtAbove: f32, sun: MlmSun) -> MlmOut {
  var zNode: array<f32, MLM_NODES>; var qlNode: array<f32, MLM_NODES>; var rhoNode: array<f32, MLM_NODES>;
  var aNode: array<f32, MLM_NODES>; var bNode: array<f32, MLM_NODES>; var pathNode: array<f32, MLM_NODES>;
  let h = s.h; let thetaL = s.thetaL; let qt = s.qt;
  let piS = pow(ps / P0, KAPPA);
  let thetaVDry = thetaL * (1.0 + MLM_DELTA * qt);
  var zb = 0.0; var piB = piS;
  if (!(qt >= qsat(thetaL * piS, ps))) { piB = mlmCloudBase(thetaL, qt, piS); zb = CP * thetaVDry * (piS - piB) / GRAV; }
  let cloudy = zb < h;
  let dz = (h - zb) / f32(MLM_LEVELS);
  var lwp = 0.0; var piH = 0.0; var thetaVTop = 0.0; var qlTop = 0.0; var topA = 0.0; var topB = 0.0; var topGamma = 0.0; var topSlope = 0.0;
  if (cloudy) {
    var x = piB;
    var air = mlmSaturate(thetaL, qt, x);
    var tv = mlmVirtual(air, x);
    for (var j = 0; j <= MLM_LEVELS; j++) {
      if (j > 0) {
        let predicted = x - GRAV * dz / (CP * tv);
        let tvPredicted = mlmVirtual(mlmSaturate(thetaL, qt, predicted), predicted);
        x -= 0.5 * GRAV * dz / CP * (1.0 / tv + 1.0 / tvPredicted);
        air = mlmSaturate(thetaL, qt, x);
        tv = mlmVirtual(air, x);
      }
      let p = mlmPressure(x); let gamma = MLM_LC * air.dqs; let theta = air.T / x;
      let c = 1.0 + MLM_DELTA * air.qv - air.ql + (1.0 + MLM_DELTA) * air.T * air.dqs;
      zNode[j] = zb + f32(j) * dz; qlNode[j] = air.ql;
      rhoNode[j] = p / (RGAS * air.T * (1.0 + MLM_DELTA * air.qv - air.ql));
      aNode[j] = c / (1.0 + gamma);
      bNode[j] = c * MLM_LC / (x * (1.0 + gamma)) - theta;
      if (j == 0) { pathNode[j] = 0.0; } else { pathNode[j] = pathNode[j - 1] + 0.5 * dz * (rhoNode[j - 1] * qlNode[j - 1] + rhoNode[j] * qlNode[j]); }
      if (j == MLM_LEVELS) { topGamma = gamma; topSlope = air.dqs; }
    }
    lwp = pathNode[MLM_LEVELS]; piH = x; thetaVTop = tv; qlTop = qlNode[MLM_LEVELS]; topA = aNode[MLM_LEVELS]; topB = bNode[MLM_LEVELS];
  } else {
    piH = piS - GRAV * h / (CP * thetaVDry);
    thetaVTop = thetaVDry;
  }
  let pH = mlmPressure(piH);
  let density = (ps - pH) / (GRAV * h);
  let jumpTheta = thetaAbove - thetaL; let jumpQ = qtAbove - qt;
  let jumpVirtual = mlmVirtual(mlmSaturate(thetaAbove, qtAbove, piH), piH) - thetaVTop;
  let capped = jumpVirtual > 0.0; let jump = max(MLM_MINJUMP, jumpVirtual);
  let fluxSurface = mlmRadiation(0.0, lwp); let fluxTop = mlmRadiation(lwp, 0.0);
  let divergence = fluxTop - fluxSurface;
  let absorbed = mlmAbsorbed(sun, lwp);
  let netDivergence = divergence - absorbed;
  var efficiency = MLM_A1;
  if (cloudy && qlTop > 0.0 && capped) {
    let saturatedJump = topA * jumpTheta + topB * jumpQ;
    let demand = topSlope * piH * jumpTheta - jumpQ;
    var chi = 1.0;
    if (demand > 0.0) { chi = min(1.0, qlTop * (1.0 + topGamma) / demand); }
    efficiency = min(MLM_AMAX, MLM_A1 * (1.0 + MLM_A2 * max(0.0, chi * (1.0 - saturatedJump / jump))));
  }
  let heat0 = sensible / (density * CP); let water0 = evaporation / density;
  let heatRate = (heat0 - netDivergence / (density * CP)) / h;
  let waterRate = water0 / h;
  let aDry = 1.0 + MLM_DELTA * qt; let bDry = MLM_DELTA * thetaL; let top = min(zb, h);
  let dryJump = aDry * jumpTheta + bDry * jumpQ;
  let dry0Low = aDry * heat0 + bDry * water0; let dry0High = aDry * (heat0 - top * heatRate) + bDry * (water0 - top * waterRate);
  let dry1High = -(top / h) * dryJump;
  var I0 = 0.5 * top * (dry0Low + dry0High); var I1 = 0.5 * top * dry1High;
  if (cloudy) {
    var before0 = 0.0; var before1 = 0.0;
    for (var j = 0; j <= MLM_LEVELS; j++) {
      let z = zNode[j];
      var sunBelow = 0.0;
      if (absorbed > 0.0) { sunBelow = absorbed * pathNode[j] / lwp; }
      let flux0 = aNode[j] * (heat0 - z * heatRate - (mlmRadiation(pathNode[j], lwp - pathNode[j]) - fluxSurface - sunBelow) / (density * CP)) + bNode[j] * (water0 - z * waterRate);
      let flux1 = -(z / h) * (aNode[j] * jumpTheta + bNode[j] * jumpQ);
      if (j > 0) { I0 += 0.5 * dz * (before0 + flux0); I1 += 0.5 * dz * (before1 + flux1); }
      before0 = flux0; before1 = flux1;
    }
  }
  var entrainment = 0.0;
  if (capped) {
    if (MLM_BUOYANCY) {
      let denominator = h * jump - 2.5 * efficiency * I1;
      entrainment = MLM_WEMAX;
      if (denominator > 0.0) { entrainment = min(MLM_WEMAX, max(0.0, 2.5 * efficiency * I0 / denominator)); }
    } else {
      entrainment = min(MLM_WEMAX, max(0.0, efficiency * divergence / (density * CP * jump)));
    }
  }
  let integral = I0 + entrainment * I1;
  let dryLow = dry0Low; let dryHigh = dry0High + entrainment * dry1High;
  var negative = 0.0;
  if (dryLow < 0.0 && dryHigh < 0.0) { negative = 0.5 * top * (dryLow + dryHigh); }
  else if (dryLow < 0.0) { negative = 0.5 * dryLow * top * dryLow / (dryLow - dryHigh); }
  else if (dryHigh < 0.0) { negative = 0.5 * dryHigh * top * dryHigh / (dryHigh - dryLow); }
  let rest = integral - negative;
  var decoupled = 1.0;
  if (negative < 0.0) {
    decoupled = MLM_DCOVER;
    if (rest > 0.0) {
      let ratio = -negative / rest;
      if (ratio <= MLM_ONSET) { decoupled = 1.0; }
      else if (ratio < MLM_DRATIO) { decoupled = 1.0 - (1.0 - MLM_DCOVER) * (ratio - MLM_ONSET) / (MLM_DRATIO - MLM_ONSET); }
    }
  }
  let cover = select(0.0, decoupled, cloudy && lwp > 0.0 && capped);
  return MlmOut(lwp, cover, entrainment, jumpVirtual, entrainment * jumpTheta + heat0 - netDivergence / (density * CP), entrainment * jumpQ + water0);
}
fn mlmInterface(i: i32, m: i32) -> f32 {
  let idx = m * C + i;
  return (D[D_GEO + idx] + LV[L_GABS + m] + CP * D[D_THV + idx] * (D[D_EXM + idx] - D[D_EXL + idx - C])) / GRAV;
}
fn mlmRing(i: i32, m: i32) -> f32 {
  let n = MI[NEC + i];
  var sum = D[D_PSD + m * C + i];
  for (var s = 0; s < MAXE; s++) { if (s < n) { sum += D[D_PSD + m * C + MI[COC + MAXE * i + s]]; } }
  return sum / f32(n + 1);
}
fn mlmFlow(i: i32, m: i32) -> f32 {
  if (MLM_PASSES == 0) { return D[D_PSD + m * C + i]; }
  if (MLM_PASSES == 1) { return mlmRing(i, m); }
  let n = MI[NEC + i];
  var sum = mlmRing(i, m);
  for (var s = 0; s < MAXE; s++) { if (s < n) { sum += mlmRing(MI[COC + MAXE * i + s], m); } }
  return sum / f32(n + 1);
}
fn mlmCapping(i: i32, floor: f32) -> i32 {
  for (var k = K - 2; k >= 1; k--) {
    if ((D[D_GEO + (k + 1) * C + i] + LV[L_GABS + k + 1]) / GRAV >= MLM_HMAX) { break; }
    if ((D[D_GEO + k * C + i] + LV[L_GABS + k]) / GRAV > floor && D[D_THV + k * C + i] - D[D_THV + (k + 1) * C + i] >= MLM_CEILINV) { return k; }
  }
  return -1;
}
fn jumpLevel(i: i32, k: i32) -> f32 { let idx = k * C + i; return IN[S_TH + idx] - LHEAT * max(0.0, IN[S_QC + idx]) / (CP * D[D_EXM + idx]); }
fn jumpTotal(i: i32, k: i32) -> f32 { let idx = k * C + i; return max(0.0, IN[S_Q + idx]) + max(0.0, IN[S_QC + idx]); }
fn jumpVirtual(i: i32, k: i32) -> f32 { return jumpLevel(i, k) * (1.0 + VIRT * jumpTotal(i, k)); }
fn jumpSlope(lower: f32, middle: f32, upper: f32, a: i32) -> f32 {
  let near = (lower - middle) / (LV[L_SM + a] - LV[L_SM + a - 1]); let far = (middle - upper) / (LV[L_SM + a - 1] - LV[L_SM + a - 2]);
  if (near * far <= 0.0) { return 0.0; }
  return select(far, near, abs(near) < abs(far));
}
fn jumpShare(i: i32, a: i32) -> f32 {
  let below = jumpVirtual(i, a + 1); let layer = jumpVirtual(i, a); let next = jumpVirtual(i, a - 1); let slope = jumpSlope(layer, next, jumpVirtual(i, a - 2), a);
  let b = next + slope * (LV[L_SU + a] - LV[L_SM + a - 1]) - below; let c = layer - below; let d = b * b + 2.0 * slope * LV[L_DS + a] * c;
  if (!(d >= 0.0)) { return 1.0; }
  let root = b + sqrt(d);
  if (!(root > 0.0)) { return 1.0; }
  return min(1.0, max(0.0, 2.0 * c / root));
}
fn mlmJump(i: i32, capping: i32) -> MlmJump {
  var a = capping; var share = jumpShare(i, a);
  if (a + 2 <= K - 1) { let under = jumpShare(i, a + 1); if (under > 1.0 - share) { a += 1; share = under; } }
  let sigma = LV[L_SU + a] + share * LV[L_DS + a]; let upper = mlmInterface(i, a); let lower = mlmInterface(i, a + 1);
  let level = jumpSlope(jumpLevel(i, a), jumpLevel(i, a - 1), jumpLevel(i, a - 2), a); let total = jumpSlope(jumpTotal(i, a), jumpTotal(i, a - 1), jumpTotal(i, a - 2), a);
  return MlmJump(a, share, upper - share * (upper - lower), jumpLevel(i, a - 1) + level * (sigma - LV[L_SM + a - 1]), max(0.0, jumpTotal(i, a - 1) + total * (sigma - LV[L_SM + a - 1])));
}
fn mlmColumn(i: i32, pi: f32, mixedDepth: f32, sensible: f32, evaporation: f32, dt: f32, sun: MlmSun) -> MlmDeck {
  let none = MlmDeck(false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, f32(STRATUS_K), f32(K));
  let bottom = (K - 1) * C + i;
  let depth = mixedDepth + (D[D_GEO + bottom] + LV[L_GABS + K - 1]) / GRAV;
  let regime = PH[PH_REGIME + i];
  let lifted = MLM_REST_REGIME && (regime == 1.0 || regime == 2.0);
  var capping = -1;
  if (MLM_PROGNOSTIC || lifted) { capping = mlmCapping(i, depth); }
  var ceiling = MLM_HMAX;
  if (MLM_PROGNOSTIC && capping >= 0) { ceiling = min(MLM_HMAX, select((D[D_GEO + capping * C + i] + LV[L_GABS + capping]) / GRAV - 1.0, mlmInterface(i, capping + 1) - 1.0, DECK_FIX)); }
  var jump = MlmJump(-1, 0.0, 0.0, 0.0, 0.0);
  if (MLM_SUBGRID && capping >= 2) { jump = mlmJump(i, capping); ceiling = min(MLM_HMAX, jump.height); }
  let ambiguous = select(capping, jump.layer, jump.layer >= 0);
  var standDown = lifted;
  if (lifted && capping >= 0) { standDown = !(mlmInterface(i, capping + 1) <= MLM_CUCEIL); }
  let resting = select(depth, ceiling, MLM_REST_INVERSION && !(MLM_REST_REGIME && regime == 3.0) && !standDown && ceiling < MLM_HMAX);
  var h = depth;
  if (MLM_PROGNOSTIC) { h = resting; }
  if (MLM_PROGNOSTIC && PH[PH_MLMH + i] > 0.0 && !(MLM_REENTRY && !(PH[PH_MLMGATE + i] > MLM_UNDECIDED))) { h = max(depth, min(ceiling, PH[PH_MLMH + i])); }
  var weight = 0.0; var heat = 0.0; var water = 0.0; var k = K - 1;
  for (; k >= 0; k--) {
    let idx = k * C + i;
    if (!(D[D_GEO + idx] + LV[L_GABS + k] < GRAV * h) || k == jump.layer) { break; }
    let cloud = max(0.0, IN[S_QC + idx]);
    heat += LV[L_DS + k] * (IN[S_TH + idx] - LHEAT * cloud / (CP * D[D_EXM + idx]));
    water += LV[L_DS + k] * (max(0.0, IN[S_Q + idx]) + cloud);
    weight += LV[L_DS + k];
  }
  if (MLM_FRACTION && k >= 1 && k < K - 1) {
    let upper = mlmInterface(i, k + 1);
    var part = k;
    if (h < upper) { part = k + 1; }
    if (part != ambiguous) {
      let pdx = part * C + i;
      var lowerEdge = (D[D_GEO + bottom] + LV[L_GABS + K - 1] - CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom])) / GRAV;
      if (part < K - 1) { lowerEdge = mlmInterface(i, part + 1); }
      let share = clamp((h - lowerEdge) / (mlmInterface(i, part) - lowerEdge), 0.0, 1.0) - select(0.0, 1.0, part == k + 1);
      let cloud = max(0.0, IN[S_QC + pdx]);
      heat += share * LV[L_DS + part] * (IN[S_TH + pdx] - LHEAT * cloud / (CP * D[D_EXM + pdx]));
      water += share * LV[L_DS + part] * (max(0.0, IN[S_Q + pdx]) + cloud);
      weight += share * LV[L_DS + part];
    }
  }
  if (k < 1) { mlmRest(i, resting, dt); return none; }
  let above = k * C + i; let aboveCloud = max(0.0, IN[S_QC + above]);
  var lowerHeight = 0.0; var lower = K; var m = K - 1;
  for (; m > k; m--) {
    let z = mlmInterface(i, m);
    if (!(z < h)) { break; }
    lowerHeight = z; lower = m;
  }
  let upperHeight = mlmInterface(i, m);
  var lowerFlow = 0.0;
  if (lower < K) { lowerFlow = mlmFlow(i, lower); }
  let flow = lowerFlow + (mlmFlow(i, m) - lowerFlow) * (h - lowerHeight) / (upperHeight - lowerHeight);
  let density = pi * LV[L_SM + m] / (RGAS * D[D_THV + m * C + i] * D[D_EXM + m * C + i]);
  let subsidence = -flow / (density * GRAV);
  let x = dt / MLM_MEMORY;
  var fresh = 1.0 - exp(-x);
  if (x < 1e-2) { fresh = x * (1.0 - 0.5 * x * (1.0 - x / 3.0 * (1.0 - 0.25 * x))); }
  let mean = PH[PH_MLMSUB + i] + (subsidence - PH[PH_MLMSUB + i]) * fresh;
  PH[PH_MLMSUB + i] = mean;
  let sinking = !(mean > -MLM_SUBSIDENCE);
  var thetaAbove = IN[S_TH + above] - LHEAT * aboveCloud / (CP * D[D_EXM + above]);
  var qtAbove = max(0.0, IN[S_Q + above]) + aboveCloud;
  if (MLM_INTERPOLATE && k < K - 1) {
    let higher = above - C; let higherCloud = max(0.0, IN[S_QC + higher]);
    let below = D[D_GEO + above + C] + LV[L_GABS + k + 1];
    let share = clamp((GRAV * h - below) / (D[D_GEO + above] + LV[L_GABS + k] - below), 0.0, 1.0);
    thetaAbove += share * (IN[S_TH + higher] - LHEAT * higherCloud / (CP * D[D_EXM + higher]) - thetaAbove);
    qtAbove += share * (max(0.0, IN[S_Q + higher]) + higherCloud - qtAbove);
  }
  if (jump.layer >= 0) { thetaAbove = jump.thetaL; qtAbove = jump.qt; }
  var light = sun; var home = STRATUS_K;
  if (DECK_TOP) {
    if (jump.layer >= 0) { home = select(jump.layer + 1, jump.layer, jump.share < 1.0); }
    else { home = K - 1; for (; home > 1; home--) { if (!(mlmInterface(i, home) < h)) { break; } } }
    if (sun.incident > 0.0) {
      let hdx = home * C + i; let mass = pi * LV[L_DS + home] / GRAV;
      var layerWater = max(0.0, IN[S_QC + hdx]) * mass;
      let cu = cumulusCloud(home, i);
      if (!CU_SUBCOL && cu.y * mass > 0.0) { layerWater += cu.y * mass; }
      light.layer = layerWater; light.clear = sun.rate * layerWater; light.unit = cloudOptics(IN[S_TH + hdx] * D[D_EXM + hdx], sun.continental).x;
    }
  }
  let start = MlmState(h, heat / weight, water / weight);
  var now = MlmOut(0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
  var passed = 0.0;
  if (sinking && !standDown) {
    now = mlmDiagnose(start, pi, sensible, evaporation, thetaAbove, qtAbove, light);
    if (MLM_BL_GATE) { if (PH[PH_REGIME + i] == 3.0) { passed = 1.0; } } else if (now.jump >= MLM_MININV) { passed = 1.0; }
  }
  var gate = passed;
  if (MLM_GATEMEM > 0.0) { gate = PH[PH_MLMGATE + i] + (passed - PH[PH_MLMGATE + i]) * mlmFresh(dt / MLM_GATEMEM); }
  if (standDown && !SMOOTH_STAND_DOWN) { gate = 0.0; }
  PH[PH_MLMGATE + i] = gate;
  if (!(gate > MLM_UNDECIDED || (gate == MLM_UNDECIDED && passed > 0.0)) || MLM_BYPASS) { mlmRest(i, resting, dt); return none; }
  if (!sinking) { now = mlmDiagnose(start, pi, sensible, evaporation, thetaAbove, qtAbove, light); }
  var next = now; var top = h;
  if (dt > 0.0) {
    let deepened = max(1.0, h + dt * (now.entrainment + subsidence));
    top = deepened;
    if (MLM_PROGNOSTIC) { top = max(depth, min(ceiling, deepened)); }
    next = mlmDiagnose(MlmState(top, start.thetaL + dt * now.heat / deepened, max(0.0, start.qt + dt * now.water / deepened)), pi, sensible, evaporation, thetaAbove, qtAbove, light);
  }
  if (!(mlmFinite(next.lwp) && mlmFinite(next.cover) && mlmFinite(now.entrainment))) { mlmRest(i, resting, dt); return none; }
  PH[PH_MLMH + i] = top;
  var replaced = K;
  if (DECK_ABOVE) {
    let deckTop = select(top, jump.height, jump.layer >= 0);
    replaced = K - 1;
    for (; replaced > 1; replaced--) { if (!(mlmInterface(i, replaced) < deckTop)) { break; } }
  }
  return MlmDeck(true, next.cover, next.lwp, now.entrainment, select(0.0, select(top, jump.height, jump.layer >= 0), MLM_PROGNOSTIC), f32(max(jump.layer, 0)), select(0.0, jump.share, jump.layer >= 0), f32(home), f32(replaced));
}
`;

/*
 * The sea-cell branch of the physics kernel's surface update, shared as
 * text so that a kernel with a prescribed net flux steps the same ice;
 * it expects h, T, net, absorbed, contrast, diffuse, ocean, capacity, cover,
 * snow0, dt and i. With PENETRATING, open water keeps the share PH_TRANS of the
 * absorbed sunlight out of T and adds it to PH_PEN (J/m²), and with
 * leadPenetration so do the leads of an iced cell.
 */
export const seaSurfaceWgsl = (o) => {
  const light = !!o.iceLight, brine = !!o.brineReservoir, hibler = o.leadClosure === 'hibler', turbulent = !!(o.iceTransfer && o.iceTransfer.turbulent), phases = !!o.iceAlbedoPhases, poreFlood = o.snowIceFlooding === 'pores', twoTile = o.surfaceExchange === 'roughness' && (o.exchangeOptions?.seaIceTiles ?? EXCHANGE_DEFAULTS.seaIceTiles) === 'two';
  const leadLight = !!o.leadPenetration, traceMelt = turbulent && !!o.iceTransfer.traceMelt, leadsTake = leadLight ? '((1.0 - cover) * (waterFlux + ocean) - leadLight) * dt' : '(1.0 - cover) * (waterFlux + ocean) * dt';
  const lead = turbulent && o.iceTransfer.leadTemperature === 'water' ? 'select(FREEZING, FREEZING + PH[PH_WHEAT + i] / capacity, PH[PH_WET + i] > 0.5)' : 'FREEZING';
  const areaLoss = o.areaLossFactor === undefined || o.areaLossFactor === 1 ? '' : 'AREA_LOSS * ';
  const ponds = !!o.meltPonds, multiCat = (o.categories ?? 1) > 1;
  if (multiCat) {
    return `if (h <= 0.0) {
    if (snow0 > 0.0) { T -= LFUS * snow0 / capacity; PH[PH_SNOW + i] = 0.0; }
    for (var n: u32 = 0u; n < 5u; n++) { let idx = i32(n) * C + i; PH[PH_CATA + idx] = 0.0; PH[PH_CATV + idx] = 0.0; PH[PH_CATS + idx] = 0.0; PH[PH_CATT + idx] = FREEZING; }
${ponds ? '    PH[PH_PONDV + i] = 0.0; PH[PH_PONDL + i] = 0.0;\n' : ''}    var pen = 0.0;
    if (PENETRATING) { pen = absorbed * PH[PH_TRANS + i]; PH[PH_PEN + i] += dt * pen; }
    T += dt * (net + ocean - pen) / capacity;
    var fresh = 0.0;
    if (T < FREEZING) {
      let volume = (FREEZING - T) * capacity / LATENT_ICE; let area = min(1.0, volume / LEADC);
      if (area >= MIN_CONC && volume >= MIN_VOLUME) {
        h = volume / area; T = FREEZING; fresh = area;${turbulent ? ' PH[PH_WHEAT + i] = 0.0;' : ''}
        let b = i32(itdBracket(h)) * C + i;
        PH[PH_CATA + b] = area; PH[PH_CATV + b] = volume; PH[PH_CATS + b] = 0.0; PH[PH_CATT + b] = FREEZING;
      }
    }
    PH[PH_CONC + i] = fresh;
    PH[PH_SNOWALB + i] = ALB_FRESH;
  } else {
    var ca: array<f32, 5>; var cv: array<f32, 5>; var cs: array<f32, 5>; var cT: array<f32, 5>; var hOld: array<f32, 5>;
    var A0 = 0.0; var E0 = 0.0;
    for (var n: u32 = 0u; n < 5u; n++) {
      let idx = i32(n) * C + i;
      ca[n] = PH[PH_CATA + idx]; cv[n] = PH[PH_CATV + idx]; cs[n] = PH[PH_CATS + idx]; cT[n] = PH[PH_CATT + idx]; hOld[n] = 0.0;
      if (ca[n] > 0.0) { A0 += ca[n]; E0 += ca[n] * SKINC * (cT[n] - FREEZING); }
    }
    if (!(A0 > 0.0)) {
      let b = itdBracket(h);
      ca[b] = cover; cv[b] = cover * h; cs[b] = cover * snow0; cT[b] = T;
      A0 = cover; E0 = cover * SKINC * (T - FREEZING);
    }
    let Tice = FREEZING + E0 / (A0 * SKINC);
    let split = ${twoTile ? 'contrast + tileSplit' : `contrast - LEADX * (${lead} - Tice)`};
    let iceFlux = net - (1.0 - A0) * split; let waterFlux = net + A0 * split;
${leadLight ? '    var leadLight = 0.0;\n    if (PENETRATING) { leadLight = (1.0 - A0) * (absorbed + A0 * contrast) * PH[PH_TRANS + i]; PH[PH_PEN + i] += dt * leadLight; }\n' : ''}    let lambdaCat = min(4.0 * STEFAN * Tice * Tice * Tice + LEADX, 0.25 * SKINC / dt);
    var anyMelt = false;${ponds ? ' var pondMeltSum = 0.0;' : ''}
    for (var n: u32 = 0u; n < 5u; n++) {
      if (!(ca[n] > 0.0)) { continue; }
      let hn0 = cv[n] / ca[n]; var sn = cs[n] / ca[n]; var Tn = cT[n];
      var Fn = iceFlux - lambdaCat * (Tn - Tice);
      hOld[n] = hn0;
${light ? `      let passed = max(0.0, absorbed - (1.0 - A0) * contrast) * (I0_CLEAR + (I0_CLOUDY - I0_CLEAR) * diffuse) * max(0.0, 1.0 - sn / FULLSNOW_ICE);
      let through = passed * exp(-ICE_EXT * max(0.0, hn0 - ICE_TOP));
      Fn -= through;
` : ''}      let conduction = (FREEZING - Tn) / (max(hn0, HMIN) / COND + sn / (RHOSNOW * KSNOW));
      Tn += dt * (Fn + conduction) / SKINC;
      var hn = hn0 + dt * (conduction - ocean) / LATENT_ICE;
${light ? `      var share = 0.0;
      if (PENETRATING) { share = PH[PH_TRANS + i]; PH[PH_PEN + i] += dt * ca[n] * through * share; }
      hn -= dt * through * (1.0 - share) / LATENT_ICE;
` : ''}      if (Tn > MELTING) {
        anyMelt = true;
        var exc = (Tn - MELTING) * SKINC; Tn = MELTING;
        let fromSnow = min(sn, exc / LFUS);
        sn -= fromSnow; exc -= fromSnow * LFUS;
        let topMelt = exc / LATENT_ICE;
        hn -= topMelt;
${ponds ? '        pondMeltSum += ca[n] * (fromSnow / 1000.0 + (RHOICE / 1000.0) * topMelt);\n' : ''}      }
      cv[n] = hn; cs[n] = sn; cT[n] = Tn;
    }
${turbulent ? `    let wWet = PH[PH_WET + i] > 0.5;
    let wStored = select(0.0, PH[PH_WHEAT + i], wWet) + ${leadLight ? '((1.0 - A0) * (waterFlux + ocean) - leadLight) * dt' : '(1.0 - A0) * (waterFlux + ocean) * dt'};
    let leadHeat = select(wStored, min(0.0, wStored), wWet);
    var wHeat = select(0.0, max(0.0, wStored), wWet);
    let wRise = wHeat / capacity;
    let wBasal = PH[PH_CONDUCT + i] * wRise * dt;
    let wLateral = min(1.0, XFER_RATE * pow(max(wRise, 1.0e-30), XFER_EXP) * dt);
    let wSideWant = ${traceMelt ? 'select(select(0.0, wLateral, wRise > 0.0 && wLateral >= COVER_GRAIN), 1.0, wRise > 0.0 && A0 < MIN_CONC)' : 'select(0.0, wLateral, wRise > 0.0 && wLateral >= COVER_GRAIN)'};
    var vPos = 0.0;
    for (var n: u32 = 0u; n < 5u; n++) { if (ca[n] > 0.0) { vPos += ca[n] * max(0.0, cv[n]); } }
    let wWanted = A0 * wBasal + LATENT_ICE * wSideWant * vPos;
    let wShare = select(1.0, wHeat / wWanted, wWanted > wHeat);
    let wSide = wShare * wSideWant;
    let basalDh = wShare * wBasal / LATENT_ICE;
    var wLost = 0.0;
    for (var n: u32 = 0u; n < 5u; n++) { if (ca[n] > 0.0) { cv[n] -= basalDh; wLost += wSide * ca[n] * max(0.0, cv[n]); } }
    wHeat = max(0.0, wHeat - A0 * wShare * wBasal - LATENT_ICE * wLost);
` : `    let leadHeat = ${leadLight ? '((1.0 - A0) * (waterFlux + ocean) - leadLight) * dt' : '(1.0 - A0) * (waterFlux + ocean) * dt'};
    let wSide = 0.0;
`}    let leadMelt = max(0.0, leadHeat / LATENT_ICE); let leadIce = max(0.0, -leadHeat / LATENT_ICE);
    if (leadMelt > 0.0) {
      let dhLead = leadMelt / A0;
      for (var n: u32 = 0u; n < 5u; n++) { if (ca[n] > 0.0) { cv[n] -= dhLead; } }
    }
    var ce: array<f32, 5>;
    var surplus = 0.0;
    for (var n: u32 = 0u; n < 5u; n++) {
      if (!(ca[n] > 0.0)) { ca[n] = 0.0; cv[n] = 0.0; cs[n] = 0.0; ce[n] = 0.0; continue; }
      let an = ca[n]; let sn = cs[n]; let Tn = cT[n]; let hn = cv[n];
      let dAside = wSide * an; let aKeep = an - dAside;
      let latLost = wSide * an * max(0.0, hn);
      var vn = an * hn - latLost + dAside * (sn / RHOICE - SKINC * (Tn - FREEZING) / LATENT_ICE);
      var sKeep = aKeep * sn;
      var aNext = aKeep;
      if (n == 0u && aNext > 0.0 && hn > 0.0 && hn < hOld[0u]) {
        let dA0 = aNext * cat0MeltOut(hOld[0u], hOld[0u] - hn);
        if (dA0 > 0.0) {
          aNext -= dA0;
          vn += dA0 * (sn / RHOICE - SKINC * (Tn - FREEZING) / LATENT_ICE);
          sKeep = aNext * sn;
        }
      }
      if (aNext <= 0.0 || vn <= 0.0) {
        surplus += aNext * SKINC * (Tn - FREEZING) - LATENT_ICE * vn - LFUS * sKeep;
        ca[n] = 0.0; cv[n] = 0.0; cs[n] = 0.0; ce[n] = 0.0;
      } else {
        ca[n] = aNext; cv[n] = vn; cs[n] = sKeep; ce[n] = aNext * SKINC * (Tn - FREEZING);
      }
    }
    var Acur = 0.0; var Vsurv = 0.0;
    for (var n: u32 = 0u; n < 5u; n++) { Acur += ca[n]; Vsurv += cv[n]; }
    if (surplus != 0.0 && Acur > 0.0) {
      if (surplus > 0.0) {
        let meltNeed = surplus / LATENT_ICE;
        if (Vsurv > meltNeed) {
          let keep = 1.0 - meltNeed / Vsurv;
          for (var n: u32 = 0u; n < 5u; n++) { cv[n] *= keep; }
          surplus = 0.0;
        } else {
          for (var n: u32 = 0u; n < 5u; n++) {
            if (ca[n] > 0.0) { surplus += ce[n] - LATENT_ICE * cv[n] - LFUS * cs[n]; }
            ca[n] = 0.0; cv[n] = 0.0; cs[n] = 0.0; ce[n] = 0.0;
          }
          Acur = 0.0; Vsurv = 0.0;
        }
      } else {
        let addVol = -surplus / LATENT_ICE;
        for (var n: u32 = 0u; n < 5u; n++) { if (ca[n] > 0.0) { cv[n] += (ca[n] / Acur) * addVol; } }
        surplus = 0.0;
      }
    }
    if (leadIce > 0.0) {
      let dAlead = min(max(0.0, 1.0 - Acur), ${hibler ? '' : '(1.0 - A0) * '}leadIce / LEADC);
      ca[0u] += dAlead; cv[0u] += leadIce; Acur += dAlead;
    }
    var Atot = 0.0; var Vtot = 0.0; var Stot = 0.0; var Etot = 0.0;
    for (var n: u32 = 0u; n < 5u; n++) { Atot += ca[n]; Vtot += cv[n]; Stot += cs[n]; Etot += ce[n]; }
    let remaining = Etot - LATENT_ICE * Vtot - LFUS * Stot + surplus;
    if (Atot < GONE_CONC || Vtot < GONE_VOLUME) {
      T = FREEZING + ${turbulent ? '(wHeat + remaining)' : 'remaining'} / capacity;
      h = 0.0; PH[PH_SNOW + i] = 0.0; PH[PH_CONC + i] = 0.0; PH[PH_SNOWALB + i] = ALB_FRESH;${turbulent ? ' PH[PH_WHEAT + i] = 0.0;' : ''}${ponds ? ' PH[PH_PONDV + i] = 0.0; PH[PH_PONDL + i] = 0.0;' : ''}
      for (var n: u32 = 0u; n < 5u; n++) { let idx = i32(n) * C + i; PH[PH_CATA + idx] = 0.0; PH[PH_CATV + idx] = 0.0; PH[PH_CATS + idx] = 0.0; PH[PH_CATT + idx] = FREEZING; }
    } else {
      for (var n: u32 = 0u; n < 5u; n++) {
        if (!(ca[n] > 0.0)) { continue; }
        let hn = cv[n] / ca[n]; let sn = cs[n] / ca[n];
        var Tn = FREEZING + ce[n] / (ca[n] * SKINC);
${poreFlood ? `        let floodedH = max(0.0, sn - (RHOWATER - RHOICE) * hn) / (RHOWATER - RHOICE + RHOSNOW);
        let snowUsed = RHOSNOW * floodedH;
        let poreHeat = LFUS * (RHOICE - RHOSNOW) * floodedH;
        let skinRoom = max(0.0, (FREEZING - Tn) * SKINC);
        let toSkin = min(poreHeat, skinRoom);
        Tn += toSkin / SKINC;
        let remHeat = poreHeat - toSkin;
        var iceGain = floodedH;
        if (remHeat > 0.0) {
${turbulent ? '          if (wWet) { wHeat += ca[n] * remHeat; } else { iceGain -= remHeat / LATENT_ICE; }\n' : '          iceGain -= remHeat / LATENT_ICE;\n'}        }
        cs[n] -= ca[n] * snowUsed; cv[n] += ca[n] * iceGain; ce[n] = ca[n] * SKINC * (Tn - FREEZING);` : `        let snowUsed = max(0.0, sn - (RHOWATER - RHOICE) * hn) * RHOICE / RHOWATER;
        cs[n] -= ca[n] * snowUsed; cv[n] += ca[n] * (snowUsed / RHOICE);`}
      }
      itdRemap(&ca, &cv, &cs, &ce, hOld);
      var Anew = 0.0; var Vnew = 0.0; var Snew = 0.0; var Enew = 0.0;
      for (var n: u32 = 0u; n < 5u; n++) {
        let idx = i32(n) * C + i;
        PH[PH_CATA + idx] = ca[n]; PH[PH_CATV + idx] = cv[n]; PH[PH_CATS + idx] = cs[n];
        PH[PH_CATT + idx] = select(FREEZING, FREEZING + ce[n] / (ca[n] * SKINC), ca[n] > 0.0);
        Anew += ca[n]; Vnew += cv[n]; Snew += cs[n]; Enew += ce[n];
      }
      T = FREEZING + Enew / (Anew * SKINC); h = Vnew / Anew; let snow = Snew / Anew;
      PH[PH_CONC + i] = Anew; PH[PH_SNOW + i] = snow;${turbulent ? ' PH[PH_WHEAT + i] = wHeat;' : ''}
      PH[PH_SNOWALB + i] = select(ALB_FRESH, ${phases ? 'phasedSnow(PH[PH_SNOWALB + i], T, dt, anyMelt)' : 'agedSnow(PH[PH_SNOWALB + i], T, dt, ICE_SNOWFLOOR)'}, snow > 0.0);
${ponds ? '      evolvePond(i, pondMeltSum / A0, T, h, A0, Anew, dt);\n' : ''}    }
  }`;
  }
  return `if (h <= 0.0) {
    if (snow0 > 0.0) { T -= LFUS * snow0 / capacity; PH[PH_SNOW + i] = 0.0; }
${ponds ? '    PH[PH_PONDV + i] = 0.0; PH[PH_PONDL + i] = 0.0;\n' : ''}    var pen = 0.0;
    if (PENETRATING) { pen = absorbed * PH[PH_TRANS + i]; PH[PH_PEN + i] += dt * pen; }
    T += dt * (net + ocean - pen) / capacity;
    var fresh = 0.0;
    if (T < FREEZING) {
      let volume = (FREEZING - T) * capacity / LATENT_ICE; let area = min(1.0, volume / LEADC);
      if (area >= MIN_CONC && volume >= MIN_VOLUME) { h = volume / area; T = FREEZING; fresh = area;${brine ? ' PH[PH_BRINE + i] = 0.0;' : ''}${ponds ? ' PH[PH_PONDV + i] = 0.0; PH[PH_PONDL + i] = 0.0;' : ''}${turbulent ? ' PH[PH_WHEAT + i] = 0.0;' : ''} }
    }
    PH[PH_CONC + i] = fresh;
    PH[PH_SNOWALB + i] = ALB_FRESH;
  } else {
    var snow = snow0;
    let split = ${twoTile ? 'contrast + tileSplit' : `contrast - LEADX * (${lead} - T)`};
    ${light ? 'var' : 'let'} iceFlux = net - (1.0 - cover) * split; let waterFlux = net + cover * split;
${leadLight ? '    var leadLight = 0.0;\n    if (PENETRATING) { leadLight = (1.0 - cover) * (absorbed + cover * contrast) * PH[PH_TRANS + i]; PH[PH_PEN + i] += dt * leadLight; }\n' : ''}${light ? `    let passed = max(0.0, absorbed - (1.0 - cover) * contrast) * (I0_CLEAR + (I0_CLOUDY - I0_CLEAR) * diffuse) * max(0.0, 1.0 - snow / FULLSNOW_ICE);
    let through = passed * exp(-ICE_EXT * max(0.0, h - ICE_TOP));
${brine ? '    let filling = T >= MELTING || PH[PH_BRINE + i] > 0.0;\n' : ''}    iceFlux -= ${brine ? 'select(through, passed, filling)' : 'through'};
` : ''}${brine ? `    let depth = max(h, HMIN); let insulation = snow / (RHOSNOW * KSNOW);
    var conduction = (FREEZING - T) / (depth / COND + insulation); var base = conduction;
    var reservoir = PH[PH_BRINE + i] + dt * select(0.0, passed - through, filling);
    if (reservoir > 0.0 && T < MELTING) {
      let upper = (MELTING - T) / (depth / (4.0 * COND) + insulation); let lower = (FREEZING - MELTING) / (3.0 * depth / (4.0 * COND));
      let cost = dt * (upper - lower); let part = min(1.0, reservoir / cost);
      conduction += part * (upper - conduction); base += part * (lower - base);
      reservoir = select(0.0, reservoir - cost, part >= 1.0);
    }
    T += dt * (iceFlux + conduction) / SKINC;
    var thickness = h + dt * (base - ocean) / LATENT_ICE;
` : `    let conduction = (FREEZING - T) / (max(h, HMIN) / COND + snow / (RHOSNOW * KSNOW));
    T += dt * (iceFlux + conduction) / SKINC;
    var thickness = h + dt * (conduction - ocean) / LATENT_ICE;
`}${light ? `    var share = 0.0;
    if (PENETRATING) { share = PH[PH_TRANS + i]; PH[PH_PEN + i] += dt * cover * through * share; }
    thickness -= dt * through * (1.0 - share) / LATENT_ICE;
` : ''}${ponds ? '    var pondDm = 0.0;\n' : ''}${phases ? `    let meltedNow = T > MELTING;
    if (meltedNow) {` : '    if (T > MELTING) {'}
      var excess = (T - MELTING) * SKINC; T = MELTING;
      let fromSnow = min(snow, excess / LFUS);
      snow -= fromSnow; excess -= fromSnow * LFUS;
      ${ponds ? 'let topMelt = excess / LATENT_ICE; thickness -= topMelt; pondDm = fromSnow / 1000.0 + (RHOICE / 1000.0) * topMelt;' : 'thickness -= excess / LATENT_ICE;'}
    }
${turbulent ? `    let wWet = PH[PH_WET + i] > 0.5;
    let wStored = select(0.0, PH[PH_WHEAT + i], wWet) + ${leadsTake};
    let leadHeat = select(wStored, min(0.0, wStored), wWet);
    var wHeat = select(0.0, max(0.0, wStored), wWet);
    let wRise = wHeat / capacity;
    let wBasal = PH[PH_CONDUCT + i] * wRise * dt;
    let wLateral = min(1.0, XFER_RATE * pow(max(wRise, 1.0e-30), XFER_EXP) * dt);
    let wSideWant = ${traceMelt ? 'select(select(0.0, wLateral, wRise > 0.0 && wLateral >= COVER_GRAIN), 1.0, wRise > 0.0 && cover < MIN_CONC)' : 'select(0.0, wLateral, wRise > 0.0 && wLateral >= COVER_GRAIN)'};
    let wWanted = cover * wBasal + LATENT_ICE * wSideWant * cover * max(0.0, thickness);
    let wShare = select(1.0, wHeat / wWanted, wWanted > wHeat);
    let wSide = wShare * wSideWant;
    thickness -= wShare * wBasal / LATENT_ICE;
    let wLost = wSide * cover * max(0.0, thickness);
    wHeat = max(0.0, wHeat - cover * wShare * wBasal - LATENT_ICE * wLost);
    let leadIce = max(0.0, -leadHeat / LATENT_ICE);
    let melted = max(0.0, -(cover * (thickness - h))) + max(0.0, leadHeat / LATENT_ICE);
    var volume = cover * thickness - wLost - leadHeat / LATENT_ICE;
    let remaining = cover * SKINC * (T - FREEZING) - LATENT_ICE * volume - LFUS * cover * snow${brine ? ' + cover * reservoir' : ''};
` : `    let leadHeat = ${leadsTake};
    let melted = max(0.0, -(cover * (thickness - h))) + max(0.0, leadHeat / LATENT_ICE);
    let leadIce = max(0.0, -leadHeat / LATENT_ICE);
    let remaining = cover * SKINC * (T - FREEZING) - LATENT_ICE * (cover * thickness - leadHeat / LATENT_ICE) - LFUS * cover * snow${brine ? ' + cover * reservoir' : ''};
    var volume = cover * thickness - leadHeat / LATENT_ICE;
`}    let area = ${turbulent ? `min(1.0, (cover - AREA_LOSS * melted / (2.0 * h)) * (1.0 - wSide) + ` : `min(1.0, cover - ${areaLoss}melted / (2.0 * h) + `}${hibler ? '' : '(1.0 - cover) * '}leadIce / LEADC);
    if (area < cover) { volume += (cover - area) * (snow / RHOICE - ${brine ? '(SKINC * (T - FREEZING) + reservoir)' : 'SKINC * (T - FREEZING)'} / LATENT_ICE); }
    else if (area > cover) { T = FREEZING + cover * (T - FREEZING) / area; snow = cover * snow / area;${brine ? ' reservoir = cover * reservoir / area;' : ''} }
${brine ? `    if (area > 0.0) { let over = min(reservoir, max(0.0, reservoir - BRINE_SHARE * LATENT_ICE * max(0.0, volume) / area) / (1.0 - BRINE_SHARE)); reservoir -= over; volume -= area * over / LATENT_ICE; }
` : ''}    if (area < GONE_CONC || volume < GONE_VOLUME) { T = FREEZING + ${turbulent ? '(wHeat + remaining)' : 'remaining'} / capacity; h = 0.0; snow = 0.0; PH[PH_CONC + i] = 0.0;${brine ? ' reservoir = 0.0;' : ''}${ponds ? ' PH[PH_PONDV + i] = 0.0; PH[PH_PONDL + i] = 0.0;' : ''}${turbulent ? ' PH[PH_WHEAT + i] = 0.0;' : ''} } else {
      let spread = volume / area;
${poreFlood ? `      let floodedH = max(0.0, snow - (RHOWATER - RHOICE) * spread) / (RHOWATER - RHOICE + RHOSNOW);
      let snowUsed = RHOSNOW * floodedH;
      let poreHeat = LFUS * (RHOICE - RHOSNOW) * floodedH;
      let skinRoom = max(0.0, (FREEZING - T) * SKINC);
      let toSkin = min(poreHeat, skinRoom);
      T += toSkin / SKINC;
      let remHeat = poreHeat - toSkin;
      var iceGain = floodedH;
      if (remHeat > 0.0) {
${turbulent ? '        if (wWet) { wHeat += area * remHeat; } else { iceGain -= remHeat / LATENT_ICE; }\n' : '        iceGain -= remHeat / LATENT_ICE;\n'}      }
      snow -= snowUsed; h = spread + iceGain; PH[PH_CONC + i] = area;${turbulent ? ' PH[PH_WHEAT + i] = wHeat;' : ''}` : `      let flooded = max(0.0, snow - (RHOWATER - RHOICE) * spread) * RHOICE / RHOWATER;
      snow -= flooded; h = spread + flooded / RHOICE; PH[PH_CONC + i] = area;${turbulent ? ' PH[PH_WHEAT + i] = wHeat;' : ''}`}${ponds ? '\n      evolvePond(i, pondDm, T, h, cover, area, dt);' : ''}
    }
    PH[PH_SNOW + i] = snow;
${brine ? '    PH[PH_BRINE + i] = reservoir;\n' : ''}    PH[PH_SNOWALB + i] = select(ALB_FRESH, ${phases ? 'phasedSnow(PH[PH_SNOWALB + i], T, dt, meltedNow)' : 'agedSnow(PH[PH_SNOWALB + i], T, dt, ICE_SNOWFLOOR)'}, snow > 0.0);
  }`;
};

const lit = (x) => Number(x).toExponential(10);
const turbulentConstants = (t) => ` const XFER_RATE: f32 = ${lit(t.lateralRate)}; const XFER_EXP: f32 = ${lit(t.lateralExponent)}; const COVER_GRAIN: f32 = ${lit(COVER_GRAIN)};`;


/*
 * Snow of `amount` kg/m² falling on sea cell i, on its ice or into its water.
 */
export const snowOnSea = (amount, categories = 1) => `if (IN[S_ICE + i] > 0.0) {
      let conc = PH[PH_CONC + i]; let cover = select(conc, 1.0, conc <= 0.0);
${categories > 1 ? `      let leadVol = (1.0 - cover) * (${amount}) / RHOICE;
      var sumA = 0.0; var sumV = 0.0;
      for (var n: u32 = 0u; n < 5u; n++) { let idx = i32(n) * C + i; sumA += PH[PH_CATA + idx]; sumV += PH[PH_CATV + idx]; }
      if (!(sumA > 0.0)) {
        let b = i32(itdBracket(IN[S_ICE + i])) * C + i;
        PH[PH_CATA + b] = cover; PH[PH_CATV + b] = cover * IN[S_ICE + i]; PH[PH_CATS + b] = cover * PH[PH_SNOW + i]; PH[PH_CATT + b] = IN[S_TS + i];
        sumA = cover; sumV = cover * IN[S_ICE + i];
      }
      for (var n: u32 = 0u; n < 5u; n++) {
        let idx = i32(n) * C + i; let an = PH[PH_CATA + idx];
        if (an > 0.0) {
          PH[PH_CATS + idx] += an * (${amount});
          PH[PH_CATV + idx] += select(leadVol * (an / sumA), leadVol * (PH[PH_CATV + idx] / sumV), sumV > 0.0);
        }
      }
` : ''}      PH[PH_SNOW + i] += ${amount};
      PH[PH_SNOWALB + i] = refreshedSnow(PH[PH_SNOWALB + i], ${amount});
      IN[S_ICE + i] += (1.0 - cover) * (${amount}) / (RHOICE * cover);
    } else { IN[S_TS + i] -= LFUS * (${amount}) / PH[PH_CAP + i]; }`;

export function multiCatRain(body, categories) {
  return patchOnce(body, [snowOnSea('rained + convected'), snowOnSea('rained + convected', categories)], 'multiCatRain');
}

/*
 * The column physics runs as four kernels: physics (the surface's state,
 * the exchange and the deck), radiation (the clouds and the shortwave, on
 * full calls only when held), longwave (one thread per column, sweeping
 * the g-points a chunk at a time) and physicsSurface (the surface's energy
 * budget, the heating and the surface's own state). Each leaves what the
 * later ones read in the K1 register, free between the stages of a step:
 * per layer the ozone, the cloud emissivity, the overlap share and weight
 * and (unheld) the net flux, which the longwave turns into the net flux
 * after it; and per column the scalars stash() numbers.
 */
const longwaveStash = (twoTile = false) => `const LWS_CLOUD: i32 = 0; const LWS_SHARE: i32 = K * C; const LWS_OZONE: i32 = 2 * K * C; const LWS_FLUX: i32 = 3 * K * C; const LWS_ALPHA: i32 = 4 * K * C; const LWS_SCALAR: i32 = 5 * K * C;
const LWS_SHIELD: i32 = 5 * K * C + ${twoTile ? 28 : 26} * C; const LWS_SHIELD_NIR: i32 = 7 * K * C + ${twoTile ? 28 : 26} * C;
fn stashed(j: i32, i: i32) -> f32 { return OUT[LWS_SCALAR + j * C + i]; }
fn stash(j: i32, i: i32, x: f32) { OUT[LWS_SCALAR + j * C + i] = x; }
`;
const LONGWAVE_STASH = longwaveStash(false);
export const LONGWAVE_STASH_FLOATS = (K, C, shielding = false, twoTile = false) => (shielding ? 8 : 5) * K * C + (twoTile ? 28 : 26) * C;
/*
 * The correlated longwave's sweeps with the g-points taken a chunk at a
 * time, each chunk's fluxes held in scalars: the chunk's code is unrolled
 * here, so the g-points' fluxes stay in registers where arrays indexed by
 * g would be private memory the kernel streams through on every layer.
 * Each layer's paths and overlap weights are found again for every chunk,
 * and the layer's heat carries from chunk to chunk in g-point order, so
 * every sum adds the same terms in the same order as one pass over all
 * g-points would.
 */
const LONGWAVE_DOWN = 12, LONGWAVE_UP = 6;
function columnStep(seen, alpha, previous, depth, water, inside, outside, cov) {
  return `{
      var stay = 0.0; var start = ${seen};
      if (${previous} > 0.0) {
        let joint = ${previous} + ${seen} - (${alpha} * max(${previous}, ${seen}) + (1.0 - ${alpha}) * (${previous} + ${seen} - ${previous} * ${seen}));
        stay = clamp(joint / ${previous}, 0.0, 1.0);
        start = select(0.0, clamp((${seen} - joint) / (1.0 - ${previous}), 0.0, 1.0), ${previous} < 1.0);
      }
      let unit = select(0.0, 1.0 / ${seen}, ${seen} > 0.0); let t = ${depth} * unit; let w = ${water} * unit;
      let nowIn = ${inside}.x * stay + ${outside}.x * start;
      let carried = ${inside}.yzw * stay + ${outside}.yzw * start;
      let covCarried = ${alpha} * (${cov}.x * stay + ${cov}.y * start);
      let covOutNext = ${alpha} * (${cov}.x * (1.0 - stay) + ${cov}.y * (1.0 - start));
      let cross = select(0.0, SPREAD * covCarried, CORR_SPREAD);
      ${outside} = ${inside} * (1.0 - stay) + ${outside} * (1.0 - start);
      ${inside} = vec4<f32>(nowIn, carried.x + t * nowIn, carried.y + 2.0 * t * (carried.x + cross) + (1.0 + SPREAD2) * t * t * nowIn, carried.z + w * nowIn);
      ${cov} = vec2<f32>(covCarried + SPREAD * t * nowIn, covOutNext);
    }`;
}

function longwaveSweeps(held, ng, { layer, chainF, cloudE, alpha, downEnd, upEnd }) {
  const split = (size) => Array.from({ length: Math.ceil(ng / size) }, (_, n) => Array.from({ length: Math.min(size, ng - n * size) }, (_, j) => n * size + j));
  const downChunks = split(LONGWAVE_DOWN), upChunks = split(LONGWAVE_UP);
  const each = (G, line) => G.map(line).join('');
  const chainDown = `
        let f = ${chainF('k')}; let a = select(0.0, ${chainF('max(k - 1, 0)')}, k > 0); let alpha = ${alpha('k')};
        let cloudIn = select(0.0, ${cloudE} / f, f > 0.0); let clearIn = select(${cloudE}, 0.0, f > 0.0);
        let both = a + f - (alpha * max(a, f) + (1.0 - alpha) * (a + f - a * f));
        let p00 = 1.0 - a - f + both; let p01 = f - both; let p10 = a - both;
        let clearShare = select(0.0, 1.0 / (1.0 - a), a < 1.0); let cloudShare = select(0.0, 1.0 / a, a > 0.0);`;
  const chainUp = `
        let f = ${chainF('k')}; let b = select(0.0, ${chainF('min(k + 1, K - 1)')}, k < K - 1); let alpha = ${alpha('min(k + 1, K - 1)')};
        let cloudIn = select(0.0, ${cloudE} / f, f > 0.0); let clearIn = select(${cloudE}, 0.0, f > 0.0);
        let both = f + b - (alpha * max(f, b) + (1.0 - alpha) * (f + b - f * b));
        let p00 = 1.0 - f - b + both; let p01 = b - both; let p10 = f - both;
        let clearShare = select(0.0, 1.0 / (1.0 - b), b < 1.0); let cloudShare = select(0.0, 1.0 / b, b > 0.0);`;
  const carried = downChunks.length > 1 || upChunks.length > 1 ? `    var lwHeat: array<f32, K>;${held && upChunks.length > 1 ? ' var lwTaken: array<f32, K>;' : ''}\n` : '';
  const open = (n, name) => (n === 0 ? '0.0' : `lw${name}[k]`);
  const close = (n, last) => (n === upChunks.length - 1 ? last : `lwHeat[k] = heat;${held ? ' lwTaken[k] = taken;' : ''}`);
  const sweeps = (chain) => {
    let text = carried;
    downChunks.forEach((G, n) => {
      text += `    {
${each(G, (g) => (chain ? `      var down0_${g} = 0.0; var down1_${g} = 0.0;\n` : `      var down_${g} = 0.0;\n`))}      for (var k = 0; k < K; k++) {
        ${layer}${chain ? chainDown : ` let clear = 1.0 - ${cloudE};`}
        var heat = ${open(n, 'Heat')};
${each(G, (g) => (chain ? `        {
          let gas = relaxedFractionBoth(longwaveDepth(${g}, row)); let src = planckShare(${g}, t) * hot;
          let e0 = 1.0 - (1.0 - gas) * (1.0 - clearIn); let e1 = 1.0 - (1.0 - gas) * (1.0 - cloudIn);
          let from0 = down0_${g} * clearShare; let from1 = down1_${g} * cloudShare;
          let in0 = from0 * p00 + from1 * p10; let in1 = from0 * p01 + from1 * both;
          heat += e0 * (in0 - src * (1.0 - f)) + e1 * (in1 - src * f);
          down0_${g} = in0 * (1.0 - e0) + e0 * src * (1.0 - f); down1_${g} = in1 * (1.0 - e1) + e1 * src * f;
        }
` : `        {
          let e = 1.0 - (1.0 - relaxedFractionBoth(longwaveDepth(${g}, row))) * clear; let src = planckShare(${g}, t) * hot;
          heat += e * (down_${g} - src);
          down_${g} = down_${g} * (1.0 - e) + e * src;
        }
`))}        ${n === downChunks.length - 1 ? downEnd : 'lwHeat[k] = heat;'}
      }
${each(G, (g) => (chain ? `      back += down0_${g} + down1_${g};\n` : `      back += down_${g};\n`))}    }
`;
    });
    text += '    let surfaceScaled = (ts - 250.0) / 100.0;\n';
    upChunks.forEach((G, n) => {
      text += `    {
${each(G, (g) => (chain ? `      var up0_${g} = planckShare(${g}, surfaceScaled) * surfaceEmission; var up1_${g} = 0.0; var clear_${g} = up0_${g};\n` : `      var up_${g} = planckShare(${g}, surfaceScaled) * surfaceEmission; var clear_${g} = up_${g};\n`))}${held ? each(G, (g) => (chain ? `      var lift0_${g} = planckShare(${g}, surfaceScaled); var lift1_${g} = 0.0; var clearLift_${g} = lift0_${g};\n` : `      var lift_${g} = planckShare(${g}, surfaceScaled); var clearLift_${g} = lift_${g};\n`)) : ''}      for (var k = K - 1; k >= 0; k--) {
        ${layer}${chain ? chainUp : ` let clear = 1.0 - ${cloudE};`}
        var heat = ${open(n, 'Heat')};${held ? ` var taken = ${open(n, 'Taken')};` : ''}
${each(G, (g) => (chain ? `        {
          let gas = relaxedFractionBoth(longwaveDepth(${g}, row)); let src = planckShare(${g}, t) * hot;
          let e0 = 1.0 - (1.0 - gas) * (1.0 - clearIn); let e1 = 1.0 - (1.0 - gas) * (1.0 - cloudIn);
          let from0 = up0_${g} * clearShare; let from1 = up1_${g} * cloudShare;
          let in0 = from0 * p00 + from1 * p01; let in1 = from0 * p10 + from1 * both;
          heat += e0 * (in0 - src * (1.0 - f)) + e1 * (in1 - src * f);
          up0_${g} = in0 * (1.0 - e0) + e0 * src * (1.0 - f); up1_${g} = in1 * (1.0 - e1) + e1 * src * f;
          if (CLEAR_SKY) { clear_${g} = clear_${g} * (1.0 - gas) + gas * src; }
${held ? `          let rise0 = lift0_${g} * clearShare; let rise1 = lift1_${g} * cloudShare;
          let reach0 = rise0 * p00 + rise1 * p01; let reach1 = rise0 * p10 + rise1 * both;
          taken += e0 * reach0 + e1 * reach1; lift0_${g} = reach0 * (1.0 - e0); lift1_${g} = reach1 * (1.0 - e1); clearLift_${g} *= 1.0 - gas;
` : ''}        }
` : `        {
          let gas = relaxedFractionBoth(longwaveDepth(${g}, row)); let e = 1.0 - (1.0 - gas) * clear; let src = planckShare(${g}, t) * hot;
          heat += e * (up_${g} - src);
          up_${g} = up_${g} * (1.0 - e) + e * src;
          if (CLEAR_SKY) { clear_${g} = clear_${g} * (1.0 - gas) + gas * src; }
${held ? `          taken += e * lift_${g}; lift_${g} *= 1.0 - e; clearLift_${g} *= 1.0 - gas;\n` : ''}        }
`))}        ${close(n, `${upEnd}${held ? ' PH[PH_RADDF + k * C + i] = taken;' : ''}`)}
      }
${each(G, (g) => (chain ? `      outgoing += up0_${g} + up1_${g}; clearOutgoing += clear_${g};\n` : `      outgoing += up_${g}; clearOutgoing += clear_${g};\n`))}${held ? each(G, (g) => (chain ? `      escape += lift0_${g} + lift1_${g}; clearEscape += clearLift_${g};\n` : `      escape += lift_${g}; clearEscape += clearLift_${g};\n`)) : ''}    }
`;
    });
    return text;
  };
  return `  if (LW_CORRELATED && LW_CHAIN) {
    // each region's heat is its absorption less its emission: the difference of whole fluxes loses the thin top layers to f32 cancellation
${sweeps(true)}  } else if (LW_CORRELATED) {
${sweeps(false)}  }`;
}
const SOLAR_OPEN = `  var solar = vec4<f32>(0.0, 0.0, 0.0, 0.0); var ozonePrev = 0.0;
  let solarOn = SOLAR_CLIRAD && mu > 0.0;
  if (solarOn) { solar = solarGases(i, pi, mu, LWS_OZONE, LWS_CLOUD, LWS_SHARE, LWS_SHIELD_NIR); }
  let ozoneHeating = select(beam * OZONE_ABS, beam * select(0.0, OUT[LWS_CLOUD + (K - 1) * C + i], solarOn), SOLAR_CLIRAD);
  let visibleTaken = ozoneHeating + beam * solar.x;
`;
// The kernels' held variants hold the radiation between full calls as radiation.module.js's applyHeld does.
const HELD_GATE = `  if (!(PH[PH_RADP] > 0.5 || !(PH[PH_RADEMIT + i] > 0.0))) { stash(0, i, 0.0); return; }
`;
const HELD_OPEN = `  var shone = 0.0; var weighted = 0.0;
  for (var n = 0; n < i32(PH[PH_RADP + 1]); n++) {
    let turn = f32(n) * PH[PH_RADP + 2]; let c = cos(turn); let s = sin(turn);
    let ahead = MF[F_XC + 3 * i] * (sun.x * c + sun.y * s) + MF[F_XC + 3 * i + 1] * (sun.y * c - sun.x * s) + MF[F_XC + 3 * i + 2] * sun.z;
    if (ahead > 0.0) { shone += ahead; weighted += ahead * ahead; }
  }
  let mu = select(0.0, weighted / shone, shone > 0.0); let beam = S0 * sunDistance() * mu;
  PH[PH_RADMU + i] = mu * sunDistance();
  let waterDir = openWaterAlbedo(mu); let iceDir = surfaceAlbedo(ice, waterDir, snow0, skin, PH[PH_SNOWALB + i]);
  let adir = select(cover * iceDir + (1.0 - cover) * waterDir, landAlbedo, onLand);
${SOLAR_OPEN}`;
const heldStore = (aerosol) => `  for (var k = 0; k < K; k++) { PH[PH_RADSW + k * C + i] = beforeBands[k]; }
  var atmosphereSolar = ozoneHeating + vaporHeating + aerosolHeating${aerosol ? ' + aerosolHeatingN' : ''} + cloudHeating + upwardHeating;
  if (SHIELD && shieldOn) { atmosphereSolar += shieldHeating; }
  PH[PH_RADABS + i] = absorbed; PH[PH_RADEMIT + i] = surfaceEmission;
  PH[PH_RADSWDN + i] = incident * sw.y; PH[PH_RADDIR + i] = incident * sw.z;
  PH[PH_RADATM + i] = atmosphereSolar; PH[PH_RADTOA + i] = absorbed + atmosphereSolar; PH[PH_RADREFL + i] = incident - absorbed - cloudHeating - upwardHeating;
  if (SHIELD && shieldOn) { PH[PH_RADREFL + i] = beam - absorbed - atmosphereSolar; }
  if (CLEAR_SKY) {
    let clearSw = shortwave(0.0, 1.0, mu, adir, adif, light);
    var clearUp = 0.0;
    if (UPWARD && mu > 0.0) { let clearEsc = escapes(0.0, 1.0, mu, adir, adif, light); clearUp = clearEsc.y * restLoss${aerosol ? ' + clearEsc.y * (1.0 - restLoss) * aerosolLossN' : ''} + clearEsc.x * aerosolLoss + select(0.0, (clearEsc.x * (1.0 - aerosolLoss) + clearEsc.z) * ozoneLoss, ozoneLoss > 0.0); }
    PH[PH_RADCLRSW + i] = incident * (clearSw.x + clearUp) + ozoneHeating + vaporHeating + aerosolHeating${aerosol ? ' + aerosolHeatingN' : ''};
  }
`;
const HELD_GRAY = `    let outgoing = v.up + g.up + w.up; let back = v.down + g.down + w.down;
    var through = vec3<f32>(VAPOR_FRAC, GAS_FRAC, WINDOW);
    for (var k = K - 1; k >= 0; k--) {
      PH[PH_RADDF + k * C + i] = through.x * vaporE[k] + through.y * mixedE[k] + through.z * cloudE[k];
      through *= vec3<f32>(1.0 - vaporE[k], 1.0 - mixedE[k], 1.0 - cloudE[k]);
    }
    let escape = through.x + through.y + through.z;
    for (var k = 0; k < K; k++) { PH[PH_LWH + k * C + i] = netFlux[k] - beforeBands[k]; }
    PH[PH_RADBACK + i] = back; PH[PH_RADOLR + i] = outgoing; PH[PH_RADT + i] = escape;
    if (CLEAR_SKY) {
      var upVapor = VAPOR_FRAC * surfaceEmission; var upGas = GAS_FRAC * surfaceEmission; var throughVapor = VAPOR_FRAC; var throughGas = GAS_FRAC;
      for (var k = K - 1; k >= 0; k--) {
        let t = temperature[k]; let ev = clearE[k]; let eg = LV[L_GASE + k];
        upVapor = upVapor * (1.0 - ev) + VAPOR_FRAC * ev * STEFAN * t * t * t * t;
        upGas = upGas * (1.0 - eg) + GAS_FRAC * eg * STEFAN * t * t * t * t;
        throughVapor *= 1.0 - ev; throughGas *= 1.0 - eg;
      }
      PH[PH_RADCLROLR + i] = upVapor + upGas + WINDOW * surfaceEmission;
      PH[PH_RADTC + i] = throughVapor + throughGas + WINDOW;
    }
`;
const HELD_REST = `  let held = PH[PH_RADMU + i]; let sunScale = select(0.0, mu * sunDistance() / held, held > 0.0); let lift = surfaceEmission - PH[PH_RADEMIT + i];
  let absorbed = sunScale * PH[PH_RADABS + i]; let back = PH[PH_RADBACK + i]; let outgoing = PH[PH_RADOLR + i] + PH[PH_RADT + i] * lift;
`;
const HELD_THETA = `  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
    let heat = sunScale * PH[PH_RADSW + idx] + PH[PH_LWH + idx] + PH[PH_RADDF + idx] * lift + select(0.0, sensible, k == K - 1);
    IN[S_TH + idx] += dt * heat / (CP * mass) / D[D_EXM + idx];
  }
`;
const HAND_OFF = (held) => `  if (MLM_SUBGRID && stashed(0, i) > 0.0 && PH[PH_MLMK + i] > 0.5) {
    let own = i32(PH[PH_MLMK + i]) * C + i; let under = own + C; let moved = select(1.0 - PH[PH_MLMM + i], 1.0, PH[PH_DECK + i] > 0.0);
${held ? `    let sw = moved * PH[PH_RADSW + own]; PH[PH_RADSW + own] -= sw; PH[PH_RADSW + under] += sw;
    let lw = moved * PH[PH_LWH + own]; PH[PH_LWH + own] -= lw; PH[PH_LWH + under] += lw;
    let lifted = moved * PH[PH_RADDF + own]; PH[PH_RADDF + own] -= lifted; PH[PH_RADDF + under] += lifted;
` : `    let flux = moved * OUT[LWS_FLUX + own]; OUT[LWS_FLUX + own] -= flux; OUT[LWS_FLUX + under] += flux;
    if (MOIST_BL) { let lw = moved * PH[PH_LWH + own]; PH[PH_LWH + own] -= lw; PH[PH_LWH + under] += lw; }
`}  }
`;
const HELD_TOA = `  let atmosphereSolar = sunScale * PH[PH_RADATM + i]; let absorbedSolar = sunScale * PH[PH_RADTOA + i]; let reflectedSolar = sunScale * PH[PH_RADREFL + i];
`;
const HELD_CLEAR = `  if (CLEAR_SKY) { PH[PH_ABSCLRSUM + i] += sunScale * PH[PH_RADCLRSW + i]; PH[PH_OLRCLRSUM + i] += PH[PH_RADCLROLR + i] + PH[PH_RADTC + i] * lift; }
`;
const DEEP_STORE_WGSL = `fn deepTrees(i: i32, veg: f32) -> f32 { return select(0.0, min(1.0, PH[PH_CANOPY + i] / veg), veg > 0.0); }
fn deepFactor(i: i32) -> f32 { return min(1.0, PH[PH_DEEP + i] / (WETT * DEEPCAP)); }
fn deepDrawing(i: i32, roots: f32, veg: f32) -> f32 { let trees = deepTrees(i, veg); return (1.0 - trees) * roots + trees * max(roots, deepFactor(i)); }
fn deepShare(i: i32, roots: f32, veg: f32, bareShare: f32, snow: f32) -> f32 {
  let trees = deepTrees(i, veg); let deep = deepFactor(i);
  return select(0.0, (1.0 - bareShare) * trees * deep / max(1e-12, (1.0 - trees) * roots + trees * deep), deep > roots && trees > 0.0 && snow <= ${TRACE_SNOW});
}
fn deepSpill(i: i32, shed: f32) -> f32 {
  let taken = select(min(shed, max(0.0, DEEPCAP - PH[PH_DEEP + i])), 0.0, PH[PH_LAND + i] > 1.5);
  PH[PH_DEEP + i] += taken;
  return shed - taken;
}
`;
const DEEP_DRAW = `      let fromDeep = min(PH[PH_DEEP + i], drawn * deepShare(i, min(1.0, soil0 / (WETT * bucket)), veg0, bareShare, snow0));
      PH[PH_DEEP + i] -= fromDeep; left -= fromDeep;
`;
const DEEP_RAIN = [
  ['          PH[PH_RUNOFF + i] += shed; soil += infiltration - shed;\n', '          PH[PH_RUNOFF + i] += deepSpill(i, shed); soil += infiltration - shed;\n'],
  ['      if (soil > cap) { PH[PH_RUNOFF + i] += soil - cap; soil = cap; }\n      PH[PH_SOIL + i] = soil;\n', '      if (soil > cap) { PH[PH_RUNOFF + i] += deepSpill(i, soil - cap); soil = cap; }\n      PH[PH_SOIL + i] = soil;\n'],
];

export function deepStoreRain(body) {
  return DEEP_STORE_WGSL + DEEP_RAIN.reduce((text, [from, to]) => {
    const at = text.indexOf(from);
    if (at < 0 || text.indexOf(from, at + 1) >= 0) throw new Error('the deep store\'s recharge anchor is not in the adjustRain kernel exactly once');
    return text.slice(0, at) + to + text.slice(at + from.length);
  }, body);
}
export const physicsKernel = (seaSkin = false, aerosol = false, deep = false, leadWater = false, twoTile = false, iceCellAlb = false, overcastIceGate = false) => `${aerosol ? aerosolLight(MIXED_LAYER_WGSL, false) : MIXED_LAYER_WGSL}${EXCHANGE_WGSL}${twoTile ? EXCHANGE_TWO_TILE_WGSL : ''}${seaSkin ? SKIN_WGSL : ''}${deep ? DEEP_STORE_WGSL : ''}${longwaveStash(twoTile)}fn cumulusCloud(k: i32, i: i32) -> vec2<f32> {
  if (!CU_CLOUD || k < CU_K0) { return vec2<f32>(0.0, 0.0); }
  let slot = (k - CU_K0) * C + i;
  return vec2<f32>(PH[PH_CUCOVER + slot], PH[PH_CUCOVER + slot] * PH[PH_CUWATER + slot]);
}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let pi = IN[S_PI + i]; let skin = IN[S_TS + i]; let ice = IN[S_ICE + i]; let bottom = (K - 1) * C + i;
  let wind = cellWind(i, K - 1);
  let ws = length(wind);
  D[D_WIND + i] = ws;
  let sun = vec3<f32>(P[2], P[3], P[4]);
  let mu = max(0.0, MF[F_XC + 3 * i] * sun.x + MF[F_XC + 3 * i + 1] * sun.y + MF[F_XC + 3 * i + 2] * sun.z);
  let beam = S0 * sunDistance() * mu;
  let onLand = PH[PH_LAND + i] > 0.5; let onIceSheet = PH[PH_LAND + i] > 1.5; let continental = onLand && !onIceSheet;
  let soil0 = PH[PH_SOIL + i]; let snow0 = PH[PH_SNOW + i]; let veg0 = PH[PH_VEG + i]; let surf0 = PH[PH_SURF + i];
  let bucket = select(BUCKET, ROOTCAP, VEGETATED);
  let dryAlbedo = select(ALB_BARE, ALB_MINERAL - (ALB_MINERAL - ALB_HUMUS) * (1.0 - exp(-HUMUS_SCALE * max(0.0, PH[PH_SOILC + i]))), HUMIC);
  let soilAlbedo = select(dryAlbedo, dryAlbedo - (dryAlbedo - ALB_WETSOIL * (dryAlbedo / ALB_BARE)) * clamp((select(soil0 / ROOTCAP, surf0 / SURFCAP, DARK_SURFACE) - DARK_FROM) / DARK_SPAN, 0.0, 1.0), DARKENING);
  let trees0 = PH[PH_CANOPY + i];
  let coverAlbedo = select(ALB_VEG, select(ALB_GRASS, ALB_GRASS + (ALB_FORESTV - ALB_GRASS) * min(1.0, trees0 / veg0), veg0 > 0.0), GRASSY);
  let bareAlbedo = select(ALB_LAND, soilAlbedo + (coverAlbedo - soilAlbedo) * veg0, VEGETATED);
  let ownSnow = select(ALB_SNOW, PH[PH_SNOWALB + i], AGEING) - select(0.0, GRASS_SNOW * max(0.0, veg0 - trees0), GRASSY);
  let coveredSnow = select(ownSnow, ownSnow + (ALB_FOREST - ownSnow) * min(1.0, PH[PH_CANOPY + i] / CLOSED_CANOPY), MASKED);
  let landAlbedo = select(bareAlbedo + min(1.0, snow0 / FULLSNOW) * (coveredSnow - bareAlbedo), select(ALB_ICESHEET, ALB_BAREICE + min(1.0, snow0 / FULLSNOW) * (ALB_ICESHEET - ALB_BAREICE), ICE_BALANCE), onIceSheet);
  let conc0 = PH[PH_CONC + i];
  let cover = select(0.0, select(conc0, 1.0, conc0 <= 0.0), ice > 0.0);
  let waterDir = openWaterAlbedo(mu);
  let iceDif = ${iceCellAlb ? 'iceCellAlbedo(i, ice, ALB_DIF_WATER, snow0, skin, PH[PH_SNOWALB + i])' : 'surfaceAlbedo(ice, ALB_DIF_WATER, snow0, skin, PH[PH_SNOWALB + i])'}; let iceDir = ${iceCellAlb ? 'iceCellAlbedo(i, ice, waterDir, snow0, skin, PH[PH_SNOWALB + i])' : 'surfaceAlbedo(ice, waterDir, snow0, skin, PH[PH_SNOWALB + i])'};
  let adif = select(cover * iceDif + (1.0 - cover) * ALB_DIF_WATER, landAlbedo, onLand);
  let adir = select(cover * iceDir + (1.0 - cover) * waterDir, landAlbedo, onLand);
${twoTile ? `  let leadT = ${leadWater ? 'select(FREEZING, FREEZING + PH[PH_WHEAT + i] / PH[PH_CAP + i], PH[PH_WET + i] > 0.5)' : 'FREEZING'};
  let partialIce = !onLand && ice > 0.0 && cover < 1.0;
` : ''}  let ts = ${seaSkin ? 'skinAdded(i, onLand, ice, ' : ''}select(skin, cover * skin + (1.0 - cover) * ${twoTile ? 'leadT' : leadWater ? 'select(FREEZING, FREEZING + PH[PH_WHEAT + i] / PH[PH_CAP + i], PH[PH_WET + i] > 0.5)' : 'FREEZING'}, !onLand && ice > 0.0 && cover < 1.0)${seaSkin ? ')' : ''};
  let warmth = clamp((ts - GROWCOLD) / (GROWWARM - GROWCOLD), 0.0, 1.0);
  let roots = min(1.0, soil0 / (WETT * bucket));
${deep ? '  let drawing = deepDrawing(i, roots, veg0);\n' : ''}  let bareWet = (1.0 - veg0) * min(1.0, surf0 / SURFCAP);
${twoTile ? `  var iceAero = 0.0; var leadAero = 0.0;
  if (ROUGH) {
    let depthAbove = PH[PH_DEPTH + i] - (D[D_GEO + bottom] + LV[L_GABS + K - 1]) / GRAV;
    if (partialIce) {
      let ex2 = surfaceExchangeTwoTile(i, pi, skin, leadT, ws, cover, depthAbove);
      PH[PH_DRAG + i] = ex2.x; PH[PH_HEATX + i] = ex2.y; iceAero = ex2.z; leadAero = ex2.w;
    } else {
      let before = select(0.0, xWetness(PH[PH_HEATX + i] * xWind(i, ws), ${deep ? 'drawing' : 'roots'}, bareWet, veg0, snow0, warmth), onLand);
      let exchange = surfaceExchange(i, pi, ts, ws, select(0.0, cover, !onLand), snow0, veg0, trees0, onLand, onIceSheet, before, depthAbove);
      PH[PH_DRAG + i] = exchange.x; PH[PH_HEATX + i] = exchange.y; PH[PH_REFX + i] = exchange.z;
    }
  }` : `  if (ROUGH) {
    let before = select(0.0, xWetness(PH[PH_HEATX + i] * xWind(i, ws), ${deep ? 'drawing' : 'roots'}, bareWet, veg0, snow0, warmth), onLand);
    let exchange = surfaceExchange(i, pi, ts, ws, select(0.0, cover, !onLand), snow0, veg0, trees0, onLand, onIceSheet, before, PH[PH_DEPTH + i] - (D[D_GEO + bottom] + LV[L_GABS + K - 1]) / GRAV);
    PH[PH_DRAG + i] = exchange.x; PH[PH_HEATX + i] = exchange.y; PH[PH_REFX + i] = exchange.z;
  }`}
  let aero = PH[PH_HEATX + i] * xWind(i, ws);
  let canopyWet = veg0 * ${deep ? 'drawing' : 'roots'} / (1.0 + RSTOM * aero / max(0.05, warmth));
  let landWet = select(roots, bareWet + canopyWet, VEGETATED);
  let wetness = select(1.0, select(landWet, 1.0, snow0 > ${TRACE_SNOW}), onLand);
  let bareShare = select(0.0, bareWet / max(1e-12, bareWet + canopyWet), VEGETATED && snow0 <= ${TRACE_SNOW});
  var gases = vec3<f32>(0.0, 0.0, 0.0);
  let ozoneColumn = columnOzone(i, pi, LWS_OZONE);
  ${aerosol ? 'if (SOLAR_CLIRAD && mu > 0.0) { let solar = solarGases(i, pi, mu, LWS_OZONE, LWS_CLOUD, LWS_SHARE, LWS_SHIELD_NIR); gases = vec3<f32>(solar.x, OUT[LWS_CLOUD + (K - 1) * C + i], OUT[LWS_SHARE + (K - 1) * C + i]); }' : 'if (SOLAR_CLIRAD && mu > 0.0) { gases = solarGasTotals(i, pi, mu, LWS_OZONE); }'}
  let ozoneHeating = select(beam * OZONE_ABS, beam * gases.y, SOLAR_CLIRAD);
  let visibleTaken = ozoneHeating + beam * gases.x;
  let aerosol = select(SEA_AER, LAND_AER, onLand && !onIceSheet);
  let surfaceEmission = ${twoTile ? 'select(STEFAN * ts * ts * ts * ts, cover * STEFAN * skin * skin * skin * skin + (1.0 - cover) * STEFAN * leadT * leadT * leadT * leadT, partialIce)' : 'STEFAN * ts * ts * ts * ts'};
  var deck = 0.0; var fraction = 0.0; var mlmCover = 0.0; var mlmWater = 0.0; var mlmEntrainment = 0.0; var mlmTop = 0.0; var mlmLayer = 0.0; var mlmShare = 0.0; var deckHome = f32(STRATUS_K); var deckFrom = f32(K);
  let mixedDepth = PH[PH_DEPTH + i] - (D[D_GEO + bottom] + LV[L_GABS + K - 1]) / GRAV;
  let mixTop = PH[PH_MIXTOP + i] - (D[D_GEO + bottom] + LV[L_GABS + K - 1]) / GRAV;
  let inversionShare = stratiformShare(i, bottom, pi);
  PH[PH_STRAT + i] = select(0.0, inversionShare, !onLand && 1.0 - cover > 0.0);
  let stratiform = select(0.0, ${overcastIceGate ? 'PH[PH_STRAT + i]' : 'inversionShare'}, PDF_COVER && BOUND_WIDTH);
  if (STRATUS && MLM_DECK && !onLand && 1.0 - cover > 0.0 && mixedDepth > 0.0) {
    let airT = IN[S_TH + bottom] * D[D_EXM + bottom];
    let rho = pi * LV[L_SM + K - 1] / (RGAS * airT);
${twoTile ? `    let maxEx = pi * LV[L_DS + K - 1] / (GRAV * max(P[0], 1e-6));
    var sensible = 0.0; var evap = 0.0;
    if (partialIce) {
      let exI = min(rho * iceAero, maxEx); let exW = min(rho * leadAero, maxEx);
      let geo = select(0.0, CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom]), ROUGH);
      sensible = cover * exI * (CP * (skin - airT) - geo) + (1.0 - cover) * exW * (CP * (leadT - airT) - geo);
      evap = cover * max(0.0, exI * (qsat(skin, pi) - IN[S_Q + bottom])) + (1.0 - cover) * max(0.0, exW * (qsat(leadT, pi) * (1.0 - X_SEA_REDUCTION) - IN[S_Q + bottom]));
    } else {
      let exchange = min(rho * PH[PH_HEATX + i] * xWind(i, ws), maxEx);
      sensible = select(exchange * CP * (ts - airT), exchange * (CP * (ts - airT) - CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom])), ROUGH);
      evap = wetness * max(0.0, exchange * (qsat(ts, pi) * (1.0 - X_SEA_REDUCTION * (1.0 - cover)) - IN[S_Q + bottom]));
    }` : `    let exchange = min(rho * PH[PH_HEATX + i] * xWind(i, ws), pi * LV[L_DS + K - 1] / (GRAV * max(P[0], 1e-6)));
    let sensible = select(exchange * CP * (ts - airT), exchange * (CP * (ts - airT) - CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom])), ROUGH);
    let evap = wetness * max(0.0, exchange * (qsat(ts, pi) * (1.0 - X_SEA_REDUCTION * (1.0 - cover)) - IN[S_Q + bottom]));`}
    var deckSun = MlmSun(0.0, mu, adir, adif, 0.0, 0.0, 0.0, ${aerosol ? 'vec4<f32>(0.0, 0.0, 0.0, 0.0)' : 'vec3<f32>(0.0, 0.0, 0.0)'}, 0.0, 0.0, 0.0, continental);
    if (STRATUS_SOLAR && CLOUD_SW > 0.0) {
      var path = 0.0; var depth = 0.0; var unit = 0.0; var layer = 0.0; var shadeBlocks = vec3<f32>(0.0, 1.0, 0.0); var shadeLayered = vec2<f32>(0.0, 0.0);
      var shadeIn = vec4<f32>(0.0, 0.0, 0.0, 0.0); var shadeOut = vec4<f32>(1.0, 0.0, 0.0, 0.0); var shadeCov = vec2<f32>(0.0, 0.0);
      for (var k = 0; k < K; k++) {
        let mass = pi * LV[L_DS + k] / GRAV;
        var water = max(0.0, IN[S_QC + k * C + i]) * mass;
        var f = layerCover(k * C + i, k, bottom, pi, water, mixedDepth, stratiform, mixTop);
        let cu = cumulusCloud(k, i);
        if (!CU_SUBCOL && cu.y * mass > 0.0) { f = select(cu.x, max(f, cu.x), water > 0.0); water += cu.y * mass; }
        path += water;
        let optics = cloudOptics(IN[S_TH + k * C + i] * D[D_EXM + k * C + i], continental);
        depth += optics.x * water;
        if (k == STRATUS_K) { layer = water; unit = optics.x; }
        let resSeen = select(0.0, f * smallRate(water / VISIBLE_PATH), PDF_COVER && water > 0.0);
        let shadeSeen = select(plumeSeen(resSeen, cu, mass), resSeen, CU_SUBCOL);
        overlap(shadeSeen, k == K - 1, &shadeBlocks);
        if (COLUMNS) { let shadeAlpha = overlapAlpha(i, k); ${columnStep('shadeSeen', 'shadeAlpha', 'shadeLayered.y', 'optics.x * water', 'water', 'shadeIn', 'shadeOut', 'shadeCov')} }
        if (EXP_OVERLAP) { overlapLayer(shadeSeen, overlapAlpha(i, k), &shadeLayered); }
      }
      var shade = overlapCover(shadeBlocks, shadeLayered);
      if (!(shade > 0.0)) { shade = 1.0; }
      var lit = beam - ozoneHeating;
      if (SOLAR_CLIRAD) { lit -= beam * gases.z; }
      else if (VAPOR_ABS > 0.0 && mu > 0.0) {
        let magnification = 35.0 / sqrt(1224.0 * mu * mu + 1.0);
        var vapor = 0.0;
        for (var k = 0; k < K; k++) { vapor += max(0.0, IN[S_Q + k * C + i]) * pi * LV[L_DS + k] / GRAV * sqrt(LV[L_SM + k]) * 0.1 * magnification; }
        lit -= lit * (VAPOR_ABS * 2.9 * vapor / (pow(1.0 + 141.5 * vapor, 0.635) + 5.925 * vapor));
      }
${aerosol ? `      var deckLight = vec4<f32>(0.0, 0.0, 0.0, 0.0);
      ${macProfiles('SOLAR_CLIRAD && mu > 0.0')}
      if (SCATTER) {
        let seq = macStreams(i);
        ${macGasAbove('seq.fineN', 'LWS_SHIELD_NIR', 'SOLAR_CLIRAD && mu > 0.0')}
        let clear = macLight(beam, mu, visibleTaken, lit, pi, seq, SOLAR_CLIRAD && mu > 0.0, gasAbove);
        lit -= clear.taken; lit -= clear.takenN; deckLight = clear.light;
      }
` : `      var deckLight = vec3<f32>(0.0, 0.0, 0.0);
      if (SCATTER) { let clear = clearLight(beam, mu, visibleTaken, lit, pi, aerosol); lit -= clear.x; deckLight = clear.yzw; }
`}      let shadeMoments = columnMoments(shade, shadeIn, shadeOut);
      var sky: vec4<f32>;
      if (DECK_FIX || DECK_SOLAR_FIX) {
        sky = shortwave(select(depth, CLOUD_SCAT * path, GRAY_SW), cloudKeep(path), mu, adir, adif, deckLight);
      } else {
        if (COLUMNS && path > 0.0 && shadeMoments.x > 0.0) { sky = columnsShortwave(shadeMoments.x, shadeMoments.y, shadeMoments.z, mu, adir, adif, deckLight); }
        else { sky = shortwave(select(depth / shade, CLOUD_SCAT * path / shade, GRAY_SW), cloudKeep(path / shade), mu, adir, adif, deckLight); }
        if (PDF_COVER && shade < 1.0) { sky = shade * sky + (1.0 - shade) * shortwave(0.0, 1.0, mu, adir, adif, deckLight); }
      }
      let deckRate = select(0.0, lit * sky.w / path, path > 0.0);
      deckSun = MlmSun(lit, mu, adir, adif, path, layer, deckRate * layer, deckLight, depth, unit, deckRate, continental);
    }
    let mixed = mlmColumn(i, pi, mixedDepth, sensible, evap, P[0], deckSun);
    if (mixed.ok) {
      mlmCover = mixed.cover; mlmWater = mixed.water; mlmEntrainment = mixed.entrainment; mlmTop = mixed.top; mlmLayer = mixed.layer; mlmShare = mixed.share; deckHome = mixed.home; deckFrom = mixed.replaced;
      fraction = mixed.cover * (1.0 - cover);
      if (fraction > 0.0) { deck = min(STRATUS_MAX, mixed.water); }
    }
    if (deck <= 0.0) { fraction = 0.0; }
  }
  if (STRATUS && !MLM_DECK && !onLand && mixedDepth > 0.0 && IN[S_Q + bottom] > 0.0) {
    let upper = STABILITY_K * C + i; let lowerT = IN[S_TH + bottom] * D[D_EXM + bottom];
    let lcl = condensationLevel(lowerT, IN[S_Q + bottom], pi * LV[L_SM + K - 1]);
    let base = max(0.0, CP * (lowerT - lcl.x) / GRAV);
    let height = (D[D_GEO + upper] - D[D_GEO + bottom] + LV[L_GABS + STABILITY_K] - LV[L_GABS + K - 1]) / GRAV;
    let inversion = inversionStrength(IN[S_TH + upper] - IN[S_TH + bottom], lowerT, IN[S_TH + upper] * D[D_EXM + upper], height - base);
    let index = select(inversion, entrainmentIndex(inversion, IN[S_Q + bottom], IN[S_Q + upper]), ECTEI);
    fraction = clamp(0.19 + 0.08 * (index - 1.0), 0.0, 1.0) * clamp((ts - 278.15) / 5.0, 0.0, 1.0) * (1.0 - cover);
    if (fraction > 0.0) { deck = deckWater(lcl.x, lcl.y, mixedDepth - base); }
    if (deck <= 0.0) { fraction = 0.0; }
  }
  PH[PH_DECK + i] = deck; PH[PH_DECKF + i] = fraction;
  PH[PH_MLMCOVER + i] = mlmCover; PH[PH_MLMWATER + i] = mlmWater; PH[PH_MLMENT + i] = mlmEntrainment; PH[PH_MLMTOP + i] = mlmTop; PH[PH_MLMK + i] = mlmLayer; PH[PH_MLMM + i] = mlmShare; PH[PH_DECKK + i] = deckHome; PH[PH_DECKFROM + i] = deckFrom;
  stash(1, i, ws); stash(2, i, mu); stash(3, i, beam); stash(4, i, cover); stash(5, i, waterDir); stash(6, i, iceDif); stash(7, i, iceDir); stash(8, i, adif);
  stash(9, i, ts); stash(10, i, warmth); stash(11, i, wetness); stash(12, i, bareShare); stash(13, i, surfaceEmission);
  stash(22, i, landAlbedo); stash(23, i, stratiform); stash(24, i, ozoneColumn); stash(25, i, adir);${twoTile ? ' stash(26, i, iceAero); stash(27, i, leadAero);' : ''}
}`;
const TRACE_CHAIN_WGSL = `    if (LW_CHAIN && TRACE_CHAIN && chainF[k] > 0.0 && totalW < fUnion * TRACE_PATH) { chainF[k] *= max(totalW / (fUnion * TRACE_PATH), min(1.0, TRACE_FLOOR / chainF[k])); }
`;
export const radiationKernel = (held, layered = false, aerosol = false, trace = false, twoTile = false, iceCellAlb = false) => `${longwaveStash(twoTile)}fn cumulusCloud(k: i32, i: i32) -> vec2<f32> {
  if (!CU_CLOUD || k < CU_K0) { return vec2<f32>(0.0, 0.0); }
  let slot = (k - CU_K0) * C + i;
  return vec2<f32>(PH[PH_CUCOVER + slot], PH[PH_CUCOVER + slot] * PH[PH_CUWATER + slot]);
}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
${held ? HELD_GATE : ''}  let pi = IN[S_PI + i]; let skin = IN[S_TS + i]; let ice = IN[S_ICE + i]; let bottom = (K - 1) * C + i;
  let sun = vec3<f32>(P[2], P[3], P[4]);
  let onLand = PH[PH_LAND + i] > 0.5; let onIceSheet = PH[PH_LAND + i] > 1.5; let continental = onLand && !onIceSheet;
  let snow0 = PH[PH_SNOW + i];
${held ? '' : `  let mu = stashed(2, i); let beam = stashed(3, i); let adir = stashed(25, i);
`}  let cover = stashed(4, i); let adif = stashed(8, i); let ts = stashed(9, i); let surfaceEmission = stashed(13, i);
  let landAlbedo = stashed(22, i); let stratiform = stashed(23, i); let ozoneColumn = stashed(24, i);
  let aerosol = select(SEA_AER, LAND_AER, onLand && !onIceSheet);
  let tau0 = PH[PH_TAU + i]; let deck = PH[PH_DECK + i]; let fraction = PH[PH_DECKF + i]; let deckK = select(STRATUS_K, i32(PH[PH_DECKK + i]), DECK_TOP);
  let replaced = select(K, i32(PH[PH_DECKFROM + i]), DECK_ABOVE && deck > 0.0);
  let mixedDepth = PH[PH_DEPTH + i] - (D[D_GEO + bottom] + LV[L_GABS + K - 1]) / GRAV;
  let mixTop = PH[PH_MIXTOP + i] - (D[D_GEO + bottom] + LV[L_GABS + K - 1]) / GRAV;
  var vaporE: array<f32, K>; var mixedE: array<f32, K>; var cloudE: array<f32, K>; var clearE: array<f32, K>; var temperature: array<f32, K>; var netFlux: array<f32, K>; var chainF: array<f32, K>; var shieldLoss: array<f32, K>;
  var cloudPath = 0.0; var cloudDepth = 0.0; var deckUnit = 0.0; var blocks = vec3<f32>(0.0, 1.0, 0.0); var layered = vec2<f32>(0.0, 0.0);
  var cuFraction = 0.0; var cuPath = 0.0; var cuDepth = 0.0;
  var columnIn = vec4<f32>(0.0, 0.0, 0.0, 0.0); var columnOut = vec4<f32>(1.0, 0.0, 0.0, 0.0); var columnCov = vec2<f32>(0.0, 0.0);
  var aboveCover = 0.0; var aboveIn = vec4<f32>(0.0, 0.0, 0.0, 0.0); var aboveOut = vec4<f32>(1.0, 0.0, 0.0, 0.0); var abovePath = 0.0; var aboveSolar = 0.0;
${held ? (iceCellAlb ? HELD_OPEN.replace('surfaceAlbedo(ice, waterDir, snow0, skin, PH[PH_SNOWALB + i])', 'iceCellAlbedo(i, ice, waterDir, snow0, skin, PH[PH_SNOWALB + i])') : HELD_OPEN) : SOLAR_OPEN}  for (var k = 0; k < K; k++) {
    if (DECK_ABOVE && k == replaced) { aboveCover = layered.x; aboveIn = columnIn; aboveOut = columnOut; abovePath = cloudPath; aboveSolar = cloudDepth; }
    let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
    var eps = 1.0 - exp(-tau0 * LV[L_SHAPE + k]);
    if (COUPLED) { eps = 1.0 - exp(-VCOUP * max(0.0, IN[S_Q + idx]) * mass); }
    if (CLEAR_SKY) { clearE[k] = eps; }
    var water = max(0.0, IN[S_QC + idx]) * mass;
    var f = layerCover(idx, k, bottom, pi, water, mixedDepth, stratiform, mixTop);
    let cu = cumulusCloud(k, i);
    let cuW = cu.y * mass;
    if (!CU_SUBCOL && cuW > 0.0) { f = select(cu.x, max(f, cu.x), water > 0.0); water += cuW; }
    cloudPath += water;
    let optics = cloudOptics(IN[S_TH + idx] * D[D_EXM + idx], continental);
    cloudDepth += optics.x * water;
    if (k == deckK) { deckUnit = optics.x; }
    if (CU_SUBCOL && cuW > 0.0) {
      if (cu.x > cuFraction) { cuFraction = cu.x; }
      cuPath += cuW;
      cuDepth += select(optics.x, CLOUD_SCAT, GRAY_SW) * cuW;
    }
    let resSeen = select(0.0, f * smallRate(water / VISIBLE_PATH), PDF_COVER && water > 0.0);
    let seen = select(plumeSeen(resSeen, cu, mass), resSeen, CU_SUBCOL);
    overlap(seen, k == K - 1, &blocks);
    let alpha = overlapAlpha(i, k);
    if (COLUMNS) ${columnStep('seen', 'alpha', 'layered.y', 'optics.x * water', 'water', 'columnIn', 'columnOut', 'columnCov')}
    if (EXP_OVERLAP) { overlapLayer(seen, alpha, &layered); }
    if (LW_CORRELATED && LW_CHAIN) { OUT[LWS_ALPHA + idx] = alpha; }
    if (CU_SUBCOL && cuW > 0.0) {
      if (water > 0.0) {
        let fBoth = min(f, cu.x);
        cloudE[k] = fBoth * (1.0 - transmitted(optics.y * (water / f + cuW / cu.x))) + (f - fBoth) * (1.0 - transmitted(optics.y * water / f)) + (cu.x - fBoth) * (1.0 - transmitted(optics.y * cuW / cu.x));
      } else {
        cloudE[k] = cu.x * (1.0 - transmitted(optics.y * cuW / cu.x));
      }
    } else {
      cloudE[k] = select(0.0, f * (1.0 - transmitted(optics.y * water / f)), water > 0.0);
    }
    let totalW = water + select(0.0, cuW, CU_SUBCOL);
    let fUnion = select(f, select(select(cu.x, f, water > 0.0), max(f, cu.x), water > 0.0 && cuW > 0.0), CU_SUBCOL);
    if (STRATUS && k == deckK && deck > 0.0) { cloudE[k] = fraction * (1.0 - transmitted(optics.y * (select(totalW, 0.0, k >= replaced) + deck))) + (1.0 - fraction) * cloudE[k]; }
    else if (k >= replaced) { cloudE[k] *= 1.0 - fraction; }
    if (LW_CHAIN) { chainF[k] = select(0.0, fUnion * select(1.0, 1.0 - fraction, k >= replaced), totalW > 0.0 && !(STRATUS && k == deckK && deck > 0.0)); }
${trace ? TRACE_CHAIN_WGSL : ''}    let clear = 1.0 - cloudE[k];
    vaporE[k] = 1.0 - (1.0 - eps) * clear;
    mixedE[k] = 1.0 - (1.0 - LV[L_GASE + k]) * clear;
    temperature[k] = IN[S_TH + idx] * D[D_EXM + idx];
    let ozoneNow = select(0.0, OUT[LWS_CLOUD + idx], solarOn);
    netFlux[k] = select(ozoneHeating * LV[L_OZ + k], beam * (ozoneNow - ozonePrev), SOLAR_CLIRAD);
    ozonePrev = ozoneNow;
    if (SHIELD) { let spread = select(1.0, layered.x, PDF_COVER); shieldLoss[k] = select(0.0, spread * cloudDepth / (cloudDepth + 2.0 * mu * spread), cloudDepth > 0.0 && spread > 0.0); }
  }
  var incident = beam - ozoneHeating;
  var vaporHeating = 0.0; var path = 0.0;
  if (SOLAR_CLIRAD) {
    var taken = 0.0;
    for (var k = 0; k < K; k++) { let gasNow = select(0.0, OUT[LWS_SHARE + k * C + i], solarOn); netFlux[k] += beam * (gasNow - taken); taken = gasNow; }
    vaporHeating = beam * taken;
    incident -= vaporHeating;
  } else if (VAPOR_ABS > 0.0 && mu > 0.0) {
    let magnification = 35.0 / sqrt(1224.0 * mu * mu + 1.0);
    var taken = 0.0;
    for (var k = 0; k < K; k++) {
      path += max(0.0, IN[S_Q + k * C + i]) * pi * LV[L_DS + k] / GRAV * sqrt(LV[L_SM + k]) * 0.1 * magnification;
      let through = VAPOR_ABS * 2.9 * path / (pow(1.0 + 141.5 * path, 0.635) + 5.925 * path);
      netFlux[k] += incident * (through - taken);
      taken = through;
    }
    vaporHeating = incident * taken;
    incident -= vaporHeating;
  }
${aerosol ? `  var light = vec4<f32>(0.0, 0.0, 0.0, 0.0); var aerosolHeating = 0.0; var aerosolHeatingN = 0.0;
  ${macProfiles('solarOn')}
  let seq = macStreams(i);
  if (SCATTER || UPWARD) {
    ${macGasAbove('seq.fineN', 'LWS_SHIELD_NIR', 'solarOn')}
    let clear = macLight(beam, mu, visibleTaken, incident, pi, seq, solarOn, gasAbove);
    aerosolHeating = clear.taken; aerosolHeatingN = clear.takenN; light = clear.light;
    incident -= aerosolHeating; incident -= aerosolHeatingN;
    if (aerosolHeating > 0.0) { for (var k = 0; k < K; k++) { netFlux[k] += aerosolHeating * (seq.fineV * macF[k] + (1.0 - seq.fineV) * macG[k]); } }
    if (aerosolHeatingN > 0.0) { for (var k = 0; k < K; k++) { netFlux[k] += aerosolHeatingN * (seq.fineN * macF[k] + (1.0 - seq.fineN) * macG[k]); } }
  }
` : `  var light = vec3<f32>(0.0, 0.0, 0.0); var aerosolHeating = 0.0;
  if (SCATTER || UPWARD) {
    let clear = clearLight(beam, mu, visibleTaken, incident, pi, aerosol);
    aerosolHeating = clear.x; light = clear.yzw;
    incident -= aerosolHeating;
    if (aerosolHeating > 0.0) { for (var k = 0; k < K; k++) { netFlux[k] += aerosolHeating * LV[L_AER + k]; } }
  }
`}  var columnCover = overlapCover(blocks, layered);
  if (!(columnCover > 0.0)) { columnCover = 1.0; }
  let moments = columnMoments(columnCover, columnIn, columnOut);
  let columns = COLUMNS && cloudPath > 0.0 && moments.x > 0.0;
  let resolved = select(0.0, columnCover, columns);
  var overPath = cloudPath; var overSolar = cloudDepth; var overCover = resolved; var overMoments = moments;
  if (DECK_ABOVE && replaced < K) {
    var seenAbove = aboveCover;
    if (!(seenAbove > 0.0)) { seenAbove = 1.0; }
    overPath = abovePath; overSolar = aboveSolar; overMoments = columnMoments(seenAbove, aboveIn, aboveOut);
    overCover = select(0.0, seenAbove, COLUMNS && abovePath > 0.0 && overMoments.x > 0.0);
  }
  var shieldOn = false; var shieldTop = K; var shieldGap = vec4<f32>(0.0, 0.0, 0.0, 0.0); var shieldScale = 1.0;
  if (SHIELD && solarOn && cloudPath > 0.0 && incident > 0.0) {
    let full = shieldLoss[K - 1];
    var weighted = 0.0; var nirBefore = 0.0; var lossBefore = 0.0;
    for (var k = 0; k < K; k++) {
      let nirNow = OUT[LWS_SHIELD_NIR + k * C + i];
      weighted += (nirNow - nirBefore) * 0.5 * (lossBefore + shieldLoss[k]);
      nirBefore = nirNow; lossBefore = shieldLoss[k];
    }
    var top = K;
    if (full > 0.0 && weighted > 0.0) {
      var below = 0.0; var found = false;
      for (var j = 0; j < K; j++) {
        let k = K - 1 - j;
        below += OUT[LWS_SHIELD_NIR + k * C + i] - select(0.0, OUT[LWS_SHIELD_NIR + max(k - 1, 0) * C + i], k > 0);
        if (!found && full * below >= weighted) { top = k; found = true; }
      }
    }
    if (top < K) {
      let sums = nirShielded(i, pi, solar.y, top, LWS_SHIELD);
      let restLight = (1.0 - light.x) * incident; let entering = restLight + beam * sums.x;
      let lostDirect = beam * (sums.x + sums.y) / entering; let lostDiffuse = beam * (sums.z + sums.w) / entering;
      if (restLight > 0.0 && lostDirect < 0.95 && lostDiffuse < 0.95) {
        shieldOn = true; shieldTop = top; shieldScale = entering / restLight;
        shieldGap = beam * vec4<f32>(sums.x, sums.z, sums.y, sums.w) / entering;
      }
    }
  }
  let cuActive = CU_SUBCOL && cuFraction > 0.0 && cuPath > 0.0;
  let cuFrac = select(0.0, cuFraction, cuActive);
${layered ? `  let layeredOn = solarOn && cloudPath > 0.0 && incident > 0.0;
  PH[PH_LYR + i] = select(0.0, 1.0, layeredOn);
  if (layeredOn) {
    PH[PH_LYR + C + i] = mu; PH[PH_LYR + 2 * C + i] = beam; PH[PH_LYR + 3 * C + i] = adir; PH[PH_LYR + 4 * C + i] = adif;
    PH[PH_LYR + 5 * C + i] = columnCover; PH[PH_LYR + 6 * C + i] = select(0.0, moments.z, columns); PH[PH_LYR + 7 * C + i] = 1.0 - (1.0 - fraction) * (1.0 - cuFrac); PH[PH_LYR + 8 * C + i] = aerosol;
  }
` : ''}  var shieldEsc = vec3<f32>(0.0, 0.0, 0.0); var shieldSplit = vec4<f32>(0.0, 0.0, 0.0, 0.0);
  var sw: vec4<f32>;
  ${layered ? 'if (layeredOn) { sw = shortwave(0.0, 1.0, mu, adir, adif, light); } else ' : ''}if (shieldOn) {
    var shielded: Shielded;
    if (columns) { shielded = shieldedColumns(moments.x, moments.y, moments.z, mu, adir, adif, light, shieldGap, shieldScale); }
    else { shielded = shieldedColumns(select(cloudDepth / columnCover, CLOUD_SCAT * cloudPath / columnCover, GRAY_SW), cloudPath / columnCover, 0.0, mu, adir, adif, light, shieldGap, shieldScale); }
    sw = shielded.sw; shieldEsc = shielded.esc; shieldSplit = shielded.split;
  } else if (columns) { sw = columnsShortwave(moments.x, moments.y, moments.z, mu, adir, adif, light); }
  else { sw = shortwave(select(cloudDepth / columnCover, CLOUD_SCAT * cloudPath / columnCover, GRAY_SW), cloudKeep(cloudPath / columnCover), mu, adir, adif, light); }
  if (PDF_COVER && columnCover < 1.0${layered ? ' && !layeredOn' : ''}) { sw = columnCover * sw + (1.0 - columnCover) * shortwave(0.0, 1.0, mu, adir, adif, light); }
  var clearShare = select(0.0, incident * sw.w / cloudPath, cloudPath > 0.0);
  var cuShare = 0.0;
  if (cuActive) {
    let cuInPath = cuPath / cuFrac; let cuInDepth = cuDepth / cuFrac; let cuAbsPath = 0.3 * (1.0 - exp(-cuInPath / 0.3));
    var cuSw: vec4<f32>;
    if (COLUMNS) { cuSw = deckedShortwave(resolved, vec3<f32>(moments.x, min(0.35 - cuAbsPath, moments.y), moments.z), cuInDepth, cuAbsPath, mu, adir, adif, light); }
    else { cuSw = shortwave(select(cloudDepth + cuInDepth, CLOUD_SCAT * (cloudPath + cuInPath), GRAY_SW), cloudKeep(min(0.35, cloudPath + cuAbsPath)), mu, adir, adif, light); }
    cuShare = cuFrac * incident * cuSw.w / (cloudPath + cuInPath);
    clearShare *= 1.0 - cuFrac;
    sw = cuFrac * cuSw + (1.0 - cuFrac) * sw;
  }
  var deckShare = 0.0;
  if (deck > 0.0) {
    var decked: vec4<f32>;
    if (COLUMNS) { decked = deckedShortwave(overCover, overMoments, select(deckUnit * deck, CLOUD_SCAT * deck, GRAY_SW), deck, mu, adir, adif, light); }
    else { decked = shortwave(select(overSolar + deckUnit * deck, CLOUD_SCAT * (overPath + deck), GRAY_SW), cloudKeep(overPath + deck), mu, adir, adif, light); }
    deckShare = fraction * incident * decked.w / (overPath + deck);
    clearShare *= 1.0 - fraction;
    cuShare *= 1.0 - fraction;
    sw = fraction * decked + (1.0 - fraction) * sw;
  }
  var cloudHeating = 0.0;
  if (CLOUD_SW > 0.0 && incident > 0.0 && sw.w > 0.0) {
    for (var k = 0; k < K; k++) {
      let mass = pi * LV[L_DS + k] / GRAV;
      let resW = max(0.0, IN[S_QC + k * C + i]) * mass;
      let cuW = cumulusCloud(k, i).y * mass;
      let water = resW + select(cuW, 0.0, CU_SUBCOL);
      let cuAdd = select(0.0, cuShare * (resW + cuW / max(cuFrac, 1e-12)), cuShare > 0.0);
      let share = clearShare * water + cuAdd + deckShare * (select(water, 0.0, k >= replaced) + select(0.0, deck, k == deckK));
      netFlux[k] += share;
      cloudHeating += share;
    }
  }
  var upwardHeating = 0.0; var upwardAerosol = 0.0; var restLoss = 0.0; var visibleLoss = 0.0; var aerosolLoss = 0.0; var ozoneLoss = 0.0;${aerosol ? ' var upwardAerosolN = 0.0; var aerosolLossN = 0.0;' : ''}
  if (UPWARD && mu > 0.0) {
${aerosol ? `    aerosolLoss = select(0.0, 1.0 - exp(-(1.0 - seq.omegaV) * seq.tauV * DIFFUSE_PATH), seq.tauV > 0.0);
    aerosolLossN = select(0.0, 1.0 - exp(-(1.0 - seq.omegaN) * seq.tauN * DIFFUSE_PATH), seq.tauN > 0.0);
` : `    aerosolLoss = select(0.0, 1.0 - exp(-AER_ABS * aerosol * DIFFUSE_PATH), aerosol > 0.0);
`}    if (SOLAR_CLIRAD) { ozoneLoss = relaxedFraction(VIS_O3 * ozoneColumn * DIFFUSE_PATH); }
    visibleLoss = select(aerosolLoss, 1.0 - (1.0 - aerosolLoss) * (1.0 - ozoneLoss), ozoneLoss > 0.0);
    let sunlit = beam - ozoneHeating;
    let restAfter = sunlit - max(0.0, VIS_FRAC * beam - visibleTaken) - vaporHeating;
    var esc: vec3<f32>;
    ${layered ? 'if (layeredOn) { esc = escapes(0.0, 1.0, mu, adir, adif, light); } else ' : ''}if (shieldOn) { esc = shieldEsc; }
    else if (columns) { esc = columnsEscapes(moments.x, moments.y, moments.z, mu, adir, adif, light); }
    else { esc = escapes(select(cloudDepth / columnCover, CLOUD_SCAT * cloudPath / columnCover, GRAY_SW), cloudKeep(cloudPath / columnCover), mu, adir, adif, light); }
    if (PDF_COVER && columnCover < 1.0${layered ? ' && !layeredOn' : ''}) { esc = columnCover * esc + (1.0 - columnCover) * escapes(0.0, 1.0, mu, adir, adif, light); }
    if (cuActive) {
      let cuInPath = cuPath / cuFrac; let cuInDepth = cuDepth / cuFrac; let cuAbsPath = 0.3 * (1.0 - exp(-cuInPath / 0.3));
      var cuEsc: vec3<f32>;
      if (COLUMNS) { cuEsc = deckedEscapes(resolved, vec3<f32>(moments.x, min(0.35 - cuAbsPath, moments.y), moments.z), cuInDepth, cuAbsPath, mu, adir, adif, light); }
      else { cuEsc = escapes(select(cloudDepth + cuInDepth, CLOUD_SCAT * (cloudPath + cuInPath), GRAY_SW), cloudKeep(min(0.35, cloudPath + cuAbsPath)), mu, adir, adif, light); }
      esc = cuFrac * cuEsc + (1.0 - cuFrac) * esc;
    }
    if (deck > 0.0) {
      var deckedEsc: vec3<f32>;
      if (COLUMNS) { deckedEsc = deckedEscapes(overCover, overMoments, select(deckUnit * deck, CLOUD_SCAT * deck, GRAY_SW), deck, mu, adir, adif, light); }
      else { deckedEsc = escapes(select(overSolar + deckUnit * deck, CLOUD_SCAT * (overPath + deck), GRAY_SW), cloudKeep(overPath + deck), mu, adir, adif, light); }
      esc = fraction * deckedEsc + (1.0 - fraction) * esc;
    }
    if (SOLAR_CLIRAD && restAfter > 0.0) {
      restLoss = beam * nearInfraredUpward(i, pi, solar.yzw, LWS_FLUX) / restAfter;
      let scale = select(1.0, 1.0 / restLoss, restLoss > 1.0);
      restLoss = min(restLoss, 1.0);
      let rest = incident * esc.y;
      for (var k = 0; k < K; k++) { netFlux[k] += rest * scale * beam * OUT[LWS_FLUX + k * C + i] / restAfter; }
      upwardHeating = rest * restLoss;
    } else if (VAPOR_ABS > 0.0 && restAfter > 0.0) {
      let start = 2.9 * path / (pow(1.0 + 141.5 * path, 0.635) + 5.925 * path);
      var up = path;
      for (var k = 0; k < K; k++) { up += max(0.0, IN[S_Q + k * C + i]) * pi * LV[L_DS + k] / GRAV * sqrt(LV[L_SM + k]) * 0.1 * DIFFUSE_PATH; }
      restLoss = sunlit * VAPOR_ABS * (2.9 * up / (pow(1.0 + 141.5 * up, 0.635) + 5.925 * up) - start) / restAfter;
      let scale = select(1.0, 1.0 / restLoss, restLoss > 1.0);
      restLoss = min(restLoss, 1.0);
      let rest = incident * esc.y;
      var climbed = path; var before = start;
      for (var k = K - 1; k >= 0; k--) {
        climbed += max(0.0, IN[S_Q + k * C + i]) * pi * LV[L_DS + k] / GRAV * sqrt(LV[L_SM + k]) * 0.1 * DIFFUSE_PATH;
        let through = 2.9 * climbed / (pow(1.0 + 141.5 * climbed, 0.635) + 5.925 * climbed);
        netFlux[k] += rest * scale * sunlit * VAPOR_ABS * (through - before) / restAfter;
        before = through;
      }
      upwardHeating = rest * restLoss;
    }
${aerosol ? `    upwardAerosol = incident * esc.x * aerosolLoss;
    if (upwardAerosol > 0.0) { for (var k = 0; k < K; k++) { netFlux[k] += upwardAerosol * (seq.fineV * macF[k] + (1.0 - seq.fineV) * macG[k]); } }
    upwardHeating += upwardAerosol;
    upwardAerosolN = incident * esc.y * (1.0 - restLoss) * aerosolLossN;
    if (upwardAerosolN > 0.0) { for (var k = 0; k < K; k++) { netFlux[k] += upwardAerosolN * (seq.fineN * macF[k] + (1.0 - seq.fineN) * macG[k]); } }
    upwardHeating += upwardAerosolN;
` : `    upwardAerosol = incident * esc.x * aerosolLoss;
    if (upwardAerosol > 0.0) { for (var k = 0; k < K; k++) { netFlux[k] += upwardAerosol * LV[L_AER + k]; } }
    upwardHeating += upwardAerosol;
`}    if (ozoneLoss > 0.0) {
      let upwardOzone = incident * (esc.x * (1.0 - aerosolLoss) + esc.z) * ozoneLoss;
      for (var k = 0; k < K; k++) { netFlux[k] += upwardOzone * OUT[LWS_OZONE + k * C + i] / ozoneColumn; }
      upwardHeating += upwardOzone;
    }
  }
  var shieldHeating = 0.0;
  if (SHIELD && shieldOn) {
    let weight = (1.0 - fraction) * (1.0 - cuFrac) * columnCover;
    var nirBefore = 0.0;
    for (var k = 0; k < K; k++) {
      let nirNow = OUT[LWS_SHIELD_NIR + k * C + i]; let downward = nirNow - nirBefore; nirBefore = nirNow;
      let across = OUT[LWS_SHIELD + k * C + i]; let back = OUT[LWS_SHIELD + (K + k) * C + i]; let climb = OUT[LWS_FLUX + k * C + i];
      let change = select(beam * (shieldSplit.z * across + shieldSplit.w * climb), beam * (shieldSplit.x * downward - downward + shieldSplit.y * across + adir * shieldSplit.x * climb + adif * shieldSplit.y * back), k >= shieldTop);
      netFlux[k] += weight * change;
      shieldHeating += weight * change;
    }
  }
  let absorbed = incident * sw.x;
  var beforeBands: array<f32, K>;
  if (MOIST_BL${held ? ' || true' : ''}) { for (var k = 0; k < K; k++) { beforeBands[k] = netFlux[k]; } }
  if (LW_CORRELATED) {
    for (var k = 0; k < K; k++) { let idx = k * C + i; OUT[LWS_CLOUD + idx] = cloudE[k]; OUT[LWS_SHARE + idx] = chainF[k];${held ? '' : ' OUT[LWS_FLUX + idx] = netFlux[k];'} }
  } else {
    let v = band(VAPOR_FRAC, vaporE, temperature, netFlux, surfaceEmission);
    let g = band(GAS_FRAC, mixedE, temperature, v.flux, surfaceEmission);
    let w = band(WINDOW, cloudE, temperature, g.flux, surfaceEmission);
    netFlux = w.flux;
${held ? HELD_GRAY : `    stash(20, i, v.down + g.down + w.down); stash(21, i, v.up + g.up + w.up);
    for (var k = 0; k < K; k++) { OUT[LWS_FLUX + k * C + i] = netFlux[k]; }
    if (MOIST_BL) { for (var k = 0; k < K; k++) { PH[PH_LWH + k * C + i] = netFlux[k] - beforeBands[k]; } }
`}  }
${held ? heldStore(aerosol) : `  if (CLEAR_SKY) {
    let clearSw = shortwave(0.0, 1.0, mu, adir, adif, light);
    var clearUp = 0.0;
    if (UPWARD && mu > 0.0) { let clearEsc = escapes(0.0, 1.0, mu, adir, adif, light); clearUp = clearEsc.y * restLoss${aerosol ? ' + clearEsc.y * (1.0 - restLoss) * aerosolLossN' : ''} + clearEsc.x * aerosolLoss + select(0.0, (clearEsc.x * (1.0 - aerosolLoss) + clearEsc.z) * ozoneLoss, ozoneLoss > 0.0); }
    PH[PH_ABSCLRSUM + i] += incident * (clearSw.x + clearUp) + ozoneHeating + vaporHeating + aerosolHeating${aerosol ? ' + aerosolHeatingN' : ''};
    if (!LW_CORRELATED) {
      var upVapor = VAPOR_FRAC * surfaceEmission; var upGas = GAS_FRAC * surfaceEmission;
      for (var k = K - 1; k >= 0; k--) {
        let t = temperature[k]; let ev = clearE[k]; let eg = LV[L_GASE + k];
        upVapor = upVapor * (1.0 - ev) + VAPOR_FRAC * ev * STEFAN * t * t * t * t;
        upGas = upGas * (1.0 - eg) + GAS_FRAC * eg * STEFAN * t * t * t * t;
      }
      PH[PH_OLRCLRSUM + i] += upVapor + upGas + WINDOW * surfaceEmission;
    }
  }
  var atmosphereSolar = ozoneHeating + vaporHeating + aerosolHeating${aerosol ? ' + aerosolHeatingN' : ''} + cloudHeating + upwardHeating; var absorbedSolar = absorbed + ozoneHeating + vaporHeating + aerosolHeating${aerosol ? ' + aerosolHeatingN' : ''} + cloudHeating + upwardHeating; var reflectedSolar = incident - absorbed - cloudHeating - upwardHeating;
  if (SHIELD && shieldOn) { atmosphereSolar += shieldHeating; absorbedSolar += shieldHeating; reflectedSolar = beam - absorbedSolar; }
  stash(14, i, absorbed); stash(15, i, incident * sw.y); stash(16, i, incident * sw.z); stash(17, i, atmosphereSolar); stash(18, i, absorbedSolar); stash(19, i, reflectedSolar);
`}  stash(0, i, 1.0);
}`;
export const longwaveKernel = (held, ng = DEFAULT_LONGWAVE_TABLE.points.length, twoTile = false) => `${longwaveStash(twoTile)}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C || !LW_CORRELATED || !(stashed(0, i) > 0.0)) { return; }
  let pi = IN[S_PI + i]; let ts = stashed(9, i); let surfaceEmission = stashed(13, i);
  var back = 0.0; var outgoing = 0.0; var clearOutgoing = 0.0;${held ? ' var escape = 0.0; var clearEscape = 0.0;' : ''}
${longwaveSweeps(held, ng, {
    layer: 'let T = IN[S_TH + k * C + i] * D[D_EXM + k * C + i]; let row = longwavePaths(i, k, pi, T, OUT[LWS_OZONE + k * C + i]); let hot = STEFAN * T * T * T * T; let t = (T - 250.0) / 100.0;',
    chainF: (k) => `OUT[LWS_SHARE + ${k} * C + i]`, cloudE: 'OUT[LWS_CLOUD + k * C + i]', alpha: (k) => `OUT[LWS_ALPHA + ${k} * C + i]`,
    downEnd: held ? 'PH[PH_LWH + k * C + i] = PH[PH_RADSW + k * C + i] + heat;' : 'let b = OUT[LWS_FLUX + k * C + i]; if (MOIST_BL) { PH[PH_LWH + k * C + i] = b; } OUT[LWS_FLUX + k * C + i] = b + heat;',
    upEnd: held ? 'PH[PH_LWH + k * C + i] = PH[PH_LWH + k * C + i] + heat - PH[PH_RADSW + k * C + i];' : 'let n = OUT[LWS_FLUX + k * C + i] + heat; OUT[LWS_FLUX + k * C + i] = n; if (MOIST_BL) { PH[PH_LWH + k * C + i] = n - PH[PH_LWH + k * C + i]; }',
  })}
${held ? `  PH[PH_RADBACK + i] = back; PH[PH_RADOLR + i] = outgoing; PH[PH_RADT + i] = escape;
  if (CLEAR_SKY) { PH[PH_RADCLROLR + i] = clearOutgoing; PH[PH_RADTC + i] = clearEscape; }` : `  stash(20, i, back); stash(21, i, outgoing);
  if (CLEAR_SKY) { PH[PH_OLRCLRSUM + i] += clearOutgoing; }`}
}`;
const goalRelax = (time) => {
  const mids = MID_MONTH_DAY_OF_YEAR.map(wgslFloat);
  const next = (k) => (k === 11 ? wgslFloat(MID_MONTH_DAY_OF_YEAR[0] + CALENDAR_YEAR) : mids[k + 1]);
  return `    {
      let doy = P[1] * ${wgslFloat(CALENDAR_YEAR)} + ${wgslFloat(DAY_OF_YEAR_AT_ZERO)};
      var d = doy - ${wgslFloat(CALENDAR_YEAR)} * floor(doy / ${wgslFloat(CALENDAR_YEAR)});
      d = select(d, d + ${wgslFloat(CALENDAR_YEAR)}, d < ${mids[0]});
      var m0 = 0; var lo = ${mids[0]}; var hi = ${mids[1]};
${Array.from({ length: 11 }, (_, j) => `      if (d >= ${mids[j + 1]}) { m0 = ${j + 1}; lo = ${mids[j + 1]}; hi = ${next(j + 1)}; }`).join('\n')}
      let m1 = select(m0 + 1, 0, m0 == 11);
      let weight = (d - lo) / (hi - lo);
      let fill0 = PH[PH_GOALFILL + m0 * C + i]; let fill1 = PH[PH_GOALFILL + m1 * C + i];
      if (!onIceSheet && snow <= ${TRACE_SNOW} && fill0 >= 0.0 && fill1 >= 0.0) {
        let fill = fill0 * (1.0 - weight) + fill1 * weight;
        let rate = smallRate(dt / ${wgslFloat(time)});
        let rootChange = (fill * ROOTCAP - soil) * rate; let surfaceChange = (fill * SURFCAP - surf) * rate;
        soil += rootChange; surf += surfaceChange;
        PH[PH_GOALADD + i] += max(rootChange, 0.0) + max(surfaceChange, 0.0);
        PH[PH_GOALREM + i] += max(-rootChange, 0.0) + max(-surfaceChange, 0.0);
      }
    }
`;
};
const GOAL_COVER = `
        if (!onIceSheet) {
          let ownGoal = clamp((min(soil, cap) / cap - VEG_DRY) / (VEG_WET - VEG_DRY), 0.0, 1.0);
          let ownVeg = veg0 + (ownGoal - veg0) * (1.0 - exp(-dt * select(1.0, warmth, ownGoal > veg0) / select(VEG_DECLINE, VEG_GROW, ownGoal > veg0)));
          PH[PH_GOALVEG + i] += veg - ownVeg;
        }`;
const GOAL_TREES = `
        if (snow <= 0.0 && !onIceSheet && !(hold > 0.5 && hold < 3.5)) {
          let ownTrees = factor * veg;
          PH[PH_GOALTREE + i] += (trees - standing) - (ownTrees - standing) * smallRate(dt / select(TREE_DECLINE, TREE_GROW, ownTrees > standing));
        }`;

export const physicsSurfaceKernel = (held, seaSkin = false, soil = null, cover = false, deep = false, ice = {}) => {
  const twoTile = ice.surfaceExchange === 'roughness' && (ice.exchangeOptions?.seaIceTiles ?? EXCHANGE_DEFAULTS.seaIceTiles) === 'two';
  const leadWater = !!(ice.iceTransfer && ice.iceTransfer.turbulent && ice.iceTransfer.leadTemperature === 'water');
  return `${EXCHANGE_WGSL}${seaSkin ? SKIN_WGSL : ''}${deep ? DEEP_STORE_WGSL : ''}${longwaveStash(twoTile)}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
${HAND_OFF(held)}  let pi = IN[S_PI + i]; let skin = IN[S_TS + i]; let ice = IN[S_ICE + i]; let bottom = (K - 1) * C + i;
  let onLand = PH[PH_LAND + i] > 0.5; let onIceSheet = PH[PH_LAND + i] > 1.5;
  let soil0 = PH[PH_SOIL + i]; let snow0 = PH[PH_SNOW + i]; let veg0 = PH[PH_VEG + i]; let surf0 = PH[PH_SURF + i];
  let bucket = select(BUCKET, ROOTCAP, VEGETATED);
  let ws = stashed(1, i); let mu = stashed(2, i); let beam = stashed(3, i); let cover = stashed(4, i); let waterDir = stashed(5, i); let iceDif = stashed(6, i); let iceDir = stashed(7, i); let adif = stashed(8, i);
  let ts = stashed(9, i); let warmth = stashed(10, i); let wetness = stashed(11, i); let bareShare = stashed(12, i); let surfaceEmission = stashed(13, i);
${held ? HELD_REST : `  let absorbed = stashed(14, i); let swdn = stashed(15, i); let directDown = stashed(16, i); let atmosphereSolar = stashed(17, i); let absorbedSolar = stashed(18, i); let reflectedSolar = stashed(19, i);
  let back = stashed(20, i); let outgoing = stashed(21, i);
`}  let airT = IN[S_TH + bottom] * D[D_EXM + bottom];
  let rho = pi * LV[L_SM + K - 1] / (RGAS * airT);
${twoTile ? `  let leadT = ${leadWater ? 'select(FREEZING, FREEZING + PH[PH_WHEAT + i] / PH[PH_CAP + i], PH[PH_WET + i] > 0.5)' : 'FREEZING'};
  let partialIce = !onLand && ice > 0.0 && cover < 1.0;
  let maxEx = pi * LV[L_DS + K - 1] / (GRAV * max(P[0], 1e-6));
  var sensible = 0.0; var evap = 0.0; var tileSplit = -LEADX * (leadT - skin);
  if (partialIce) {
    let exI = min(rho * stashed(26, i), maxEx); let exW = min(rho * stashed(27, i), maxEx);
    let geo = select(0.0, CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom]), ROUGH);
    let shI = exI * (CP * (skin - airT) - geo); let shW = exW * (CP * (leadT - airT) - geo);
    let evI = max(0.0, exI * (qsat(skin, pi) - IN[S_Q + bottom]));
    let evW = max(0.0, exW * (qsat(leadT, pi) * (1.0 - X_SEA_REDUCTION) - IN[S_Q + bottom]));
    sensible = cover * shI + (1.0 - cover) * shW;
    evap = cover * evI + (1.0 - cover) * evW;
    let emitI = STEFAN * skin * skin * skin * skin; let emitW = STEFAN * leadT * leadT * leadT * leadT;
    tileSplit = -(emitW - emitI) - (shW - shI) - LHEAT * (evW - evI);
  } else {
    let exchange = min(rho * PH[PH_HEATX + i] * xWind(i, ws), maxEx);
    sensible = select(exchange * CP * (ts - airT), exchange * (CP * (ts - airT) - CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom])), ROUGH);
    evap = wetness * max(0.0, exchange * (qsat(ts, pi) * (1.0 - X_SEA_REDUCTION * select(1.0 - cover, 0.0, onLand)) - IN[S_Q + bottom]));
  }` : `  let exchange = min(rho * PH[PH_HEATX + i] * xWind(i, ws), pi * LV[L_DS + K - 1] / (GRAV * max(P[0], 1e-6)));
  let sensible = select(exchange * CP * (ts - airT), exchange * (CP * (ts - airT) - CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom])), ROUGH);
  let evap = wetness * max(0.0, exchange * (qsat(ts, pi) * (1.0 - X_SEA_REDUCTION * select(1.0 - cover, 0.0, onLand)) - IN[S_Q + bottom]));`}
  if (ROUGH) { PH[PH_BUOY + i] = GRAV / IN[S_TH + bottom] * (sensible / (rho * CP * D[D_EXM + bottom]) + 0.61 * IN[S_TH + bottom] * evap / rho); }
  let airQs = qsat(airT, pi); let airSlope = airQs * 4302.645 / ((airT - 29.65) * (airT - 29.65)); let conductance = PH[PH_REFX + i] * xWind(i, ws);
  let potential = (airSlope * (absorbed - surfaceEmission + back) + rho * CP * conductance * (airQs - IN[S_Q + bottom])) / (LHEAT * airSlope + CP * (1.0 + REF_RESIST * conductance));
  let net = absorbed - surfaceEmission + back - sensible - LHEAT * evap;
  let dt = P[0];
${held ? HELD_THETA : `  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
    let flux = OUT[LWS_FLUX + idx];
    IN[S_TH + idx] += dt * select(flux, flux + sensible, k == K - 1) / (CP * mass) / D[D_EXM + idx];
  }
`}  IN[S_Q + bottom] += dt * evap * GRAV / (pi * LV[L_DS + K - 1]);
${held ? '  let swdn = sunScale * PH[PH_RADSWDN + i];\n' : ''}  PH[PH_SWDN + i] = swdn;
${held ? '  let directDown = sunScale * PH[PH_RADDIR + i];\n' : ''}  let contrast = directDown * (iceDir - waterDir) + (swdn - directDown) * (iceDif - ALB_DIF_WATER);
${ice.iceLight ? '  let diffuse = select(0.0, 1.0 - directDown / swdn, swdn > 0.0);\n' : ''}${held ? HELD_TOA : ''}  PH[PH_SFLUX + i] = net; PH[PH_ABS + i] = absorbedSolar; PH[PH_ATMSW + i] = atmosphereSolar; PH[PH_OLR + i] = outgoing; PH[PH_SH + i] = sensible; PH[PH_EVAP + i] = evap; PH[PH_INS + i] = beam; PH[PH_REFL + i] = reflectedSolar; PH[PH_ADIF + i] = adif;
  PH[PH_ABSSUM + i] += absorbedSolar; PH[PH_ATMSUM + i] += atmosphereSolar; PH[PH_OLRSUM + i] += outgoing; PH[PH_INSSUM + i] += beam; PH[PH_REFLSUM + i] += reflectedSolar; PH[PH_LWSFCSUM + i] += back - surfaceEmission;
${held ? HELD_CLEAR : ''}  let ocean = PH[PH_OFLUX + i]; let capacity = PH[PH_CAP + i];
  var T = skin; var h = ice;
  if (onLand) {
    var soil = soil0; var snow = snow0; var surf = surf0;
    ${soil ? soilStep(soil) : 'T += dt * net / LANDC;'}
    var left = evap * dt;
    let fromSnow = min(snow, left);
    snow -= fromSnow; left -= fromSnow;
    T -= LFUS * fromSnow / ${soil ? SOIL_SKIN : 'LANDC'};
    if (VEGETATED) {
${deep ? '      let drawn = left;\n' : ''}      let fromSurface = min(surf, left * bareShare);
      surf -= fromSurface; left -= fromSurface;
${deep ? DEEP_DRAW : ''}      let seep = surf * (1.0 - exp(-dt / PERCT));
      surf -= seep; soil += seep;
    }
    soil = max(0.0, soil - left);
    if (snow > 0.0 && T > MELTING) {
      let energy = (T - MELTING) * ${soil ? SOIL_SKIN : 'LANDC'};
      let melt = min(snow, energy / LFUS);
      snow -= melt; soil += melt;
      T = MELTING + (energy - melt * LFUS) / ${soil ? SOIL_SKIN : 'LANDC'};
    }
    if (ICE_BALANCE && onIceSheet && snow <= 0.0 && T > MELTING) {
      let melt = (T - MELTING) * ${soil ? SOIL_SKIN : 'LANDC'} / LFUS;
      PH[PH_RUNOFF + i] += melt; PH[PH_ICELOSS + i] += melt;
      T = MELTING;
    }
${ice.soilGoal === 'observed' ? goalRelax(ice.soilGoalTime) : ''}    var cap = bucket;
    if (VEGETATED) {
      var veg = ${ice.snowHold ? 'veg0' : 'veg0 * exp(-dt / VEG_SNOW)'};
      if (snow <= 0.0) {
        let goal = ${cover ? 'PH[PH_COVERG + i]' : 'clamp((min(soil, cap) / cap - VEG_DRY) / (VEG_WET - VEG_DRY), 0.0, 1.0)'};
        veg = veg0 + (goal - veg0) * (1.0 - exp(-dt * select(1.0, warmth, goal > veg0) / select(VEG_DECLINE, VEG_GROW, goal > veg0)));${ice.soilGoal === 'observed' && cover ? GOAL_COVER : ''}
      }
      if (onIceSheet) { veg = 0.0; }
      PH[PH_VEG + i] = veg;
      if (snow <= 0.0 || onIceSheet) { PH[PH_SNOWFREEV + i] = veg; }
      let air = select(IN[S_TH + bottom] * D[D_EXM + bottom], airT, ROUGH);
      let keep = P[5]; let hold = P[7];
      let seasonLength = PH[PH_SEASONL + i] + (select(0.0, 1.0, air >= SEASON_K) - PH[PH_SEASONL + i]) * keep;
      let seasonWarmth = PH[PH_SEASONW + i] + (max(0.0, air - SEASON_K) - PH[PH_SEASONW + i]) * keep;
      PH[PH_SEASONL + i] = seasonLength; PH[PH_SEASONW + i] = seasonWarmth;
      let demand = PH[PH_DEMAND + i] + (86400.0 * potential - PH[PH_DEMAND + i]) * P[6];
      PH[PH_DEMAND + i] = demand;
      let standing = PH[PH_CANOPY + i];
      var trees = max(veg, standing + (veg - standing) * (1.0 - exp(-dt / CANOPY_MEM)));
      if (TREELINE) {
        let moist = select(1.0, clamp((PH[PH_RAINMEAN + i] / max(demand, 1e-3) - ARID_LO) / ARID_SPAN, 0.0, 1.0), GATED);
        let factor = clamp((SEASON_C + seasonWarmth / max(seasonLength, SEASON_SHORTEST) - TREE_LO) / TREE_SPAN, 0.0, 1.0) * moist;
        let goal = ${cover ? 'select(min(PH[PH_COVERT + i], veg), standing, snow > 0.0)' : 'select(factor * veg, min(standing, factor), snow > 0.0)'};
        trees = standing + (goal - standing) * smallRate(dt / select(TREE_DECLINE, TREE_GROW, goal > standing));${ice.soilGoal === 'observed' && cover ? GOAL_TREES : ''}
        if (hold > 0.5 && hold < 3.5) { trees = select(select(factor * veg, 0.0, hold < 2.5), HELD_SHARE * veg, hold < 1.5); }
      }
      PH[PH_CANOPY + i] = select(trees, 0.0, onIceSheet);
      if (HUMIC) {
        let fill = clamp(soil / ROOTCAP, 0.0, 1.0); let airC = air - MELTING;
        let input = LITTER_IN * (LITTER_TREE * min(1.0, trees) + LITTER_GRASS * max(0.0, veg - trees)) * min(1.0, soil / (WETT * ROOTCAP)) * select(0.0, 1.0 / (1.0 + exp(MIAMI_A - MIAMI_B * airC)), airC >= SEASON_C);
        let moistDecay = select(select(select(1.0 - 0.8 * (fill - DECAY_OPT), 0.2 + 0.8 * (fill - DECAY_WILT) / (DECAY_OPT - DECAY_WILT), fill <= DECAY_OPT), 0.2, fill <= DECAY_WILT), 0.2, air < MELTING);
        let decayFactor = select(0.0, exp(LT_E * (LT_REF - 1.0 / max(air - LT_T0, 1e-3))), air > LT_T0) * moistDecay;
        let decay = decayFactor * DECAY_RATE;
        let litterFactor = min(1.0, soil / (WETT * ROOTCAP)) * select(0.0, 1.0 / (1.0 + exp(MIAMI_A - MIAMI_B * airC)), airC >= SEASON_C);
        PH[PH_LITTERM + i] = select(PH[PH_LITTERM + i] + (litterFactor - PH[PH_LITTERM + i]) * keep, 0.0, onIceSheet);
        PH[PH_DECAYM + i] = select(PH[PH_DECAYM + i] + (decayFactor - PH[PH_DECAYM + i]) * keep, 0.0, onIceSheet);
        let x = CARBON_ACC * decay * dt; let carbon0 = PH[PH_SOILC + i];
        let heldCarbon = select(select(select(HELD_NEUTRAL_C, HELD_GREEN_C, hold < 3.5), 0.0, hold < 2.5), HELD_NEUTRAL_C, hold < 1.5);
        PH[PH_SOILC + i] = select(select(max(0.0, carbon0 + (input - decay * carbon0) * CARBON_ACC * dt * select(1.0 - x * (0.5 - x / 6.0), (1.0 - exp(-x)) / x, x > 1e-2)), heldCarbon, hold > 0.5), 0.0, onIceSheet);
      }
      cap = ROOTCAP;
    }
    if (soil > cap) { PH[PH_RUNOFF + i] += ${deep ? 'deepSpill(i, soil - cap)' : 'soil - cap'}; soil = cap; }
    PH[PH_SOIL + i] = soil; PH[PH_SNOW + i] = snow; PH[PH_SURF + i] = surf;
    PH[PH_SNOWALB + i] = select(ALB_FRESH, agedSnow(PH[PH_SNOWALB + i], T, dt, ALB_OLDSNOW), snow > 0.0);
  } else ${seaSurfaceWgsl(ice)}
${seaSkin ? '  if (!onLand) { skinStep(i, ice, h, net - absorbed, absorbed, sqrt(PH[PH_DRAG + i]) * xWind(i, ws), rho, T, capacity, dt); }\n' : ''}  IN[S_TS + i] = T; IN[S_ICE + i] = h;
}`;
};

// the back-substitutions count up: Apple M5's Metal compiler miscompiles a constant-bounds down-counting loop over private arrays under Tint's index clamps
function thomasSolve(upper, lower, rhs) {
  return `{
    var gain: array<f32, K>;
    var denominator = 1.0 + ${upper}[0] + ${lower}[0];
    var gainBelow = -${lower}[0] / denominator;
    var rhsBelow = ${rhs}[0] / denominator;
    gain[0] = gainBelow; ${rhs}[0] = rhsBelow;
    for (var j = 1; j < n; j++) {
      denominator = 1.0 + ${upper}[j] + ${lower}[j] + ${upper}[j] * gainBelow;
      gainBelow = -${lower}[j] / denominator;
      rhsBelow = (${rhs}[j] + ${upper}[j] * rhsBelow) / denominator;
      gain[j] = gainBelow; ${rhs}[j] = rhsBelow;
    }
    var next = rhsBelow;
    for (var m = 0; m < n - 1; m++) { let j = n - 2 - m; next = ${rhs}[j] - gain[j] * next; ${rhs}[j] = next; }
  }`;
}
const ADJUST_FUNCTIONS = `fn upperInterface(i: i32, k: i32) -> f32 {
  let idx = k * C + i;
  return (D[D_GEO + idx] + LV[L_GABS + k] + CP * D[D_THV + idx] * (D[D_EXM + idx] - D[D_EXL + idx - C])) / GRAV;
}
fn longCloudShare(i: i32, k: i32, pi: f32, iced: f32) -> f32 {
  let rampDown = select(1.0, max(0.0, 1.0 - PH[PH_CUMF + i] / 1e-3), PH[PH_CUMF + i] > 0.0 && pi * LV[L_SM + k] >= PH[PH_CUTOP + i]);
  if (!(rampDown > 0.0)) { return 0.0; }
  var share = 0.0;
  if (MOIST_BL) {
    if (!((D[D_GEO + k * C + i] + LV[L_GABS + k]) / GRAV < PH[PH_MIXTOP + i])) { share = PH[PH_STRAT + i]; }
    else if (PH[PH_REGIME + i] == 3.0) { share = 1.0; }
  }
  return rampDown * max(share, iced);
}
fn saturateColumn(i: i32, pi: f32) {
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let ex = D[D_EXM + idx];
    let temperature = IN[S_TH + idx] * ex;
    let pressure = pi * LV[L_SM + k];
    var change = 0.0;
    if (UNIFORM && (BL_UNIFORM || (BL_CLOUDLAYER && f32(k) <= PH[PH_CLOUDK + i]) || !(MOIST_BL && (D[D_GEO + idx] + LV[L_GABS + k]) / GRAV < PH[PH_MIXTOP + i]))) {
      let water = IN[S_QC + idx];
      let liquidT = temperature - LHEAT * water / CP;
      let saturated = cloudSat(liquidT, pressure);
      let a = 1.0 / (1.0 + LHEAT * saturated.y / CP);
      let b = uniformWidth(saturated, pressure, pi);
      let total = IN[S_Q + idx] + water;
      let Q = a * (total - saturated.x);
      var held = max(0.0, Q);
      if (b > 0.0) { held = select(select(0.0, (Q + b) * (Q + b) / (4.0 * b), Q > -b), Q, Q >= b); }
      if (NUCLEATION && !(water > CLEAR_AIR) && liquidT < ICE_T) {
        let reference = min(qsat(liquidT, pressure), (2.583 - liquidT / 207.8) * saturated.x);
        let width = b / (a * saturated.x) * reference;
        let lowest = max(reference, total - width);
        held = select(0.0, max(0.0, a * (total + width - lowest) / (2.0 * width) * (0.5 * (lowest + total + width) - saturated.x)), total + width > reference);
      }
      change = held - water;
    } else {
      let saturated = cloudSat(temperature, pressure);
      change = (IN[S_Q + idx] - saturated.x) / (1.0 + LHEAT * saturated.y / CP);
    }
    if (change < 0.0) { change = max(change, -IN[S_QC + idx]); }
    if (change == 0.0) { continue; }
    IN[S_Q + idx] -= change; IN[S_QC + idx] += change; IN[S_TH + idx] += LHEAT * change / (CP * ex);
  }
}
// Never runs (dt > 0): two more call sites keep Metal from inlining saturateColumn, which in these kernels is slower and rounds differently.
fn saturateOutOfLine(i: i32, pi: f32, dt: f32) { if (dt < 0.0) { saturateColumn(i, pi); saturateColumn(i, pi + 1.0); } }
fn clearCumulus(i: i32) {
  for (var k = CU_K0; k < K; k++) { PH[PH_CUCOVER + (k - CU_K0) * C + i] = 0.0; PH[PH_CUWATER + (k - CU_K0) * C + i] = 0.0; }
  PH[PH_CUMF + i] = 0.0; PH[PH_CUTOP + i] = 0.0;
}
fn plumeState(energy: f32, water: f32, height: f32, pressure: f32, guess: f32) -> vec2<f32> {
  if (PL_MIXED) { return frozenState(energy, water, height, pressure, guess).xy; }
  let dry = (energy - GRAV * height) / CP;
  if (!(water > qsat(dry, pressure))) { return vec2<f32>(dry, 0.0); }
  let t = saturatedTemperature(energy - GRAV * height + LHEAT * water, pressure, max(dry, guess));
  return vec2<f32>(t, max(0.0, water - qsat(t, pressure)));
}
fn mixedSat(T: f32, p: f32) -> vec3<f32> {
  let alpha = clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
  var es = esat(T);
  if (alpha < 1.0) { es = alpha * es + (1.0 - alpha) * 611.21 * exp(22.587 * (T - 273.16) / (T + 0.7)); }
  let dry = p - (1.0 - EPSILON) * es;
  let qs = select(1.0, EPSILON * es / dry, dry > 0.0);
  return vec3<f32>(qs, qs * (LHEAT + (1.0 - alpha) * LFUSION) / (RVAP * T * T), alpha);
}
// moist.module.js's frozenPlumeState: temperature, condensate and its ice
fn frozenState(energy: f32, water: f32, height: f32, pressure: f32, guess: f32) -> vec3<f32> {
  let dry = (energy - GRAV * height) / CP;
  if (!(water > mixedSat(dry, pressure).x)) { return vec3<f32>(dry, 0.0, 0.0); }
  let goal = energy - GRAV * height + LHEAT * water; let span = 1.0 / (LIQUID_T - ICE_T);
  var t = max(dry, guess);
  for (var n = 0; n < 4; n++) {
    let m = mixedSat(t, pressure); let held = water - m.x; let frozen = 1.0 - m.z;
    t -= (CP * t + LHEAT * m.x - LFUSION * frozen * held - goal) / (CP + (LHEAT + LFUSION * frozen) * m.y + select(0.0, LFUSION * span * held, m.z > 0.0 && m.z < 1.0));
  }
  let m = mixedSat(t, pressure); let l = max(0.0, water - m.x);
  return vec3<f32>(t, l, (1.0 - m.z) * l);
}
// Dawn compiles with Metal's relaxed math, which fuses and reassociates unguarded products and sums with their consumers; the max, min and fma here fix each value's rounding wherever it is inlined
fn layerP(pi: f32, k: i32) -> f32 { return max(pi * LV[L_SM + k], 0.0); }
fn layerDp(pi: f32, k: i32) -> f32 { return max(pi * LV[L_DS + k], 0.0); }
fn plumeT(i: i32, k: i32) -> f32 { let idx = k * C + i; return max(IN[S_TH + idx] * D[D_EXM + idx], 0.0); }
fn plumeZ(i: i32, k: i32) -> f32 { return min((D[D_GEO + k * C + i] + LV[L_GABS + k]) / GRAV, 3.4e38); }
fn plumeEnv(i: i32, k: i32) -> vec2<f32> {
  let idx = k * C + i; let cloud = max(0.0, IN[S_QC + idx]);
  return vec2<f32>(fma(-LHEAT, cloud, fma(CP, IN[S_TH + idx] * D[D_EXM + idx], D[D_GEO + idx] + LV[L_GABS + k])), max(0.0, IN[S_Q + idx]) + cloud);
}
fn plumeVirtual(T: f32, air: f32, cloud: f32) -> f32 { return max(T * max(fma(PARCEL_VIRT, air, 1.0) - CU_LOADING * cloud, -3.4e38), -3.4e38); }
fn layerTop(i: i32, k: i32) -> f32 {
  let idx = k * C + i;
  return max(fma(max(CP * D[D_THV + idx], -3.4e38), max(D[D_EXM + idx] - D[D_EXL + idx - C], -3.4e38), max(D[D_GEO + idx] + LV[L_GABS + k], -3.4e38)) / GRAV, -3.4e38);
}
fn layerDepth(i: i32, k: i32) -> f32 { return max(layerTop(i, k) - layerTop(i, k + 1), -3.4e38); }
fn stratocumulusTopped(i: i32, pi: f32) -> bool {
  let bottom = (K - 1) * C + i;
  if (!(IN[S_Q + bottom] > 0.0)) { return false; }
  let upper = STABILITY_K * C + i; let lowerT = IN[S_TH + bottom] * D[D_EXM + bottom];
  let lcl = condensationLevel(lowerT, IN[S_Q + bottom], pi * LV[L_SM + K - 1]);
  let base = max(0.0, CP * (lowerT - lcl.x) / GRAV);
  let height = (D[D_GEO + upper] - D[D_GEO + bottom] + LV[L_GABS + STABILITY_K] - LV[L_GABS + K - 1]) / GRAV;
  return inversionStrength(IN[S_TH + upper] - IN[S_TH + bottom], lowerT, IN[S_TH + upper] * D[D_EXM + upper], height - base) > SC_INVERSION;
}
fn cloudBaseFound(i: i32, pi: f32) -> bool {
  let bottom = (K - 1) * C + i;
  if (!(PH[PH_BUOY + i] > 0.0) || !(IN[S_Q + bottom] > 0.0)) { return false; }
  let lowerT = IN[S_TH + bottom] * D[D_EXM + bottom];
  let lcl = condensationLevel(lowerT, IN[S_Q + bottom], pi * LV[L_SM + K - 1]);
  return PH[PH_DEPTH + i] >= CP * D[D_THV + bottom] * (D[D_EXL + bottom] - D[D_EXM + bottom]) / GRAV + max(0.0, CP * (lowerT - lcl.x) / GRAV);
}
// the shallow cumulus mass flux of moist.module.js's cumulusColumn; returns its rain
fn cumulusColumn(i: i32, pi: f32, dt: f32) -> f32 {
  clearCumulus(i);
  cuSnow = 0.0;
  let open = select(1.0, clamp((DECK_CLOSED - PH[PH_MLMGATE + i]) / (DECK_CLOSED - DECK_OPEN), 0.0, 1.0), DECK_VETO) * select(1.0, 0.0, COUPLED_VETO && PH[PH_REGIME + i] == 3.0) * select(1.0, 0.0, SC_SWITCH && cloudBaseFound(i, pi) && stratocumulusTopped(i, pi));
  let buoyancy = PH[PH_BUOY + i];
  if (!(open > 0.0) || !(buoyancy > 0.0)) { return 0.0; }
  let bottom = K - 1;
  let depth = PH[PH_DEPTH + i];
  var mass = 0.0; var energy = 0.0; var water = 0.0; var source = bottom;
  for (var k = bottom; k >= 0; k--) {
    let pk = layerP(pi, k);
    if (k < bottom && ((!(upperInterface(i, k + 1) < depth) && !(pk >= pi - CU_SOURCE)) || !(pk > SHALLOW_TOP))) { break; }
    let dpk = layerDp(pi, k); let env = plumeEnv(i, k);
    mass += dpk; energy += dpk * env.x; water += dpk * env.y; source = k;
  }
  var sourceS = energy / mass; var sourceQ = water / mass;
  if (CU_LOWEST) { let env = plumeEnv(i, bottom); sourceS = env.x; sourceQ = env.y; }
  if (!(sourceQ > 0.0)) { return 0.0; }
  let lcl = condensationLevel((sourceS - GRAV * plumeZ(i, bottom)) / CP, sourceQ, layerP(pi, bottom));
  if (!(lcl.y > SHALLOW_TOP)) { return 0.0; }
  var plumeS: array<f32, K + 1>; var plumeQ: array<f32, K + 1>; var liquid: array<f32, K>; var flux: array<f32, K + 1>; var fallout: array<f32, K>; var frozenOut: array<f32, K>;
  var s = sourceS; var w = sourceQ; var inhibition = 0.0; var cloudy = false; var top = -1; var guess = 0.0; var w2 = PL_W0 * PL_W0; var share = 1.0;
  let b = bottom * C + i; let ground = (D[D_GEO + b] + LV[L_GABS + bottom] - CP * D[D_THV + b] * (D[D_EXL + b] - D[D_EXM + b])) / GRAV;
  plumeS[source] = s; plumeQ[source] = w;
  for (var k = source - 1; k >= 0; k--) {
    let pk = layerP(pi, k);
    if (!(pk > SHALLOW_TOP)) { if (cloudy) { top = k + 1; } break; }
    let below = upperInterface(i, k + 1); let above = upperInterface(i, k);
    let mixes = pi * LV[L_SL + k] <= lcl.y;
    let zk = plumeZ(i, k); let env = plumeEnv(i, k);
    let epsilon = select(0.0, select(CU_EPS, CU_EPS_Z / max(zk - ground, 1.0), CU_BY_Z), mixes);
    let half = exp(-epsilon * (zk - below));
    let midS = env.x + (s - env.x) * half; let midQ = env.y + (w - env.y) * half;
    let mid = plumeState(midS, midQ, zk, pk, guess);
    guess = mid.x; liquid[k] = mid.y;
    let idx = k * C + i; let air = max(0.0, IN[S_Q + idx]); let cloud = max(0.0, IN[S_QC + idx]);
    let work = RGAS * (mid.x * (1.0 + PARCEL_VIRT * (midQ - mid.y) - CU_LOADING * mid.y) - plumeT(i, k) * (1.0 + PARCEL_VIRT * air - CU_LOADING * cloud)) * layerDp(pi, k) / pk;
    if (mid.y > 0.0) { cloudy = true; }
    if (!cloudy) { if (work < 0.0) { inhibition -= work; } }
    else {
      if (!(work > 0.0)) {
        if (CU_KINETIC) {
          if (!(work < 0.0)) { share = 1.0; }
          else if (!(w2 > 0.0)) { share = 0.0; }
          else {
            let depth = above - below; let mixing = PL_DRAG * epsilon;
            let lift = -PL_ACC * work / depth; let y = mixing * w2 / lift;
            let reach = select(w2 / (2.0 * lift), select(y * (1.0 - 0.5 * y), log(1.0 + y), y > 1e-3) / (2.0 * mixing), mixing > 0.0);
            share = min(1.0, reach / depth);
          }
        }
        if (!(CU_CARRY && share >= 1.0)) { top = k; break; }
      }
      if (CU_KINETIC) {
        let x = 2.0 * PL_DRAG * epsilon * (above - below);
        w2 = w2 * exp(-x) + 2.0 * PL_ACC * work * select(1.0, relaxedFraction(x) / x, x > 0.0);
      }
    }
    let full = exp(-epsilon * (above - below));
    s = env.x + (s - env.x) * full; w = env.y + (w - env.y) * full;
    if (CU_RAIN) {
      fallout[k] = 0.0; frozenOut[k] = 0.0;
      if (PL_MIXED) {
        let at = frozenState(s, w, above, pi * LV[L_SU + k], guess);
        let excess = at.y - CU_RAIN_Q;
        if (excess > 0.0) { w -= excess; s += LHEAT * excess; fallout[k] = excess; frozenOut[k] = excess * at.z / at.y; s += LFUSION * frozenOut[k]; }
      } else {
        let liquidAt = plumeState(s, w, above, pi * LV[L_SU + k], guess);
        let liquidExcess = liquidAt.y - CU_RAIN_Q;
        if (liquidExcess > 0.0) { w -= liquidExcess; s += LHEAT * liquidExcess; fallout[k] = liquidExcess; }
      }
    }
    plumeS[k] = s; plumeQ[k] = w;
    flux[k] = exp(select(0.0, CU_EPS - CU_DEL, mixes) * (above - below));
  }
  if (top < 0) { return 0.0; }
  flux[top] = 0.0; plumeS[top] = 0.0; plumeQ[top] = 0.0;
  let lift = buoyancy * max(0.0, depth - plumeZ(i, bottom));
  let velocity = max(select(0.0, pow(lift, 1.0 / 3.0), lift > 0.0), CU_FRIC * PH[PH_USTAR + i]);
  if (!(velocity > 0.0)) { return 0.0; }
  var base = open * CU_C * lcl.y / (RGAS * lcl.x) * velocity * exp(-inhibition / (velocity * velocity));
  base = min(base, CU_LOSS * mass / (GRAV * dt));
  if (!(base > CU_FLOOR)) { return 0.0; }
  var sourceBelow = 0.0;
  for (var j = bottom; j > source; j--) { sourceBelow += layerDp(pi, j); flux[j] = base * sourceBelow / mass; }
  flux[source] = base;
  for (var k = source - 1; k > top; k--) { flux[k] = flux[k + 1] * flux[k]; }
  flux[top + 1] *= select(CU_OVER, share, CU_KINETIC);
  var scale = 1.0;
  for (var k = top; k <= bottom; k++) {
    let courant = max(flux[k], flux[k + 1]) * GRAV * dt / layerDp(pi, k);
    if (courant * scale > 1.0) { scale = 1.0 / courant; }
  }
  for (var j = top + 1; j <= bottom; j++) { flux[j] *= scale; }
  var belowMass = 0.0; var belowS = 0.0; var belowQ = 0.0;
  for (var j = bottom; j > top; j--) {
    var upS = plumeS[j]; var upQ = plumeQ[j];
    if (j > source) {
      let dpj = layerDp(pi, j); let env = plumeEnv(i, j);
      belowMass += dpj; belowS += dpj * env.x; belowQ += dpj * env.y;
      upS = select(belowS / belowMass, sourceS, CU_LOWEST); upQ = select(belowQ / belowMass, sourceQ, CU_LOWEST);
    }
    let above = plumeEnv(i, j - 1);
    plumeS[j] = flux[j] * (upS - above.x); plumeQ[j] = flux[j] * (upQ - above.y);
  }
  for (var k = max(top, CU_K0); k < source; k++) {
    if (!(liquid[k] > 0.0)) { continue; }
    let slot = (k - CU_K0) * C + i;
    PH[PH_CUCOVER + slot] = min(1.0, 0.5 * (flux[k] + flux[k + 1]) * RGAS * plumeT(i, k) / (layerP(pi, k) * CU_WU));
    PH[PH_CUWATER + slot] = liquid[k];
  }
  var rain = 0.0;
  for (var k = top; k <= bottom; k++) {
    let idx = k * C + i; let dpk = layerDp(pi, k); let per = GRAV * dt / dpk;
    var dS = (plumeS[k + 1] - plumeS[k]) * per; var dQ = (plumeQ[k + 1] - plumeQ[k]) * per;
    if (CU_RAIN && k > top && k < source && fallout[k] > 0.0) {
      let fallen = flux[k] * fallout[k] * dt;
      rain += fallen; dQ -= fallen * GRAV / dpk; dS += LHEAT * fallen * GRAV / dpk;
      if (PL_MIXED && frozenOut[k] > 0.0) { let frozen = flux[k] * frozenOut[k] * dt; cuSnow += frozen; dS += LFUSION * frozen * GRAV / dpk; }
    }
    IN[S_TH + idx] += dS / (CP * D[D_EXM + idx]); IN[S_Q + idx] += dQ;
  }
  PH[PH_CUMF + i] = base * scale; PH[PH_CUTOP + i] = pi * LV[L_SU + top];
  return rain;
}
var<private> cuFall: array<f32, K>;
var<private> cuReserve: array<f32, K>;
var<private> cuDeep: bool;
var<private> cuBase: i32;
var<private> cuShallowRain: f32;
var<private> cuFrozen: array<f32, K>;
var<private> cuSnow: f32;
// moist.module.js's plumeColumn with the cumulus cloud's memory of rememberedPlume
fn plumeColumn(i: i32, pi: f32, dt: f32) -> f32 {
  if (!(CU_MEMORY > 0.0)) { return diagnosedPlume(i, pi, dt); }
  var cover: array<f32, K - CU_K0 + 1>; var path: array<f32, K - CU_K0 + 1>;
  for (var k = CU_K0; k < K; k++) { let slot = (k - CU_K0) * C + i; cover[k - CU_K0] = PH[PH_CUCOVER + slot]; path[k - CU_K0] = PH[PH_CUCOVER + slot] * PH[PH_CUWATER + slot]; }
  let produced = diagnosedPlume(i, pi, dt);
  let keep = exp(-dt / CU_MEMORY);
  for (var k = CU_K0; k < K; k++) {
    let slot = (k - CU_K0) * C + i; let now = PH[PH_CUCOVER + slot]; let made = now * PH[PH_CUWATER + slot];
    let kept = now + (cover[k - CU_K0] - now) * keep;
    if (!(kept >= CU_TRACE)) { PH[PH_CUCOVER + slot] = 0.0; PH[PH_CUWATER + slot] = 0.0; continue; }
    PH[PH_CUCOVER + slot] = kept; PH[PH_CUWATER + slot] = (made + (path[k - CU_K0] - made) * keep) / kept;
  }
  return produced;
}
// moist.module.js's parcelDeep: whether the test parcel leaving the top of layer start with s0 and q0 has a cloud deeper than DEEP_DEPTH
fn parcelTypes(i: i32, pi: f32, start: i32, s0: f32, q0: f32, reference: f32) -> bool {
  var ts = s0; var tq = q0; var tw2 = PL_W0 * PL_W0; var tguess = 0.0; var tbase = 0.0;
  for (var k = start - 1; k > 0; k--) {
    let lower = upperInterface(i, k + 1); let upper = upperInterface(i, k); let depth = upper - lower;
    let Tk = plumeT(i, k); let pk = layerP(pi, k); let zk = plumeZ(i, k); let env = plumeEnv(i, k);
    let ratio = cloudSat(Tk, pk).x / reference;
    let epsilon = TP_EPS * IFS_EPS * ratio * ratio * ratio;
    let half = exp(-epsilon * (zk - lower));
    let midQ = env.y + (tq - env.y) * half;
    let mid = plumeState(env.x + (ts - env.x) * half, midQ, zk, pk, tguess);
    tguess = mid.x;
    if (!(tbase > 0.0) && mid.y > 0.0) { tbase = pi * LV[L_SL + k]; }
    let idx = k * C + i; let environment = Tk * (1.0 + PARCEL_VIRT * max(0.0, IN[S_Q + idx]) - CU_LOADING * max(0.0, IN[S_QC + idx]));
    let buoyancy = GRAV * (mid.x * (1.0 + PARCEL_VIRT * (midQ - mid.y) - CU_LOADING * mid.y) - environment) / environment;
    let mixing = IFS_DRAG * epsilon; let x = 2.0 * mixing * depth;
    let next = tw2 * exp(-x) + 2.0 * PL_ACC * buoyancy * depth * select(1.0, relaxedFraction(x) / x, x > 0.0);
    if (!(next > 0.0)) {
      if (tbase > 0.0) {
        let lift = -PL_ACC * buoyancy; let y = mixing * tw2 / lift;
        let reach = select(tw2 / (2.0 * lift), select(y * (1.0 - 0.5 * y), log(1.0 + y), y > 1e-3) / (2.0 * mixing), mixing > 0.0);
        return tbase - pi * LV[L_SL + k] * pow(LV[L_SU + k] / LV[L_SL + k], min(1.0, reach / depth)) > DEEP_DEPTH;
      }
      return false;
    }
    tw2 = next;
    if (tbase > 0.0 && tbase - pi * LV[L_SU + k] > DEEP_DEPTH) { return true; }
    let full = exp(-epsilon * depth);
    ts = env.x + (ts - env.x) * full; tq = env.y + (tq - env.y) * full;
    if (PL_MIXED) { let at = frozenState(ts, tq, upper, pi * LV[L_SU + k], tguess); tq -= TP_REMOVE * at.y; ts += LHEAT * TP_REMOVE * at.y + LFUSION * TP_REMOVE * at.z; }
    else { let liquidAt = plumeState(ts, tq, upper, pi * LV[L_SU + k], tguess); tq -= TP_REMOVE * liquidAt.y; ts += LHEAT * TP_REMOVE * liquidAt.y; }
  }
  return tbase > 0.0 && tbase - pi * LV[L_SL + 0] > DEEP_DEPTH;
}
// the convective mass flux of moist.module.js's plumeColumn; returns the rain it leaves falling, per layer in cuFall
fn diagnosedPlume(i: i32, pi: f32, dt: f32) -> f32 {
  cuDeep = false; cuBase = K; cuShallowRain = 0.0; cuSnow = 0.0;
  if (PL_MOMENTUM) {
    PH[PH_MOMS + i] = f32(K);
    for (var k = 0; k <= K; k++) { PH[PH_MOMU + k * C + i] = 0.0; PH[PH_MOMD + k * C + i] = 0.0; }
    for (var k = 0; k < K; k++) { PH[PH_MOMK + k * C + i] = 1.0; PH[PH_MOMKD + k * C + i] = 1.0; }
  }
  let open = select(1.0, clamp((DECK_CLOSED - PH[PH_MLMGATE + i]) / (DECK_CLOSED - DECK_OPEN), 0.0, 1.0), DECK_VETO) * select(1.0, 0.0, COUPLED_VETO && PH[PH_REGIME + i] == 3.0);
  if (!(open > 0.0)) { return cumulusColumn(i, pi, dt); }
  let bottom = K - 1;
  let depthTop = PH[PH_DEPTH + i];
  var mass = 0.0; var energy = 0.0; var water = 0.0; var source = bottom;
  for (var k = bottom; k >= 0; k--) {
    let pk = layerP(pi, k);
    if (k < bottom && (((PL_SURFACE50 || !(upperInterface(i, k + 1) < depthTop)) && !(pk >= pi - CU_SOURCE)) || !(pk > SHALLOW_TOP))) { break; }
    let dpk = layerDp(pi, k); let env = plumeEnv(i, k);
    mass += dpk; energy += dpk * env.x; water += dpk * env.y; source = k;
  }
  var sourceS = energy / mass; var sourceQ = water / mass;
  if (PL_LOWEST) { let env = plumeEnv(i, bottom); sourceS = env.x; sourceQ = env.y; }
  let surfaceT = plumeT(i, bottom); let surfaceP = layerP(pi, bottom); let surfaceZ = plumeZ(i, bottom);
  var excessT = 0.0; var excessQ = 0.0;
  if (PL_SURFACE50) {
    let density = surfaceP / (RGAS * surfaceT);
    var velocity = 0.0;
    if (EX_LAYER) {
      let b = bottom * C + i; let height = CP * D[D_THV + b] * (D[D_EXL + b] - D[D_EXM + b]) / GRAV;
      let flux = (PH[PH_SH + i] / CP + EX_VIRT * surfaceT * PH[PH_EVAP + i]) / density;
      if (flux > 0.0) { velocity = EX_SCALE * pow(EX_USTAR * EX_USTAR * EX_USTAR + EX_STAB * GRAV * height * EX_KARMAN / surfaceT * flux, 1.0 / 3.0); }
    } else {
      let lift = PH[PH_BUOY + i] * max(0.0, depthTop - surfaceZ);
      velocity = PH[PH_USTAR + i];
      if (lift > 0.0) { velocity = max(pow(lift, 1.0 / 3.0), velocity); }
    }
    if (velocity > 0.0) {
      var dT = min(EX_T, EX_COEF * PH[PH_SH + i] / (density * CP * velocity)); var dQ = min(EX_Q, EX_COEF * PH[PH_EVAP + i] / (density * velocity));
      if (EX_LAYER) { dT = max(0.0, dT); dQ = max(0.0, dQ); }
      excessT = dT; excessQ = dQ;
      sourceS += CP * dT; sourceQ += dQ;
    }
  }
  let stackSource = source;
  var sourceBottom = bottom; var rooted = true;
  var lcl = vec2<f32>(0.0, 0.0);
  var typed = false;
  if (sourceQ > 0.0) {
    lcl = condensationLevel((sourceS - GRAV * surfaceZ) / CP, sourceQ, surfaceP);
    typed = lcl.y > pi * LV[L_SL + 0];
  }
  var surfaceSat = 0.0;
  if (PL_PARCEL) {
    surfaceSat = cloudSat(surfaceT, surfaceP).x;
    if (typed) { typed = parcelTypes(i, pi, source, sourceS, sourceQ, surfaceSat); }
  }
  if (PL_ELEVATED && !typed && !(PL_STABLE && PH[PH_BUOY + i] > 0.0)) {
    for (var kd = stackSource - 1; kd > 0; kd--) {
      let pd = layerP(pi, kd);
      if (pi - pd > DEP_DEPTH) { break; }
      let env = plumeEnv(i, kd);
      let departureS = env.x + CP * DEP_DT; let departureQ = env.y + DEP_DQ;
      let departureLcl = condensationLevel((departureS - GRAV * plumeZ(i, kd)) / CP, departureQ, pd);
      if (!(departureLcl.y > pi * LV[L_SL + 0])) { continue; }
      var reference = surfaceSat;
      if (DEP_OWN) { reference = cloudSat(plumeT(i, kd), pd).x; }
      if (parcelTypes(i, pi, kd, departureS, departureQ, reference)) {
        source = kd; sourceBottom = kd; mass = layerDp(pi, kd); sourceS = departureS; sourceQ = departureQ; lcl = departureLcl; rooted = false; typed = true;
        break;
      }
    }
  }
  if (!typed) { return cumulusColumn(i, pi, dt); }
  var plumeS: array<f32, K>; var plumeQ: array<f32, K>; var liquid: array<f32, K>; var speed: array<f32, K + 1>; var flux: array<f32, K + 1>;
  var entrained: array<f32, K>; var thick: array<f32, K>; var counted: array<f32, K>;
  var sourceBelow = 0.0;
  for (var j = sourceBottom; j > source; j--) { sourceBelow += layerDp(pi, j); flux[j] = sourceBelow / mass; }
  flux[source] = 1.0;
  var s = sourceS; var w = sourceQ; var w2 = 0.0; var below = 0.0; var inhibition = 0.0; var cloudy = false; var started = false; var top = -1; var guess = 0.0; var cape = 0.0; var base = -1; var neutral = -1; var neutralB = 0.0; var aboveB = 0.0; var pcape = 0.0; var baseSat = 0.0;
  var rainAbove = 0.0; var rainOne = 0.0;
  plumeS[source] = s; plumeQ[source] = w;
  for (var k = source - 1; k >= 0; k--) {
    let lower = upperInterface(i, k + 1);
    var upper = lower;
    if (k > 0) { upper = upperInterface(i, k); }
    let depth = upper - lower;
    let Tk = plumeT(i, k); let pk = layerP(pi, k); let dpk = layerDp(pi, k); let zk = plumeZ(i, k); let env = plumeEnv(i, k);
    let mixes = pi * LV[L_SL + k] <= lcl.y;
    if (mixes && !started) { started = true; base = k + 1; w2 = PL_W0 * PL_W0; speed[k + 1] = w2; if (PL_IFS) { baseSat = cloudSat(Tk, pk).x; } }
    var epsilon = 0.0; var mixing = 0.0; var rh = 0.0; var detrained = 0.0;
    if (PL_IFS) {
      let qsk = cloudSat(Tk, pk).x;
      rh = min(1.0, max(0.0, IN[S_Q + k * C + i]) / qsk);
      detrained = select(0.0, IFS_DEL * (IFS_DRH - rh), mixes);
      if (mixes && below > 0.0) { let ratio = qsk / baseSat; epsilon = IFS_EPS * (IFS_RH - rh) * ratio * ratio * ratio; }
      mixing = IFS_DRAG * select(detrained, epsilon, epsilon > 0.0);
    } else {
      if (mixes) { epsilon = max(PL_FLOOR, PL_EPS * max(0.0, below) / w2); }
      mixing = PL_DRAG * epsilon;
    }
    let half = exp(-epsilon * (zk - lower));
    let midS = env.x + (s - env.x) * half; let midQ = env.y + (w - env.y) * half;
    let mid = plumeState(midS, midQ, zk, pk, guess);
    guess = mid.x; liquid[k] = mid.y;
    let idx = k * C + i; let air = max(0.0, IN[S_Q + idx]); let cloud = max(0.0, IN[S_QC + idx]);
    let environment = Tk * (1.0 + PARCEL_VIRT * air - CU_LOADING * cloud); let rising = mid.x * (1.0 + PARCEL_VIRT * (midQ - mid.y) - CU_LOADING * mid.y);
    let wk = RGAS * (rising - environment) * dpk / pk; let buoyancy = GRAV * (rising - environment) / environment;
    if (mid.y > 0.0) { cloudy = true; }
    if (!cloudy && wk < 0.0) { inhibition -= wk; }
    var work = wk;
    if (!PL_IFS || PL_MOMENTUM) { entrained[k] = epsilon; thick[k] = depth; }
    if (PL_UNDILUTE) {
      let parcel = plumeState(sourceS, sourceQ, zk, pk, mid.x);
      work = RGAS * (parcel.x * (1.0 + PARCEL_VIRT * (sourceQ - parcel.y)) - environment) * dpk / pk;
    }
    if (mixes) {
      if (k == 0) { top = k; if (neutral == k + 1) { aboveB = buoyancy; } break; }
      let x = 2.0 * mixing * depth;
      w2 = w2 * exp(-x) + 2.0 * PL_ACC * buoyancy * depth * select(1.0, relaxedFraction(x) / x, x > 0.0);
      if (!(w2 > 0.0)) { top = k; if (neutral == k + 1) { aboveB = buoyancy; } break; }
    }
    speed[k] = select(0.0, w2, mixes);
    if (buoyancy > 0.0) { neutral = k; neutralB = buoyancy; aboveB = 0.0; } else if (neutral == k + 1) { aboveB = buoyancy; }
    if (cloudy && work > 0.0) { cape += work; if (PL_BUOYANT_F) { counted[k] = 1.0; } if (PL_BECHTOLD) { pcape += work * pk / (RGAS * environment); } }
    below = buoyancy;
    let full = exp(-epsilon * depth);
    s = env.x + (s - env.x) * full; w = env.y + (w - env.y) * full;
    var fallout = 0.0;
    if (PL_MIXED) { cuFrozen[k] = 0.0; }
    if (mixes) {
      var at = vec3<f32>(0.0, 0.0, 0.0);
      if (PL_MIXED) { at = frozenState(s, w, upper, pi * LV[L_SU + k], guess); } else { let liquidAt = plumeState(s, w, upper, pi * LV[L_SU + k], guess); at = vec3<f32>(liquidAt, 0.0); }
      var fallen = 0.0;
      if (PL_SUNDQVIST) {
        if (at.y > select(SQ_SEA, SQ_LAND, PH[PH_LAND + i] > 0.5)) {
          let alpha = clamp((at.x - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
          var bergeron = 1.0;
          if (at.x < SQ_BF) { bergeron = 1.0 + 0.5 * sqrt(min(SQ_BF - at.x, SQ_BF - SQ_ICE)); }
          let ratio = at.y * bergeron / SQ_CRIT;
          let rate = SQ_C00 * (SQ_LIQ * alpha + 1.0 - alpha) * bergeron / (SQ_VSCALE * min(SQ_SPEED, max(PL_W0, sqrt(w2)))) * relaxedFraction(ratio * ratio);
          fallen = at.y * relaxedFraction(rate * depth);
        }
      } else {
        let excess = at.y - PL_RAIN_Q;
        if (excess > 0.0) { fallen = excess * relaxedFraction(PL_RAIN_RATE * depth); }
      }
      if (fallen > 0.0) {
        w -= fallen; s += LHEAT * fallen; fallout = fallen;
        if (PL_MIXED && at.z > 0.0) { let frozenOut = fallen * at.z / at.y; cuFrozen[k] = frozenOut; s += LFUSION * frozenOut; }
      }
    }
    cuFall[k] = fallout;
    plumeS[k] = s; plumeQ[k] = w;
    if (PL_IFS) {
      if (k >= base) { flux[k] = flux[k + 1]; }
      else if (buoyancy > 0.0) { flux[k] = flux[k + 1] * exp((epsilon - detrained) * depth); }
      else { flux[k] = flux[k + 1] * exp(-detrained * depth) * min(1.0, (IFS_DRH - rh) * sqrt(speed[k] / speed[k + 1])); }
      if (k > 1) { rainAbove += flux[k] * fallout; } else { rainOne = flux[k] * fallout; }
    }
  }
  if (top == 0) { top = 1; flux[1] = 0.0; } else { rainAbove += rainOne; }
  if (!cloudy || top < 1 || !(PL_PARCEL || select((LV[L_SU + top] * DEEP_REFERENCE < SHALLOW_TOP), (pi * (LV[L_SU + base] - LV[L_SU + top]) > DEEP_DEPTH), PL_BY_DEPTH))) { return cumulusColumn(i, pi, dt); }
  clearCumulus(i);
  let topHeight = upperInterface(i, top);
  var neutralHeight = upperInterface(i, top + 1);
  if (neutral > top && !(aboveB > 0.0)) { let zn = plumeZ(i, neutral); neutralHeight = min(neutralHeight, zn + (plumeZ(i, neutral - 1) - zn) * neutralB / (neutralB - aboveB)); }
  if (!PL_IFS) {
    var kn = source - 1;
    loop {
      if (!(kn > top) || upperInterface(i, kn) > neutralHeight) { break; }
      flux[kn] = flux[kn + 1] * exp((entrained[kn] - max(0.0, entrained[kn] - PL_GROWTH)) * thick[kn]);
      kn--;
    }
    let anchor = flux[kn + 1];
    for (; kn > top; kn--) { flux[kn] = anchor * (topHeight - upperInterface(i, kn)) / (topHeight - neutralHeight); }
    for (var k = top + 1; k < source; k++) { rainAbove += flux[k] * cuFall[k]; }
  }
  for (var k = 0; k < top; k++) { cuFall[k] = 0.0; if (PL_MIXED) { cuFrozen[k] = 0.0; } }
  var dflux: array<f32, K + 1>; var dS: array<f32, K + 1>; var dQ: array<f32, K + 1>; var devap: array<f32, K>;
  var start = -1; var share = 0.0; var lowest = 0.0;
  if (DD_SHARE > 0.0 && rainAbove > 0.0) {
    for (var k = top + 1; k < base; k++) {
      let env = plumeEnv(i, k); let h = env.x + LHEAT * env.y;
      if (start < 0 || h < lowest) { start = k; lowest = h; }
    }
  }
  if (start >= 0) {
    let env = plumeEnv(i, start);
    var hd = env.x + LHEAT * env.y; var fd = 1.0; var subcloud = 0.0;
    for (var k = base + 1; k <= bottom; k++) { subcloud += layerDp(pi, k); }
    let td = saturatedTemperature(hd - GRAV * upperInterface(i, start + 1), pi * LV[L_SL + start], plumeT(i, start));
    let qd = qsat(td, pi * LV[L_SL + start]);
    dflux[start + 1] = -1.0; dS[start + 1] = hd - LHEAT * qd; dQ[start + 1] = qd;
    devap[start] = qd - env.y;
    var wd = qd; var left = subcloud; var atBase = 1.0;
    for (var k = start + 1; k < bottom; k++) {
      var mixedQ = wd;
      if (k <= base) {
        let env = plumeEnv(i, k);
        let keep = exp(-DD_EPS * (upperInterface(i, k) - upperInterface(i, k + 1))); let ambient = env.x + LHEAT * env.y;
        fd /= keep;
        hd = ambient + (hd - ambient) * keep;
        mixedQ = env.y + (wd - env.y) * keep;
        atBase = fd;
      } else {
        left -= layerDp(pi, k);
        fd = atBase * left / subcloud;
      }
      let pk = pi * LV[L_SL + k];
      let tk = saturatedTemperature(hd - GRAV * upperInterface(i, k + 1), pk, plumeT(i, k));
      let qk = qsat(tk, pk);
      dflux[k + 1] = -fd; dS[k + 1] = hd - LHEAT * qk; dQ[k + 1] = qk;
      devap[k] = (qk - mixedQ) * fd;
      wd = qk;
    }
    share = DD_SHARE;
  }
  var flying = 0.0; var produced = 0.0; var taken = 0.0;
  for (var k = top; k <= bottom; k++) {
    var melted = 0.0; var frozenOut = 0.0;
    if (PL_MIXED) {
      if (flying > 0.0 && plumeT(i, k) >= LIQUID_T) { melted = flying; flying = 0.0; }
      frozenOut = cuFrozen[k];
      cuFrozen[k] = -melted;
      if (k > top && k < source && frozenOut > 0.0) { flying += flux[k] * frozenOut; cuFrozen[k] += flux[k] * frozenOut; }
    }
    if (start < 0 || k >= bottom) { continue; }
    if (k > top && k < source) { produced += select(flux[k] * cuFall[k], flux[k] * (cuFall[k] - frozenOut), PL_MIXED); }
    if (PL_MIXED && k >= top) { produced += melted; }
    taken += devap[k];
    if (taken > 0.0 && share * taken > produced) { share = produced / taken; }
  }
  if (start >= 0 && !(share > 0.0)) { share = 0.0; }
  var belowMass = 0.0; var belowS = 0.0; var belowQ = 0.0;
  var envJ = plumeEnv(i, bottom);
  for (var j = bottom; j > top; j--) {
    var upS = plumeS[j]; var upQ = plumeQ[j];
    let envUp = plumeEnv(i, j - 1);
    if (j > sourceBottom) { upS = envUp.x; upQ = envUp.y; }
    else if (j > source) {
      let dpj = layerDp(pi, j);
      belowMass += dpj; belowS += dpj * envJ.x; belowQ += dpj * envJ.y;
      upS = select(belowS / belowMass + CP * excessT, sourceS, PL_LOWEST); upQ = select(belowQ / belowMass + excessQ, sourceQ, PL_LOWEST);
    }
    dS[j] = flux[j] * (upS - envUp.x) + share * dflux[j] * (dS[j] - envJ.x);
    dQ[j] = flux[j] * (upQ - envUp.y) + share * dflux[j] * (dQ[j] - envJ.y);
    envJ = envUp;
  }
  var consumption = 0.0; var consumptionP = 0.0;
  for (var k = top; k <= bottom; k++) {
    let dpk = layerDp(pi, k); let per = GRAV / dpk;
    var made = 0.0;
    if (k > top && k < source) { made = flux[k] * cuFall[k]; }
    let evaporated = share * devap[k];
    if (k < source && k > top && (!PL_BUOYANT_F || counted[k] > 0.0)) {
      var tS = (dS[k + 1] - dS[k] + LHEAT * (made - evaporated)) * per;
      if (PL_MIXED) { tS = (dS[k + 1] - dS[k] + LHEAT * (made - evaporated) + LFUSION * cuFrozen[k]) * per; } let tQ = (dQ[k + 1] - dQ[k] - made + evaporated) * per;
      let idx = k * C + i; let air = max(0.0, IN[S_Q + idx]); let cloud = max(0.0, IN[S_QC + idx]);
      let Tk = plumeT(i, k);
      let warming = tS / CP * (1.0 + PARCEL_VIRT * air - CU_LOADING * cloud) + PARCEL_VIRT * Tk * tQ;
      consumption += RGAS * warming * dpk / layerP(pi, k);
      if (PL_BECHTOLD) { consumptionP += warming * dpk / plumeVirtual(Tk, air, cloud); }
    }
  }
  var relaxed = 0.0;
  if (PL_BECHTOLD) {
    let baseHeight = upperInterface(i, base); let cloudDepth = topHeight - baseHeight;
    var weighted = 0.0; var thickness = 0.0;
    for (var k = top; k < base; k++) { let depth = layerDepth(i, k); weighted += depth * sqrt(max(0.0, 0.5 * (speed[k] + speed[k + 1]))); thickness += depth; }
    let avgSpeed = select(0.0, weighted / thickness, thickness > 0.0);
    let turnover = select(0.0, cloudDepth / avgSpeed, avgSpeed > 0.0);
    let tau = select(BT_SHORT, clamp((1.0 + BT_SCALE * sqrt(MF[F_AREA + i])) * turnover, BT_SHORT, BT_LONG), avgSpeed > 0.0);
    var pcapeBoundary = 0.0;
    if (rooted) {
      let b = bottom * C + i; let ground = (D[D_GEO + b] + LV[L_GABS + bottom] - CP * D[D_THV + b] * (D[D_EXL + b] - D[D_EXM + b])) / GRAV;
      var forcing = 0.0; var layerMass = 0.0; var wind = 0.0;
      for (var k = max(base, K - SUB_K); k <= bottom; k++) {
        let idx = k * C + i; let saved = PH[PH_SUBTV + (k - K + SUB_K) * C + i]; let dpk = layerDp(pi, k);
        if (saved > 0.0) { forcing += (plumeT(i, k) * (1.0 + PARCEL_VIRT * max(0.0, IN[S_Q + idx]) - CU_LOADING * max(0.0, IN[S_QC + idx])) - saved) / dt * dpk; }
        wind += dpk * length(cellWind(i, k)); layerMass += dpk;
      }
      let boundaryTime = select((baseHeight - ground) / max(BT_WIND, wind / layerMass), turnover, PH[PH_LAND + i] > 0.5 && !BT_SEA);
      pcapeBoundary = boundaryTime / BT_TSTAR * select(forcing, max(0.0, forcing), BT_POSITIVE);
    }
    if (consumptionP > 0.0) { relaxed = max(max(0.0, select(BT_MINIMUM, 0.0, BT_LAND_MINIMUM && !(PH[PH_LAND + i] > 0.5)) * pcape), pcape - pcapeBoundary) / (tau * consumptionP); }
  } else if (consumption > 0.0 && cape > PL_CAPE) { relaxed = (cape - PL_CAPE) / (PL_TAU * consumption); }
  let gate = clamp(0.5 + (CIN_MAX - inhibition) / max(1.0, CIN_MAX), 0.0, 1.0);
  let buoyancyFlux = PH[PH_BUOY + i];
  var shallowBase = 0.0;
  if (buoyancyFlux > 0.0 && !PL_RELAXED) {
    let lift = buoyancyFlux * max(0.0, depthTop - surfaceZ);
    let velocity = max(select(0.0, pow(lift, 1.0 / 3.0), lift > 0.0), CU_FRIC * PH[PH_USTAR + i]);
    if (velocity > 0.0) { shallowBase = CU_C * lcl.y / (RGAS * lcl.x) * velocity * exp(-inhibition / (velocity * velocity)); }
  }
  var baseFlux = min(open * max(shallowBase, gate * relaxed), CU_LOSS * mass / (GRAV * dt));
  for (var k = top; k <= bottom; k++) {
    let courant = baseFlux * (max(flux[k], flux[k + 1]) + share * max(-dflux[k], -dflux[k + 1])) * GRAV * dt / layerDp(pi, k);
    if (courant > 1.0) { baseFlux /= courant; }
  }
  if (!(baseFlux > CU_FLOOR)) {
    if (PL_RELAXED) { return cumulusColumn(i, pi, dt); }
    return 0.0;
  }
  cuDeep = true; cuBase = base;
  var held: array<f32, K>;
  for (var k = max(top, CU_K0); k < source; k++) {
    if (!(liquid[k] > 0.0)) { continue; }
    let up = max(PL_W0, sqrt(max(0.0, 0.5 * (speed[k] + speed[k + 1]))));
    let cover = min(1.0, 0.5 * (flux[k] + flux[k + 1]) * baseFlux * RGAS * plumeT(i, k) / (layerP(pi, k) * up));
    if (PL_SEPARATE) { held[k] = cover; continue; }
    let slot = (k - CU_K0) * C + i;
    if (cover > PH[PH_CUCOVER + slot]) { PH[PH_CUCOVER + slot] = cover; PH[PH_CUWATER + slot] = liquid[k]; }
  }
  var fallen = 0.0;
  for (var k = top; k <= bottom; k++) {
    let per = GRAV / layerDp(pi, k);
    var made = 0.0;
    if (k > top && k < source) { made = flux[k] * cuFall[k]; }
    let evaporated = share * devap[k];
    let idx = k * C + i;
    if (PL_MIXED) { IN[S_TH + idx] += baseFlux * dt * (dS[k + 1] - dS[k] + LHEAT * (made - evaporated) + LFUSION * cuFrozen[k]) * per / (CP * D[D_EXM + idx]); cuFrozen[k] *= baseFlux * dt; }
    else { IN[S_TH + idx] += baseFlux * dt * (dS[k + 1] - dS[k] + LHEAT * (made - evaporated)) * per / (CP * D[D_EXM + idx]); }
    IN[S_Q + idx] += baseFlux * dt * (dQ[k + 1] - dQ[k] - made + evaporated) * per;
    cuFall[k] = (made - evaporated) * baseFlux * dt;
    fallen += cuFall[k];
  }
  for (var k = bottom - 1; k >= 0; k--) { cuReserve[k] = max(0.0, cuReserve[k + 1] - cuFall[k + 1]); }
  if (PL_MOMENTUM) {
    for (var k = 0; k <= K; k++) { PH[PH_MOMU + k * C + i] = baseFlux * flux[k]; PH[PH_MOMD + k * C + i] = baseFlux * share * dflux[k]; }
    for (var k = 0; k < K; k++) {
      var keep = 1.0;
      if (k > top && k < source) { keep = exp(-entrained[k] * thick[k]); }
      PH[PH_MOMK + k * C + i] = keep;
      var keepD = 1.0;
      if (k == start) { keepD = 0.0; } else if (start >= 0 && k > start && k <= base && k < K - 1) { keepD = exp(-DD_EPS * (upperInterface(i, k) - upperInterface(i, k + 1))); }
      PH[PH_MOMKD + k * C + i] = keepD;
    }
    PH[PH_MOMS + i] = f32(source);
  }
  var shallowRain = 0.0;
  cuSnow = 0.0;
  if (PL_SEPARATE) {
    shallowRain = cumulusColumn(i, pi, dt);
    for (var k = max(top, CU_K0); k < source; k++) {
      if (!(liquid[k] > 0.0)) { continue; }
      let slot = (k - CU_K0) * C + i;
      if (held[k] > PH[PH_CUCOVER + slot]) { PH[PH_CUCOVER + slot] = held[k]; PH[PH_CUWATER + slot] = liquid[k]; }
    }
  }
  PH[PH_CUMF + i] += baseFlux; PH[PH_CUTOP + i] = pi * LV[L_SU + top];
  cuShallowRain = shallowRain;
  return fallen;
}
fn staticEnergy(k: i32, i: i32, reference: f32, wet: bool) -> f32 {
  let idx = k * C + i;
  return fma(CP * D[D_EXM + idx], IN[S_TH + idx], D[D_GEO + idx] + LV[L_GABS + k] - reference) - select(0.0, LHEAT * IN[S_QC + idx], wet);
}
fn mixConserved(i: i32, pi: f32, dt: f32, wet: bool) {
  var upper: array<f32, K>; var lower: array<f32, K>; var level: array<f32, K>; var total: array<f32, K>;
  let n = K - KTOP;
  let b = (K - 1) * C + i;
  let reference = fma(CP * D[D_EXM + b], IN[S_TH + b], D[D_GEO + b] + LV[L_GABS + K - 1]);
  for (var j = 0; j < n; j++) {
    let k = KTOP + j; let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
    upper[j] = select(0.0, dt * PH[PH_MIXS + (k - 1) * C + i] / mass, j > 0);
    lower[j] = select(0.0, dt * PH[PH_MIXS + k * C + i] / mass, k < K - 1);
    level[j] = staticEnergy(k, i, reference, wet);
    total[j] = IN[S_Q + idx] + IN[S_QC + idx];
  }
  if (BL_CG > 0.0) {
    let heat = PH[PH_CGH + i]; let water = PH[PH_CGW + i];
    var keeps = true;
    for (var j = 0; j < n; j++) {
      let k = KTOP + j;
      let mass = pi * LV[L_DS + k] / GRAV;
      var below = 0.0; if (k < K - 1) { below = PH[PH_CG + k * C + i]; }
      var above = 0.0; if (j > 0) { above = PH[PH_CG + (k - 1) * C + i]; }
      level[j] += dt * (below * heat - above * heat) / mass;
      if (select(IN[S_Q + k * C + i], total[j], wet) + dt * (below * water - above * water) / mass < 0.0) { keeps = false; }
    }
    if (keeps) {
      for (var j = 0; j < n; j++) {
        let k = KTOP + j;
        let mass = pi * LV[L_DS + k] / GRAV;
        var below = 0.0; if (k < K - 1) { below = PH[PH_CG + k * C + i]; }
        var above = 0.0; if (j > 0) { above = PH[PH_CG + (k - 1) * C + i]; }
        let change = dt * (below * water - above * water) / mass;
        if (wet) { total[j] += change; } else { IN[S_Q + k * C + i] += change; }
      }
    }
  }
  ${thomasSolve('upper', 'lower', 'level')}
  if (wet) ${thomasSolve('upper', 'lower', 'total')}
  for (var j = 0; j < n; j++) {
    let k = KTOP + j;
    if ((j > 0 && PH[PH_MIXS + (k - 1) * C + i] > 0.0) || (k < K - 1 && PH[PH_MIXS + k * C + i] > 0.0)) {
      let idx = k * C + i;
      let latent = select(0.0, LHEAT * IN[S_QC + idx], wet);
      IN[S_TH + idx] += (level[j] - staticEnergy(k, i, reference, wet) - latent) / (CP * D[D_EXM + idx]);
      if (wet) { IN[S_Q + idx] = total[j]; IN[S_QC + idx] = 0.0; }
    }
  }
}
fn mixField(fieldOff: i32, i: i32, pi: f32, dt: f32) {
  var upper: array<f32, K>; var lower: array<f32, K>; var rhs: array<f32, K>;
  let n = K - KTOP;
  for (var j = 0; j < n; j++) {
    let k = KTOP + j;
    let mass = pi * LV[L_DS + k] / GRAV;
    upper[j] = select(0.0, dt * PH[PH_MIXS + (k - 1) * C + i] / mass, j > 0);
    lower[j] = select(0.0, dt * PH[PH_MIXS + k * C + i] / mass, k < K - 1);
    rhs[j] = IN[fieldOff + k * C + i];
  }
  ${thomasSolve('upper', 'lower', 'rhs')}
  for (var j = 0; j < n; j++) { IN[fieldOff + (KTOP + j) * C + i] = rhs[j]; }
}`;

const PBL_MAIN = `@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
`;
const PBL_DEPTH = `  PH[PH_DEPTH + i] = depth;
  var top = depth;`;
const pblExcess = (b) => `fn blExcessDepth(i: i32, pi: f32, depth: f32, zb: f32, friction: f32, speed: f32, bottomWind: vec3<f32>) -> f32 {
  let base = (K - 1) * C + i;
  let iceConc = PH[PH_CONC + i]; let seaOpen = 1.0 - select(0.0, select(iceConc, 1.0, iceConc <= 0.0), IN[S_ICE + i] > 0.0);
  let moisture = select(0.61 * IN[S_TH + base] * (qsat(IN[S_TS + i], pi) * (1.0 - X_SEA_REDUCTION * seaOpen) - IN[S_Q + base]), 0.0, PH[PH_LAND + i] > 0.5);
  let buoyancy = select(GRAV / IN[S_TH + base] * PH[PH_DRAG + i] * max(speed, GUST) * (IN[S_TS + i] * pow(LV[L_SM + K - 1], KAPPA) / D[D_EXM + base] - IN[S_TH + base] + moisture), PH[PH_BUOY + i], ROUGH);
  if (!(buoyancy > 0.0)) { return depth; }
  let mixed = pow(friction * friction * friction + 0.6 * buoyancy * max(0.0, depth - zb), 1.0 / 3.0);
  let excess = ${b} * buoyancy * D[D_THV + base] / (GRAV * mixed);
  var riPrev = 0.0; var zPrev = zb;
  for (var k = K - 2; k >= KTOP; k--) {
    let idx = k * C + i;
    let z = (D[D_GEO + idx] + LV[L_GABS + k]) / GRAV;
    let dw = edgeWind(i, k) - bottomWind;
    let ri = GRAV * (D[D_THV + idx] - D[D_THV + base] - excess) * (z - zb) / (D[D_THV + base] * (dot(dw, dw) + 100.0 * friction * friction));
    if (ri > RIC) { return zPrev + (z - zPrev) * (RIC - riPrev) / (ri - riPrev); }
    riPrev = ri; zPrev = z;
  }
  return zPrev;
}
`;
const PBL_FIRST = `
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let base = (K - 1) * C + i; let pi = IN[S_PI + i]; let dt = P[0];
  let theta = IN[S_TH + base]; let water = IN[S_Q + base];
  IN[S_TH + base] = theta - dt * PH[PH_SH + i] / (CP * (pi * LV[L_DS + K - 1] / GRAV)) / D[D_EXM + base];
  IN[S_Q + base] = water - dt * PH[PH_EVAP + i] * GRAV / (pi * LV[L_DS + K - 1]);
  blColumn(i);
  IN[S_TH + base] = theta; IN[S_Q + base] = water;
  diagnoseColumn(i);
}`;
const seaFlowAt = (name) => `var ${name} = vec3<f32>(0.0, 0.0, 0.0);
  for (var m = 0; m < MAXE; m++) {
    let f = MI[EOC + MAXE * i + m];
    ${name} += abs(f32(MI[ESC + MAXE * i + m])) * 0.5 * MF[F_DC + f] * MF[F_DV + f] * PH[PH_UO + f] * vec3<f32>(MF[F_NEDGE + 3 * f], MF[F_NEDGE + 3 * f + 1], MF[F_NEDGE + 3 * f + 2]);
  }
  ${name} = ${name} / MF[F_AREA + i];
`;
const replacedOnce = (body, from, to) => {
  const parts = body.split(from);
  if (parts.length !== 2) throw new Error(`relativeWind: ${parts.length - 1} places in the kernel read ${from}`);
  return parts.join(to);
};
export function relativeWindKernels({ physics, pblDiagnose, mixMomentum }) {
  return {
    physics: replacedOnce(physics, 'let ws = length(wind);', `${seaFlowAt('seaFlow')}  let ws = length(wind - seaFlow);`),
    pblDiagnose: replacedOnce(pblDiagnose, 'let speed = length(bottomWind);', `${seaFlowAt('seaFlow')}  let speed = length(bottomWind - seaFlow);`),
    mixMomentum: [
      ['let u = IN[S_U + k * E + e];', 'let u = IN[S_U + k * E + e] + select(0.0, lower * PH[PH_UO + e], k == K - 1);'],
      ['share += dt * surfaceDrag * here * here;', 'share += dt * surfaceDrag * (here - PH[PH_UO + e]) * (here - PH[PH_UO + e]);'],
      ['PH[PH_STRESS + e] = surfaceDrag * rhs[n - 1];', 'PH[PH_STRESS + e] = surfaceDrag * (rhs[n - 1] - PH[PH_UO + e]);'],
      ['  if (total > 0.0) {', '  loss -= 2.0 * dt * surfaceDrag * (rhs[n - 1] - PH[PH_UO + e]) * PH[PH_UO + e];\n  if (total > 0.0) {'],
    ].reduce((body, [from, to]) => replacedOnce(body, from, to), mixMomentum),
  };
}
const VIRTUAL_DENSITY = [
  ['\n  let rho = pi * LV[L_SM + K - 1] / (RGAS * airT);', '\n  let rho = pi * LV[L_SM + K - 1] / (RGAS * airT * (1.0 + VIRT * IN[S_Q + bottom]));', ['physicsSurface', 'column', 'columnLast']],
  ['\n    let rho = pi * LV[L_SM + K - 1] / (RGAS * airT);', '\n    let rho = pi * LV[L_SM + K - 1] / (RGAS * airT * (1.0 + VIRT * IN[S_Q + bottom]));', ['physics']],
  ['PH[PH_SDRAG + i] = blDensity(K - 1, i, pi) * ', 'PH[PH_SDRAG + i] = blDensity(K - 1, i, pi) / (1.0 + VIRT * IN[S_Q + (K - 1) * C + i]) * ', ['pblDiagnose']],
  ['let rho = blDensity(K - 1, i, pi); let exchange', 'let rho = blDensity(K - 1, i, pi) / (1.0 + VIRT * IN[S_Q + (K - 1) * C + i]); let exchange', ['pblDiagnose']],
  ['let density = surfaceP / (RGAS * surfaceT);', 'let density = surfaceP / (RGAS * surfaceT * (1.0 + VIRT * IN[S_Q + bottom * C + i]));', ['adjustMix', 'adjustPlume', 'adjustRain']],
  ['FOG_VMAX * pressure / (RGAS * temperature))', 'FOG_VMAX * pressure / (RGAS * temperature * (1.0 + VIRT * IN[S_Q + idx])))', ['adjustRain']],
];
export function virtualDensityKernels(bodies) {
  for (const [from, , kernels] of VIRTUAL_DENSITY) for (const name of kernels) if (typeof bodies[name] === 'string' && !bodies[name].includes(from)) throw new Error(`virtualDensity: the ${name} kernel lays no surface density at ${JSON.stringify(from.trim())}`);
  const out = {};
  for (const [name, body] of Object.entries(bodies)) {
    if (typeof body !== 'string') continue;
    const text = VIRTUAL_DENSITY.reduce((t, [from, to]) => (t.includes(from) ? replacedOnce(t, from, to) : t), body);
    if (text !== body) out[name] = text;
  }
  return out;
}
const K_PROFILE_ANCHORS = [
  ['fn blNonlocal(i: i32, pi: f32, zb: f32, h: f32, scale: f32, buoyancy: f32, friction: f32) {\n  if (!(buoyancy > 0.0) || !(h > 0.0)) { return; }\n',
    'fn blNonlocal(i: i32, pi: f32, zb: f32, depthAbove: f32, scale: f32, buoyancy: f32, friction: f32, lift: f32) {\n  if (!(buoyancy > 0.0) || !(depthAbove > 0.0)) { return; }\n  let h = depthAbove + lift;\n'],
  ['    let z = blInterface(k, i, zb);\n    if (z > 0.1 * h && z < h) { PH[PH_CG', '    let z = blInterface(k, i, zb) + lift;\n    if (z > 0.1 * h && z < h) { PH[PH_CG'],
  ['  if (STABILITY && buoyancy > 0.0 && h > 0.0) { scale = friction * pow(1.0 - 15.0 * max(-2.0, -0.1 * h * KARMAN', '  let lift = blLift(i); let hp = h + lift;\n  if (STABILITY && buoyancy > 0.0 && h > 0.0) { scale = friction * pow(1.0 - 15.0 * max(-2.0, -0.1 * hp * KARMAN'],
  ['  if (BL_HB && STABILITY && buoyancy > 0.0 && h > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * h, 1.0 / 3.0); prandtl = blPrandtl(h,', '  if (BL_HB && STABILITY && buoyancy > 0.0 && h > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * hp, 1.0 / 3.0); prandtl = blPrandtl(hp,'],
  ['    if (z < h) { diffusivity += KARMAN * scale * z * (1.0 - z / h) * (1.0 - z / h); }', '    if (z < h) { diffusivity += blProfile(z + lift, hp, scale, buoyancy, friction); }'],
  ['  if (STABILITY && buoyancy > 0.0) { scale = friction * pow(1.0 - 15.0 * max(-2.0, -0.1 * h * KARMAN', '  let lift = blLift(i); let hp = h + lift;\n  if (STABILITY && buoyancy > 0.0) { scale = friction * pow(1.0 - 15.0 * max(-2.0, -0.1 * hp * KARMAN'],
  ['  if (BL_HB && STABILITY && buoyancy > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * h, 1.0 / 3.0); prandtl = blPrandtl(h,', '  if (BL_HB && STABILITY && buoyancy > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * hp, 1.0 / 3.0); prandtl = blPrandtl(hp,'],
  ['    let diffusivity = KARMAN * scale * z * (1.0 - z / h) * (1.0 - z / h);', '    let diffusivity = blProfile(z + lift, hp, scale, buoyancy, friction);'],
];
function kProfile(body, { profileHeight, stableProfile, prandtlCoefficient }) {
  const calls = body.split('blNonlocal(i, pi, zb, h, scale / prandtl, buoyancy, friction); }');
  if (calls.length !== 3) throw new Error('pblDiagnose kernel text moved: the countergradient is not laid twice');
  const helpers = `fn blLift(i: i32) -> f32 { ${profileHeight === 'ground' ? 'let base = (K - 1) * C + i; return CP * D[D_THV + base] * (pow(IN[S_PI + i] / P0, KAPPA) * LV[L_CL + K - 1] - D[D_EXM + base]) / GRAV;' : 'return 0.0;'} }
fn blProfile(z: f32, h: f32, scale: f32, buoyancy: f32, friction: f32) -> f32 {
  let diffusivity = KARMAN * scale * z * (1.0 - z / h) * (1.0 - z / h);${stableProfile === 'holtslagBoville' ? `
  if (!STABILITY || !(buoyancy < 0.0) || !(friction > 0.0)) { return diffusivity; }
  let zeta = -KARMAN * z * buoyancy / (friction * friction * friction);
  return diffusivity / select(5.0 + zeta, 1.0 + 5.0 * zeta, zeta <= 1.0);` : `
  return diffusivity;`}
}
`;
  return [...K_PROFILE_ANCHORS, ['fn blPrandtl(', `${helpers}fn blPrandtl(`], ['+ 7.2 * KARMAN * 0.1 * pow(buoyancy * h, 1.0 / 3.0) / mixed;', `+ ${Number(prandtlCoefficient).toExponential(9)} * KARMAN * 0.1 * pow(buoyancy * h, 1.0 / 3.0) / mixed;`]]
    .reduce((text, [from, to]) => replacedOnce(text, from, to), calls.join('blNonlocal(i, pi, zb, h, scale / prandtl, buoyancy, friction, lift); }'));
}
function momentumPrandtlProfile(body, lifted) {
  const d = lifted ? 'hp' : 'h';
  const helper = 'fn blNeutralPrandtl(h: f32, buoyancy: f32, friction: f32) -> f32 {\n  return pow(1.0 + 1.5 * KARMAN * buoyancy * h / (friction * friction * friction), -1.0 / 6.0);\n}\n';
  return [
    ['fn blPrandtl(', `${helper}fn blPrandtl(`],
    ['return pow(1.0 + 1.5 * KARMAN * buoyancy * h / (friction * friction * friction), -1.0 / 6.0) + ', 'return blNeutralPrandtl(h, buoyancy, friction) + '],
    [`var prandtl = 1.0;\n  if (BL_HB && STABILITY && buoyancy > 0.0 && h > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * ${d}, 1.0 / 3.0); prandtl = blPrandtl(${d}, buoyancy, friction, scale); }`,
      `var prandtl = 1.0; var mScale = 1.0;\n  if (BL_HB && STABILITY && buoyancy > 0.0 && h > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * ${d}, 1.0 / 3.0); prandtl = blPrandtl(${d}, buoyancy, friction, scale); mScale = blNeutralPrandtl(${d}, buoyancy, friction) / prandtl; }`],
    ['    if (BL_HB && z < h) { PH[PH_MIXH + k * C + i] = 0.5 * (blDensity(k, i, pi) + blDensity(k + 1, i, pi)) * diffusivity * (1.0 / prandtl - 1.0) / (blHeight(k, i) - blHeight(k + 1, i)); }',
      '    if (BL_HB && z < h) { PH[PH_MIXH + k * C + i] = 0.5 * (blDensity(k, i, pi) + blDensity(k + 1, i, pi)) * diffusivity * (1.0 / prandtl - mScale) / (blHeight(k, i) - blHeight(k + 1, i)); }\n    diffusivity *= mScale;'],
    [`var prandtl = 1.0;\n  if (BL_HB && STABILITY && buoyancy > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * ${d}, 1.0 / 3.0); prandtl = blPrandtl(${d}, buoyancy, friction, scale); }`,
      `var prandtl = 1.0; var mScale = 1.0;\n  if (BL_HB && STABILITY && buoyancy > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * ${d}, 1.0 / 3.0); prandtl = blPrandtl(${d}, buoyancy, friction, scale); mScale = blNeutralPrandtl(${d}, buoyancy, friction) / prandtl; }`],
    ['    PH[PH_MIX + idx] = 0.5 * (rhoAbove + rhoBelow) * diffusivity / (zAbove - zBelow);\n    if (BL_HB) { PH[PH_MIXH + idx] = PH[PH_MIX + idx] * (1.0 / prandtl - 1.0); }',
      '    let baseMixing = 0.5 * (rhoAbove + rhoBelow) * diffusivity / (zAbove - zBelow);\n    PH[PH_MIX + idx] = baseMixing * mScale;\n    if (BL_HB) { PH[PH_MIXH + idx] = baseMixing * (1.0 / prandtl - mScale); }'],
  ].reduce((text, [from, to]) => replacedOnce(text, from, to), body);
}
export function boundaryLayerDiagnosis(body, { diagnoseFirst = DIAGNOSE_FIRST, surfaceExcess = 0, profileHeight = 'ground', stableProfile = 'holtslagBoville', prandtlCoefficient = 7.2, momentumPrandtl = false } = {}) {
  if (typeof diagnoseFirst !== 'boolean') throw new Error(`boundaryLayer.diagnoseFirst is true or false, not ${JSON.stringify(diagnoseFirst)}`);
  if (!(surfaceExcess >= 0)) throw new Error(`surfaceExcess must be 0 or more, not ${surfaceExcess}`);
  if (profileHeight !== 'midpoint' && profileHeight !== 'ground') throw new Error(`profileHeight must be 'midpoint' or 'ground', not ${profileHeight}`);
  if (stableProfile !== 'flat' && stableProfile !== 'holtslagBoville') throw new Error(`stableProfile must be 'flat' or 'holtslagBoville', not ${stableProfile}`);
  if (!(prandtlCoefficient >= 0)) throw new Error(`prandtlCoefficient must be 0 or more, not ${prandtlCoefficient}`);
  if (typeof momentumPrandtl !== 'boolean') throw new Error(`boundaryLayer.momentumPrandtl is true or false, not ${JSON.stringify(momentumPrandtl)}`);
  if (!body.includes(PBL_MAIN) || !body.includes(PBL_DEPTH)) throw new Error('pblDiagnose kernel text moved');
  const lifted = profileHeight !== 'midpoint' || stableProfile !== 'flat' || prandtlCoefficient !== 7.2;
  let out = lifted ? kProfile(body, { profileHeight, stableProfile, prandtlCoefficient }) : body;
  if (momentumPrandtl) out = momentumPrandtlProfile(out, lifted);
  if (surfaceExcess > 0) out = out.replace(PBL_MAIN, `${pblExcess(Number(surfaceExcess).toExponential(9))}${PBL_MAIN}`).replace(PBL_DEPTH, `  depth = blExcessDepth(i, pi, depth, zb, friction, speed, bottomWind);\n${PBL_DEPTH}`);
  if (diagnoseFirst) out = out.replace(PBL_MAIN, 'fn blColumn(i: i32) {\n') + PBL_FIRST;
  if (out.includes('D_EXL')) throw new Error('pblDiagnose reads D_EXL, which holds the last RK stage\'s exner, not the step\'s: take it from the current π');
  return out;
}
export const ADJUST_KERNELS = ['adjustMix', 'adjustPlume', 'adjustRain'];

const CLOUD_ICE_RAIN = [
  ['var fogged = 0.0;', 'var fogged = 0.0; var depCoverAbove = 0.0; var dzTop = 0.0;'],
  [`    let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
`, `    let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
    let depT = IN[S_TH + idx] * D[D_EXM + idx]; let depP = pi * LV[L_SM + k];
    var depCover = 0.0;
    if (IN[S_QC + idx] > 0.0) { depCover = uniformCover(IN[S_QC + idx], uniformWidth(cloudSat(depT, depP), depP, pi)); }
    if (depCoverAbove < DEP_TOP_COVER && depCover >= DEP_TOP_COVER) { dzTop = 0.0; } else { dzTop += RGAS * depT * LV[L_DS + k] / (GRAV * LV[L_SM + k]); }
    depCoverAbove = depCover;
`],
  [`        let melted = descending * clamp((IN[S_TH + idx] * D[D_EXM + idx] - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
        IN[S_QC + idx] += (descending - melted) / mass;
        rained += melted;
`, `        let melted = select(0.0, descending, IN[S_TH + idx] * D[D_EXM + idx] >= LIQUID_T);
        IN[S_QC + idx] += (descending - melted) / mass;
        PH[PH_CICE + idx] += (descending - melted) / mass;
        rained += melted;
`],
  [`      liquid = IN[S_QC + idx];
      if (liquid > 0.0) {
        let temperature = IN[S_TH + idx] * D[D_EXM + idx]; let pressure = pi * LV[L_SM + k];
        let share = clamp((temperature - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
        let iceWater = (1.0 - share) * liquid;
        let total = liquid;
        liquid = share * total;
        if (iceWater > 0.0) {
          let cover = max(CLEAR_AIR, uniformCover(total, uniformWidth(cloudSat(temperature, pressure), pressure, pi)));
          let speed = FALL_C * pow(pressure / (RGAS * temperature) * iceWater / cover, FALL_EXP);
          let courant = speed * dt * LV[L_SM + k] * GRAV / (RGAS * temperature * LV[L_DS + k]);
          let leaving = iceWater * courant / (1.0 + courant);
          IN[S_QC + idx] = total - leaving;
          descending = leaving * mass;
          moved = true;
        }
      }
    }
`, `      liquid = IN[S_QC + idx];
      if (liquid > 0.0) {
        let temperature = IN[S_TH + idx] * D[D_EXM + idx]; let pressure = pi * LV[L_SM + k];
        let share = clamp((temperature - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
        let total = liquid;
        let cover = max(CLEAR_AIR, uniformCover(total, uniformWidth(cloudSat(temperature, pressure), pressure, pi)));
        var iceWater = 0.0;
        if (share <= 0.0) { iceWater = total; } else if (share < 1.0) { iceWater = min(max(0.0, PH[PH_CICE + idx]), total); }
        if (share > 0.0 && share < 1.0 && total > iceWater) { iceWater += deposition(temperature, pressure, iceWater, total - iceWater, cover, dt, dzTop, depInpScale(i, idx, temperature, pressure)); }
        if (iceWater > 0.0) {
          let speed = FALL_C * pow(pressure / (RGAS * temperature) * iceWater / cover, FALL_EXP);
          let courant = speed * dt * LV[L_SM + k] * GRAV / (RGAS * temperature * LV[L_DS + k]);
          let leaving = iceWater * courant / (1.0 + courant);
          IN[S_QC + idx] = total - leaving;
          iceWater -= leaving;
          descending = leaving * mass;
          moved = true;
        }
        liquid = max(0.0, IN[S_QC + idx] - iceWater);
        PH[PH_CICE + idx] = iceWater;
      } else { PH[PH_CICE + idx] = 0.0; }
    }
`],
  [`    if (IN[off + bottom * C + i] < 0.0) { IN[off + bottom * C + i] = 0.0; }
  }
`, `    if (IN[off + bottom * C + i] < 0.0) { IN[off + bottom * C + i] = 0.0; }
  }
  for (var k = 0; k < K; k++) {
    let idx = k * C + i; let water = IN[S_QC + idx]; let temperature = IN[S_TH + idx] * D[D_EXM + idx];
    var glaciated = 0.0;
    if (water > CLEAR_AIR) { glaciated = select(select(min(1.0, min(max(0.0, PH[PH_CICE + idx]), water) / water), 0.0, temperature >= LIQUID_T), 1.0, temperature <= ICE_T); }
    PH[PH_CICE + idx] = glaciated;
  }
`],
];
const CLOUD_ICE_ABOVE = [`      iceAbove = condensate > 0.0 && IN[S_TH + idx] * D[D_EXM + idx] < LIQUID_T;
`, `      iceAbove = condensate > 0.0 && IN[S_TH + idx] * D[D_EXM + idx] < LIQUID_T && (IN[S_TH + idx] * D[D_EXM + idx] <= ICE_T || PH[PH_CICE + idx] > 0.0);
`];
const CLOUD_ICE_MIX_FN = `fn mixCloudIce(i: i32, pi: f32, dt: f32) {
  var upper: array<f32, K>; var lower: array<f32, K>; var rhs: array<f32, K>;
  let n = K - KTOP;
  for (var j = 0; j < n; j++) {
    let k = KTOP + j;
    let mass = pi * LV[L_DS + k] / GRAV;
    upper[j] = select(0.0, dt * PH[PH_MIXS + (k - 1) * C + i] / mass, j > 0);
    lower[j] = select(0.0, dt * PH[PH_MIXS + k * C + i] / mass, k < K - 1);
    rhs[j] = PH[PH_CICE + k * C + i];
  }
  ${thomasSolve('upper', 'lower', 'rhs')}
  for (var j = 0; j < n; j++) {
    let k = KTOP + j;
    if ((j > 0 && PH[PH_MIXS + (k - 1) * C + i] > 0.0) || (k < K - 1 && PH[PH_MIXS + k * C + i] > 0.0)) {
      PH[PH_CICE + k * C + i] = rhs[j];
    }
  }
}
`;
const CLOUD_ICE_MIX = [`  var mixes = false;
  for (var k = KTOP; k < K - 1; k++) { if (PH[PH_MIX + k * C + i] > 0.0) { mixes = true; } }
  if (mixes) {
    if (MOIST_BL) { mixConserved(i, pi, dt, true); }
    else { mixConserved(i, pi, dt, false); mixField(S_Q, i, pi, dt); mixField(S_QC, i, pi, dt); }
  }
`, `  for (var k = 0; k < K; k++) { let idx = k * C + i; PH[PH_CICE + idx] = PH[PH_CICE + idx] * max(0.0, IN[S_QC + idx]); }
  var mixes = false;
  for (var k = KTOP; k < K - 1; k++) { if (PH[PH_MIX + k * C + i] > 0.0) { mixes = true; } }
  if (mixes) {
    if (MOIST_BL) { mixConserved(i, pi, dt, true); }
    else { mixConserved(i, pi, dt, false); mixField(S_Q, i, pi, dt); mixField(S_QC, i, pi, dt); }
    mixCloudIce(i, pi, dt);
  }
`];
const DEPOSITION_INP_WGSL = (phys = {}) => {
  const scaling = phys.depositionScaling ?? 'fixed';
  const scale = phys.depositionInpScale ?? 1;
  if (scaling !== 'fixed' && scaling !== 'aerosol') throw new Error(`depositionScaling must be 'fixed' or 'aerosol', not ${scaling}`);
  if (!(Number.isFinite(scale) && scale > 0)) throw new Error(`depositionInpScale must be a positive finite number, not ${scale}`);
  if (scaling === 'aerosol' && phys.aerosol === 'prognostic') {
    return `fn depInpScale(i: i32, idx: i32, temperature: f32, pressure: f32) -> f32 {
  let rho = pressure / (RGAS * temperature);
  let ext = rho * (${wgslFloat(DEPOSITION_INP.dustWeight)} * max(0.0, PH[PH_DUST + idx]) + ${wgslFloat(DEPOSITION_INP.bioWeight)} * max(0.0, PH[PH_BIO + idx]) + ${wgslFloat(DEPOSITION_INP.smokeWeight)} * max(0.0, PH[PH_SMOKE + idx]));
  return clamp(${wgslFloat(scale)} * ext / ${wgslFloat(DEPOSITION_INP.ref)}, ${wgslFloat(DEPOSITION_INP.floor)}, ${wgslFloat(DEPOSITION_INP.cap)});
}
`;
  }
  if (scaling === 'aerosol' && phys.aerosol === 'mac') {
    return `fn depInpScale(i: i32, idx: i32, temperature: f32, pressure: f32) -> f32 {
  let raw = macField(0, i) + 10.0 * macField(1, i) * max(0.0, macField(3, i) - ${wgslFloat(SALT_ABSORPTION_FLOOR)});
  return clamp(${wgslFloat(scale)} * raw / ${wgslFloat(DEPOSITION_INP.macRef)}, ${wgslFloat(DEPOSITION_INP.floor)}, ${wgslFloat(DEPOSITION_INP.cap)});
}
`;
  }
  return `fn depInpScale(i: i32, idx: i32, temperature: f32, pressure: f32) -> f32 { return ${wgslFloat(scale)}; }\n`;
};
const DEPOSITION_WGSL = (d, phys) => `const DEP_NUCLEI: f32 = ${d.nuclei}; const DEP_SEED: f32 = ${d.initialMass}; const DEP_ICE_ROOT: f32 = ${Math.cbrt(d.iceDensity)}; const DEP_KA: f32 = ${d.conductivity}; const DEP_CHI: f32 = ${d.diffusivity};
const DEP_TOP_RATE: f32 = ${d.topRate}; const DEP_TOP_DEPTH: f32 = ${d.topDepth}; const DEP_TOP_COVER: f32 = ${d.topCover}; const DEP_ACTIVE: f32 = ${d.activeNuclei};
${DEPOSITION_INP_WGSL(phys)}fn deposition(T: f32, p: f32, ice: f32, liquid: f32, cover: f32, dt: f32, topDistance: f32, inpScale: f32) -> f32 {
  let icePressure = 611.21 * exp(22.587 * (T - 273.16) / (T + 0.7));
  let excess = (esat(T) - icePressure) / icePressure;
  let nuclei = DEP_NUCLEI * inpScale * exp(12.96 * excess - 0.639);
  let density = p / (RGAS * T);
  let sublimation = LHEAT + LFUSION;
  let conduction = sublimation / (DEP_KA * T) * (sublimation / (RVAP * T) - 1.0);
  let diffusion = RVAP * T * p / (DEP_CHI * icePressure);
  let rate = 7.8 * pow(nuclei / density, 2.0 / 3.0) * excess / (DEP_ICE_ROOT * (conduction + diffusion));
  let seed = max(ice / cover, DEP_SEED * nuclei / density);
  let grown = pow(2.0 / 3.0 * rate * dt + pow(seed, 2.0 / 3.0), 1.5);
  let nucleated = min(nuclei / DEP_ACTIVE, 1.0);
  return min(nucleated + (1.0 - nucleated) * (DEP_TOP_RATE + topDistance / DEP_TOP_DEPTH), 1.0) * min(max(0.0, cover * (grown - seed)), liquid);
}
`;
function patchOnce(text, [from, to], kernel) {
  const at = text.indexOf(from);
  if (at < 0 || text.indexOf(from, at + 1) >= 0) throw new Error(`an iceDeposition anchor is not in the ${kernel} kernel exactly once`);
  return text.slice(0, at) + to + text.slice(at + from.length);
}
export function freezingIceFallRain(body) {
  return patchOnce(body, [
    '        let melted = descending * clamp((IN[S_TH + idx] * D[D_EXM + idx] - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);',
    '        let melted = select(0.0, descending, IN[S_TH + idx] * D[D_EXM + idx] >= LIQUID_T);',
  ], 'adjustRain');
}
export function cloudIceRain(body, phys = {}) {
  const rained = CLOUD_ICE_RAIN.reduce((text, pair) => patchOnce(text, pair, 'adjustRain'), body);
  return DEPOSITION_WGSL(DEPOSITION, phys) + (rained.includes('var iceAbove = false;') ? patchOnce(rained, CLOUD_ICE_ABOVE, 'adjustRain') : rained);
}
const CIRRUS_FALL_WGSL = `fn cirrusFallScale(T: f32) -> f32 {
  if (T >= ICE_T) { return 1.0; }
  let c = clamp(T - 273.15, -60.0, -20.0);
  let cRef = clamp(ICE_T - 273.15, -60.0, -20.0);
  let de = 326.3 + c * (12.42 + c * (0.197 + c * 0.0012));
  let deRef = 326.3 + cRef * (12.42 + cRef * (0.197 + cRef * 0.0012));
  return max(${CIRRUS_FALL_FLOOR}, de / deRef);
}
`;
export function cirrusFallRain(body) {
  return CIRRUS_FALL_WGSL + patchOnce(body, [
    '          let speed = FALL_C * pow(pressure / (RGAS * temperature) * iceWater / cover, FALL_EXP);',
    '          let speed = FALL_C * pow(pressure / (RGAS * temperature) * iceWater / cover, FALL_EXP) * cirrusFallScale(temperature);',
  ], 'adjustRain');
}
export function sundqvistRain(body) {
  const bfAnchor = '    let converted = min(liquid, excess * (1.0 - exp(-AUTO_R * bergeron * dt)) + liquid * (1.0 - exp(-bergeron * dt / lifetime)));';
  if (body.includes(bfAnchor)) {
    return patchOnce(body, [
      bfAnchor,
      `    let sqP = pi * LV[L_SM + k];
    let sqF = max(CLEAR_AIR, uniformCover(qc, uniformWidth(cloudSat(temperature, sqP), sqP, pi)));
    let sqR = liquid / (sqF * ${SUNDQVIST_LCRIT});
    let sqRate = (bergeron / lifetime) * (1.0 - exp(-(sqR * sqR)));
    let converted = min(liquid, excess * (1.0 - exp(-AUTO_R * bergeron * dt)) + liquid * (1.0 - exp(-sqRate * dt)));`,
    ], 'adjustRain');
  }
  return patchOnce(body, [
    '    let converted = min(liquid, excess * (1.0 - exp(-AUTO_R * dt)) + liquid * (1.0 - exp(-dt / lifetime)));',
    `    let sqT = IN[S_TH + idx] * D[D_EXM + idx];
    let sqP = pi * LV[L_SM + k];
    let sqF = max(CLEAR_AIR, uniformCover(qc, uniformWidth(cloudSat(sqT, sqP), sqP, pi)));
    let sqR = liquid / (sqF * ${SUNDQVIST_LCRIT});
    let sqRate = (1.0 / lifetime) * (1.0 - exp(-(sqR * sqR)));
    let converted = min(liquid, excess * (1.0 - exp(-AUTO_R * dt)) + liquid * (1.0 - exp(-sqRate * dt)));`,
  ], 'adjustRain');
}
export function cloudIceMix(body) { return CLOUD_ICE_MIX_FN + patchOnce(body, CLOUD_ICE_MIX, 'adjustMix'); }
export function cloudIcePlume(body, ramp = true) {
  const head = 'fn saturateColumn(i: i32, pi: f32) {\n', update = '    IN[S_Q + idx] -= change; IN[S_QC + idx] += change;';
  const start = body.indexOf(head), close = body.indexOf('\n}\n', start), source = body.slice(start, close + 3);
  if (start < 0 || close < 0 || body.indexOf(head, start + 1) >= 0 || source.split(update).length !== 2) throw new Error('the saturation pass is not in the adjustPlume kernel exactly once');
  const detrained = source.replace(head, 'fn saturateDetrained(i: i32, pi: f32) {\n').replace(update, `    if (change > 0.0) { PH[PH_CICE + idx] = min(max(0.0, PH[PH_CICE + idx]), IN[S_QC + idx])${ramp ? ' + (1.0 - clamp((temperature - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0)) * change' : ''}; }\n${update}`);
  const live = patchOnce(body.slice(0, close + 3) + detrained + body.slice(close + 3), ['  if (PH[PH_CUMF + i] > 0.0) { saturateColumn(i, pi); }\n', '  if (PH[PH_CUMF + i] > 0.0) { saturateDetrained(i, pi); }\n'], 'adjustPlume');
  return patchOnce(live, ['  saturateOutOfLine(i, pi, dt);\n', '  saturateOutOfLine(i, pi, dt);\n  if (dt < 0.0) { saturateDetrained(i, pi); saturateDetrained(i, pi + 1.0); }\n'], 'adjustPlume');
}
const BERGERON_RAIN = [
  ['    let excess = max(0.0, liquid - AUTO_T);\n', `    let temperature = IN[S_TH + idx] * D[D_EXM + idx];
    var bergeron = 1.0;
    if (temperature < SQ_BF) { bergeron = 1.0 + 0.5 * sqrt(min(SQ_BF - temperature, SQ_BF - SQ_ICE)); }
    let excess = max(0.0, liquid - AUTO_T / bergeron);\n`],
  ['exp(-AUTO_R * dt)) + liquid * (1.0 - exp(-dt / lifetime))', 'exp(-AUTO_R * bergeron * dt)) + liquid * (1.0 - exp(-bergeron * dt / lifetime))'],
];

const wgslFloat = (x) => (Number.isInteger(x) ? x.toFixed(1) : String(x));
const MID_LEVEL_PLUME = [
  ['  if (!typed) { return cumulusColumn(i, pi, dt); }\n', `  var middle = false; var midBuoyancy = 0.0; var midLoad = 0.0;
  if (!typed) {
    let shallowRain = cumulusColumn(i, pi, dt);
    if (PH[PH_CUMF + i] > 0.0 || (SC_SWITCH && cloudBaseFound(i, pi) && stratocumulusTopped(i, pi))) { return shallowRain; }
    let b = bottom * C + i; let ground = (D[D_GEO + b] + LV[L_GABS + bottom] - CP * D[D_THV + b] * (D[D_EXL + b] - D[D_EXM + b])) / GRAV;
    var kb = -1;
    for (var k = bottom - 1; k > 1; k--) {
      if (!(plumeZ(i, k) - ground < MID_HEIGHT)) { break; }
      if (!(D[D_OMG + k * C + i] < 0.0 && max(0.0, IN[S_Q + k * C + i]) > MID_RH * cloudSat(plumeT(i, k), layerP(pi, k)).x)) { continue; }
      let midEnv = plumeEnv(i, k);
      let midLcl = condensationLevel((midEnv.x - GRAV * plumeZ(i, k)) / CP, midEnv.y, layerP(pi, k));
      if (!(midLcl.y > pi * LV[L_SL + 0])) { continue; }
      let midZh = upperInterface(i, k); let midPh = pi * LV[L_SU + k]; let midQsAbove = qsat(plumeT(i, k - 1), layerP(pi, k - 1));
      let midTh = saturatedTemperature(max(CP * plumeT(i, k - 1) + GRAV * plumeZ(i, k - 1), CP * plumeT(i, k) + GRAV * plumeZ(i, k)) - GRAV * midZh + LHEAT * midQsAbove, midPh, plumeT(i, k - 1));
      let midFirst = plumeState(midEnv.x, midEnv.y, midZh, midPh, 0.0);
      let midTop = midFirst.x * (1.0 + PARCEL_VIRT * (midEnv.y - midFirst.y)) - midTh * (1.0 + PARCEL_VIRT * max(0.0, min(max(0.0, IN[S_Q + (k - 1) * C + i]), midQsAbove) + qsat(midTh, midPh) - midQsAbove));
      if (midFirst.y > 0.0 && midTop > -MID_BUOYANCY) { kb = k; lcl = midLcl; midBuoyancy = midTop; midLoad = midFirst.y; break; }
    }
    if (kb < 0) { return shallowRain; }
    let env = plumeEnv(i, kb);
    source = kb; sourceBottom = kb; mass = layerDp(pi, kb); sourceS = env.x; sourceQ = env.y; rooted = false; middle = true;
  }
`],
  ['  var rainAbove = 0.0; var rainOne = 0.0;\n  plumeS[source] = s; plumeQ[source] = w;\n', '  var rainAbove = 0.0; var rainOne = 0.0;\n  plumeS[source] = s; plumeQ[source] = w;\n  var midBase = 0.0; var midFluxIn = 1.0; var midB = midBuoyancy; var midCarried = midLoad; var midQsBelow = 0.0; var midQsSource = 1.0; var midRhSource = 0.0; var midDzSource = 0.0; var midOrganized = false;\n  if (middle) {\n    let mb = bottom * C + i; let midGround = (D[D_GEO + mb] + LV[L_GABS + bottom] - CP * D[D_THV + mb] * (D[D_EXL + mb] - D[D_EXM + mb])) / GRAV;\n    midBase = min(min(open * max(0.0, max(-D[D_OMG + source * C + i] / GRAV, (PH[PH_SH + i] + LHEAT * PH[PH_EVAP + i]) / (GRAV * (upperInterface(i, source) - midGround)))), CU_LOSS * mass / (GRAV * dt)), MID_CFL * layerDp(pi, source - 1) / (GRAV * dt));\n    midQsSource = cloudSat(plumeT(i, source), layerP(pi, source)).x; midRhSource = min(1.0, max(0.0, IN[S_Q + source * C + i]) / midQsSource); midDzSource = upperInterface(i, source) - upperInterface(i, source + 1);\n  }\n'],
  ['epsilon = IFS_EPS * (IFS_RH - rh) * ratio * ratio * ratio; }\n', 'epsilon = IFS_EPS * (IFS_RH - rh) * ratio * ratio * ratio; }\n      if (middle) {\n        epsilon = 0.0;\n        if (mixes && k > 0) {\n          if (k == base - 1) { epsilon = MID_FE * min(MID_CAP, IFS_EPS * (MID_BASE_RH - midRhSource) * midDzSource) / depth; }\n          else if (midB > -MID_GATE) { let midRatio = min(1.0, midQsBelow / midQsSource); epsilon = MID_FE * min(MID_CAP, IFS_EPS * (IFS_RH - rh) * depth * midRatio * midRatio * midRatio) / depth; }\n        }\n        detrained = select(0.0, epsilon * (IFS_DRH - rh), mixes);\n        let midInflow = midBase * midFluxIn;\n        if (mixes && k > 0 && midInflow > 0.0) {\n          let midLimit = log(MID_CFL * layerDp(pi, k - 1) / (GRAV * dt) / midInflow); let midNet = (epsilon - detrained) * depth;\n          if (midNet > midLimit) { epsilon -= max(0.0, midNet - midLimit - max(0.0, -midLimit)) / depth; detrained = epsilon - midLimit / depth; }\n        }\n        midQsBelow = qsk;\n      }\n'],
  ['    if (mixes) {\n      if (k == 0) { top = k; if (neutral == k + 1) { aboveB = buoyancy; } break; }\n      let x = 2.0 * mixing * depth;\n      w2 = w2 * exp(-x) + 2.0 * PL_ACC * buoyancy * depth * select(1.0, relaxedFraction(x) / x, x > 0.0);\n      if (!(w2 > 0.0)) { top = k; if (neutral == k + 1) { aboveB = buoyancy; } break; }\n', '    var midLift = buoyancy; var midEnded = false;\n    if (middle && mixes && k > 0) {\n      let topFull = exp(-epsilon * depth); let topS = env.x + (s - env.x) * topFull; let topQ = env.y + (w - env.y) * topFull; let topP = pi * LV[L_SU + k];\n      var topAt = vec3<f32>(0.0, 0.0, 0.0);\n      if (PL_MIXED) { topAt = frozenState(topS, topQ, upper, topP, guess); } else { let topLiquid = plumeState(topS, topQ, upper, topP, guess); topAt = vec3<f32>(topLiquid, 0.0); }\n      midEnded = !(topAt.y > topFull * midCarried + (1.0 - topFull) * cloud);\n      let topRising = topAt.x * (1.0 + PARCEL_VIRT * (topQ - topAt.y) - CU_LOADING * midCarried);\n      let topQsAbove = qsat(plumeT(i, k - 1), layerP(pi, k - 1));\n      var topTh = saturatedTemperature(max(CP * plumeT(i, k - 1) + GRAV * plumeZ(i, k - 1), CP * Tk + GRAV * zk) - GRAV * upper + LHEAT * topQsAbove, topP, plumeT(i, k - 1));\n      var topQh = max(0.0, min(max(0.0, IN[S_Q + (k - 1) * C + i]), topQsAbove) + qsat(topTh, topP) - topQsAbove);\n      var topB = topRising - topTh * (1.0 + PARCEL_VIRT * topQh);\n      if (topB < -MID_FALLBACK) { topTh = 0.5 * (Tk + plumeT(i, k - 1)); topQh = 0.5 * (air + max(0.0, IN[S_Q + (k - 1) * C + i])); topB = topRising - topTh * (1.0 + PARCEL_VIRT * topQh); }\n      midOrganized = topB + midB < 0.0;\n      midLift = GRAV * 0.5 * (topB + midB) / (topTh * (1.0 + PARCEL_VIRT * topQh));\n      midEnded = midEnded || (topB <= -MID_OVERSHOOT && plumeT(i, k - 1) - Tk >= -MID_LAPSE * (plumeZ(i, k - 1) - zk));\n      midB = topB;\n    }\n    if (mixes) {\n      if (k == 0) { top = k; if (neutral == k + 1) { aboveB = buoyancy; } break; }\n      let x = 2.0 * mixing * depth;\n      w2 = w2 * exp(-x) + 2.0 * PL_ACC * midLift * depth * select(1.0, relaxedFraction(x) / x, x > 0.0);\n      if (midEnded || !(w2 > 0.0)) { top = k; if (neutral == k + 1) { aboveB = buoyancy; } break; }\n'],
  ['      if (fallen > 0.0) {\n        w -= fallen; s += LHEAT * fallen; fallout = fallen;\n', '      if (middle) { midCarried = at.y - fallen; }\n      if (fallen > 0.0) {\n        w -= fallen; s += LHEAT * fallen; fallout = fallen;\n'],
  ['      if (k > 1) { rainAbove += flux[k] * fallout; } else { rainOne = flux[k] * fallout; }\n', '      if (k > 1) { rainAbove += flux[k] * fallout; } else { rainOne = flux[k] * fallout; }\n      if (middle) { midFluxIn = flux[k]; }\n'],
  ['      else if (buoyancy > 0.0) { flux[k] = flux[k + 1] * exp((epsilon - detrained) * depth); }', '      else if (select(buoyancy > 0.0, !midOrganized, middle)) { flux[k] = flux[k + 1] * exp((epsilon - detrained) * depth); }\n      else if (middle) { flux[k] = flux[k + 1] * min(exp((epsilon - detrained) * depth), epsilon * depth + (IFS_DRH - rh) * sqrt(min(1.0, speed[k] / max(MID_SPEED, speed[k + 1])))); }'],
  ['    let mixes = pi * LV[L_SL + k] <= lcl.y;\n    if (mixes && !started)', '    let mixes = middle || pi * LV[L_SL + k] <= lcl.y;\n    if (mixes && !started)'],
  ['PL_BY_DEPTH))) { return cumulusColumn(i, pi, dt); }', 'PL_BY_DEPTH))) { if (middle) { return 0.0; } return cumulusColumn(i, pi, dt); }'],
  ['  var baseFlux = min(open * max(shallowBase, gate * relaxed), CU_LOSS * mass / (GRAV * dt));\n', '  var baseFlux = min(open * max(shallowBase, gate * relaxed), CU_LOSS * mass / (GRAV * dt));\n  if (middle) { baseFlux = midBase; }\n'],
  ['if (PL_RELAXED) { return cumulusColumn(i, pi, dt); }', 'if (PL_RELAXED && !middle) { return cumulusColumn(i, pi, dt); }'],
];
const RETYPE_TEST = 'if (PL_RETYPE && cloudy && top >= 1';
const replaceOnce = (pairs, body, what) => pairs.reduce((text, [from, to]) => {
  const at = text.indexOf(from);
  if (at < 0 || text.indexOf(from, at + 1) >= 0) throw new Error(`the ${what} anchor is not in the kernel exactly once`);
  return text.slice(0, at) + to + text.slice(at + from.length);
}, body);
const RAIN_SHARE_WGSL = `fn rainShareBelow(share: f32, cover: f32, above: f32) -> f32 { return max(RAIN_FLOOR, 1.0 - (1.0 - share) * (1.0 - max(cover, above)) / (1.0 - min(above, 1.0 - 1e-6))); }
`;
const RAIN_EVAPORATION = [
  ['var fogged = 0.0;', 'var fogged = 0.0; var rainShare = 0.0; var coverAbove = 0.0; var iceAbove = false;'],
  [`    let mass = pi * LV[L_DS + k] / GRAV;
    if (rained > 0.0 && (EVAP_IN_CLOUD`, `    let mass = pi * LV[L_DS + k] / GRAV;
    var layerCover = 0.0;
    if (RAIN_OVERLAP) {
      if (!(rained > 0.0) && !(descending > 0.0) && !iceAbove) { rainShare = 0.0; }
      let condensate = IN[S_QC + idx];
      if (condensate > 0.0) {
        let pressure = pi * LV[L_SM + k];
        layerCover = uniformCover(condensate, uniformWidth(cloudSat(IN[S_TH + idx] * D[D_EXM + idx], pressure), pressure, pi));
      }
      rainShare = rainShareBelow(rainShare, layerCover, coverAbove);
      coverAbove = layerCover;
      iceAbove = condensate > 0.0 && IN[S_TH + idx] * D[D_EXM + idx] < LIQUID_T;
    }
    if (rained > 0.0 && (EVAP_IN_CLOUD`],
  [`      let evaporated = min(rained, RAIN_EVAP * deficit);
`, `      var evaporated = min(rained, RAIN_EVAP * deficit);
      if (RAIN_CEILING || RAIN_KESSLER || RAIN_CLOUDSC) {
        let gamma = LHEAT * slope / CP;
        let clear = select(RAIN_COVER, max(0.0, rainShare - layerCover), RAIN_OVERLAP);
        let rh = select(RAIN_RH, min(1.0, RAIN_RH + (1.0 - RAIN_RH) * clear / max(1e-14, 1.0 - layerCover)), RAIN_OVERLAP);
        if (RAIN_CEILING && rh < 1.0) { evaporated = min(rained, RAIN_EVAP * max(0.0, (rh * qs - IN[S_Q + idx]) / (1.0 + rh * gamma)) * mass); }
        if (RAIN_KESSLER || RAIN_CLOUDSC) {
          let rate = KE_RATE * pow(sqrt(LV[L_SM + k]) * (rained / dt) / (select(RAIN_COVER, rainShare, RAIN_OVERLAP) * KE_FLUX), KE_EXP);
          let outside = max(1e-14, 1.0 - layerCover); let clearQ = clamp((IN[S_Q + idx] - layerCover * qs) / outside, 0.0, qs);
          if (RAIN_KESSLER) { evaporated = min(evaporated, (qs - clearQ) * outside / (1.0 + gamma) * mass * relaxedFraction(clear * rate * (1.0 + gamma) * dt / outside)); }
          else { let shaft = KE_SHAFT * rate; evaporated = min(evaporated, clear * shaft * (qs - clearQ) * dt / (1.0 + shaft * dt * (1.0 + gamma)) * mass); }
        }
      }
`],
  [`      if (evaporated > 0.0) {
        rained = max(0.0, rained - evaporated);
`, `      if (evaporated > 0.0) {
        if (RAIN_OVERLAP) { rainShare = max(RAIN_FLOOR, rainShare - max(0.0, (rainShare - layerCover) * evaporated / rained)); }
        rained = max(0.0, rained - evaporated);
`],
];
export const rainEvaporationOptions = (body) => RAIN_SHARE_WGSL + replaceOnce(RAIN_EVAPORATION, body, 'rain evaporation');
const PLUME_RETYPE = [[`  if (!cloudy || top < 1 || !(PL_PARCEL ||`, `  if (PL_RETYPE && cloudy && top >= 1 && !(pi * (LV[L_SU + base] - LV[L_SU + top + 1]) > DEEP_DEPTH)) { return cumulusColumn(i, pi, dt); }
  if (!cloudy || top < 1 || !(PL_PARCEL ||`]];
export const plumeRetype = (body) => replaceOnce(PLUME_RETYPE, body, 'retype');
const SHALLOW_DEPTH_WGSL = `fn shallowSource(i: i32, pi: f32) -> vec4<f32> {
  let bottom = K - 1;
  let depth = PH[PH_DEPTH + i];
  var mass = 0.0; var energy = 0.0; var water = 0.0; var source = bottom;
  for (var k = bottom; k >= 0; k--) {
    let pk = layerP(pi, k);
    if (k < bottom && ((!(upperInterface(i, k + 1) < depth) && !(pk >= pi - CU_SOURCE)) || !(pk > SHALLOW_TOP))) { break; }
    let dpk = layerDp(pi, k); let env = plumeEnv(i, k);
    mass += dpk; energy += dpk * env.x; water += dpk * env.y; source = k;
  }
  var sourceS = energy / mass; var sourceQ = water / mass;
  if (CU_LOWEST) { let env = plumeEnv(i, bottom); sourceS = env.x; sourceQ = env.y; }
  return vec4<f32>(sourceS, sourceQ, mass, f32(source));
}
fn shallowCloudDepth(i: i32, pi: f32) -> f32 {
  let open = select(1.0, clamp((DECK_CLOSED - PH[PH_MLMGATE + i]) / (DECK_CLOSED - DECK_OPEN), 0.0, 1.0), DECK_VETO) * select(1.0, 0.0, COUPLED_VETO && PH[PH_REGIME + i] == 3.0) * select(1.0, 0.0, SC_SWITCH && cloudBaseFound(i, pi) && stratocumulusTopped(i, pi));
  if (!(open > 0.0) || !(PH[PH_BUOY + i] > 0.0)) { return 0.0; }
  let bottom = K - 1;
  let own = shallowSource(i, pi);
  let source = i32(own.w); let sourceS = own.x; let sourceQ = own.y;
  if (!(sourceQ > 0.0)) { return 0.0; }
  let lcl = condensationLevel((sourceS - GRAV * plumeZ(i, bottom)) / CP, sourceQ, layerP(pi, bottom));
  if (!(lcl.y > SHALLOW_TOP)) { return 0.0; }
  let lift = PH[PH_BUOY + i] * max(0.0, PH[PH_DEPTH + i] - plumeZ(i, bottom));
  let velocity = max(select(0.0, pow(lift, 1.0 / 3.0), lift > 0.0), CU_FRIC * PH[PH_USTAR + i]);
  if (!(velocity > 0.0)) { return 0.0; }
  var s = sourceS; var w = sourceQ; var base = 0; var guess = 0.0; var w2 = velocity * velocity; var share = 1.0; var reached = 1;
  let b = bottom * C + i; let ground = (D[D_GEO + b] + LV[L_GABS + bottom] - CP * D[D_THV + b] * (D[D_EXL + b] - D[D_EXM + b])) / GRAV;
  for (var k = source - 1; k >= 1; k--) {
    let pk = layerP(pi, k);
    let below = upperInterface(i, k + 1); let above = upperInterface(i, k);
    let mixes = pi * LV[L_SL + k] <= lcl.y;
    let zk = plumeZ(i, k); let env = plumeEnv(i, k);
    let epsilon = select(0.0, select(CU_EPS, CU_EPS_Z / max(zk - ground, 1.0), CU_BY_Z), mixes);
    let half = exp(-epsilon * (zk - below));
    let midS = env.x + (s - env.x) * half; let midQ = env.y + (w - env.y) * half;
    let mid = plumeState(midS, midQ, zk, pk, guess);
    guess = mid.x;
    let idx = k * C + i; let air = max(0.0, IN[S_Q + idx]); let cloud = max(0.0, IN[S_QC + idx]);
    let work = RGAS * (mid.x * (1.0 + PARCEL_VIRT * (midQ - mid.y) - CU_LOADING * mid.y) - plumeT(i, k) * (1.0 + PARCEL_VIRT * air - CU_LOADING * cloud)) * layerDp(pi, k) / pk;
    if (base == 0 && mid.y > 0.0) { base = k + 1; w2 = PL_W0 * PL_W0; }
    if (base == 0) {
      let rise = 2.0 * PL_DRAG * epsilon * (above - below);
      w2 = w2 * exp(-rise) + 2.0 * PL_ACC * work * select(1.0, relaxedFraction(rise) / rise, rise > 0.0);
      if (!(w2 > 0.0)) { return 0.0; }
    } else {
      if (!(work > 0.0)) {
        if (CU_KINETIC) {
          if (!(work < 0.0)) { share = 1.0; }
          else if (!(w2 > 0.0)) { share = 0.0; }
          else {
            let layer = above - below; let mixing = PL_DRAG * epsilon;
            let lift = -PL_ACC * work / layer; let y = mixing * w2 / lift;
            let reach = select(w2 / (2.0 * lift), select(y * (1.0 - 0.5 * y), log(1.0 + y), y > 1e-3) / (2.0 * mixing), mixing > 0.0);
            share = min(1.0, reach / layer);
          }
        }
        if (!(CU_CARRY && share >= 1.0)) { reached = k + 1; break; }
      }
      if (CU_KINETIC) {
        let x = 2.0 * PL_DRAG * epsilon * (above - below);
        w2 = w2 * exp(-x) + 2.0 * PL_ACC * work * select(1.0, relaxedFraction(x) / x, x > 0.0);
      }
    }
    let full = exp(-epsilon * (above - below));
    s = env.x + (s - env.x) * full; w = env.y + (w - env.y) * full;
    if (CU_RAIN) {
      if (PL_MIXED) {
        let at = frozenState(s, w, above, pi * LV[L_SU + k], guess);
        let excess = at.y - CU_RAIN_Q;
        if (excess > 0.0) { w -= excess; s += LHEAT * excess; s += LFUSION * (excess * at.z / at.y); }
      } else {
        let liquidAt = plumeState(s, w, above, pi * LV[L_SU + k], guess);
        let liquidExcess = liquidAt.y - CU_RAIN_Q;
        if (liquidExcess > 0.0) { w -= liquidExcess; s += LHEAT * liquidExcess; }
      }
    }
  }
  if (base == 0) { return 0.0; }
  return pi * (LV[L_SU + base] - LV[L_SU + reached]);
}
`;
const SHALLOW_RETYPE = [['  if (!typed) { return cumulusColumn(i, pi, dt); }\n', `  var deepened = false;
  if (!typed && lcl.y > pi * LV[L_SL + 0] && shallowCloudDepth(i, pi) > DEEP_DEPTH) {
    typed = true; deepened = true;
    let shallowOwn = shallowSource(i, pi);
    sourceS = shallowOwn.x; sourceQ = shallowOwn.y; mass = shallowOwn.z; source = i32(shallowOwn.w); sourceBottom = bottom; rooted = true; excessT = 0.0; excessQ = 0.0;
    lcl = condensationLevel((sourceS - GRAV * surfaceZ) / CP, sourceQ, surfaceP);
  }
  if (!typed) { return cumulusColumn(i, pi, dt); }
`], ['  if (!cloudy || top < 1 || !(PL_PARCEL ||', '  if (deepened && cloudy && top >= 1 && !(pi * (LV[L_SU + base] - LV[L_SU + top + 1]) > DEEP_DEPTH)) { return cumulusColumn(i, pi, dt); }\n  if (!cloudy || top < 1 || !(PL_PARCEL ||'],
  ['upS = select(belowS / belowMass + CP * excessT, sourceS, PL_LOWEST); upQ = select(belowQ / belowMass + excessQ, sourceQ, PL_LOWEST);', 'upS = select(belowS / belowMass + CP * excessT, sourceS, select(PL_LOWEST, CU_LOWEST, deepened)); upQ = select(belowQ / belowMass + excessQ, sourceQ, select(PL_LOWEST, CU_LOWEST, deepened));']];
export const shallowPlumeRetype = (body) => SHALLOW_DEPTH_WGSL + replaceOnce(SHALLOW_RETYPE, body, 'shallow re-typing');
const SENT_BACK = [
  ['  var deepened = false;\n  if (!typed && lcl.y', '  for (var retypePass = 0; retypePass < 2; retypePass++) {\n  var deepened = false;\n  if (retypePass == 0 && !typed && lcl.y'],
  ['DEEP_DEPTH)) { return cumulusColumn(i, pi, dt); }\n  if (!cloudy || top < 1 || !(PL_PARCEL ||', 'DEEP_DEPTH)) { typed = false; continue; }\n  if (!cloudy || top < 1 || !(PL_PARCEL ||'],
  ['  cuShallowRain = shallowRain;\n  return fallen;\n}\nfn staticEnergy(', '  cuShallowRain = shallowRain;\n  return fallen;\n  }\n  return 0.0;\n}\nfn staticEnergy('],
];
export const sentBackMidLevel = (body, retype = false) => replaceOnce(retype ? [...SENT_BACK, ['if (PL_RETYPE && !middle && cloudy && top >= 1', 'if (PL_RETYPE && !middle && !deepened && cloudy && top >= 1']] : SENT_BACK, body, 'mid-level after the depth rule');
export function midLevelPlume(body, retype = false) {
  const text = replaceOnce(MID_LEVEL_PLUME, body, 'mid-level');
  return `const MID_FE: f32 = ${wgslFloat(MID_LEVEL.entrainment)}; const MID_RH: f32 = ${wgslFloat(MID_LEVEL.humidity)}; const MID_HEIGHT: f32 = ${wgslFloat(MID_LEVEL.height)}; const MID_BUOYANCY: f32 = ${wgslFloat(MID_LEVEL.buoyancy)}; const MID_BASE_RH: f32 = ${wgslFloat(MID_LEVEL.baseHumidity)}; const MID_CAP: f32 = ${wgslFloat(MID_LEVEL.entrainmentCap)}; const MID_GATE: f32 = ${wgslFloat(MID_LEVEL.entrainmentBuoyancy)}; const MID_FALLBACK: f32 = ${wgslFloat(MID_LEVEL.interfaceFallback)}; const MID_CFL: f32 = ${wgslFloat(MID_LEVEL.courant)}; const MID_OVERSHOOT: f32 = ${wgslFloat(MID_LEVEL.overshootBuoyancy)}; const MID_LAPSE: f32 = ${wgslFloat(MID_LEVEL.overshootLapse)}; const MID_SPEED: f32 = ${wgslFloat(MID_LEVEL.speedFloor)};\n` + (retype ? replaceOnce([[RETYPE_TEST, 'if (PL_RETYPE && !middle && cloudy && top >= 1']], text, 'mid-level retype exemption') : text);
}
export function bergeronRain(body, scaling = 'temperature') {
  const mode = scaling === true ? 'iceFraction' : scaling || 'temperature';
  const pairs = mode === 'iceFraction' ? [
    ['    let excess = max(0.0, liquid - AUTO_T);\n', `    let temperature = IN[S_TH + idx] * D[D_EXM + idx];
    var bergeron = 1.0;
    if (temperature < SQ_BF) { let iceShare = 1.0 - clamp((temperature - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0); bergeron = 1.0 + iceShare * 0.5 * sqrt(min(SQ_BF - temperature, SQ_BF - SQ_ICE)); }
    let excess = max(0.0, liquid - AUTO_T / bergeron);\n`],
    BERGERON_RAIN[1],
  ] : mode === 'inp' ? [
    ['    let excess = max(0.0, liquid - AUTO_T);\n', `    let temperature = IN[S_TH + idx] * D[D_EXM + idx];
    var bergeron = 1.0;
    if (temperature < SQ_BF) { let bfInp = aerosolInp(i); bergeron = 1.0 + bfInp * 0.5 * sqrt(min(SQ_BF - temperature, SQ_BF - SQ_ICE)); }
    let excess = max(0.0, liquid - AUTO_T / bergeron);\n`],
    BERGERON_RAIN[1],
  ] : BERGERON_RAIN;
  return pairs.reduce((text, [from, to]) => {
    const at = text.indexOf(from);
    if (at < 0 || text.indexOf(from, at + 1) >= 0) throw new Error('the Bergeron autoconversion anchor is not in the adjustRain kernel exactly once');
    return text.slice(0, at) + to + text.slice(at + from.length);
  }, body);
}
export function marineStratiformRain(body) {
  return patchOnce(body, [
    '    else if (PH[PH_REGIME + i] == 3.0) { share = 1.0; }',
    '    else if (PH[PH_REGIME + i] == 3.0 || PH[PH_LAND + i] < 0.5) { share = 1.0; }',
  ], 'adjustRain');
}
export function phaseCurveKernels(bodies, aerosolPhase = false) {
  const out = {};
  for (const [name, body] of Object.entries(bodies)) {
    if (typeof body !== 'string') continue;
    let text = applyPhaseCurve(body);
    if (text.includes('LFUSION * span * held')) text = text.replace('LFUSION * span * held', 'LFUSION * phaseSlope(t) * held');
    if (aerosolPhase && text.includes('let i = i32(id.x); if (i >= C) { return; }') && (text.includes('phaseLiquid(') || text.includes('phaseSlope(') || text.includes('cloudOptics(') || text.includes('cloudSat('))) {
      text = text.replace('let i = i32(id.x); if (i >= C) { return; }', 'let i = i32(id.x); if (i >= C) { return; }\n  setAerosolPhase(i);');
    }
    if (text !== body) out[name] = text;
  }
  return out;
}
export function aerosolDropletKernels(bodies) {
  const out = {};
  for (const [name, body] of Object.entries(bodies)) {
    if (typeof body !== 'string') continue;
    if (body.includes('let i = i32(id.x); if (i >= C) { return; }') && body.includes('cloudOptics(')) {
      out[name] = body.replace('let i = i32(id.x); if (i >= C) { return; }', 'let i = i32(id.x); if (i >= C) { return; }\n  setAerosolDroplet(i);');
    }
  }
  return out;
}

export const PHYSICS_PASSES = ['physics', 'radiation', 'longwave', 'physicsSurface'];
export const LAYERED_PASSES = ['physics', 'radiation', 'layered', 'longwave', 'physicsSurface'];
export const layeredPass = (o, held) => layeredKernel(o, held, longwaveStash(o.surfaceExchange === 'roughness' && (o.exchangeOptions?.seaIceTiles ?? EXCHANGE_DEFAULTS.seaIceTiles) === 'two'));
const MEMORY_LAYERED = [`          let liquid = clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
`, `          let liquid = memoryShare(k * C + i, T, max(0.0, IN[S_QC + k * C + i]), select(max(0.0, cumulusCloud(k, i).y), 0.0, CU_SUBCOL));
`];
export { LAYERED_SLOTS };
export const PHYSICS_KERNELS = {
  physics: physicsKernel(false),
  radiation: radiationKernel(false),
  longwave: longwaveKernel(false),
  physicsSurface: physicsSurfaceKernel(false),
  pblDiagnose: `fn blHeight(k: i32, i: i32) -> f32 { return (D[D_GEO + k * C + i] + LV[L_GABS + k]) / GRAV; }
fn blInterface(k: i32, i: i32, zb: f32) -> f32 { return 0.5 * (blHeight(k, i) + blHeight(k + 1, i)) - zb; }
fn blDensity(k: i32, i: i32, pi: f32) -> f32 { let idx = k * C + i; return pi * LV[L_SM + k] / (RGAS * IN[S_TH + idx] * D[D_EXM + idx]); }
fn blNonlocal(i: i32, pi: f32, zb: f32, h: f32, scale: f32, buoyancy: f32, friction: f32) {
  if (!(buoyancy > 0.0) || !(h > 0.0)) { return; }
  let mixed = pow(friction * friction * friction + 0.6 * buoyancy * h, 1.0 / 3.0);
  let factor = BL_CG * pow(buoyancy * h, 1.0 / 3.0) / (mixed * mixed * h);
  for (var k = KTOP; k < K - 1; k++) {
    let z = blInterface(k, i, zb);
    if (z > 0.1 * h && z < h) { PH[PH_CG + k * C + i] = 0.5 * (blDensity(k, i, pi) + blDensity(k + 1, i, pi)) * (KARMAN * scale * z * (1.0 - z / h) * (1.0 - z / h)) * factor; }
  }
}
fn parcelVirtual(level: f32, total: f32, k: i32, i: i32, pi: f32) -> f32 {
  let ex = D[D_EXM + k * C + i]; let liquidT = level * ex; let qs = qsat(liquidT, pi * LV[L_SM + k]);
  if (!(total > qs)) { return level * (1.0 + VIRT * total); }
  let slope = qs * LHEAT / (RVAP * liquidT * liquidT); let liquid = (total - qs) / (1.0 + LHEAT * slope / CP);
  return (liquidT + LHEAT * liquid / CP) / ex * (1.0 + VIRT * (total - liquid) - liquid);
}
fn blPrandtl(h: f32, buoyancy: f32, friction: f32, mixed: f32) -> f32 {
  return pow(1.0 + 1.5 * KARMAN * buoyancy * h / (friction * friction * friction), -1.0 / 6.0) + 7.2 * KARMAN * 0.1 * pow(buoyancy * h, 1.0 / 3.0) / mixed;
}
fn blScalars(i: i32) { for (var k = KTOP; k < K; k++) { PH[PH_MIXH + k * C + i] += PH[PH_MIX + k * C + i]; } }
fn blSurfaceInterface(i: i32, zb: f32, depthAbove: f32) -> i32 {
  var kE = -1;
  for (var k = KTOP; k < K - 1; k++) { if (blInterface(k, i, zb) >= depthAbove) { kE = k; } }
  return kE;
}
fn blExchange(kE: i32, i: i32, rho: f32, velocity: f32) -> f32 {
  var flux = 0.0;
  if (BL_SUBSIDENCE) { flux = max(0.0, D[D_PSD + (kE + 1) * C + i]) / GRAV; }
  if (!(flux > 0.0)) { return rho * velocity; }
  let idx = kE * C + i; let t = (pow(IN[S_PI + i] / P0, KAPPA) * LV[L_CL + kE] - D[D_EXM + idx]) / (D[D_EXM + idx + C] - D[D_EXM + idx]);
  return max(0.0, rho * velocity - flux) + t * flux;
}
fn blEntrain(i: i32, pi: f32, kE: i32, lowest: i32, h: f32, buoyant: f32, sheared: f32) -> f32 {
  if (kE < KTOP || !(h > 0.0)) { return 0.0; }
  var weight = 0.0; var sumV = 0.0; var sumL = 0.0; var sumQ = 0.0;
  for (var k = kE + 1; k <= lowest; k++) {
    let idx = k * C + i;
    weight += LV[L_DS + k]; sumV += LV[L_DS + k] * D[D_THV + idx];
    sumL += LV[L_DS + k] * (IN[S_TH + idx] - LHEAT * IN[S_QC + idx] / (CP * D[D_EXM + idx])); sumQ += LV[L_DS + k] * (IN[S_Q + idx] + IN[S_QC + idx]);
  }
  var above = kE * C + i;
  if (BL_JUMP2 && kE > KTOP && D[D_THV + above - C] > D[D_THV + above]) { above -= C; }
  let mean = sumV / weight; let jump = GRAV * (D[D_THV + above] - mean) / mean;
  var efficiency = BL_A;
  let top = (kE + 1) * C + i;
  if (IN[S_QC + top] > CT_THRESH && BL_A2 > 0.0) {
    let ex = D[D_EXM + top]; let T = IN[S_TH + top] * ex; let qs = qsat(T, pi * LV[L_SM + kE + 1]); let dqs = qs * LHEAT / (RVAP * T * T);
    let gamma = LHEAT / CP * dqs; let c = 1.0 + VIRT * IN[S_Q + top] - IN[S_QC + top] + (1.0 + VIRT) * T * dqs;
    let jumpL = IN[S_TH + above] - LHEAT * IN[S_QC + above] / (CP * D[D_EXM + above]) - sumL / weight; let jumpQ = IN[S_Q + above] + IN[S_QC + above] - sumQ / weight;
    let virtualJump = max(D[D_THV + above] - mean, BL_BMIN * mean / GRAV);
    let saturatedJump = c / (1.0 + gamma) * jumpL + (c * LHEAT / (CP * ex * (1.0 + gamma)) - IN[S_TH + top]) * jumpQ;
    let demand = dqs * ex * jumpL - jumpQ;
    var share = 1.0;
    if (demand > 0.0) { share = min(1.0, IN[S_QC + top] * (1.0 + gamma) / demand); }
    efficiency = min(BL_AMAX, BL_A * (1.0 + BL_A2 * max(0.0, share * (1.0 - saturatedJump / virtualJump))));
  }
  var velocity = min(BL_WEMAX, (efficiency * buoyant + BL_AS * sheared) / (h * max(jump, BL_BMIN)));
  if (BL_TAPER) { velocity *= clamp((DECK_CLOSED - PH[PH_MLMGATE + i]) / (DECK_CLOSED - DECK_OPEN), 0.0, 1.0) * (1.0 - PH[PH_STRAT + i]); }
  if (!(velocity > 0.0)) { velocity = 0.0; }
  let coefficient = blExchange(kE, i, 0.5 * (blDensity(kE, i, pi) + blDensity(kE + 1, i, pi)), velocity);
  if (coefficient > 0.0) { PH[PH_MIX + kE * C + i] += coefficient; }
  return velocity;
}
fn blMoist(i: i32, pi: f32, richardsonDepth: f32, zb: f32, buoyancy: f32, friction: f32) {
  let bottom = K - 1;
  var surfaceDepth = richardsonDepth; var surfaceLevel = -1; var cumulusBase = -1.0;
  if (buoyancy > 0.0 && CT_CUMULUS > 0.0) {
    let base = bottom * C + i;
    let mixed = pow(friction * friction * friction + 0.6 * buoyancy * max(0.0, surfaceDepth), 1.0 / 3.0);
    let level = IN[S_TH + base] - LHEAT * IN[S_QC + base] / (CP * D[D_EXM + base]) + CT_EXCESS * buoyancy * D[D_THV + base] / (GRAV * mixed);
    let total = IN[S_Q + base] + IN[S_QC + base];
    var k = bottom - 1; var condensation = -1;
    loop {
      if (k < KTOP) { break; }
      if (condensation < 0 && total > qsat(level * D[D_EXM + k * C + i], pi * LV[L_SM + k])) { condensation = k; }
      if (!(parcelVirtual(level, total, k, i, pi) + CT_TOLERANCE > D[D_THV + k * C + i])) { break; }
      k--;
    }
    if (condensation > k) {
      var parcelTop = 1e30; if (k >= KTOP) { parcelTop = blInterface(k, i, zb); }
      let cloudBase = blInterface(condensation, i, zb);
      if (parcelTop - cloudBase <= CT_CUMULUS && parcelTop <= CT_HMAX && parcelTop > surfaceDepth) { surfaceDepth = parcelTop; surfaceLevel = k; }
      else if (CT_CAPPED && parcelTop - cloudBase > CT_CUMULUS) { cumulusBase = cloudBase; }
    }
  }
  var top = -1; var cooling = 0.0; var runBottom = -1;
  for (var k = bottom; k > KTOP; k--) {
    let zTop = blInterface(k - 1, i, zb);
    if (zTop > CT_HMAX) { break; }
    if (select((zTop < surfaceDepth), (k - 1 > surfaceLevel), surfaceLevel >= 0)) { continue; }
    if (IN[S_QC + k * C + i] > CT_THRESH && !(IN[S_QC + (k - 1) * C + i] > CT_THRESH)) {
      var c = 0.0; var rb = k;
      for (var m = k; m <= bottom; m++) { if (!(IN[S_QC + m * C + i] > CT_THRESH)) { break; } c -= PH[PH_LWH + m * C + i]; rb = m; }
      if (c > 0.0) { top = k; cooling = c; runBottom = rb; break; }
    }
  }
  if (BL_CLOUDLAYER) { PH[PH_CLOUDK + i] = f32(runBottom); }
  var coupled = false; var lowest = bottom; var base0 = 0.0; var cloudTopZ = 0.0;
  if (top >= 0) {
    let idx = top * C + i;
    let level = IN[S_TH + idx] - LHEAT * IN[S_QC + idx] / (CP * D[D_EXM + idx]) - CT_PERT; let total = IN[S_Q + idx] + IN[S_QC + idx];
    cloudTopZ = blInterface(top - 1, i, zb);
    let floor = select(-1.0, max(surfaceDepth, cumulusBase), cumulusBase >= 0.0);
    let capped = floor >= 0.0 && top < bottom && blInterface(top, i, zb) >= floor;
    var k = top + 1;
    loop {
      if (k > bottom) { break; }
      if (!(parcelVirtual(level, total, k, i, pi) < D[D_THV + k * C + i])) { break; }
      if (capped && k == bottom) { break; }
      if (capped && blInterface(k, i, zb) < floor) { break; }
      k++;
    }
    lowest = k - 1;
    if (k <= bottom) { base0 = blInterface(k - 1, i, zb); }
    coupled = !capped && (k > bottom || select(base0 <= surfaceDepth, k - 1 >= surfaceLevel, surfaceLevel >= 0));
    if (coupled) { base0 = 0.0; lowest = bottom; }
  }
  var h = select(surfaceDepth, max(surfaceDepth, cloudTopZ), coupled);
  PH[PH_DEPTH + i] = zb + h;
  if (MLM_PROGNOSTIC && PH[PH_MLMTOP + i] > 0.0) { h = max(h, PH[PH_MLMTOP + i] - zb); }
  PH[PH_REGIME + i] = select(select(0.0, 1.0, buoyancy > 0.0), select(2.0, 3.0, coupled), top >= 0);
  PH[PH_MIXTOP + i] = zb + max(h, cloudTopZ);
  PH[PH_CTCOOL + i] = cooling;
  let layerDepth = cloudTopZ - base0;
  var velocityCubed = 0.0;
  if (top >= 0 && layerDepth > 0.0) { velocityCubed = GRAV / D[D_THV + top * C + i] * cooling / (blDensity(top, i, pi) * CP) * layerDepth; }
  var velocity = 0.0;
  if (velocityCubed > 0.0) { velocity = pow(velocityCubed, 1.0 / 3.0); }
  PH[PH_VRAD + i] = velocity;
  var scale = friction;
  if (STABILITY && buoyancy > 0.0 && h > 0.0) { scale = friction * pow(1.0 - 15.0 * max(-2.0, -0.1 * h * KARMAN * buoyancy / (friction * friction * friction)), 0.25); }
  var prandtl = 1.0;
  if (BL_HB && STABILITY && buoyancy > 0.0 && h > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * h, 1.0 / 3.0); prandtl = blPrandtl(h, buoyancy, friction, scale); }
  for (var k = KTOP; k < K - 1; k++) {
    let z = blInterface(k, i, zb);
    var diffusivity = 0.0;
    if (z < h) { diffusivity += KARMAN * scale * z * (1.0 - z / h) * (1.0 - z / h); }
    if (BL_HB && z < h) { PH[PH_MIXH + k * C + i] = 0.5 * (blDensity(k, i, pi) + blDensity(k + 1, i, pi)) * diffusivity * (1.0 / prandtl - 1.0) / (blHeight(k, i) - blHeight(k + 1, i)); }
    if (velocity > 0.0 && z > base0 && z < cloudTopZ) { let x = (z - base0) / layerDepth; diffusivity += CT_PROFILE * KARMAN * velocity * layerDepth * x * x * sqrt(1.0 - x); }
    if (diffusivity > 0.0) { PH[PH_MIX + k * C + i] = 0.5 * (blDensity(k, i, pi) + blDensity(k + 1, i, pi)) * diffusivity / (blHeight(k, i) - blHeight(k + 1, i)); }
  }
  if (BL_CG > 0.0) { blNonlocal(i, pi, zb, h, scale / prandtl, buoyancy, friction); }
  if (!BL_ENTRAIN) { return; }
  var onset = 1.0;
  if (BL_ONSET > 0.0) { onset = min(1.0, buoyancy / BL_ONSET); }
  let sheared = select(0.0, onset * friction * friction * friction, buoyancy > 0.0);
  if (top >= 0) {
    let driven = coupled && buoyancy > 0.0;
    PH[PH_ENTRAIN + i] = blEntrain(i, pi, top - 1, lowest, select(layerDepth, cloudTopZ, coupled), velocityCubed + select(0.0, buoyancy * cloudTopZ, driven), select(0.0, sheared, driven));
    if (!coupled && buoyancy > 0.0 && surfaceDepth > 0.0) {
      let kE = select(blSurfaceInterface(i, zb, surfaceDepth), surfaceLevel, surfaceLevel >= 0);
      if (kE >= lowest) { _ = blEntrain(i, pi, kE, K - 1, surfaceDepth, buoyancy * surfaceDepth, sheared); }
    }
  } else if (buoyancy > 0.0 && h > 0.0) {
    PH[PH_ENTRAIN + i] = blEntrain(i, pi, select(blSurfaceInterface(i, zb, h), surfaceLevel, surfaceLevel >= 0 && h == surfaceDepth), K - 1, h, buoyancy * h, sheared);
  }
  if (DECK_FIX && !MLM_SUBGRID && MLM_PROGNOSTIC && PH[PH_MLMTOP + i] > 0.0 && PH[PH_MLMENT + i] > 0.0) {
    let kCap = blSurfaceInterface(i, zb, h);
    if (kCap >= KTOP) {
      let deckWe = PH[PH_MLMENT + i];
      let deckCoeff = blExchange(kCap, i, 0.5 * (blDensity(kCap, i, pi) + blDensity(kCap + 1, i, pi)), deckWe);
      if (deckCoeff > PH[PH_MIX + kCap * C + i]) {
        PH[PH_MIX + kCap * C + i] = deckCoeff;
        PH[PH_ENTRAIN + i] = max(PH[PH_ENTRAIN + i], deckWe);
      }
    }
  }
}
fn blSeal(i: i32, pi: f32) {
  let a = i32(PH[PH_MLMK + i]);
  if (a <= 0 || PH[PH_DEPTH + i] > PH[PH_MLMTOP + i]) { return; }
  for (var k = KTOP; k < a; k++) { PH[PH_MIX + k * C + i] = 0.0; }
  if (BL_CG > 0.0) { for (var k = KTOP; k <= a; k++) { PH[PH_CG + k * C + i] = 0.0; } }
  if (BL_HB) { for (var k = KTOP; k <= a; k++) { PH[PH_MIXH + k * C + i] = 0.0; } }
  let velocity = max(0.0, PH[PH_MLMENT + i]);
  PH[PH_MIX + a * C + i] = blExchange(a, i, 0.5 * (blDensity(a, i, pi) + blDensity(a + 1, i, pi)), velocity / max(PH[PH_MLMM + i], 1e-3));
  PH[PH_ENTRAIN + i] = velocity;
}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  diagnoseColumnMid(i);
  let pi = IN[S_PI + i]; let base = (K - 1) * C + i;
  let bottomWind = edgeWind(i, K - 1);
  let speed = length(bottomWind);
  let friction = sqrt(PH[PH_DRAG + i]) * xWind(i, speed);
  let zb = (D[D_GEO + base] + LV[L_GABS + K - 1]) / GRAV;
  var found = false; var riPrev = 0.0; var zPrev = zb; var depth = zb;
  for (var k = K - 2; k >= KTOP; k--) {
    if (found) { continue; }
    let idx = k * C + i;
    let z = (D[D_GEO + idx] + LV[L_GABS + k]) / GRAV;
    let dw = edgeWind(i, k) - bottomWind;
    let shear = dot(dw, dw) + 100.0 * friction * friction;
    let ri = GRAV * (D[D_THV + idx] - D[D_THV + base]) * (z - zb) / (D[D_THV + base] * shear);
    if (ri > RIC) { depth = zPrev + (z - zPrev) * (RIC - riPrev) / (ri - riPrev); found = true; }
    else { riPrev = ri; zPrev = z; if (k == KTOP) { depth = z; } }
  }
  PH[PH_DEPTH + i] = depth;
  var top = depth;
  if (MLM_PROGNOSTIC && PH[PH_MLMTOP + i] > 0.0) { top = max(depth, PH[PH_MLMTOP + i]); }
  let h = top - zb;
  for (var k = KTOP; k < K; k++) { PH[PH_MIX + k * C + i] = 0.0; }
  if (BL_CG > 0.0) { for (var k = KTOP; k < K; k++) { PH[PH_CG + k * C + i] = 0.0; } }
  if (BL_HB) { for (var k = KTOP; k < K; k++) { PH[PH_MIXH + k * C + i] = 0.0; } }
  PH[PH_ENTRAIN + i] = 0.0;
  let iceConc = PH[PH_CONC + i]; let seaOpen = 1.0 - select(0.0, select(iceConc, 1.0, iceConc <= 0.0), IN[S_ICE + i] > 0.0);
  let moisture = select(0.61 * IN[S_TH + base] * (qsat(IN[S_TS + i], pi) * (1.0 - X_SEA_REDUCTION * seaOpen) - IN[S_Q + base]), 0.0, PH[PH_LAND + i] > 0.5);
  if (IMPLICIT_DRAG) { PH[PH_SDRAG + i] = blDensity(K - 1, i, pi) * PH[PH_DRAG + i] * xWind(i, speed); }
  if (FORM_DRAG && PH[PH_OFLT + i] > 0.0) {
    let sflt = PH[PH_OFLT + i];
    for (var k = KTOP; k < K; k++) {
      var rate = 0.0;
      let z = (D[D_GEO + k * C + i] + LV[L_GABS + k]) / GRAV;
      if (sflt > 0.0 && z > 0.0) { rate = TOFD_SCALE * sflt * sflt * exp(-pow(z / TOFD_DECAY, 1.5)) * pow(z, -1.2) * length(edgeWind(i, k)); }
      PH[PH_TOFD + (k - KTOP) * C + i] = rate;
    }
  }
  let buoyancy = select(GRAV / IN[S_TH + base] * PH[PH_DRAG + i] * max(speed, GUST) * (IN[S_TS + i] * pow(LV[L_SM + K - 1], KAPPA) / D[D_EXM + base] - IN[S_TH + base] + moisture), PH[PH_BUOY + i], ROUGH);
  PH[PH_BUOY + i] = buoyancy; PH[PH_USTAR + i] = friction;
  if (BL_CG > 0.0) {
    let rho = blDensity(K - 1, i, pi); let exchange = PH[PH_DRAG + i] * max(speed, GUST);
    PH[PH_CGH + i] = select(CP * D[D_EXM + base] * exchange * (IN[S_TS + i] * pow(LV[L_SM + K - 1], KAPPA) / D[D_EXM + base] - IN[S_TH + base]), PH[PH_SH + i] / rho, ROUGH);
    PH[PH_CGW + i] = select(select(exchange * (qsat(IN[S_TS + i], pi) * (1.0 - X_SEA_REDUCTION * seaOpen) - IN[S_Q + base]), 0.0, PH[PH_LAND + i] > 0.5), PH[PH_EVAP + i] / rho, ROUGH);
  }
  if (MOIST_BL) { blMoist(i, pi, depth - zb, zb, buoyancy, friction); if (MLM_SUBGRID) { blSeal(i, pi); } if (BL_HB) { blScalars(i); } return; }
  if (h <= 0.0) { return; }
  var scale = friction;
  if (STABILITY && buoyancy > 0.0) { scale = friction * pow(1.0 - 15.0 * max(-2.0, -0.1 * h * KARMAN * buoyancy / (friction * friction * friction)), 0.25); }
  var prandtl = 1.0;
  if (BL_HB && STABILITY && buoyancy > 0.0) { scale = pow(friction * friction * friction + 0.6 * buoyancy * h, 1.0 / 3.0); prandtl = blPrandtl(h, buoyancy, friction, scale); }
  var entrainK = -1;
  for (var k = KTOP; k < K - 1; k++) {
    let idx = k * C + i; let below = idx + C;
    let zAbove = (D[D_GEO + idx] + LV[L_GABS + k]) / GRAV; let zBelow = (D[D_GEO + below] + LV[L_GABS + k + 1]) / GRAV;
    let z = 0.5 * (zAbove + zBelow) - zb;
    if (z >= h) { entrainK = k; continue; }
    let diffusivity = KARMAN * scale * z * (1.0 - z / h) * (1.0 - z / h);
    let rhoAbove = pi * LV[L_SM + k] / (RGAS * IN[S_TH + idx] * D[D_EXM + idx]);
    let rhoBelow = pi * LV[L_SM + k + 1] / (RGAS * IN[S_TH + below] * D[D_EXM + below]);
    PH[PH_MIX + idx] = 0.5 * (rhoAbove + rhoBelow) * diffusivity / (zAbove - zBelow);
    if (BL_HB) { PH[PH_MIXH + idx] = PH[PH_MIX + idx] * (1.0 / prandtl - 1.0); }
  }
  if (BL_CG > 0.0) { blNonlocal(i, pi, zb, h, scale / prandtl, buoyancy, friction); }
  let taper = clamp((DECK_CLOSED - PH[PH_MLMGATE + i]) / (DECK_CLOSED - DECK_OPEN), 0.0, 1.0) * (1.0 - PH[PH_STRAT + i]);
  if (BL_ENTRAIN && entrainK >= KTOP && buoyancy > 0.0 && taper > 0.0) {
    let idx = entrainK * C + i; let below = idx + C;
    var weight = 0.0; var sum = 0.0;
    for (var k = entrainK + 1; k < K; k++) { weight += LV[L_DS + k]; sum += LV[L_DS + k] * D[D_THV + k * C + i]; }
    let mean = sum / weight; let jump = GRAV * (D[D_THV + idx] - mean) / mean;
    var onset = 1.0;
    if (BL_ONSET > 0.0) { onset = min(1.0, buoyancy / BL_ONSET); }
    let velocity = taper * min(BL_WEMAX, (BL_A * buoyancy + BL_AS * onset * friction * friction * friction / h) / max(jump, BL_BMIN));
    PH[PH_ENTRAIN + i] = velocity;
    PH[PH_MIX + idx] = blExchange(entrainK, i, 0.5 * (pi * LV[L_SM + entrainK] / (RGAS * IN[S_TH + idx] * D[D_EXM + idx]) + pi * LV[L_SM + entrainK + 1] / (RGAS * IN[S_TH + below] * D[D_EXM + below])), velocity);
  }
  if (MLM_SUBGRID) { blSeal(i, pi); }
  if (BL_HB) { blScalars(i); }
}`,
  adjustMix: `${ADJUST_FUNCTIONS}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let pi = IN[S_PI + i]; let dt = P[0];
  var mixes = false;
  for (var k = KTOP; k < K - 1; k++) { if (PH[PH_MIX + k * C + i] > 0.0) { mixes = true; } }
  if (mixes) {
    if (MOIST_BL) { mixConserved(i, pi, dt, true); }
    else { mixConserved(i, pi, dt, false); mixField(S_Q, i, pi, dt); mixField(S_QC, i, pi, dt); }
  }
  diagnoseColumn(i);
  saturateColumn(i, pi);
  diagnoseColumn(i);
  saturateOutOfLine(i, pi, dt);
}`,
  adjustPlume: `${ADJUST_FUNCTIONS}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let pi = IN[S_PI + i]; let dt = P[0];
  let produced = plumeColumn(i, pi, dt);
  if (PH[PH_CUMF + i] > 0.0) { saturateColumn(i, pi); }
  PH[PH_CURAIN + i] = produced; PH[PH_CUDEEP + i] = select(0.0, 1.0, cuDeep); PH[PH_CUBASE + i] = f32(cuBase); PH[PH_CUSHALLOW + i] = cuShallowRain; PH[PH_CUSNOW + i] = cuSnow;
  if (cuDeep) {
    for (var k = 0; k < K; k++) {
      let idx = k * C + i;
      PH[PH_CUFALL + idx] = cuFall[k]; PH[PH_CURESERVE + idx] = cuReserve[k];
      if (PL_MIXED) { PH[PH_CUFROZEN + idx] = cuFrozen[k]; }
    }
  }
  saturateOutOfLine(i, pi, dt);
}`,
  adjustRain: `${ADJUST_FUNCTIONS}
@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let pi = IN[S_PI + i]; let dt = P[0]; let bottom = K - 1;
  let produced = PH[PH_CURAIN + i]; let deep = PH[PH_CUDEEP + i] > 0.0; let plumeBase = i32(PH[PH_CUBASE + i]);
  // autoconversion, and the rain evaporating as it falls
  var rained = 0.0; var convective = 0.0; var descending = 0.0; var moved = false; var frozen = 0.0; var settling = 0.0; var fogged = 0.0;
  let floor = select(PH[PH_DEPTH + i], PH[PH_MIXTOP + i], AUTO_MIX && MOIST_BL);
  let iceConc = PH[PH_CONC + i]; let iced = select(0.0, select(iceConc, 1.0, iceConc <= 0.0), IN[S_ICE + i] > 0.0);
  for (var k = 0; k < K; k++) {
    let idx = k * C + i;
    let mass = pi * LV[L_DS + k] / GRAV;
    if (rained > 0.0 && (EVAP_IN_CLOUD || !(IN[S_QC + idx] > CLEAR_AIR)) && RAIN_EVAP > 0.0) {
      let ex = D[D_EXM + idx];
      let temperature = IN[S_TH + idx] * ex;
      let saturated = cloudSat(temperature, pi * LV[L_SM + k]);
      let qs = saturated.x;
      let slope = saturated.y;
      let deficit = max(0.0, (qs - IN[S_Q + idx]) / (1.0 + LHEAT * slope / CP)) * mass;
      let evaporated = min(rained, RAIN_EVAP * deficit);
      if (evaporated > 0.0) {
        rained = max(0.0, rained - evaporated);
        IN[S_Q + idx] += evaporated / mass;
        IN[S_TH + idx] -= LHEAT * evaporated / (mass * CP * ex);
      }
    }
    if (deep) {
      convective = max(0.0, convective + PH[PH_CUFALL + idx]);
      if (PL_MIXED) {
        let arriving = frozen + PH[PH_CUFROZEN + idx];
        frozen = min(convective, max(0.0, arriving));
        let fusion = max(0.0, arriving) - frozen + min(0.0, arriving);
        if (fusion != 0.0) { IN[S_TH + idx] -= LFUSION * fusion / (mass * CP * D[D_EXM + idx]); }
      }
      let spare = convective - PH[PH_CURESERVE + idx];
      if (spare > 0.0 && k > plumeBase && PL_EVAP > 0.0 && RAIN_EVAP > 0.0 && (EVAP_IN_CLOUD || !(IN[S_QC + idx] > CLEAR_AIR))) {
        let ex = D[D_EXM + idx]; let pressure = pi * LV[L_SM + k];
        let temperature = IN[S_TH + idx] * ex;
        let frozenShare = select(0.0, min(1.0, frozen / convective), PL_MIXED && frozen > 0.0);
        var es = esat(temperature);
        if (frozenShare > 0.0 && temperature < LIQUID_T) { es = (1.0 - frozenShare) * es + frozenShare * 611.21 * exp(22.587 * (temperature - 273.16) / (temperature + 0.7)); }
        let dry = pressure - (1.0 - EPSILON) * es;
        let qs = select(1.0, EPSILON * es / dry, dry > 0.0);
        let effLatent = LHEAT + frozenShare * LFUSION;
        let slope = qs * effLatent / (RVAP * temperature * temperature);
        let airborne = convective * relaxedFraction(PL_EVAP * max(0.0, 1.0 - IN[S_Q + idx] / qs) * RGAS * temperature * LV[L_DS + k] / (LV[L_SM + k] * GRAV));
        let evaporated = min(spare, min(airborne, RAIN_EVAP * max(0.0, (qs - IN[S_Q + idx]) / (1.0 + effLatent * slope / CP)) * mass));
        if (evaporated > 0.0) {
          var sublimated = 0.0;
          if (frozen > 0.0) { sublimated = evaporated * frozen / convective; }
          convective -= evaporated;
          IN[S_Q + idx] += evaporated / mass;
          if (PL_MIXED) { frozen = max(0.0, frozen - sublimated); IN[S_TH + idx] -= (LHEAT * evaporated + LFUSION * sublimated) / (mass * CP * ex); }
          else { IN[S_TH + idx] -= LHEAT * evaporated / (mass * CP * ex); }
        }
      }
    }
    var liquid = IN[S_QC + idx];
    if (ICE_FALL) {
      if (descending > 0.0) {
        let melted = descending * clamp((IN[S_TH + idx] * D[D_EXM + idx] - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
        IN[S_QC + idx] += (descending - melted) / mass;
        rained += melted;
        descending = 0.0;
      }
      liquid = IN[S_QC + idx];
      if (liquid > 0.0) {
        let temperature = IN[S_TH + idx] * D[D_EXM + idx]; let pressure = pi * LV[L_SM + k];
        let share = clamp((temperature - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
        let iceWater = (1.0 - share) * liquid;
        let total = liquid;
        liquid = share * total;
        if (iceWater > 0.0) {
          let cover = max(CLEAR_AIR, uniformCover(total, uniformWidth(cloudSat(temperature, pressure), pressure, pi)));
          let speed = FALL_C * pow(pressure / (RGAS * temperature) * iceWater / cover, FALL_EXP);
          let courant = speed * dt * LV[L_SM + k] * GRAV / (RGAS * temperature * LV[L_DS + k]);
          let leaving = iceWater * courant / (1.0 + courant);
          IN[S_QC + idx] = total - leaving;
          descending = leaving * mass;
          moved = true;
        }
      }
    }
    if (FOG && settling > 0.0) {
      IN[S_QC + idx] += settling / mass;
      liquid += settling / mass;
      settling = 0.0;
    }
    let qc = IN[S_QC + idx];
    if (!(qc > 0.0)) { continue; }
    var floored = false;
    if (AUTO_NONE) { } else if (AUTO_BL || AUTO_MIX) { floored = k > 0 && upperInterface(i, k) < floor; } else { floored = k >= K - 2; }
    if (floored) {
      if ((FOG || (FOG_DEP && k == K - 1)) && liquid > 0.0) {
        let temperature = IN[S_TH + idx] * D[D_EXM + idx]; let pressure = pi * LV[L_SM + k];
        let continental = PH[PH_LAND + i] > 0.5 && !(PH[PH_LAND + i] > 1.5);
        var courant = 0.0;
        if (FOG) {
          let speed = select(FOG_SETTLE_SEA, FOG_SETTLE_LAND, continental) * pow(pressure / (RGAS * temperature) * liquid, FOG_THIRDS);
          courant = speed * dt * LV[L_SM + k] * GRAV / (RGAS * temperature * LV[L_DS + k]);
        }
        if (FOG_DEP && k == K - 1) { courant += min(FOG_E * PH[PH_SDRAG + i], FOG_VMAX * pressure / (RGAS * temperature)) * dt * GRAV / (pi * LV[L_DS + k]); }
        let leaving = liquid * courant / (1.0 + courant);
        var water = qc - leaving;
        if (k == K - 1) { rained += leaving * mass; fogged += leaving * mass; }
        else { settling = leaving * mass; moved = true; }
        if (FOG) {
          let kept = liquid - leaving;
          if (kept > 0.0) {
            let converted = kept * (1.0 - pow(1.0 + 1.47 * select(FOG_KK_SEA, FOG_KK_LAND, continental) * pow(kept, 1.47) * dt, -1.0 / 1.47));
            water -= converted;
            rained += mass * converted;
          }
        }
        IN[S_QC + idx] = water;
      }
      continue;
    }
    let excess = max(0.0, liquid - AUTO_T);
    var lifetime = select(CLOUD_LIFE, UPPER_LIFE, UPPER_SPLIT && pi * LV[L_SM + k] < SHALLOW_TOP);
    if (STRAT_SPLIT) { lifetime += longCloudShare(i, k, pi, iced) * (STRAT_LIFE - lifetime); }
    let converted = min(liquid, excess * (1.0 - exp(-AUTO_R * dt)) + liquid * (1.0 - exp(-dt / lifetime)));
    IN[S_QC + idx] = qc - converted;
    rained += mass * converted;
  }
  rained += descending;
  if (moved) { saturateColumn(i, pi); }
  let convected = select(produced, convective + PH[PH_CUSHALLOW + i], deep);
  var snowed = 0.0;
  if (PL_MIXED) { snowed = select(PH[PH_CUSNOW + i], min(frozen, convective) + PH[PH_CUSNOW + i], deep); }
  // filler
  for (var f = 0; f < 2; f++) {
    let off = select(S_Q, S_QC, f == 1);
    for (var k = 0; k < K - 1; k++) {
      let idx = k * C + i;
      if (IN[off + idx] < 0.0) { IN[off + idx + C] += IN[off + idx] * LV[L_DS + k] / LV[L_DS + k + 1]; IN[off + idx] = 0.0; }
    }
    if (IN[off + bottom * C + i] < 0.0) { IN[off + bottom * C + i] = 0.0; }
  }
  PH[PH_RAIN + i] += rained + convected; PH[PH_COND + i] += rained; PH[PH_CONV + i] += convected; PH[PH_STEPRAIN + i] = rained + convected; PH[PH_FOG + i] += fogged;
  let airT = IN[S_TH + bottom * C + i] * D[D_EXM + bottom * C + i];
  if (PH[PH_LAND + i] < 0.5 && airT < MELTING && rained + convected > 0.0) {
    ${snowOnSea('rained + convected')}
    IN[S_TH + bottom * C + i] += LFUS * (rained + convected - snowed) * GRAV / (CP * pi * LV[L_DS + K - 1] * D[D_EXM + bottom * C + i]);
  }
  if (PL_MIXED && snowed > 0.0 && !(airT < MELTING)) { IN[S_TH + bottom * C + i] -= LFUS * snowed * GRAV / (CP * pi * LV[L_DS + K - 1] * D[D_EXM + bottom * C + i]); }
  if (PH[PH_LAND + i] > 0.5) {
    if (VEGETATED) { PH[PH_RAINMEAN + i] += ((rained + convected) * 86400.0 / dt - PH[PH_RAINMEAN + i]) * P[6]; }
    if (airT < MELTING) {
      var snow = PH[PH_SNOW + i] + rained + convected;
      if (ICE_BALANCE && PH[PH_LAND + i] > 1.5 && snow > SNOWCAP) {
        let excess = snow - SNOWCAP;
        snow = SNOWCAP; PH[PH_RUNOFF + i] += excess; PH[PH_DISCHARGE + i] += excess;
      }
      PH[PH_SNOW + i] = snow;
      PH[PH_SNOWALB + i] = refreshedSnow(PH[PH_SNOWALB + i], rained + convected);
      IN[S_TH + bottom * C + i] += LFUS * (rained + convected - snowed) * GRAV / (CP * pi * LV[L_DS + K - 1] * D[D_EXM + bottom * C + i]);
    }
    else {
      let cap = select(BUCKET, ROOTCAP, VEGETATED);
      var soil = PH[PH_SOIL + i];
      if (VEGETATED) {
        var surf = PH[PH_SURF + i] + rained + convected;
        if (surf > SURFCAP) {
          let infiltration = surf - SURFCAP; surf = SURFCAP;
          let shed = infiltration * pow(min(1.0, soil / cap), 4.0);
          PH[PH_RUNOFF + i] += shed; soil += infiltration - shed;
        }
        PH[PH_SURF + i] = surf;
      } else { soil += rained + convected; }
      if (soil > cap) { PH[PH_RUNOFF + i] += soil - cap; soil = cap; }
      PH[PH_SOIL + i] = soil;
    }
  }
  // dry convective adjustment
  var blockTop: array<i32, K>; var blockHeat: array<f32, K>; var blockWeight: array<f32, K>; var blockMass: array<f32, K>; var blockQ: array<f32, K>; var blockQc: array<f32, K>;
  var nb = 0; var merges = 0;
  var topLevel = 0; var topHeat = 0.0; var topWeight = 0.0; var topMass = 0.0; var topQ = 0.0; var topQc = 0.0;
  for (var k = K - 1; k >= 0; k--) {
    let idx = k * C + i; let w = D[D_EXM + idx] * LV[L_DS + k];
    if (nb > 0) { blockTop[nb - 1] = topLevel; blockHeat[nb - 1] = topHeat; blockWeight[nb - 1] = topWeight; blockMass[nb - 1] = topMass; blockQ[nb - 1] = topQ; blockQc[nb - 1] = topQc; }
    topLevel = k; topHeat = IN[S_TH + idx] * w; topWeight = w; topMass = LV[L_DS + k];
    topQ = IN[S_Q + idx] * LV[L_DS + k]; topQc = IN[S_QC + idx] * LV[L_DS + k];
    nb++;
    loop {
      if (nb < 2) { break; }
      if (!(blockHeat[nb - 2] / blockWeight[nb - 2] > (topHeat / topWeight) * (1.0 + 1e-6))) { break; }
      topHeat = blockHeat[nb - 2] + topHeat; topWeight = blockWeight[nb - 2] + topWeight; topMass = blockMass[nb - 2] + topMass;
      topQ = blockQ[nb - 2] + topQ; topQc = blockQc[nb - 2] + topQc;
      nb--; merges++;
    }
  }
  if (nb > 0) { blockTop[nb - 1] = topLevel; blockHeat[nb - 1] = topHeat; blockWeight[nb - 1] = topWeight; blockMass[nb - 1] = topMass; blockQ[nb - 1] = topQ; blockQc[nb - 1] = topQc; }
  if (merges > 0) {
    var lowest = K - 1;
    for (var b = 0; b < nb; b++) {
      let top = blockTop[b];
      if (top < lowest) {
        let mixed = blockHeat[b] / blockWeight[b]; let mq = blockQ[b] / blockMass[b]; let mc = blockQc[b] / blockMass[b];
        for (var k = top; k <= lowest; k++) { let idx = k * C + i; IN[S_TH + idx] = mixed; IN[S_Q + idx] = mq; IN[S_QC + idx] = mc; }
      }
      lowest = top - 1;
    }
  }
  if (PL_BECHTOLD) {
    for (var k = K - SUB_K; k < K; k++) {
      let idx = k * C + i;
      PH[PH_SUBTV + (k - K + SUB_K) * C + i] = IN[S_TH + idx] * D[D_EXM + idx] * (1.0 + PARCEL_VIRT * max(0.0, IN[S_Q + idx]) - CU_LOADING * max(0.0, IN[S_QC + idx]));
    }
  }
  saturateOutOfLine(i, pi, dt);
}`,
  mixMomentum: `@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  var mixes = false;
  for (var k = KTOP; k < K - 1; k++) { if (PH[PH_MIX + k * C + a] + PH[PH_MIX + k * C + b] > 0.0) { mixes = true; } }
  if (FORM_DRAG) {
    PH[PH_FSTRESS + e] = 0.0;
    if (PH[PH_OFLT + a] + PH[PH_OFLT + b] > 0.0) { mixes = true; }
  }
  if (mixes || IMPLICIT_DRAG) { mixEdge(e, a, b); }
  if (PL_MOMENTUM) { transportEdge(e, a, b); }
}
fn transportEdge(e: i32, a: i32, b: i32) {
  let bottom = K - 1; let dt = P[0];
  var up: array<f32, K + 1>; var down: array<f32, K + 1>; var flux: array<f32, K + 1>; var before: array<f32, K>;
  var moving = false;
  for (var k = 1; k < K; k++) {
    up[k] = 0.5 * (PH[PH_MOMU + k * C + a] + PH[PH_MOMU + k * C + b]);
    down[k] = 0.5 * (PH[PH_MOMD + k * C + a] + PH[PH_MOMD + k * C + b]);
    if (up[k] > 0.0 || down[k] < 0.0) { moving = true; }
  }
  if (!moving) { return; }
  for (var k = 0; k < K; k++) { before[k] = IN[S_U + k * E + e]; }
  let source = min(i32(PH[PH_MOMS + a]), i32(PH[PH_MOMS + b])); let columnMass = 0.5 * (IN[S_PI + a] + IN[S_PI + b]);
  var rising = 0.0; var below = 0.0; var weight = 0.0;
  for (var j = bottom; j >= 1; j--) {
    if (j >= source) { if (up[j] > 0.0) { below += LV[L_DS + j] * before[j]; weight += LV[L_DS + j]; rising = below / weight; } }
    else { rising = before[j] + (rising - before[j]) * 0.5 * (PH[PH_MOMK + j * C + a] + PH[PH_MOMK + j * C + b]); }
    flux[j] = up[j] * (rising - before[j - 1]);
  }
  var sinking = 0.0;
  for (var j = 1; j < K; j++) {
    sinking = select(before[j - 1], before[j - 1] + (sinking - before[j - 1]) * 0.5 * (PH[PH_MOMKD + (j - 1) * C + a] + PH[PH_MOMKD + (j - 1) * C + b]), j > 1 && down[j - 1] < 0.0);
    flux[j] += down[j] * (sinking - before[j]);
  }
  var share: array<f32, K>;
  var loss = 0.0; var total = 0.0;
  for (var k = 0; k < K; k++) {
    let mass = columnMass * LV[L_DS + k] / GRAV; let now = before[k] + (flux[k + 1] - flux[k]) * dt / mass;
    IN[S_U + k * E + e] = now;
    loss += mass * (before[k] * before[k] - now * now);
    share[k] = mass * (now - before[k]) * (now - before[k]);
    total += share[k];
  }
  if (!(loss > 0.0) || !(total > 0.0)) { return; }
  for (var k = 0; k < K; k++) { D[D_DISS + k * E + e] += loss * share[k] / (total * columnMass * LV[L_DS + k] / GRAV); }
}
fn mixOwn(j: i32, a: i32, b: i32) -> f32 { return 0.5 * (PH[PH_TOFD + j * C + a] + PH[PH_TOFD + j * C + b]); }
/*
 * The share of the dissipated kinetic energy layer j takes, its own change
 * and the shear against its neighbours, from the mixed winds above, here
 * and below and the winds still in the state; summed over the column it is
 * the whole.
 */
fn mixShare(j: i32, n: i32, e: i32, a: i32, b: i32, columnMass: f32, dt: f32, surfaceDrag: f32, forming: bool, above: f32, here: f32, below: f32) -> f32 {
  let k = KTOP + j; let mass = columnMass * LV[L_DS + k] / GRAV;
  let change = here - IN[S_U + k * E + e];
  var share = mass * change * change;
  if (j > 0) { let shear = above - here; share += dt * 0.5 * (PH[PH_MIX + (k - 1) * C + a] + PH[PH_MIX + (k - 1) * C + b]) * shear * shear; }
  if (j < n - 1) { let shear = here - below; share += dt * 0.5 * (PH[PH_MIX + k * C + a] + PH[PH_MIX + k * C + b]) * shear * shear; }
  if (IMPLICIT_DRAG && j == n - 1) { share += dt * surfaceDrag * here * here; }
  if (forming) { share += dt * columnMass * LV[L_DS + k] / GRAV * mixOwn(j, a, b) * here * here; }
  return share;
}
/*
 * The implicit mixing of the edge's wind down the column: the tridiagonal
 * solve keeps only the winds and the back-sweep gains per layer, the
 * coefficients read again from the mixing rates where they are used, and
 * the state's winds stand until the dissipation has been shared out.
 */
fn mixEdge(e: i32, a: i32, b: i32) {
  let columnMass = 0.5 * (IN[S_PI + a] + IN[S_PI + b]); let dt = P[0];
  let n = K - KTOP;
  let surfaceDrag = 0.5 * (PH[PH_SDRAG + a] + PH[PH_SDRAG + b]);
  var forming = false;
  if (FORM_DRAG) { for (var j = 0; j < n; j++) { if (mixOwn(j, a, b) > 0.0) { forming = true; } } }
  var rhs: array<f32, K>; var gain: array<f32, K>;
  var mixAbove = 0.0;
  for (var j = 0; j < n; j++) {
    let k = KTOP + j;
    let mass = columnMass * LV[L_DS + k] / GRAV;
    let mixHere = PH[PH_MIX + k * C + a] + PH[PH_MIX + k * C + b];
    let upper = select(0.0, dt * 0.5 * mixAbove / mass, j > 0);
    let lower = select(select(0.0, dt * 0.5 * (PH[PH_SDRAG + a] + PH[PH_SDRAG + b]) / mass, IMPLICIT_DRAG), dt * 0.5 * mixHere / mass, k < K - 1);
    let u = IN[S_U + k * E + e];
    var denominator = 0.0;
    if (j == 0) {
      if (forming) { denominator = 1.0 + upper + lower + dt * mixOwn(j, a, b); } else { denominator = 1.0 + upper + lower; }
      rhs[j] = u / denominator;
    } else {
      if (forming) { denominator = 1.0 + upper + lower + dt * mixOwn(j, a, b) + upper * gain[j - 1]; } else { denominator = 1.0 + upper + lower + upper * gain[j - 1]; }
      rhs[j] = (u + upper * rhs[j - 1]) / denominator;
    }
    gain[j] = -lower / denominator;
    mixAbove = mixHere;
  }
  for (var m = 0; m < n - 1; m++) { let j = n - 2 - m; rhs[j] -= gain[j] * rhs[j + 1]; }
  if (IMPLICIT_DRAG) { PH[PH_STRESS + e] = surfaceDrag * rhs[n - 1]; PH[PH_STRESSOK] = 1.0; }
  if (forming) {
    var formed = 0.0;
    for (var j = 0; j < n; j++) { formed += columnMass * LV[L_DS + KTOP + j] / GRAV * mixOwn(j, a, b) * rhs[j]; }
    PH[PH_FSTRESS + e] = formed;
  }
  var loss = 0.0; var total = 0.0; var above = 0.0;
  for (var j = 0; j < n; j++) {
    let k = KTOP + j; let mass = columnMass * LV[L_DS + k] / GRAV; let before = IN[S_U + k * E + e];
    let here = rhs[j]; let below = rhs[min(j + 1, n - 1)];
    loss += mass * (before * before - rhs[j] * rhs[j]);
    total += mixShare(j, n, e, a, b, columnMass, dt, surfaceDrag, forming, above, here, below);
    above = here;
  }
  if (total > 0.0) {
    above = 0.0;
    for (var j = 0; j < n; j++) {
      let k = KTOP + j; let here = rhs[j]; let below = rhs[min(j + 1, n - 1)];
      D[D_DISS + k * E + e] += loss * mixShare(j, n, e, a, b, columnMass, dt, surfaceDrag, forming, above, here, below) / (total * columnMass * LV[L_DS + k] / GRAV);
      above = here;
    }
  }
  for (var j = 0; j < n; j++) { IN[S_U + (KTOP + j) * E + e] = rhs[j]; }
}`,
};

export const omegaStore = (body) => replaceOnce([['    let omega = LV[L_SM + k] * (dPi + advection / area) + 0.5 * (upperFlow + lowerFlow);\n', '    let omega = LV[L_SM + k] * (dPi + advection / area) + 0.5 * (upperFlow + lowerFlow);\n    D[D_OMG + idx] = omega;\n']], body, 'omega store');

const MEMORY_SHARE_WGSL = `fn memoryShare(idx: i32, T: f32, resolved: f32, cumulus: f32) -> f32 {
  let total = resolved + cumulus;
  if (!(total > 0.0)) { return 0.0; }
  let ramped = clamp((T - ICE_T) / (LIQUID_T - ICE_T), 0.0, 1.0);
  let own = select(1.0 - PH[PH_CICE + idx], ramped, ramped <= 0.0 || ramped >= 1.0);
  return (resolved * own + cumulus * ramped) / total;
}
`;
const MEMORY_SHADE = [`        let optics = cloudOptics(IN[S_TH + k * C + i] * D[D_EXM + k * C + i], continental);
        depth += optics.x * water;
        if (k == STRATUS_K) { layer = water; unit = optics.x; }
`, `        let shadeT = IN[S_TH + k * C + i] * D[D_EXM + k * C + i];
        let rampOptics = cloudOptics(shadeT, continental);
        let optics = cloudOpticsAt(shadeT, continental, memoryShare(k * C + i, shadeT, max(0.0, IN[S_QC + k * C + i]), select(max(0.0, cu.y), 0.0, CU_SUBCOL)));
        depth += optics.x * water;
        if (k == STRATUS_K) { layer = water; unit = rampOptics.x; }
`];
const MEMORY_COLUMN = [[`    let optics = cloudOptics(IN[S_TH + idx] * D[D_EXM + idx], continental);
    cloudDepth += optics.x * water;
    if (k == deckK) { deckUnit = optics.x; }
`, `    let columnT = IN[S_TH + idx] * D[D_EXM + idx];
    let rampOptics = cloudOptics(columnT, continental);
    let optics = cloudOpticsAt(columnT, continental, memoryShare(idx, columnT, max(0.0, IN[S_QC + idx]), select(max(0.0, cu.y), 0.0, CU_SUBCOL)));
    cloudDepth += optics.x * water;
    if (k == deckK) { deckUnit = rampOptics.x; }
`], [`      cuDepth += select(optics.x, CLOUD_SCAT, GRAY_SW) * cuW;`, `      cuDepth += select(rampOptics.x, CLOUD_SCAT, GRAY_SW) * cuW;`], [`        cloudE[k] = fBoth * (1.0 - transmitted(optics.y * (water / f + cuW / cu.x))) + (f - fBoth) * (1.0 - transmitted(optics.y * water / f)) + (cu.x - fBoth) * (1.0 - transmitted(optics.y * cuW / cu.x));
      } else {
        cloudE[k] = cu.x * (1.0 - transmitted(optics.y * cuW / cu.x));`, `        cloudE[k] = fBoth * (1.0 - transmitted(optics.y * water / f + rampOptics.y * cuW / cu.x)) + (f - fBoth) * (1.0 - transmitted(optics.y * water / f)) + (cu.x - fBoth) * (1.0 - transmitted(rampOptics.y * cuW / cu.x));
      } else {
        cloudE[k] = cu.x * (1.0 - transmitted(rampOptics.y * cuW / cu.x));`], [`transmitted(optics.y * (select(totalW, 0.0, k >= replaced) + deck))`, `transmitted(optics.y * select(water, 0.0, k >= replaced) + rampOptics.y * (select(select(0.0, cuW, CU_SUBCOL), 0.0, k >= replaced) + deck))`]];
export function cloudPhaseKernels({ physics, radiation, layered }) {
  const out = {
    physics: MEMORY_SHARE_WGSL + patchOnce(physics, MEMORY_SHADE, 'physics'),
    radiation: MEMORY_SHARE_WGSL + MEMORY_COLUMN.reduce((text, pair) => patchOnce(text, pair, 'radiation'), radiation),
  };
  if (layered) out.layered = MEMORY_SHARE_WGSL + patchOnce(layered, MEMORY_LAYERED, 'layered');
  return out;
}

const DOWNDRAFT_LFS_FROM = `  var start = -1; var share = 0.0; var lowest = 0.0;
  if (DD_SHARE > 0.0 && rainAbove > 0.0) {
    for (var k = top + 1; k < base; k++) {
      let env = plumeEnv(i, k); let h = env.x + LHEAT * env.y;
      if (start < 0 || h < lowest) { start = k; lowest = h; }
    }
  }
  if (start >= 0) {
    let env = plumeEnv(i, start);
    var hd = env.x + LHEAT * env.y; var fd = 1.0; var subcloud = 0.0;
    for (var k = base + 1; k <= bottom; k++) { subcloud += layerDp(pi, k); }
    let td = saturatedTemperature(hd - GRAV * upperInterface(i, start + 1), pi * LV[L_SL + start], plumeT(i, start));
    let qd = qsat(td, pi * LV[L_SL + start]);
    dflux[start + 1] = -1.0; dS[start + 1] = hd - LHEAT * qd; dQ[start + 1] = qd;
    devap[start] = qd - env.y;
    var wd = qd; var left = subcloud; var atBase = 1.0;
    for (var k = start + 1; k < bottom; k++) {
      var mixedQ = wd;
      if (k <= base) {
        let env = plumeEnv(i, k);
        let keep = exp(-DD_EPS * (upperInterface(i, k) - upperInterface(i, k + 1))); let ambient = env.x + LHEAT * env.y;
        fd /= keep;
        hd = ambient + (hd - ambient) * keep;
        mixedQ = env.y + (wd - env.y) * keep;
        atBase = fd;
      } else {
        left -= layerDp(pi, k);
        fd = atBase * left / subcloud;
      }
      let pk = pi * LV[L_SL + k];
      let tk = saturatedTemperature(hd - GRAV * upperInterface(i, k + 1), pk, plumeT(i, k));
      let qk = qsat(tk, pk);
      dflux[k + 1] = -fd; dS[k + 1] = hd - LHEAT * qk; dQ[k + 1] = qk;
      devap[k] = (qk - mixedQ) * fd;
      wd = qk;
    }
    share = DD_SHARE;
  }`;

const DOWNDRAFT_LFS_TO = `  var start = -1; var share = 0.0; var lowest = 0.0; var startEnergy = 0.0; var startQ = 0.0;
  if (DD_SHARE > 0.0 && rainAbove > 0.0) {
    var kMin = -1;
    for (var k = top + 1; k < base; k++) {
      let env = plumeEnv(i, k); let h = env.x + LHEAT * env.y;
      if (kMin < 0 || h < lowest) { kMin = k; lowest = h; }
    }
    if (kMin >= 0) {
      for (var k = kMin; k < base; k++) {
        let env = plumeEnv(i, k);
        let hMix = 0.5 * ((plumeS[k] + LHEAT * plumeQ[k]) + (env.x + LHEAT * env.y));
        let qMix = 0.5 * (plumeQ[k] + env.y);
        let zk = plumeZ(i, k); let pk = layerP(pi, k); let Tk = plumeT(i, k);
        let tdLfs = saturatedTemperature(hMix - GRAV * zk, pk, Tk);
        let qdLfs = qsat(tdLfs, pk);
        let tvDraft = (hMix - LHEAT * qdLfs - GRAV * zk) / CP * (1.0 + PARCEL_VIRT * qdLfs);
        let idxK = k * C + i;
        let tvEnv = Tk * (1.0 + PARCEL_VIRT * max(0.0, IN[S_Q + idxK]) - CU_LOADING * max(0.0, IN[S_QC + idxK]));
        if (tvDraft < tvEnv) { start = k; startEnergy = hMix; startQ = qMix; break; }
      }
    }
  }
  if (start >= 0) {
    var hd = startEnergy; var fd = 1.0; var subcloud = 0.0;
    for (var k = base + 1; k <= bottom; k++) { subcloud += layerDp(pi, k); }
    let td = saturatedTemperature(hd - GRAV * upperInterface(i, start + 1), pi * LV[L_SL + start], plumeT(i, start));
    let qd = qsat(td, pi * LV[L_SL + start]);
    dflux[start + 1] = -1.0; dS[start + 1] = hd - LHEAT * qd; dQ[start + 1] = qd;
    devap[start] = max(0.0, qd - startQ);
    var wd = qd; var left = subcloud; var atBase = 1.0;
    for (var k = start + 1; k < bottom; k++) {
      var mixedQ = wd;
      if (k <= base) {
        let env = plumeEnv(i, k);
        let keep = exp(-DD_EPS * (upperInterface(i, k) - upperInterface(i, k + 1))); let ambient = env.x + LHEAT * env.y;
        fd /= keep;
        hd = ambient + (hd - ambient) * keep;
        mixedQ = env.y + (wd - env.y) * keep;
        atBase = fd;
      } else {
        left -= layerDp(pi, k);
        fd = atBase * left / subcloud;
      }
      let pk = pi * LV[L_SL + k];
      let zInt = upperInterface(i, k + 1);
      let tk = saturatedTemperature(hd - GRAV * zInt, pk, plumeT(i, k));
      let qk = qsat(tk, pk);
      if (k <= base) {
        let idxK = k * C + i; let idxNext = (k + 1) * C + i;
        let tvK = plumeT(i, k) * (1.0 + PARCEL_VIRT * max(0.0, IN[S_Q + idxK]) - CU_LOADING * max(0.0, IN[S_QC + idxK]));
        let tvNext = plumeT(i, k + 1) * (1.0 + PARCEL_VIRT * max(0.0, IN[S_Q + idxNext]) - CU_LOADING * max(0.0, IN[S_QC + idxNext]));
        let tvDraft = (hd - LHEAT * qk - GRAV * zInt) / CP * (1.0 + PARCEL_VIRT * qk);
        if (tvDraft >= 0.5 * (tvK + tvNext)) { dflux[k + 1] = 0.0; devap[k] = 0.0; break; }
      }
      dflux[k + 1] = -fd; dS[k + 1] = hd - LHEAT * qk; dQ[k + 1] = qk;
      devap[k] = max(0.0, (qk - mixedQ) * fd);
      wd = qk;
    }
    share = DD_SHARE;
  }`;

export const downdraftLfsPlume = (body) => replaceOnce([[DOWNDRAFT_LFS_FROM, DOWNDRAFT_LFS_TO]], body, 'downdraftLfs');

const UNMIXED_TEST_PARCEL_FROM = `    let ratio = cloudSat(Tk, pk).x / reference;
    let epsilon = TP_EPS * IFS_EPS * ratio * ratio * ratio;`;

const UNMIXED_TEST_PARCEL_TO = `    var epsilon = 0.0;
    if (tbase > 0.0) {
      let ratio = cloudSat(Tk, pk).x / reference;
      epsilon = TP_EPS * IFS_EPS * ratio * ratio * ratio;
    }`;

export const unmixedTestParcelPlume = (body) => replaceOnce([[UNMIXED_TEST_PARCEL_FROM, UNMIXED_TEST_PARCEL_TO]], body, 'unmixedTestParcel');

const PCAPE_CONVERGENCE_FROM = `      let boundaryTime = select((baseHeight - ground) / max(BT_WIND, wind / layerMass), turnover, PH[PH_LAND + i] > 0.5 && !BT_SEA);
      pcapeBoundary = boundaryTime / BT_TSTAR * select(forcing, max(0.0, forcing), BT_POSITIVE);
    }`;

const PCAPE_CONVERGENCE_TO = `      let landTime = select(0.0, cloudDepth / (2.0 + min(15.0, avgSpeed)), avgSpeed > 0.0);
      let boundaryTime = select((baseHeight - ground) / max(BT_WIND, wind / layerMass), landTime, PH[PH_LAND + i] > 0.5 && !BT_SEA);
      pcapeBoundary = boundaryTime / BT_TSTAR * select(forcing, max(0.0, forcing), BT_POSITIVE);
      if (pcapeBoundary > 0.0) {
        var qConv = 0.0;
        for (var k = top; k < base; k++) {
          let psdMid = 0.5 * (D[D_PSD + k * C + i] + D[D_PSD + (k + 1) * C + i]);
          let dq = max(0.0, IN[S_Q + min(K - 1, k + 1) * C + i] - IN[S_Q + max(0, k - 1) * C + i]);
          let rh = clamp(IN[S_Q + k * C + i] / max(1e-9, cloudSat(plumeT(i, k), layerP(pi, k)).x), 0.0, 1.0);
          qConv += max(0.0, -psdMid * dq) * rh;
        }
        let pcapeQadv = 0.8 * (LHEAT / (GRAV * max(100.0, cloudDepth))) * (tau / max(1.25, 1.0 + BT_SCALE * sqrt(MF[F_AREA + i]))) * qConv;
        pcapeBoundary = max(0.0, pcapeBoundary - pcapeQadv);
      }
    }`;

export const pcapeConvergencePlume = (body) => replaceOnce([[PCAPE_CONVERGENCE_FROM, PCAPE_CONVERGENCE_TO]], body, 'pcapeConvergence');

const CONVECTIVE_KESSLER_FROM = `        let airborne = convective * relaxedFraction(PL_EVAP * max(0.0, 1.0 - IN[S_Q + idx] / qs) * RGAS * temperature * LV[L_DS + k] / (LV[L_SM + k] * GRAV));
        let evaporated = min(spare, min(airborne, RAIN_EVAP * max(0.0, (qs - IN[S_Q + idx]) / (1.0 + effLatent * slope / CP)) * mass));`;

const CONVECTIVE_KESSLER_TO = `        let rhCr = select(${wgslFloat(CONVECTIVE_KESSLER.seaRh)}, ${wgslFloat(CONVECTIVE_KESSLER.landRh)}, PH[PH_LAND + i] > 0.5);
        let cc = ${wgslFloat(CONVECTIVE_KESSLER.cover)};
        let dq = max(0.0, rhCr * qs - IN[S_Q + idx]);
        let gamma = effLatent * slope / CP;
        var evaporated = 0.0;
        if (dq > 0.0 && convective > 0.0) {
          let r = KE_RATE * pow(sqrt(LV[L_SM + k]) * (convective / dt) / (cc * KE_FLUX), KE_EXP);
          let eK = (cc * r * dq * dt * mass) / (1.0 + cc * r * dt * (1.0 + rhCr * gamma));
          evaporated = min(spare, min(eK, RAIN_EVAP * (dq / (1.0 + rhCr * gamma)) * mass));
        }`;

export const convectiveKesslerRain = (body) => replaceOnce([[CONVECTIVE_KESSLER_FROM, CONVECTIVE_KESSLER_TO]], body, 'convectiveKessler');

function landWetnessFn(phys) {
  const deepOn = phys.deepCapacity > 0;
  const canopyOn = !!phys.canopyInterception;
  const rTree = phys.forestResistance !== null ? wgslFloat(phys.forestResistance) : 'RSTOM';
  const rGrass = phys.grassResistance !== null ? wgslFloat(phys.grassResistance) : 'RSTOM';
  const skinC = phys.soilColumn ? 'select(SOIL_C1, FIRN_C1, onIceSheet)' : 'LANDC';
  return `fn landWetness(i: i32, pi: f32, ts: f32, aero: f32, roots: f32, bareWet: f32, veg0: f32, trees0: f32, snow0: f32, warmth: f32, onIceSheet: bool, airT: f32, qAir: f32, dt: f32) -> vec4<f32> {
  if (snow0 > ${TRACE_SNOW}) { return vec4<f32>(1.0, 0.0, 0.0, 0.0); }
  if (!VEGETATED) { return vec4<f32>(roots, 0.0, 0.0, 0.0); }
  let cT = min(veg0, trees0);
  let cG = max(0.0, veg0 - cT);
  let deepF = ${deepOn ? 'deepFactor(i)' : '0.0'};
  let dT = ${deepOn ? 'max(roots, deepF)' : 'roots'};
  let fT = max(0.05, warmth);
  let wTree = cT * dT / (1.0 + ${rTree} * aero / fT);
  let wGrass = cG * roots / (1.0 + ${rGrass} * aero / fT);${canopyOn ? `
  let wLmax = select(${wgslFloat(CANOPY_INTERCEPTION.forestCapacity)} * cT + ${wgslFloat(CANOPY_INTERCEPTION.grassCapacity)} * cG, 0.0, onIceSheet);
  let fWet = select(0.0, min(1.0, PH[PH_CANOPYW + i] / wLmax), wLmax > 0.0);
  let cWet = veg0 * fWet;
  var wCanopy = cWet;
  if (cWet > 0.0 && dt > 0.0) {
    let airRho = pi * LV[L_SM + K - 1] / (RGAS * airT${phys.virtualDensity ? ' * (1.0 + VIRT * qAir)' : ''});
    let exch = min(airRho * aero, pi * LV[L_DS + K - 1] / (GRAV * max(dt, 1e-6)));
    let qs = qsat(ts, pi);
    let ePot = exch * max(0.0, qs - qAir);
    let slope = qs * LHEAT / (RVAP * ts * ts);
    wCanopy = cWet / (1.0 + (veg0 * ePot * dt) / max(wLmax, 1e-6) + (LHEAT * cWet * exch * slope * dt) / ${skinC});
  }
  let wTransp = (1.0 - fWet) * (wTree + wGrass);
  let wTotal = bareWet + wCanopy + wTransp;
  let bShare = select(0.0, bareWet / wTotal, wTotal > 0.0);
  let cShare = select(0.0, wCanopy / wTotal, wTotal > 0.0);
  let dShare = ${deepOn ? 'select(0.0, (1.0 - fWet) * wTree / wTotal, deepF > roots && cT > 0.0 && wTotal > 0.0)' : '0.0'};
  return vec4<f32>(wTotal, bShare, cShare, dShare);` : `
  let wTransp = wTree + wGrass;
  let wTotal = bareWet + wTransp;
  let bShare = select(0.0, bareWet / wTotal, wTotal > 0.0);
  let dShare = ${deepOn ? 'select(0.0, wTree / wTotal, deepF > roots && cT > 0.0 && wTotal > 0.0)' : '0.0'};
  return vec4<f32>(wTotal, bShare, 0.0, dShare);`}
}
`;
}

export function landCanopyKernels({ physics, physicsSurface, adjustRain }, phys) {
  const deepOn = phys.deepCapacity > 0;
  const canopyOn = !!phys.canopyInterception;
  const helper = landWetnessFn(phys);
  const rootArg = deepOn ? 'drawing' : 'roots';
  const physicsOut = replaceOnce([
    ['@compute @workgroup_size(64) fn main(', `${helper}@compute @workgroup_size(64) fn main(`],
    [
      `xWetness(PH[PH_HEATX + i] * xWind(i, ws), ${rootArg}, bareWet, veg0, snow0, warmth)`,
      'landWetness(i, pi, ts, PH[PH_HEATX + i] * xWind(i, ws), roots, bareWet, veg0, trees0, snow0, warmth, onIceSheet, IN[S_TH + bottom] * D[D_EXM + bottom], IN[S_Q + bottom], P[0]).x',
    ],
    [
      `  let canopyWet = veg0 * ${rootArg} / (1.0 + RSTOM * aero / max(0.05, warmth));\n  let landWet = select(roots, bareWet + canopyWet, VEGETATED);\n  let wetness = select(1.0, select(landWet, 1.0, snow0 > ${TRACE_SNOW}), onLand);\n  let bareShare = select(0.0, bareWet / max(1e-12, bareWet + canopyWet), VEGETATED && snow0 <= ${TRACE_SNOW});`,
      '  let landW = select(vec4<f32>(1.0, 0.0, 0.0, 0.0), landWetness(i, pi, ts, aero, roots, bareWet, veg0, trees0, snow0, warmth, onIceSheet, IN[S_TH + bottom] * D[D_EXM + bottom], IN[S_Q + bottom], P[0]), onLand);\n  let wetness = landW.x;\n  let bareShare = landW.y;',
    ],
  ], physics, 'landCanopy physics');
  const out = { physics: physicsOut };
  if (canopyOn) {
    const surfacePairs = [
      ['@compute @workgroup_size(64) fn main(', `${helper}@compute @workgroup_size(64) fn main(`],
      ['  let airT = IN[S_TH + bottom] * D[D_EXM + bottom];', '  let airT = IN[S_TH + bottom] * D[D_EXM + bottom]; let qAir0 = IN[S_Q + bottom];'],
      ['    var soil = soil0; var snow = snow0; var surf = surf0;', '    var soil = soil0; var snow = snow0; var surf = surf0; var canopyW = PH[PH_CANOPYW + i];'],
      [
        `    if (VEGETATED) {\n${deepOn ? '      let drawn = left;\n' : ''}      let fromSurface = min(surf, left * bareShare);\n      surf -= fromSurface; left -= fromSurface;\n${deepOn ? DEEP_DRAW : ''}      let seep = surf * (1.0 - exp(-dt / PERCT));`,
        `    if (VEGETATED) {\n      let drawn = left;\n      let landW = landWetness(i, pi, ts, PH[PH_HEATX + i] * xWind(i, ws), min(1.0, soil0 / (WETT * bucket)), (1.0 - veg0) * min(1.0, surf0 / SURFCAP), veg0, PH[PH_CANOPY + i], snow0, warmth, onIceSheet, airT, qAir0, dt);\n      let fromCanopy = min(canopyW, drawn * landW.z);\n      canopyW -= fromCanopy; left -= fromCanopy;\n      let fromSurface = min(surf, min(drawn * landW.y, left));\n      surf -= fromSurface; left -= fromSurface;\n${deepOn ? '      let fromDeep = min(PH[PH_DEEP + i], min(drawn * landW.w, left));\n      PH[PH_DEEP + i] -= fromDeep; left -= fromDeep;\n' : ''}      let seep = surf * (1.0 - exp(-dt / PERCT));`,
      ],
      [
        '      PH[PH_CANOPY + i] = select(trees, 0.0, onIceSheet);',
        `      let finalTrees = select(trees, 0.0, onIceSheet);\n      PH[PH_CANOPY + i] = finalTrees;\n      let cTree = min(veg, finalTrees);\n      let cCap = select(${wgslFloat(CANOPY_INTERCEPTION.forestCapacity)} * cTree + ${wgslFloat(CANOPY_INTERCEPTION.grassCapacity)} * max(0.0, veg - cTree), 0.0, onIceSheet);\n      if (canopyW > cCap) {\n        let drip = canopyW - cCap;\n        canopyW = cCap;\n        let toSurf = min(drip, max(0.0, SURFCAP - surf));\n        surf += toSurf;\n        soil += drip - toSurf;\n      }\n      PH[PH_CANOPYW + i] = canopyW;`,
      ],
    ];
    out.physicsSurface = replaceOnce(surfacePairs, physicsSurface, 'landCanopy physicsSurface');
    out.adjustRain = replaceOnce([
      [
        '        var surf = PH[PH_SURF + i] + rained + convected;',
        `        var throughfall = rained + convected;\n        if (!(PH[PH_SNOW + i] > ${TRACE_SNOW}) && !(PH[PH_LAND + i] > 1.5)) {\n          let cVeg = PH[PH_VEG + i]; let cTree = min(cVeg, PH[PH_CANOPY + i]); let cGrass = max(0.0, cVeg - cTree);\n          let wLmax = ${wgslFloat(CANOPY_INTERCEPTION.forestCapacity)} * cTree + ${wgslFloat(CANOPY_INTERCEPTION.grassCapacity)} * cGrass;\n          let cW = PH[PH_CANOPYW + i];\n          let dWl = min(max(0.0, wLmax - cW), ${wgslFloat(CANOPY_INTERCEPTION.efficiency)} * cVeg * throughfall);\n          PH[PH_CANOPYW + i] = cW + dWl;\n          throughfall -= dWl;\n        }\n        var surf = PH[PH_SURF + i] + throughfall;`,
      ],
    ], adjustRain, 'landCanopy adjustRain');
  } else if (deepOn) {
    out.physicsSurface = replaceOnce([
      ['@compute @workgroup_size(64) fn main(', `${helper}@compute @workgroup_size(64) fn main(`],
      ['  let airT = IN[S_TH + bottom] * D[D_EXM + bottom];', '  let airT = IN[S_TH + bottom] * D[D_EXM + bottom]; let qAir0 = IN[S_Q + bottom];'],
      [
        DEEP_DRAW,
        '      let landW = landWetness(i, pi, ts, PH[PH_HEATX + i] * xWind(i, ws), min(1.0, soil0 / (WETT * bucket)), (1.0 - veg0) * min(1.0, surf0 / SURFCAP), veg0, PH[PH_CANOPY + i], snow0, warmth, onIceSheet, airT, qAir0, dt);\n      let fromDeep = min(PH[PH_DEEP + i], drawn * landW.w);\n      PH[PH_DEEP + i] -= fromDeep; left -= fromDeep;\n',
      ],
    ], physicsSurface, 'landCanopy physicsSurface');
  }
  return out;
}
