/*
 * The sea-ice drift of ocean/iceDrift.module.js on the GPU, kernel for
 * kernel and in the same order within an ocean call: iPrepareCells and
 * iPrepareEdges (the cell totals, the edge forcing and masks), then the
 * pseudo-time iteration, a cell kernel for σ1 and an edge kernel for the
 * velocity, ping-ponging between UICE and UALT within one compute pass,
 * iStressOut (the ice-water stress the ocean feels), and the transport,
 * iFlux on the edges and iUpdate on the cells, which carries the ice's
 * area, volume, snow, skin enthalpy and snow albedo, shifts the ocean's
 * stored ice volume, closes the cover, melts away what the transport left
 * under the sea ice's removal floors or out of ICE_REMNANT's bounds and flags
 * the cells the ice reached while open. The cells'
 * totals are gathered from the edge fluxes by each cell's own six slots, the
 * form that needs no atomics, where the CPU scatters them from the edges.
 *
 * The WGSL rules of CLAUDE.md hold throughout: loops count up over the
 * fixed MAXE and MAXEE slots with a zero weight or sign for the unused
 * ones, nothing is held in a thread-private array, and every running sum is
 * a scalar. The Courant subcycling is fixed by the host from the speed
 * limit, where the CPU measures the fastest edge.
 */
import { ICE_ITD_BOUNDS } from '../physics/ice.module.js';

const lit = (x) => Number(x).toExponential(10);
const constant = (name, value) => `const ${name}: f32 = ${lit(value)};`;

export const DRIFT_EDGE_SECTIONS = ['UICE', 'UALT', 'ICESTRESS', 'VALID', 'IDYN', 'IACT', 'IUPD', 'IAE', 'IMU', 'IUW', 'IUWT', 'ITILT', 'ITAU', 'IUN', 'IFLX', 'IFA', 'IFV', 'IFS', 'IFE', 'IFSA'];
export const DRIFT_CELL_SECTIONS = ['SIGMA', 'WATERT', 'ARRIVED', 'IA', 'IV', 'ISN', 'IEN', 'ISA', 'IMASS', 'IPRESS', 'IA0', 'IV0', 'ITOUCH'];
export const driftSections = (C, E, brine = false, meltPonds = false, categories = 1) => [
  ...DRIFT_EDGE_SECTIONS.map((name) => [name, E]),
  ['TAUA', E],
  ...(brine ? [['IFB', E]] : []),
  ...(meltPonds ? [['IFPV', E], ['IFPL', E]] : []),
  ...DRIFT_CELL_SECTIONS.map((name) => [name, C]),
  ...(brine ? [['IBR', C]] : []),
  ...(meltPonds ? [['IPV', C], ['IPL', C]] : []),
  ...(categories > 1 ? [['ICA', categories * C], ['ICV', categories * C], ['ICS', categories * C], ['IEN_C', categories * C], ['IDSA', C], ...(meltPonds ? [['IDPV', C], ['IDPL', C]] : [])] : []),
];

/*
 * The thermodynamics' constants and the atmosphere stress the drift reads:
 * `thermo` the sea ice's skinHeatCapacity, latentHeatFusion, iceDensity and
 * freshSnowAlbedo as ice.module.js has them, `given` the stress as a
 * section of the ocean's scratch the host fills, else the surface layer's
 * as oStressFromAtmosphere computes it.
 */
export function iceDriftHead({ options: d, waterDensity, thermo, minimumConcentration, removal, remnant, freezing, implicitStress, virtualAir = false, given, brine, meltPonds = false, categories = 1 }) {
  const turn = d.waterTurn * Math.PI / 180;
  return `
${constant('ID_STRENGTH', d.strength)} ${constant('ID_DECAY', d.strengthDecay)} ${constant('ID_DRAG', waterDensity * d.waterDrag)} ${constant('ID_COS', Math.cos(turn))} ${constant('ID_SIN', Math.sin(turn))}
${constant('ID_DMIN', d.minimumDeformation)} ${constant('ID_LIMIT', d.speedLimit)} ${constant('ID_FLOOR', d.minimumRelativeSpeed)} ${constant('ID_DYNCONC', d.dynamicConcentration)} ${constant('ID_MAXCONC', d.maximumConcentration)}
${constant('ID_SKINC', thermo.skinHeatCapacity)} ${constant('ID_LATENT', thermo.iceDensity * thermo.latentHeatFusion)} ${constant('ID_LFUS', thermo.latentHeatFusion)} ${constant('ID_FRESH', thermo.freshSnowAlbedo)}
${constant('ID_MINCONC', minimumConcentration)} ${constant('ID_GONECONC', removal.concentration)} ${constant('ID_GONEVOL', removal.volume)} ${constant('ID_FREEZE', freezing)}
${constant('ID_MAXH', remnant.thickness)} ${constant('ID_MAXSNOW', remnant.snow)} ${constant('ID_EMIN', thermo.skinHeatCapacity * (remnant.skinLow - freezing))} ${constant('ID_EMAX', thermo.skinHeatCapacity * (remnant.skinHigh - freezing))}
fn openCell(i: i32) -> bool { return OD[O_CMASK + i] > 0.5 && OD[O_SHELF + i] < 0.5; }
fn iceCover(i: i32) -> f32 {
  let g = gcell(i); let c = PH[PH_CONC + g];
  return select(0.0, select(1.0, c, c > 0.0), S[S_ICE + g] > 0.0 && openCell(i));
}
fn hiOf(x: i32) -> f32 { let a = OD[O_IA + x]; return select(0.0, OD[O_IV + x] / a, a > 0.0); }
fn siOf(x: i32) -> f32 { let a = OD[O_IA + x]; return select(0.0, OD[O_ISN + x] / a, a > 0.0); }
fn diOf(x: i32) -> f32 { let a = OD[O_IA + x]; return select(0.0, OD[O_IEN + x] / a, a > 0.0); }
fn aiOf(x: i32) -> f32 { let sn = OD[O_ISN + x]; return select(ID_FRESH, OD[O_ISA + x] / sn, sn > 0.0); }${brine ? '\nfn biOf(x: i32) -> f32 { let a = OD[O_IA + x]; return select(0.0, OD[O_IBR + x] / a, a > 0.0); }' : ''}${meltPonds ? '\nfn pviOf(x: i32) -> f32 { let a = OD[O_IA + x]; return select(0.0, OD[O_IPV + x] / a, a > 0.0); }\nfn pliOf(x: i32) -> f32 { let a = OD[O_IA + x]; return select(0.0, OD[O_IPL + x] / a, a > 0.0); }' : ''}${categories > 1 ? `
const ITD_BOUNDS: array<f32, 5> = array<f32, 5>(${ICE_ITD_BOUNDS.slice(0, 5).map(lit).join(', ')});
${constant('RDG_ASTAR', 0.05)} ${constant('RDG_HSTAR', 25.0)} ${constant('RDG_RAFT', 0.3)} ${constant('RDG_FSNOW', 0.5)} ${constant('RDG_NORM', 1 - Math.exp(-1 / 0.05))}
fn itdBracket(h: f32) -> u32 {
  for (var n: u32 = 0u; n < 4u; n++) { if (h < ITD_BOUNDS[n + 1u]) { return n; } }
  return 4u;
}
fn catHi(c: i32, x: i32) -> f32 { let idx = c * C + x; let a = OD[O_ICA + idx]; return select(0.0, OD[O_ICV + idx] / a, a > 0.0); }
fn catSi(c: i32, x: i32) -> f32 { let idx = c * C + x; let a = OD[O_ICA + idx]; return select(0.0, OD[O_ICS + idx] / a, a > 0.0); }
fn catDi(c: i32, x: i32) -> f32 { let idx = c * C + x; let a = OD[O_ICA + idx]; return select(0.0, OD[O_IEN_C + idx] / a, a > 0.0); }` : ''}
fn rawStress(e: i32, a: i32, b: i32) -> f32 {
${given ? '  return OD[O_TAUA + e];' : `  let ga = gcell(a); let gb = gcell(b); let ge = gedge(e);
${implicitStress ? '  if (PH[PH_STRESSOK] > 0.5) { return PH[PH_STRESS + ge]; }\n' : ''}  let bottom = (K - 1) * GC;
  let rhoA = S[S_PI + ga] * LV[L_SM + K - 1] / (RGAS * S[S_TH + bottom + ga] * D[D_EXM + bottom + ga]${virtualAir ? ' * (1.0 + VIRT * S[S_Q + bottom + ga])' : ''});
  let rhoB = S[S_PI + gb] * LV[L_SM + K - 1] / (RGAS * S[S_TH + bottom + gb] * D[D_EXM + bottom + gb]${virtualAir ? ' * (1.0 + VIRT * S[S_Q + bottom + gb])' : ''});
  let fa = PH[PH_DRAG + ga] * rhoA * max(D[D_WIND + ga], GUSTO); let fb = PH[PH_DRAG + gb] * rhoB * max(D[D_WIND + gb], GUSTO);
  return 0.5 * (fa + fb) * S[S_U + (K - 1) * GE + ge];`}
}
`;
}

/*
 * oStressFromAtmosphere with the drift: (1 − Ā) τ_a + Ā τ_io on the edges
 * the solver covered this call, the transmission formula elsewhere, times
 * the cavity factor.
 */
export const driftStressKernel = (K, idx, seaFlow = false) => `${K}  let e = ${idx}; if (e >= E) { return; }
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  if (OD[O_EMASK + e] < 0.5) { OD[O_STRESS + e] = 0.0; OD[O_TAUA + e] = 0.0; return; }
  let ga = gcell(a); let gb = gcell(b);
  let coverA = select(0.0, select(1.0, PH[PH_CONC + ga], PH[PH_CONC + ga] > 0.0), OD[O_ICED + a] > 0.5);
  let coverB = select(0.0, select(1.0, PH[PH_CONC + gb], PH[PH_CONC + gb] > 0.0), OD[O_ICED + b] > 0.5);
  let area = 0.5 * (coverA + coverB);
  let raw = rawStress(e, a, b);
  OD[O_TAUA + e] = raw;
  let open = 1.0 - 0.5 * (OD[O_SHELF + a] + OD[O_SHELF + b]);
${seaFlow ? '  PH[PH_UO + gedge(e)] = open * ((1.0 - area) * IN[uOff(0) + e] + select(0.0, area * OD[O_UICE + e], OD[O_VALID + e] > 0.5));\n' : ''}  OD[O_STRESS + e] = select(raw * (1.0 - area * (1.0 - TRANSMIT)), (1.0 - area) * raw + area * OD[O_ICESTRESS + e], OD[O_VALID + e] > 0.5) * open;
}`;

export function iceDriftKernels({ K, idx, options: d, third, brine = false, turbulent = false, meltPonds = false, categories = 1 }) {
  const moving = d.rheology !== 'frozen', cavitating = d.rheology === 'cavitating', multiCat = categories > 1;
  const sinTurn = 'select(select(0.0, -ID_SIN, fe < 0.0), ID_SIN, fe > 0.0)';
  const tangential = (field) => `  var tang = 0.0;
  for (var s = 0; s < MAXEE; s++) { let slot = MAXEE * e + s; tang += MF[F_PVW + slot] * ${field(`MI[EOE + slot]`)}; }
  tang = tang / dc;`;
  const kernels = {
    iClearArrived: `${K}  let i = ${idx}; if (i >= C) { return; }
  OD[O_ARRIVED + i] = 0.0;
}`,
    iPrepareCells: multiCat ? `${K}  let i = ${idx}; if (i >= C) { return; }
  OD[O_ARRIVED + i] = 0.0; OD[O_ITOUCH + i] = 0.0; OD[O_IDSA + i] = 0.0;${meltPonds ? ' OD[O_IDPV + i] = 0.0; OD[O_IDPL + i] = 0.0;' : ''}
  let a = iceCover(i);
  if (a > 0.0) {
    let gi = gcell(i);
    var sumA = 0.0; var sumV = 0.0; var sumS = 0.0; var sumE = 0.0;
    for (var c: u32 = 0u; c < 5u; c++) {
      let cOff = i32(c) * C + i; let gOff = i32(c) * GC + gi;
      let ac = PH[PH_CATA + gOff]; let vc = PH[PH_CATV + gOff]; let sc = PH[PH_CATS + gOff];
      let ec = ac * ID_SKINC * (PH[PH_CATT + gOff] - ID_FREEZE);
      OD[O_ICA + cOff] = ac; OD[O_ICV + cOff] = vc; OD[O_ICS + cOff] = sc; OD[O_IEN_C + cOff] = ec;
      sumA += ac; sumV += vc; sumS += sc; sumE += ec;
    }
    if (!(sumA > 0.0)) {
      let b = i32(itdBracket(S[S_ICE + gi])) * C + i;
      sumA = a; sumV = a * S[S_ICE + gi]; sumS = a * PH[PH_SNOW + gi]; sumE = a * ID_SKINC * (S[S_TS + gi] - ID_FREEZE);
      OD[O_ICA + b] = sumA; OD[O_ICV + b] = sumV; OD[O_ICS + b] = sumS; OD[O_IEN_C + b] = sumE;
    }
    OD[O_IA + i] = sumA; OD[O_IV + i] = sumV; OD[O_ISN + i] = sumS; OD[O_IA0 + i] = sumA; OD[O_IV0 + i] = sumV;
    OD[O_IEN + i] = sumE; OD[O_ISA + i] = sumS * PH[PH_SNOWALB + gi];
    OD[O_IMASS + i] = ICEDENS * sumV + sumS;
${meltPonds ? '    OD[O_IPV + i] = sumA * PH[PH_PONDV + gi]; OD[O_IPL + i] = sumA * PH[PH_PONDL + gi];\n' : ''}${cavitating ? '    OD[O_IPRESS + i] = ID_STRENGTH * sumV * exp(-ID_DECAY * (1.0 - sumA));\n' : ''}  } else {
    OD[O_IA + i] = 0.0; OD[O_IV + i] = 0.0; OD[O_ISN + i] = 0.0; OD[O_IEN + i] = 0.0; OD[O_ISA + i] = 0.0; OD[O_IMASS + i] = 0.0; OD[O_IA0 + i] = 0.0; OD[O_IV0 + i] = 0.0;
    OD[O_SIGMA + i] = 0.0;${meltPonds ? ' OD[O_IPV + i] = 0.0; OD[O_IPL + i] = 0.0;' : ''}
    for (var c: u32 = 0u; c < 5u; c++) { let cOff = i32(c) * C + i; OD[O_ICA + cOff] = 0.0; OD[O_ICV + cOff] = 0.0; OD[O_ICS + cOff] = 0.0; OD[O_IEN_C + cOff] = 0.0; }
  }
}` : `${K}  let i = ${idx}; if (i >= C) { return; }
  OD[O_ARRIVED + i] = 0.0; OD[O_ITOUCH + i] = 0.0;
  let a = iceCover(i);
  if (a > 0.0) {
    let gi = gcell(i);
    let v = a * S[S_ICE + gi]; let sn = a * PH[PH_SNOW + gi];
    OD[O_IA + i] = a; OD[O_IV + i] = v; OD[O_ISN + i] = sn; OD[O_IA0 + i] = a; OD[O_IV0 + i] = v;
    OD[O_IEN + i] = a * ID_SKINC * (S[S_TS + gi] - ID_FREEZE); OD[O_ISA + i] = sn * PH[PH_SNOWALB + gi];
    OD[O_IMASS + i] = ICEDENS * v + sn;
${brine ? '    OD[O_IBR + i] = a * PH[PH_BRINE + gi];\n' : ''}${meltPonds ? '    OD[O_IPV + i] = a * PH[PH_PONDV + gi]; OD[O_IPL + i] = a * PH[PH_PONDL + gi];\n' : ''}${cavitating ? '    OD[O_IPRESS + i] = ID_STRENGTH * v * exp(-ID_DECAY * (1.0 - a));\n' : ''}  } else {
    OD[O_IA + i] = 0.0; OD[O_IV + i] = 0.0; OD[O_ISN + i] = 0.0; OD[O_IEN + i] = 0.0; OD[O_ISA + i] = 0.0; OD[O_IMASS + i] = 0.0; OD[O_IA0 + i] = 0.0; OD[O_IV0 + i] = 0.0;
    OD[O_SIGMA + i] = 0.0;${brine ? ' OD[O_IBR + i] = 0.0;' : ''}${meltPonds ? ' OD[O_IPV + i] = 0.0; OD[O_IPL + i] = 0.0;' : ''}
  }
}`,
    iPrepareEdges: `${K}  let e = ${idx}; if (e >= E) { return; }
  OD[O_VALID + e] = 0.0; OD[O_IACT + e] = 0.0; OD[O_IUPD + e] = 0.0;
  if (OD[O_IDYN + e] < 0.5) { return; }
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  let area = OD[O_IA + a] + OD[O_IA + b];
  if (!(area > 0.0)) {
${moving ? '    OD[O_UICE + e] = 0.0;\n' : ''}    return;
  }
  OD[O_IACT + e] = 1.0;
${moving ? `  let dc = MF[F_DC + e];
  let ae = 0.5 * area;
  OD[O_IAE + e] = ae; OD[O_IMU + e] = (OD[O_IMASS + a] + OD[O_IMASS + b]) / area;
${tangential((other) => `IN[uOff(0) + ${other}]`)}
  let uw = IN[uOff(0) + e];
  OD[O_IUW + e] = uw; OD[O_IUWT + e] = tang;
  OD[O_ITILT + e] = OGRAV * (OD[O_ETA + b] - OD[O_ETA + a]) / dc;
  OD[O_ITAU + e] = rawStress(e, a, b);
  if (ae < ID_DYNCONC) { OD[O_UICE + e] = uw; } else { OD[O_IUPD + e] = 1.0; OD[O_IUN + e] = OD[O_UICE + e]; }
` : ''}}`,
  };
  if (moving) {
    const momentum = (cur, next) => `${K}  let e = ${idx}; if (e >= E) { return; }
  let c = OD[O_${cur} + e];
  if (OD[O_IUPD + e] < 0.5) { OD[O_${next} + e] = c; return; }
  let dc = MF[F_DC + e]; let fe = OD[O_FEDGE + e];
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  var tang = 0.0; var cor = 0.0;
  for (var s = 0; s < MAXEE; s++) {
    let slot = MAXEE * e + s; let other = MI[EOE + slot]; let w = MF[F_PVW + slot] * OD[O_${cur} + other];
    tang += w; cor += w * (fe + OD[O_FEDGE + other]);
  }
  tang = tang / dc; cor = cor * 0.5 / dc;
  let uw = OD[O_IUW + e]; let dn = uw - c; let dtn = OD[O_IUWT + e] - tang;
  let dr = ID_DRAG * max(sqrt(dn * dn + dtn * dtn), ID_FLOOR);
  let sinT = ${sinTurn};
  let mu = OD[O_IMU + e]; let k = P[0] / mu; let drag = k * dr * ID_COS; let bet = max(P[2], drag);
  ${cavitating ? 'let force = (OD[O_SIGMA + b] - OD[O_SIGMA + a]) / (2.0 * dc * OD[O_IAE + e]);' : 'let force = 0.0;'}
  let rhs = OD[O_ITAU + e] + dr * (uw * ID_COS - dtn * sinT) + mu * (cor - OD[O_ITILT + e]) + force;
  let un = (bet * c + OD[O_IUN + e] + k * rhs) / (1.0 + bet + drag);
  OD[O_${next} + e] = clamp(un, -ID_LIMIT, ID_LIMIT);
}`;
    kernels.iMomentumAB = momentum('UICE', 'UALT');
    kernels.iMomentumBA = momentum('UALT', 'UICE');
    kernels.iCopy = `${K}  let e = ${idx}; if (e >= E) { return; }
  OD[O_UICE + e] = OD[O_UALT + e];
}`;
    kernels.iStressOut = `${K}  let e = ${idx}; if (e >= E) { return; }
  if (OD[O_IACT + e] < 0.5) { return; }
  let dc = MF[F_DC + e]; let fe = OD[O_FEDGE + e];
${tangential((other) => `OD[O_UICE + ${other}]`)}
  let dn = OD[O_IUW + e] - OD[O_UICE + e]; let dtn = OD[O_IUWT + e] - tang;
  let dr = ID_DRAG * max(sqrt(dn * dn + dtn * dtn), ID_FLOOR);
  OD[O_ICESTRESS + e] = -dr * (dn * ID_COS - dtn * ${sinTurn});
  OD[O_VALID + e] = 1.0;
}`;
  }
  if (cavitating) {
    const stress = (cur) => `${K}  let i = ${idx}; if (i >= C) { return; }
  if (OD[O_IA + i] <= 0.0) { return; }
  var div = 0.0;
  for (var m = 0; m < MAXE; m++) { let e = MI[EOC + MAXE * i + m]; div += f32(MI[ESC + MAXE * i + m]) * MF[F_DV + e] * OD[O_${cur} + e]; }
  div = div / MF[F_AREA + i];
  let want = select(0.0, 2.0 * OD[O_IPRESS + i] * div / max(-div, ID_DMIN), div < 0.0);
  OD[O_SIGMA + i] += (want - OD[O_SIGMA + i]) / P[1];
}`;
    kernels.iStressA = stress('UICE');
    kernels.iStressB = stress('UALT');
  }
  if (multiCat) {
    kernels.iFluxCat = `${K}  let e = ${idx}; if (e >= E) { return; }
  OD[O_IFLX + e] = 0.0; OD[O_IFA + e] = 0.0; OD[O_IFV + e] = 0.0; OD[O_IFS + e] = 0.0; OD[O_IFE + e] = 0.0; OD[O_IFSA + e] = 0.0;${meltPonds ? ' OD[O_IFPV + e] = 0.0; OD[O_IFPL + e] = 0.0;' : ''}
  if (OD[O_IACT + e] < 0.5) { return; }
  let u = OD[O_UICE + e];
  if (u == 0.0) { return; }
  let c = i32(P[4]); let cBase = O_ICA + c * C;
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  let forward = u > 0.0;
  let up = select(b, a, forward); let down = select(a, b, forward);
  let wet = OD[cBase + up];
  if (!(wet > 0.0)) { return; }
  var cover = wet; var thick = catHi(c, up); var snowy = catSi(c, up); var skin = catDi(c, up); var albedo = aiOf(up);
${meltPonds ? '  var pvol = pviOf(up); var plid = pliOf(up);\n' : ''}${third ? `  let beyond = i32(OD[O_BEY + 2 * e + select(1, 0, forward)]);
  if (openCell(beyond)) {
    let ratio = MF[F_DC + e] / MF[F_DC + i32(OD[O_BED + 2 * e + select(1, 0, forward)])];
    cover = max(0.0, limitedValue(wet, OD[cBase + down], OD[cBase + beyond], ratio));
    if (OD[cBase + down] > 0.0 && OD[cBase + beyond] > 0.0) {
      thick = limitedValue(thick, catHi(c, down), catHi(c, beyond), ratio); snowy = limitedValue(snowy, catSi(c, down), catSi(c, beyond), ratio);
      skin = limitedValue(skin, catDi(c, down), catDi(c, beyond), ratio); albedo = limitedValue(albedo, aiOf(down), aiOf(beyond), ratio);
${meltPonds ? '      pvol = limitedValue(pvol, pviOf(down), pviOf(beyond), ratio); plid = limitedValue(plid, pliOf(down), pliOf(beyond), ratio);\n' : ''}    }
  }
` : ''}  let fA = u * cover;
  OD[O_IFLX + e] = 1.0; OD[O_IFA + e] = fA; OD[O_IFV + e] = fA * thick; OD[O_IFS + e] = fA * snowy; OD[O_IFE + e] = fA * skin; OD[O_IFSA + e] = fA * snowy * albedo;${meltPonds ? ' OD[O_IFPV + e] = fA * pvol; OD[O_IFPL + e] = fA * plid;' : ''}
}`;
    kernels.iUpdateCat = `${K}  let i = ${idx}; if (i >= C) { return; }
  var moved = false;
  var dA = 0.0; var dV = 0.0; var dS = 0.0; var dE = 0.0; var dSa = 0.0;${meltPonds ? ' var dPV = 0.0; var dPL = 0.0;' : ''}
  for (var m = 0; m < MAXE; m++) {
    let e = MI[EOC + MAXE * i + m]; let sg = f32(MI[ESC + MAXE * i + m]);
    if (sg != 0.0 && OD[O_IFLX + e] > 0.5) {
      moved = true;
      let scale = sg * P[3] * MF[F_DV + e];
      dA -= scale * OD[O_IFA + e]; dV -= scale * OD[O_IFV + e]; dS -= scale * OD[O_IFS + e]; dE -= scale * OD[O_IFE + e]; dSa -= scale * OD[O_IFSA + e];${meltPonds ? ' dPV -= scale * OD[O_IFPV + e]; dPL -= scale * OD[O_IFPL + e];' : ''}
    }
  }
  if (!moved) { return; }
  let omega = MF[F_AREA + i]; let cOff = i32(P[4]) * C + i;
  OD[O_ICA + cOff] = max(0.0, OD[O_ICA + cOff] + dA / omega);
  OD[O_ICV + cOff] = max(0.0, OD[O_ICV + cOff] + dV / omega);
  OD[O_ICS + cOff] = max(0.0, OD[O_ICS + cOff] + dS / omega);
  OD[O_IEN_C + cOff] += dE / omega;
  OD[O_IDSA + i] += dSa / omega;${meltPonds ? ' OD[O_IDPV + i] += dPV / omega; OD[O_IDPL + i] += dPL / omega;' : ''}
  OD[O_ITOUCH + i] = 1.0;
}`;
    kernels.iSubstepEnd = `${K}  let i = ${idx}; if (i >= C) { return; }
  if (OD[O_ITOUCH + i] < 0.5) { return; }
  var sumA = 0.0; var sumS = 0.0;
  for (var c: u32 = 0u; c < 5u; c++) { let cOff = i32(c) * C + i; sumA += OD[O_ICA + cOff]; sumS += OD[O_ICS + cOff]; }
  OD[O_IA + i] = sumA; OD[O_ISN + i] = sumS;
  OD[O_ISA + i] = max(0.0, OD[O_ISA + i] + OD[O_IDSA + i]); OD[O_IDSA + i] = 0.0;
${meltPonds ? '  OD[O_IPV + i] = max(0.0, OD[O_IPV + i] + OD[O_IDPV + i]); OD[O_IDPV + i] = 0.0;\n  OD[O_IPL + i] = max(0.0, OD[O_IPL + i] + OD[O_IDPL + i]); OD[O_IDPL + i] = 0.0;\n' : ''}}`;
    kernels.iUpdateCatLast = `${K}  let i = ${idx}; if (i >= C) { return; }
  if (OD[O_ITOUCH + i] < 0.5) { return; }
  var ca: array<f32, 5>; var cv: array<f32, 5>; var cs: array<f32, 5>; var ce: array<f32, 5>;
  var Atot0 = 0.0; var Vtot0 = 0.0; var Stot0 = 0.0; var Etot0 = 0.0;
  for (var c: u32 = 0u; c < 5u; c++) {
    let cOff = i32(c) * C + i;
    ca[c] = OD[O_ICA + cOff]; cv[c] = OD[O_ICV + cOff]; cs[c] = OD[O_ICS + cOff]; ce[c] = OD[O_IEN_C + cOff];
    Atot0 += ca[c]; Vtot0 += cv[c]; Stot0 += cs[c]; Etot0 += ce[c];
  }
  var Sa1 = max(0.0, OD[O_ISA + i] + OD[O_IDSA + i]); OD[O_IDSA + i] = 0.0;
${meltPonds ? '  let PV1 = max(0.0, OD[O_IPV + i] + OD[O_IDPV + i]); OD[O_IDPV + i] = 0.0;\n  let PL1 = max(0.0, OD[O_IPL + i] + OD[O_IDPL + i]); OD[O_IDPL + i] = 0.0;\n' : ''}  let gi = gcell(i);
  OD[O_PREVVOL + i] += Vtot0 - OD[O_IV0 + i];
  let started = OD[O_IA0 + i];
  var sDrop = 0.0;
  if (Atot0 > ID_MAXCONC) {
    for (var rPass: u32 = 0u; rPass < 5u; rPass++) {
      var Atot = 0.0;
      for (var n: u32 = 0u; n < 5u; n++) { Atot += ca[n]; }
      let dClose = Atot - ID_MAXCONC;
      if (!(dClose > 1.0e-7)) { break; }
      var p: array<f32, 5>; var kRdg: array<f32, 5>;
      var G = 0.0; var nClose = 0.0;
      for (var n: u32 = 0u; n < 5u; n++) {
        p[n] = 0.0; kRdg[n] = 2.0;
        if (!(ca[n] > 0.0)) { continue; }
        let Gn = G + ca[n] / Atot;
        p[n] = (exp(-G / RDG_ASTAR) - exp(-Gn / RDG_ASTAR)) / RDG_NORM;
        G = Gn;
        let hn = cv[n] / ca[n];
        let kn = select(clamp((hn + sqrt(RDG_HSTAR * hn)) / hn, 2.0, 5.0), 2.0, hn < RDG_RAFT);
        kRdg[n] = kn;
        nClose += p[n] * (1.0 - 1.0 / kn);
      }
      if (!(nClose > 0.0)) { break; }
      let Ardg = dClose / nClose;
      var da: array<f32, 5>; var dv: array<f32, 5>; var ds: array<f32, 5>; var de: array<f32, 5>;
      for (var n: u32 = 0u; n < 5u; n++) { da[n] = 0.0; dv[n] = 0.0; ds[n] = 0.0; de[n] = 0.0; }
      for (var n: u32 = 0u; n < 5u; n++) {
        if (!(ca[n] > 0.0 && p[n] > 0.0)) { continue; }
        let take = min(ca[n], p[n] * Ardg);
        if (!(take > 0.0)) { continue; }
        let f = take / ca[n]; let kn = kRdg[n];
        let tv = f * cv[n]; let ts = f * cs[n]; let te = f * ce[n];
        let aNew = take / kn; let hNew = tv / aNew;
        let sKeep = RDG_FSNOW * ts;
        sDrop += ts - sKeep;
        let m = itdBracket(hNew);
        da[n] -= take; dv[n] -= tv; ds[n] -= ts; de[n] -= te;
        da[m] += aNew; dv[m] += tv; ds[m] += sKeep; de[m] += te;
      }
      for (var n: u32 = 0u; n < 5u; n++) {
        ca[n] = max(0.0, ca[n] + da[n]); cv[n] = max(0.0, cv[n] + dv[n]);
        cs[n] = max(0.0, cs[n] + ds[n]); ce[n] += de[n];
      }
    }
    var Arem = 0.0;
    for (var n: u32 = 0u; n < 5u; n++) { Arem += ca[n]; }
    if (Arem > ID_MAXCONC) { let sc = ID_MAXCONC / Arem; for (var n: u32 = 0u; n < 5u; n++) { ca[n] *= sc; } }
    if (Stot0 > 0.0) { Sa1 *= max(0.0, Stot0 - sDrop) / Stot0; }
  }
  var na: array<f32, 5>; var nv: array<f32, 5>; var ns: array<f32, 5>; var ne: array<f32, 5>;
  for (var n: u32 = 0u; n < 5u; n++) { na[n] = 0.0; nv[n] = 0.0; ns[n] = 0.0; ne[n] = 0.0; }
  for (var n: u32 = 0u; n < 5u; n++) {
    if (ca[n] > 0.0) {
      let m = itdBracket(cv[n] / ca[n]);
      na[m] += ca[n]; nv[m] += cv[n]; ns[m] += cs[n]; ne[m] += ce[n];
    } else if (cv[n] != 0.0 || cs[n] != 0.0 || ce[n] != 0.0) {
      na[n] += ca[n]; nv[n] += cv[n]; ns[n] += cs[n]; ne[n] += ce[n];
    }
  }
  var A1 = 0.0; var V1 = 0.0; var S1 = 0.0; var E1 = 0.0;
  for (var n: u32 = 0u; n < 5u; n++) { A1 += na[n]; V1 += nv[n]; S1 += ns[n]; E1 += ne[n]; }
  let Sraw = S1 + sDrop;
  let tidy = A1 >= ID_MINCONC || (V1 <= ID_MAXH * A1 && Sraw <= ID_MAXSNOW * A1 && E1 >= ID_EMIN * A1 && E1 <= ID_EMAX * A1);
  if (A1 < ID_GONECONC || V1 < ID_GONEVOL || !tidy) {
    let base = ${turbulent ? 'select(S[S_TS + gi], ID_FREEZE + PH[PH_WHEAT + gi] / PH[PH_CAP + gi], started > 0.0)' : 'select(S[S_TS + gi], ID_FREEZE, started > 0.0)'};
    S[S_TS + gi] = base + (E1 - ID_LATENT * V1 - ID_LFUS * Sraw) / PH[PH_CAP + gi];
    S[S_ICE + gi] = 0.0; PH[PH_SNOW + gi] = 0.0; PH[PH_SNOWALB + gi] = ID_FRESH; PH[PH_CONC + gi] = 0.0;${meltPonds ? ' PH[PH_PONDV + gi] = 0.0; PH[PH_PONDL + gi] = 0.0;' : ''}${turbulent ? ' PH[PH_WHEAT + gi] = 0.0;' : ''}
    for (var n: u32 = 0u; n < 5u; n++) { let gOff = i32(n) * GC + gi; PH[PH_CATA + gOff] = 0.0; PH[PH_CATV + gOff] = 0.0; PH[PH_CATS + gOff] = 0.0; PH[PH_CATT + gOff] = ID_FREEZE; }
    return;
  }
  if (started == 0.0) { OD[O_WATERT + i] = S[S_TS + gi]; OD[O_ARRIVED + i] = 1.0;${turbulent ? ' PH[PH_WHEAT + gi] = select(0.0, PH[PH_CAP + gi] * (S[S_TS + gi] - ID_FREEZE), PH[PH_WET + gi] > 0.5);' : ''} }
  if (sDrop > 0.0) {
    let Qdrop = ID_LFUS * sDrop;
${turbulent ? '    PH[PH_WHEAT + gi] -= Qdrop;\n' : '    PH[PH_OFLUX + gi] -= Qdrop / P[0]; OD[O_HELD + i] -= Qdrop;\n'}  }
  for (var n: u32 = 0u; n < 5u; n++) {
    let gOff = i32(n) * GC + gi;
    PH[PH_CATA + gOff] = na[n]; PH[PH_CATV + gOff] = nv[n]; PH[PH_CATS + gOff] = ns[n];
    PH[PH_CATT + gOff] = select(ID_FREEZE, ID_FREEZE + ne[n] / (na[n] * ID_SKINC), na[n] > 0.0);
  }
  S[S_ICE + gi] = V1 / A1; PH[PH_CONC + gi] = A1; PH[PH_SNOW + gi] = S1 / A1;
  S[S_TS + gi] = ID_FREEZE + E1 / (A1 * ID_SKINC);
${meltPonds ? '  PH[PH_PONDV + gi] = PV1 / A1; PH[PH_PONDL + gi] = PL1 / A1;\n' : ''}  PH[PH_SNOWALB + gi] = select(ID_FRESH, min(1.0, Sa1 / S1), S1 > 0.0);
}`;
    return kernels;
  }
  kernels.iFlux = `${K}  let e = ${idx}; if (e >= E) { return; }
  OD[O_IFLX + e] = 0.0; OD[O_IFA + e] = 0.0; OD[O_IFV + e] = 0.0; OD[O_IFS + e] = 0.0; OD[O_IFE + e] = 0.0; OD[O_IFSA + e] = 0.0;${brine ? ' OD[O_IFB + e] = 0.0;' : ''}${meltPonds ? ' OD[O_IFPV + e] = 0.0; OD[O_IFPL + e] = 0.0;' : ''}
  if (OD[O_IACT + e] < 0.5) { return; }
  let u = OD[O_UICE + e];
  if (u == 0.0) { return; }
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  let forward = u > 0.0;
  let up = select(b, a, forward); let down = select(a, b, forward);
  let wet = OD[O_IA + up];
  if (!(wet > 0.0)) { return; }
  var cover = wet; var thick = hiOf(up); var snowy = siOf(up); var skin = diOf(up); var albedo = aiOf(up);
${brine ? '  var held = biOf(up);\n' : ''}${meltPonds ? '  var pvol = pviOf(up); var plid = pliOf(up);\n' : ''}${third ? `  let beyond = i32(OD[O_BEY + 2 * e + select(1, 0, forward)]);
  if (openCell(beyond)) {
    let ratio = MF[F_DC + e] / MF[F_DC + i32(OD[O_BED + 2 * e + select(1, 0, forward)])];
    cover = max(0.0, limitedValue(wet, OD[O_IA + down], OD[O_IA + beyond], ratio));
    if (OD[O_IA + down] > 0.0 && OD[O_IA + beyond] > 0.0) {
      thick = limitedValue(thick, hiOf(down), hiOf(beyond), ratio); snowy = limitedValue(snowy, siOf(down), siOf(beyond), ratio);
      skin = limitedValue(skin, diOf(down), diOf(beyond), ratio); albedo = limitedValue(albedo, aiOf(down), aiOf(beyond), ratio);
${brine ? '      held = limitedValue(held, biOf(down), biOf(beyond), ratio);\n' : ''}${meltPonds ? '      pvol = limitedValue(pvol, pviOf(down), pviOf(beyond), ratio); plid = limitedValue(plid, pliOf(down), pliOf(beyond), ratio);\n' : ''}    }
  }
` : ''}  let fA = u * cover;
  OD[O_IFLX + e] = 1.0; OD[O_IFA + e] = fA; OD[O_IFV + e] = fA * thick; OD[O_IFS + e] = fA * snowy; OD[O_IFE + e] = fA * skin; OD[O_IFSA + e] = fA * snowy * albedo;${brine ? ' OD[O_IFB + e] = fA * held;' : ''}${meltPonds ? ' OD[O_IFPV + e] = fA * pvol; OD[O_IFPL + e] = fA * plid;' : ''}
}`;
  const update = (last) => `${K}  let i = ${idx}; if (i >= C) { return; }
  var moved = false;
  var dA = 0.0; var dV = 0.0; var dS = 0.0; var dE = 0.0; var dSa = 0.0;${brine ? ' var dB = 0.0;' : ''}${meltPonds ? ' var dPV = 0.0; var dPL = 0.0;' : ''}
  for (var m = 0; m < MAXE; m++) {
    let e = MI[EOC + MAXE * i + m]; let sg = f32(MI[ESC + MAXE * i + m]);
    if (sg != 0.0 && OD[O_IFLX + e] > 0.5) {
      moved = true;
      let scale = sg * P[3] * MF[F_DV + e];
      dA -= scale * OD[O_IFA + e]; dV -= scale * OD[O_IFV + e]; dS -= scale * OD[O_IFS + e]; dE -= scale * OD[O_IFE + e]; dSa -= scale * OD[O_IFSA + e];${brine ? ' dB -= scale * OD[O_IFB + e];' : ''}${meltPonds ? ' dPV -= scale * OD[O_IFPV + e]; dPL -= scale * OD[O_IFPL + e];' : ''}
    }
  }
  if (!(moved${last ? ' || OD[O_ITOUCH + i] > 0.5' : ''})) { return; }
  let omega = MF[F_AREA + i];
  let A1 = max(0.0, OD[O_IA + i] + dA / omega); let V1 = max(0.0, OD[O_IV + i] + dV / omega); let S1 = max(0.0, OD[O_ISN + i] + dS / omega);
  let E1 = OD[O_IEN + i] + dE / omega; let Sa1 = max(0.0, OD[O_ISA + i] + dSa / omega);
${brine ? '  let B1 = max(0.0, OD[O_IBR + i] + dB / omega);\n' : ''}${meltPonds ? '  let PV1 = max(0.0, OD[O_IPV + i] + dPV / omega); let PL1 = max(0.0, OD[O_IPL + i] + dPL / omega);\n' : ''}${last ? `  let gi = gcell(i);
  OD[O_PREVVOL + i] += V1 - OD[O_IV0 + i];
  let started = OD[O_IA0 + i];
  let full = min(A1, ID_MAXCONC);
  let tidy = full >= ID_MINCONC || (V1 <= ID_MAXH * full && S1 <= ID_MAXSNOW * full && E1 >= ID_EMIN * full && E1 <= ID_EMAX * full);
  if (full < ID_GONECONC || V1 < ID_GONEVOL || !tidy) {
    let base = ${turbulent ? 'select(S[S_TS + gi], ID_FREEZE + PH[PH_WHEAT + gi] / PH[PH_CAP + gi], started > 0.0)' : 'select(S[S_TS + gi], ID_FREEZE, started > 0.0)'};
    S[S_TS + gi] = base + (E1${brine ? ' + B1' : ''} - ID_LATENT * V1 - ID_LFUS * S1) / PH[PH_CAP + gi];
    S[S_ICE + gi] = 0.0; PH[PH_SNOW + gi] = 0.0; PH[PH_SNOWALB + gi] = ID_FRESH; PH[PH_CONC + gi] = 0.0;${brine ? ' PH[PH_BRINE + gi] = 0.0;' : ''}${meltPonds ? ' PH[PH_PONDV + gi] = 0.0; PH[PH_PONDL + gi] = 0.0;' : ''}${turbulent ? ' PH[PH_WHEAT + gi] = 0.0;' : ''}
    return;
  }
  if (started == 0.0) { OD[O_WATERT + i] = S[S_TS + gi]; OD[O_ARRIVED + i] = 1.0;${turbulent ? ' PH[PH_WHEAT + gi] = select(0.0, PH[PH_CAP + gi] * (S[S_TS + gi] - ID_FREEZE), PH[PH_WET + gi] > 0.5);' : ''} }
  S[S_ICE + gi] = V1 / full; PH[PH_CONC + gi] = full; PH[PH_SNOW + gi] = S1 / full;
  S[S_TS + gi] = ID_FREEZE + E1 / (full * ID_SKINC);
${brine ? '  PH[PH_BRINE + gi] = B1 / full;\n' : ''}${meltPonds ? '  PH[PH_PONDV + gi] = PV1 / full; PH[PH_PONDL + gi] = PL1 / full;\n' : ''}  PH[PH_SNOWALB + gi] = select(ID_FRESH, min(1.0, Sa1 / S1), S1 > 0.0);
}` : `  OD[O_IA + i] = A1; OD[O_IV + i] = V1; OD[O_ISN + i] = S1; OD[O_IEN + i] = E1; OD[O_ISA + i] = Sa1; OD[O_ITOUCH + i] = 1.0;${brine ? ' OD[O_IBR + i] = B1;' : ''}${meltPonds ? ' OD[O_IPV + i] = PV1; OD[O_IPL + i] = PL1;' : ''}
}`}`;
  kernels.iUpdateMid = update(false);
  kernels.iUpdateLast = update(true);
  return kernels;
}
