import { getDevice, bufferKey, storageBuffer, emptyBuffer, readBuffer, readRanges, readAcross, reductionKernel, finishReduction, reductionGroups as groupsOf, writeInPieces, WRITE_PIECE } from './device.module.js';
import { sigmaInterfaces, sigmaGridName, R_DRY, CP_DRY, P0, GRAVITY, VIRTUAL_FACTOR, DIVERGENCE_SURFACES, TEMPERATURE_CLOSURES, STANDARD_TEMPERATURE, VERTICAL_ADVECTION, THETA_FACES, hybridWeights, logSigmaSteps } from '../dynamics/sigmaCore.module.js';
import { sunDirection, sunDistance, DEFAULT_ORBIT, DEFAULT_SHORTWAVE, DAY, nearestLayer, STABILITY_SIGMA, UNDECIDED, RAYLEIGH_BANDS, LAND_AEROSOL, SEA_AEROSOL, CLOUD_OPTICS, DECORRELATION_LENGTH, DECORRELATION_SLOPE, GREENHOUSE_GASES, OZONE_COLUMN, YEAR, NEAR_INFRARED_RAYLEIGH, VISIBLE_FRACTION } from '../physics/radiation.module.js';
import { VAPOR_STRENGTH } from '../physics/shortwaveGases.module.js';
import { createAerosolSampler, loadAerosol, AEROSOL_FIELD, AEROSOL_FIELDS, AEROSOL_PHASE_SCALE, PROGNOSTIC_PHASE_SCALE, DEFAULT_AEROSOL, aerosolComponents } from '../aerosol.module.js';
import { prognosticAerosolKernels } from './prognosticAerosol.gpu.js';
import { physicsConstants, physicsFunctions, PHYSICS_KERNELS, physicsKernel, ADJUST_KERNELS, boundaryLayerDiagnosis, relativeWindKernels, virtualDensityKernels, bergeronRain, freezingIceFallRain, marineStratiformRain, phaseCurveKernels, aerosolDropletKernels, cloudIceRain, cirrusFallRain, sundqvistRain, cloudIceMix, cloudIcePlume, cloudPhaseKernels, deepStoreRain, multiCatRain, midLevelPlume, sentBackMidLevel, omegaStore, rainEvaporationOptions, plumeRetype, shallowPlumeRetype, downdraftLfsPlume, unmixedTestParcelPlume, pcapeConvergencePlume, convectiveKesslerRain, landCanopyKernels, PHYSICS_PASSES, LAYERED_PASSES, layeredPass, LAYERED_SLOTS, radiationKernel, longwaveKernel, physicsSurfaceKernel, LONGWAVE_STASH_FLOATS } from './physics.gpu.js';
import { MOIST_DEFAULTS, SUBCLOUD_LAYERS, LATENT_HEAT } from '../physics/moist.module.js';
import { CLOUD_LOW_PRESSURE, CLOUD_HIGH_PRESSURE, CLOUD_OPACITY_PATH, CLOUD_SEEN, RAIN_MEMORY, SURFACE_VERTICAL_SIGMA } from '../frames.module.js';
import { SEA_DRAG, TOP_DRAG, relativeWindOf } from '../physics/surface.module.js';
import { EXCHANGE_DEFAULTS } from '../physics/exchange.module.js';
import { SNOW_AGEING, ALBEDO_PHASES, MELT_PONDS, MELT_PONDS_V2, iceExchangeOptions, DEFAULT_ICE_EXCHANGE, DEFAULT_ICE_ALBEDO_PHASES } from '../physics/ice.module.js';
import { DEEP_CAPACITY, FOREST_ARIDITY, SOIL_CARBON } from '../physics/land.module.js';
import { orographyConstants, OROGRAPHY_KERNELS } from './orography.gpu.js';
import { spongeGeometry, spongeRates as layerRates, spongeSigmaFor, SPONGE, lidFrictionRates, lidFrictionFor } from '../dynamics/sponge.module.js';
import { longwaveTableFor } from '../physics/longwave.module.js';
import { SKIN_DEFAULTS, skinOptions } from '../physics/skin.module.js';
import { lakeKernels, LAKE_SLOTS } from './lake.gpu.js';
import { JERLOV } from '../ocean/layered.module.js';
import { GRAVITY_WAVES, gravityWaveSpectrum, gravityWaveSums, gravityWaveColumns, gravityWaveBreaking, gravityWaveLid } from '../physics/gravityWaves.module.js';
import { MAX_EDGES, MAX_EDGES_ON_EDGE, meshSections, fillMeshTables } from './meshTables.gpu.js';

export { PHYSICS_PASSES };

const WORKGROUP = 64, RING_SLOTS = 16384, MAXIMUM_SURFACE_PRESSURE = 110000;
const ELEMENTS_PER_THREAD = { advance: 2, combine: 2, dissipationClear: 8 };

/*
 * The hydrostatic sigma-coordinate core of sigmaCore.module.js on the
 * GPU, in single precision. The mesh lives in one integer and one float
 * buffer, the level constants in a third; the state (pi, theta, u,
 * surfaceT, q, qc, ice) is one f32 buffer with the CPU layout inside it,
 * and the RK4 stages, the trial state and the tendency use the same
 * layout. One tendency evaluation is eight dispatches — edge mass
 * fluxes, layer divergences, the column diagnosis with dπ/dt and πσ̇,
 * kite-weighted π on vertices, potential vorticity on vertices and on
 * edges, the cell tendencies (kinetic energy, geopotential plus kinetic
 * energy, flux-form transport of θ, q and qc), and the momentum
 * tendency with the RTSK PV flux, the two pressure-gradient terms, the
 * vertical advection, the aerodynamic drag on the lowest layer and the
 * optional Rayleigh drag at the top — then a fused advance, and after the
 * four stages a fused combine. The ∇⁴ closures, the divergence damping
 * and the sponge follow once per step as in the split CPU core, and the
 * gravity-wave drag computed after the physics is applied with the
 * momentum mixing. Every kernel binds the same seven buffers in the same
 * order.
 */
export const GOAL_SLOTS = [['goalAdded', 'GOALADD'], ['goalRemoved', 'GOALREM'], ['goalCover', 'GOALVEG'], ['goalTrees', 'GOALTREE']];

export function layoutFor(mesh, K, cumulusLayers = 0, momentumLayers = 0, orographyLayers = 0, sponge = null, waves = false, formLayers = 0, subcloudLayers = 0, heldRadiation = false, skin = false, hybrid = false, lake = false, layered = false, soilDeep = 0, aerosol = false, cover = false, deep = false, countergradient = false, scalarMixing = false, seaFlow = false, brine = false, storeOmega = false, soilGoal = false, iceWater = false, cloudIce = false, prognosticAerosol = false, canopyInterception = false, meltPonds = false, iceCategories = 1, oceanBiology = false, marineDms = false) {
  const C = mesh.nCells, E = mesh.nEdges, V = mesh.nVertices, waveCells = waves ? C : 0, waveEdges = waves ? E : 0;
  const SPK = sponge ? sponge.layers : 0, SPB = sponge ? sponge.bands : 0, spongeCells = SPK ? C : 0, spongeEdges = SPK ? E : 0;
  const KC = K * C, KE = K * E, KV = K * V;
  const seq = (names) => { const out = {}; let off = 0; for (const [name, n] of names) { out[name] = off; off += n; } out.total = off; return out; };
  const base = meshSections(C, E, V);
  const MI = seq([...base.MI, ['SBC', spongeCells], ['SBS', SPK ? SPB + 1 : 0], ['SEB', spongeEdges], ['GWS', waveCells]]);
  const MF = seq([...base.MF, ['GPHIS', E], ['PHIS', C], ['SEW', MAX_EDGES * spongeCells], ['SNW', MAX_EDGES * spongeCells], ['SES', spongeEdges], ['SEE', spongeEdges], ['SEN', spongeEdges], ['GWX', 6 * waveCells], ['GWP', 4 * waveEdges], ['GWF', waveCells]]);
  const LV = seq([['SL', K], ['SU', K], ['DS', K], ['SM', K], ['TOP', K], ['CL', K], ['CM', K], ['CD', K], ['CA', K], ['CB', K], ['CT', K], ['GR', K], ['GABS', K], ['SHAPE', K], ['OZ', K], ['GASE', K], ['AER', K], ['OZS', K], ['SPG', K], ['SPMR', K], ...(hybrid ? [['HW', K], ['DLS', K]] : [])]);
  const S = seq([['PI', C], ['TH', KC], ['U', KE], ['TS', C], ['Q', KC], ['QC', KC], ['ICE', C]]);
  // The RK stages' scratch fields and the closures' share memory: neither set is read outside its own passes.
  const stage = seq([['FLUX', KE], ['QV', KV], ['QE', KE], ['PHI', KC]]), closure = seq([['LAPA', KE], ['DIVS', KC], ['CURLS', KV], ['LAP1', 3 * KC]]);
  const D = { ...stage, ...closure, ...seq([['SCRATCH', Math.max(stage.total, closure.total)], ['PSD', (K + 1) * C], ['EXL', KC], ['EXM', KC], ['THV', KC], ['GEO', KC], ['PIV', V], ['DRAG', C], ['WIND', C], ['LNPI', C], ['DISS', KE], ['SPM', 2 * SPK * SPB], ['OMG', storeOmega ? KC : 0]]) };
  const PH = seq([['SFLUX', C], ['OFLUX', C], ['CAP', C], ['ADIF', C], ['MIX', KC], ['DEPTH', C], ['RAIN', C], ['ABS', C], ['OLR', C], ['SH', C], ['EVAP', C], ['INS', C], ['REFL', C], ['TAU', C], ['CONV', C], ['COND', C], ['SWDN', C], ['LAND', C], ['DRAG', C], ['SOIL', C], ['SNOW', C], ['CONC', C], ['RUNOFF', C], ['DISCHARGE', C], ['ICELOSS', C], ['VEG', C], ['SURF', C], ['DECK', C], ['DECKF', C], ['MLMSUB', C], ['MLMCOVER', C], ['MLMWATER', C], ['MLMENT', C], ['MLMH', C], ['MLMGATE', C], ['MLMTOP', C], ['ATMSW', C], ['CONVMEAN', C], ['CONDMEAN', C], ['STEPRAIN', C], ['ENTRAIN', C], ['BUOY', C], ['USTAR', C], ['STRAT', C], ['REGIME', C], ['MIXTOP', C], ['VRAD', C], ['CTCOOL', C], ['CLOUDK', C], ['LWH', KC], ['CUMF', C], ['CUTOP', C], ['CUCOVER', cumulusLayers * C], ['CUWATER', cumulusLayers * C], ['CUFALL', KC], ['CURESERVE', KC], ['CUFROZEN', KC], ['CURAIN', C], ['CUDEEP', C], ['CUBASE', C], ['CUSHALLOW', C], ['CUSNOW', C], ['MOMU', (momentumLayers + 1) * C], ['MOMK', momentumLayers * C], ['MOMD', (momentumLayers + 1) * C], ['MOMKD', momentumLayers * C], ['MOMS', C], ['ABSSUM', C], ['ATMSUM', C], ['OLRSUM', C], ['INSSUM', C], ['REFLSUM', C], ['ASRMEAN', C], ['OLRMEAN', C], ['ALBMEAN', C], ['ABSCLRSUM', C], ['OLRCLRSUM', C], ['SWCREMEAN', C], ['LWCREMEAN', C], ['SNOWALB', C], ['CANOPY', C], ['SEASONL', C], ['SEASONW', C], ['RAINMEAN', C], ['DEMAND', C], ['SOILC', C], ['LITTERM', C], ['DECAYM', C], ['SNOWFREEV', C], ['LWSFCSUM', C], ['HEATX', C], ['REFX', C], ['SDRAG', C], ['STRESS', E], ['STRESSOK', 1], ['GWE', K * waveCells], ['GWN', K * waveCells], ['XWIND', C], ['OSTD', C], ['OANI', C], ['OORI', C], ['OSLP', C], ['OBETA', orographyLayers * C], ['OWAVE', orographyLayers * C], ['ODIR', 3 * C], ['OBLOCK', C], ['OLAUNCH', C], ['OSTRESS', E], ['OFLT', C], ['TOFD', formLayers * C], ['FSTRESS', E], ['FOG', C], ['FOGMEAN', C], ['SUBTV', subcloudLayers * C], ['PEN', C], ['TRANS', C], ['MLMK', C], ['MLMM', C], ['DECKK', C], ['DECKFROM', C],...(countergradient ? [['CG', KC], ['CGH', C], ['CGW', C]] : []), ...(scalarMixing ? [['MIXH', KC]] : []), ...(heldRadiation ? HELD_RADIATION.map((name) => [name, name === 'RADP' ? 8 : name === 'RADSW' || name === 'RADDF' ? KC : C]) : []), ...(skin ? [['WARM', C], ['COOL', C]] : []), ...(lake ? [['LAKE', LAKE_SLOTS.length * C]] : []), ...(layered ? [['LYR', LAYERED_SLOTS * C]] : []), ...Array.from({ length: soilDeep }, (_, k) => [`SOILT${k + 2}`, C]), ...(aerosol ? [['AER', AEROSOL_FIELDS * C]] : []), ...(prognosticAerosol ? [['DUST', KC], ['SALT', KC], ['BIO', KC], ['SMOKE', KC]] : []), ...(cover ? [['COVERT', C], ['COVERG', C]] : []), ...(deep ? [['DEEP', C]] : []), ...(seaFlow ? [['UO', E]] : []), ...(brine ? [['BRINE', C]] : []), ...(soilGoal ? [['GOALFILL', 12 * C], ['GOALADD', C], ['GOALREM', C], ['GOALVEG', C], ['GOALTREE', C]] : []), ...(cloudIce ? [['CICE', KC]] : []), ['T2M', C], ...(iceWater ? [['WHEAT', C], ['CONDUCT', C], ['WET', C]] : []), ...(canopyInterception ? [['CANOPYW', C]] : []), ...(meltPonds ? [['PONDV', C], ['PONDL', C]] : []), ...(iceCategories > 1 ? [['CATA', iceCategories * C], ['CATV', iceCategories * C], ['CATS', iceCategories * C], ['CATT', iceCategories * C]] : []), ...(oceanBiology ? [['CHL', C]] : []), ...(marineDms ? [['DMS', KC], ['DMSTAU', C]] : [])]);
  const FR = seq([['T', C], ['Z', C], ['RH', C], ['SPD', C], ['WIND', 3 * C], ['DP', C], ['WB', C], ['MI', C], ['W', C], ['WM', C], ['TPW', C], ['TCW', C], ['CLOW', C], ['CMID', C], ['CHIGH', C], ['CCU', C], ['CDECK', C], ['CTOP', C], ['CBASE', C], ['MSLP', C], ['TAU', 3 * C], ['RAIN', C], ['RADAR', C], ['PTYPE', C], ['RUNOFF', C], ['RDONE', C], ['PART', REDUCED.length * groupsOf(C)]]);
  return { C, E, V, K, KC, KE, KV, SPK, SPB, MI, MF, LV, S, D, PH, FR };
}

/*
 * What the physics keeps from its last full radiation call when
 * radiationEvery is more than 1 (the layers' longwave heating stays in
 * LWH): RADP the step's parameters [full call, steps the call covers,
 * the sun's turn per step], RADMU the cosine of the zenith angle the call
 * took times the sun's distance factor (P[8], 1 unless the orbit is
 * 'kepler'), RADSW the layers' shortwave heating, RADDF the share of a
 * change in the surface's upwelling longwave each layer absorbs, RADT and
 * RADTC the shares that reach space all-sky and clear-sky, and the call's
 * surface and top-of-atmosphere fluxes.
 */
const HELD_RADIATION = ['RADP', 'RADMU', 'RADSW', 'RADDF', 'RADABS', 'RADBACK', 'RADEMIT', 'RADOLR', 'RADT', 'RADSWDN', 'RADDIR', 'RADATM', 'RADTOA', 'RADREFL', 'RADCLRSW', 'RADCLROLR', 'RADTC'];

const named = (prefix, section) => Object.entries(section).filter(([k]) => k !== 'total').map(([k, v]) => `const ${prefix}${k}: i32 = ${v};`).join('\n');

/*
 * The physical constants and the offsets into LV, S, D, PH and FR, which
 * the ocean's kernels share with the atmosphere's.
 */
export function fieldConstants(L, constants) {
  return `const K: i32 = ${L.K}; const SPK: i32 = ${L.SPK}; const SPB: i32 = ${L.SPB};
const KAPPA: f32 = ${constants.kappa}; const CP: f32 = ${constants.cp}; const P0: f32 = ${constants.p0}; const GRAV: f32 = ${constants.g}; const RGAS: f32 = ${constants.R};
const VIRT: f32 = ${VIRTUAL_FACTOR}; const CDRAG: f32 = ${constants.dragCoefficient}; const GUST: f32 = ${constants.gustiness};
${named('L_', L.LV)}
${named('S_', L.S)}
${named('D_', L.D)}
${named('PH_', L.PH)}
${'CG' in L.PH ? '' : 'const PH_CG: i32 = 0; const PH_CGH: i32 = 0; const PH_CGW: i32 = 0;'}
${'MIXH' in L.PH ? 'const PH_MIXS: i32 = PH_MIXH;' : 'const PH_MIXH: i32 = 0; const PH_MIXS: i32 = PH_MIX;'}
${named('FR_', L.FR)}`;
}

/*
 * cellTendency with q and q_c at the layer interfaces under van Leer's
 * limiter, as vanLeerFace in sigmaCore.module.js (verticalAdvection
 * 'vanLeerWater').
 */
function limitedInterfaces(body) {
  const at = 'let verticalT = (lowerFlow * lowerT - upperFlow * upperT - fT * (lowerFlow - upperFlow)) / layerMass;';
  const laid = 'var lowerT = 0.0; var lowerQ = 0.0; var lowerC = 0.0; var upperT = 0.0; var upperQ = 0.0; var upperC = 0.0;';
  if (!body.includes(at) || !body.includes(laid)) throw new Error('cellTendency no longer lays the interface values as the van Leer faces expect');
  const offsets = { Q: 'S_Q', C: 'S_QC' };
  const faces = (side, above, flow) => Object.entries(offsets).map(([x, off]) => `${side}${x} = vanLeerFace(${off}, ${above}, i, ${side}${x}, ${flow});`).join(' ');
  return `fn vanLeerFace(off: i32, above: i32, i: i32, centered: f32, flow: f32) -> f32 {
  let down = flow > 0.0;
  let up = select(above + 1, above, down); let dn = select(above, above + 1, down);
  let far = select(above + 2, above - 1, down);
  let upwind = IN[off + up * C + i]; let downwind = IN[off + dn * C + i];
  let across = downwind - upwind;
  var phi = 0.0;
  if (far >= 0 && far < K) {
    let rise = upwind - IN[off + far * C + i];
    let exnerUp = D[D_EXM + up * C + i];
    let lead = rise * abs(D[D_EXM + dn * C + i] - exnerUp);
    let sum = lead + across * abs(exnerUp - D[D_EXM + far * C + i]);
    if (rise * across > 0.0 && sum != 0.0) { phi = 2.0 * lead / sum; }
  }
  let face = upwind + phi * (centered - upwind);
  return select(face, downwind, (face - downwind) * across > 0.0);
}
${body.replace(at, `if (k < K - 1) { ${faces('lower', 'k', 'lowerFlow')} }\n    if (k > 0) { ${faces('upper', 'k - 1', 'upperFlow')} }\n    ${at}`)}`;
}

/*
 * cellTendency with θ at the layer interfaces weighted as the hydrostatic
 * step weights θ_v (thetaFace 'arakawaSuarez' in sigmaCore.module.js).
 */
function hydrostaticThetaFaces(body) {
  const lower = 'lowerT = fT + t * (nextT - fT);', upper = 'upperT = aboveT + t * (fT - aboveT);';
  if (!body.includes(lower) || !body.includes(upper)) throw new Error('cellTendency no longer lays the θ faces as the hydrostatic faces expect');
  return body.replace(lower, 'lowerT = fT + (1.0 - t) * (nextT - fT);').replace(upper, 'upperT = aboveT + (1.0 - t) * (fT - aboveT);');
}

/*
 * The ∇⁴ closure's first Laplacian of T less the US Standard Atmosphere
 * at the layer's pressure (temperatureClosure 'standard').
 */
function standardReferenceClosure(body) {
  const table = (column) => `array<f32, ${STANDARD_TEMPERATURE.length}>(${STANDARD_TEMPERATURE.map((row) => row[column].toExponential(9)).join(', ')})`;
  const here = 'let hereT = IN[S_TH + idx] * D[D_EXM + idx];', there = 'sumT += dv * (IN[S_TH + row + j] * D[D_EXM + row + j] - hereT) / dc;';
  if (!body.includes(here) || !body.includes(there)) throw new Error('lapScalar1 no longer reads T as the standard-reference closure expects');
  return `const STDATM_SIGMA = ${table(0)};
const STDATM_T = ${table(1)};
const STDATM_EXPONENT = ${table(2)};
fn standardAtmosphereT(p: f32) -> f32 {
  let sigma = p / ${P0.toFixed(1)};
  var j = 0;
  for (var m = 1; m < ${STANDARD_TEMPERATURE.length}; m++) { if (STDATM_SIGMA[m] >= sigma) { j = m; } }
  return STDATM_T[j] * pow(sigma / STDATM_SIGMA[j], STDATM_EXPONENT[j]);
}
${body.replace(here, 'let hereT = IN[S_TH + idx] * D[D_EXM + idx] - standardAtmosphereT(piHere * LV[L_SM + k]);').replace(there, 'sumT += dv * (IN[S_TH + row + j] * D[D_EXM + row + j] - standardAtmosphereT(piThere[m] * LV[L_SM + k]) - hereT) / dc;')}`;
}

function prelude(L, constants) {
  const { C, E, V } = L;
  return `
const C: i32 = ${C}; const E: i32 = ${E}; const V: i32 = ${V};
const MAXE: i32 = ${MAX_EDGES}; const MAXEE: i32 = ${MAX_EDGES_ON_EDGE};
${named('', L.MI)}
${named('F_', L.MF)}
const GROUPS: i32 = ${groupsOf(C)};
${fieldConstants(L, constants)}
@group(0) @binding(0) var<storage, read_write> MI: array<i32>;
@group(0) @binding(1) var<storage, read_write> MF: array<f32>;
@group(0) @binding(2) var<storage, read_write> LV: array<f32>;
@group(0) @binding(3) var<storage, read_write> IN: array<f32>;
@group(0) @binding(4) var<storage, read_write> OUT: array<f32>;
@group(0) @binding(5) var<storage, read_write> D: array<f32>;
@group(0) @binding(6) var<storage, read_write> P: array<f32>;
@group(0) @binding(7) var<storage, read_write> PH: array<f32>;
${constants.physics}
${[['diagnoseColumn', true], ['diagnoseColumnMid', false]].map(([name, lower]) => `fn ${name}(i: i32) {
  let pi = IN[S_PI + i];
  let exner0 = pow(pi / P0, KAPPA);
  var thvBelow = 0.0; var geoBelow = 0.0;
  for (var k = K - 1; k >= 0; k--) {
    let idx = k * C + i;
    let th = IN[S_TH + idx]; let q = IN[S_Q + idx]; let qc = IN[S_QC + idx];${lower ? `
    D[D_EXL + idx] = exner0 * LV[L_CL + k];` : ''}
    D[D_EXM + idx] = exner0 * LV[L_CM + k];
    let thv = th * (1.0 + VIRT * q - qc);
    D[D_THV + idx] = thv;
    var geo = 0.0;
    if (k == K - 1) { geo = CP * exner0 * thv * LV[L_CB + K - 1] - LV[L_GR + K - 1]; }
    else { geo = geoBelow + CP * exner0 * (thvBelow * LV[L_CA + k] + thv * LV[L_CB + k]) - LV[L_GR + k]; }
    D[D_GEO + idx] = geo;
    thvBelow = thv; geoBelow = geo;
  }
}`).join('\n')}
${constants.functions}
`;
}

/*
 * The global sums behind the model's diagnostics, one partial per
 * workgroup: [name, how the partials combine, the cell's term].
 */
const REDUCED = [
  ['area', 'sum', 'a'], ['mass', 'sum', 'a * pi'], ['surfaceT', 'sum', 'a * IN[S_TS + i]'],
  ['piMin', 'min', 'pi'], ['piMax', 'max', 'pi'], ['maxWind', 'max', 'wind'],
  ['water', 'sum', 'a * water'], ['cloud', 'sum', 'a * cloud'],
  ['rain', 'sum', 'a * PH[PH_RAIN + i]'], ['recentRain', 'sum', 'a * OUT[FR_RAIN + i]'],
  ['iceArea', 'sum', 'a * cover'], ['iceVolume', 'sum', 'a * cover * max(0.0, IN[S_ICE + i])'], ['albedo', 'sum', 'a * PH[PH_ADIF + i]'],
  ['absorbedSolar', 'sum', 'a * PH[PH_ABS + i]'], ['atmosphereSolar', 'sum', 'a * PH[PH_ATMSW + i]'], ['outgoingLongwave', 'sum', 'a * PH[PH_OLR + i]'], ['sensibleHeat', 'sum', 'a * PH[PH_SH + i]'],
  ['evaporation', 'sum', 'a * PH[PH_EVAP + i]'], ['insolation', 'sum', 'a * PH[PH_INS + i]'], ['reflectedSolar', 'sum', 'a * PH[PH_REFL + i]'],
  ['absorbedSum', 'sum', 'a * PH[PH_ABSSUM + i]'], ['atmosphereSum', 'sum', 'a * PH[PH_ATMSUM + i]'], ['outgoingSum', 'sum', 'a * PH[PH_OLRSUM + i]'],
  ['insolationSum', 'sum', 'a * PH[PH_INSSUM + i]'], ['reflectedSum', 'sum', 'a * PH[PH_REFLSUM + i]'],
  ['clearAbsorbedSum', 'sum', 'a * PH[PH_ABSCLRSUM + i]'], ['clearOutgoingSum', 'sum', 'a * PH[PH_OLRCLRSUM + i]'],
  ['landArea', 'sum', 'land * a'], ['landT', 'sum', 'land * a * IN[S_TS + i]'], ['snowArea', 'sum', 'select(0.0, land * a, PH[PH_SNOW + i] > 1.0)'],
  ['soil', 'sum', 'land * a * PH[PH_SOIL + i]'],
];
const REDUCED_SETUP = `    let a = MF[F_AREA + i]; let pi = IN[S_PI + i];
    let conc = PH[PH_CONC + i]; let cover = select(0.0, select(conc, 1.0, conc <= 0.0), IN[S_ICE + i] > 0.0 && PH[PH_LAND + i] > -0.5);
    let land = select(0.0, 1.0, PH[PH_LAND + i] > 0.5);
    var water = 0.0; var cloud = 0.0; var wind = 0.0;
    for (var k = 0; k < K; k++) {
      let d = pi * LV[L_DS + k] / GRAV;
      water += d * IN[S_Q + k * C + i]; cloud += d * IN[S_QC + k * C + i];
      for (var m = 0; m < MAXE; m++) { wind = max(wind, abs(IN[S_U + k * E + MI[EOC + MAXE * i + m]])); }
    }`;

/*
 * What the page draws, computed where the state lives. frameFields
 * interpolates in ln p to the pressure P[0] (0 for the lowest layer) as
 * levels.module.js does, with the column's geopotential integrated in
 * registers, derives the comfort measures there as levels.module.js
 * does, adds the column water, cloud and sea-level pressure and the
 * surface stress at the cell, reconstructed from the edges' as the wind
 * is, and when
 * P[3] asks for it the vertical velocity at the level as
 * levels.module.js derives it from the layers' mass-flux divergences,
 * at σ = SURFACE_SIGMA when the level is the surface;
 * frameVertical then averages it with the neighbours' and folds it into
 * its memory, WM ← WM·P[4] + smoothed·(1 − P[4]).
 * frameRain folds the step accumulators into the three-hour rain,
 * S ← S·P[1] + rain, and the running runoff, which moves to RDONE for
 * the host to count when the diagnostics are taken (P[2] = 1), and
 * clears the running discharge, which the ocean has taken; when
 * P[5] is 86400 over the seconds since the last frame, it turns the
 * convective and large-scale sums into their means in mm/d, CONVMEAN and
 * CONDMEAN, and the fog's FOG into FOGMEAN, and every frame clears the
 * sums with the rain. Alike, when
 * P[6] is one over the steps since the last frame, the sums of the
 * radiation over those steps become the means ASRMEAN and OLRMEAN and
 * the albedo ALBMEAN (reflected over incoming summed, 0 where no sun
 * rose), with clearSkyPass the cloud effects SWCREMEAN (absorbed less
 * clear-sky absorbed) and LWCREMEAN (clear-sky less all-sky outgoing),
 * and every frame clears those sums too. When P[7] asks for them
 * frameFields also finds where light from above and from below first meets
 * the column's cloud, as visibleCloudHeights() in frames.module.js does,
 * with the layers' heights integrated in registers and the deck's water in
 * the lowest layer reaching the deck's top.
 */
const COMFORT_WGSL = `
fn dewPointC(t: f32, rh: f32) -> f32 {
  let g = log(clamp(rh, 1e-3, 1.0)) + 17.625 * t / (243.04 + t);
  return 243.04 * g / (17.625 - g);
}
fn wetBulbC(t: f32, rh: f32) -> f32 {
  let p = 100.0 * clamp(rh, 0.05, 0.99);
  return t * atan(0.151977 * sqrt(p + 8.313659)) + atan(t + p) - atan(p - 1.676331) + 0.00391838 * pow(p, 1.5) * atan(0.023101 * p) - 4.686035;
}
fn heatIndexC(t: f32, rh: f32) -> f32 {
  let f = t * 9.0 / 5.0 + 32.0; let r = 100.0 * clamp(rh, 0.0, 1.0);
  var hi = -42.379 + 2.04901523 * f + 10.14333127 * r - 0.22475541 * f * r - 6.83783e-3 * f * f - 5.481717e-2 * r * r + 1.22874e-3 * f * f * r + 8.5282e-4 * f * r * r - 1.99e-6 * f * f * r * r;
  if (r < 13.0 && f <= 112.0) { hi -= ((13.0 - r) / 4.0) * sqrt(max(0.0, (17.0 - abs(f - 95.0)) / 17.0)); }
  else if (r > 85.0 && f <= 87.0) { hi += ((r - 85.0) / 10.0) * ((87.0 - f) / 5.0); }
  return (hi - 32.0) * 5.0 / 9.0;
}
fn windChillC(t: f32, v: f32) -> f32 {
  let k = 3.6 * v;
  if (k < 4.8) { return t; }
  let p = pow(k, 0.16);
  return 13.12 + 0.6215 * t - 11.37 * p + 0.3965 * t * p;
}
fn miseryC(t: f32, rh: f32, v: f32) -> f32 {
  if (t >= 26.7) { return max(t, heatIndexC(t, rh)); }
  if (t <= 10.0) { return min(t, windChillC(t, v)); }
  return t;
}
`;

const FRAME_KERNELS = {
  frameFields: `${COMFORT_WGSL}
const CLOUD_LOW_P: f32 = ${CLOUD_LOW_PRESSURE.toFixed(1)}; const CLOUD_HIGH_P: f32 = ${CLOUD_HIGH_PRESSURE.toFixed(1)};
const CLOUD_PATH: f32 = ${CLOUD_OPACITY_PATH}; const CLOUD_SEEN_OPACITY: f32 = ${CLOUD_SEEN}; const SURFACE_SIGMA: f32 = ${SURFACE_VERTICAL_SIGMA.toFixed(3)};
@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let pi = IN[S_PI + i];
  let exner0 = pow(pi / P0, KAPPA);
  let pressure = P[0];
  var k = K - 2;
  if (pressure > 0.0) { k = 0; while (k < K - 2 && pi * LV[L_SM + k + 1] < pressure) { k++; } }
  var geo = 0.0; var thvBelow = 0.0; var geoK = 0.0; var geoK1 = 0.0;
  for (var j = K - 1; j >= k; j--) {
    let n = j * C + i;
    let thv = IN[S_TH + n] * (1.0 + VIRT * IN[S_Q + n] - IN[S_QC + n]);
    if (j == K - 1) { geo = CP * exner0 * thv * LV[L_CB + j] - LV[L_GR + j]; }
    else { geo = geo + CP * exner0 * (thvBelow * LV[L_CA + j] + thv * LV[L_CB + j]) - LV[L_GR + j]; }
    if (j == k + 1) { geoK1 = geo + LV[L_GABS + j]; }
    if (j == k) { geoK = geo + LV[L_GABS + j]; }
    thvBelow = thv;
  }
  let pk = pi * LV[L_SM + k]; let pk1 = pi * LV[L_SM + k + 1];
  var t = 1.0;
  if (pressure > 0.0) { t = (log(pressure) - log(pk)) / (log(pk1) - log(pk)); }
  let tw = clamp(t, 0.0, 1.0);
  let wind = cellWind(i, k) + tw * (cellWind(i, k + 1) - cellWind(i, k));
  let n = k * C + i; let n1 = n + C;
  let tk = IN[S_TH + n] * exner0 * LV[L_CM + k]; let tk1 = IN[S_TH + n1] * exner0 * LV[L_CM + k + 1];
  let temperature = tk + tw * (tk1 - tk);
  let lowest = pi * LV[L_SM + K - 1];
  var here = lowest;
  if (pressure > 0.0) { here = min(pressure, lowest); }
  let q = IN[S_Q + n] + tw * (IN[S_Q + n1] - IN[S_Q + n]);
  let phis = MF[F_PHIS + i];
  var height = (geoK + t * (geoK1 - geoK) + phis) / GRAV;
  if (t > 1.0) { height = (geoK1 + phis - RGAS * tk1 * log(pressure / lowest)) / GRAV; }
  let rh = min(1.5, q / qsat(temperature, here)); let speed = length(wind); let celsius = temperature - 273.15;
  OUT[FR_T + i] = temperature; OUT[FR_Z + i] = height; OUT[FR_RH + i] = rh;
  OUT[FR_SPD + i] = speed;
  OUT[FR_DP + i] = dewPointC(celsius, rh) + 273.15; OUT[FR_WB + i] = wetBulbC(celsius, rh) + 273.15; OUT[FR_MI + i] = miseryC(celsius, rh, speed) + 273.15;
  OUT[FR_WIND + 3 * i] = wind.x; OUT[FR_WIND + 3 * i + 1] = wind.y; OUT[FR_WIND + 3 * i + 2] = wind.z;
  var stress = vec3<f32>(0.0, 0.0, 0.0);
  for (var m = 0; m < MAXE; m++) {
    let e = MI[EOC + MAXE * i + m];
    stress += abs(f32(MI[ESC + MAXE * i + m])) * 0.5 * MF[F_DC + e] * MF[F_DV + e] * PH[PH_STRESS + e] * vec3<f32>(MF[F_NEDGE + 3 * e], MF[F_NEDGE + 3 * e + 1], MF[F_NEDGE + 3 * e + 2]);
  }
  stress = stress / MF[F_AREA + i];
  OUT[FR_TAU + 3 * i] = stress.x; OUT[FR_TAU + 3 * i + 1] = stress.y; OUT[FR_TAU + 3 * i + 2] = stress.z;
  var water = 0.0; var cloud = 0.0; var low = 0.0; var mid = 0.0; var high = 0.0; var cumulus = 0.0; var cleanCloud = 0.0;
  for (var j = 0; j < K; j++) {
    let d = pi * LV[L_DS + j] / GRAV; let condensed = d * IN[S_QC + j * C + i]; let p = pi * LV[L_SM + j];
    water += d * IN[S_Q + j * C + i]; cloud += condensed; cleanCloud += d * max(0.0, IN[S_QC + j * C + i]);
    if (p > CLOUD_LOW_P) { low += condensed; } else if (p > CLOUD_HIGH_P) { mid += condensed; } else { high += condensed; }
  }
  for (var j = CU_K0; j < K; j++) {
    let slot = (j - CU_K0) * C + i;
    let path = pi * LV[L_DS + j] / GRAV * PH[PH_CUCOVER + slot] * PH[PH_CUWATER + slot];
    cloud += path; cumulus += path;
  }
  let deck = PH[PH_DECKF + i] * PH[PH_DECK + i];
  OUT[FR_TPW + i] = water; OUT[FR_TCW + i] = cloud + deck;
  OUT[FR_CLOW + i] = low; OUT[FR_CMID + i] = mid; OUT[FR_CHIGH + i] = high; OUT[FR_CCU + i] = cumulus; OUT[FR_CDECK + i] = deck;
  if (P[7] > 0.5) {
    let seen = cleanCloud + cumulus + deck;
    let opacity = 1.0 - exp(-seen / CLOUD_PATH);
    var cloudTop = 0.0; var cloudBase = 0.0;
    if (opacity >= CLOUD_SEEN_OPACITY) {
      let deckTop = max(PH[PH_DEPTH + i], PH[PH_MLMTOP + i]) + phis / GRAV;
      var gz = 0.0; var thvUnder = 0.0; var zPrev = 0.0; var zPrev2 = 0.0; var pathPrev = 0.0;
      var lower = phis / GRAV; var under = 0.0; var fromBelow = 1.0; var deckLeft = deck;
      for (var j = K - 1; j >= -1; j--) {
        var zj = 0.0; var pj = 0.0;
        if (j >= 0) {
          let slotK = j * C + i;
          let thv = IN[S_TH + slotK] * (1.0 + VIRT * IN[S_Q + slotK] - IN[S_QC + slotK]);
          if (j == K - 1) { gz = CP * exner0 * thv * LV[L_CB + j] - LV[L_GR + j]; }
          else { gz = gz + CP * exner0 * (thvUnder * LV[L_CA + j] + thv * LV[L_CB + j]) - LV[L_GR + j]; }
          thvUnder = thv;
          zj = (gz + LV[L_GABS + j] + phis) / GRAV;
          let mass = pi * LV[L_DS + j] / GRAV;
          pj = mass * max(0.0, IN[S_QC + slotK]);
          if (j >= CU_K0) { let cu = (j - CU_K0) * C + i; pj += mass * PH[PH_CUCOVER + cu] * PH[PH_CUWATER + cu]; }
        }
        if (j < K - 1) {
          var upper = 0.5 * (zPrev + zj);
          if (j < 0) { upper = zPrev + 0.5 * (zPrev - zPrev2); }
          var layer = pathPrev;
          if (deckLeft > 0.0 && (upper >= deckTop || j < 0)) { layer += deckLeft; deckLeft = 0.0; }
          if (layer > 0.0) {
            let through = exp(-layer / CLOUD_PATH);
            cloudBase += fromBelow * (1.0 - through) * lower; fromBelow *= through;
            cloudTop += exp(-max(0.0, seen - under - layer) / CLOUD_PATH) * (1.0 - through) * upper;
            under += layer;
          }
          lower = upper;
        }
        zPrev2 = zPrev; zPrev = zj; pathPrev = pj;
      }
      cloudTop /= opacity; cloudBase /= opacity;
    }
    OUT[FR_CTOP + i] = cloudTop; OUT[FR_CBASE + i] = cloudBase;
  }
  let tb = IN[S_TH + (K - 1) * C + i] * exner0 * LV[L_CM + K - 1];
  OUT[FR_MSLP + i] = pi * exp(phis / (RGAS * (tb + 0.00325 * phis / GRAV)));
  let qBot = IN[S_Q + (K - 1) * C + i];
  let rhBot = min(1.5, qBot / qsat(tb, lowest));
  let t2mVal = PH[PH_T2M + i];
  let hasT2m = t2mVal > 100.0 && t2mVal < 400.0;
  let tSfc = select(tb, t2mVal, hasT2m) - 273.15;
  let twSfc = wetBulbC(tSfc, rhBot);
  var tWarmAloft = select(-999.0, tb - 273.15, hasT2m);
  for (var j = K - 2; j >= 0; j--) {
    if (LV[L_SM + j] < 0.55) { break; }
    let tj = IN[S_TH + j * C + i] * exner0 * LV[L_CM + j] - 273.15;
    if (tj > tWarmAloft) { tWarmAloft = tj; }
  }
  var ptype = 0.0;
  if (twSfc < 1.5) {
    if (twSfc <= 0.0 && tWarmAloft >= 1.5) { ptype = 2.0; }
    else if (twSfc > -0.5 || tWarmAloft >= 0.5) { ptype = 1.0; }
    else { ptype = 3.0; }
  }
  OUT[FR_PTYPE + i] = ptype;
  if (P[3] > 0.5) {
    var massDivergence: array<f32, K>; var divergence: array<f32, K>;
    for (var j = 0; j < K; j++) { massDivergence[j] = 0.0; divergence[j] = 0.0; }
    for (var m = 0; m < MAXE; m++) {
      let e = MI[EOC + MAXE * i + m]; let f = f32(MI[ESC + MAXE * i + m]) * MF[F_DV + e];
      let piEdge = 0.5 * (IN[S_PI + MI[COE + 2 * e]] + IN[S_PI + MI[COE + 2 * e + 1]]);
      for (var j = 0; j < K; j++) { let flow = f * IN[S_U + j * E + e]; massDivergence[j] += piEdge * flow; divergence[j] += flow; }
    }
    var dPi = 0.0;
    for (var j = 0; j < K; j++) { massDivergence[j] /= MF[F_AREA + i]; divergence[j] /= MF[F_AREA + i]; dPi -= massDivergence[j] * LV[L_DS + j]; }
    var kv = k; var twv = tw; var hereV = here; var temperatureV = temperature;
    if (pressure <= 0.0) {
      let pv = SURFACE_SIGMA * pi;
      kv = 0;
      while (kv < K - 2 && pi * LV[L_SM + kv + 1] < pv) { kv++; }
      let pkv = pi * LV[L_SM + kv]; let pkv1 = pi * LV[L_SM + kv + 1];
      twv = clamp((log(pv) - log(pkv)) / (log(pkv1) - log(pkv)), 0.0, 1.0);
      hereV = min(pv, lowest);
      let tv = IN[S_TH + kv * C + i] * exner0 * LV[L_CM + kv]; let tv1 = IN[S_TH + (kv + 1) * C + i] * exner0 * LV[L_CM + kv + 1];
      temperatureV = tv + twv * (tv1 - tv);
    }
    let sigma = hereV / pi;
    let advectionK = massDivergence[kv] - pi * divergence[kv]; let advectionK1 = massDivergence[kv + 1] - pi * divergence[kv + 1];
    let piAdvection = advectionK + twv * (advectionK1 - advectionK);
    var layer = 0;
    while (layer < K - 1 && LV[L_SL + layer] < sigma) { layer++; }
    let s = clamp((sigma - LV[L_SU + layer]) / LV[L_DS + layer], 0.0, 1.0);
    var cumulative = 0.0; var upper = 0.0; var flow = 0.0;
    for (var j = 0; j < K; j++) {
      cumulative += massDivergence[j] * LV[L_DS + j];
      var lower = -cumulative - LV[L_SL + j] * dPi;
      if (j == K - 1) { lower = 0.0; }
      if (j == layer) { flow = upper + s * (lower - upper); }
      upper = lower;
    }
    let omega = flow + sigma * (dPi + piAdvection);
    OUT[FR_W + i] = -omega * RGAS * temperatureV / (hereV * GRAV);
  }
}`,
  frameVertical: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  var sum = OUT[FR_W + i]; let n = MI[NEC + i];
  for (var m = 0; m < MAXE; m++) { if (m < n) { sum += OUT[FR_W + MI[COC + MAXE * i + m]]; } }
  OUT[FR_WM + i] = OUT[FR_WM + i] * P[4] + (sum / f32(n + 1)) * (1.0 - P[4]);
}`,
  frameRain: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  OUT[FR_RAIN + i] = OUT[FR_RAIN + i] * P[1] + PH[PH_RAIN + i];
  if (P[1] < 0.999999) {
    let keepR = P[1] * P[1] * P[1] * P[1];
    let dtFrame = -${RAIN_MEMORY}.0 * log(max(P[1], 1e-6));
    let rate = PH[PH_RAIN + i] * (3600.0 / dtFrame);
    OUT[FR_RADAR + i] = OUT[FR_RADAR + i] * keepR + rate * (1.0 - keepR);
  }
  let tally = OUT[FR_RUNOFF + i] + PH[PH_RUNOFF + i];
  if (P[2] > 0.5) { OUT[FR_RDONE + i] = tally; OUT[FR_RUNOFF + i] = 0.0; } else { OUT[FR_RUNOFF + i] = tally; }
  if (P[5] > 0.0) { PH[PH_CONVMEAN + i] = PH[PH_CONV + i] * P[5]; PH[PH_CONDMEAN + i] = PH[PH_COND + i] * P[5]; PH[PH_FOGMEAN + i] = PH[PH_FOG + i] * P[5]; }
  PH[PH_RAIN + i] = 0.0; PH[PH_RUNOFF + i] = 0.0; PH[PH_DISCHARGE + i] = 0.0; PH[PH_CONV + i] = 0.0; PH[PH_COND + i] = 0.0; PH[PH_FOG + i] = 0.0;
  if (P[6] > 0.0) {
    PH[PH_ASRMEAN + i] = PH[PH_ABSSUM + i] * P[6]; PH[PH_OLRMEAN + i] = PH[PH_OLRSUM + i] * P[6];
    PH[PH_ALBMEAN + i] = select(0.0, PH[PH_REFLSUM + i] / PH[PH_INSSUM + i], PH[PH_INSSUM + i] > 0.0);
    if (CLEAR_SKY) { PH[PH_SWCREMEAN + i] = (PH[PH_ABSSUM + i] - PH[PH_ABSCLRSUM + i]) * P[6]; PH[PH_LWCREMEAN + i] = (PH[PH_OLRCLRSUM + i] - PH[PH_OLRSUM + i]) * P[6]; }
  }
  PH[PH_ABSSUM + i] = 0.0; PH[PH_ATMSUM + i] = 0.0; PH[PH_OLRSUM + i] = 0.0; PH[PH_INSSUM + i] = 0.0; PH[PH_REFLSUM + i] = 0.0; PH[PH_ABSCLRSUM + i] = 0.0; PH[PH_OLRCLRSUM + i] = 0.0; PH[PH_LWSFCSUM + i] = 0.0;
}`,
};

const KERNELS = {
  flux: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let piEdge = 0.5 * (IN[S_PI + MI[COE + 2 * e]] + IN[S_PI + MI[COE + 2 * e + 1]]);
  for (var k = 0; k < K; k++) { D[D_FLUX + k * E + e] = piEdge * IN[S_U + k * E + e]; }
}`,
  vertexPi: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let v = i32(id.x); if (v >= V) { return; }
  var sum = 0.0;
  for (var m = 0; m < 3; m++) { sum += MF[F_KAV + 3 * v + m] * IN[S_PI + MI[COV + 3 * v + m]]; }
  D[D_PIV + v] = sum / MF[F_ATRI + v];
}`,
  pvVertex: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let v = i32(id.x); if (v >= V) { return; }
  var edges: array<i32, 3>; var signs: array<f32, 3>; var dcs: array<f32, 3>;
  for (var m = 0; m < 3; m++) { let e = MI[EOV + 3 * v + m]; edges[m] = e; signs[m] = f32(MI[ESV + 3 * v + m]); dcs[m] = MF[F_DC + e]; }
  let atri = MF[F_ATRI + v]; let fv = MF[F_FV + v]; let piv = D[D_PIV + v];
  for (var k = 0; k < K; k++) {
    var zeta = 0.0;
    for (var m = 0; m < 3; m++) { zeta += signs[m] * IN[S_U + k * E + edges[m]] * dcs[m]; }
    zeta = zeta / atri;
    D[D_QV + k * V + v] = (zeta + fv) / piv;
  }
}`,
  pvEdge: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let v1 = MI[VOE + 2 * e]; let v2 = MI[VOE + 2 * e + 1];
  for (var k = 0; k < K; k++) { D[D_QE + k * E + e] = 0.5 * (D[D_QV + k * V + v1] + D[D_QV + k * V + v2]); }
}`,
  cellTendency: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let pi = IN[S_PI + i]; let area = MF[F_AREA + i]; let dragHere = D[D_DRAG + i];
  var edges: array<i32, MAXE>; var neighbours: array<i32, MAXE>; var signs: array<f32, MAXE>; var dcs: array<f32, MAXE>; var dvs: array<f32, MAXE>; var dragThere: array<f32, MAXE>; var sides: array<f32, MAXE>; var leans: array<f32, MAXE>;
  for (var m = 0; m < MAXE; m++) {
    let slot = MAXE * i + m;
    let e = MI[EOC + slot]; let j = MI[COC + slot]; let sign = f32(MI[ESC + slot]);
    edges[m] = e; neighbours[m] = j; signs[m] = sign;
    dcs[m] = MF[F_DC + e]; dvs[m] = MF[F_DV + e] * abs(sign); dragThere[m] = D[D_DRAG + j]; sides[m] = MF[F_DV + e];
    leans[m] = sign * 0.5 * (IN[S_PI + j] - pi) * MF[F_DV + e];
  }
  let dPi = OUT[S_PI + i];
  var upperFlow = D[D_PSD + i];
  for (var k = 0; k < K; k++) {
    let idx = k * C + i; let row = k * C; let flux0 = k * E;
    let fT = IN[S_TH + idx]; let fQ = IN[S_Q + idx]; let fC = IN[S_QC + idx];
    let top = LV[L_TOP + k]; let bottomLayer = k == K - 1;
    var flow = 0.0;
    for (var m = 0; m < MAXE; m++) { flow += signs[m] * D[D_FLUX + flux0 + edges[m]] * sides[m]; }
    let divergence = flow / area;
    var kinetic = 0.0; var dragPower = 0.0; var divT = 0.0; var divQ = 0.0; var divC = 0.0; var advection = 0.0;
    for (var m = 0; m < MAXE; m++) {
      let e = edges[m]; let j = neighbours[m];
      let dc = dcs[m]; let dv = dvs[m];
      let u = IN[S_U + flux0 + e];
      kinetic += 0.25 * dc * dv * u * u;
      advection += leans[m] * u;
      let rate = top + select(0.0, 0.5 * (dragHere + dragThere[m]), bottomLayer);
      dragPower += 0.5 * dc * dv * rate * u * u;
      let carried = signs[m] * D[D_FLUX + flux0 + e] * 0.5;
      divT += carried * (fT + IN[S_TH + row + j]) * dv;
      divQ += carried * (fQ + IN[S_Q + row + j]) * dv;
      divC += carried * (fC + IN[S_QC + row + j]) * dv;
    }
    D[D_PHI + idx] = D[D_GEO + idx] + kinetic / area;
    let lowerFlow = D[D_PSD + (k + 1) * C + i];
    let layerMass = pi * LV[L_DS + k];
    var lowerT = 0.0; var lowerQ = 0.0; var lowerC = 0.0; var upperT = 0.0; var upperQ = 0.0; var upperC = 0.0;
    if (k < K - 1) {
      let t = LV[L_CT + k]; let nextT = IN[S_TH + idx + C]; let nextQ = IN[S_Q + idx + C]; let nextC = IN[S_QC + idx + C];
      lowerT = fT + t * (nextT - fT); lowerQ = fQ + t * (nextQ - fQ); lowerC = fC + t * (nextC - fC);
    }
    if (k > 0) {
      let t = LV[L_CT + k - 1]; let aboveT = IN[S_TH + idx - C]; let aboveQ = IN[S_Q + idx - C]; let aboveC = IN[S_QC + idx - C];
      upperT = aboveT + t * (fT - aboveT); upperQ = aboveQ + t * (fQ - aboveQ); upperC = aboveC + t * (fC - aboveC);
    }
    let verticalT = (lowerFlow * lowerT - upperFlow * upperT - fT * (lowerFlow - upperFlow)) / layerMass;
    let verticalQ = (lowerFlow * lowerQ - upperFlow * upperQ - fQ * (lowerFlow - upperFlow)) / layerMass;
    let verticalC = (lowerFlow * lowerC - upperFlow * upperC - fC * (lowerFlow - upperFlow)) / layerMass;
    let omega = LV[L_SM + k] * (dPi + advection / area) + 0.5 * (upperFlow + lowerFlow);
    OUT[S_TH + idx] = -(divT / area - fT * divergence) / pi - verticalT + dragPower / area / (CP * D[D_EXM + idx]) + KAPPA * fT * (VIRT * fQ - fC) * omega / (pi * LV[L_SM + k]);
    OUT[S_Q + idx] = -(divQ / area - fQ * divergence) / pi - verticalQ;
    OUT[S_QC + idx] = -(divC / area - fC * divergence) / pi - verticalC;
    upperFlow = lowerFlow;
  }
}`,
  momentum: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let i = MI[COE + 2 * e]; let j = MI[COE + 2 * e + 1];
  let dc = MF[F_DC + e];
  var others: array<i32, MAXEE>; var weights: array<f32, MAXEE>;
  for (var s = 0; s < MAXEE; s++) { others[s] = MI[EOE + MAXEE * e + s]; weights[s] = MF[F_PVW + MAXEE * e + s]; }
  let piEdge = 0.5 * (IN[S_PI + i] + IN[S_PI + j]);
  let lnPiStep = D[D_LNPI + j] - D[D_LNPI + i];
  let gphis = MF[F_GPHIS + e];
  var upperFlow = 0.5 * (D[D_PSD + i] + D[D_PSD + j]);
  var uAbove = 0.0;
  var u = IN[S_U + e];
  for (var k = 0; k < K; k++) {
    let n = k * E + e; let flux0 = k * E; let off = k * C;
    let qHere = 0.5 * D[D_QE + n];
    var pv = 0.0;
    for (var s = 0; s < MAXEE; s++) {
      let other = others[s];
      pv += weights[s] * D[D_FLUX + flux0 + other] * (qHere + 0.5 * D[D_QE + flux0 + other]);
    }
    let gradPhi = (D[D_PHI + off + j] - D[D_PHI + off + i]) / dc;
    let pgfPi = RGAS * 0.5 * (D[D_THV + off + i] * D[D_EXM + off + i] + D[D_THV + off + j] * D[D_EXM + off + j]) * lnPiStep / dc;
    let lowerFlow = 0.5 * (D[D_PSD + (k + 1) * C + i] + D[D_PSD + (k + 1) * C + j]);
    var uBelow = 0.0; var lowerU = 0.0; var upperU = 0.0;
    if (k < K - 1) { uBelow = IN[S_U + n + E]; lowerU = 0.5 * (u + uBelow); }
    if (k > 0) { upperU = 0.5 * (u + uAbove); }
    let vertical = (lowerFlow * lowerU - upperFlow * upperU - u * (lowerFlow - upperFlow)) / (piEdge * LV[L_DS + k]);
    var du = pv / dc - gradPhi - gphis - pgfPi - vertical;
    if (k == K - 1) { du -= 0.5 * (D[D_DRAG + i] + D[D_DRAG + j]) * u; }
    du -= LV[L_TOP + k] * u;
    OUT[S_U + n] = du;
    uAbove = u; u = uBelow; upperFlow = lowerFlow;
  }
}`,
  advance: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
  let stride = i32(groups.x * groups.y) * ${WORKGROUP};
  for (var n = i32(id.x); n < ${'S_TOTAL'}; n += stride) { OUT[n] = IN[n] + P[0] * D[n]; }
}`,
  combine: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
  let stride = i32(groups.x * groups.y) * ${WORKGROUP};
  for (var n = i32(id.x); n < ${'S_TOTAL'}; n += stride) { IN[n] += P[0] * (OUT[n] + 2.0 * D[n] + 2.0 * MF[n] + LV[n]); }
}`,
  lapScalar1: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let area = MF[F_AREA + i]; let piHere = IN[S_PI + i];
  var neighbours: array<i32, MAXE>; var dvs: array<f32, MAXE>; var dcs: array<f32, MAXE>; var piThere: array<f32, MAXE>;
  for (var m = 0; m < MAXE; m++) {
    let e = MI[EOC + MAXE * i + m]; let j = MI[COC + MAXE * i + m];
    neighbours[m] = j; dvs[m] = MF[F_DV + e]; dcs[m] = MF[F_DC + e]; piThere[m] = IN[S_PI + j];
  }
  for (var k = 0; k < K; k++) {
    let idx = k * C + i; let row = k * C;
    let hereT = IN[S_TH + idx] * D[D_EXM + idx]; let hereQ = IN[S_Q + idx] * piHere; let hereC = IN[S_QC + idx] * piHere;
    var sumT = 0.0; var sumQ = 0.0; var sumC = 0.0;
    for (var m = 0; m < MAXE; m++) {
      let j = neighbours[m]; let dv = dvs[m]; let dc = dcs[m];
      sumT += dv * (IN[S_TH + row + j] * D[D_EXM + row + j] - hereT) / dc;
      sumQ += dv * (IN[S_Q + row + j] * piThere[m] - hereQ) / dc;
      sumC += dv * (IN[S_QC + row + j] * piThere[m] - hereC) / dc;
    }
    D[D_LAP1 + idx] = sumT / area; D[D_LAP1 + K * C + idx] = sumQ / area; D[D_LAP1 + 2 * K * C + idx] = sumC / area;
  }
}`,
  lapScalar2: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let area = MF[F_AREA + i]; let piHere = IN[S_PI + i];
  var neighbours: array<i32, MAXE>; var dvs: array<f32, MAXE>; var dcs: array<f32, MAXE>; var piEdges: array<f32, MAXE>;
  for (var m = 0; m < MAXE; m++) {
    let e = MI[EOC + MAXE * i + m]; let j = MI[COC + MAXE * i + m];
    neighbours[m] = j; dvs[m] = MF[F_DV + e]; dcs[m] = MF[F_DC + e]; piEdges[m] = 0.5 * (piHere + IN[S_PI + j]);
  }
  for (var k = 0; k < K; k++) {
    let idx = k * C + i; let row = k * C;
    for (var field = 0; field < 3; field++) {
      let base = field * K * C;
      let here = D[D_LAP1 + base + idx];
      var sum = 0.0;
      if (field == 0) { for (var m = 0; m < MAXE; m++) { sum += piEdges[m] * (dvs[m] * (D[D_LAP1 + base + row + neighbours[m]] - here) / dcs[m]); } }
      else { for (var m = 0; m < MAXE; m++) { sum += dvs[m] * (D[D_LAP1 + base + row + neighbours[m]] - here) / dcs[m]; } }
      let lap2 = sum / area;
      if (field == 0) { IN[S_TH + idx] -= P[0] * lap2 / (piHere * D[D_EXM + idx]); }
      else if (field == 1) { IN[S_Q + idx] -= P[0] * lap2 / piHere; }
      else { IN[S_QC + idx] -= P[0] * lap2 / piHere; }
    }
  }
}`,
  divCurl: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let n = i32(id.x);
  let fromLap = P[1] > 0.5;
  if (n < C) {
    let i = n;
    let area = MF[F_AREA + i];
    var edges: array<i32, MAXE>; var weights: array<f32, MAXE>;
    for (var m = 0; m < MAXE; m++) { let e = MI[EOC + MAXE * i + m]; edges[m] = e; weights[m] = f32(MI[ESC + MAXE * i + m]); }
    if (fromLap) {
      for (var k = 0; k < K; k++) {
        var sum = 0.0;
        for (var m = 0; m < MAXE; m++) {
          let e = edges[m];
          let u = D[D_LAPA + k * E + e];
          sum += weights[m] * u * MF[F_DV + e];
        }
        D[D_DIVS + k * C + i] = sum / area;
      }
    } else {
      for (var k = 0; k < K; k++) {
        var sum = 0.0;
        for (var m = 0; m < MAXE; m++) {
          let e = edges[m];
          let u = IN[S_U + k * E + e];
          sum += weights[m] * u * MF[F_DV + e];
        }
        D[D_DIVS + k * C + i] = sum / area;
      }
    }
  } else if (n < C + V) {
    let v = n - C;
    let area = MF[F_ATRI + v];
    var edges: array<i32, 3>; var weights: array<f32, 3>;
    for (var m = 0; m < 3; m++) { let e = MI[EOV + 3 * v + m]; edges[m] = e; weights[m] = f32(MI[ESV + 3 * v + m]); }
    if (fromLap) {
      for (var k = 0; k < K; k++) {
        var sum = 0.0;
        for (var m = 0; m < 3; m++) {
          let e = edges[m];
          let u = D[D_LAPA + k * E + e];
          sum += weights[m] * u * MF[F_DC + e];
        }
        D[D_CURLS + k * V + v] = sum / area;
      }
    } else {
      for (var k = 0; k < K; k++) {
        var sum = 0.0;
        for (var m = 0; m < 3; m++) {
          let e = edges[m];
          let u = IN[S_U + k * E + e];
          sum += weights[m] * u * MF[F_DC + e];
        }
        D[D_CURLS + k * V + v] = sum / area;
      }
    }
  }
}`,
  lapVelocity: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1]; let va = MI[VOE + 2 * e]; let vb = MI[VOE + 2 * e + 1];
  let dc = MF[F_DC + e]; let dv = MF[F_DV + e];
  let second = P[1] > 0.5;
  for (var k = 0; k < K; k++) {
    let n = k * E + e;
    let lap = (D[D_DIVS + k * C + b] - D[D_DIVS + k * C + a]) / dc
      - (D[D_CURLS + k * V + vb] - D[D_CURLS + k * V + va]) / dv;
    if (second) {
      let before = IN[S_U + n]; let after = before - P[0] * lap;
      IN[S_U + n] = after;
      D[D_DISS + n] = before * before - after * after;
    } else { D[D_LAPA + n] = lap; }
  }
}`,
  divergenceDamp: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  let dc = MF[F_DC + e];
  let accumulate = P[2] > 0.5;
  for (var k = 0; k < K; k++) {
    let n = k * E + e;
    let before = IN[S_U + n]; let after = before + P[0] * (D[D_DIVS + k * C + b] - D[D_DIVS + k * C + a]) / dc;
    IN[S_U + n] = after;
    let lost = before * before - after * after;
    if (accumulate) { D[D_DISS + n] += lost; } else { D[D_DISS + n] = lost; }
  }
}`,
  divergenceHybrid: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let area = MF[F_AREA + i];
  var edges: array<i32, MAXE>; var sides: array<f32, MAXE>; var tilts: array<f32, MAXE>;
  for (var m = 0; m < MAXE; m++) {
    let slot = MAXE * i + m; let e = MI[EOC + slot]; let a = MI[COE + 2 * e];
    let halfLog = 0.5 * log(IN[S_PI + MI[COE + 2 * e + 1]] / IN[S_PI + a]);
    let side = f32(MI[ESC + slot]) * MF[F_DV + e];
    edges[m] = e; sides[m] = side; tilts[m] = side * select(halfLog, -halfLog, a == i);
  }
  for (var k = 0; k < K; k++) {
    let above = max(k - 1, 0) * E; let below = min(k + 1, K - 1) * E;
    var flow = 0.0; var tilted = 0.0;
    for (var m = 0; m < MAXE; m++) {
      let e = edges[m];
      flow += sides[m] * IN[S_U + k * E + e];
      tilted += tilts[m] * (IN[S_U + below + e] - IN[S_U + above + e]);
    }
    D[D_DIVS + k * C + i] = (flow + LV[L_HW + k] * LV[L_DLS + k] * tilted) / area;
  }
}`,
  divergenceDampHybrid: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  let dc = MF[F_DC + e];
  let lnRatio = log(IN[S_PI + b] / IN[S_PI + a]);
  let accumulate = P[2] > 0.5;
  for (var k = 0; k < K; k++) {
    let here = k * C; let above = max(k - 1, 0) * C; let below = min(k + 1, K - 1) * C;
    let slope = 0.5 * LV[L_DLS + k] * (D[D_DIVS + below + a] - D[D_DIVS + above + a] + D[D_DIVS + below + b] - D[D_DIVS + above + b]);
    let n = k * E + e;
    let before = IN[S_U + n]; let after = before + P[0] * (D[D_DIVS + here + b] - D[D_DIVS + here + a] - LV[L_HW + k] * slope * lnRatio) / dc;
    IN[S_U + n] = after;
    let lost = before * before - after * after;
    if (accumulate) { D[D_DISS + n] += lost; } else { D[D_DISS + n] = lost; }
  }
}`,
  spongeMean: `var<workgroup> partEast: array<f32, ${WORKGROUP}>;
var<workgroup> partNorth: array<f32, ${WORKGROUP}>;
@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) lid: vec3<u32>) {
  let w = i32(wg.x) + i32(wg.y) * 65535; let t = i32(lid.x);
  var east = 0.0; var north = 0.0;
  if (w < SPK * SPB) {
    let k = w / SPB; let b = w % SPB;
    for (var n = MI[SBS + b] + t; n < MI[SBS + b + 1]; n += ${WORKGROUP}) {
      let i = MI[SBC + n];
      for (var m = 0; m < MAXE; m++) {
        let slot = MAXE * i + m; let u = IN[S_U + k * E + MI[EOC + slot]];
        east += MF[F_SEW + slot] * u; north += MF[F_SNW + slot] * u;
      }
    }
  }
  partEast[t] = east; partNorth[t] = north;
  workgroupBarrier();
  for (var half = ${WORKGROUP / 2}; half > 0; half = half / 2) {
    if (t < half) { partEast[t] += partEast[t + half]; partNorth[t] += partNorth[t + half]; }
    workgroupBarrier();
  }
  if (t == 0 && w < SPK * SPB) { D[D_SPM + 2 * w] = partEast[0]; D[D_SPM + 2 * w + 1] = partNorth[0]; }
}`,
  spongeApply: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let b = MI[SEB + e]; let share = MF[F_SES + e]; let toEast = MF[F_SEE + e]; let toNorth = MF[F_SEN + e];
  let accumulate = P[2] > 0.5;
  for (var k = 0; k < SPK; k++) {
    let base = D_SPM + 2 * (k * SPB + b);
    let mean = ((1.0 - share) * D[base] + share * D[base + 2]) * toEast + ((1.0 - share) * D[base + 1] + share * D[base + 3]) * toNorth;
    let n = k * E + e;
    let before = IN[S_U + n]; let after = mean / (1.0 + P[0] * LV[L_SPMR + k]) + (before - mean) / (1.0 + P[0] * LV[L_SPG + k]);
    IN[S_U + n] = after;
    let lost = before * before - after * after;
    if (accumulate) { D[D_DISS + n] += lost; } else { D[D_DISS + n] = lost; }
  }
}`,
  gravityWaves: `const GW_BRK = array<f32, GW_J>(GW_BREAKING);
const GW_CUM = array<f32, GW_J_PLUS>(GW_SUMS);
const GW_SHARE = array<f32, GW_LID>(GW_LID_SHARES);
@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let amp = MF[F_GWF + i];
  if (amp == 0.0) { for (var k = 0; k < GW_SOURCE; k++) { PH[PH_GWE + k * C + i] = 0.0; PH[PH_GWN + k * C + i] = 0.0; } return; }
  let src = MI[GWS + i];
  let ex = MF[F_GWX + 6 * i]; let ey = MF[F_GWX + 6 * i + 1];
  let nx = MF[F_GWX + 6 * i + 2]; let ny = MF[F_GWX + 6 * i + 3]; let nz = MF[F_GWX + 6 * i + 4];
  let pi = IN[S_PI + i]; let area = MF[F_AREA + i];
  var windE: array<f32, GW_SOURCE_PLUS>; var windN: array<f32, GW_SOURCE_PLUS>; var temp: array<f32, GW_SOURCE_PLUS>; var pres: array<f32, GW_SOURCE_PLUS>; var sat: array<f32, GW_SOURCE_PLUS>;
  var edge: array<i32, MAXE>; var weight: array<f32, MAXE>; var normal: array<vec3<f32>, MAXE>;
  for (var m = 0; m < MAXE; m++) {
    let slot = MAXE * i + m; let e = MI[EOC + slot];
    edge[m] = e; weight[m] = 0.5 * MF[F_DC + e] * MF[F_DV + e] * abs(f32(MI[ESC + slot]));
    normal[m] = vec3<f32>(MF[F_NEDGE + 3 * e], MF[F_NEDGE + 3 * e + 1], MF[F_NEDGE + 3 * e + 2]);
  }
  for (var k = 0; k <= src; k++) {
    var x = 0.0; var y = 0.0; var z = 0.0;
    for (var m = 0; m < MAXE; m++) {
      let w = weight[m] * IN[S_U + k * E + edge[m]];
      x += w * normal[m].x; y += w * normal[m].y; z += w * normal[m].z;
    }
    windE[k] = (ex * x + ey * y) / area; windN[k] = (nx * x + ny * y + nz * z) / area;
    pres[k] = LV[L_SM + k] * pi;
    temp[k] = IN[S_TH + k * C + i] * pow(pres[k] / P0, KAPPA);
  }
  for (var k = 0; k < src; k++) {
    let above = max(0, k - 1); let below = k + 1;
    let depth = RGAS / GRAV * 0.5 * (temp[above] + temp[below]) * log(pres[below] / pres[above]);
    let n2 = GRAV / IN[S_TH + k * C + i] * (IN[S_TH + above * C + i] - IN[S_TH + below * C + i]) / depth;
    sat[k] = pres[k] / (RGAS * temp[k]) * GW_KH / (2.0 * sqrt(max(n2, GW_N2_FLOOR)));
  }
  for (var dir = 0; dir < 2; dir++) {
    var w: array<f32, GW_SOURCE_PLUS>; var dep: array<f32, GW_SOURCE_PLUS>;
    for (var k = 0; k <= GW_SOURCE; k++) { w[k] = select(windN[k], windE[k], dir == 0); dep[k] = 0.0; }
    let u0 = w[src]; let present = select(amp, pres[src] / (RGAS * temp[src]), GW_INTERMITTENT);
    for (var side = -1.0; side <= 1.0; side += 2.0) {
      var gone = 0;
      for (var k = src - 1; k >= GW_TESTED && gone < GW_J; k--) {
        let ahead = side * (u0 - w[k]);
        var reached = max(gone, i32(clamp(floor(-ahead / GW_DC), 0.0, f32(GW_J))));
        loop {
          if (reached >= GW_J) { break; }
          let rel = ahead + f32(reached + 1) * GW_DC;
          if (present * GW_BRK[reached] < sat[k] * rel * rel * rel) { break; }
          reached++;
        }
        dep[k] += side * amp * (GW_CUM[reached] - GW_CUM[gone]);
        gone = reached;
      }
      let escaping = amp * (GW_CUM[GW_J] - GW_CUM[gone]);
      for (var k = 0; k < GW_LID; k++) { dep[k] += side * escaping * GW_SHARE[k]; }
    }
    let base = select(PH_GWN, PH_GWE, dir == 0);
    for (var k = 0; k < GW_SOURCE; k++) { PH[base + k * C + i] = GRAV * dep[k] / (pi * LV[L_DS + k]); }
  }
}`,
  gravityWaveDrag: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let e = i32(id.x); if (e >= E) { return; }
  let a = MI[COE + 2 * e]; let b = MI[COE + 2 * e + 1];
  let pa = MF[F_GWP + 4 * e]; let qa = MF[F_GWP + 4 * e + 1]; let pb = MF[F_GWP + 4 * e + 2]; let qb = MF[F_GWP + 4 * e + 3];
  for (var k = 0; k < GW_SOURCE; k++) {
    let change = 0.5 * P[0] * (PH[PH_GWE + k * C + a] * pa + PH[PH_GWN + k * C + a] * qa + PH[PH_GWE + k * C + b] * pb + PH[PH_GWN + k * C + b] * qb);
    let n = k * E + e; let before = IN[S_U + n]; let after = before + change;
    IN[S_U + n] = after;
    D[D_DISS + n] += before * before - after * after;
  }
}`,
  dissipationHeat: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  var edges: array<i32, MAXE>; var signs: array<f32, MAXE>; var dcs: array<f32, MAXE>; var dvs: array<f32, MAXE>;
  for (var m = 0; m < MAXE; m++) { let e = MI[EOC + MAXE * i + m]; edges[m] = e; signs[m] = abs(f32(MI[ESC + MAXE * i + m])); dcs[m] = MF[F_DC + e]; dvs[m] = MF[F_DV + e]; }
  let area = MF[F_AREA + i];
  for (var k = 0; k < K; k++) {
    let n = k * C + i;
    var sum = 0.0;
    for (var m = 0; m < MAXE; m++) { sum += signs[m] * dcs[m] * dvs[m] * D[D_DISS + k * E + edges[m]]; }
    IN[S_TH + n] += 0.25 * sum / area / (CP * D[D_EXM + n]);
  }
}`,
  dissipationClear: `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
  let stride = i32(groups.x * groups.y) * ${WORKGROUP};
  for (var n = i32(id.x); n < K * E; n += stride) { D[D_DISS + n] = 0.0; }
}`,
};

// Only columnLast (RK stage 4) stores EXL: the physics pass after the stages reads it, and adjust diagnoses its own.
const columnKernel = (diagnose) => `@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let i = i32(id.x); if (i >= C) { return; }
  let pi = IN[S_PI + i];
  var edges: array<i32, MAXE>; var signs: array<f32, MAXE>; var dvs: array<f32, MAXE>;
  for (var m = 0; m < MAXE; m++) { let e = MI[EOC + MAXE * i + m]; edges[m] = e; signs[m] = f32(MI[ESC + MAXE * i + m]); dvs[m] = MF[F_DV + e]; }
  let area = MF[F_AREA + i];
  var divergence: array<f32, K>;
  var sum = 0.0;
  for (var k = 0; k < K; k++) {
    var flow = 0.0;
    for (var m = 0; m < MAXE; m++) { flow += signs[m] * D[D_FLUX + k * E + edges[m]] * dvs[m]; }
    divergence[k] = flow / area;
    sum += divergence[k] * LV[L_DS + k];
  }
  let dPi = -sum;
  OUT[S_PI + i] = dPi;
  // The RK registers are shared with the ocean, so every stage writes every row of OUT.
  OUT[S_TS + i] = 0.0; OUT[S_ICE + i] = 0.0;
  var cumulative = 0.0;
  D[D_PSD + i] = 0.0;
  for (var k = 0; k < K; k++) {
    cumulative += divergence[k] * LV[L_DS + k];
    D[D_PSD + (k + 1) * C + i] = -cumulative - LV[L_SL + k] * dPi;
  }
  D[D_PSD + K * C + i] = 0.0;
  D[D_LNPI + i] = log(pi);
  ${diagnose}(i);
  let bottom = (K - 1) * C + i;
  let airT = IN[S_TH + bottom] * D[D_EXM + bottom];
  let rho = pi * LV[L_SM + K - 1] / (RGAS * airT);
  let mass = pi * LV[L_DS + K - 1] / GRAV;
  D[D_DRAG + i] = select(PH[PH_DRAG + i] * rho * max(D[D_WIND + i], GUST) / mass, 0.0, IMPLICIT_DRAG);
}`;
Object.assign(KERNELS, { column: columnKernel('diagnoseColumnMid'), columnLast: columnKernel('diagnoseColumn') });

export const PHYSICS_DEFAULTS = {
  solarConstant: 1362, orbit: DEFAULT_ORBIT, vaporShielding: 'none', shortwave: DEFAULT_SHORTWAVE, cloudAbsorption: null, cloudScattering: null, ...CLOUD_OPTICS, cloudSolarAbsorption: 0.4, stratus: true, stratusIndex: 'eis', stratusScale: 0.15, stratusWaterMax: 0.15, stratusSigma: 0.92,
  mixedLayerDeck: true, mixedLayer: {}, stratusSubsidence: -1e-3, minimumInversion: 4, ceilingInversion: null, subsidenceMemory: 2 * 86400, subsidenceSmoothing: 2, cloudCover: 'pdf', criticalHumidity: 0.8, boundaryCriticalHumidity: 0.85, coverFloor: 0.01, overcastWater: 5e-5, overcastInversion: [8, 12], cloudOverlap: 'exponentialRandom', decorrelationLength: DECORRELATION_LENGTH, decorrelationSlope: DECORRELATION_SLOPE, prognosticHeight: true, deckRest: 'regime', deckReentry: true, deckSlab: 'fraction', deckReference: 'layer', deckInversion: 'grid', deckCloud: 'sigma', cumulusCeiling: 2500, gateMemory: 86400, stratusSolar: true, window: 0.25, tauEquator: 5.3, tauPole: 1.325, linearFraction: 0.1,
  gasFraction: 0.2, gasOpticalDepth: 7, ozoneAbsorption: 0.03, vaporAbsorption: 1, ozoneHeight: 25e3, ozoneWidth: 5e3, ozoneOpacity: 4, scaleHeight: 7e3,
  exchangeCoefficient: SEA_DRAG, latentHeat: 2.5e6, vaporCoupling: 0.55, skylight: 0, clearSkyPass: false, radiationEvery: 1, dragEvery: 1,
  longwaveScheme: 'correlated', longwaveOverlap: 'exponentialRandom', longwaveLines: 'voigt', solarGases: 'clirad', nearInfrared: 'bands', ...GREENHOUSE_GASES, ozone: 'afgl', ozoneColumn: OZONE_COLUMN, ozoneProfile: null, vaporStrength: VAPOR_STRENGTH,
  rayleighBands: RAYLEIGH_BANDS, rayleighDepth: null, nearInfraredRayleigh: NEAR_INFRARED_RAYLEIGH, upwardAbsorption: true, visibleFraction: VISIBLE_FRACTION, landAerosol: LAND_AEROSOL, seaAerosol: SEA_AEROSOL, aerosolAlbedo: 0.95, aerosolAsymmetry: 0.7, aerosolHeight: 2000, aerosol: DEFAULT_AEROSOL, aerosolScale: 1, aerosolDroplet: false, marineDms: false, dmsTwomey: false, aridAerosolFix: false, oceanBiology: false, overcastFix: false, overcastIceGate: false, buoyancyLengthWind: false, deckSolarFix: false, deckFix: false, correlatedSpread: false, smoothStandDown: false, cumulusSubcolumn: false,
  slabHeatCapacity: 2.1e7, skinHeatCapacity: 2e5, conductivity: 2, minimumThickness: 0.1, iceDensity: 917, latentHeatFusion: 3.34e5, leadClosing: 0.5, leadClosure: 'hibler', snowIceFlooding: 'pores', leadExchange: 10, areaLossFactor: 1, keepSmallIce: false, iceLight: false, brineReservoir: false, meltPonds: false, pondV2: false, thinAlbedoCurve: false, categories: 1, leadPenetration: true, iceExchange: DEFAULT_ICE_EXCHANGE,
  diffuseWaterAlbedo: 0.06, iceAlbedo: 0.62, meltingIceAlbedo: 0.48, iceMeltingRange: 1, fullAlbedoThickness: 0.5, iceSnowAlbedo: 0.75, iceFullSnow: 20, snowConductivity: 0.31, snowDensity: 300, waterDensity: 1026,
  snowAgeing: true, iceSnowFloor: 0.70, ...SNOW_AGEING, iceAlbedoPhases: DEFAULT_ICE_ALBEDO_PHASES, ...ALBEDO_PHASES,
  ...MOIST_DEFAULTS,
  richardsonCritical: 0.5, vonKarman: 0.4, searchTop: 0.5, stability: true, turbulence: 'moist', cloudTop: {}, countergradient: 0, velocityScale: 'holtslagBoville', profileHeight: 'ground', stableProfile: 'holtslagBoville', prandtlCoefficient: 7.2, momentumPrandtl: false,
  boundaryCover: 'variance', varianceFloor: 0.002, varianceScale: 5, mixingLength: 300, stableMixingLength: 30, varianceCover: 'water', buoyancyLength: 0.53, deckRegime: 'inversion', deckBypass: false,
  landed: false, soilColumn: null, landHeatCapacity: 1e6, bucketCapacity: 150, wetnessThreshold: 0.75, landAlbedo: 0.2, snowAlbedo: 0.55, fullSnow: 20,
  vegetation: true, bareAlbedo: 0.30, vegetatedAlbedo: 0.13, soilDarkening: 'surface', wetSoilAlbedo: 0.15, darkeningWetness: null, rootZoneCapacity: 300, dryWetness: 0.1, wetWetness: 0.6, iceSheetAlbedo: 0.8, iceSheetBalance: false, snowCap: 1000, bareIceAlbedo: 0.5,
  oldSnowAlbedo: 0.50, snowMasking: true, forestSnowAlbedo: 0.27, closedCanopy: 0.7, canopyMemory: 365 * 86400,
  treeline: true, seasonThreshold: 0.9, minimumSeason: 94, treelineWarmth: [6.4, 8.0], seasonMemory: 3 * 365 * 86400, treeGrowthTime: 10 * 365 * 86400, treeDeclineTime: 3 * 365 * 86400,
  treeMoisture: true, moistureMemory: 3 * 365 * 86400, forestAridity: FOREST_ARIDITY, grassland: true, forestAlbedo: 0.13, grassAlbedo: 0.20, grassSnowDarkening: 0.06, coverGoal: 'water', soilGoal: 'free', soilGoalTime: 30 * 86400, deepCapacity: null, ...SOIL_CARBON,
  growthTime: 180 * 86400, declineTime: 365 * 86400, snowDeclineTime: 720 * 86400, snowHold: false, surfaceCapacity: 15, percolationTime: 86400, stomatalResistance: 70, forestResistance: null, grassResistance: null, canopyInterception: false, growthColdest: 278.15, growthWarmest: 288.15,
  surfaceExchange: 'roughness', implicitDrag: true, virtualDensity: true, exchangeOptions: {}, ...SKIN_DEFAULTS, skinLight: JERLOV.IB,
};

export async function createGpuCore(mesh, {
  levels = sigmaInterfaces(), g = GRAVITY, cp = CP_DRY, R = R_DRY, p0 = P0, nu4 = 0, nu4Theta = 0, divergenceDamping = 0, divergenceSurfaces = 'sigma',
  divergenceViscosity = 0, temperatureClosure = 'sigma', verticalAdvection = 'centered', thetaFace = 'exner',
  dragCoefficient = SEA_DRAG, gustiness = 3, topSigma = TOP_DRAG.sigma, topDragDays = TOP_DRAG.days, spongeRates: spongeOption, spongeMeanRates: meanOption, gravityWaves = {}, referenceTheta = null, surfaceGeopotential = null, physics: physicsOptions = {},
  registerLength = 0, lake = false,
} = {}) {
  if (!DIVERGENCE_SURFACES.includes(divergenceSurfaces)) throw new Error(`divergenceSurfaces is ${DIVERGENCE_SURFACES.join(' or ')}, not ${divergenceSurfaces}`);
  if (!TEMPERATURE_CLOSURES.includes(temperatureClosure)) throw new Error(`temperatureClosure is ${TEMPERATURE_CLOSURES.join(' or ')}, not ${temperatureClosure}`);
  if (!VERTICAL_ADVECTION.includes(verticalAdvection)) throw new Error(`verticalAdvection is ${VERTICAL_ADVECTION.join(' or ')}, not ${verticalAdvection}`);
  if (!THETA_FACES.includes(thetaFace)) throw new Error(`thetaFace is ${THETA_FACES.join(' or ')}, not ${thetaFace}`);
  const hybrid = divergenceSurfaces === 'hybrid' && (divergenceDamping > 0 || divergenceViscosity > 0);
  const phys = { ...PHYSICS_DEFAULTS, ...physicsOptions, R };
  if (phys.aerosolPhase === undefined) phys.aerosolPhase = phys.aerosol === 'mac' || phys.aerosol === 'prognostic';
  Object.assign(phys, skinOptions(physicsOptions, phys.surfaceExchange), { relativeWind: relativeWindOf(physicsOptions, phys.surfaceExchange === 'roughness' && !!phys.implicitDrag) });
  if (phys.brineReservoir && !phys.iceLight) throw new Error('brineReservoir holds the light iceLight lets through the surface');
  if (typeof phys.meltPonds !== 'boolean') throw new Error(`meltPonds is true or false, not ${phys.meltPonds}`);
  if (typeof phys.pondV2 !== 'boolean') throw new Error(`pondV2 is true or false, not ${phys.pondV2}`);
  if (typeof phys.thinAlbedoCurve !== 'boolean') throw new Error(`thinAlbedoCurve is true or false, not ${phys.thinAlbedoCurve}`);
  if (typeof phys.overcastIceGate !== 'boolean') throw new Error(`overcastIceGate is true or false, not ${phys.overcastIceGate}`);
  if (phys.categories !== 1 && phys.categories !== 5) throw new Error(`categories is 1 or 5, not ${phys.categories}`);
  if (phys.categories > 1 && phys.brineReservoir) throw new Error('categories > 1 does not support brineReservoir');
  phys.deckResolved ??= phys.mixedLayerDeck && phys.prognosticHeight ? 'above' : 'added';
  phys.cloudColumns ??= phys.cloudCover === 'pdf' && phys.cloudOverlap === 'exponentialRandom';
  phys.cloudSpread ??= phys.cloudColumns ? 0.75 : 0;
  phys.longwaveTable ??= longwaveTableFor(levels, phys.longwaveLines);
  phys.iceTransfer = iceExchangeOptions(phys.iceExchange);
  const { device } = await getDevice();
  const K = levels.length - 1;
  let cumulusK0 = K;
  while (cumulusK0 > 0 && 0.5 * (levels[cumulusK0 - 1] + levels[cumulusK0]) * MAXIMUM_SURFACE_PRESSURE > phys.shallowTop) cumulusK0--;
  phys.cumulusK0 = cumulusK0;
  const spongeRates = spongeOption === undefined ? layerRates(Float64Array.from({ length: K }, (_, k) => 0.5 * (levels[k] + levels[k + 1])), spongeSigmaFor(sigmaGridName(levels)), SPONGE.days) : spongeOption;
  const spongeMeanRates = meanOption === undefined ? lidFrictionRates(levels, lidFrictionFor(sigmaGridName(levels))) : meanOption;
  const damped = Array.from({ length: K }, (_, k) => (spongeRates ? spongeRates[k] : 0) > 0 || (spongeMeanRates ? spongeMeanRates[k] : 0) > 0);
  const spongeLayers = damped.indexOf(false), spongeLayerCount = spongeLayers < 0 ? K : spongeLayers;
  if (damped.some((on, k) => k >= spongeLayerCount && on)) throw new Error('the sponge is on the top layers only');
  const sponge = spongeLayerCount ? { ...spongeGeometry(mesh), layers: spongeLayerCount } : null;
  const waves = gravityWaves === false ? null : { ...GRAVITY_WAVES, ...gravityWaves };
  let formTop = 0;
  while (formTop < K - 1 && 0.5 * (levels[formTop] + levels[formTop + 1]) <= phys.searchTop) formTop++;
  if (!(Number.isInteger(phys.radiationEvery) && phys.radiationEvery >= 1)) throw new Error(`radiationEvery must be a whole number of steps, 1 or more, not ${phys.radiationEvery}`);
  if (!(Number.isInteger(phys.dragEvery) && phys.dragEvery >= 1)) throw new Error(`dragEvery must be a whole number of steps, 1 or more, not ${phys.dragEvery}`);
  const heldRadiation = phys.radiationEvery > 1, skinOn = !!(phys.warmLayer || phys.coolSkin), layeredOn = phys.shortwave === 'layered', climatologyMac = phys.aerosol === 'mac', prognosticAerosolOn = phys.aerosol === 'prognostic', macOn = climatologyMac || prognosticAerosolOn;
  if (typeof phys.marineDms !== 'boolean') throw new Error(`marineDms is true or false, not ${phys.marineDms}`);
  if (phys.marineDms && !prognosticAerosolOn) throw new Error("marineDms needs aerosol 'prognostic'");
  if (typeof phys.dmsTwomey !== 'boolean') throw new Error(`dmsTwomey is true or false, not ${phys.dmsTwomey}`);
  if (phys.dmsTwomey && (!phys.aerosolDroplet || !phys.marineDms)) throw new Error('dmsTwomey needs aerosolDroplet and marineDms');
  if (phys.autoconversionLaw !== 'linear' && phys.autoconversionLaw !== 'sundqvist') throw new Error(`autoconversionLaw must be 'linear' or 'sundqvist', not ${phys.autoconversionLaw}`);
  if (typeof phys.aridAerosolFix !== 'boolean') throw new Error(`aridAerosolFix is true or false, not ${phys.aridAerosolFix}`);
  if (phys.aridAerosolFix && !prognosticAerosolOn) throw new Error("aridAerosolFix needs aerosol 'prognostic'");
  if (phys.deepCapacity === null) phys.deepCapacity = phys.landed && phys.vegetation ? DEEP_CAPACITY : 0;
  if (!(typeof phys.deepCapacity === 'number' && phys.deepCapacity >= 0 && Number.isFinite(phys.deepCapacity))) throw new Error(`deepCapacity is the deep store's capacity in kg/m², 0 (none) or more, not ${phys.deepCapacity}`);
  const deepOn = phys.deepCapacity > 0;
  if (deepOn && !phys.vegetation) throw new Error('deepCapacity needs vegetation: only the trees draw on the deep store');
  if (phys.soilGoal !== 'free' && phys.soilGoal !== 'observed') throw new Error(`soilGoal is 'free' or 'observed', not ${phys.soilGoal}`);
  const goalOn = phys.soilGoal === 'observed';
  if (goalOn && !phys.vegetation) throw new Error("soilGoal 'observed' needs vegetation: the goal is the root zone's and the surface layer's");
  const L = layoutFor(mesh, K, K - cumulusK0, phys.plumeMomentum ? K : 0, phys.orography ? K : 0, sponge, !!waves, phys.formDrag ? K - formTop : 0, Math.min(SUBCLOUD_LAYERS, K), heldRadiation, skinOn, hybrid, lake, layeredOn, phys.soilColumn ? phys.soilColumn.depths.length - 1 : 0, macOn, phys.coverGoal === 'observed', deepOn, phys.countergradient > 0, phys.velocityScale === 'holtslagBoville', !!phys.relativeWind, !!phys.brineReservoir, !!phys.midLevelConvection && phys.convectionType === 'testParcel', goalOn, phys.iceTransfer.turbulent, !!phys.iceDeposition, prognosticAerosolOn, !!phys.canopyInterception, !!phys.meltPonds, phys.categories, !!phys.oceanBiology, !!phys.marineDms);
  phys.subcloudLayers = Math.min(SUBCLOUD_LAYERS, K);
  const { C, E, V } = L;
  const kappa = R / cp;
  const sigmaUpper = levels.subarray(0, K), sigmaLower = levels.subarray(1, K + 1);
  const dSigma = Float64Array.from(sigmaLower, (s, k) => s - sigmaUpper[k]);
  const sigmaMid = Float64Array.from(sigmaLower, (s, k) => 0.5 * (s + sigmaUpper[k]));
  const topRate = Float64Array.from(sigmaMid, (s) => (topDragDays > 0 && s < topSigma ? (topSigma - s) / topSigma / (topDragDays * 86400) : 0));
  const shape = Float64Array.from({ length: K }, (_, k) => phys.linearFraction * (levels[k + 1] - levels[k]) + (1 - phys.linearFraction) * (levels[k + 1] ** 4 - levels[k] ** 4));
  const ozoneAbove = (sigma) => (sigma <= 0 ? 0 : (1 + Math.exp(-phys.ozoneHeight / phys.ozoneWidth)) / (1 + Math.exp((-phys.scaleHeight * Math.log(sigma) - phys.ozoneHeight) / phys.ozoneWidth)));
  const beamLeft = (sigma) => Math.exp(-phys.ozoneOpacity * ozoneAbove(sigma));
  const ozoneFraction = Float64Array.from({ length: K }, (_, k) => (beamLeft(levels[k]) - beamLeft(levels[k + 1])) / (1 - Math.exp(-phys.ozoneOpacity)));
  const gasEmissivity = Float64Array.from({ length: K }, (_, k) => 1 - Math.exp(-phys.gasOpticalDepth * (levels[k + 1] - levels[k])));
  const aerosolFraction = Float64Array.from({ length: K }, (_, k) => levels[k + 1] ** (phys.scaleHeight / phys.aerosolHeight) - levels[k] ** (phys.scaleHeight / phys.aerosolHeight));
  const ozoneShare = Float64Array.from({ length: K }, (_, k) => ozoneAbove(levels[k + 1]) - ozoneAbove(levels[k]));
  let kTop = 0;
  while (kTop < K - 1 && sigmaMid[kTop] <= phys.searchTop) kTop++;

  const mi = new Int32Array(L.MI.total);
  const put = (arr, off, src) => arr.set(src, off);
  const mf = new Float32Array(L.MF.total);
  fillMeshTables(mesh, L.MI, L.MF, mi, mf);
  if (sponge) { put(mi, L.MI.SBC, sponge.order); put(mi, L.MI.SBS, sponge.bandStart); put(mi, L.MI.SEB, sponge.edgeBand); }
  if (surfaceGeopotential) put(mf, L.MF.PHIS, surfaceGeopotential);
  if (sponge) {
    const paddedWeight = (weights) => Float64Array.from({ length: MAX_EDGES * C }, (_, slot) => { const i = Math.floor(slot / MAX_EDGES), m = slot % MAX_EDGES; return m < mesh.nEdgesOnCell[i] ? weights[mesh.maxEdges * i + m] : 0; });
    put(mf, L.MF.SEW, paddedWeight(sponge.eastWeight)); put(mf, L.MF.SNW, paddedWeight(sponge.northWeight));
    put(mf, L.MF.SES, sponge.edgeShare); put(mf, L.MF.SEE, sponge.edgeEast); put(mf, L.MF.SEN, sponge.edgeNorth);
  }
  const waveColumns = waves ? gravityWaveColumns(mesh, sigmaMid, p0, waves) : null;
  if (waves) {
    put(mi, L.MI.GWS, waveColumns.source); put(mf, L.MF.GWF, waveColumns.scale);
    const onPole = (i) => Math.abs(mesh.latCell[i]) > Math.PI / 2 - 1e-9;
    const frame = (i) => { const lat = mesh.latCell[i], lon = mesh.lonCell[i]; return onPole(i) ? [0, 0, 0, 0, 0, 0] : [-Math.sin(lon), Math.cos(lon), -Math.sin(lat) * Math.cos(lon), -Math.sin(lat) * Math.sin(lon), Math.cos(lat), 0]; };
    put(mf, L.MF.GWX, Float64Array.from({ length: 6 * C }, (_, x) => frame(Math.floor(x / 6))[x % 6]));
    put(mf, L.MF.GWP, Float64Array.from({ length: 4 * E }, (_, x) => {
      const e = Math.floor(x / 4), s = Math.floor((x % 4) / 2), f = frame(mesh.cellsOnEdge[2 * e + s]), n = mesh.nEdge.subarray(3 * e, 3 * e + 3);
      return x % 2 === 0 ? f[0] * n[0] + f[1] * n[1] : f[2] * n[0] + f[3] * n[1] + f[4] * n[2];
    }));
  }
  if (surfaceGeopotential) put(mf, L.MF.GPHIS, Float64Array.from({ length: E }, (_, e) => (surfaceGeopotential[mesh.cellsOnEdge[2 * e + 1]] - surfaceGeopotential[mesh.cellsOnEdge[2 * e]]) / mesh.dcEdge[e]));
  const lv = new Float32Array(L.LV.total);
  put(lv, L.LV.SL, sigmaLower); put(lv, L.LV.SU, sigmaUpper); put(lv, L.LV.DS, dSigma); put(lv, L.LV.SM, sigmaMid); put(lv, L.LV.TOP, topRate);
  if (spongeRates) put(lv, L.LV.SPG, spongeRates);
  if (spongeMeanRates) put(lv, L.LV.SPMR, spongeMeanRates);
  if (hybrid) { put(lv, L.LV.HW, hybridWeights(sigmaMid)); put(lv, L.LV.DLS, logSigmaSteps(sigmaMid)); }
  const cl = Float64Array.from(sigmaLower, (s) => Math.pow(s, kappa));
  const cm = Float64Array.from(sigmaLower, (s, k) => (Math.pow(s, 1 + kappa) - Math.pow(sigmaUpper[k], 1 + kappa)) / ((1 + kappa) * dSigma[k]));
  const cd = Float64Array.from(sigmaLower, (s, k) => (kappa / (1 + kappa)) * (Math.pow(s, 1 + kappa) - Math.pow(sigmaUpper[k], 1 + kappa)) / dSigma[k]);
  const ca = Float64Array.from(sigmaLower, (s, k) => (k < K - 1 ? cm[k + 1] - cl[k] : 0));
  const cb = Float64Array.from(sigmaLower, (s, k) => cl[k] - cm[k]);
  const ct = Float64Array.from(sigmaLower, (s, k) => (k < K - 1 ? cb[k] / (cm[k + 1] - cm[k]) : 0));
  put(lv, L.LV.CL, cl); put(lv, L.LV.CM, cm); put(lv, L.LV.CD, cd); put(lv, L.LV.CA, ca); put(lv, L.LV.CB, cb); put(lv, L.LV.CT, ct);
  const thetaRef = referenceTheta ? Float64Array.from(referenceTheta) : new Float64Array(K);
  const gr = new Float64Array(K), gabs = new Float64Array(K);
  gr[K - 1] = cp * thetaRef[K - 1] * cb[K - 1];
  for (let k = K - 2; k >= 0; k--) gr[k] = cp * (thetaRef[k + 1] * ca[k] + thetaRef[k] * cb[k]);
  gabs[K - 1] = gr[K - 1];
  for (let k = K - 2; k >= 0; k--) gabs[k] = gabs[k + 1] + gr[k];
  put(lv, L.LV.GR, gr); put(lv, L.LV.GABS, gabs); put(lv, L.LV.SHAPE, shape); put(lv, L.LV.OZ, ozoneFraction); put(lv, L.LV.GASE, gasEmissivity); put(lv, L.LV.AER, aerosolFraction); put(lv, L.LV.OZS, ozoneShare);

  const twoTileIce = phys.surfaceExchange === 'roughness' && (phys.exchangeOptions?.seaIceTiles ?? EXCHANGE_DEFAULTS.seaIceTiles) === 'two';
  const buffers = {
    MI: storageBuffer(device, mi), MF: storageBuffer(device, mf), LV: storageBuffer(device, lv),
    S: emptyBuffer(device, 4 * L.S.total),
    ...Object.fromEntries(['T', 'K1', 'K2', 'K3', 'K4'].map((name) => [name, emptyBuffer(device, 4 * Math.max(L.S.total, registerLength, name === 'K1' ? Math.max(LONGWAVE_STASH_FLOATS(L.K, L.C, phys.vaporShielding === 'cloudTop' || macOn, twoTileIce), phys.marineDms ? 5 * L.KC : 0) : 0))])),
    D: emptyBuffer(device, 4 * L.D.total), P: storageBuffer(device, Float32Array.of(0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0)), PH: emptyBuffer(device, 4 * L.PH.total),
    FR: emptyBuffer(device, 4 * L.FR.total), FP: storageBuffer(device, new Float32Array(8)), PR: emptyBuffer(device, 32 * RING_SLOTS),
    ...(climatologyMac ? { AERSTAGE: emptyBuffer(device, 4 * AEROSOL_FIELDS * L.C) } : {}),
  };
  for (const [name, b] of Object.entries(buffers)) b.label = name;

  const layout = device.createBindGroupLayout({ entries: Array.from({ length: 8 }, (_, binding) => ({ binding, visibility: GPUShaderStage.COMPUTE, buffer: { type: 'storage' } })) });
  const pipelineLayout = device.createPipelineLayout({ bindGroupLayouts: [layout] });
  const head = prelude(L, { kappa, cp, p0, g, R, dragCoefficient, gustiness, physics: physicsConstants({ ...phys, kTop, stratusLayer: nearestLayer(sigmaMid, phys.stratusSigma), stabilityLayer: nearestLayer(sigmaMid, STABILITY_SIGMA) }) + orographyConstants(phys), functions: physicsFunctions(phys) });
  const preludeConstants = head.slice(0, head.indexOf('@group(0) @binding(0)'));
  const sharedConstants = fieldConstants(L, { kappa, cp, p0, g, R, dragCoefficient, gustiness });
  let meshSpacing = 0;
  for (let e = 0; e < E; e++) meshSpacing += mesh.dcEdge[e];
  meshSpacing /= E;
  const divergenceStep = divergenceDamping * meshSpacing * meshSpacing, divergenceOn = divergenceViscosity > 0 || divergenceStep > 0;
  const kernels = {};
  const waveSource = waveColumns ? waveColumns.deepest : 0, waveAmplitudes = waves ? gravityWaveSpectrum({ ...waves, flux: 1 }) : [0];
  const waveSums = gravityWaveSums(waveAmplitudes), waveBreaking = waves ? gravityWaveBreaking(waves) : [0];
  const waveLid = waves ? gravityWaveLid(sigmaMid, waves.lidPressure, p0) : 1, waveLidTotal = dSigma.subarray(0, waveLid).reduce((sum, x) => sum + x, 0);
  const waveLidShares = Array.from({ length: waveLid }, (_, k) => (dSigma[k] / waveLidTotal).toExponential(9)).join(', ');
  const waveConstants = (body) => body.replaceAll('GW_TESTED', waves && waves.lidTests ? '0' : String(waveLid)).replaceAll('GW_LID_SHARES', waveLidShares).replaceAll('GW_LID', String(waveLid)).replaceAll('GW_BREAKING', Array.from(waveBreaking, (x) => x.toExponential(9)).join(', ')).replaceAll('GW_INTERMITTENT', waves && waves.breakingAmplitude ? 'true' : 'false').replaceAll('GW_SUMS', Array.from(waveSums, (x) => x.toExponential(9)).join(', ')).replaceAll('GW_SOURCE_PLUS', String(waveSource + 1)).replaceAll('GW_SOURCE', String(waveSource)).replaceAll('GW_J_PLUS', String(waveAmplitudes.length + 1)).replaceAll('GW_J', String(waveAmplitudes.length))
    .replaceAll('GW_DC', waves ? waves.speedStep.toFixed(6) : '0.0').replaceAll('GW_KH', waves ? (2 * Math.PI / waves.wavelength).toExponential(9) : '0.0').replaceAll('GW_N2_FLOOR', waves ? (waves.minimumFrequency ** 2).toExponential(9) : '0.0');
  const passes = layeredOn ? LAYERED_PASSES : PHYSICS_PASSES;
  const iceCellAlb = !!phys.meltPonds || phys.categories > 1;
  const kernelBodies = { ...KERNELS, ...PHYSICS_KERNELS, radiation: radiationKernel(heldRadiation, layeredOn, macOn, phys.traceCloudPath != null, twoTileIce, iceCellAlb), ...(layeredOn ? { layered: layeredPass(phys, heldRadiation) } : {}), longwave: longwaveKernel(heldRadiation, phys.longwaveTable.points.length, twoTileIce), physics: physicsKernel(skinOn, macOn, deepOn, phys.iceTransfer.turbulent && phys.iceTransfer.leadTemperature === 'water', twoTileIce, iceCellAlb, !!phys.overcastIceGate), physicsSurface: physicsSurfaceKernel(heldRadiation, skinOn, phys.soilColumn, phys.coverGoal === 'observed', deepOn, phys), ...(phys.orography ? OROGRAPHY_KERNELS : {}), ...(prognosticAerosolOn ? prognosticAerosolKernels(phys) : {}), ...FRAME_KERNELS, frameReduce: reductionKernel(REDUCED, { count: C, base: 'FR_PART', setup: REDUCED_SETUP }) };
  if (phys.categories > 1) kernelBodies.adjustRain = multiCatRain(kernelBodies.adjustRain, phys.categories);
  if (!waves) { delete kernelBodies.gravityWaves; delete kernelBodies.gravityWaveDrag; }
  if (!sponge) { delete kernelBodies.spongeMean; delete kernelBodies.spongeApply; }
  if (!hybrid) { delete kernelBodies.divergenceHybrid; delete kernelBodies.divergenceDampHybrid; }
  if (temperatureClosure === 'standard') kernelBodies.lapScalar1 = standardReferenceClosure(kernelBodies.lapScalar1);
  if (thetaFace === 'arakawaSuarez') kernelBodies.cellTendency = hydrostaticThetaFaces(kernelBodies.cellTendency);
  if (verticalAdvection === 'vanLeerWater') kernelBodies.cellTendency = limitedInterfaces(kernelBodies.cellTendency);
  if (phys.iceDeposition && (phys.rainEvaporationLaw !== 'deficit' || phys.rainEvaporationCeiling != null)) throw new Error("iceDeposition runs only with rainEvaporationLaw 'deficit' and no rainEvaporationCeiling: under the others the engines part where ice falls into rain");
  if (phys.rainEvaporationLaw !== 'deficit' || phys.rainEvaporationCeiling != null) kernelBodies.adjustRain = rainEvaporationOptions(kernelBodies.adjustRain);
  if (phys.convectionRetype && phys.convectionType === 'testParcel') for (const name of ADJUST_KERNELS) kernelBodies[name] = plumeRetype(kernelBodies[name]);
  if (phys.shallowRetype && phys.convectionType === 'testParcel') for (const name of ADJUST_KERNELS) kernelBodies[name] = shallowPlumeRetype(kernelBodies[name]);
  if (phys.bergeronAutoconversion && !phys.iceDeposition) kernelBodies.adjustRain = bergeronRain(kernelBodies.adjustRain, phys.bergeronScaling);
  if (phys.iceFallMelt === 'freezing' && !phys.iceDeposition) kernelBodies.adjustRain = freezingIceFallRain(kernelBodies.adjustRain);
  if (phys.marineStratiform) kernelBodies.adjustRain = marineStratiformRain(kernelBodies.adjustRain);
  if (phys.iceDeposition) kernelBodies.adjustRain = cloudIceRain(kernelBodies.adjustRain, phys);
  if (phys.cirrusFall) kernelBodies.adjustRain = cirrusFallRain(kernelBodies.adjustRain);
  if (phys.autoconversionLaw === 'sundqvist') kernelBodies.adjustRain = sundqvistRain(kernelBodies.adjustRain);
  if (phys.relativeWind && !(phys.surfaceExchange === 'roughness' && phys.implicitDrag)) throw new Error('relativeWind needs the implicit drag of the roughness exchange');
  if (phys.relativeWind) Object.assign(kernelBodies, relativeWindKernels(kernelBodies));
  if (phys.virtualDensity) Object.assign(kernelBodies, virtualDensityKernels(kernelBodies));
  kernelBodies.pblDiagnose = boundaryLayerDiagnosis(kernelBodies.pblDiagnose, phys);
  if (deepOn) kernelBodies.adjustRain = deepStoreRain(kernelBodies.adjustRain);
  if (phys.midLevelConvection && phys.convectionType === 'testParcel') for (const name of ADJUST_KERNELS) kernelBodies[name] = midLevelPlume(kernelBodies[name], !!phys.convectionRetype);
  if (phys.midLevelConvection && phys.shallowRetype && phys.convectionType === 'testParcel') for (const name of ADJUST_KERNELS) kernelBodies[name] = sentBackMidLevel(kernelBodies[name], !!phys.convectionRetype);
  if (phys.midLevelConvection && phys.convectionType === 'testParcel') kernelBodies.cellTendency = omegaStore(kernelBodies.cellTendency);
  if (phys.iceDeposition) kernelBodies.adjustMix = cloudIceMix(kernelBodies.adjustMix);
  if (phys.iceDeposition) kernelBodies.adjustPlume = cloudIcePlume(kernelBodies.adjustPlume, phys.detrainedPhase !== 'liquid');
  if (phys.cloudPhase === 'memory') Object.assign(kernelBodies, cloudPhaseKernels(kernelBodies));
  if (phys.phaseExponent !== undefined && phys.phaseExponent !== 1) Object.assign(kernelBodies, phaseCurveKernels(kernelBodies, !!phys.aerosolPhase));
  if (phys.aerosolDroplet) Object.assign(kernelBodies, aerosolDropletKernels(kernelBodies));
  if (phys.downdraftLfs) kernelBodies.adjustPlume = downdraftLfsPlume(kernelBodies.adjustPlume);
  if (phys.pcapeConvergence) kernelBodies.adjustPlume = pcapeConvergencePlume(kernelBodies.adjustPlume);
  if (phys.testParcelSubcloud === 'unmixed') kernelBodies.adjustPlume = unmixedTestParcelPlume(kernelBodies.adjustPlume);
  if (phys.plumeEvaporationLaw === 'kessler') kernelBodies.adjustRain = convectiveKesslerRain(kernelBodies.adjustRain);
  if (phys.forestResistance !== null || phys.grassResistance !== null || phys.canopyInterception) Object.assign(kernelBodies, landCanopyKernels(kernelBodies, phys));
  if (lake) Object.assign(kernelBodies, lakeKernels(kernelBodies, { held: heldRadiation, skin: skinOn }));
  for (const [name, raw] of Object.entries(kernelBodies)) {
    const body = waveConstants(raw);
    const code = head + body.replaceAll('S_TOTAL', String(L.S.total)).replaceAll('i32(id.x)', '(i32(id.x) + i32(id.y) * 4194240)');
    const module = device.createShaderModule({ code, label: name });
    kernels[name] = device.createComputePipeline({ label: name, layout: pipelineLayout, compute: { module, entryPoint: 'main' } });
  }
  const groups = new Map();
  function group(IN, OUT, D = buffers.D, P = buffers.P, MF = buffers.MF, LV = buffers.LV) {
    const key = bufferKey([IN, OUT, D, P, MF, LV]);
    let g = groups.get(key);
    if (!g) {
      g = device.createBindGroup({ layout, entries: [buffers.MI, MF, LV, IN, OUT, D, P, buffers.PH].map((buffer, binding) => ({ binding, resource: { buffer } })) });
      groups.set(key, g);
    }
    return g;
  }
  function dispatch(pass, name, bindGroup, count) {
    pass.setPipeline(kernels[name]);
    pass.setBindGroup(0, bindGroup);
    const groups = Math.ceil(count / (WORKGROUP * (ELEMENTS_PER_THREAD[name] ?? 1)));
    pass.dispatchWorkgroups(Math.min(groups, 65535), Math.ceil(groups / 65535));
  }

  function tendencyPasses(pass, IN, OUT, last) {
    const g = group(IN, OUT);
    dispatch(pass, 'flux', g, E);
    dispatch(pass, last ? 'columnLast' : 'column', g, C);
    dispatch(pass, 'vertexPi', g, V);
    dispatch(pass, 'pvVertex', g, V);
    dispatch(pass, 'pvEdge', g, E);
    dispatch(pass, 'cellTendency', g, C);
    dispatch(pass, 'momentum', g, E);
  }

  /*
   * Step work is recorded through `encode`/`compute`, and the eight
   * parameters of P (or of another kernel's parameter buffer) through
   * `writeParams`: the core's, the ocean's and the forcing recorder's.
   * Outside a batch each record is its own submission after a queue
   * write of the parameters. Inside `batched` every record goes into one
   * encoder, and each parameter set is staged in a host array and copied
   * into its buffer by a copy command at its place in that encoder. The
   * staged sets reach the ring buffer PR in one queue write just before
   * the encoder is submitted, so the dispatches see exactly the
   * parameters they would have seen stepping one at a time. A full ring
   * submits what it holds and starts again at its first slot, which the
   * queue orders after the work already submitted.
   */
  const staged = new Float32Array(8 * RING_SLOTS);
  let batch = null;
  function encode(record) {
    const encoder = batch ? batch.encoder : device.createCommandEncoder();
    record(encoder);
    if (!batch) device.queue.submit([encoder.finish()]);
  }
  function compute(record) {
    encode((encoder) => { const pass = encoder.beginComputePass(); record(pass); pass.end(); });
  }
  function flush(more) {
    if (batch.slots) device.queue.writeBuffer(buffers.PR, 0, staged.subarray(0, 8 * batch.slots));
    device.queue.submit([batch.encoder.finish()]);
    batch.submissions++;
    batch.slots = 0;
    batch.staged = false;
    batch.encoder = more ? device.createCommandEncoder() : null;
  }
  function writeParams(values, target = buffers.P, offset = 0) {
    if (!batch) { device.queue.writeBuffer(target, offset, values); return; }
    if (batch.slots === RING_SLOTS) flush(true);
    staged.set(values, 8 * batch.slots);
    batch.encoder.copyBufferToBuffer(buffers.PR, 32 * batch.slots, target, offset, 32);
    batch.slots++;
  }
  function clearBuffer(buffer, offset, size) {
    if (batch) batch.encoder.clearBuffer(buffer, offset, size);
    else device.queue.writeBuffer(buffer, offset, new Uint8Array(size));
  }
  async function batched(run) {
    if (batch) throw new Error('a batch is already being recorded');
    batch = { encoder: device.createCommandEncoder(), slots: 0, submissions: 0 };
    try {
      await run();
      flush(false);
      return batch.submissions;
    } finally {
      batch = null;
    }
  }

  const params = new Float32Array(8);
  function setParams(values) { params.set(values); writeParams(params); }

  function rungeKutta(dt) {
    const stage = (IN, OUT, factor, next) => {
      setParams([factor]);
      compute((pass) => {
        tendencyPasses(pass, IN, OUT, !next);
        if (next) dispatch(pass, 'advance', group(buffers.S, next, OUT), L.S.total);
      });
    };
    stage(buffers.S, buffers.K1, dt / 2, buffers.T);
    stage(buffers.T, buffers.K2, dt / 2, buffers.T);
    stage(buffers.T, buffers.K3, dt, buffers.T);
    stage(buffers.T, buffers.K4, 0, null);
    setParams([dt / 6]);
    compute((pass) => dispatch(pass, 'combine', group(buffers.S, buffers.K1, buffers.K2, buffers.P, buffers.K3, buffers.K4), L.S.total));
  }

  async function step(dt) {
    rungeKutta(dt);
    closurePasses(dt);
    await device.queue.onSubmittedWorkDone();
  }

  function closurePasses(dt) {
    const g = group(buffers.S, buffers.K1);
    if (nu4Theta > 0) {
      setParams([dt * nu4Theta, 0]);
      compute((pass) => {
        dispatch(pass, 'lapScalar1', g, C);
        dispatch(pass, 'lapScalar2', g, C);
      });
    }
    if (nu4 > 0) {
      for (const second of [0, 1]) {
        setParams([dt * nu4, second]);
        compute((pass) => {
          dispatch(pass, 'divCurl', g, C + V);
          dispatch(pass, 'lapVelocity', g, E);
        });
      }
    }
    if (divergenceOn) {
      setParams([divergenceViscosity > 0 ? divergenceViscosity * dt : divergenceStep, 0, nu4 > 0 ? 1 : 0]);
      compute((pass) => {
        dispatch(pass, hybrid ? 'divergenceHybrid' : 'divCurl', g, C);
        dispatch(pass, hybrid ? 'divergenceDampHybrid' : 'divergenceDamp', g, E);
      });
    }
    if (sponge) {
      setParams([dt, 0, nu4 > 0 || divergenceOn ? 1 : 0]);
      compute((pass) => {
        dispatch(pass, 'spongeMean', g, sponge.layers * sponge.bands * WORKGROUP);
        dispatch(pass, 'spongeApply', g, E);
      });
    }
  }

  const aerosol = climatologyMac ? createAerosolSampler(mesh, loadAerosol(phys.aerosolData)) : null;
  let aerosolSent = false;
  /*
   * The climatology's eight fields of the model day into PH_AER, through a staging buffer and a
   * copy in the step's own place in the queue; a copy still waiting in a batch is submitted
   * before the staging buffer is written again.
   */
  function refreshAerosol(time) {
    if (!aerosol || (!aerosol.update(time) && aerosolSent)) return;
    if (batch && batch.staged) flush(true);
    writeInPieces(device, buffers.AERSTAGE, 0, aerosol.fields);
    encode((encoder) => encoder.copyBufferToBuffer(buffers.AERSTAGE, 0, buffers.PH, 4 * L.PH.AER, 4 * aerosol.fields.length));
    if (batch) batch.staged = true;
    aerosolSent = true;
  }

  let stepCount = 0, dragCall = -1, lastStep = 0;
  const hooks = { beforePhysics: null, afterPhysics: null, landWeights: null };
  async function stepModel(dt, time) {
    lastStep = dt;
    const sun = sunDirection(time, undefined, phys.orbit);
    rungeKutta(dt);
    stepCount++;
    if (hooks.beforePhysics) await hooks.beforePhysics(dt, stepCount);
    refreshAerosol(time);
    const g = group(buffers.S, buffers.K1);
    const [seasonKeep, moistureKeep, hold] = hooks.landWeights ? hooks.landWeights(dt) : [1 - Math.exp(-dt / phys.seasonMemory), 1 - Math.exp(-dt / phys.moistureMemory), 0];
    setParams([dt, (time % YEAR) / YEAR, sun[0], sun[1], sun[2], seasonKeep, moistureKeep, hold]);
    if (phys.orbit !== 'circular') writeParams(Float32Array.of(sunDistance(time, phys.orbit), 0, 0, 0, 0, 0, 0, 0), buffers.P, 32);
    if (heldRadiation) {
      const into = Math.round(time / dt) % phys.radiationEvery;
      writeParams(new Float32Array([into === 0 ? 1 : 0, phys.radiationEvery - into, 2 * Math.PI * dt / DAY, 0, 0, 0, 0, 0]), buffers.PH, 4 * L.PH.RADP);
    }
    const index = Math.round(time / dt), drags = phys.dragEvery === 1 || !(dragCall >= index - index % phys.dragEvery && dragCall <= index);
    if (drags) dragCall = index;
    compute((pass) => {
      for (const name of passes) dispatch(pass, name, g, C);
      dispatch(pass, 'pblDiagnose', g, C);
      if (waves && drags) dispatch(pass, 'gravityWaves', g, C);
      if (phys.orography && drags) dispatch(pass, 'orography', g, C);
    });
    if (hooks.afterPhysics) await hooks.afterPhysics(dt, stepCount);
    closurePasses(dt);
    setParams([dt, (time % YEAR) / YEAR, sun[0], sun[1], sun[2], seasonKeep, moistureKeep, hold]);
    compute((pass) => {
      for (const name of ADJUST_KERNELS) dispatch(pass, name, g, C);
      dispatch(pass, 'mixMomentum', g, E);
      if (phys.orography) dispatch(pass, 'orographyApply', g, E);
      if (waves) dispatch(pass, 'gravityWaveDrag', g, E);
      dispatch(pass, 'dissipationHeat', g, C);
      dispatch(pass, 'dissipationClear', g, L.KE);
      if (prognosticAerosolOn) {
        dispatch(pass, 'aerosolAdvect', g, C);
        dispatch(pass, 'aerosolColumn', g, C);
      }
    });
  }

  const retained = { treeCover: null, greenMax: null, orography: null, wind: null, land: null, drag: null, heat: null, reference: null, soil: null, snow: null, vegetation: null, snowAlbedo: null, canopy: null, seasonLength: null, seasonWarmth: null, rainMean: null, demandMean: null, soilCarbon: null, litterMean: null, decayMean: null, snowFreeCover: null, concentration: null, brine: null, pondVol: null, pondLid: null, catArea: null, catVol: null, catSnow: null, catSkin: null, mlmSubsidence: null, mlmHeight: null, mlmGate: null, convectiveRain: null, largeScaleRain: null, meanAbsorbedSolar: null, meanOutgoingLongwave: null, meanPlanetaryAlbedo: null, meanShortwaveCloudEffect: null, meanLongwaveCloudEffect: null, boundaryDepth: null, mixingTop: null, regime: null, buoyancyFlux: null, evaporation: null, cumulusCover: null, cumulusWater: null, subcloudVirtual: null, cloudIceShare: null, soilDeep: null, deepWater: null, canopyWater: null, prognosticDust: null, prognosticSalt: null, prognosticBio: null, prognosticSmoke: null, prognosticDms: null, dmsDepth: null, chlorophyll: null, aerosolFields: null };
  function uploadPhysics({ capacity = null, oceanFlux = null, transmission = null, penetrated = null, waterHeat = null, conductance = null, oceanCells, chlorophyll, orography, wind, land, drag, heat, reference, soil, snow, vegetation, snowAlbedo, canopy, seasonLength, seasonWarmth, rainMean, demandMean, soilCarbon, litterMean, decayMean, snowFreeCover, concentration, brine, pondVol, pondLid, catArea, catVol, catSnow, catSkin, mlmSubsidence, mlmHeight, mlmGate, convectiveRain, largeScaleRain, meanAbsorbedSolar, meanOutgoingLongwave, meanPlanetaryAlbedo, meanShortwaveCloudEffect, meanLongwaveCloudEffect, boundaryDepth, mixingTop, regime, buoyancyFlux, evaporation, cumulusCover, cumulusWater, subcloudVirtual, cloudIceShare, warmLayer, coolSkin, soilDeep, treeCover, greenMax, deepWater, canopyWater, seaFlow, wetnessMonthly, goalAdded, goalRemoved, goalCover, goalTrees, prognosticDust, prognosticSalt, prognosticBio, prognosticSmoke, prognosticDms, dmsDepth, aerosolFields } = {}) {
    if (cloudIceShare != null && cloudIceShare.length !== K * mesh.nCells) throw new Error(`cloudIceShare must hold K × C = ${K * mesh.nCells} values, not ${cloudIceShare.length}`);
    for (const [name, value] of Object.entries({ oceanCells, chlorophyll, orography, wind, land, drag, heat, reference, soil, snow, vegetation, snowAlbedo, canopy, seasonLength, seasonWarmth, rainMean, demandMean, soilCarbon, litterMean, decayMean, snowFreeCover, concentration, brine, pondVol, pondLid, catArea, catVol, catSnow, catSkin, mlmSubsidence, mlmHeight, mlmGate, convectiveRain, largeScaleRain, meanAbsorbedSolar, meanOutgoingLongwave, meanPlanetaryAlbedo, meanShortwaveCloudEffect, meanLongwaveCloudEffect, boundaryDepth, mixingTop, regime, buoyancyFlux, evaporation, cumulusCover, cumulusWater, subcloudVirtual, cloudIceShare, warmLayer, coolSkin, soilDeep, treeCover, greenMax, deepWater, canopyWater, seaFlow, wetnessMonthly, goalAdded, goalRemoved, goalCover, goalTrees, prognosticDust, prognosticSalt, prognosticBio, prognosticSmoke, prognosticDms, dmsDepth, aerosolFields })) if (value !== undefined) retained[name] = value;
    const ph = new Float32Array(L.PH.total);
    for (let i = 0; i < C; i++) {
      const lat = mesh.latCell[i];
      ph[L.PH.TAU + i] = phys.tauEquator + (phys.tauPole - phys.tauEquator) * Math.sin(lat) ** 2;
      ph[L.PH.CAP + i] = capacity ? capacity[i] : phys.slabHeatCapacity;
      ph[L.PH.OFLUX + i] = oceanFlux ? oceanFlux[i] : 0;
      ph[L.PH.TRANS + i] = transmission ? transmission[i] : 0;
      ph[L.PH.PEN + i] = penetrated ? penetrated[i] : 0;
      if (L.PH.WHEAT !== undefined) { ph[L.PH.WHEAT + i] = waterHeat ? waterHeat[i] : 0; ph[L.PH.CONDUCT + i] = conductance ? conductance[i] : 0; ph[L.PH.WET + i] = retained.oceanCells ? retained.oceanCells[i] : 1; }
      ph[L.PH.LAND + i] = retained.land ? retained.land[i] : 0;
      ph[L.PH.DRAG + i] = retained.drag ? retained.drag[i] : dragCoefficient;
      ph[L.PH.HEATX + i] = retained.heat ? retained.heat[i] : phys.landed ? ph[L.PH.DRAG + i] : phys.exchangeCoefficient;
      ph[L.PH.REFX + i] = retained.reference ? retained.reference[i] : ph[L.PH.HEATX + i];
      ph[L.PH.XWIND + i] = retained.wind ? retained.wind[i] : gustiness;
      ph[L.PH.T2M + i] = NaN;
      ph[L.PH.SOIL + i] = retained.soil ? retained.soil[i] : 0;
      ph[L.PH.SNOW + i] = retained.snow ? retained.snow[i] : 0;
      ph[L.PH.CONC + i] = retained.concentration ? retained.concentration[i] : 0;
      if (L.PH.BRINE !== undefined) ph[L.PH.BRINE + i] = retained.brine ? retained.brine[i] : 0;
      if (L.PH.PONDV !== undefined) { ph[L.PH.PONDV + i] = retained.pondVol ? retained.pondVol[i] : 0; ph[L.PH.PONDL + i] = retained.pondLid ? retained.pondLid[i] : 0; }
      ph[L.PH.VEG + i] = retained.vegetation ? retained.vegetation[i] : 0;
      ph[L.PH.SNOWALB + i] = retained.snowAlbedo ? retained.snowAlbedo[i] : phys.freshSnowAlbedo;
      ph[L.PH.CANOPY + i] = retained.canopy ? retained.canopy[i] : ph[L.PH.VEG + i];
      ph[L.PH.SEASONL + i] = retained.seasonLength ? retained.seasonLength[i] : 0;
      ph[L.PH.SEASONW + i] = retained.seasonWarmth ? retained.seasonWarmth[i] : 0;
      ph[L.PH.RAINMEAN + i] = retained.rainMean ? retained.rainMean[i] : 0;
      ph[L.PH.DEMAND + i] = retained.demandMean ? retained.demandMean[i] : 0;
      ph[L.PH.SOILC + i] = retained.soilCarbon ? retained.soilCarbon[i] : 0;
      ph[L.PH.LITTERM + i] = retained.litterMean ? retained.litterMean[i] : 0;
      ph[L.PH.DECAYM + i] = retained.decayMean ? retained.decayMean[i] : 0;
      ph[L.PH.SNOWFREEV + i] = retained.snowFreeCover ? retained.snowFreeCover[i] : 0;
      ph[L.PH.ICELOSS + i] = retained.iceLoss ? retained.iceLoss[i] : 0;
      ph[L.PH.SURF + i] = retained.surface ? retained.surface[i] : 0;
      ph[L.PH.MLMSUB + i] = retained.mlmSubsidence ? retained.mlmSubsidence[i] : 0;
      ph[L.PH.MLMH + i] = retained.mlmHeight ? retained.mlmHeight[i] : 0;
      ph[L.PH.MLMGATE + i] = retained.mlmGate ? retained.mlmGate[i] : UNDECIDED;
      ph[L.PH.CONVMEAN + i] = retained.convectiveRain ? retained.convectiveRain[i] : 0;
      ph[L.PH.CONDMEAN + i] = retained.largeScaleRain ? retained.largeScaleRain[i] : 0;
      ph[L.PH.ASRMEAN + i] = retained.meanAbsorbedSolar ? retained.meanAbsorbedSolar[i] : 0;
      ph[L.PH.OLRMEAN + i] = retained.meanOutgoingLongwave ? retained.meanOutgoingLongwave[i] : 0;
      ph[L.PH.ALBMEAN + i] = retained.meanPlanetaryAlbedo ? retained.meanPlanetaryAlbedo[i] : 0;
      ph[L.PH.SWCREMEAN + i] = retained.meanShortwaveCloudEffect ? retained.meanShortwaveCloudEffect[i] : 0;
      ph[L.PH.LWCREMEAN + i] = retained.meanLongwaveCloudEffect ? retained.meanLongwaveCloudEffect[i] : 0;
      ph[L.PH.DEPTH + i] = retained.boundaryDepth ? retained.boundaryDepth[i] : 0;
      ph[L.PH.MIXTOP + i] = retained.mixingTop ? retained.mixingTop[i] : 0;
      ph[L.PH.REGIME + i] = retained.regime ? retained.regime[i] : 0;
      ph[L.PH.BUOY + i] = retained.buoyancyFlux ? retained.buoyancyFlux[i] : 0;
      ph[L.PH.EVAP + i] = retained.evaporation ? retained.evaporation[i] : 0;
      if (retained.orography) { ph[L.PH.OSTD + i] = retained.orography.deviation[i]; ph[L.PH.OANI + i] = retained.orography.anisotropy[i]; ph[L.PH.OORI + i] = retained.orography.orientation[i]; ph[L.PH.OSLP + i] = retained.orography.slope[i]; ph[L.PH.OFLT + i] = phys.formDrag && retained.orography.filtered && retained.land && retained.land[i] > 0 ? retained.orography.filtered[i] : 0; }
    }
    if (retained.cumulusCover) ph.set(retained.cumulusCover, L.PH.CUCOVER);
    if (retained.cumulusWater) ph.set(retained.cumulusWater, L.PH.CUWATER);
    if (retained.subcloudVirtual) ph.set(retained.subcloudVirtual, L.PH.SUBTV);
    if (retained.cloudIceShare && L.PH.CICE !== undefined) ph.set(retained.cloudIceShare, L.PH.CICE);
    if (L.PH.WARM !== undefined && retained.warmLayer) ph.set(retained.warmLayer, L.PH.WARM);
    if (L.PH.COOL !== undefined && retained.coolSkin) ph.set(retained.coolSkin, L.PH.COOL);
    if (L.PH.LAKE !== undefined && retained.lake) ph.set(retained.lake, L.PH.LAKE);
    if (L.PH.DUST !== undefined && retained.prognosticDust) ph.set(retained.prognosticDust, L.PH.DUST);
    if (L.PH.SALT !== undefined && retained.prognosticSalt) ph.set(retained.prognosticSalt, L.PH.SALT);
    if (L.PH.BIO !== undefined && retained.prognosticBio) ph.set(retained.prognosticBio, L.PH.BIO);
    if (L.PH.SMOKE !== undefined && retained.prognosticSmoke) ph.set(retained.prognosticSmoke, L.PH.SMOKE);
    if (L.PH.DMS !== undefined && retained.prognosticDms) ph.set(retained.prognosticDms, L.PH.DMS);
    if (L.PH.DMSTAU !== undefined && retained.dmsDepth) ph.set(retained.dmsDepth, L.PH.DMSTAU);
    if (L.PH.CHL !== undefined && retained.chlorophyll) ph.set(retained.chlorophyll, L.PH.CHL);
    if (L.PH.AER !== undefined && prognosticAerosolOn && retained.aerosolFields) ph.set(retained.aerosolFields, L.PH.AER);
    if (retained.soilDeep) retained.soilDeep.forEach((values, k) => ph.set(values, L.PH[`SOILT${k + 2}`]));
    if (L.PH.COVERT !== undefined && retained.treeCover && retained.greenMax) { ph.set(retained.treeCover, L.PH.COVERT); ph.set(retained.greenMax, L.PH.COVERG); }
    if (L.PH.DEEP !== undefined && retained.deepWater) ph.set(retained.deepWater, L.PH.DEEP);
    if (L.PH.CANOPYW !== undefined && retained.canopyWater) ph.set(retained.canopyWater, L.PH.CANOPYW);
    if (L.PH.UO !== undefined && retained.seaFlow) ph.set(retained.seaFlow, L.PH.UO);
    if (L.PH.CATA !== undefined) {
      if (retained.catArea) ph.set(retained.catArea, L.PH.CATA);
      if (retained.catVol) ph.set(retained.catVol, L.PH.CATV);
      if (retained.catSnow) ph.set(retained.catSnow, L.PH.CATS);
      if (retained.catSkin) ph.set(retained.catSkin, L.PH.CATT);
      else ph.fill(271.35, L.PH.CATT, L.PH.CATT + phys.categories * C);
    }
    if (L.PH.GOALFILL !== undefined) {
      if (retained.wetnessMonthly) retained.wetnessMonthly.forEach((month, m) => ph.set(Float32Array.from(month, (v) => (v >= 0 ? v : -1)), L.PH.GOALFILL + m * C));
      else ph.fill(-1, L.PH.GOALFILL, L.PH.GOALFILL + 12 * C);
      for (const [name, part] of GOAL_SLOTS) if (retained[name]) ph.set(retained[name], L.PH[part]);
    }
    submitNow((encoder) => encoder.clearBuffer(buffers.PH, 0, 4 * L.PH.total));
    const words = new Uint32Array(ph.buffer), block = WRITE_PIECE / 4;
    for (let start = 0; start < words.length; start += block) {
      const end = Math.min(words.length, start + block);
      let n = start;
      while (n < end && words[n] === 0) n++;
      if (n < end) device.queue.writeBuffer(buffers.PH, 4 * start, ph, start, end - start);
    }
    dragCall = -1;
    aerosolSent = false;
  }
  function uploadLand({ soil, snow, vegetation, surface = null, snowAlbedo = null, canopy = null, seasonLength = null, seasonWarmth = null, rainMean = null, demandMean = null, soilCarbon = null, litterMean = null, decayMean = null, snowFreeCover = null, iceLoss = null, soilDeep = null, deepWater = null, canopyWater = null, goalAdded = null, goalRemoved = null, goalCover = null, goalTrees = null }) {
    retained.soilDeep = soilDeep; retained.deepWater = deepWater; retained.canopyWater = canopyWater;
    Object.assign(retained, { goalAdded, goalRemoved, goalCover, goalTrees });
    retained.soil = soil; retained.snow = snow; retained.vegetation = vegetation; retained.surface = surface; retained.snowAlbedo = snowAlbedo; retained.canopy = canopy; retained.seasonLength = seasonLength; retained.seasonWarmth = seasonWarmth; retained.rainMean = rainMean; retained.demandMean = demandMean; retained.soilCarbon = soilCarbon; retained.litterMean = litterMean; retained.decayMean = decayMean; retained.snowFreeCover = snowFreeCover; retained.iceLoss = iceLoss;
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.LITTERM, litterMean ? Float32Array.from(litterMean) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.DECAYM, decayMean ? Float32Array.from(decayMean) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.SNOWFREEV, snowFreeCover ? Float32Array.from(snowFreeCover) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.SOILC, soilCarbon ? Float32Array.from(soilCarbon) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.RAINMEAN, rainMean ? Float32Array.from(rainMean) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.DEMAND, demandMean ? Float32Array.from(demandMean) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.SEASONL, seasonLength ? Float32Array.from(seasonLength) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.SEASONW, seasonWarmth ? Float32Array.from(seasonWarmth) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.SNOWALB, snowAlbedo ? Float32Array.from(snowAlbedo) : new Float32Array(C).fill(phys.freshSnowAlbedo));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.CANOPY, Float32Array.from(canopy ?? vegetation));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.SOIL, Float32Array.from(soil));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.SNOW, Float32Array.from(snow));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.VEG, Float32Array.from(vegetation));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.SURF, surface ? Float32Array.from(surface) : new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.RUNOFF, new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.DISCHARGE, new Float32Array(C));
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.ICELOSS, iceLoss ? Float32Array.from(iceLoss) : new Float32Array(C));
    if (soilDeep) soilDeep.forEach((values, k) => device.queue.writeBuffer(buffers.PH, 4 * L.PH[`SOILT${k + 2}`], Float32Array.from(values)));
    if (L.PH.DEEP !== undefined) device.queue.writeBuffer(buffers.PH, 4 * L.PH.DEEP, deepWater ? Float32Array.from(deepWater) : new Float32Array(C));
    if (L.PH.CANOPYW !== undefined) device.queue.writeBuffer(buffers.PH, 4 * L.PH.CANOPYW, canopyWater ? Float32Array.from(canopyWater) : new Float32Array(C));
    if (L.PH.GOALADD !== undefined) for (const [name, part] of GOAL_SLOTS) device.queue.writeBuffer(buffers.PH, 4 * L.PH[part], retained[name] ? Float32Array.from(retained[name]) : new Float32Array(C));
  }
  function uploadIce(concentration, brine = null, extra = null) {
    retained.concentration = concentration;
    device.queue.writeBuffer(buffers.PH, 4 * L.PH.CONC, Float32Array.from(concentration));
    if (L.PH.BRINE !== undefined && brine) { retained.brine = brine; device.queue.writeBuffer(buffers.PH, 4 * L.PH.BRINE, Float32Array.from(brine)); }
    if (L.PH.PONDV !== undefined && extra?.pondVol) { retained.pondVol = extra.pondVol; device.queue.writeBuffer(buffers.PH, 4 * L.PH.PONDV, Float32Array.from(extra.pondVol)); }
    if (L.PH.PONDL !== undefined && extra?.pondLid) { retained.pondLid = extra.pondLid; device.queue.writeBuffer(buffers.PH, 4 * L.PH.PONDL, Float32Array.from(extra.pondLid)); }
    if (L.PH.CATA !== undefined && extra?.catArea) {
      retained.catArea = extra.catArea; retained.catVol = extra.catVol; retained.catSnow = extra.catSnow; retained.catSkin = extra.catSkin;
      device.queue.writeBuffer(buffers.PH, 4 * L.PH.CATA, Float32Array.from(extra.catArea));
      device.queue.writeBuffer(buffers.PH, 4 * L.PH.CATV, Float32Array.from(extra.catVol));
      device.queue.writeBuffer(buffers.PH, 4 * L.PH.CATS, Float32Array.from(extra.catSnow));
      device.queue.writeBuffer(buffers.PH, 4 * L.PH.CATT, Float32Array.from(extra.catSkin));
    }
  }
  function downloadPhysics() {
    return readRanges(device, buffers.PH, [{ offset: 0, length: L.PH.total }]).then(([ph]) => Object.fromEntries(Object.entries(L.PH).filter(([k]) => k !== 'total').map(([k, off]) => [k, ph.subarray(off)])));
  }

  async function tendency(IN = buffers.S, OUT = buffers.K1) {
    const encoder = device.createCommandEncoder();
    const pass = encoder.beginComputePass();
    tendencyPasses(pass, IN, OUT, true);
    pass.end();
    device.queue.submit([encoder.finish()]);
    await device.queue.onSubmittedWorkDone();
  }

  /*
   * A queue write and a submission run in the order they are called, so
   * a load submits each clear or copy before the writes it must not
   * wipe, and never inside a batch, whose encoder is submitted later.
   */
  function submitNow(record) {
    if (batch) throw new Error('a load cannot be recorded inside a batch');
    const encoder = device.createCommandEncoder();
    record(encoder);
    device.queue.submit([encoder.finish()]);
  }
  const names = ['PI', 'TH', 'U', 'TS', 'Q', 'QC', 'ICE'];
  function upload(state) {
    if (batch) throw new Error('a load cannot be recorded inside a batch');
    const packed = new Float32Array(L.S.total);
    state.forEach((array, a) => packed.set(array, L.S[names[a]]));
    writeInPieces(device, buffers.S, 0, packed);
    submitNow((encoder) => {
      encoder.copyBufferToBuffer(buffers.S, 0, buffers.T, 0, 4 * L.S.total);
      for (const b of [buffers.K1, buffers.K2, buffers.K3, buffers.K4]) encoder.clearBuffer(b, 0, 4 * L.S.total);
      if (macOn) { encoder.clearBuffer(buffers.K1, 0, buffers.K1.size); if (climatologyMac) encoder.clearBuffer(buffers.AERSTAGE, 0, buffers.AERSTAGE.size); }
      encoder.clearBuffer(buffers.D, 0, 4 * L.D.total);
    });
  }
  function uploadSurfaceTemperature(surfaceT) {
    const values = Float32Array.from(surfaceT);
    device.queue.writeBuffer(buffers.S, 4 * L.S.TS, values);
    device.queue.writeBuffer(buffers.T, 4 * L.S.TS, values);
  }
  function download(buffer = buffers.S) {
    const lengths = [C, L.KC, L.KE, C, L.KC, L.KC, C];
    return readRanges(device, buffer, [{ offset: 0, length: L.S.total }]).then(([packed]) => names.map((name, a) => Float64Array.from(packed.subarray(L.S[name], L.S[name] + lengths[a]))));
  }
  async function downloadDiagnostics() {
    const d = await readBuffer(device, buffers.D, 4 * L.D.total);
    const out = Object.fromEntries(Object.entries(L.D).filter(([k]) => k !== 'total').map(([k, off]) => [k, d.subarray(off)]));
    for (let k = 0; k < K; k++) for (let i = 0; i < C; i++) out.GEO[k * C + i] += gabs[k];
    return out;
  }

  /*
   * Queues the frame kernels and the read-backs of exactly the named
   * fields, plus the diagnostics' partial sums and each cell's runoff
   * since the last diagnostics when asked; the promise resolves to
   * { fields, sums, runoff } once the copies land.
   */
  const FIELDS = {
    temperature: ['FR', 'T', 1], height: ['FR', 'Z', 1], humidity: ['FR', 'RH', 1], speed: ['FR', 'SPD', 1], wind: ['FR', 'WIND', 3],
    dewPoint: ['FR', 'DP', 1], wetBulb: ['FR', 'WB', 1], misery: ['FR', 'MI', 1], vertical: ['FR', 'WM', 1],
    water: ['FR', 'TPW', 1], cloud: ['FR', 'TCW', 1], cloudLow: ['FR', 'CLOW', 1], cloudMid: ['FR', 'CMID', 1], cloudHigh: ['FR', 'CHIGH', 1], cloudCumulus: ['FR', 'CCU', 1], cloudDeck: ['FR', 'CDECK', 1], cloudTop: ['FR', 'CTOP', 1], cloudBase: ['FR', 'CBASE', 1],
    mslp: ['FR', 'MSLP', 1], rain: ['FR', 'RAIN', 1], radar: ['FR', 'RADAR', 1], precipType: ['FR', 'PTYPE', 1], ps: ['S', 'PI', 1], ice: ['S', 'ICE', 1],
    albedo: ['PH', 'ADIF', 1], shortwave: ['PH', 'SWDN', 1], longwave: ['PH', 'OLR', 1], soil: ['PH', 'SOIL', 1], snow: ['PH', 'SNOW', 1], vegetation: ['PH', 'VEG', 1],
    concentration: ['PH', 'CONC', 1], surfaceT: ['S', 'TS', 1], precipitation: ['PH', 'STEPRAIN', 1], latentHeat: ['PH', 'EVAP', 1], sensibleHeat: ['PH', 'SH', 1], t2m: ['PH', 'T2M', 1],
    dust: ['PH', 'AER', 1], seaSalt: ['PH', 'AER', 1], smoke: ['PH', 'AER', 1], dms: ['PH', 'AER', 1], aerosol: ['PH', 'AER', 1], inp: ['PH', 'AER', 1], ccn: ['PH', 'AER', 1], dropletRadius: ['PH', 'AER', 1],
    meltPond: ['PH', 'PONDV', 1], canopyWater: ['PH', 'CANOPYW', 1],
    ...(phys.surfaceExchange === 'roughness' && phys.implicitDrag ? { zonalStress: ['FR', 'TAU', 3], meridionalStress: ['FR', 'TAU', 3] } : {}),
  };
  const STRESS = ['zonalStress', 'meridionalStress'], AEROSOL_OUT = ['dust', 'seaSalt', 'smoke', 'dms', 'aerosol', 'inp', 'ccn', 'dropletRadius'], CUSTOM_OUT = ['meltPond', 'canopyWater'], MEMORIES = ['rain', 'radar', 'vertical'];
  const scaleOf = { precipitation: () => (lastStep > 0 ? 86400 / lastStep : 0), latentHeat: () => LATENT_HEAT };
  function rangesOf(wanted) {
    const ranges = [];
    for (const name of wanted) { if (STRESS.includes(name) || AEROSOL_OUT.includes(name) || CUSTOM_OUT.includes(name)) continue; const [buffer, part, n] = FIELDS[name]; ranges.push({ source: buffer, name, offset: L[buffer][part], length: n * C }); }
    if (STRESS.some((name) => wanted.includes(name))) ranges.push({ source: 'FR', name: 'stress', offset: L.FR.TAU, length: 3 * C });
    if (macOn && AEROSOL_OUT.some((name) => wanted.includes(name))) {
      ranges.push(
        { source: 'PH', name: 'aerFine', offset: L.PH.AER + AEROSOL_FIELD.fineDepth * C, length: C },
        { source: 'PH', name: 'aerCoarse', offset: L.PH.AER + AEROSOL_FIELD.coarseDepth * C, length: C },
        { source: 'PH', name: 'aerCoarseAbs', offset: L.PH.AER + AEROSOL_FIELD.coarseAbsorption * C, length: C },
        { source: 'PH', name: 'aerFineAbs', offset: L.PH.AER + AEROSOL_FIELD.fineAbsorption * C, length: C },
      );
      if (L.PH.DMSTAU !== undefined) ranges.push({ source: 'PH', name: 'aerDms', offset: L.PH.DMSTAU, length: C });
      if (wanted.includes('dropletRadius')) ranges.push({ source: 'PH', name: 'aerLand', offset: L.PH.LAND, length: C });
    }
    if (wanted.includes('meltPond') && L.PH.PONDV !== undefined) {
      ranges.push(
        { source: 'PH', name: 'pondV', offset: L.PH.PONDV, length: C },
        { source: 'PH', name: 'pondL', offset: L.PH.PONDL, length: C },
        { source: 'S', name: 'pondIce', offset: L.S.ICE, length: C },
        { source: 'PH', name: 'pondLand', offset: L.PH.LAND, length: C },
      );
    }
    if (wanted.includes('canopyWater') && L.PH.CANOPYW !== undefined) ranges.push({ source: 'PH', name: 'canopyOut', offset: L.PH.CANOPYW, length: C });
    if (wanted.includes('soil')) for (const [name, part] of [['surface', 'SURF'], ['deepWater', 'DEEP'], ['canopyWater', 'CANOPYW']]) if (L.PH[part] !== undefined) ranges.push({ source: 'PH', name, offset: L.PH[part], length: C });
    return ranges;
  }
  function fieldsOf(named, wanted, out) {
    const stores = [], aer = {}, pond = {};
    let stress = null, canopyOut = null;
    for (const [name, view] of named) {
      if (name === 'surface' || name === 'deepWater' || name === 'canopyWater') stores.push(view);
      else if (name === 'canopyOut') canopyOut = view;
      else if (name === 'pondV') pond.v = view;
      else if (name === 'pondL') pond.l = view;
      else if (name === 'pondIce') pond.ice = view;
      else if (name === 'pondLand') pond.land = view;
      else if (name === 'stress') stress = view;
      else if (name === 'aerFine') aer.fine = view;
      else if (name === 'aerCoarse') aer.coarse = view;
      else if (name === 'aerCoarseAbs') aer.coarseAbs = view;
      else if (name === 'aerFineAbs') aer.fineAbs = view;
      else if (name === 'aerDms') aer.dms = view;
      else if (name === 'aerLand') aer.land = view;
      else if (scaleOf[name]) { const scale = scaleOf[name](); out[name] = Float32Array.from(view, (v) => v * scale); }
      else out[name] = view;
    }
    for (const store of stores) for (let i = 0; i < C; i++) out.soil[i] += store[i];
    if (wanted.includes('meltPond')) {
      const pOut = new Float32Array(C);
      if (pond.v && pond.ice) {
        const mp = phys.pondV2 ? MELT_PONDS_V2 : MELT_PONDS;
        for (let i = 0; i < C; i++) {
          if ((pond.land && pond.land[i] > 0.5) || !(pond.ice[i] > 0)) continue;
          const ap = Math.min(mp.maxFraction, Math.sqrt(Math.max(0, pond.v[i]) / mp.aspect));
          const lid = pond.l ? Math.max(0, pond.l[i]) : 0;
          pOut[i] = ap * Math.max(0, 1 - lid / mp.lidFull);
        }
      }
      out.meltPond = pOut;
    }
    if (wanted.includes('canopyWater')) out.canopyWater = canopyOut ? Float32Array.from(canopyOut) : new Float32Array(C);
    if (AEROSOL_OUT.some((name) => wanted.includes(name))) {
      const parts = aer.fine && aer.coarse && aer.coarseAbs ? aerosolComponents(aer.fine, aer.coarse, aer.coarseAbs, C, aer.fineAbs, { phaseScale: prognosticAerosolOn ? PROGNOSTIC_PHASE_SCALE : AEROSOL_PHASE_SCALE, land: aer.land ?? null, seaBase: phys.seaDropletRadius, dms: aer.dms ?? null, dmsTwomey: !!phys.dmsTwomey }) : null;
      for (const name of AEROSOL_OUT) if (wanted.includes(name)) out[name] = parts ? parts[name] : (name === 'dropletRadius' ? new Float32Array(C).fill(NaN) : new Float32Array(C));
    }
    if (stress) {
      const { latCell, lonCell } = mesh;
      if (wanted.includes('zonalStress')) out.zonalStress = Float32Array.from({ length: C }, (_, i) => -Math.sin(lonCell[i]) * stress[3 * i] + Math.cos(lonCell[i]) * stress[3 * i + 1]);
      if (wanted.includes('meridionalStress')) out.meridionalStress = Float32Array.from({ length: C }, (_, i) => { const s = Math.sin(latCell[i]); return -s * Math.cos(lonCell[i]) * stress[3 * i] - s * Math.sin(lonCell[i]) * stress[3 * i + 1] + Math.cos(latCell[i]) * stress[3 * i + 2]; });
    }
    return out;
  }
  const frameParams = new Float32Array(8);
  function frame({ pressure = 0, keep = 1, keepVertical = 0, fields = [], diagnostics = false, rainScale = 0, meanScale = 0, time = 0 } = {}) {
    const wanted = fields.filter((name) => name in FIELDS), vertical = wanted.includes('vertical');
    if (aerosol && (!aerosolSent || AEROSOL_OUT.some((name) => wanted.includes(name)))) refreshAerosol(time);
    const heights = wanted.includes('cloudTop') || wanted.includes('cloudBase');
    frameParams.set([pressure, keep, diagnostics ? 1 : 0, vertical ? 1 : 0, keepVertical, rainScale, meanScale, heights ? 1 : 0]);
    device.queue.writeBuffer(buffers.FP, 0, frameParams);
    const g = group(buffers.S, buffers.FR, buffers.D, buffers.FP);
    const encoder = device.createCommandEncoder(), pass = encoder.beginComputePass();
    if (wanted.some((name) => FIELDS[name][0] === 'FR' && name !== 'rain' && name !== 'radar')) dispatch(pass, 'frameFields', g, C);
    if (vertical) dispatch(pass, 'frameVertical', g, C);
    if (diagnostics) dispatch(pass, 'frameReduce', g, C);
    dispatch(pass, 'frameRain', g, C);
    pass.end();
    device.queue.submit([encoder.finish()]);
    const reads = {};
    for (const range of rangesOf(wanted)) (reads[range.source] ??= []).push(range);
    if (diagnostics) (reads.FR ??= []).push({ name: 'sums', offset: L.FR.PART, length: REDUCED.length * groupsOf(C) }, { name: 'runoff', offset: L.FR.RDONE, length: C });
    return Promise.all(Object.entries(reads).map(([buffer, ranges]) => readRanges(device, buffers[buffer], ranges).then((views) => views.map((view, n) => [ranges[n].name, view])))).then((lists) => {
      const out = { fields: {}, sums: null, runoff: null }, named = [];
      for (const [name, view] of lists.flat()) {
        if (name === 'sums') out.sums = finishReduction(REDUCED, view, C);
        else if (name === 'runoff') out.runoff = view;
        else named.push([name, view]);
      }
      fieldsOf(named, wanted, out.fields);
      return out;
    });
  }
  /*
   * The named fields as `frame` reads them, without what a frame folds
   * and clears: frameFields alone runs, and its results and the other
   * fields are copied in one submission, so the rain, runoff and
   * radiation sums, the means made of them and the memories stay as they
   * were. The rain and vertical memories, which only frames advance, are
   * not read.
   */
  function sample({ pressure = 0, fields = [], time = 0 } = {}) {
    const wanted = fields.filter((name) => name in FIELDS && !MEMORIES.includes(name));
    if (aerosol && (!aerosolSent || AEROSOL_OUT.some((name) => wanted.includes(name)))) refreshAerosol(time);
    const encoder = device.createCommandEncoder();
    if (wanted.some((name) => FIELDS[name][0] === 'FR')) {
      frameParams.set([pressure, 1, 0, 0, 0, 0, 0, wanted.includes('cloudTop') || wanted.includes('cloudBase') ? 1 : 0]);
      device.queue.writeBuffer(buffers.FP, 0, frameParams);
      const pass = encoder.beginComputePass();
      dispatch(pass, 'frameFields', group(buffers.S, buffers.FR, buffers.D, buffers.FP), C);
      pass.end();
    }
    const ranges = rangesOf(wanted);
    return readAcross(device, encoder, ranges.map((r) => ({ ...r, buffer: buffers[r.source] }))).then((views) => fieldsOf(views.map((view, n) => [ranges[n].name, view]), wanted, {}));
  }
  function clearFrame() { submitNow((encoder) => encoder.clearBuffer(buffers.FR, 0, 4 * L.FR.total)); }
  function uploadLake(values) { retained.lake = values; device.queue.writeBuffer(buffers.PH, 4 * L.PH.LAKE, values); }
  function setWindSpeed(windSpeed) { device.queue.writeBuffer(buffers.D, 4 * L.D.WIND, Float32Array.from(windSpeed)); }

  return { device, mesh, meshSpacing, preludeConstants, fieldConstants: sharedConstants, layout: L, buffers, kernels, kernelBodies, step, closure: closurePasses, stepModel, hooks, batched, encode, compute, writeParams, clearBuffer, get stepCount() { return stepCount; }, tendency, uploadLake, upload, uploadSurfaceTemperature, download, downloadDiagnostics, frame, sample, frameFields: Object.keys(FIELDS), clearFrame, uploadPhysics, uploadLand, uploadIce, downloadPhysics, setWindSpeed, K, C, E, V, kTop, dSigma, sigmaMid, physics: phys, aerosol, refreshAerosol };
}
