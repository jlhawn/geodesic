import { cellVector } from '../dynamics/operators.module.js';
import { VIRTUAL_FACTOR } from '../dynamics/sigmaCore.module.js';
import { saturationHumidity, DECK_OPEN, DECK_CLOSED, LATENT_HEAT, R_VAPOR } from './moist.module.js';
import { SEA_DRAG } from './surface.module.js';
import { formDragCoefficient, formDragScale, FORM_DRAG_DEFAULTS } from './formDrag.module.js';

/*
 * A diffusive planetary boundary layer in the manner of Troen and Mahrt
 * (1986), as used by the simple moist GCMs that this model follows.
 * `diagnose` finds, per cell, the boundary-layer top as the height where
 * the bulk Richardson number of the lowest layer's virtual potential
 * temperature and wind, with the convective floor 100 u*², first exceeds
 * richardsonCritical, and lays the K-profile κ u* z (1 − z/h)² over the
 * layer interfaces below it (u* from the bulk drag on the lowest layer's
 * wind, with the gustiness floor). Where the surface is warmer than the
 * lowest layer the profile's velocity scale is the unstable one of
 * Holtslag and Boville (1993), u* (1 − 15 ζ)^¼ with ζ = 0.1 h / L from
 * the bulk surface buoyancy flux (virtual, with the saturation humidity
 * of a sea surface times 1 − (1 − `seaHumidity`) o, o its `openSea` share
 * or 1 without it; dry over `land`) and floored at −2, so a convective
 * marine boundary layer mixes momentum down to the surface; stable
 * columns keep the neutral profile. The interface coefficients ρK/Δz are
 * kept in a shared array so the cell units of the adjust phase can mix
 * the dry static energy c_p T + Φ (Φ held at the column's last
 * diagnosis), q and qc down each column and the edge units can mix the
 * normal velocity down each edge, both by implicit Euler on the same
 * tridiagonal system, which conserves each column's mass-weighted
 * totals, and with Φ held its enthalpy, exactly. Nothing mixes above
 * the boundary-layer top; the search stops at searchTop in σ. The
 * surface fluxes and drag remain explicit
 * sources on the lowest layer, which the diffusion then spreads upward,
 * save that with implicitDrag the edge solve takes the surface drag
 * ρ C_D max(|v|, gustiness) (`surfaceDrag`, per cell, averaged onto the
 * edge; with `surfaceWind`, per cell, max(surfaceWind, gustiness) in
 * place of max(|v|, gustiness) here, in u* and in the buoyancy flux)
 * as the lower boundary of its implicit system, keeps the stress
 * it applies to each edge's lowest layer in `surfaceStress` and counts
 * the kinetic energy it removes into the lowest layer's dissipation. The
 * surface buoyancy flux takes heatCoefficients (C_H) where given, and is
 * `surfaceBuoyancy` per cell where given: the radiation's, from the
 * sensible and latent fluxes it applied. With `formDrag` ({ sigma, the
 * per-cell σ_flt, and formDrag.module.js's constants }) every layer the
 * solve spans also takes the turbulent orographic form drag C_tofd(z) |U|
 * on its diagonal (`formRate`, per cell, s⁻¹, |U| the cell's wind in that
 * layer and z its midpoint's height above the ground at the diagnosis),
 * averaged onto the edge; the momentum it removes is a stress on the
 * ground per edge (`formStress`, N/m², along the edge's normal) and its
 * kinetic energy goes to each layer's dissipation.
 *
 * A stratocumulus deck mixes its layer from cloud top, which the bulk
 * Richardson number of the surface-driven search does not see. With
 * `deckTop`, per cell the inversion height of the mixed-layer deck in the
 * height coordinate of `depth` where the deck ran this step and 0 where
 * it did not (radiation.module.js's mlmTop), the K-profile of such a
 * cell is laid over max(depth, deckTop) instead of depth — the same
 * profile, shape and velocity scale, for the deeper layer — so the
 * deck's layer is mixed through to its inversion. `depth` itself stays
 * the Richardson depth: the deck starts from it and relaxes toward it.
 *
 * With `deckLayer`, per cell the layer that holds the deck's sub-grid
 * inversion (radiation.module.js's mlmLayer, 0 where it has none),
 * `deckShare` the share of that layer's mass above the inversion and
 * `deckEntrainment` the deck's entrainment rate w_e, a cell whose
 * Richardson depth stays under the inversion is mixed by the profile only
 * below that layer, and the only exchange across the inversion is the
 * deck's entrainment, ρ w_e / share at the layer's lower interface, which
 * carries ρ w_e times the jump (Grenier and Bretherton 2001; Lock 2001).
 *
 * The K-profile vanishes at h, so its top entrains nothing; an explicit
 * entrainment flux closes it (`entrainment`). Where the surface buoyancy
 * flux B0 (the one above, positive upward) is positive,
 *   w_e = o (1 − s) min(cap, (A B0 + A_s r u*³ / h) / max(Δb, bMin)),
 * Δb = g Δθv / θv between the first layer whose base lies above h and
 * the mass mean of the layers below it: the buoyancy and friction-velocity
 * sources of Tennekes's (1973) inversion model with Driedonks's (1982)
 * constants A 0.2 and A_s 5, bMin 0.015 m/s² (a jump of about 0.5 K) and
 * the cap 0.05 m/s. r = min(1, B0 / `shearOnset`)
 * (5·10⁻⁵ m²/s³, about 2 W/m² of virtual heat flux) brings the shear
 * term in continuously as the surface turns unstable. The stratocumulus
 * regime belongs to the mixed-layer deck: o is the deck's opening, 1 at a
 * gate `deckGate` (radiation.mlmGate) of one half or less and 0 at
 * DECK_CLOSED, as convection takes it, and s the radiation's stratiform
 * share `stratiform` (radiation.stratiform), 0 below an estimated
 * inversion strength of 8 K and 1 above 12 K. It enters as the
 * coefficient ρ w_e of that layer's lower interface, or with
 * `entrainment.subsidence` as max(0, ρ w_e − F) + t F, F = max(0, π σ̇)/g
 * the mass flux the resolved flow sinks through the interface and t the
 * core's interface weight toward the layer below: the flux-form transport
 * carries a near-centered interface value, so t F lets the sinking air
 * cross the inversion at its own value and the exchange supplies only
 * the entrainment beyond the subsidence (it is off: at N = 128 over the
 * observed sea surface it warms the mixed layer, lifts the deck and
 * strengthens the trades, docs/equatorial-wind-bias.md). The exchange
 * of θ, q, qc and momentum across h goes through the same conservative
 * implicit solve; `entrainment` keeps each cell's w_e (m/s). The depth
 * stays diagnostic. All of the above is `turbulence` 'dry'.
 *
 * `turbulence` 'moist' (the default) is a moist closure after Lock et al.
 * (2000), simplified for a coarse column. It mixes the liquid-water
 * static energy s_l = c_p T − L q_c + Φ and the total water q_t = q + q_c
 * (and momentum) with the eddy diffusivity; each layer the solve touches
 * leaves it with c_p T + Φ = s_l, q = q_t and no cloud water, and
 * the saturation adjustment that follows returns the cloud, so a
 * well-mixed layer forms its stratus at its top. Untouched layers keep
 * their values exactly. Two profiles add:
 *  - the surface-driven K-profile above, over h_s: the Richardson depth,
 *    or where B0 > 0 the top of a surface parcel (the lowest layer's θ_l
 *    with Holtslag and Boville's excess cloudTop.excess (8.5) B0 θ_v/(g w_m),
 *    w_m³ = u*³ + 0.6 B0 h, and its q_t) rising with its condensate in
 *    equilibrium until its θ_v falls short of the layer's by more than
 *    cloudTop.tolerance (0.5 K, for a layer that straddles the
 *    inversion), where it has
 *    condensed and stops no more than cloudTop.cumulusDepth (400 m) above
 *    the base of the layer where it first saturated and below
 *    cloudTop.maximumHeight, and lies above the Richardson depth: a
 *    stratocumulus-capped layer, whose turbulence reaches its inversion
 *    (Lock et al.'s parcel test); a parcel that rises further is cumulus,
 *    left to the plume, and its column keeps the Richardson depth. With
 *    cloudTop.cumulusCapped (the default) such a column never couples a cloud-top
 *    layer lying wholly above that depth and above the parcel's cloud
 *    base to the surface: the descending parcel stops at the higher of
 *    the two and the cumulus layer between is the plume's alone (Lock
 *    et al.'s stratocumulus over cumulus);
 *  - a cloud-top-driven profile where the lowest run of cloudy layers
 *    (q_c above cloudTop.threshold 10⁻⁶) tops out below
 *    cloudTop.maximumHeight (3 km) and cools: ΔF, the longwave cooling
 *    summed over the run's layers (`longwave`, the radiation's per-layer
 *    longwave heating, W/m²), gives V³ = (g/θ_v) ΔF/(ρ c_p) z_ml and
 *    K = cloudTop.profile κ V z_ml x² (1 − x)^½, x = (z − z_b)/z_ml, over
 *    z_b < z < h_c (Lock et al.'s 0.85), h_c the cloud top's upper
 *    interface and z_ml = h_c − z_b. z_b is where a parcel of the cloud
 *    top's θ_l less cloudTop.perturbation (0.2 K) and q_t, descending
 *    with its condensate in equilibrium, stops being negatively buoyant
 *    in θ_v (the lower interface of the last layer it sinks through; 0
 *    when it reaches the lowest layer).
 * Regimes (`regime`, REGIME): stable (no cloud-top layer, B0 ≤ 0);
 * surface-driven (no cloud-top layer, B0 > 0); decoupled (a cloud-top
 * layer with z_b above h_s: the subcloud layer mixes from the surface
 * and the plume carries air into the cloud layer); coupled (z_b at the
 * surface or at or below h_s: the surface profile reaches h_c as well).
 * `depth` is h_c in the coupled regime and h_s otherwise; `mixingTop` is
 * the top of all mixing, h_c wherever there is a cloud-top layer.
 * Entrainment at the inversion follows the closure:
 *   w_e = min(cap, (A (w_s³ + V³) + A_s r u*³) / (h max(Δb, bMin)))
 * across the interface above the mixed layer, Δb = g Δθ_v/θ_v between
 * the layer above, or the one above that where its θ_v is higher (with
 * `entrainment.jumpLayers` 2, the default: the layer above is the
 * inversion's own grid layer and holds part of the jump, as Lock et
 * al. take it), and the mass mean of the mixed layers below, w_s³ =
 * B0 h for a surface-driven top (coupled or clear; 0 for a decoupled
 * cloud top, where h = z_ml), and A Nicholls and Turton's efficiency as
 * the mixed-layer deck takes it: a_1 [1 + a_2 χ* (1 − Δθ_vs/Δθ_v)] with
 * a_1 `efficiency` (0.2), a_2 `evaporativeEnhancement` (25), at most
 * `maximumEfficiency` (1), χ* and Δθ_vs from the cloudy top layer's
 * state and the jumps in θ_l and q_t, and a_1 alone where the top layer
 * holds no cloud, which is the dry scheme's form above. A decoupled
 * column also entrains across its surface-driven top at that form, and
 * every entraining interface takes `entrainment.subsidence` as the dry
 * scheme does. Nothing is
 * tapered by the deck unless `entrainment.taper`. The diagnosis keeps
 * per cell the cloud-top cooling ΔF (`cloudTopCooling`, W/m²), V
 * (`radiativeVelocity`), the decoupling height z_b (`decoupling`, in
 * the coordinate of `depth`; 0 where coupled or without a cloud top) and
 * the index of the cloud-top run's lowest layer (`cloudLayer`; −1 without
 * a cloud top), whose layers the moist physics condenses as it does above
 * the mixing top.
 *
 * With `countergradient` a > 0 (Holtslag and Boville's 7.2; 0, the
 * default, leaves it out) the surface-driven profile carries the nonlocal
 * term of Holtslag and Boville (1993, J. Climate 6, eqs. 3.8–3.10, A11,
 * A12 and appendix B) for heat and water: the flux of c is
 * −ρK (∂c/∂z − γ_c) with γ_c = a w* (w'c')_0 / (w_m² h), w*³ = B0 h and
 * w_m³ = u*³ + 0.6 w*³ (their outer-layer scale), where
 * B0 > 0, over the outer layer 0.1 h < z < h of the profile over h,
 * including where that spans a deck or a coupled cloud top (their surface
 * layer takes a = 0), and nowhere on the cloud-top profile, at the
 * entrainment interface or at and above a sealed deck's inversion. c is
 * the energy the scheme mixes (s_l, or c_p T + Φ) with (w'c')_0 = H/ρ, and
 * q_t (or q) with E/ρ: H and E the sensible heat flux and evaporation,
 * `surfaceHeat` and `surfaceEvaporation` (W/m² and kg m⁻² s⁻¹ per cell,
 * the radiation's, which go with `surfaceBuoyancy`) or the bulk formula's
 * own parts of B0, ρ the lowest layer's density. `nonlocal` keeps each
 * interface's ρK a w* / (w_m² h), K the surface profile's diffusivity for
 * heat and water, and `kinematicHeat` and `kinematicWater` each cell's
 * (w'c')_0. The column mix adds the fluxes ρKγ_c as an explicit flux
 * divergence before the implicit solve (their B2–B4), which leaves the
 * column's totals unchanged, and leaves out the water's in a column where
 * it would take a layer below zero (their appendix B).
 *
 * With `velocityScale` 'holtslagBoville' (the default; 'capped' is the
 * unstable scale above) the unstable profile's velocity scale is their
 * w_m = (u*³ + 0.6 w*³)^⅓ (A11, which is u* / φ_m(0.1 h/L) with the
 * φ_m = (1 − 15 z/L)^−⅓ of A8), with no floor on ζ, and heat and water
 * take the profile's K divided by their Prandtl number
 * Pr = φ_h/φ_m + a κ (z/h) w* / w_m at z = 0.1 h (A13, φ_h = (1 − 15 z/L)^−½
 * of A6, a = `prandtlCoefficient`, their 7.2 by default, whatever
 * `countergradient` is), on the profile's part of each coefficient alone:
 * `mixing` keeps the coefficients that mix momentum and `scalarMixing`
 * those that mix heat and water. Stable columns keep u* and Pr = 1; with
 * `stableProfile` 'holtslagBoville' their profile is divided by
 * φ = 1 + 5 z/L, or 5 + z/L above z/L = 1 as in CAM's, with
 * z/L = −κ z B0 / u*³. The profile's z and h are heights above the lowest
 * layer's midpoint, where the depth search starts; with `profileHeight`
 * 'ground' the profile, w_m, Pr and the countergradient's outer layer take
 * both from the ground, as Holtslag and Boville's are, by adding the
 * midpoint's height above the ground, and the profile still ends at the
 * same interface.
 *
 * With `diagnoseFirst` the diagnosis (depth, K, regime and the rest) sees
 * the lowest layer without the step's surface sensible heat and
 * evaporation, `depositedHeat` (W/m²) and `depositedWater` (kg m⁻² s⁻¹)
 * per cell, as the implicit solve takes them: the state before the
 * fluxes enter the column, given `diagnose` the step's dt. The state and
 * the column's diagnostics are left as deposited. With `surfaceExcess` b
 * > 0 a column with B0 > 0 searches again from the lowest layer's θ_v
 * plus Troen and Mahrt's (1986) excess b (w'θ_v')_0 / w_m, which
 * Holtslag and Boville (1993) and CAM's pblintd take with b = 8.5, w_m =
 * (u*³ + 0.6 B0 h)^⅓ at the first search's depth h.
 */
export const DIAGNOSE_FIRST = true;
export const ENTRAINMENT_DEFAULTS = { efficiency: 0.2, shear: 5, cap: 0.05, jumpFloor: 0.015, shearOnset: 5e-5, evaporativeEnhancement: 25, maximumEfficiency: 1, taper: false, jumpLayers: 2, subsidence: false };
export const CLOUD_TOP_DEFAULTS = { threshold: 1e-6, maximumHeight: 3000, perturbation: 0.2, profile: 0.85, excess: 8.5, tolerance: 0.5, cumulusDepth: 400, cumulusCapped: true };
export const REGIME = { STABLE: 0, SURFACE: 1, DECOUPLED: 2, COUPLED: 3 };
export const BORROWED_OPTIONS = { virtualDensity: 'surface', gustiness: 'surface', implicitDrag: 'surface', relativeWind: 'surface', seaHumidity: 'surface', formDrag: 'orography' };
export function refuseBorrowedOptions(options) {
  for (const key of Object.keys(options || {})) if (Object.hasOwn(BORROWED_OPTIONS, key)) throw new Error(`boundaryLayer.${key} is not a boundary-layer option: set ${BORROWED_OPTIONS[key]}.${key}, which both engines read`);
}

export function createBoundaryLayer(mesh, core, {
  dragCoefficient = SEA_DRAG, dragCoefficients = null, heatCoefficients = null, surfaceBuoyancy: givenBuoyancy = null, implicitDrag = false, gustiness = 3, surfaceWind = null, seaFlow = null, richardsonCritical = 0.5, vonKarman = 0.4, searchTop = 0.5, stability = true, land = null, openSea = null, seaHumidity = 1, deckTop = null, deckGate = null, deckLayer = null, deckShare = null, deckEntrainment = null, deckEntrain = false, stratiform = null, buffers = null,
  entrainment: entrainmentOptions = {}, turbulence = 'moist', cloudTop: cloudTopOptions = {}, longwave = null, latentHeat = LATENT_HEAT, formDrag = null,
  countergradient = 0, surfaceHeat = null, surfaceEvaporation = null, velocityScale = 'holtslagBoville',
  diagnoseFirst = DIAGNOSE_FIRST, depositedHeat = null, depositedWater = null, surfaceExcess = 0, profileHeight = 'ground', stableProfile = 'holtslagBoville', prandtlCoefficient = 7.2, momentumPrandtl = false, virtualDensity = false,
} = {}) {
  if (turbulence !== 'moist' && turbulence !== 'dry') throw new Error(`turbulence must be 'moist' or 'dry', not ${turbulence}`);
  if (typeof diagnoseFirst !== 'boolean') throw new Error(`boundaryLayer.diagnoseFirst is true or false, not ${JSON.stringify(diagnoseFirst)}`);
  if (!(surfaceExcess >= 0)) throw new Error(`surfaceExcess must be 0 or more, not ${surfaceExcess}`);
  if (diagnoseFirst && !depositedHeat) throw new Error('diagnoseFirst, the default, needs the depositedHeat (and with moisture the depositedWater) of the step\'s surface fluxes: a layer diagnosed without a step takes diagnoseFirst false');
  if (velocityScale !== 'capped' && velocityScale !== 'holtslagBoville') throw new Error(`velocityScale must be 'capped' or 'holtslagBoville', not ${velocityScale}`);
  const holtslag = velocityScale === 'holtslagBoville';
  if (profileHeight !== 'midpoint' && profileHeight !== 'ground') throw new Error(`profileHeight must be 'midpoint' or 'ground', not ${profileHeight}`);
  if (stableProfile !== 'flat' && stableProfile !== 'holtslagBoville') throw new Error(`stableProfile must be 'flat' or 'holtslagBoville', not ${stableProfile}`);
  if (!(prandtlCoefficient >= 0)) throw new Error(`prandtlCoefficient must be 0 or more, not ${prandtlCoefficient}`);
  if (typeof momentumPrandtl !== 'boolean') throw new Error(`boundaryLayer.momentumPrandtl is true or false, not ${JSON.stringify(momentumPrandtl)}`);
  if (!(countergradient >= 0)) throw new Error(`countergradient must be 0 or more, not ${countergradient}`);
  if (countergradient > 0 && givenBuoyancy && !(surfaceHeat && surfaceEvaporation)) throw new Error('countergradient with surfaceBuoyancy needs the surfaceHeat and surfaceEvaporation it was made from');
  const { efficiency, shear, cap, jumpFloor, shearOnset, evaporativeEnhancement, maximumEfficiency, taper: tapered, jumpLayers, subsidence: subsiding } = { ...ENTRAINMENT_DEFAULTS, ...entrainmentOptions };
  const { threshold: cloudThreshold, maximumHeight: cloudTopHeight, perturbation, profile, excess: excessCoefficient, tolerance, cumulusDepth, cumulusCapped } = { ...CLOUD_TOP_DEFAULTS, ...cloudTopOptions };
  const moistScheme = turbulence === 'moist';
  const { K, C, E, dSigma, sigmaMid, R, g, cp, kappa, exnerLayer, geopotential, piSigmaDot } = core.diagnostics;
  const thetaV = core.arrays.thetaV;
  const { cellsOnEdge } = mesh;
  const bottom = K - 1;
  let kTop = 0;
  while (kTop < bottom && sigmaMid[kTop] <= searchTop) kTop++;
  const n = K - kTop;
  const mixingBuffer = buffers && buffers.mixing ? buffers.mixing : new SharedArrayBuffer(8 * K * C);
  const depthBuffer = buffers && buffers.depth ? buffers.depth : new SharedArrayBuffer(8 * C);
  const buoyancyBuffer = buffers && buffers.buoyancyFlux ? buffers.buoyancyFlux : new SharedArrayBuffer(8 * C);
  const frictionBuffer = buffers && buffers.friction ? buffers.friction : new SharedArrayBuffer(8 * C);
  const entrainmentBuffer = buffers && buffers.entrainment ? buffers.entrainment : new SharedArrayBuffer(8 * C);
  const mixing = new Float64Array(mixingBuffer);
  const depth = new Float64Array(depthBuffer);
  const buoyancyFlux = new Float64Array(buoyancyBuffer), friction = new Float64Array(frictionBuffer);
  const entrainmentVelocity = new Float64Array(entrainmentBuffer);
  const extra = (name) => (buffers && buffers[name] ? buffers[name] : new SharedArrayBuffer(8 * C));
  const regimeBuffer = extra('regime'), cloudLayerBuffer = extra('cloudLayer'), mixingTopBuffer = extra('mixingTop'), coolingBuffer = extra('cloudTopCooling'), velocityBuffer = extra('radiativeVelocity'), decouplingBuffer = extra('decoupling');
  const surfaceDragBuffer = extra('surfaceDrag'), stressBuffer = buffers && buffers.surfaceStress ? buffers.surfaceStress : new SharedArrayBuffer(8 * (E + 1));
  const surfaceDrag = new Float64Array(surfaceDragBuffer), surfaceStress = new Float64Array(stressBuffer, 0, E), stressReady = new Float64Array(stressBuffer, 8 * E, 1);
  const formOptions = formDrag ? { ...FORM_DRAG_DEFAULTS, ...formDrag } : null, formScale = formOptions ? formDragScale(formOptions) : 0, formSigma = formOptions ? formOptions.sigma : null;
  const formRateBuffer = formDrag ? (buffers && buffers.formRate ? buffers.formRate : new SharedArrayBuffer(8 * K * C)) : null;
  const formStressBuffer = formDrag ? (buffers && buffers.formStress ? buffers.formStress : new SharedArrayBuffer(8 * E)) : null;
  const formRate = formDrag ? new Float64Array(formRateBuffer) : null, formStress = formDrag ? new Float64Array(formStressBuffer) : null;
  const nonlocalBuffer = countergradient > 0 ? (buffers && buffers.nonlocal ? buffers.nonlocal : new SharedArrayBuffer(8 * K * C)) : null;
  const kinematicBuffer = countergradient > 0 ? (buffers && buffers.kinematicFlux ? buffers.kinematicFlux : new SharedArrayBuffer(16 * C)) : null;
  const nonlocal = nonlocalBuffer ? new Float64Array(nonlocalBuffer) : null;
  const kinematicHeat = kinematicBuffer ? new Float64Array(kinematicBuffer, 0, C) : null, kinematicWater = kinematicBuffer ? new Float64Array(kinematicBuffer, 8 * C, C) : null;
  const scalarBuffer = holtslag ? (buffers && buffers.scalarMixing ? buffers.scalarMixing : new SharedArrayBuffer(8 * K * C)) : null;
  const scalarMixing = scalarBuffer ? new Float64Array(scalarBuffer) : null;
  const { exnerLower } = core.diagnostics;
  const interfaceExchange = (kE, i, rho, velocity) => {
    const flux = subsiding ? Math.max(0, piSigmaDot[(kE + 1) * C + i]) / g : 0;
    if (!(flux > 0)) return rho * velocity;
    const idx = kE * C + i, t = (exnerLower[idx] - exnerLayer[idx]) / (exnerLayer[idx + C] - exnerLayer[idx]);
    return Math.max(0, rho * velocity - flux) + t * flux;
  };
  const heatCoefficient = (i) => (heatCoefficients ? heatCoefficients[i] : dragCoefficients ? dragCoefficients[i] : dragCoefficient);
  const regime = new Float64Array(regimeBuffer), cloudLayer = new Float64Array(cloudLayerBuffer), mixingTop = new Float64Array(mixingTopBuffer), cloudTopCooling = new Float64Array(coolingBuffer), radiativeVelocity = new Float64Array(velocityBuffer), decoupling = new Float64Array(decouplingBuffer);
  const staticEnergy = new Float64Array(K), totalWater = new Float64Array(K), iceWater = new Float64Array(K);
  const entraining = efficiency > 0 || shear > 0;
  const vector = new Float64Array(3 * C), bottomVector = new Float64Array(3 * C), flowVector = seaFlow ? new Float64Array(3 * C) : null;
  const speed = new Float64Array(C), riPrev = new Float64Array(C), zPrev = new Float64Array(C);
  const found = new Uint8Array(C);
  const upper = new Float64Array(K), lower = new Float64Array(K), gain = new Float64Array(K), rhs = new Float64Array(K), mass = new Float64Array(K);
  const excess = surfaceExcess > 0 ? new Float64Array(C) : null;
  const keptTheta = diagnoseFirst ? new Float64Array(C) : null, keptWater = diagnoseFirst ? new Float64Array(C) : null;

  function diagnose(state, iFrom = 0, iTo = C, dt = 0, { withhold = true } = {}) {
    if (!diagnoseFirst || !withhold) { diagnoseColumns(state, iFrom, iTo); return; }
    if (!(dt > 0)) throw new Error(`diagnoseFirst withholds the step's deposited fluxes over its dt, which must be above 0, not ${dt}`);
    const [pi, theta, , , q = null, qc = null] = state, wet = q && depositedWater;
    for (let i = iFrom; i < iTo; i++) {
      const base = bottom * C + i;
      keptTheta[i] = theta[base];
      theta[base] -= dt * depositedHeat[i] / (cp * (pi[i] * dSigma[bottom] / g)) / exnerLayer[base];
      if (wet) { keptWater[i] = q[base]; q[base] -= dt * depositedWater[i] * g / (pi[i] * dSigma[bottom]); }
    }
    diagnoseColumns(state, iFrom, iTo);
    for (let i = iFrom; i < iTo; i++) {
      const base = bottom * C + i;
      theta[base] = keptTheta[i];
      if (wet) q[base] = keptWater[i];
      core.diagnoseColumn(i, pi, theta, q, qc);
    }
  }

  function searchWithExcess(pi, theta, u, surfaceT, q, iFrom, iTo) {
    let any = false;
    for (let i = iFrom; i < iTo; i++) {
      const base = bottom * C + i, buoyancy = surfaceBuoyancy(i, pi, theta, surfaceT, q);
      excess[i] = 0;
      if (!(buoyancy > 0)) continue;
      const zb = geopotential[base] / g, mixed = Math.cbrt(friction[i] ** 3 + 0.6 * buoyancy * Math.max(0, depth[i] - zb));
      excess[i] = surfaceExcess * buoyancy * thetaV[base] / (g * mixed);
      found[i] = 0; riPrev[i] = 0; zPrev[i] = zb; depth[i] = zb;
      any = true;
    }
    if (!any) return;
    for (let k = bottom - 1; k >= kTop; k--) {
      cellVector(mesh, u.subarray(k * E, (k + 1) * E), vector, iFrom, iTo);
      for (let i = iFrom; i < iTo; i++) {
        if (!(excess[i] > 0) || found[i]) continue;
        const idx = k * C + i, base = bottom * C + i;
        const z = geopotential[idx] / g, zb = geopotential[base] / g;
        const du = vector[3 * i] - bottomVector[3 * i], dv = vector[3 * i + 1] - bottomVector[3 * i + 1], dw = vector[3 * i + 2] - bottomVector[3 * i + 2];
        const ri = g * (thetaV[idx] - thetaV[base] - excess[i]) * (z - zb) / (thetaV[base] * (du * du + dv * dv + dw * dw + 100 * friction[i] * friction[i]));
        if (ri > richardsonCritical) {
          depth[i] = zPrev[i] + (z - zPrev[i]) * (richardsonCritical - riPrev[i]) / (ri - riPrev[i]);
          found[i] = 1;
        } else {
          riPrev[i] = ri;
          zPrev[i] = z;
          if (k === kTop) depth[i] = z;
        }
      }
    }
  }

  function diagnoseColumns(state, iFrom, iTo) {
    const [pi, theta, u, surfaceT, q = null, qc = null] = state;
    for (let i = iFrom; i < iTo; i++) core.diagnoseColumn(i, pi, theta, q, qc);
    cellVector(mesh, u.subarray(bottom * E, K * E), bottomVector, iFrom, iTo);
    if (flowVector) cellVector(mesh, seaFlow, flowVector, iFrom, iTo);
    for (let i = iFrom; i < iTo; i++) {
      speed[i] = flowVector ? Math.hypot(bottomVector[3 * i] - flowVector[3 * i], bottomVector[3 * i + 1] - flowVector[3 * i + 1], bottomVector[3 * i + 2] - flowVector[3 * i + 2]) : Math.hypot(bottomVector[3 * i], bottomVector[3 * i + 1], bottomVector[3 * i + 2]);
      if (surfaceWind) speed[i] = Math.max(surfaceWind[i], gustiness);
      friction[i] = Math.sqrt(dragCoefficients ? dragCoefficients[i] : dragCoefficient) * Math.max(speed[i], gustiness);
      found[i] = 0;
      riPrev[i] = 0;
      zPrev[i] = geopotential[bottom * C + i] / g;
      depth[i] = zPrev[i];
      if (implicitDrag) surfaceDrag[i] = surfaceDensity(pi, i, theta, q) * (dragCoefficients ? dragCoefficients[i] : dragCoefficient) * Math.max(speed[i], gustiness);
      if (formRate) {
        for (let k = kTop; k < K; k++) formRate[k * C + i] = 0;
        if (formSigma[i] > 0) formRate[bottom * C + i] = formDragCoefficient(formSigma[i], formHeight(bottom, i), formOptions, formScale) * Math.hypot(bottomVector[3 * i], bottomVector[3 * i + 1], bottomVector[3 * i + 2]);
      }
    }
    for (let k = bottom - 1; k >= kTop; k--) {
      cellVector(mesh, u.subarray(k * E, (k + 1) * E), vector, iFrom, iTo);
      for (let i = iFrom; i < iTo; i++) {
        if (formRate && formSigma[i] > 0) formRate[k * C + i] = formDragCoefficient(formSigma[i], formHeight(k, i), formOptions, formScale) * Math.hypot(vector[3 * i], vector[3 * i + 1], vector[3 * i + 2]);
        if (found[i]) continue;
        const idx = k * C + i, base = bottom * C + i;
        const z = geopotential[idx] / g, zb = geopotential[base] / g;
        const du = vector[3 * i] - bottomVector[3 * i], dv = vector[3 * i + 1] - bottomVector[3 * i + 1], dw = vector[3 * i + 2] - bottomVector[3 * i + 2];
        const shear = du * du + dv * dv + dw * dw + 100 * friction[i] * friction[i];
        const ri = g * (thetaV[idx] - thetaV[base]) * (z - zb) / (thetaV[base] * shear);
        if (ri > richardsonCritical) {
          depth[i] = zPrev[i] + (z - zPrev[i]) * (richardsonCritical - riPrev[i]) / (ri - riPrev[i]);
          found[i] = 1;
        } else {
          riPrev[i] = ri;
          zPrev[i] = z;
          if (k === kTop) depth[i] = z;
        }
      }
    }
    if (excess) searchWithExcess(pi, theta, u, surfaceT, q, iFrom, iTo);
    if (moistScheme) {
      for (let i = iFrom; i < iTo; i++) { moistColumn(i, pi, theta, surfaceT, q, qc); if (deckLayer) sealDeck(i, pi, theta); if (scalarMixing) addScalarMixing(i); }
      return;
    }
    for (let i = iFrom; i < iTo; i++) {
      const zb = geopotential[bottom * C + i] / g, h = (deckTop && deckTop[i] > 0 ? Math.max(depth[i], deckTop[i]) : depth[i]) - zb;
      for (let k = kTop; k < K; k++) mixing[k * C + i] = 0;
      if (nonlocal) for (let k = kTop; k < K; k++) nonlocal[k * C + i] = 0;
      if (scalarMixing) for (let k = kTop; k < K; k++) scalarMixing[k * C + i] = 0;
      entrainmentVelocity[i] = 0;
      const base = bottom * C + i;
      const moisture = q && !(land && land[i]) ? 0.61 * theta[base] * (saturationHumidity(surfaceT[i], pi[i]) * (1 - (1 - seaHumidity) * (openSea ? openSea[i] : 1)) - q[base]) : 0;
      const buoyancy = givenBuoyancy ? givenBuoyancy[i] : g / theta[base] * heatCoefficient(i) * Math.max(speed[i], gustiness) * (surfaceT[i] * Math.pow(sigmaMid[bottom], kappa) / exnerLayer[base] - theta[base] + moisture);
      buoyancyFlux[i] = buoyancy;
      if (nonlocal) surfaceFluxes(i, pi, theta, surfaceT, q);
      if (h <= 0) continue;
      const lift = profileLift(i), profileDepth = h + lift;
      let scale = friction[i], prandtl = 1;
      if (stability && buoyancy > 0) scale = holtslag ? Math.cbrt(friction[i] ** 3 + 0.6 * buoyancy * profileDepth) : friction[i] * Math.pow(1 - 15 * Math.max(-2, -0.1 * profileDepth * vonKarman * buoyancy / friction[i] ** 3), 0.25);
      if (holtslag && stability && buoyancy > 0) prandtl = prandtlNumber(i, profileDepth, scale, buoyancy);
      const mScale = momentumPrandtl && holtslag && stability && buoyancy > 0 && h > 0 ? neutralPrandtl(i, profileDepth, buoyancy) / prandtl : 1;
      let entrainK = -1;
      for (let k = kTop; k < bottom; k++) {
        const idx = k * C + i, below = idx + C;
        const zAbove = geopotential[idx] / g, zBelow = geopotential[below] / g;
        const z = 0.5 * (zAbove + zBelow) - zb;
        if (z >= h) { entrainK = k; continue; }
        const diffusivity = profileDiffusivity(z + lift, profileDepth, scale, buoyancy, i);
        const rhoAbove = pi[i] * sigmaMid[k] / (R * theta[idx] * exnerLayer[idx]);
        const rhoBelow = pi[i] * sigmaMid[k + 1] / (R * theta[below] * exnerLayer[below]);
        const baseMixing = 0.5 * (rhoAbove + rhoBelow) * diffusivity / (zAbove - zBelow);
        mixing[idx] = momentumPrandtl ? baseMixing * mScale : baseMixing;
        if (scalarMixing) scalarMixing[idx] = baseMixing * (1 / prandtl - mScale);
      }
      if (nonlocal) layNonlocal(i, pi, theta, zb, h, scale / prandtl, buoyancy, lift);
      const open = deckGate ? Math.min(1, Math.max(0, (DECK_CLOSED - deckGate[i]) / (DECK_CLOSED - DECK_OPEN))) : 1;
      const taper = open * (stratiform ? 1 - stratiform[i] : 1);
      if (entraining && entrainK >= kTop && buoyancy > 0 && taper > 0) {
        const idx = entrainK * C + i, below = idx + C;
        let weight = 0, sum = 0;
        for (let k = entrainK + 1; k < K; k++) { weight += dSigma[k]; sum += dSigma[k] * thetaV[k * C + i]; }
        const mean = sum / weight, jump = g * (thetaV[idx] - mean) / mean;
        const onset = shearOnset > 0 ? Math.min(1, buoyancy / shearOnset) : 1;
        const velocity = taper * Math.min(cap, (efficiency * buoyancy + shear * onset * friction[i] ** 3 / h) / Math.max(jump, jumpFloor));
        entrainmentVelocity[i] = velocity;
        mixing[idx] = interfaceExchange(entrainK, i, 0.5 * (pi[i] * sigmaMid[entrainK] / (R * theta[idx] * exnerLayer[idx]) + pi[i] * sigmaMid[entrainK + 1] / (R * theta[below] * exnerLayer[below])), velocity);
      }
      if (deckLayer) sealDeck(i, pi, theta);
      if (scalarMixing) addScalarMixing(i);
    }
  }

  function neutralPrandtl(i, h, buoyancy) {
    return Math.pow(1 + 1.5 * vonKarman * buoyancy * h / friction[i] ** 3, -1 / 6);
  }

  function prandtlNumber(i, h, mixed, buoyancy) {
    return neutralPrandtl(i, h, buoyancy) + prandtlCoefficient * vonKarman * 0.1 * Math.cbrt(buoyancy * h) / mixed;
  }

  function profileLift(i) {
    if (profileHeight !== 'ground') return 0;
    const base = bottom * C + i;
    return cp * thetaV[base] * (exnerLower[base] - exnerLayer[base]) / g;
  }

  function profileDiffusivity(z, h, scale, buoyancy, i) {
    const diffusivity = vonKarman * scale * z * (1 - z / h) ** 2;
    if (stableProfile === 'flat' || !stability || !(buoyancy < 0) || !(friction[i] > 0)) return diffusivity;
    const zeta = -vonKarman * z * buoyancy / friction[i] ** 3;
    return diffusivity / (zeta <= 1 ? 1 + 5 * zeta : 5 + zeta);
  }

  function addScalarMixing(i) {
    for (let k = kTop; k < K; k++) scalarMixing[k * C + i] += mixing[k * C + i];
  }

  function surfaceBuoyancy(i, pi, theta, surfaceT, q) {
    if (givenBuoyancy) return givenBuoyancy[i];
    const base = bottom * C + i;
    const moisture = q && !(land && land[i]) ? 0.61 * theta[base] * (saturationHumidity(surfaceT[i], pi[i]) * (1 - (1 - seaHumidity) * (openSea ? openSea[i] : 1)) - q[base]) : 0;
    return g / theta[base] * heatCoefficient(i) * Math.max(speed[i], gustiness) * (surfaceT[i] * Math.pow(sigmaMid[bottom], kappa) / exnerLayer[base] - theta[base] + moisture);
  }

  function surfaceFluxes(i, pi, theta, surfaceT, q) {
    const base = bottom * C + i, rho = surfaceDensity(pi, i, theta, q);
    if (surfaceHeat) {
      kinematicHeat[i] = surfaceHeat[i] / rho;
      kinematicWater[i] = surfaceEvaporation[i] / rho;
      return;
    }
    const exchange = heatCoefficient(i) * Math.max(speed[i], gustiness);
    kinematicHeat[i] = cp * exnerLayer[base] * exchange * (surfaceT[i] * Math.pow(sigmaMid[bottom], kappa) / exnerLayer[base] - theta[base]);
    kinematicWater[i] = q && !(land && land[i]) ? exchange * (saturationHumidity(surfaceT[i], pi[i]) * (1 - (1 - seaHumidity) * (openSea ? openSea[i] : 1)) - q[base]) : 0;
  }

  function layNonlocal(i, pi, theta, zb, depthAbove, scale, buoyancy, lift) {
    if (!(buoyancy > 0) || !(depthAbove > 0)) return;
    const h = depthAbove + lift, mixed = Math.cbrt(friction[i] ** 3 + 0.6 * buoyancy * h), factor = countergradient * Math.cbrt(buoyancy * h) / (mixed * mixed * h);
    for (let k = kTop; k < bottom; k++) {
      const z = 0.5 * (geopotential[k * C + i] / g + geopotential[(k + 1) * C + i] / g) - zb + lift;
      if (z > 0.1 * h && z < h) nonlocal[k * C + i] = 0.5 * (density(pi, k, i, theta) + density(pi, k + 1, i, theta)) * (vonKarman * scale * z * (1 - z / h) ** 2) * factor;
    }
  }

  function nonlocalChange(k, flux, i, columnMass, dt) {
    const below = k < bottom ? nonlocal[k * C + i] * flux : 0, above = k > kTop ? nonlocal[(k - 1) * C + i] * flux : 0;
    return dt * (below - above) / (columnMass * dSigma[k] / g);
  }

  function carryNonlocal(field, offset, stride, flux, i, columnMass, dt, positive) {
    if (positive) for (let k = kTop; k < K; k++) if (field[offset + k * stride] + nonlocalChange(k, flux, i, columnMass, dt) < 0) return;
    for (let k = kTop; k < K; k++) field[offset + k * stride] += nonlocalChange(k, flux, i, columnMass, dt);
  }

  function formHeight(k, i) {
    const base = bottom * C + i, ground = geopotential[base] - cp * thetaV[base] * (exnerLower[base] - exnerLayer[base]);
    return (geopotential[k * C + i] - ground) / g;
  }

  function surfaceDensity(pi, i, theta, q) {
    const rho = density(pi, bottom, i, theta);
    return virtualDensity && q ? rho / (1 + VIRTUAL_FACTOR * q[bottom * C + i]) : rho;
  }

  function density(pi, k, i, theta) {
    const idx = k * C + i;
    return pi[i] * sigmaMid[k] / (R * theta[idx] * exnerLayer[idx]);
  }

  function parcelVirtual(level, total, k, i, pi) {
    const ex = exnerLayer[k * C + i], liquidT = level * ex, qs = saturationHumidity(liquidT, pi[i] * sigmaMid[k]);
    if (!(total > qs)) return level * (1 + VIRTUAL_FACTOR * total);
    const slope = qs * latentHeat / (R_VAPOR * liquidT * liquidT), liquid = (total - qs) / (1 + latentHeat * slope / cp);
    return (liquidT + latentHeat * liquid / cp) / ex * (1 + VIRTUAL_FACTOR * (total - liquid) - liquid);
  }

  /*
   * w_e across interface kE into the mixed layers kE + 1 … lowest (see
   * the header); `buoyant` is w_s³ + V³, `sheared` r u*³, h the depth the
   * velocity scales are spread over.
   */
  function entrain(i, pi, theta, q, qc, kE, lowest, h, buoyant, sheared) {
    if (kE < kTop || !(h > 0)) return 0;
    let weight = 0, sumV = 0, sumL = 0, sumQ = 0;
    for (let k = kE + 1; k <= lowest; k++) {
      const idx = k * C + i;
      weight += dSigma[k]; sumV += dSigma[k] * thetaV[idx];
      sumL += dSigma[k] * (theta[idx] - latentHeat * qc[idx] / (cp * exnerLayer[idx])); sumQ += dSigma[k] * (q[idx] + qc[idx]);
    }
    const above = jumpLayers > 1 && kE > kTop && thetaV[(kE - 1) * C + i] > thetaV[kE * C + i] ? (kE - 1) * C + i : kE * C + i;
    const mean = sumV / weight, jump = g * (thetaV[above] - mean) / mean;
    let efficiencyNow = efficiency;
    const top = (kE + 1) * C + i;
    if (qc[top] > cloudThreshold && evaporativeEnhancement > 0) {
      const ex = exnerLayer[top], T = theta[top] * ex, qs = saturationHumidity(T, pi[i] * sigmaMid[kE + 1]), dqs = qs * latentHeat / (R_VAPOR * T * T);
      const gamma = latentHeat / cp * dqs, c = 1 + VIRTUAL_FACTOR * q[top] - qc[top] + (1 + VIRTUAL_FACTOR) * T * dqs;
      const jumpL = theta[above] - latentHeat * qc[above] / (cp * exnerLayer[above]) - sumL / weight, jumpQ = q[above] + qc[above] - sumQ / weight;
      const virtualJump = Math.max(thetaV[above] - mean, jumpFloor * mean / g);
      const saturatedJump = c / (1 + gamma) * jumpL + (c * latentHeat / (cp * ex * (1 + gamma)) - theta[top]) * jumpQ;
      const demand = dqs * ex * jumpL - jumpQ;
      const share = demand > 0 ? Math.min(1, qc[top] * (1 + gamma) / demand) : 1;
      efficiencyNow = Math.min(maximumEfficiency, efficiency * (1 + evaporativeEnhancement * Math.max(0, share * (1 - saturatedJump / virtualJump))));
    }
    let velocity = Math.min(cap, (efficiencyNow * buoyant + shear * sheared) / (h * Math.max(jump, jumpFloor)));
    if (tapered) {
      const open = deckGate ? Math.min(1, Math.max(0, (DECK_CLOSED - deckGate[i]) / (DECK_CLOSED - DECK_OPEN))) : 1;
      velocity *= open * (stratiform ? 1 - stratiform[i] : 1);
    }
    if (!(velocity > 0)) velocity = 0;
    const coefficient = interfaceExchange(kE, i, 0.5 * (density(pi, kE, i, theta) + density(pi, kE + 1, i, theta)), velocity);
    if (coefficient > 0) mixing[kE * C + i] += coefficient;
    return velocity;
  }

  function sealDeck(i, pi, theta) {
    const a = deckLayer[i];
    if (!(a > 0) || depth[i] > deckTop[i]) return;
    for (let k = kTop; k < a; k++) mixing[k * C + i] = 0;
    if (nonlocal) for (let k = kTop; k <= a; k++) nonlocal[k * C + i] = 0;
    if (scalarMixing) for (let k = kTop; k <= a; k++) scalarMixing[k * C + i] = 0;
    const velocity = Math.max(0, deckEntrainment[i]);
    mixing[a * C + i] = interfaceExchange(a, i, 0.5 * (density(pi, a, i, theta) + density(pi, a + 1, i, theta)), velocity / Math.max(deckShare[i], 1e-3));
    entrainmentVelocity[i] = velocity;
  }

  function moistColumn(i, pi, theta, surfaceT, q, qc) {
    const base = bottom * C + i, zb = geopotential[base] / g;
    const interfaceZ = (k) => 0.5 * (geopotential[k * C + i] / g + geopotential[(k + 1) * C + i] / g) - zb;
    for (let k = kTop; k < K; k++) mixing[k * C + i] = 0;
    if (nonlocal) for (let k = kTop; k < K; k++) nonlocal[k * C + i] = 0;
    if (scalarMixing) for (let k = kTop; k < K; k++) scalarMixing[k * C + i] = 0;
    entrainmentVelocity[i] = 0;
    const buoyancy = surfaceBuoyancy(i, pi, theta, surfaceT, q);
    buoyancyFlux[i] = buoyancy;
    if (nonlocal) surfaceFluxes(i, pi, theta, surfaceT, q);
    let surfaceDepth = depth[i] - zb, cumulusBase = -1, surfaceLevel = -1;
    if (buoyancy > 0 && q && qc && cumulusDepth > 0) {
      const mixed = Math.cbrt(friction[i] ** 3 + 0.6 * buoyancy * Math.max(0, surfaceDepth));
      const level = theta[base] - latentHeat * qc[base] / (cp * exnerLayer[base]) + excessCoefficient * buoyancy * thetaV[base] / (g * mixed), total = q[base] + qc[base];
      let k = bottom - 1, condensation = -1;
      for (; k >= kTop; k--) {
        const ex = exnerLayer[k * C + i];
        if (condensation < 0 && total > saturationHumidity(level * ex, pi[i] * sigmaMid[k])) condensation = k;
        if (!(parcelVirtual(level, total, k, i, pi) + tolerance > thetaV[k * C + i])) break;
      }
      if (condensation > k) {
        const parcelTop = k >= kTop ? interfaceZ(k) : Infinity, cloudBase = interfaceZ(condensation);
        if (parcelTop - cloudBase <= cumulusDepth && parcelTop <= cloudTopHeight && parcelTop > surfaceDepth) {
          surfaceDepth = parcelTop;
          surfaceLevel = k;
          depth[i] = zb + parcelTop;
        } else if (cumulusCapped && parcelTop - cloudBase > cumulusDepth) cumulusBase = cloudBase;
      }
    }
    let top = -1, cooling = 0, runBottom = -1;
    if (longwave && q && qc) {
      for (let k = bottom; k > kTop; k--) {
        const zTop = interfaceZ(k - 1);
        if (zTop > cloudTopHeight) break;
        if (surfaceLevel >= 0 ? k - 1 > surfaceLevel : zTop < surfaceDepth) continue;
        if (qc[k * C + i] > cloudThreshold && !(qc[(k - 1) * C + i] > cloudThreshold)) {
          let c = 0, rb = k;
          for (let m = k; m <= bottom && qc[m * C + i] > cloudThreshold; m++) { c -= longwave[m * C + i]; rb = m; }
          if (c > 0) { top = k; cooling = c; runBottom = rb; break; }
        }
      }
    }
    let coupled = false, lowest = bottom, base0 = 0, cloudTopZ = 0;
    if (top >= 0) {
      const idx = top * C + i, level = theta[idx] - latentHeat * qc[idx] / (cp * exnerLayer[idx]) - perturbation, total = q[idx] + qc[idx];
      cloudTopZ = interfaceZ(top - 1);
      const floor = cumulusBase >= 0 ? Math.max(surfaceDepth, cumulusBase) : -1, capped = floor >= 0 && top < bottom && interfaceZ(top) >= floor;
      let k = top + 1;
      while (k <= bottom && parcelVirtual(level, total, k, i, pi) < thetaV[k * C + i] && !(capped && (k === bottom || interfaceZ(k) < floor))) k++;
      lowest = k - 1;
      base0 = k > bottom ? 0 : interfaceZ(k - 1);
      coupled = !capped && (k > bottom || (surfaceLevel >= 0 ? k - 1 >= surfaceLevel : base0 <= surfaceDepth));
      if (coupled) { base0 = 0; lowest = bottom; }
    }
    let h = coupled ? Math.max(surfaceDepth, cloudTopZ) : surfaceDepth;
    depth[i] = zb + h;
    if (deckTop && deckTop[i] > 0) h = Math.max(h, deckTop[i] - zb);
    regime[i] = top >= 0 ? (coupled ? REGIME.COUPLED : REGIME.DECOUPLED) : buoyancy > 0 ? REGIME.SURFACE : REGIME.STABLE;
    mixingTop[i] = zb + Math.max(h, cloudTopZ);
    cloudLayer[i] = runBottom;
    cloudTopCooling[i] = cooling;
    decoupling[i] = top >= 0 && !coupled ? zb + base0 : 0;
    const layerDepth = cloudTopZ - base0;
    let velocityCubed = 0;
    if (top >= 0 && layerDepth > 0) velocityCubed = g / thetaV[top * C + i] * cooling / (density(pi, top, i, theta) * cp) * layerDepth;
    const velocity = Math.cbrt(velocityCubed);
    radiativeVelocity[i] = velocity;
    const lift = profileLift(i), profileDepth = h + lift;
    let scale = friction[i], prandtl = 1;
    if (stability && buoyancy > 0 && h > 0) scale = holtslag ? Math.cbrt(friction[i] ** 3 + 0.6 * buoyancy * profileDepth) : friction[i] * Math.pow(1 - 15 * Math.max(-2, -0.1 * profileDepth * vonKarman * buoyancy / friction[i] ** 3), 0.25);
    if (holtslag && stability && buoyancy > 0 && h > 0) prandtl = prandtlNumber(i, profileDepth, scale, buoyancy);
    const mScale = momentumPrandtl && holtslag && stability && buoyancy > 0 && h > 0 ? neutralPrandtl(i, profileDepth, buoyancy) / prandtl : 1;
    for (let k = kTop; k < bottom; k++) {
      const z = interfaceZ(k);
      let diffusivity = 0;
      if (z < h) diffusivity += profileDiffusivity(z + lift, profileDepth, scale, buoyancy, i);
      if (scalarMixing && z < h) scalarMixing[k * C + i] = 0.5 * (density(pi, k, i, theta) + density(pi, k + 1, i, theta)) * diffusivity * (1 / prandtl - mScale) / (geopotential[k * C + i] / g - geopotential[(k + 1) * C + i] / g);
      if (momentumPrandtl) diffusivity *= mScale;
      if (velocity > 0 && z > base0 && z < cloudTopZ) { const x = (z - base0) / layerDepth; diffusivity += profile * vonKarman * velocity * layerDepth * x * x * Math.sqrt(1 - x); }
      if (diffusivity > 0) mixing[k * C + i] = 0.5 * (density(pi, k, i, theta) + density(pi, k + 1, i, theta)) * diffusivity / (geopotential[k * C + i] / g - geopotential[(k + 1) * C + i] / g);
    }
    if (nonlocal) layNonlocal(i, pi, theta, zb, h, scale / prandtl, buoyancy, lift);
    if (!entraining) return;
    const onset = shearOnset > 0 ? Math.min(1, buoyancy / shearOnset) : 1;
    const sheared = buoyancy > 0 ? onset * friction[i] ** 3 : 0;
    const surfaceInterface = (depthAbove) => { let kE = -1; for (let k = kTop; k < bottom; k++) if (interfaceZ(k) >= depthAbove) kE = k; return kE; };
    if (top >= 0) {
      const driven = coupled && buoyancy > 0;
      entrainmentVelocity[i] = entrain(i, pi, theta, q, qc, top - 1, lowest, coupled ? cloudTopZ : layerDepth, velocityCubed + (driven ? buoyancy * cloudTopZ : 0), driven ? sheared : 0);
      if (!coupled && buoyancy > 0 && surfaceDepth > 0) {
        const kE = surfaceInterface(surfaceDepth);
        if (kE >= lowest) entrain(i, pi, theta, q, qc, kE, bottom, surfaceDepth, buoyancy * surfaceDepth, sheared);
      }
    } else if (buoyancy > 0 && h > 0) {
      entrainmentVelocity[i] = entrain(i, pi, theta, q, qc, surfaceInterface(h), bottom, h, buoyancy * h, sheared);
    }
    if (deckEntrain && !deckLayer && deckTop && deckTop[i] > 0 && deckEntrainment && deckEntrainment[i] > 0) {
      const kCap = surfaceInterface(h);
      if (kCap >= kTop) {
        const deckWe = deckEntrainment[i];
        const deckCoeff = interfaceExchange(kCap, i, 0.5 * (density(pi, kCap, i, theta) + density(pi, kCap + 1, i, theta)), deckWe);
        if (deckCoeff > mixing[kCap * C + i]) {
          mixing[kCap * C + i] = deckCoeff;
          if (deckWe > entrainmentVelocity[i]) entrainmentVelocity[i] = deckWe;
        }
      }
    }
  }

  function solve(field, offset, stride, coefficient, coefficientStride, dt, columnMass, rate = null) {
    let active = false;
    for (let k = kTop; k < K; k++) if (coefficient[k * coefficientStride] > 0 || (rate && rate[k] > 0)) { active = true; break; }
    if (!active) return false;
    for (let j = 0; j < n; j++) {
      const k = kTop + j;
      mass[j] = columnMass * dSigma[k] / g;
      upper[j] = j > 0 ? dt * coefficient[(k - 1) * coefficientStride] / mass[j] : 0;
      lower[j] = dt * coefficient[k * coefficientStride] / mass[j];
      rhs[j] = field[offset + k * stride];
    }
    const own = (j) => (rate ? dt * rate[kTop + j] : 0);
    let denominator = 1 + upper[0] + lower[0] + own(0);
    gain[0] = -lower[0] / denominator;
    rhs[0] /= denominator;
    for (let j = 1; j < n; j++) {
      denominator = 1 + upper[j] + lower[j] + own(j) + upper[j] * gain[j - 1];
      gain[j] = -lower[j] / denominator;
      rhs[j] = (rhs[j] + upper[j] * rhs[j - 1]) / denominator;
    }
    field[offset + (kTop + n - 1) * stride] = rhs[n - 1];
    for (let j = n - 2; j >= 0; j--) {
      rhs[j] -= gain[j] * rhs[j + 1];
      field[offset + (kTop + j) * stride] = rhs[j];
    }
    return true;
  }

  function mixColumn(i, pi, theta, q, qc, dt, cloudIce = null) {
    const coefficient = (scalarMixing || mixing).subarray(i), wet = moistScheme && q && qc;
    const latent = (idx) => (wet ? latentHeat * qc[idx] : 0), energy = (idx) => cp * exnerLayer[idx] * theta[idx] + geopotential[idx] - latent(idx);
    for (let k = kTop; k < K; k++) {
      const idx = k * C + i;
      staticEnergy[k] = energy(idx);
      if (wet) totalWater[k] = q[idx] + qc[idx];
      if (cloudIce) iceWater[k] = cloudIce[idx];
    }
    if (nonlocal) carryNonlocal(staticEnergy, 0, 1, kinematicHeat[i], i, pi[i], dt, false);
    if (!solve(staticEnergy, 0, 1, coefficient, C, dt, pi[i])) return;
    if (wet) {
      if (nonlocal) carryNonlocal(totalWater, 0, 1, kinematicWater[i], i, pi[i], dt, true);
      solve(totalWater, 0, 1, coefficient, C, dt, pi[i]);
    } else {
      if (q && nonlocal) carryNonlocal(q, i, C, kinematicWater[i], i, pi[i], dt, true);
      if (q) solve(q, i, C, coefficient, C, dt, pi[i]);
      if (qc) solve(qc, i, C, coefficient, C, dt, pi[i]);
    }
    if (cloudIce) solve(iceWater, 0, 1, coefficient, C, dt, pi[i]);
    for (let k = kTop; k < K; k++) {
      if (!((k > kTop && coefficient[(k - 1) * C] > 0) || (k < bottom && coefficient[k * C] > 0))) continue;
      const idx = k * C + i;
      theta[idx] += (staticEnergy[k] - energy(idx) - latent(idx)) / (cp * exnerLayer[idx]);
      if (wet) { q[idx] = totalWater[k]; qc[idx] = 0; }
      if (cloudIce) cloudIce[idx] = iceWater[k];
    }
  }

  const edgeCoefficient = new Float64Array(K), before = new Float64Array(K), share = new Float64Array(K), edgeRate = formRate ? new Float64Array(K) : null;
  /*
   * The implicit mixing removes kinetic energy at each interface's shear
   * and in each layer's own increment; `dissipation` receives each
   * layer's loss of u² in those proportions, scaled so that the column's
   * mass-weighted loss is exact.
   */
  function mixEdges(pi, u, eFrom, eTo, dt, dissipation = null) {
    for (let e = eFrom; e < eTo; e++) {
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], columnMass = 0.5 * (pi[a] + pi[b]);
      for (let k = kTop; k < K; k++) { edgeCoefficient[k] = 0.5 * (mixing[k * C + a] + mixing[k * C + b]); before[k] = u[k * E + e]; }
      if (implicitDrag) edgeCoefficient[bottom] = 0.5 * (surfaceDrag[a] + surfaceDrag[b]);
      const flow = seaFlow && implicitDrag ? seaFlow[e] : 0;
      if (flow) u[bottom * E + e] += dt * edgeCoefficient[bottom] * flow / (columnMass * dSigma[bottom] / g);
      let forming = false;
      if (edgeRate) for (let k = kTop; k < K; k++) { edgeRate[k] = 0.5 * (formRate[k * C + a] + formRate[k * C + b]); if (edgeRate[k] > 0) forming = true; }
      const solved = solve(u, e, E, edgeCoefficient, 1, dt, columnMass, forming ? edgeRate : null);
      if (implicitDrag) { surfaceStress[e] = edgeCoefficient[bottom] * (u[bottom * E + e] - flow); stressReady[0] = 1; }
      if (formStress) {
        let stress = 0;
        if (forming) for (let k = kTop; k < K; k++) stress += columnMass * dSigma[k] / g * edgeRate[k] * u[k * E + e];
        formStress[e] = stress;
      }
      if (!solved || !dissipation) continue;
      let loss = 0, total = 0;
      for (let k = kTop; k < K; k++) {
        const m = columnMass * dSigma[k] / g, now = u[k * E + e], change = now - before[k];
        loss += m * (before[k] * before[k] - now * now);
        share[k] = m * change * change;
      }
      if (flow) loss -= 2 * dt * edgeCoefficient[bottom] * (u[bottom * E + e] - flow) * flow;
      for (let k = kTop; k < bottom; k++) {
        const shear = u[k * E + e] - u[(k + 1) * E + e], part = dt * edgeCoefficient[k] * shear * shear;
        share[k] += part; share[k + 1] += part;
      }
      if (implicitDrag) share[bottom] += dt * edgeCoefficient[bottom] * (u[bottom * E + e] - flow) * (u[bottom * E + e] - flow);
      if (forming) for (let k = kTop; k < K; k++) share[k] += dt * columnMass * dSigma[k] / g * edgeRate[k] * u[k * E + e] * u[k * E + e];
      for (let k = kTop; k < K; k++) total += share[k];
      if (total <= 0) continue;
      for (let k = kTop; k < K; k++) dissipation[k * E + e] += loss * share[k] / (total * columnMass * dSigma[k] / g);
    }
  }

  return {
    diagnose, mixColumn, mixEdges, mixing, depth, buoyancyFlux, friction, entrainment: entrainmentVelocity, regime, cloudLayer, mixingTop, cloudTopCooling, radiativeVelocity, decoupling, kTop, turbulence, implicitDrag, seaFlow, surfaceDrag, surfaceStress, stressReady, formRate, formStress, formDrag: formOptions,
    countergradient, nonlocal, kinematicHeat, kinematicWater, velocityScale, scalarMixing, diagnoseFirst, surfaceExcess, profileHeight, stableProfile, prandtlCoefficient, momentumPrandtl,
    shared: { mixing: mixingBuffer, depth: depthBuffer, buoyancyFlux: buoyancyBuffer, friction: frictionBuffer, entrainment: entrainmentBuffer, regime: regimeBuffer, cloudLayer: cloudLayerBuffer, mixingTop: mixingTopBuffer, cloudTopCooling: coolingBuffer, radiativeVelocity: velocityBuffer, decoupling: decouplingBuffer, surfaceDrag: surfaceDragBuffer, surfaceStress: stressBuffer, ...(formDrag ? { formRate: formRateBuffer, formStress: formStressBuffer } : {}), ...(nonlocal ? { nonlocal: nonlocalBuffer, kinematicFlux: kinematicBuffer } : {}), ...(scalarMixing ? { scalarMixing: scalarBuffer } : {}) },
  };
}
