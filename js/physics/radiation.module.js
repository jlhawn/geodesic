import { LATENT_HEAT, EPSILON, R_VAPOR, saturationHumidity, liftingCondensationLevel, cloudSaturation, criticalHumidityAt, uniformCover, moistLapse, inversionStrength } from './moist.module.js';
import { VIRTUAL_FACTOR } from '../dynamics/sigmaCore.module.js';
import { createMixedLayer, dycomsLongwave } from './mixedLayer.module.js';
import { REGIME } from './boundaryLayer.module.js';
import { SEA_DRAG } from './surface.module.js';
import { longwaveTableFor, longwaveCores, LONGWAVE_CORES, LONGWAVE_CONSTANTS, GAS_MOLAR, layerPaths, planckShare } from './longwave.module.js';
import { ozoneWeights, ozoneAbove as climatologyAbove } from './ozone.module.js';
import { ozoneAbsorptivity, visibleVaporAbsorptivity, nearInfraredVaporAbsorptivity, oxygenAbsorptivity, carbonDioxideAbsorptivity, nearInfraredBands, nearInfraredShielded, NEAR_INFRARED_MOLAR, VISIBLE_VAPOR_BANDS, pressureScaling, vaporScaling, OXYGEN, OZONE_CM_ATM, STP_DEPTH, OZONE_SHARES, OZONE_COEFFICIENTS, VAPOR_STRENGTH, VISIBLE_VAPOR } from './shortwaveGases.module.js';
import { createLayered } from './layeredShortwave.module.js';
import { AEROSOL_FIELD, AEROSOL_FIELDS, AEROSOL_PHASE_SCALE, PROGNOSTIC_PHASE_SCALE, SALT_ABSORPTION_FLOOR, aerosolPhaseExponent, aerosolDropletRadius, DEFAULT_AEROSOL, WAVELENGTHS, MIXED_DEPTH, aerosolTable, streamOptics, profileFractions } from '../aerosol.module.js';
import { AEROSOL_SPECTRA } from './aerosolSpectra.module.js';
export const STEFAN_BOLTZMANN = 5.670374419e-8;
export const SOLAR_CONSTANT = 1362;
export const AXIAL_TILT = 23.44 * Math.PI / 180;
export const ECCENTRICITY = 0.0167;
export const PERIHELION = 282.9 * Math.PI / 180;
export const DEFAULT_ORBIT = 'kepler';
export const DEFAULT_SHORTWAVE = 'layered';
export const orbitOf = (options) => options?.radiation?.orbit ?? DEFAULT_ORBIT;
export const DAY = 86400;
export const YEAR = 365 * DAY;
export const REFERENCE_RESISTANCE = 70;

/*
 * The FAO-56 Penman–Monteith reference evapotranspiration (Allen et al.
 * 1998) in kg/m²/s from the surface's net radiation (W/m²), the lowest
 * air's temperature, humidity and density at surface pressure p and the
 * aerodynamic conductance (m/s), through REFERENCE_RESISTANCE s/m.
 */
export function referenceEvaporation(netRadiation, airTemperature, q, p, density, conductance, cp, latentHeat) {
  const qs = saturationHumidity(airTemperature, p), slope = qs * 4302.645 / ((airTemperature - 29.65) * (airTemperature - 29.65));
  return (slope * netRadiation + density * cp * conductance * (qs - q)) / (latentHeat * slope + cp * (1 + REFERENCE_RESISTANCE * conductance));
}

/*
 * The sun's true longitude λ and (a/r)² at model time t on the 'kepler'
 * orbit: Kepler's equation E − e sin E = M for M = M₀ + 2πt/YEAR, M₀ the
 * mean anomaly of the spring equinox (λ = 0 at t = 0), and λ = ν + PERIHELION
 * for the true anomaly ν. PERIHELION is the sun's longitude at perihelion
 * from the spring equinox, the earth's heliocentric longitude of perihelion
 * plus 180°.
 */
const EQUINOX_ANOMALY = (() => {
  const E = 2 * Math.atan2(Math.sqrt(1 - ECCENTRICITY) * Math.sin(-PERIHELION / 2), Math.sqrt(1 + ECCENTRICITY) * Math.cos(-PERIHELION / 2));
  return E - ECCENTRICITY * Math.sin(E);
})();
const SIN_TILT = Math.sin(AXIAL_TILT);

function keplerSun(t) {
  const e = ECCENTRICITY, M = EQUINOX_ANOMALY + (t % YEAR) * 2 * Math.PI / YEAR;
  let E = M + e * Math.sin(M);
  for (let n = 0; n < 4; n++) E -= (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
  const nu = 2 * Math.atan2(Math.sqrt(1 + e) * Math.sin(E / 2), Math.sqrt(1 - e) * Math.cos(E / 2)), r = 1 - e * Math.cos(E);
  return { longitude: nu + PERIHELION, distance: 1 / (r * r) };
}

/*
 * Unit vector toward the sun at model time t. t = 0 is the spring equinox
 * with the sun over the +x meridian and the sun circles westward once per
 * day. The subsolar latitude is AXIAL_TILT·sin(2πt/YEAR) on the 'circular'
 * orbit, and on the 'kepler' orbit δ with sin δ = sin(AXIAL_TILT) sin λ.
 */
export function sunDirection(t, out = new Float64Array(3), orbit = DEFAULT_ORBIT) {
  let x, z;
  if (orbit === 'kepler') {
    z = SIN_TILT * Math.sin(keplerSun(t).longitude);
    x = Math.sqrt(1 - z * z);
  } else {
    const tilt = -AXIAL_TILT * Math.sin((t % YEAR) * 2 * Math.PI / YEAR);
    x = Math.cos(tilt); z = -Math.sin(tilt);
  }
  const spin = -((t % DAY) * 2 * Math.PI / DAY);
  out[0] = x * Math.cos(spin);
  out[1] = x * Math.sin(spin);
  out[2] = z;
  return out;
}

/* (a/r)², the factor on solarConstant, the irradiance at the mean distance a: 1 on the 'circular' orbit. */
export function sunDistance(t, orbit = DEFAULT_ORBIT) {
  return orbit === 'kepler' ? keplerSun(t).distance : 1;
}

/* The model times of the sun's longitudes 0°, 90°, 180° and 270°: the spring equinox, summer solstice, autumn equinox and winter solstice. */
export function seasonTimes(orbit = DEFAULT_ORBIT) {
  return [0, 1, 2, 3].map((k) => {
    if (orbit !== 'kepler' || k === 0) return k * YEAR / 4;
    const nu = k * Math.PI / 2 - PERIHELION, E = 2 * Math.atan2(Math.sqrt(1 - ECCENTRICITY) * Math.sin(nu / 2), Math.sqrt(1 + ECCENTRICITY) * Math.cos(nu / 2));
    return ((E - ECCENTRICITY * Math.sin(E) - EQUINOX_ANOMALY) / (2 * Math.PI) % 1 + 1) % 1 * YEAR;
  });
}

/*
 * Longwave column with a slab-ocean surface and a bulk sensible heat flux.
 * With longwaveScheme 'correlated' (the default) and a humidity field the
 * clear-sky gases are the g-points of js/physics/longwave.module.js
 * (scripts/longwaveFit.mjs): water vapour lines and self continuum, CO₂
 * (`carbonDioxide`), ozone, methane (`methane`) and nitrous oxide
 * (`nitrousOxide`), volume mixing ratios of dry air (by default
 * GREENHOUSE_GASES, NOAA GML's global annual means for 2010, the model's
 * present day), the ozone the column's (below); each g-point is a gray
 * band whose layer emissivity 1 − exp(−τ) joins the cloud's,
 * 1 − (1 − ε_gas)(1 − ε_cloud), emitting
 * its share of σT⁴. Without humidity, or with 'gray', the gases are the
 * three-band gray column: a window band carrying the fraction `window` of
 * blackbody emission is transparent: the surface radiates it straight
 * to space. A vapour band whose optical depth follows Frierson et al.
 * (2006) — tau0(lat) = tauEquator + (tauPole − tauEquator) sin²lat,
 * distributed in the vertical as tau0 (f·σ + (1 − f)·σ⁴) — concentrates
 * near the surface like water vapour. A well-mixed-gas band carrying
 * `gasFraction` of the emission has the optical depth gasOpticalDepth
 * spread uniformly per unit mass, so thin high layers keep an
 * emissivity they can cool with, as CO₂'s 15 µm band lets the
 * stratosphere do. In each absorbing band every emission is either
 * absorbed on its way or leaves through the top or reaches the surface,
 * so the layer and surface energy fluxes sum exactly to absorbed solar
 * minus outgoing longwave. With vaporCoupling > 0 (m²/kg) and a
 * humidity field, the vapour band's optical depth is instead
 * vaporCoupling times each layer's water mass, so the greenhouse
 * follows the model's own humidity.
 *
 * Clouds: each layer's condensate path W gives it a gray emissivity
 * 1 − exp(−κ W) that joins every longwave band — including the window,
 * which is transparent only where there is no cloud. In the shortwave
 * the column's cloud depth τ', the sum of each layer's, reflects the beam
 * by the two-stream reflectance τ' / (τ' + 2μ), Coakley and Chýlek's
 * (1975) for conservative scattering with the upscatter fraction
 * (1 − g)/2, so that τ' is (1 − g) times the extinction optical depth τ.
 * The optics follow the phase (cloudOptics): a layer at temperature T
 * holds the liquid share (T − iceTemperature)/(liquidTemperature −
 * iceTemperature), clipped to [0, 1], all liquid above 273.15 K and all
 * ice below 235.15 K, the homogeneous freezing point: half of it is liquid
 * at −19 °C, near the −20 °C at which CALIPSO finds half of the cloud
 * tops supercooled liquid (Hu et al. 2010). Liquid: τ = 3 W/(2 ρ_w r_e) with the
 * effective radius r_e `seaDropletRadius` (11.8 µm) over sea and ice
 * sheets and `landDropletRadius` (8.5 µm) over land, the ISCCP maritime
 * and continental means of Han et al. (1994); g = 0.829 + 2.482·10⁻³ r_e
 * (Slingo 1989, 0.25–0.69 µm); κ = `diffusivity` (1.66) times
 * `liquidInfrared` (0.090361 m²/g, CAM3). Ice: r_e from Ou and Liou's
 * (1995) effective size D_e = 326.3 + 12.42 T_c + 0.197 T_c² +
 * 0.0012 T_c³ µm at the layer's T_c in °C held to [`iceFitColdest`,
 * `iceFitWarmest`] (−60 to −20 °C, their fit's range), r_e = D_e/2
 * (15.55 to 73.55 µm); τ = IWP (3.448·10⁻³ + 2.431/r_e) and
 * g = 0.7661 + 5.851·10⁻⁴ r_e (Ebert and Curry 1992, IWP in g/m², r_e in
 * µm, 0.25–0.69 µm); κ = 1.66 (0.005 + 1/r_e) m²/g (Ebert and Curry). A
 * mixed layer's τ' and κ are the shares' sums. The deck's water and the
 * cumulus are condensate of their layer like any other. Set, the gray
 * optics `cloudScattering` (m²/kg) give every cloud τ' = cloudScattering
 * × W and `cloudAbsorption` (m²/kg) κ = cloudAbsorption in their place.
 * What reaches the surface is direct beam,
 * exp(−τ'/μ) of it less the `skylight` fraction, and diffuse light, the
 * rest; the surface reflects each with its own albedo, and
 * the multiple reflections between surface and cloud base (diffuse,
 * at the mean cosine DIFFUSE_MU) are summed. The two albedos are given
 * per cell (open water or sea ice); `albedo` is the default for both.
 * Cloud water also absorbs: a cloud of path W passes on only the
 * fraction exp(−cloudSolarAbsorption × W) of what it reflects or
 * transmits, both of the beam from above and of the light the surface
 * sends back up through it — with the default 0.4 m²/kg it absorbs
 * 3.9 % at 100 g/m² and 15 % at 400 g/m² (Stephens 1978) — and what it
 * absorbs heats the cloudy layers in proportion to their water, the
 * deck's layer counting the deck's water in the overcast column.
 *
 * The beam crosses the whole column's gases before the cloud acts, so a
 * cloud shields nothing below it. With `vaporShielding` 'cloudTop' (it needs
 * solarGases 'clirad', nearInfrared 'bands' and upwardAbsorption, and under
 * cloudCover 'pdf' cloudOverlap 'exponentialRandom') the cloudy part of the column,
 * its cover outside the deck, takes one cloud top, as Lacis and Hansen (1974)
 * set a cloud inside the absorbing column: the interface above which the
 * clear sky's near-infrared absorption per layer, weighted by the cover times
 * the two-stream reflectance τ' / (τ' + 2μ) of the stack above it (cover and
 * depth as the overlap sums them down the layers), is what that reflectance at the
 * stack's full depth would shield below it. Above the top the layers absorb
 * the beam as a clear column's do and the light the cloud reflects, climbing along the
 * path 5/3; below it they absorb the light the cloud transmits, along the
 * beam's path for what it passes unscattered and along 5/3 for the rest, and
 * the light the surface reflects, climbing to the cloud's base along 5/3
 * (nearInfraredShielded). Only the stream that is not visible light passes
 * through those gases: it is solved with the albedos cut by their round trip,
 * and what they take is not reflected to space, so absorbed plus reflected
 * sunlight still makes the insolation. The visible vapor, aerosol and ozone
 * stay above the cloud, and the deck's stream and the clear-sky pass are as
 * without the option.
 *
 * With `shortwave` 'layered' (it needs solarGases 'clirad', nearInfrared 'bands', a
 * scattering atmosphere, vaporShielding 'none', no gray cloudScattering and a
 * vaporAbsorption of 1) the cloudy part of the column, its cover outside the deck,
 * is solved layer by layer in 32 near-infrared g-points and two visible slices
 * (layeredShortwave.module.js): every layer holds the slice's gases, Rayleigh
 * scattering, aerosol and cloud, and the delta-Eddington two-stream adds the layers
 * over the surface, the cloud's depth taking the four lognormal nodes of cloudColumns.
 * The column's sunlight is the sequential scheme's clear column, bit for bit, plus
 * the cover times what the cloudy region's solution adds to the clear region's: the
 * layers' heating, the surface's absorption and fluxes (kept at no less than nothing,
 * where a low sun makes the two clear regions differ by more than a thick cloud
 * leaves) and the top's reflection. Every gas meets the cloud where it stands, the
 * cloud's own absorption is the single scattering albedo of its band
 * (`cloudSolarAbsorption` does not act on it), and absorbed plus reflected sunlight
 * still makes the insolation. The deck's stream and the clear-sky pass are as
 * without the option.
 *
 * With cloudCover 'pdf' (the default) a layer's resolved cloud covers
 * the fraction f of the layer that a uniform distribution of its total
 * water q + qc, of half-width (1 − RHc) qs about the mean, holds above
 * saturation, clipped to [coverFloor, 1]: RHc is
 * `boundaryCriticalHumidity` (0.85) for a layer whose midpoint lies below
 * the boundary-layer top and `criticalHumidity` (0.8) above it, so a
 * just-saturated layer is half covered and one holding (1 − RHc) qs of
 * cloud water overcast. Under the moist physics' uniform condensation
 * (useCondensation, its `condensation` settings) such a layer instead
 * covers sqrt(q_c/b) up to 1, the cover of the condensate the moist
 * physics' distribution of half-width b = a (1 − RH_c) q_s(T_l) holds at
 * the layer's θ_l, its saturation and critical humidity (see
 * moist.module.js), and the variance cover below takes its saturation over
 * ice too where the moist physics does. Cloud under a strong inversion is stratiform and
 * uniform (the EIS cover of Wood & Bretherton reaches 1 near 11 K), so
 * where the column's estimated inversion strength, the deck's EIS of the
 * lowest layer's air, rises through `overcastInversion` (8 to 12 K) f
 * blends linearly into the f of a distribution whose half-width is also
 * at most the layer's cloud water but not below `overcastWater`
 * (5·10⁻⁵ kg/kg; null: no bound): there a saturated layer holding more
 * cloud water than that is overcast; under the uniform condensation that
 * distribution is of the saturation excess a (q_t − q_s(T_l)) at the
 * cover's saturation, its half-width at most a (1 − RH_c) q_s(T_l), RH_c
 * the moist physics' profile above the mixing top and
 * `boundaryCriticalHumidity` below. Each cell with open sea keeps that
 * share of the ramp in `stratiform`, whatever the cover, for the boundary
 * layer (0 over land and full ice, where no deck forms). Its emissivity is
 * f (1 − exp(−κ × path / f)), and the shortwave is the
 * blend, at the column's cover f̄, of the clear column and the column
 * whose cloud path lies in f̄, as the deck below blends its two columns.
 * Each layer is seen through its visibility 1 − exp(−path /
 * VISIBLE_PATH), 1 g/m². With `cloudOverlap` 'maximumRandom' the
 * layers of each run of adjacent cloudy layers overlap
 * maximally and the runs randomly: f̄ is 1 − Π(1 − f_run), f_run the
 * largest of its layers' f times their visibility; 'maximum' overlaps
 * every layer maximally, f̄ the largest over the column. With
 * 'exponentialRandom' (the default) adjacent layers overlap with
 * α = exp(−Δz/z₀) between maximum and random (Hogan and Illingworth
 * 2000), Δz the distance between their midpoints and the decorrelation
 * length z₀ = `decorrelationLength` − `decorrelationSlope` |latitude in
 * degrees| (2899 m and 27.59 m, Shonk et al. 2010, from CloudSat and
 * CALIPSO), layers apart from each other by clear layers randomly.
 * 'overcast' gives every cloudy layer the whole cell. With `cumulusCloud`
 * and the moist physics' shallow cumulus (`useCumulus`) a plume layer adds
 * its cumulus fraction times the plume's condensate to its water and
 * covers the larger of that fraction and its resolved cloud's f; it is
 * seen at least as its plume, the fraction times the visibility of the
 * plume's own path, so that its in-cloud path is the plume's however
 * small the fraction.
 *
 * With `cloudColumns` the shortwave's cloudy column is split into the
 * independent columns of that overlap (the 'pdf' cover under
 * 'exponentialRandom' only, where it is the default): a column is cloudy in a layer or not as a
 * Markov chain down the layers whose pair covers are those of
 * `overlapped`, so that its total cover is f̄ and each layer's cloud holds
 * its path in its own seen cover. The chain carries the mean and mean
 * square of the column's cloud depth τ' and the mean of its path; the
 * cloudy columns' τ' is taken as lognormal with those moments, and the
 * shortwave is the sum over four of its values (`lognormalNodes`,
 * Gauss-Hermite in its logarithm), each with its path in proportion,
 * blended with the clear column at f̄ — the independent-column
 * approximation (Cahalan et al. 1994) over the overlap's columns,
 * integrated where Räisänen et al. (2004) sample them. The deck overlaps
 * the resolved cloud at random. A column whose mean in-cloud τ' is below
 * 10⁻⁶ keeps the two-column blend and the relative variance is held to at
 * most 10⁴, so that the GPU's f32 moments of a trace of cloud stay
 * finite. `cloudSpread`, the fractional standard deviation of the water
 * inside each layer's cloud (0.75 by default with cloudColumns, else 0,
 * uniform; 0.75 ± 0.18 observed, Shonk et al. 2010; 0.6 for ice in CloudSat, Hill et al.
 * 2012), adds its variance to each layer's τ' and the deck's, and in the
 * longwave makes each cloud's transmission the mean of exp(−κ W x / f)
 * over a lognormal x of mean 1 and that spread, at the same four values.
 *
 * In the correlated longwave, `longwaveOverlap` 'exponentialRandom' (the
 * default) overlaps the cloudy layers as the shortwave's cover does: in
 * each g-point every layer is two regions, its cloud's f with emissivity
 * 1 − (1 − ε_gas)(1 − exp(−κ W/f)) and the clear rest with ε_gas, and the
 * flux leaving a region of one layer enters the regions of the next in
 * proportion to the pair's joint areas over the source region's, both
 * cloudy f_a + f_b − C with C = α max(f_a, f_b) + (1 − α)(f_a + f_b −
 * f_a f_b) and α the shortwave's (Hogan and Illingworth 2000; the
 * two-region transfer of Shonk and Hogan 2008); each layer's heating is
 * the divergence of the summed net flux. The deck's layer is one region
 * with its blended emissivity. 'random' takes each layer's mean emissivity
 * f (1 − exp(−κ W/f)), the expectation under random overlap (α = 0).
 * With `traceCloudPath` t (kg/m², null: none) a layer whose in-cloud path W/f
 * is under t enters the chain with cover W/t and the same mean emissivity,
 * so a trace of cloud water does not join the clouds around it. The cover
 * stops at TRACE_CHAIN_FLOOR (1e-6, or the chain cover it had if less),
 * below which the GPU's f32 joint covers lose it.
 *
 * With `boundaryCover` 'variance' (the default; 'pdf' keeps the cover
 * above) a cloudy layer whose midpoint lies below the moist boundary
 * layer's mixing top (`useBoundaryLayer`) covers the Gaussian share of
 * Sommeria and Deardorff (1977) and Mellor (1977) above saturation,
 * f = ½ [1 + erf(Q₁/√2)], Q₁ = s/σ_s, s = a_l (q_t − q_sl(T_l)) the
 * saturation deficit of the layer's θ_l and q_t, a_l = 1/(1 + (L/c_p)
 * dq_s/dT), and σ_s = max(`varianceFloor` q_sl, `varianceScale` l a_l
 * |∂q_t/∂z − Π (dq_s/dT) ∂θ_l/∂z|), the turbulence's spread of s from
 * its mixing length l = κ z/(1 + κ z/`mixingLength`) (z above the
 * surface; 300 m, or `stableMixingLength` 30 m over a surface whose
 * buoyancy flux, the boundary layer's of the step before, is not
 * positive), `varianceScale` 5 (above Mellor and Yamada's B2^½ of
 * 3.2; see M22) and the mean gradients to the neighbouring layers
 * inside the mixed layer; erf is Abramowitz and Stegun's 7.1.26. Such a
 * layer is half covered at s = 0 and overcast once s exceeds 2–3 σ_s,
 * and blends on the overcast ramp of the estimated inversion strength
 * into the bounded cover above as the humidity PDF does. With
 * `varianceCover` 'water' (the default; 'deficit' is the cover above)
 * the same Gaussian is placed to hold the layer's cloud water instead of
 * its mean deficit: f = ½ [1 + erf(Q/√2)] with σ_s G(Q) = q_c, G(Q) =
 * Q Φ(Q) + φ(Q) the Gaussian's condensate over σ_s (Sommeria and
 * Deardorff 1977; Bougeault 1981), solved by eight Newton steps from Q =
 * q_c/σ_s (G is convex, so they descend onto the root), as the layers
 * above cover the uniform distribution's water by sqrt(q_c/b). With
 * `buoyancyLength` c (0.53 by default; null: none) the length in a layer whose θ_v rises to
 * its neighbors (the same ones) under a buoyant surface is at most
 * c w_* / N, w_* = (B₀ h)^⅓ from the boundary layer's surface buoyancy flux
 * and depth and N the layer's buoyancy frequency, the stable limit of
 * the turbulence length (Galperin et al. 1988's 0.53 q/N, w_* standing for
 * q; Deardorff 1980's 0.76 e^½/N). The layers
 * above keep the cover above. The longwave heating of each layer
 * (W/m²) is kept in `longwave` for the
 * boundary layer's cloud-top cooling. Per cell, for the audit (this
 * engine only): `lowCover`, the overlapped cover of the layers below
 * LOW_CLOUD_PRESSURE (680 hPa) combined at random with the deck's, and
 * `lowWater`, their cloud water with the deck's share (kg/m²).
 *
 * Marine stratocumulus: over the part of a cell that is ice-free sea
 * (`openSea`, the per-cell fraction the caller passes; no deck without it)
 * a diagnostic deck covers the fraction f of the column. By default f
 * and the deck's water come from the mixed-layer model (below); with
 * mixedLayerDeck: false from an empirical fit, in which f is
 * 0.19 + 0.08 (EIS − 1) clamped to [0, 1] — 0.2 at the warm pool's EIS
 * of about 1 K, 0.67 at the south-east Pacific deck's 7 K, the 6–8 %
 * per K of Wood & Bretherton (2006) — times a ramp from 0 at a 5 °C
 * surface to 1 at 10 °C that keeps the deck off polar seas, times
 * `openSea`. EIS is their estimated inversion strength
 * LTS − Γ_θ (z_700 − z_LCL): the lower-tropospheric stability LTS is the
 * potential temperature of the layer nearest σ = 0.7 less the lowest
 * layer's, z_700 that layer's height above the lowest layer, z_LCL the
 * height of the lifting condensation level of the lowest layer's air
 * (Bolton's, as the moist physics finds it, reached along the dry
 * adiabat), and Γ_θ = g/c_p − Γ_m the potential-temperature gradient of
 * the moist adiabat at 850 hPa and the mean temperature of the two
 * layers, so EIS counts only the θ at σ = 0.7 beyond what a moist
 * adiabat from cloud base reaches. With stratusIndex 'ectei' the fit
 * takes instead the estimated cloud-top entrainment index of Kawai,
 * Koshiro & Webb (2017), ECTEI = EIS − 0.23 (L/c_p)(q_lowest − q_700)
 * with q_700 the humidity of the σ = 0.7 layer, which lowers the cover
 * where the air the deck entrains is dry. The deck fills the boundary
 * layer from z_LCL to the boundary-layer top, `mixedDepth` metres above
 * the lowest layer, and its water path is stratusScale × ½ Γ_l Δz² for
 * that thickness Δz, at most stratusWaterMax, with Γ_l the adiabatic
 * liquid-water lapse rate at cloud base. The water sits in the layer
 * nearest σ = stratusSigma and never enters qc. The deck and the clear
 * part of the column are two independent columns: every shortwave
 * quantity is the f-weighted mean of the column with and without the
 * deck's water, and the deck layer's cloud emissivity is the f-weighted
 * mean of its emissivity with and without it. `stratus: false` removes
 * the deck.
 *
 * The mixed-layer deck (mixedLayerDeck, the default) takes its cover and
 * water path from the mixed-layer model (mixedLayer.module.js, options
 * `mixedLayer`), advanced one physics step in each column from this
 * start: h the inversion height carried per cell in mlmHeight
 * (prognosticHeight, the default), held by the model's `bound` to at
 * least the boundary-layer top above the surface and at most
 * maximumHeight and the column's inversion ceiling (below), or that top
 * itself where mlmHeight is unset (0) or with prognosticHeight: false;
 * θ_l and q_t the dσ-weighted means of the air below h: with `deckSlab`
 * 'fraction' (the default) each layer below the inversion ceiling's layer
 * by the share of its height below h, so that the slab moves with h
 * continuously, and with 'midpoint' the whole of each layer whose
 * midpoint lies below h; the free troposphere with `deckReference`
 * 'interpolate' the θ_l and q_t of the first layer whose
 * midpoint lies above h moved toward the next layer up's by the share of
 * the height from the midpoint below h to that first one that lies below
 * h, so that the reference moves with h continuously and is the layer's
 * own where h sits on the midpoint below, and with 'layer' (the default)
 * that first layer's alone; the
 * subsidence w_s = −πσ̇/(ρ g) at h of the last dynamics stage, πσ̇
 * averaged with equal weights over the cell and its neighbours
 * subsidenceSmoothing times over (2; 0 to 2) at the two interfaces
 * bracketing h and interpolated between them, the surface fluxes this
 * column's bulk sensible heat and evaporation, and the longwave the
 * DYCOMS-II form (dycomsLongwave) driven by the mixed layer's own liquid
 * water. The step's h, bounded the same way,
 * goes back into mlmHeight and the cover and water path are diagnosed
 * there; where the deck does not run, mlmHeight relaxes
 * toward the boundary-layer top with the model's `relax`
 * (heightMemory, 1 day). With deckRest 'inversion' that resting height,
 * and the start of an unset one, is the inversion ceiling (below) where
 * the column has one: under cumulus the Richardson depth is the top of
 * the subcloud layer, well below the inversion that caps the cloud layer,
 * and a deck started there finds no jump; 'depth' rests it at the
 * boundary-layer top. 'regime' (the default) reads the moist boundary
 * layer's regime of the step before (`useBoundaryLayer`): a coupled
 * column rests at the boundary-layer top, which is then its cloud top; a
 * surface-driven or decoupled column whose ceiling's θ_v jump lies above
 * `cumulusCeiling` (2000 m, the interface's height above the surface), or
 * that has no ceiling, is a cumulus layer whose inversion the plumes have
 * lifted: its gate shuts (G = 0), it runs no deck and rests at the
 * boundary-layer top; any other column rests as under 'inversion', as
 * does every column without the moist boundary layer. Only h is carried: θ_l and q_t are the
 * column's again at each step, and the deck acts on the column through
 * its radiation and through the boundary layer's mixing depth, mlmTop —
 * the deck's h in the boundary layer's height coordinate (that of its
 * `depth`) where the deck ran with a carried height, 0 elsewhere (see
 * boundaryLayer.module.js).
 * The inversion ceiling keeps the deck under the column's own inversion,
 * the lowest interface whose upper layer's midpoint lies above the
 * boundary-layer top (and whose lower one's below maximumHeight) across
 * which θ_v rises by `ceilingInversion` (null, the default:
 * minimumInversion, so that a weaker jump below the regime test's does
 * not hold the deck): the ceiling is 1 m below the
 * midpoint of the layer above that interface, so that layer stays the
 * free troposphere the deck entrains. Above the lowest kilometre the
 * layers are thick enough that the free troposphere's own
 * stratification across one of them passes a 2 K test, and a deck
 * entraining under such a weak jump would deepen into it. A column with
 * no such interface has no ceiling but maximumHeight. With deckInversion
 * 'subgrid' the ceiling is instead the inversion inside a layer
 * (Grenier and Bretherton 2001, appendix C; subgridJump below), the
 * boundary layer mixes only below that layer, the deck's entrainment the
 * one exchange across it (boundaryLayer.module.js), and the layer's
 * radiative heating goes to the layer under it: all of it under a deck,
 * whose cloud-top cooling lies below the inversion (their eq. C15),
 * elsewhere the share below the inversion. The layer takes none of the
 * mixed layer's turbulent heating, so it takes none of its radiative
 * heating either. With deckCloud 'top' the deck's water sits in the
 * layer that holds its top (Wood 2012) instead of at stratusSigma.
 * With deckResolved 'above' (the default with the prognostic mixed-layer
 * deck) the boundary layer's cloud counts once: inside
 * the deck's fraction the resolved and cumulus cloud of the layer that
 * holds the deck's top and of every layer below it gives way to the
 * deck's water, in the longwave, the shortwave, the cloud heating and
 * lowWater, while 'added' lays the deck over that cloud.
 * The deck's own absorbed sunlight still sees the whole resolved column.
 * With `deckRegime` 'boundaryLayer' the regime test is instead the moist
 * boundary layer's diagnosis of the step before: a coupled
 * stratocumulus-topped layer (REGIME.COUPLED) passes, and with
 * `deckBypass` a passing column runs no mixed-layer model, so that its
 * deck is the resolved cloud at the layer's top under the cover above
 * and the gate only vetoes convection. 'inversion' (the default):
 * The regime test is the capping inversion: Δθ_v ≥ minimumInversion
 * (4 K) at the start's h. Resting at the ceiling under a 2 K test, the
 * deck's gate stood open over 0.28 of the globe and 0.21 of 10S–10N
 * three days on from eight64_day0183, trade cumulus included; under 4 K
 * over 0.15 and 0.07. A stratocumulus-topped layer also
 * needs large-scale subsidence (DYCOMS-II has 3 mm/s at 840 m), but the
 * model resolves it as a residual of a few mm/s: in the SE Pacific and
 * Peru boxes the running mean w̄_s below sinks at 1.8 and 2.1 mm/s with
 * a spread over the cells as large, so a floor on the sink turns columns
 * of the regime away on synoptic swings, while the inversion is the
 * resolved record of the subsidence that built it. The subsidence test
 * therefore only vetoes large-scale ascent, under which an inversion at
 * the boundary-layer top is transient: it passes where
 * w̄_s ≤ −stratusSubsidence, and stratusSubsidence is −1 mm/s, about
 * twice the grid-scale residual of w̄_s, so the deck is refused where
 * the mean rises faster than 1 mm/s.
 * The divergent computational mode of the hexagonal C-grid puts most of
 * the variance of one stage's πσ̇ at the neighbouring-cell scale: on the
 * day-183 N=128 state the sink at h spreads over the SE Pacific's cells
 * by 30 mm/s about a mean of 1.5, 97 % of it at that scale, and the two
 * ring passes leave 8.6 mm/s about 1.6, 12 % of it there. w̄_s is the
 * running mean of w_s, w̄_s ← w̄_s e + w_s (1 − e) with
 * e = exp(−dt/subsidenceMemory) (2 days), because the large-scale
 * subsidence that defines the regime is still a small residual of the
 * synoptic swings in w_s; it is kept per cell in mlmSubsidence, starts
 * at 0, and is saved with the state (the key `mlmSubsidence`; a state
 * saved without it starts from 0). The model's own dh/dt keeps the
 * step's w_s.
 * The deck runs where the gates have mostly passed of late: mlmGate
 * holds the running mean of the pass indicator P (1 or 0),
 * G ← G + (P − G)(1 − exp(−dt/gateMemory)) (1 day), and the deck runs
 * while G > 0.5, or G = 0.5 and P = 1; elsewhere the column has no
 * deck. A standing deck so outlives its gates by ln 2 × gateMemory
 * (17 h), a new one waits as long for them, and a column whose Δθ_v
 * hovers about 2 K keeps the state its recent majority gives it. G
 * starts at 0.5, undecided, where the first step's gates decide;
 * gateMemory: 0 makes G the instantaneous P. mlmHeight and mlmGate are
 * saved with the state (keys `mlmHeight`, `mlmGate`; a state saved
 * without them starts from 0 and 0.5) and, like mlmSubsidence, keep
 * their values in cells where no deck is diagnosed. With
 * prognosticHeight: false and gateMemory: 0 the deck is re-diagnosed at
 * each step from the boundary-layer top behind the instantaneous gates.
 * With stratusSolar (the default) the mixed layer is also heated by the
 * sunlight its cloud absorbs: its forcing `absorbedSolar(W)` is what this
 * column absorbs in the deck's layer per unit deck area under a deck of
 * water path W — the overcast column's absorption in that layer less
 * the clear column's — so the mixed layer feels exactly the power the
 * column puts into that layer. Without it the mixed layer sees no
 * sunlight; the column's radiation is the same either way.
 * The deck covers the mixed layer's cover times `openSea`, with its water
 * path (at most stratusWaterMax) in the same layer and the same
 * two-column blend; the EIS is still diagnosed. The mixed layer's cover,
 * water path and entrainment rate are kept per cell in mlmCover,
 * mlmWater and mlmEntrainment (0 where it does not run).
 *
 * Γ_l: a saturated parcel conserves q_s + q_l, so it condenses −dq_s/dz
 * per metre of ascent. With d ln q_s/dT = L/(R_v T²), d ln q_s/d ln p
 * = −1, dp/dz = −p g/(R T) and the moist lapse rate
 * Γ_m = (g/c_p)(1 + L q_s/(R T))/(1 + L² q_s/(c_p R_v T²)),
 * −dq_s/dz = q_s (L Γ_m/(R_v T²) − g/(R T)), and Γ_l is that times the
 * air density p/(R T): 2.44e-6 kg/m³ per m at 290 K and 950 hPa.
 *
 * Shortwave gases: with solarGases 'clirad' (the default) and a humidity
 * field, ozone, water vapour, O₂ and CO₂ absorb the beam by
 * js/physics/shortwaveGases.module.js (after CLIRAD-SW) along their paths
 * from the top lengthened by the magnification 35/√(1224μ² + 1) of
 * Lacis & Hansen (1974), each layer taking what its own gas adds; ozone
 * and the visible band's vapour come out of the visible part of the
 * beam, the rest out of the near infrared. With `ozone` 'afgl' (the
 * default) each layer's ozone is that of the climatology of
 * js/physics/ozone.module.js (the AFGL atmospheres by latitude and season)
 * between its interfaces' pressures; with 'idealized' the column is
 * ozoneColumn[0] + (ozoneColumn[1] − ozoneColumn[0]) sin²lat (cm-atm)
 * distributed in the vertical as the column above σ below; an
 * `ozoneProfile` of per-layer amounts replaces either, for one-column
 * use. With upwardAbsorption the visible light the surface sends out of
 * the column, and the visible light cloud and clear air reflect, also
 * cross the ozone column at 5/3, losing
 * 1 − exp(−0.0542 Ω 5/3) (the ozone coefficients of the 0.32-0.7 µm bands
 * weighted by their share), and the near-infrared light the gases'
 * absorption of the path down plus 5/3 of the column's beyond the first.
 * With nearInfrared 'bands' (the default) the near infrared's gases (water
 * vapor, O₂, CO₂ and CH₄) absorb in RRTMG_SW's bands by nearInfraredBands,
 * the reflected light climbing back through them at 5/3, and the visible
 * band's vapor takes the strength VISIBLE_VAPOR_BANDS; with 'clirad' they
 * absorb as in CLIRAD-SW.
 * Without humidity, or with 'lacisHansen', the fraction `ozoneAbsorption`
 * of the incoming beam is absorbed aloft. The ozone column follows Lacis & Hansen (1974)
 * (centred at ozoneHeight with width ozoneWidth, heights from σ with the
 * scale height) and the absorbing part of the beam decays through it
 * with the optical depth ozoneOpacity, so the heating peaks above the
 * ozone maximum as it does at the stratopause. Water vapour absorbs the
 * beam below it by the Lacis & Hansen (1974) absorptivity of the water
 * path the beam has crossed — pressure-scaled by √σ and lengthened by
 * their magnification 35/√(1224μ² + 1) — times `vaporAbsorption`, each
 * layer taking what its own vapour adds to the path above it; what is
 * left goes on to the clouds and the surface. Dry air absorbs nothing.
 *
 * Clear air scatters: the part `visibleFraction` (VISIBLE_FRACTION, the
 * share 0.4707 of CLIRAD-SW's bands 1-8 below 0.7 µm, Chou & Suarez 1999,
 * Table 3) of the beam, less what ozone takes, is split into the
 * sub-bands `rayleighBands`, [weight, depth] pairs, each with the
 * scattering depth depth × p_s / REFERENCE_PRESSURE + (1 − aerosolAsymmetry)
 * aerosolAlbedo τ_a added to the cloud's in its own two-stream,
 * conservative Rayleigh scattering with asymmetry 0 and the aerosol's
 * forward peak counted as transmitted; the rest of the beam meets the
 * cloud with the scattering depth nearInfraredRayleigh × p_s /
 * REFERENCE_PRESSURE added. The two default sub-bands, weights 0.7049 and
 * 0.2951 at depths 0.0957 and 0.5806 for a full atmosphere, follow within
 * 0.1 % over μ 0.1–1 the band-mean reflectance over a black surface that
 * scripts/rayleighReference.mjs finds for the molecular atmosphere with
 * the same two-stream at 40 wavelengths (the depths of Hansen & Travis
 * 1974, a 5778 K spectrum from 0.297 to 0.683 µm, the share 0.4407 of the
 * beam this band carries); one grey depth misses it by 10 % at both ends.
 * The near infrared's NEAR_INFRARED_RAYLEIGH, 0.0114, gives the same
 * reference's reflection of the rest of the spectrum to 0.1 % (2.0 W/m²
 * of the 25.2 of the whole spectrum over a black surface). A number for
 * rayleighDepth replaces the sub-bands by one band of that depth.
 * With aerosol 'flat', τ_a, the aerosol's mid-visible depth, is landAerosol
 * (0.12) over land and seaAerosol (0.07) over sea and ice sheets; before
 * the two-stream it absorbs 1 − exp(−(1 − aerosolAlbedo) τ_a m) of that part of the beam,
 * m the vapour's magnification, and heats each layer by its share of an
 * aerosol whose density falls off over aerosolHeight (2 km), the fraction
 * σ^(scaleHeight/aerosolHeight) of it lying above σ. With
 * upwardAbsorption (the default) the light the surface reflects out of
 * the column is absorbed on its way up: in the rest of the beam the
 * vapour takes what the path the beam crossed coming down plus 5/3 of the
 * column's pressure-scaled path absorbs beyond the first, as a share of
 * that part of the beam left after the descent, each layer what its own
 * vapour adds going up; in the visible part the aerosol takes
 * 1 − exp(−(1 − aerosolAlbedo) τ_a 5/3), heating the layers as above.
 * With `aerosol` 'mac', the default (DEFAULT_AEROSOL), the aerosol is the MACv2
 * climatology (js/aerosol.module.js, docs/aerosol-climatology.md) of the cell's
 * fine and coarse modes, in the cells' eight fields `aerosolFields`, and
 * landAerosol, seaAerosol, aerosolAlbedo, aerosolAsymmetry and aerosolHeight
 * play no part; `aerosolScale` multiplies its depths. It needs solarGases
 * 'clirad' and no vaporShielding 'cloudTop': give aerosol 'flat' for those.
 * The visible slab takes the depth, albedo and asymmetry of the visible
 * stream's mixture of the modes, and the rest of the beam meets a second slab of
 * the near-infrared stream's mixture, after the gases above the aerosol: it
 * takes 1 − exp(−(1 − ω) τ m) of the beam left there, adds (1 − g) ω τ to the
 * rest stream's scattering depth and absorbs 1 − exp(−(1 − ω) τ 5/3) of the
 * light the surface sends up. Each slab heats the layers by the profile of the
 * modes weighted by their absorption depths in its stream. The layered
 * shortwave takes each mode's depth, absorption and asymmetry in each of its
 * slices, the near infrared's too, by layer. `aerosolProfiles` holds the last column's
 * layer heights above the ground (km), mode shares of the layers and the slabs' profiles and optics.
 * The light cloud and clear air reflect leaves unabsorbed by vapour and
 * aerosol. The clear-sky
 * pass has the same scattering and absorption. `skylight` (0) sends that
 * fraction of the beam reaching the surface as diffuse light in every band.
 */
export function erf(x) {
  const t = 1 / (1 + 0.3275911 * Math.abs(x));
  const y = 1 - t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429)))) * Math.exp(-x * x);
  return x < 0 ? -y : y;
}

export const DECORRELATION_LENGTH = 2899, DECORRELATION_SLOPE = 27.59;

/*
 * The cover of the layers down to this one under exponential-random
 * overlap, from that of the layers above (`cumulative`), the layer above's
 * cover `previous`, this layer's `cover` and the overlap parameter alpha
 * between the two (Hogan and Illingworth 2000; the recursion of ecRad).
 */
export function overlapped(cumulative, previous, cover, alpha) {
  if (!(previous < 1)) return 1;
  const pair = alpha * Math.max(previous, cover) + (1 - alpha) * (previous + cover - previous * cover);
  return 1 - (1 - cumulative) * (1 - pair) / (1 - previous);
}

const COLUMN_DEPTH_FLOOR = 1e-6, COLUMN_VARIANCE_CAP = 1e4;
const HERMITE_NODES = [[-1.650680123885785, 0.08131283544724518], [-0.5246476232752903, 0.8049140900055128], [0.5246476232752903, 0.8049140900055128], [1.650680123885785, 0.08131283544724518]];

/*
 * Four values of a lognormal variable of mean 1 and relative variance
 * `variance`, with the weights that integrate a smooth function of it
 * (Gauss-Hermite in its logarithm), as [value, weight] pairs.
 */
export function lognormalNodes(variance) {
  if (!(variance > 0)) return [[1, 1]];
  const sigma = Math.sqrt(Math.log(1 + Math.max(0, variance)));
  return HERMITE_NODES.map(([x, w]) => [Math.exp(Math.SQRT2 * sigma * x - 0.5 * sigma * sigma), w / Math.sqrt(Math.PI)]);
}

export function varianceCover(deficit, spread) {
  if (!(spread > 0)) return deficit > 0 ? 1 : deficit < 0 ? 0 : 0.5;
  return 0.5 * (1 + erf(deficit / (Math.SQRT2 * spread)));
}

export function heldCover(water, spread) {
  if (!(spread > 0)) return water > 0 ? 1 : 0;
  const ratio = water / spread;
  let x = ratio;
  for (let n = 0; n < 8; n++) {
    const below = 0.5 * (1 + erf(x / Math.SQRT2));
    x = Math.max(-6, x - (x * below + Math.exp(-0.5 * x * x) * 0.3989422804014327 - ratio) / Math.max(below, 1e-30));
  }
  return 0.5 * (1 + erf(x / Math.SQRT2));
}

export function waterVaporAbsorptivity(path) {
  return 2.9 * path / (Math.pow(1 + 141.5 * path, 0.635) + 5.925 * path);
}

const DIFFUSE_MU = 0.6;
export const LOW_CLOUD_PRESSURE = 680e2;
export const STABILITY_SIGMA = 0.7;
export const DECK_CLOUD_LEVELS = 8;
export const UNDECIDED = 0.5;
export const VISIBLE_PATH = 1e-3;
export const TRACE_CHAIN_FLOOR = 1e-6;
export const REFERENCE_PRESSURE = 101325;
export const RAYLEIGH_BANDS = [[0.7049, 0.0957], [0.2951, 0.5806]], NEAR_INFRARED_RAYLEIGH = 0.0114, VISIBLE_FRACTION = 0.4707, LAND_AEROSOL = 0.12, SEA_AEROSOL = 0.07;
const DIFFUSE_PATH = 5 / 3;
export const GREENHOUSE_GASES = { carbonDioxide: 388.75e-6, methane: 1798.93e-9, nitrousOxide: 323.18e-9 };
export const OZONE_COLUMN = [0.26, 0.35];
const VISIBLE_OZONE = (OZONE_SHARES[6] * OZONE_COEFFICIENTS[6] + OZONE_SHARES[7] * OZONE_COEFFICIENTS[7]) / (OZONE_SHARES[6] + OZONE_SHARES[7]);
const SHORTWAVE_KEYS = ['absorbed', 'down', 'direct', 'reflectance', 'cloud', 'visibleEscape', 'restEscape', 'visibleReflectance'];
const SHIELD_SPLIT = ['direct', 'diffuse', 'reflected', 'escape', 'upDirect', 'upDiffuse'], UNIT_NODE = [[1, 1]];
export const SUMMED = ['absorbedSolar', 'atmosphereSolar', 'outgoingLongwave', 'insolation', 'reflectedSolar'];
export const CLEAR_SUMMED = ['clearAbsorbedSolar', 'clearOutgoingLongwave'];
const HELD_FIELDS = ['step', 'mu', 'absorbed', 'back', 'emission', 'outgoing', 'escape', 'down', 'direct', 'atmosphere', 'top', 'reflected', 'clearAbsorbed', 'clearOutgoing', 'clearEscape'];

/*
 * values[offset + i] averaged with equal weights over cell i and its
 * neighbours, `passes` times over: the value smoothCells in
 * levels.module.js gives cell i after that many passes over the field.
 */
export function ringMean(mesh, values, offset, i, passes) {
  if (passes <= 0) return values[offset + i];
  const { maxEdges, nEdgesOnCell, cellsOnCell } = mesh;
  let sum = ringMean(mesh, values, offset, i, passes - 1);
  for (let m = 0; m < nEdgesOnCell[i]; m++) sum += ringMean(mesh, values, offset, cellsOnCell[maxEdges * i + m], passes - 1);
  return sum / (nEdgesOnCell[i] + 1);
}

export function nearestLayer(sigmaMid, sigma) {
  let best = 0;
  for (let k = 1; k < sigmaMid.length; k++) if (Math.abs(sigmaMid[k] - sigma) < Math.abs(sigmaMid[best] - sigma)) best = k;
  return best;
}

export function stratusFraction(index, surfaceT) {
  return Math.min(1, Math.max(0, 0.19 + 0.08 * (index - 1))) * Math.min(1, Math.max(0, (surfaceT - 278.15) / 5));
}

export { inversionStrength };

export function entrainmentIndex(inversion, lowerQ, upperQ, cp, latentHeat = LATENT_HEAT) {
  return inversion - 0.23 * latentHeat / cp * (lowerQ - upperQ);
}

export function adiabaticWaterLapse(T, p, cp, R, g, latentHeat = LATENT_HEAT) {
  const qs = saturationHumidity(T, p), vaporR = R / EPSILON;
  const moist = moistLapse(T, qs, cp, R, g, latentHeat);
  return p / (R * T) * qs * (latentHeat * moist / (vaporR * T * T) - g / (R * T));
}

export const ICE_EC_RATIO = 1.0315;
export const ICE_EC_MAX = 130;
export const LW_ICE_SCATTERING = 1.30;

export const CLOUD_OPTICS = {
  liquidTemperature: 273.15, iceTemperature: 235.15, phaseExponent: 2.2, seaDropletRadius: 11.8, landDropletRadius: 8.5, liquidInfrared: 0.090361, diffusivity: 1.66,
  iceFitWarmest: -20, iceFitColdest: -60, iceSizeFix: false, lwIceScattering: false,
};

export function memoryLimitMismatch(radiationOptions, moistOptions) {
  for (const name of ['liquidTemperature', 'iceTemperature', 'phaseExponent']) {
    if (moistOptions[name] !== undefined && moistOptions[name] !== (radiationOptions[name] ?? CLOUD_OPTICS[name])) return name;
  }
  return null;
}

export function liquidShare(T, { liquidTemperature, iceTemperature, phaseExponent = 1 } = CLOUD_OPTICS) {
  const u = Math.min(1, Math.max(0, (T - iceTemperature) / (liquidTemperature - iceTemperature)));
  return phaseExponent === 1 ? u : 1 - Math.pow(1 - u, phaseExponent);
}

export function iceRadius(T, { iceFitWarmest = CLOUD_OPTICS.iceFitWarmest, iceFitColdest = CLOUD_OPTICS.iceFitColdest, iceSizeFix = CLOUD_OPTICS.iceSizeFix } = CLOUD_OPTICS) {
  const c = Math.min(iceFitWarmest, Math.max(iceFitColdest, T - 273.15));
  const de = 326.3 + c * (12.42 + c * (0.197 + c * 0.0012));
  return iceSizeFix ? Math.min(ICE_EC_MAX, de / ICE_EC_RATIO) : 0.5 * de;
}

/*
 * The optics of a kilogram of cloud condensate per m² at temperature T
 * (cloudOptics(T, continental, options) with the options of CLOUD_OPTICS):
 * `liquid` the liquid share, `visible` its mid-visible extinction optical
 * depth, `solar` the two-stream's depth (1 − g) of it, `infrared` its
 * longwave absorption with the diffusivity factor (all m²/kg). A `share`
 * from 0 to 1 replaces the ramp's liquid share at T.
 */
export function cloudOptics(T, continental, options = CLOUD_OPTICS, out = { liquid: 0, visible: 0, solar: 0, infrared: 0 }, share = null) {
  const liquid = share === null ? liquidShare(T, options) : share, droplet = continental ? options.landDropletRadius : options.seaDropletRadius;
  const crystal = iceRadius(T, options);
  const liquidVisible = 1500 / droplet, iceVisible = 1000 * (3.448e-3 + 2.431 / crystal);
  const iceIrScale = options.lwIceScattering ? LW_ICE_SCATTERING : 1;
  out.liquid = liquid;
  out.visible = liquid * liquidVisible + (1 - liquid) * iceVisible;
  out.solar = liquid * (1 - (0.829 + 2.482e-3 * droplet)) * liquidVisible + (1 - liquid) * (1 - (0.7661 + 5.851e-4 * crystal)) * iceVisible;
  out.infrared = options.diffusivity * 1000 * (liquid * options.liquidInfrared + (1 - liquid) * iceIrScale * (0.005 + 1 / crystal));
  return out;
}

function coreDepth(row, paths, k) {
  let s = 0;
  for (let m = 0; m < LONGWAVE_CORES.length; m++) s += row[11 + m] * paths[6 + m][k];
  return s;
}

export function createRadiation(mesh, core, {
  solarConstant = SOLAR_CONSTANT, orbit = DEFAULT_ORBIT, vaporShielding = 'none', shortwave: shortwaveScheme = DEFAULT_SHORTWAVE, albedo = 0.07, cloudAbsorption = null, cloudScattering = null, stratus = true, stratusIndex = 'eis', stratusScale = 0.15, stratusWaterMax = 0.15, stratusSigma = 0.92,
  mixedLayerDeck = true, mixedLayer: mixedLayerOptions = {}, stratusSubsidence = -1e-3, minimumInversion = 4, ceilingInversion = null, subsidenceMemory = 2 * DAY, stratusSolar = true, cloudSolarAbsorption = 0.4,
  prognosticHeight = true, deckRest = 'regime', deckReentry = true, deckSlab = 'fraction', deckReference = 'layer', deckInversion = 'grid', deckCloud = 'sigma', deckResolved = mixedLayerDeck && prognosticHeight ? 'above' : 'added', cumulusCeiling = 2500, gateMemory = DAY, subsidenceSmoothing = 2, cloudCover = 'pdf', criticalHumidity = 0.8, boundaryCriticalHumidity = 0.85, coverFloor = 0.01, overcastWater = 5e-5, overcastInversion = [8, 12], cloudOverlap = 'exponentialRandom', decorrelationLength = DECORRELATION_LENGTH, decorrelationSlope = DECORRELATION_SLOPE, cloudColumns = cloudCover === 'pdf' && cloudOverlap === 'exponentialRandom', cloudSpread = cloudColumns ? 0.75 : 0,
  boundaryCover = 'variance', varianceFloor = 0.002, varianceScale = 5, mixingLength = 300, stableMixingLength = 30, varianceCover: varianceRule = 'water', buoyancyLength = 0.53, deckRegime = 'inversion', deckBypass = false,
  cumulusCloud = true, window = 0.25, tauEquator = 5.3, tauPole = 1.325, linearFraction = 0.1, gasFraction = 0.2, gasOpticalDepth = 7,
  ozoneAbsorption = 0.03, ozoneHeight = 25e3, ozoneWidth = 5e3, ozoneOpacity = 4, scaleHeight = 7e3, vaporAbsorption = 1,
  exchangeCoefficient = SEA_DRAG, exchangeCoefficients = null, referenceCoefficients = null, surfaceLayer = false, seaHumidity = 1, gustiness = 3, virtualDensity = false, seaIceTile = null, latentHeat = LATENT_HEAT, vaporCoupling = 0.55, skylight = 0, clearSkyPass = false, buffers = null,
  longwaveScheme = 'correlated', longwaveOverlap = 'exponentialRandom', traceCloudPath = null, longwaveLines = 'voigt', solarGases = 'clirad', nearInfrared = 'bands', carbonDioxide = GREENHOUSE_GASES.carbonDioxide, methane = GREENHOUSE_GASES.methane, nitrousOxide = GREENHOUSE_GASES.nitrousOxide, ozone = 'afgl', ozoneColumn = OZONE_COLUMN, ozoneProfile = null, vaporStrength = VAPOR_STRENGTH,
  rayleighBands = RAYLEIGH_BANDS, rayleighDepth = null, nearInfraredRayleigh = NEAR_INFRARED_RAYLEIGH, upwardAbsorption = true, visibleFraction = VISIBLE_FRACTION, landAerosol = LAND_AEROSOL, seaAerosol = SEA_AEROSOL, aerosolAlbedo = 0.95, aerosolAsymmetry = 0.7, aerosolHeight = 2000, aerosol = DEFAULT_AEROSOL, aerosolScale = 1, aerosolFields = null, aerosolDmsDepth = null, marineDms = false, dmsTwomey = false, aridAerosolFix = false, land = null, iceSheet = null, longwaveTable = null,
  liquidTemperature = CLOUD_OPTICS.liquidTemperature, iceTemperature = CLOUD_OPTICS.iceTemperature, phaseExponent = CLOUD_OPTICS.phaseExponent, aerosolPhase = aerosol === 'mac' || aerosol === 'prognostic', aerosolDroplet = false, overcastFix = false, overcastIceGate = false, buoyancyLengthWind = false, deckSolarFix = false, deckFix = false, correlatedSpread = false, smoothStandDown = false, cumulusSubcolumn = false, seaDropletRadius = CLOUD_OPTICS.seaDropletRadius, landDropletRadius = CLOUD_OPTICS.landDropletRadius,
  liquidInfrared = CLOUD_OPTICS.liquidInfrared, diffusivity = CLOUD_OPTICS.diffusivity, iceFitWarmest = CLOUD_OPTICS.iceFitWarmest, iceFitColdest = CLOUD_OPTICS.iceFitColdest, iceSizeFix = CLOUD_OPTICS.iceSizeFix, lwIceScattering = CLOUD_OPTICS.lwIceScattering, radiationEvery = 1, cloudPhase = 'ramp',
} = {}) {
  const { K, C, dSigma, sigmaMid, cp, R, g, kappa, exnerLayer, exnerLower, geopotential, piSigmaDot, p0 } = core.diagnostics;
  const { thetaV } = core.arrays;
  const levels = core.levels, gasTable = longwaveTable ?? longwaveTableFor(levels, longwaveLines), cored = longwaveCores(gasTable);
  const vaporFraction = 1 - window - gasFraction;
  const opticalDepth = (lat) => tauEquator + (tauPole - tauEquator) * Math.sin(lat) ** 2;
  const tauCell = Float64Array.from({ length: C }, (_, i) => opticalDepth(mesh.latCell[i]));
  const shape = Float64Array.from({ length: K }, (_, k) => linearFraction * (levels[k + 1] - levels[k]) + (1 - linearFraction) * (levels[k + 1] ** 4 - levels[k] ** 4));
  const ozoneAbove = (sigma) => (sigma <= 0 ? 0 : (1 + Math.exp(-ozoneHeight / ozoneWidth)) / (1 + Math.exp((-scaleHeight * Math.log(sigma) - ozoneHeight) / ozoneWidth)));
  const beamLeft = (sigma) => Math.exp(-ozoneOpacity * ozoneAbove(sigma));
  const ozoneFraction = Float64Array.from({ length: K }, (_, k) => (beamLeft(levels[k]) - beamLeft(levels[k + 1])) / (1 - Math.exp(-ozoneOpacity)));
  if (orbit !== 'circular' && orbit !== 'kepler') throw new Error(`orbit must be 'circular' or 'kepler', not ${orbit}`);
  if (longwaveScheme !== 'correlated' && longwaveScheme !== 'gray') throw new Error(`longwaveScheme must be 'correlated' or 'gray', not ${longwaveScheme}`);
  if (longwaveOverlap !== 'exponentialRandom' && longwaveOverlap !== 'random') throw new Error(`longwaveOverlap must be 'exponentialRandom' or 'random', not ${longwaveOverlap}`);
  if (traceCloudPath !== null && !(Number.isFinite(traceCloudPath) && traceCloudPath > 0 && traceCloudPath <= VISIBLE_PATH)) throw new Error(`traceCloudPath must be null or an in-cloud water path above 0 and at most ${VISIBLE_PATH} kg/m², not ${traceCloudPath}`);
  if (solarGases !== 'clirad' && solarGases !== 'lacisHansen') throw new Error(`solarGases must be 'clirad' or 'lacisHansen', not ${solarGases}`);
  if (nearInfrared !== 'clirad' && nearInfrared !== 'bands') throw new Error(`nearInfrared must be 'clirad' or 'bands', not ${nearInfrared}`);
  if (ozone !== 'afgl' && ozone !== 'idealized') throw new Error(`ozone must be 'afgl' or 'idealized', not ${ozone}`);
  if (ozoneProfile && ozoneProfile.length !== K) throw new Error(`ozoneProfile must give one ozone amount per layer, ${K}, not ${ozoneProfile.length}`);
  const ozoneShare = Float64Array.from({ length: K }, (_, k) => ozoneAbove(levels[k + 1]) - ozoneAbove(levels[k]));
  const ozoneCell = Float64Array.from({ length: C }, (_, i) => ozoneColumn[0] + (ozoneColumn[1] - ozoneColumn[0]) * Math.sin(mesh.latCell[i]) ** 2);
  const wellMixed = [carbonDioxide * GAS_MOLAR.co2 / GAS_MOLAR.air, methane * GAS_MOLAR.ch4 / GAS_MOLAR.air, nitrousOxide * GAS_MOLAR.n2o / GAS_MOLAR.air];
  const layerOzone = new Float64Array(K), paths = Array.from({ length: 6 + (cored ? LONGWAVE_CORES.length : 0) }, () => new Float64Array(K)), pathRow = new Float64Array(6 + LONGWAVE_CORES.length);
  const gasEmissivityG = new Float64Array(K), totalEmissivity = new Float64Array(K), planck = new Float64Array(K);
  const chained = longwaveOverlap === 'exponentialRandom';
  const chainCover = new Float64Array(K), chainCloud = new Float64Array(K), chainOutside = new Float64Array(K), clearShareInverse = new Float64Array(K), cloudShareInverse = new Float64Array(K);
  const joint = Array.from({ length: 4 }, () => new Float64Array(K)), leavingUp = new Float64Array(K), leavingDown = new Float64Array(K);
  const ozoneTaken = new Float64Array(K), visibleVaporTaken = new Float64Array(K), nearInfraredTaken = new Float64Array(K), upwardOzone = new Float64Array(K);
  const gasSplit = { vapour: 0, oxygen: 0, co2: 0, methane: 0 };
  const bands = nearInfrared === 'bands', visibleStrength = bands ? VISIBLE_VAPOR_BANDS : vaporStrength;
  const bandAir = { K, vapour: new Float64Array(K), dry: new Float64Array(K), p: new Float64Array(K), T: new Float64Array(K), e: new Float64Array(K) };
  const bandMixing = { co2: carbonDioxide * NEAR_INFRARED_MOLAR.co2, ch4: methane * NEAR_INFRARED_MOLAR.ch4, o2: OXYGEN.mixingRatio * NEAR_INFRARED_MOLAR.o2 };
  const bandUpward = new Float64Array(K), bandSplit = { h2o: 0, co2: 0, ch4: 0, o2: 0 };
  let bandLoss = 0;
  const shieldLoss = new Float64Array(K), shieldedGas = { down: new Float64Array(K), up: new Float64Array(K), climb: new Float64Array(K) };
  const shield = { active: false, top: K, scale: 1, directDown: 0, diffuseDown: 0, directUp: 0, diffuseUp: 0, reflected: 0, escape: 0, direct: 0, diffuse: 0, upDirect: 0, upDiffuse: 0 };
  const restStream = { absorbed: 0, down: 0, direct: 0, reflectance: 0, cloud: 0 }, cloudSplit = { direct: 0, diffuse: 0, reflected: 0, escape: 0, upDirect: 0, upDiffuse: 0 };
  const rayleigh = rayleighDepth !== null ? [[1, rayleighDepth]] : rayleighBands;
  if (!(rayleigh.length >= 1 && rayleigh.length <= 3 && Math.abs(rayleigh.reduce((s, [w]) => s + w, 0) - 1) < 1e-9 && rayleigh.every(([w, tau]) => w > 0 && tau >= 0))) throw new Error(`rayleighBands must be one to three [weight, depth] pairs whose weights sum to 1, not ${JSON.stringify(rayleigh)}`);
  const scatters = rayleigh.some(([, tau]) => tau > 0) || nearInfraredRayleigh > 0 || landAerosol > 0 || seaAerosol > 0 || aerosol === 'mac' || aerosol === 'prognostic';
  const aerosolCell = Float64Array.from({ length: C }, (_, i) => (land && land[i] && !(iceSheet && iceSheet[i]) ? landAerosol : seaAerosol));
  const aerosolFraction = Float64Array.from({ length: K }, (_, k) => levels[k + 1] ** (scaleHeight / aerosolHeight) - levels[k] ** (scaleHeight / aerosolHeight));
  const light = { share: 0, pressure: 0, aerosol: 0, aerosolN: 0 }, visibleLight = { absorbed: 0, down: 0, direct: 0, reflectance: 0, cloud: 0 };
  const upwardVapor = new Float64Array(K);
  const emissivity = new Float64Array(K);
  const cloudEmissivity = new Float64Array(K);
  const layerCover = new Float64Array(K).fill(1);
  const cuWaterLayer = new Float64Array(K), cuCoverLayer = new Float64Array(K);
  const cuSky = { absorbed: 0, down: 0, direct: 0, reflectance: 0, cloud: 0, visibleEscape: 0, restEscape: 0, visibleReflectance: 0 };
  let cumulusCover = null, cumulusWater = null, condensing = null;
  const saturated = { qs: 0, slope: 0, liquid: 1 };
  const clearSky = { absorbed: 0, down: 0, direct: 0, reflectance: 0, cloud: 0, visibleEscape: 0, restEscape: 0, visibleReflectance: 0 };
  const vaporEmissivity = new Float64Array(K);
  const mixedEmissivity = new Float64Array(K);
  const surfaceFlux = new Float64Array(C), surfaceDirect = new Float64Array(C);
  const outgoingBuffer = buffers && buffers.outgoing ? buffers.outgoing : new SharedArrayBuffer(8 * C);
  const shortwaveBuffer = buffers && buffers.surfaceShortwave ? buffers.surfaceShortwave : new SharedArrayBuffer(8 * C);
  const outgoing = new Float64Array(outgoingBuffer), surfaceShortwave = new Float64Array(shortwaveBuffer);
  const solarBuffer = buffers && buffers.surfaceSolar ? buffers.surfaceSolar : new SharedArrayBuffer(8 * C), surfaceSolar = new Float64Array(solarBuffer);
  const evaporationBuffer = buffers && buffers.evaporation ? buffers.evaporation : new SharedArrayBuffer(8 * C);
  const evaporation = new Float64Array(evaporationBuffer), potentialEvaporation = new Float64Array(C);
  const sensibleBuffer = buffers && buffers.sensibleHeat ? buffers.sensibleHeat : new SharedArrayBuffer(8 * C), sensibleHeat = new Float64Array(sensibleBuffer);
  const surfaceBuoyancyBuffer = buffers && buffers.surfaceBuoyancy ? buffers.surfaceBuoyancy : new SharedArrayBuffer(8 * C);
  const surfaceBuoyancy = new Float64Array(surfaceBuoyancyBuffer);
  const stratusBuffer = buffers && buffers.stratus ? buffers.stratus : new SharedArrayBuffer(8 * C);
  const stratusPath = new Float64Array(stratusBuffer);
  const coverBuffer = buffers && buffers.stratusFraction ? buffers.stratusFraction : new SharedArrayBuffer(8 * C);
  const stratusCover = new Float64Array(coverBuffer);
  const indexBuffer = buffers && buffers.stabilityIndex ? buffers.stabilityIndex : new SharedArrayBuffer(8 * C);
  const stabilityIndex = new Float64Array(indexBuffer);
  const mlmCoverBuffer = buffers && buffers.mlmCover ? buffers.mlmCover : new SharedArrayBuffer(8 * C);
  const mlmWaterBuffer = buffers && buffers.mlmWater ? buffers.mlmWater : new SharedArrayBuffer(8 * C);
  const mlmEntrainmentBuffer = buffers && buffers.mlmEntrainment ? buffers.mlmEntrainment : new SharedArrayBuffer(8 * C);
  const mlmSubsidenceBuffer = buffers && buffers.mlmSubsidence ? buffers.mlmSubsidence : new SharedArrayBuffer(8 * C);
  const mlmHeightBuffer = buffers && buffers.mlmHeight ? buffers.mlmHeight : new SharedArrayBuffer(8 * C);
  const mlmGateBuffer = buffers && buffers.mlmGate ? buffers.mlmGate : new SharedArrayBuffer(8 * C);
  const mlmTopBuffer = buffers && buffers.mlmTop ? buffers.mlmTop : new SharedArrayBuffer(8 * C);
  const mlmLayerBuffer = buffers && buffers.mlmLayer ? buffers.mlmLayer : new SharedArrayBuffer(8 * C);
  const mlmShareBuffer = buffers && buffers.mlmShare ? buffers.mlmShare : new SharedArrayBuffer(8 * C);
  const deckLayerBuffer = buffers && buffers.deckLayer ? buffers.deckLayer : new SharedArrayBuffer(8 * C);
  const deckFromBuffer = buffers && buffers.deckFrom ? buffers.deckFrom : new SharedArrayBuffer(8 * C);
  const mlmCover = new Float64Array(mlmCoverBuffer), mlmWater = new Float64Array(mlmWaterBuffer), mlmEntrainment = new Float64Array(mlmEntrainmentBuffer), mlmSubsidence = new Float64Array(mlmSubsidenceBuffer);
  const mlmHeight = new Float64Array(mlmHeightBuffer), mlmGate = new Float64Array(mlmGateBuffer), mlmTop = new Float64Array(mlmTopBuffer);
  const mlmLayer = new Float64Array(mlmLayerBuffer), mlmShare = new Float64Array(mlmShareBuffer), deckLayer = new Float64Array(deckLayerBuffer), deckFrom = new Float64Array(deckFromBuffer);
  const stratiformBuffer = buffers && buffers.stratiform ? buffers.stratiform : new SharedArrayBuffer(8 * C);
  const stratiformShare = new Float64Array(stratiformBuffer);
  const summedBuffers = Object.fromEntries([...SUMMED, ...CLEAR_SUMMED].map((name) => [name, buffers && buffers.summed && buffers.summed[name] ? buffers.summed[name] : new SharedArrayBuffer(8 * C)]));
  const summed = Object.fromEntries([...SUMMED, ...CLEAR_SUMMED].map((name) => [name, new Float64Array(summedBuffers[name])]));
  const meanAbsorbedSolar = new Float64Array(C), meanOutgoingLongwave = new Float64Array(C), meanPlanetaryAlbedo = new Float64Array(C);
  const meanShortwaveCloudEffect = new Float64Array(C), meanLongwaveCloudEffect = new Float64Array(C);
  if (!(buffers && buffers.mlmGate)) mlmGate.fill(UNDECIDED);
  const shadow = mixedLayerDeck ? createMixedLayer({ cp, R, g, latentHeat, referencePressure: p0, cloudLevels: DECK_CLOUD_LEVELS, ...mixedLayerOptions }) : null;
  const shadowLongwave = dycomsLongwave();
  if (stratusIndex !== 'eis' && stratusIndex !== 'ectei') throw new Error(`stratusIndex must be 'eis' or 'ectei', not ${stratusIndex}`);
  if (cloudOverlap !== 'maximum' && cloudOverlap !== 'maximumRandom' && cloudOverlap !== 'exponentialRandom') throw new Error(`cloudOverlap must be 'maximum', 'maximumRandom' or 'exponentialRandom', not ${cloudOverlap}`);
  const exponential = cloudOverlap === 'exponentialRandom';
  if (cloudColumns && !(exponential && cloudCover === 'pdf')) throw new Error(`cloudColumns needs cloudCover 'pdf' and cloudOverlap 'exponentialRandom', not ${cloudCover} and ${cloudOverlap}`);
  if (vaporShielding !== 'none' && vaporShielding !== 'cloudTop') throw new Error(`vaporShielding must be 'none' or 'cloudTop', not ${vaporShielding}`);
  if (aerosol !== 'flat' && aerosol !== 'mac' && aerosol !== 'prognostic') throw new Error(`aerosol must be 'flat', 'mac' or 'prognostic', not ${aerosol}`);
  if (!(aerosolScale >= 0 && aerosolScale < Infinity)) throw new Error(`aerosolScale must be a factor of the aerosol's depth, 0 or more, not ${aerosolScale}`);
  const mac = aerosol === 'mac' || aerosol === 'prognostic';
  if (mac && solarGases !== 'clirad') throw new Error(`aerosol 'mac' needs solarGases 'clirad', not ${solarGases}: give aerosol: 'flat' to use it`);
  if (mac && vaporShielding === 'cloudTop') throw new Error(`aerosol 'mac' does not run with vaporShielding 'cloudTop': give aerosol: 'flat' to use it`);
  if (mac && aerosolFields && aerosolFields.length !== AEROSOL_FIELDS * C) throw new Error(`aerosolFields must hold ${AEROSOL_FIELDS} fields of the ${C} cells, not ${aerosolFields.length} values`);
  const shielding = vaporShielding === 'cloudTop';
  if (shielding && !(solarGases === 'clirad' && bands && upwardAbsorption && scatters && (cloudCover !== 'pdf' || exponential))) throw new Error(`vaporShielding 'cloudTop' needs solarGases 'clirad', nearInfrared 'bands', upwardAbsorption, Rayleigh scattering or aerosol and, under cloudCover 'pdf', cloudOverlap 'exponentialRandom'`);
  if (!(cloudSpread >= 0) || (cloudSpread > 0 && !cloudColumns)) throw new Error(`cloudSpread must be a fractional standard deviation of at least 0, and needs cloudColumns, not ${cloudSpread}`);
  const spreadNodes = lognormalNodes(cloudSpread * cloudSpread);
  const decorrelation = Float64Array.from({ length: C }, (_, i) => decorrelationLength - decorrelationSlope * Math.abs(mesh.latCell[i]) * 180 / Math.PI);
  if (!(overcastInversion?.[1] > overcastInversion?.[0])) throw new Error(`overcastInversion must rise from its first to its second EIS, not ${overcastInversion}`);
  if (![0, 1, 2].includes(subsidenceSmoothing)) throw new Error(`subsidenceSmoothing must be 0, 1 or 2, not ${subsidenceSmoothing}`);
  if (deckRest !== 'depth' && deckRest !== 'inversion' && deckRest !== 'regime') throw new Error(`deckRest must be 'depth', 'inversion' or 'regime', not ${deckRest}`);
  if (typeof deckReentry !== 'boolean') throw new Error(`deckReentry is true or false, not ${deckReentry}`);
  if (deckSlab !== 'fraction' && deckSlab !== 'midpoint') throw new Error(`deckSlab must be 'fraction' or 'midpoint', not ${deckSlab}`);
  const fractionalSlab = deckSlab === 'fraction';
  if (deckReference !== 'interpolate' && deckReference !== 'layer') throw new Error(`deckReference must be 'interpolate' or 'layer', not ${deckReference}`);
  const interpolatedReference = deckReference === 'interpolate';
  if (deckInversion !== 'grid' && deckInversion !== 'subgrid') throw new Error(`deckInversion must be 'grid' or 'subgrid', not ${deckInversion}`);
  if (deckCloud !== 'sigma' && deckCloud !== 'top') throw new Error(`deckCloud must be 'sigma' or 'top', not ${deckCloud}`);
  const subgridInversion = deckInversion === 'subgrid', deckAtTop = deckCloud === 'top';
  if (subgridInversion && !(mixedLayerDeck && prognosticHeight)) throw new Error(`deckInversion 'subgrid' needs the mixed-layer deck with its prognostic height`);
  if (deckAtTop && !mixedLayerDeck) throw new Error(`deckCloud 'top' needs the mixed-layer deck`);
  if (deckResolved !== 'added' && deckResolved !== 'above') throw new Error(`deckResolved must be 'added' or 'above', not ${deckResolved}`);
  const countOnce = deckResolved === 'above';
  if (countOnce && !(mixedLayerDeck && prognosticHeight)) throw new Error(`deckResolved 'above' needs the mixed-layer deck with its prognostic height`);
  if (boundaryCover !== 'variance' && boundaryCover !== 'pdf') throw new Error(`boundaryCover must be 'variance' or 'pdf', not ${boundaryCover}`);
  if (varianceRule !== 'deficit' && varianceRule !== 'water') throw new Error(`varianceCover must be 'deficit' or 'water', not ${varianceRule}`);
  if (buoyancyLength !== null && !(buoyancyLength > 0 && buoyancyLength < Infinity)) throw new Error(`buoyancyLength must be null or a coefficient above 0, not ${buoyancyLength}`);
  if (deckRegime !== 'inversion' && deckRegime !== 'boundaryLayer') throw new Error(`deckRegime must be 'inversion' or 'boundaryLayer', not ${deckRegime}`);
  const longwaveBuffer = buffers && buffers.longwave ? buffers.longwave : new SharedArrayBuffer(8 * K * C);
  const longwave = new Float64Array(longwaveBuffer), beforeBands = new Float64Array(K);
  if (!(Number.isInteger(radiationEvery) && radiationEvery >= 1)) throw new Error(`radiationEvery must be a whole number of steps, 1 or more, not ${radiationEvery}`);
  const holding = radiationEvery > 1, heldLength = HELD_FIELDS.length * C + 2 * K * C;
  const heldBuffer = holding ? (buffers && buffers.held ? buffers.held : new SharedArrayBuffer(8 * heldLength)) : null;
  const held = holding ? Object.fromEntries(HELD_FIELDS.map((name, n) => [name, new Float64Array(heldBuffer, 8 * n * C, C)])) : null;
  if (holding) {
    held.shortwave = new Float64Array(heldBuffer, 8 * HELD_FIELDS.length * C, K * C);
    held.share = new Float64Array(heldBuffer, 8 * (HELD_FIELDS.length + K) * C, K * C);
    if (!(buffers && buffers.held)) held.step.fill(-1);
  }
  const liftShare = new Float64Array(K), callSun = [], callSunlight = { beam: 0, mu: 0 };
  let now = 0, callKey = null;
  let boundaryRegime = null, boundaryTop = null, boundaryBuoyancy = null, boundaryFriction = null;
  const lowCover = new Float64Array(C), lowWater = new Float64Array(C);
  const ceilingJump = ceilingInversion ?? minimumInversion;
  const entraining = stratusIndex === 'ectei';
  const stratusLayer = nearestLayer(sigmaMid, stratusSigma), stabilityLayer = nearestLayer(sigmaMid, STABILITY_SIGMA);
  const gasEmissivity = Float64Array.from({ length: K }, (_, k) => 1 - Math.exp(-gasOpticalDepth * (levels[k + 1] - levels[k])));
  const temperature = new Float64Array(K);
  if (typeof aerosolPhase !== 'boolean') throw new Error(`aerosolPhase is true or false, not ${aerosolPhase}`);
  if (aerosolPhase && !mac) throw new Error("aerosolPhase needs aerosol 'mac'");
  if (typeof aerosolDroplet !== 'boolean') throw new Error(`aerosolDroplet is true or false, not ${aerosolDroplet}`);
  if (aerosolDroplet && !mac) throw new Error("aerosolDroplet needs aerosol 'mac' or 'prognostic'");
  if (typeof marineDms !== 'boolean') throw new Error(`marineDms is true or false, not ${marineDms}`);
  if (marineDms && aerosol !== 'prognostic') throw new Error("marineDms needs aerosol 'prognostic'");
  if (typeof dmsTwomey !== 'boolean') throw new Error(`dmsTwomey is true or false, not ${dmsTwomey}`);
  if (dmsTwomey && (!aerosolDroplet || !marineDms)) throw new Error('dmsTwomey needs aerosolDroplet and marineDms');
  if (typeof aridAerosolFix !== 'boolean') throw new Error(`aridAerosolFix is true or false, not ${aridAerosolFix}`);
  if (aridAerosolFix && aerosol !== 'prognostic') throw new Error("aridAerosolFix needs aerosol 'prognostic'");
  for (const [name, flag] of [['overcastFix', overcastFix], ['overcastIceGate', overcastIceGate], ['buoyancyLengthWind', buoyancyLengthWind], ['deckSolarFix', deckSolarFix], ['deckFix', deckFix], ['correlatedSpread', correlatedSpread], ['iceSizeFix', iceSizeFix], ['lwIceScattering', lwIceScattering]]) {
    if (typeof flag !== 'boolean') throw new Error(`${name} is true or false, not ${flag}`);
  }
  if (!(phaseExponent > 0 && Number.isFinite(phaseExponent))) throw new Error(`phaseExponent must be a positive finite number, not ${phaseExponent}`);
  const inpScale = aerosol === 'prognostic' ? PROGNOSTIC_PHASE_SCALE : AEROSOL_PHASE_SCALE, inpSaltFloor = aerosol === 'prognostic' ? SALT_ABSORPTION_FLOOR : 0;
  const optics = { liquidTemperature, iceTemperature, phaseExponent, seaDropletRadius, landDropletRadius, liquidInfrared, diffusivity, iceFitWarmest, iceFitColdest, iceSizeFix, lwIceScattering };
  const graySolar = cloudScattering !== null, grayInfrared = cloudAbsorption !== null;
  if (cloudPhase !== 'ramp' && cloudPhase !== 'memory') throw new Error(`cloudPhase must be 'ramp' or 'memory', not ${cloudPhase}`);
  const memory = cloudPhase === 'memory';
  if (memory && (graySolar || grayInfrared)) throw new Error("cloudPhase 'memory' needs the optics of cloudOptics, not a gray cloudScattering or cloudAbsorption");
  let cloudIce = null;
  const rampSolar = new Float64Array(K), rampInfrared = new Float64Array(K);
  if (shortwaveScheme !== 'sequential' && shortwaveScheme !== 'layered') throw new Error(`shortwave must be 'sequential' or 'layered', not ${shortwaveScheme}`);
  const layering = shortwaveScheme === 'layered';
  if (layering && !(solarGases === 'clirad' && bands && scatters && !shielding && !graySolar && vaporAbsorption === 1)) throw new Error(`shortwave 'layered' needs solarGases 'clirad', nearInfrared 'bands', Rayleigh scattering or aerosol, vaporShielding 'none', no gray cloudScattering and vaporAbsorption 1`);
  const layered = layering ? createLayered(K, { rayleighBands: rayleigh, nearInfraredScale: nearInfraredRayleigh / NEAR_INFRARED_RAYLEIGH, visibleVaporStrength: visibleStrength, visibleVaporCoefficient: VISIBLE_VAPOR.coefficient, aerosolAlbedo, aerosolAsymmetry }) : null;
  const layerLiquid = new Float64Array(K), layerIceRadius = new Float64Array(K), layeredVaporPath = new Float64Array(K), layeredHeat = new Float64Array(K), cloudyLayers = new Int32Array(K);
  const layeredStep = { active: false, surface: 0, reflected: 0, down: 0, direct: 0 };
  const continental = Uint8Array.from({ length: C }, (_, i) => (land && land[i] && !(iceSheet && iceSheet[i]) ? 1 : 0));
  const solarDepth = new Float64Array(K), infrared = new Float64Array(K), layerOptics = { liquid: 0, visible: 0, solar: 0, infrared: 0 };
  let cloudMask = null;
  const cloudWater = new Float64Array(K);
  const layeredCloud = { cover: 1, count: 0, layers: cloudyLayers, water: cloudWater, liquid: layerLiquid, reIce: layerIceRadius, reLiquid: 0, nodes: UNIT_NODE };
  const layeredColumn = { airmass: 0, air: bandAir, mixing: bandMixing, dSigma, pressureScale: 0, ozone: layerOzone, vaporPath: layeredVaporPath, aerosol: 0, aerosolFraction, aerosolLayers: null, surfaceAlbedo: 0, diffuseAlbedo: 0, cloud: layeredCloud };
  const aboveCover = new Float64Array(K), aboveDepth = new Float64Array(K), aboveSquare = new Float64Array(K), aboveColumn = new Float64Array(K), abovePath = new Float64Array(K), aboveSolar = new Float64Array(K);
  const vaporTaken = new Float64Array(K);
  const emitted = new Float64Array(K);
  const netFlux = new Float64Array(K);
  const sun = new Float64Array([1, 0, 0]), ozoneWeight = new Float64Array(5);
  let yearFraction = 0, distance = 1, strength = solarConstant;
  const budget = { absorbedSolar: 0, atmosphereSolar: 0, aerosolSolar: 0, outgoingLongwave: 0, clearAbsorbedSolar: 0, clearOutgoingLongwave: 0, sensibleHeat: 0, evaporation: 0, surfaceBuoyancy: 0, surfaceFlux: 0, insolation: 0, reflectedSolar: 0, cloudReflectance: 0, cloudCover: 0, cloudSolar: 0, stratus: 0, stratusFraction: 0, stabilityIndex: NaN, mlmCover: 0, mlmWater: 0, mlmEntrainment: 0, mlmSolar: 0, mlmTop: 0, mlmThetaL: NaN, mlmTotalWater: NaN, mlmThetaLAbove: NaN, mlmTotalWaterAbove: NaN, stratiform: 0, ozoneSolar: 0, vaporSolar: 0, oxygenSolar: 0, carbonDioxideSolar: 0, methaneSolar: 0, upwardGasSolar: 0, shieldedGasSolar: 0, downwardLongwave: 0, clearSurfaceSolar: 0, layeredClearAbsorbed: NaN, layeredClearSurface: NaN };
  const sky = { absorbed: 0, down: 0, direct: 0, reflectance: 0, cloud: 0, visibleEscape: 0, restEscape: 0, visibleReflectance: 0 }, decked = { ...sky }, probe = { ...sky }, columnLight = { ...sky };
  const deckLight = { incident: 0, mu: 0, direct: 0, diffuse: 0, path: 0, depth: 0, layer: 0, clear: 0, rate: 0, unit: 0 };
  const jump = { layer: -1, share: 0, height: 0, thetaL: 0, qt: 0 };

  const macFields = mac ? aerosolFields ?? new Float32Array(AEROSOL_FIELDS * C) : null;
  const macOptics = aerosolTable(), macTau = [0, 0], macX = [0, 0], macG = [0, 0], macWeights = new Float64Array(WAVELENGTHS), macBandIndex = new Map(AEROSOL_SPECTRA.bands.map((band, n) => [band, n]));
  const macHeights = new Float64Array(K), macFine = new Float64Array(K), macCoarse = new Float64Array(K), macProfileV = new Float64Array(K), macProfileN = new Float64Array(K), profileV = mac ? macProfileV : aerosolFraction;

  function prepareAerosol(i) {
    for (let m = 0; m < 2; m++) {
      macTau[m] = aerosolScale * macFields[(AEROSOL_FIELD.fineDepth + m) * C + i];
      macX[m] = macFields[(AEROSOL_FIELD.fineAbsorption + m) * C + i];
      macG[m] = macFields[(AEROSOL_FIELD.fineAsymmetry + m) * C + i];
    }
    streamOptics(macTau, macX, macG, macOptics);
    const bottom = (K - 1) * C + i, surface = geopotential[bottom] - cp * thetaV[bottom] * (exnerLower[bottom] - exnerLayer[bottom]);
    for (let k = 0; k < K; k++) macHeights[k] = (geopotential[k * C + i] - surface) / (1000 * g);
    profileFractions(macFields[AEROSOL_FIELD.fineHeight * C + i], MIXED_DEPTH[0], macHeights, macFine);
    profileFractions(macFields[AEROSOL_FIELD.coarseHeight * C + i], MIXED_DEPTH[1], macHeights, macCoarse);
    for (let k = 0; k < K; k++) {
      macProfileV[k] = macOptics.fineV * macFine[k] + (1 - macOptics.fineV) * macCoarse[k];
      macProfileN[k] = macOptics.fineN * macFine[k] + (1 - macOptics.fineN) * macCoarse[k];
    }
  }

  function darkAerosol() {
    macOptics.tauV = 0; macOptics.omegaV = 1; macOptics.gV = 0;
    macOptics.tauN = 0; macOptics.omegaN = 1; macOptics.gN = 0;
  }

  function flatAerosol(i) {
    darkAerosol();
    macOptics.tauV = aerosolCell[i]; macOptics.omegaV = aerosolAlbedo; macOptics.gV = aerosolAsymmetry;
    macProfileV.set(aerosolFraction);
  }

  // Fills out.tau, abs, sca and gs [k] with a slice's aerosol in each layer, the wavelengths weighted by `weights`.
  function aerosolLayersOf(weights, out) {
    let q0 = 0, a0 = 0, s0 = 0, p0 = 0, q1 = 0, a1 = 0, s1 = 0, p1 = 0;
    for (let b = 0; b < WAVELENGTHS; b++) {
      const w = weights[b];
      if (!(w > 0)) continue;
      const t0 = w * macOptics.tau[b], x0 = macOptics.x[b], t1 = w * macOptics.tau[WAVELENGTHS + b], x1 = macOptics.x[WAVELENGTHS + b];
      q0 += t0; a0 += t0 * x0; s0 += t0 * (1 - x0); p0 += t0 * (1 - x0) * macOptics.g[b];
      q1 += t1; a1 += t1 * x1; s1 += t1 * (1 - x1); p1 += t1 * (1 - x1) * macOptics.g[WAVELENGTHS + b];
    }
    for (let k = 0; k < K; k++) {
      out.tau[k] = q0 * macFine[k] + q1 * macCoarse[k]; out.abs[k] = a0 * macFine[k] + a1 * macCoarse[k];
      out.sca[k] = s0 * macFine[k] + s1 * macCoarse[k]; out.gs[k] = p0 * macFine[k] + p1 * macCoarse[k];
    }
    return out;
  }
  const macLayers = mac ? {
    visible: (out) => aerosolLayersOf(AEROSOL_SPECTRA.slices, out),
    band: (band, out) => { macWeights.fill(0); macWeights[macBandIndex.get(band)] = 1; return aerosolLayersOf(macWeights, out); },
  } : null;

  function setTime(t) {
    now = t;
    sunDirection(t, sun, orbit);
    distance = sunDistance(t, orbit);
    strength = solarConstant * distance;
    yearFraction = (t % YEAR) / YEAR;
  }

  function cosZenith(i) {
    return Math.max(0, mesh.xCell[3 * i] * sun[0] + mesh.xCell[3 * i + 1] * sun[1] + mesh.xCell[3 * i + 2] * sun[2]);
  }

  function insolation(i) {
    return strength * cosZenith(i);
  }

  /*
   * The cosine of the zenith angle a full call takes when radiationEvery
   * holds its fluxes: over the steps the call covers (to the next step
   * whose number is a multiple of radiationEvery) the mean of the
   * positive cosines weighted by themselves, Σμ²/Σμ, so that a cell whose
   * sun rises between calls has sunlight to scale, as with Hogan and
   * Hirahara's (2016) mean over the sunlit part of the interval, and the
   * scaled sunlight's first-order error in the zenith angle averages out
   * over the interval; 0 where the sun stays down. The sun turns westward
   * 2π dt/DAY per step at the call's declination.
   */
  function callCosZenith(i, dt) {
    const index = Math.round(now / dt), key = `${now}/${dt}`;
    if (key !== callKey) {
      callKey = key;
      callSun.length = 0;
      for (let n = 0; n < radiationEvery - index % radiationEvery; n++) {
        const turn = n * 2 * Math.PI * dt / DAY, c = Math.cos(turn), s = Math.sin(turn);
        callSun.push([sun[0] * c + sun[1] * s, sun[1] * c - sun[0] * s, sun[2]]);
      }
    }
    let shone = 0, weighted = 0;
    for (const [x, y, z] of callSun) {
      const ahead = mesh.xCell[3 * i] * x + mesh.xCell[3 * i + 1] * y + mesh.xCell[3 * i + 2] * z;
      if (ahead > 0) { shone += ahead; weighted += ahead * ahead; }
    }
    return shone > 0 ? weighted / shone : 0;
  }

  function band(fraction, eps, surfaceEmission) {
    for (let k = 0; k < K; k++) emitted[k] = fraction * eps[k] * STEFAN_BOLTZMANN * temperature[k] ** 4;
    let down = 0;
    for (let k = 0; k < K; k++) {
      netFlux[k] += eps[k] * down - 2 * emitted[k];
      down = down * (1 - eps[k]) + emitted[k];
    }
    let up = fraction * surfaceEmission;
    for (let k = K - 1; k >= 0; k--) {
      netFlux[k] += eps[k] * up;
      up = up * (1 - eps[k]) + emitted[k];
    }
    return [up, down];
  }

  function upward(fraction, eps, surfaceEmission) {
    let up = fraction * surfaceEmission;
    for (let k = K - 1; k >= 0; k--) up = up * (1 - eps[k]) + fraction * eps[k] * STEFAN_BOLTZMANN * temperature[k] ** 4;
    return up;
  }

  function bandPlanck(source, eps, surfaceUp) {
    let down = 0;
    for (let k = 0; k < K; k++) {
      netFlux[k] += eps[k] * (down - 2 * source[k]);
      down = down * (1 - eps[k]) + eps[k] * source[k];
    }
    let up = surfaceUp;
    for (let k = K - 1; k >= 0; k--) {
      netFlux[k] += eps[k] * up;
      up = up * (1 - eps[k]) + eps[k] * source[k];
    }
    return [up, down];
  }

  function bandShare(eps, surfaceUp) {
    let up = surfaceUp;
    for (let k = K - 1; k >= 0; k--) { liftShare[k] += eps[k] * up; up *= 1 - eps[k]; }
    return up;
  }

  function chainShare(gas, surfaceUp) {
    const [p00, p01, p10, p11] = joint;
    let up0 = 0, up1 = 0;
    for (let k = K - 1; k >= 0; k--) {
      const f = chainCover[k], clear = 1 - (1 - gas[k]) * (1 - chainOutside[k]), cloudy = 1 - (1 - gas[k]) * (1 - chainCloud[k]);
      let in0 = (1 - f) * surfaceUp, in1 = f * surfaceUp;
      if (k < K - 1) {
        const from0 = up0 * clearShareInverse[k + 1], from1 = up1 * cloudShareInverse[k + 1];
        in0 = from0 * p00[k + 1] + from1 * p01[k + 1]; in1 = from0 * p10[k + 1] + from1 * p11[k + 1];
      }
      liftShare[k] += in0 * clear + in1 * cloudy;
      up0 = in0 * (1 - clear); up1 = in1 * (1 - cloudy);
    }
    return up0 + up1;
  }

  function transmission(eps, surfaceUp) {
    let up = surfaceUp;
    for (let k = 0; k < K; k++) up *= 1 - eps[k];
    return up;
  }

  function upwardPlanck(source, eps, surfaceUp) {
    let up = surfaceUp;
    for (let k = K - 1; k >= 0; k--) up = up * (1 - eps[k]) + eps[k] * source[k];
    return up;
  }

  function chainPlanck(source, gas, surfaceUp) {
    const [p00, p01, p10, p11] = joint;
    let up0 = 0, up1 = 0;
    for (let k = K - 1; k >= 0; k--) {
      const f = chainCover[k], clear = 1 - (1 - gas[k]) * (1 - chainOutside[k]), cloudy = 1 - (1 - gas[k]) * (1 - chainCloud[k]);
      let in0 = (1 - f) * surfaceUp, in1 = f * surfaceUp;
      if (k < K - 1) {
        const from0 = up0 * clearShareInverse[k + 1], from1 = up1 * cloudShareInverse[k + 1];
        in0 = from0 * p00[k + 1] + from1 * p01[k + 1]; in1 = from0 * p10[k + 1] + from1 * p11[k + 1];
      }
      up0 = in0 * (1 - clear) + clear * source[k] * (1 - f);
      up1 = in1 * (1 - cloudy) + cloudy * source[k] * f;
      leavingUp[k] = up0 + up1;
    }
    let down0 = 0, down1 = 0;
    for (let k = 0; k < K; k++) {
      const f = chainCover[k], clear = 1 - (1 - gas[k]) * (1 - chainOutside[k]), cloudy = 1 - (1 - gas[k]) * (1 - chainCloud[k]);
      let in0 = 0, in1 = 0;
      if (k > 0) {
        const from0 = down0 * clearShareInverse[k - 1], from1 = down1 * cloudShareInverse[k - 1];
        in0 = from0 * p00[k] + from1 * p10[k]; in1 = from0 * p01[k] + from1 * p11[k];
      }
      down0 = in0 * (1 - clear) + clear * source[k] * (1 - f);
      down1 = in1 * (1 - cloudy) + cloudy * source[k] * f;
      leavingDown[k] = down0 + down1;
    }
    for (let k = 0; k < K; k++) netFlux[k] += (k > 0 ? leavingDown[k - 1] : 0) - leavingUp[k] - leavingDown[k] + (k < K - 1 ? leavingUp[k + 1] : surfaceUp);
    return [leavingUp[0], leavingDown[K - 1]];
  }

  function solarGasPaths(i, pi, theta, q, mu) {
    const magnification = 35 / Math.sqrt(1224 * mu * mu + 1);
    let ozone = 0, vapour = 0, oxygen = 0, co2 = 0;
    for (let k = 0; k < K; k++) {
      const idx = k * C + i, p = pi * sigmaMid[k], mass = pi * dSigma[k] / g, wet = Math.max(0, q[idx]), dry = mass * Math.max(0, 1 - wet), scaling = pressureScaling(p) * magnification, T = theta[idx] * exnerLayer[idx];
      ozone += layerOzone[k] * magnification;
      vapour += wet * mass * 0.1 * vaporScaling(p, T) * magnification;
      oxygen += OXYGEN.mixingRatio * STP_DEPTH * dry * scaling;
      co2 += carbonDioxide * STP_DEPTH * dry * scaling;
      ozoneTaken[k] = ozoneAbsorptivity(ozone);
      visibleVaporTaken[k] = vaporAbsorption * visibleVaporAbsorptivity(vapour, visibleStrength);
      if (bands) { bandAir.vapour[k] = wet * mass; bandAir.dry[k] = dry; bandAir.p[k] = p; bandAir.T[k] = T; bandAir.e[k] = wet * p / (0.622 + 0.378 * wet); }
      else nearInfraredTaken[k] = vaporAbsorption * nearInfraredVaporAbsorptivity(vapour, vaporStrength) + oxygenAbsorptivity(oxygen) + carbonDioxideAbsorptivity(co2);
    }
    if (bands) {
      bandLoss = nearInfraredBands(bandAir, magnification, DIFFUSE_PATH, bandMixing, vaporAbsorption, nearInfraredTaken, bandUpward, bandSplit);
      gasSplit.vapour = vaporAbsorption * visibleVaporAbsorptivity(vapour, visibleStrength) + bandSplit.h2o;
      gasSplit.oxygen = bandSplit.o2;
      gasSplit.co2 = bandSplit.co2;
      gasSplit.methane = bandSplit.ch4;
    } else {
      gasSplit.vapour = vaporAbsorption * (visibleVaporAbsorptivity(vapour, vaporStrength) + nearInfraredVaporAbsorptivity(vapour, vaporStrength));
      gasSplit.oxygen = oxygenAbsorptivity(oxygen);
      gasSplit.co2 = carbonDioxideAbsorptivity(co2);
      gasSplit.methane = 0;
    }
    return { vapour, oxygen, co2 };
  }

  function nearInfraredUpward(i, pi, theta, q, down) {
    if (bands) { upwardVapor.set(bandUpward); return bandLoss; }
    let vapour = down.vapour, oxygen = down.oxygen, co2 = down.co2;
    const total = () => vaporAbsorption * nearInfraredVaporAbsorptivity(vapour, vaporStrength) + oxygenAbsorptivity(oxygen) + carbonDioxideAbsorptivity(co2);
    let before = total(), loss = 0;
    for (let k = K - 1; k >= 0; k--) {
      const idx = k * C + i, p = pi * sigmaMid[k], mass = pi * dSigma[k] / g, dry = mass * Math.max(0, 1 - Math.max(0, q[idx])), scaling = pressureScaling(p) * DIFFUSE_PATH;
      vapour += Math.max(0, q[idx]) * mass * 0.1 * vaporScaling(p, theta[idx] * exnerLayer[idx]) * DIFFUSE_PATH;
      oxygen += OXYGEN.mixingRatio * STP_DEPTH * dry * scaling;
      co2 += carbonDioxide * STP_DEPTH * dry * scaling;
      const through = total();
      upwardVapor[k] = through - before;
      loss += upwardVapor[k];
      before = through;
    }
    return loss;
  }

  function deckWater(lcl, base, mixedDepth) {
    const thickness = mixedDepth - base;
    if (thickness <= 0) return 0;
    return Math.min(stratusWaterMax, stratusScale * 0.5 * adiabaticWaterLapse(lcl.temperature, lcl.pressure, cp, R, g, latentHeat) * thickness * thickness);
  }

  function inversionLayer(i, surface, floor) {
    for (let k = K - 2; k >= 1; k--) {
      if ((geopotential[(k + 1) * C + i] - surface) / g >= shadow.maximumHeight) break;
      if ((geopotential[k * C + i] - surface) / g > floor && thetaV[k * C + i] - thetaV[(k + 1) * C + i] >= ceilingJump) return k;
    }
    return -1;
  }

  function liquidLevel(i, k, theta, qc) {
    const idx = k * C + i;
    return theta[idx] - latentHeat * (qc ? Math.max(0, qc[idx]) : 0) / (cp * exnerLayer[idx]);
  }

  function totalWater(i, k, q, qc) {
    const idx = k * C + i;
    return Math.max(0, q[idx]) + (qc ? Math.max(0, qc[idx]) : 0);
  }

  function slopeAbove(lower, middle, upper, a) {
    const near = (lower - middle) / (sigmaMid[a] - sigmaMid[a - 1]), far = (middle - upper) / (sigmaMid[a - 1] - sigmaMid[a - 2]);
    return near * far <= 0 ? 0 : Math.abs(near) < Math.abs(far) ? near : far;
  }

  function shareAbove(i, a, theta, q, qc) {
    const virtual = (k) => liquidLevel(i, k, theta, qc) * (1 + VIRTUAL_FACTOR * totalWater(i, k, q, qc));
    const below = virtual(a + 1), layer = virtual(a), next = virtual(a - 1), slope = slopeAbove(layer, next, virtual(a - 2), a);
    const b = next + slope * (levels[a] - sigmaMid[a - 1]) - below, c = layer - below, d = b * b + 2 * slope * dSigma[a] * c;
    if (!(d >= 0) || !(b + Math.sqrt(d) > 0)) return 1;
    return Math.min(1, Math.max(0, 2 * c / (b + Math.sqrt(d))));
  }

  /*
   * The inversion inside a layer (Grenier and Bretherton 2001, appendix C):
   * the layer's θ_vl is a mass-weighted mix of the mixed layer's below it
   * and the free troposphere's, carried down from the layer above along
   * the weaker of the two slopes over it. The capping interface lies just
   * below the inversion's layer or just above it, so the layer under the
   * capping layer is taken when its share above the inversion exceeds the
   * capping layer's share below. Gives the layer, that share, the
   * inversion's height, and θ_l and q_t just above it on the same slopes.
   */
  function handOff(row, from, to, moved) {
    const x = moved * row[from];
    row[from] -= x; row[to] += x;
  }

  function subgridJump(i, capping, interfaceHeight, theta, q, qc) {
    let a = capping, share = shareAbove(i, a, theta, q, qc);
    if (a + 2 <= K - 1) { const under = shareAbove(i, a + 1, theta, q, qc); if (under > 1 - share) { a += 1; share = under; } }
    const sigma = levels[a] + share * dSigma[a], upper = interfaceHeight(a), lower = interfaceHeight(a + 1);
    const level = slopeAbove(liquidLevel(i, a, theta, qc), liquidLevel(i, a - 1, theta, qc), liquidLevel(i, a - 2, theta, qc), a);
    const water = slopeAbove(totalWater(i, a, q, qc), totalWater(i, a - 1, q, qc), totalWater(i, a - 2, q, qc), a);
    jump.layer = a; jump.share = share; jump.height = upper - share * (upper - lower);
    jump.thetaL = liquidLevel(i, a - 1, theta, qc) + level * (sigma - sigmaMid[a - 1]);
    jump.qt = Math.max(0, totalWater(i, a - 1, q, qc) + water * (sigma - sigmaMid[a - 1]));
    return jump;
  }

  function shadowDeck(i, pi, theta, q, qc, mixedDepth, sensible, evaporation, dt, absorbedSolar) {
    const bottom = (K - 1) * C + i;
    const surface = geopotential[bottom] - cp * thetaV[bottom] * (exnerLower[bottom] - exnerLayer[bottom]);
    const depth = mixedDepth + (geopotential[bottom] - surface) / g;
    const interfaceHeight = (m) => (geopotential[m * C + i] + cp * thetaV[m * C + i] * (exnerLayer[m * C + i] - exnerLower[(m - 1) * C + i]) - surface) / g;
    const regime = deckRest === 'regime' && boundaryRegime !== null ? boundaryRegime[i] : -1;
    const lifted = regime === REGIME.SURFACE || regime === REGIME.DECOUPLED;
    const capping = prognosticHeight || lifted ? inversionLayer(i, surface, depth) : -1;
    const reconstructed = subgridInversion && capping >= 2 ? subgridJump(i, capping, interfaceHeight, theta, q, qc) : null;
    const ceiling = reconstructed ? reconstructed.height : prognosticHeight && capping >= 0 ? (deckFix ? interfaceHeight(capping + 1) - 1 : (geopotential[capping * C + i] - surface) / g - 1) : Infinity;
    const standDown = lifted && !(capping >= 0 && interfaceHeight(capping + 1) <= cumulusCeiling);
    const resting = deckRest !== 'depth' && regime !== REGIME.COUPLED && !standDown && ceiling < shadow.maximumHeight ? ceiling : depth;
    const h = prognosticHeight && mlmHeight[i] > 0 && !(deckReentry && !(mlmGate[i] > UNDECIDED)) ? shadow.bound(mlmHeight[i], depth, ceiling) : prognosticHeight ? resting : depth;
    const rest = () => { mlmHeight[i] = shadow.relax(mlmHeight[i], resting, dt); return false; };
    let weight = 0, heat = 0, water = 0, k = K - 1;
    const ambiguous = reconstructed ? reconstructed.layer : capping;
    for (; k >= 0 && !(reconstructed && k === ambiguous) && geopotential[k * C + i] - surface < g * h; k--) {
      const idx = k * C + i, cloud = qc ? Math.max(0, qc[idx]) : 0;
      heat += dSigma[k] * (theta[idx] - latentHeat * cloud / (cp * exnerLayer[idx]));
      water += dSigma[k] * (Math.max(0, q[idx]) + cloud);
      weight += dSigma[k];
    }
    if (fractionalSlab && k >= 1 && k < K - 1) {
      const part = h < interfaceHeight(k + 1) ? k + 1 : k;
      if (part !== ambiguous) {
        const pdx = part * C + i, lowerEdge = part < K - 1 ? interfaceHeight(part + 1) : 0, cloud = qc ? Math.max(0, qc[pdx]) : 0;
        const share = Math.min(1, Math.max(0, (h - lowerEdge) / (interfaceHeight(part) - lowerEdge))) - (part === k + 1 ? 1 : 0);
        heat += share * dSigma[part] * (theta[pdx] - latentHeat * cloud / (cp * exnerLayer[pdx]));
        water += share * dSigma[part] * (Math.max(0, q[pdx]) + cloud);
        weight += share * dSigma[part];
      }
    }
    if (k < 1) return rest();
    const above = k * C + i, aboveCloud = qc ? Math.max(0, qc[above]) : 0;
    let lowerHeight = 0, lower = K, m = K - 1;
    for (; m > k && interfaceHeight(m) < h; m--) { lowerHeight = interfaceHeight(m); lower = m; }
    const upperHeight = interfaceHeight(m);
    const lowerFlow = lower < K ? ringMean(mesh, piSigmaDot, lower * C, i, subsidenceSmoothing) : 0;
    const flow = lowerFlow + (ringMean(mesh, piSigmaDot, m * C, i, subsidenceSmoothing) - lowerFlow) * (h - lowerHeight) / (upperHeight - lowerHeight);
    const density = pi * sigmaMid[m] / (R * thetaV[m * C + i] * exnerLayer[m * C + i]);
    const subsidence = -flow / (density * g), keep = Math.exp(-dt / subsidenceMemory);
    mlmSubsidence[i] = mlmSubsidence[i] * keep + subsidence * (1 - keep);
    const sinking = !(mlmSubsidence[i] > -stratusSubsidence);
    let thetaLAbove = theta[above] - latentHeat * aboveCloud / (cp * exnerLayer[above]), qtAbove = Math.max(0, q[above]) + aboveCloud;
    if (interpolatedReference && k < K - 1) {
      const higher = above - C, higherCloud = qc ? Math.max(0, qc[higher]) : 0, below = geopotential[above + C] - surface;
      const share = Math.min(1, Math.max(0, (g * h - below) / (geopotential[above] - surface - below)));
      thetaLAbove += share * (theta[higher] - latentHeat * higherCloud / (cp * exnerLayer[higher]) - thetaLAbove);
      qtAbove += share * (Math.max(0, q[higher]) + higherCloud - qtAbove);
    }
    if (reconstructed) { thetaLAbove = reconstructed.thetaL; qtAbove = reconstructed.qt; }
    let home = stratusLayer;
    if (deckAtTop) {
      if (reconstructed) home = reconstructed.share < 1 ? reconstructed.layer : reconstructed.layer + 1;
      else { home = K - 1; while (home > 1 && interfaceHeight(home) < h) home--; }
      deckLight.layer = cloudWater[home]; deckLight.clear = deckLight.rate * cloudWater[home]; deckLight.unit = (memory ? rampSolar : solarDepth)[home];
    }
    const forcing = { surfacePressure: pi, sensibleHeat: sensible, evaporation, radiation: shadowLongwave, subsidence: () => subsidence, absorbedSolar, thetaLAbove, qtAbove };
    const start = { h, thetaL: heat / weight, qt: water / weight };
    budget.mlmThetaL = start.thetaL; budget.mlmTotalWater = start.qt; budget.mlmThetaLAbove = thetaLAbove; budget.mlmTotalWaterAbove = qtAbove;
    let now = sinking && !standDown ? shadow.diagnose(start, forcing) : null;
    const pass = sinking && !standDown && (deckRegime === 'boundaryLayer' ? boundaryRegime !== null && boundaryRegime[i] === REGIME.COUPLED : now.virtualJump >= minimumInversion) ? 1 : 0;
    const gate = standDown && !smoothStandDown ? 0 : gateMemory > 0 ? mlmGate[i] - (pass - mlmGate[i]) * Math.expm1(-dt / gateMemory) : pass;
    mlmGate[i] = gate;
    if (!(gate > UNDECIDED || (gate === UNDECIDED && pass === 1)) || deckBypass) return rest();
    now ??= shadow.diagnose(start, forcing);
    const stepped = dt > 0 ? shadow.step(start, forcing, dt, now) : start;
    const top = prognosticHeight ? shadow.bound(stepped.h, depth, ceiling) : stepped.h;
    const next = dt > 0 ? shadow.diagnose(top === stepped.h ? stepped : { h: top, thetaL: stepped.thetaL, qt: stepped.qt }, forcing) : now;
    if (!(Number.isFinite(next.liquidWaterPath) && Number.isFinite(next.cover) && Number.isFinite(now.entrainment))) return rest();
    mlmHeight[i] = top;
    budget.mlmCover = next.cover;
    budget.mlmWater = next.liquidWaterPath;
    budget.mlmEntrainment = now.entrainment;
    budget.mlmSolar = next.absorbedShortwave;
    budget.mlmTop = prognosticHeight ? (reconstructed ? reconstructed.height : top) + surface / g : 0;
    budget.mlmLayer = reconstructed ? reconstructed.layer : 0;
    budget.mlmShare = reconstructed ? reconstructed.share : 0;
    budget.deckLayer = home;
    if (countOnce) {
      const deckTop = reconstructed ? reconstructed.height : top;
      let replaced = K - 1;
      while (replaced > 1 && interfaceHeight(replaced) < deckTop) replaced--;
      budget.deckFrom = replaced;
    }
    return true;
  }

  function shortwave(out, cloudDepth, keep, mu, surfaceAlbedo, diffuseAlbedo) {
    stream(out, mac ? cloudDepth + nearInfraredRayleigh * light.pressure + light.aerosolN : cloudDepth + nearInfraredRayleigh * light.pressure, keep, mu, surfaceAlbedo, diffuseAlbedo);
    const escape = 1 - out.absorbed - out.reflectance - out.cloud;
    if (!scatters) { out.visibleEscape = light.share * escape; out.restEscape = (1 - light.share) * escape; out.visibleReflectance = light.share * out.reflectance; return; }
    const rest = 1 - light.share;
    for (const key of ['absorbed', 'down', 'direct', 'reflectance', 'cloud']) out[key] *= rest;
    out.restEscape = rest * escape; out.visibleEscape = 0; out.visibleReflectance = 0;
    for (const [weight, depth] of rayleigh) {
      stream(visibleLight, cloudDepth + depth * light.pressure + light.aerosol, keep, mu, surfaceAlbedo, diffuseAlbedo);
      const share = light.share * weight;
      for (const key of ['absorbed', 'down', 'direct', 'reflectance', 'cloud']) out[key] += share * visibleLight[key];
      out.visibleEscape += share * (1 - visibleLight.absorbed - visibleLight.reflectance - visibleLight.cloud);
      out.visibleReflectance += share * visibleLight.reflectance;
    }
  }

  function transmitted(depth) {
    let through = 0;
    for (const [x, w] of spreadNodes) through += w * Math.exp(-depth * x);
    return through;
  }

  function cloudyColumns(out, nodes, depth, path, mu, surfaceAlbedo, diffuseAlbedo, share, adding = false) {
    if (!adding) for (const key of SHORTWAVE_KEYS) out[key] = 0;
    for (const [x, w] of nodes) {
      shortwave(columnLight, depth * x, Math.exp(-cloudSolarAbsorption * path * x), mu, surfaceAlbedo, diffuseAlbedo);
      for (const key of SHORTWAVE_KEYS) out[key] += share * w * columnLight[key];
    }
  }

  function stream(out, cloudDepth, keep, mu, surfaceAlbedo, diffuseAlbedo) {
    const reflectance = mu > 0 && cloudDepth > 0 ? cloudDepth / (cloudDepth + 2 * mu) : 0;
    let direct = (1 - skylight) * (cloudDepth > 0 && mu > 0 ? Math.exp(-cloudDepth / mu) : 1);
    let diffuse = 1 - reflectance - direct;
    let returned = cloudDepth > 0 ? cloudDepth / (cloudDepth + 2 * DIFFUSE_MU) : 0;
    direct *= keep; diffuse *= keep; returned *= keep;
    const upward = surfaceAlbedo * direct + diffuseAlbedo * diffuse;
    const reflections = returned * upward / (1 - diffuseAlbedo * returned);
    out.absorbed = (1 - surfaceAlbedo) * direct + (1 - diffuseAlbedo) * (diffuse + reflections);
    out.down = direct + diffuse + reflections;
    out.direct = direct;
    out.reflectance = keep * reflectance;
    out.cloud = (1 - keep) * (1 + upward / (1 - diffuseAlbedo * returned));
  }

  /*
   * shortwave() for a cloudy column under vaporShielding: the near infrared's
   * stream meets the surface through the gases between the cloud and the
   * ground, which take the shares of the light entering the cloud that
   * shield.directDown, diffuseDown, directUp and diffuseUp give, and the
   * visible streams do not. The stream is solved with the albedos cut by the
   * gases' round trip, so that its upward flux is the flux the cloud's base
   * receives; the surface then takes the light the gases pass, and what they
   * take on the way down and up is the rest. restEscape stays 0: the light
   * that escapes the cloud's top is the climb of shield.escape and
   * shield.reflected through the layers above, found with the heating.
   */
  function shieldedShortwave(out, cloudDepth, keep, mu, surfaceAlbedo, diffuseAlbedo) {
    stream(restStream, cloudDepth + nearInfraredRayleigh * light.pressure, keep, mu, surfaceAlbedo * (1 - shield.directDown - shield.directUp), diffuseAlbedo * (1 - shield.diffuseDown - shield.diffuseUp));
    const direct = restStream.direct, diffuse = restStream.down - restStream.direct, upward = restStream.down - restStream.absorbed, reflecting = surfaceAlbedo * direct + diffuseAlbedo * diffuse;
    const passedDirect = (1 - shield.directDown) * direct, passedDiffuse = (1 - shield.diffuseDown) * diffuse, weight = (1 - light.share) * shield.scale;
    out.absorbed = weight * ((1 - surfaceAlbedo) * passedDirect + (1 - diffuseAlbedo) * passedDiffuse);
    out.down = weight * (passedDirect + passedDiffuse);
    out.direct = weight * passedDirect;
    out.reflectance = weight * restStream.reflectance;
    out.cloud = weight * restStream.cloud;
    out.restEscape = 0; out.visibleEscape = 0; out.visibleReflectance = 0;
    for (const [bandWeight, depth] of rayleigh) {
      stream(visibleLight, cloudDepth + depth * light.pressure + light.aerosol, keep, mu, surfaceAlbedo, diffuseAlbedo);
      const share = light.share * bandWeight;
      for (const key of ['absorbed', 'down', 'direct', 'reflectance', 'cloud']) out[key] += share * visibleLight[key];
      out.visibleEscape += share * (1 - visibleLight.absorbed - visibleLight.reflectance - visibleLight.cloud);
      out.visibleReflectance += share * visibleLight.reflectance;
    }
    cloudSplit.direct = direct;
    cloudSplit.diffuse = diffuse;
    cloudSplit.upDirect = surfaceAlbedo * direct;
    cloudSplit.upDiffuse = diffuseAlbedo * diffuse;
    cloudSplit.reflected = restStream.reflectance;
    cloudSplit.escape = reflecting > 0 && upward > 0 ? (1 - restStream.absorbed - restStream.reflectance - restStream.cloud) * reflecting / upward : 0;
  }

  function shieldedSky(nodes, depth, path, mu, surfaceAlbedo, diffuseAlbedo) {
    for (const key of SHORTWAVE_KEYS) sky[key] = 0;
    for (const key of SHIELD_SPLIT) shield[key] = 0;
    for (const [x, w] of nodes) {
      shieldedShortwave(columnLight, depth * x, Math.exp(-cloudSolarAbsorption * path * x), mu, surfaceAlbedo, diffuseAlbedo);
      for (const key of SHORTWAVE_KEYS) sky[key] += w * columnLight[key];
      for (const key of SHIELD_SPLIT) shield[key] += w * cloudSplit[key];
    }
  }

  function deckAbsorption(liquidWaterPath) {
    const water = Math.min(stratusWaterMax, liquidWaterPath);
    if (!(water > 0) || !(deckLight.incident > 0)) return 0;
    const total = deckLight.path + water;
    shortwave(probe, graySolar ? cloudScattering * total : deckLight.depth + deckLight.unit * water, Math.exp(-cloudSolarAbsorption * total), deckLight.mu, deckLight.direct, deckLight.diffuse);
    return deckLight.incident * probe.cloud / total * (deckLight.layer + water) - deckLight.clear;
  }

  function turbulentCover(i, k, pi, theta, q, qc, mixingDepth, mixedDepth) {
    const bottom = (K - 1) * C + i, idx = k * C + i, ex = exnerLayer[idx], water = Math.max(0, qc[idx]), total = Math.max(0, q[idx]) + water;
    const level = theta[idx] - latentHeat * water / (cp * ex), liquidT = level * ex;
    const iced = condensing !== null && condensing.iceSaturation;
    const qs = iced ? cloudSaturation(liquidT, pi * sigmaMid[k], true, condensing.liquidTemperature, condensing.iceTemperature, saturated, optics.phaseExponent).qs : saturationHumidity(liquidT, pi * sigmaMid[k]);
    const slope = iced ? saturated.slope : qs * latentHeat / (R_VAPOR * liquidT * liquidT);
    const a = 1 / (1 + latentHeat / cp * slope);
    const thetaVirtual = theta[idx] * (1 + VIRTUAL_FACTOR * Math.max(0, q[idx]) - water);
    let gradientQ = 0, gradientL = 0, gradientV = 0, n = 0;
    for (const j of [k - 1, k + 1]) {
      if (j < 0 || j > K - 1 || (j < k && (geopotential[j * C + i] - geopotential[bottom]) / g >= mixingDepth)) continue;
      const jdx = j * C + i, jWater = Math.max(0, qc[jdx]), dz = (geopotential[jdx] - geopotential[idx]) / g;
      gradientQ += (Math.max(0, q[jdx]) + jWater - total) / dz;
      gradientL += (theta[jdx] - latentHeat * jWater / (cp * exnerLayer[jdx]) - level) / dz;
      gradientV += (theta[jdx] * (1 + VIRTUAL_FACTOR * Math.max(0, q[jdx]) - jWater) - thetaVirtual) / dz;
      n++;
    }
    if (n > 1) { gradientQ /= n; gradientL /= n; gradientV /= n; }
    const surface = geopotential[bottom] - cp * thetaV[bottom] * (exnerLower[bottom] - exnerLayer[bottom]), z = (geopotential[idx] - surface) / g;
    let length;
    if (buoyancyLengthWind) {
      const uStar = boundaryFriction !== null ? boundaryFriction[i] : 0;
      const b0 = boundaryBuoyancy !== null ? boundaryBuoyancy[i] : 0;
      const zeta = b0 < 0 && uStar > 0 ? -0.4 * z * b0 / (uStar * uStar * uStar) : 0;
      const phim = zeta <= 1 ? 1 + 5 * zeta : 5 + zeta;
      length = 0.4 * z / (phim + 0.4 * z / mixingLength);
      if (buoyancyLength !== null && boundaryBuoyancy !== null && gradientV > 0) {
        const zAbove = (geopotential[idx] - geopotential[bottom]) / g;
        const ue = mixingDepth > 0 ? uStar * Math.max(0, 1 - zAbove / mixingDepth) : 0;
        const wm = Math.cbrt(ue * ue * ue + Math.max(0, b0) * Math.max(0, mixedDepth));
        length = Math.min(length, buoyancyLength * wm * Math.sqrt(thetaVirtual / (g * gradientV)));
      }
    } else {
      const stable = boundaryBuoyancy !== null && !(boundaryBuoyancy[i] > 0);
      length = 0.4 * z / (1 + 0.4 * z / (stable ? stableMixingLength : mixingLength));
      if (buoyancyLength !== null && boundaryBuoyancy !== null && !stable && gradientV > 0) {
        length = Math.min(length, buoyancyLength * Math.cbrt(boundaryBuoyancy[i] * Math.max(0, mixedDepth)) * Math.sqrt(thetaVirtual / (g * gradientV)));
      }
    }
    const spread = Math.max(varianceFloor * qs, varianceScale * length * a * Math.abs(gradientQ - ex * slope * gradientL));
    return varianceRule === 'water' ? heldCover(water, spread) : varianceCover(a * (total - qs), spread);
  }

  function overcastCover(idx, k, pi, theta, q, qc, rhc) {
    const water = Math.max(0, qc[idx]), pressure = pi * sigmaMid[k];
    if (condensing !== null && condensing.uniform) {
      cloudSaturation(theta[idx] * exnerLayer[idx] - latentHeat * water / cp, pressure, condensing.iceSaturation, condensing.liquidTemperature, condensing.iceTemperature, saturated, optics.phaseExponent);
      const a = 1 / (1 + latentHeat * saturated.slope / cp), bound = Math.min(a * (1 - rhc) * saturated.qs, Math.max(water, overcastWater));
      if (overcastFix) return Math.min(1, Math.max(coverFloor, uniformCover(water, bound)));
      return Math.min(1, Math.max(coverFloor, (a * (Math.max(0, q[idx]) + water - saturated.qs) + bound) / (2 * bound)));
    }
    const qs = saturationHumidity(theta[idx] * exnerLayer[idx], pressure), excess = Math.max(0, q[idx]) + water - qs;
    const bound = Math.min((1 - rhc) * qs, Math.max(water, overcastWater));
    return Math.min(1, Math.max(coverFloor, (excess + bound) / (2 * bound)));
  }

  /*
   * `sunlight` is undefined for the cell's own sun, 0 for night, or { beam, mu }:
   * the flux on a horizontal surface at the top of the air and the cosine of the
   * zenith angle it comes from, given together because a beam carries the sun's
   * distance factor and its cosine cannot be read back from it. A { beam, mu } with
   * `aerosol` 'flat' meets the flat aerosol of the cell under aerosol 'mac' and changes nothing under 'flat'.
   */
  function column(i, pi, theta, surfaceT, windSpeed, tau0 = tauCell[i], sunlight, qAir = null, q = null, qc = null, surfaceAlbedo = albedo, diffuseAlbedo = surfaceAlbedo, wetness = 1, exchangeCoefficientAt = exchangeCoefficient, openSea = 0, mixedDepth = 0, dt = 0, mixingDepth = 0, part = 'all') {
    const dmsTau = marineDms && aerosolDmsDepth ? aerosolDmsDepth[i] : 0;
    if (aerosolPhase && macFields && phaseExponent !== 1) optics.phaseExponent = aerosolPhaseExponent(macFields, C, i, phaseExponent, inpScale, inpSaltFloor, dmsTau);
    if (aerosolDroplet && macFields) {
      const r = aerosolDropletRadius(macFields, C, i, continental[i] === 1, seaDropletRadius, dmsTau, dmsTwomey);
      optics.seaDropletRadius = r;
      optics.landDropletRadius = r;
    }
    let beam, mu;
    if (sunlight === undefined) { beam = insolation(i); mu = beam / strength; }
    else if (sunlight === 0) { beam = 0; mu = 0; }
    else if (sunlight !== null && typeof sunlight === 'object' && sunlight.beam >= 0 && sunlight.mu >= 0) { beam = sunlight.beam; mu = sunlight.mu; }
    else throw new Error(`column takes sunlight undefined (the cell's own), 0 or { beam, mu }, not ${JSON.stringify(sunlight)}`);
    const clirad = solarGases === 'clirad' && q !== null, correlated = longwaveScheme === 'correlated' && q !== null;
    let ozoneColumnAmount = 0;
    if ((clirad || correlated) && !ozoneProfile && ozone === 'afgl') {
      ozoneWeights(mesh.latCell[i], yearFraction, ozoneWeight);
      let above = 0;
      for (let k = 0; k < K; k++) { const below = climatologyAbove(pi * levels[k + 1], ozoneWeight); layerOzone[k] = below - above; above = below; }
    }
    if (clirad || correlated) for (let k = 0; k < K; k++) { if (ozoneProfile || ozone !== 'afgl') layerOzone[k] = ozoneProfile ? ozoneProfile[k] : ozoneCell[i] * ozoneShare[k]; ozoneColumnAmount += layerOzone[k]; }
    const solarPaths = clirad && beam > 0 ? solarGasPaths(i, pi, theta, q, mu) : null;
    const ozoneHeating = clirad ? (solarPaths ? beam * ozoneTaken[K - 1] : 0) : beam * ozoneAbsorption;
    const tileActive = seaIceTile !== null && seaIceTile.area[i] > 0 && seaIceTile.area[i] < 1;
    const tileA = tileActive ? seaIceTile.area[i] : 0;
    const tIce = tileActive ? seaIceTile.iceT[i] : surfaceT;
    const tLead = tileActive ? seaIceTile.leadT[i] : surfaceT;
    const emitIce = STEFAN_BOLTZMANN * tIce * tIce * tIce * tIce;
    const emitLead = tileActive ? STEFAN_BOLTZMANN * tLead * tLead * tLead * tLead : emitIce;
    const surfaceEmission = tileActive ? tileA * emitIce + (1 - tileA) * emitLead : emitIce;
    const coupled = vaporCoupling > 0 && q !== null;
    const bottom = K - 1;
    const airTemperature = theta[bottom * C + i] * exnerLayer[bottom * C + i];
    const airDensity = pi * sigmaMid[bottom] / (R * airTemperature * (virtualDensity && qAir !== null ? 1 + VIRTUAL_FACTOR * qAir : 1));
    const maxExchange = dt > 0 ? pi * dSigma[bottom] / (g * dt) : Infinity;
    let sensible, evaporation;
    if (tileActive) {
      const exIce = Math.min(airDensity * seaIceTile.iceAero[i], maxExchange);
      const exLead = Math.min(airDensity * seaIceTile.leadAero[i], maxExchange);
      const geo = surfaceLayer ? cp * thetaV[bottom * C + i] * (exnerLower[bottom * C + i] - exnerLayer[bottom * C + i]) : 0;
      const shIce = exIce * (cp * (tIce - airTemperature) - geo);
      const shLead = exLead * (cp * (tLead - airTemperature) - geo);
      const evIce = qAir === null ? 0 : Math.max(0, exIce * (saturationHumidity(tIce, pi) - qAir));
      const evLead = qAir === null ? 0 : Math.max(0, exLead * (saturationHumidity(tLead, pi) * seaHumidity - qAir));
      sensible = tileA * shIce + (1 - tileA) * shLead;
      evaporation = tileA * evIce + (1 - tileA) * evLead;
      seaIceTile.tileSplit[i] = -(emitLead - emitIce) - (shLead - shIce) - latentHeat * (evLead - evIce);
    } else {
      const exchange = Math.min(airDensity * exchangeCoefficientAt * Math.max(windSpeed, gustiness), maxExchange);
      sensible = surfaceLayer ? exchange * (cp * (surfaceT - airTemperature) - cp * thetaV[bottom * C + i] * (exnerLower[bottom * C + i] - exnerLayer[bottom * C + i])) : exchange * cp * (surfaceT - airTemperature);
      evaporation = qAir === null ? 0 : wetness * Math.max(0, exchange * (saturationHumidity(surfaceT, pi) * (1 - (1 - seaHumidity) * openSea) - qAir));
    }
    budget.surfaceBuoyancy = g / theta[bottom * C + i] * (sensible / (airDensity * cp * exnerLayer[bottom * C + i]) + 0.61 * theta[bottom * C + i] * evaporation / airDensity);
    const lit = !clirad && vaporAbsorption > 0 && q !== null && mu > 0;
    let downPath = 0;
    if (lit) {
      const magnification = 35 / Math.sqrt(1224 * mu * mu + 1);
      let path = 0;
      for (let k = 0; k < K; k++) {
        path += Math.max(0, q[k * C + i]) * pi * dSigma[k] / g * Math.sqrt(sigmaMid[k]) * 0.1 * magnification;
        vaporTaken[k] = vaporAbsorption * waterVaporAbsorptivity(path);
      }
      downPath = path;
    }
    let cloudPath = 0, cloudDepth = 0, columnCover = 0, block = 0, clearColumn = 1, inversionShare = 0, lowBlock = 0, lowClear = 1, lowMaximum = 0, lowPath = 0;
    let cuFraction = 0, cuPath = 0, cuDepth = 0;
    let previous = 0, cumulative = 0, lowPrevious = 0, lowCumulative = 0;
    let inside = 0, outside = 1, depthIn = 0, depthOut = 0, squareIn = 0, squareOut = 0, pathIn = 0, pathOut = 0, covIn = 0, covOut = 0;
    if (qAir !== null) {
      const lcl = liftingCondensationLevel(airTemperature, qAir, pi * sigmaMid[bottom], kappa);
      if (lcl) {
        const lower = bottom * C + i, upper = stabilityLayer * C + i, base = Math.max(0, cp * (airTemperature - lcl.temperature) / g);
        const inversion = inversionStrength(theta[upper] - theta[lower], airTemperature, theta[upper] * exnerLayer[upper], (geopotential[upper] - geopotential[lower]) / g - base, cp, R, g, latentHeat);
        inversionShare = Math.min(1, Math.max(0, (inversion - overcastInversion[0]) / (overcastInversion[1] - overcastInversion[0])));
      }
    }
    budget.stratiform = openSea > 0 ? inversionShare : 0;
    const stratiform = cloudCover === 'pdf' && overcastWater !== null ? (overcastIceGate ? budget.stratiform : inversionShare) : 0;
    for (let k = 0; k < K; k++) {
      const idx = k * C + i;
      if (countOnce) { aboveCover[k] = cumulative; aboveDepth[k] = depthIn + depthOut; aboveSquare[k] = squareIn + squareOut; aboveColumn[k] = pathIn + pathOut; abovePath[k] = cloudPath; aboveSolar[k] = cloudDepth; }
      cloudWater[k] = qc ? Math.max(0, qc[idx]) * (pi * dSigma[k] / g) : 0;
      if (cloudMask) cloudWater[k] *= cloudMask.resolved[k];
      cloudPath += cloudWater[k];
      if (graySolar && grayInfrared) { solarDepth[k] = cloudScattering; infrared[k] = cloudAbsorption; } else {
        cloudOptics(theta[idx] * exnerLayer[idx], continental[i] === 1, optics, layerOptics);
        solarDepth[k] = graySolar ? cloudScattering : layerOptics.solar;
        infrared[k] = grayInfrared ? cloudAbsorption : layerOptics.infrared;
        if (layering) { layerLiquid[k] = layerOptics.liquid; layerIceRadius[k] = iceRadius(theta[idx] * exnerLayer[idx], optics); }
        if (memory) { rampSolar[k] = layerOptics.solar; rampInfrared[k] = layerOptics.infrared; }
      }
      const resolvedWater = cloudWater[k];
      layerCover[k] = 1;
      if (cloudCover === 'pdf' && q !== null && cloudWater[k] > 0 && boundaryCover === 'variance' && (geopotential[idx] - geopotential[bottom * C + i]) / g < mixingDepth) {
        layerCover[k] = Math.min(1, Math.max(coverFloor, turbulentCover(i, k, pi, theta, q, qc, mixingDepth, mixedDepth)));
        if (stratiform > 0 && (!overcastFix || pi * sigmaMid[k] > LOW_CLOUD_PRESSURE)) layerCover[k] = (1 - stratiform) * layerCover[k] + stratiform * overcastCover(idx, k, pi, theta, q, qc, boundaryCriticalHumidity);
      } else if (cloudCover === 'pdf' && q !== null && cloudWater[k] > 0) {
        const inside = (geopotential[idx] - geopotential[bottom * C + i]) / g < mixedDepth;
        const qs = saturationHumidity(theta[idx] * exnerLayer[idx], pi * sigmaMid[k]), water = Math.max(0, qc[idx]), excess = Math.max(0, q[idx]) + water - qs;
        let rhc = inside ? boundaryCriticalHumidity : criticalHumidity;
        const width = (1 - rhc) * qs;
        if (condensing !== null && condensing.uniform) {
          const pressure = pi * sigmaMid[k], liquidT = theta[idx] * exnerLayer[idx] - latentHeat * water / cp;
          cloudSaturation(liquidT, pressure, condensing.iceSaturation, condensing.liquidTemperature, condensing.iceTemperature, saturated, optics.phaseExponent);
          rhc = criticalHumidityAt(pressure, pi, condensing.surfaceCriticalHumidity, condensing.topCriticalHumidity, condensing.criticalExponent);
          layerCover[k] = Math.min(1, Math.max(coverFloor, uniformCover(water, (1 - rhc) * saturated.qs / (1 + latentHeat * saturated.slope / cp))));
        } else layerCover[k] = Math.min(1, Math.max(coverFloor, (excess + width) / (2 * width)));
        if (stratiform > 0 && (!overcastFix || pi * sigmaMid[k] > LOW_CLOUD_PRESSURE)) layerCover[k] = (1 - stratiform) * layerCover[k] + stratiform * overcastCover(idx, k, pi, theta, q, qc, rhc);
      }
      const cuCover = cumulusCover !== null ? cumulusCover[idx] : 0;
      const cumulus = cumulusCover !== null ? cuCover * cumulusWater[idx] * (pi * dSigma[k] / g) * (cloudMask ? cloudMask.cumulus[k] : 1) : 0;
      cuCoverLayer[k] = cumulus > 0 ? cuCover : 0;
      cuWaterLayer[k] = cumulus;
      if (cumulus > 0) {
        if (cumulusSubcolumn) {
          if (cuCover > cuFraction) cuFraction = cuCover;
          cuPath += cumulus;
          cuDepth += (graySolar ? cloudScattering : solarDepth[k]) * cumulus;
        } else {
          layerCover[k] = cloudWater[k] > 0 ? Math.max(layerCover[k], cuCover) : cuCover;
          cloudWater[k] += cumulus;
          cloudPath += cumulus;
        }
      }
      if (memory && cloudWater[k] > 0) {
        if (cloudIce === null) throw new Error("cloudPhase 'memory' needs moist.iceDeposition and the model's cloudIceShare");
        const temperatureK = theta[idx] * exnerLayer[idx], ramped = liquidShare(temperatureK, optics);
        const resolvedShare = ramped <= 0 || ramped >= 1 ? ramped : 1 - cloudIce[idx];
        const share = cumulusSubcolumn ? resolvedShare : (resolvedWater * resolvedShare + cumulus * ramped) / cloudWater[k];
        cloudOptics(temperatureK, continental[i] === 1, optics, layerOptics, share);
        solarDepth[k] = layerOptics.solar;
        infrared[k] = layerOptics.infrared;
        if (layering) layerLiquid[k] = layerOptics.liquid;
      }
      cloudDepth += solarDepth[k] * cloudWater[k];
      let seen = cloudCover === 'pdf' && cloudWater[k] > 0 ? layerCover[k] * -Math.expm1(-cloudWater[k] / VISIBLE_PATH) : 0;
      if (!cumulusSubcolumn && cumulus > 0 && cloudCover === 'pdf') seen = Math.max(seen, cuCover * -Math.expm1(-cumulus / (cuCover * VISIBLE_PATH)));
      if (seen > 0) block = Math.max(block, seen);
      if (block > 0 && (!(seen > 0) || k === K - 1)) { clearColumn *= 1 - block; columnCover = Math.max(columnCover, block); block = 0; }
      if (exponential) {
        const alpha = k > 0 ? Math.exp(-(geopotential[(k - 1) * C + i] - geopotential[idx]) / (g * decorrelation[i])) : 0;
        if (cloudColumns) {
          let stay = 0, start = seen;
          if (previous > 0) {
            const joint = previous + seen - (alpha * Math.max(previous, seen) + (1 - alpha) * (previous + seen - previous * seen));
            stay = Math.min(1, Math.max(0, joint / previous));
            start = previous < 1 ? Math.min(1, Math.max(0, (seen - joint) / (1 - previous))) : 0;
          }
          const depth = seen > 0 ? (graySolar ? cloudScattering : solarDepth[k]) * cloudWater[k] / seen : 0, water = seen > 0 ? cloudWater[k] / seen : 0;
          const nowIn = inside * stay + outside * start, carried = depthIn * stay + depthOut * start;
          const squareCarried = squareIn * stay + squareOut * start, pathCarried = pathIn * stay + pathOut * start;
          const covCarried = alpha * (covIn * stay + covOut * start);
          outside = inside * (1 - stay) + outside * (1 - start);
          depthOut = depthIn * (1 - stay) + depthOut * (1 - start);
          squareOut = squareIn * (1 - stay) + squareOut * (1 - start);
          pathOut = pathIn * (1 - stay) + pathOut * (1 - start);
          covOut = alpha * (covIn * (1 - stay) + covOut * (1 - start));
          squareIn = squareCarried + 2 * depth * (carried + (correlatedSpread ? cloudSpread * covCarried : 0)) + (1 + cloudSpread * cloudSpread) * depth * depth * nowIn;
          depthIn = carried + depth * nowIn;
          pathIn = pathCarried + water * nowIn;
          covIn = covCarried + cloudSpread * depth * nowIn;
          inside = nowIn;
        }
        cumulative = overlapped(cumulative, previous, seen, alpha);
        previous = seen;
        if (pi * sigmaMid[k] > LOW_CLOUD_PRESSURE) { lowCumulative = overlapped(lowCumulative, lowPrevious, seen, alpha); lowPrevious = seen; }
      }
      if (pi * sigmaMid[k] > LOW_CLOUD_PRESSURE) {
        lowPath += cloudWater[k] + (cumulusSubcolumn ? cuWaterLayer[k] : 0);
        if (seen > 0) lowBlock = Math.max(lowBlock, seen);
        if (lowBlock > 0 && (!(seen > 0) || k === K - 1)) { lowClear *= 1 - lowBlock; lowMaximum = Math.max(lowMaximum, lowBlock); lowBlock = 0; }
      }
      if (shielding) {
        const spread = cloudCover === 'pdf' ? cumulative : 1;
        shieldLoss[k] = cloudDepth > 0 && spread > 0 ? spread * cloudDepth / (cloudDepth + 2 * mu * spread) : 0;
      }
    }
    if (cloudOverlap === 'maximumRandom' && cloudCover === 'pdf') columnCover = 1 - clearColumn;
    if (exponential && cloudCover === 'pdf') columnCover = cumulative;
    if (!(columnCover > 0)) columnCover = 1;
    const sunlit = beam - ozoneHeating, vaporHeating = solarPaths ? beam * (visibleVaporTaken[K - 1] + nearInfraredTaken[K - 1]) : lit ? sunlit * vaporTaken[K - 1] : 0;
    let incident = sunlit - vaporHeating, aerosolHeating = 0, aerosolHeatingN = 0, restLoss = 0, visibleLoss = 0, aerosolLoss = 0, aerosolLossN = 0, ozoneLoss = 0;
    light.share = 0; light.aerosolN = 0;
    if (mac) { if (!(mu > 0 && beam > 0)) darkAerosol(); else if (sunlight?.aerosol === 'flat') flatAerosol(i); else prepareAerosol(i); }
    if (scatters || upwardAbsorption) {
      const visible = Math.max(0, visibleFraction * beam - ozoneHeating - (solarPaths ? beam * visibleVaporTaken[K - 1] : 0)), aerosol = mac ? macOptics.tauV : aerosolCell[i];
      const albedoV = mac ? macOptics.omegaV : aerosolAlbedo, asymmetryV = mac ? macOptics.gV : aerosolAsymmetry;
      if (mu > 0 && aerosol > 0) aerosolHeating = -visible * Math.expm1(-(1 - albedoV) * aerosol * 35 / Math.sqrt(1224 * mu * mu + 1));
      incident -= aerosolHeating;
      if (mac && mu > 0 && solarPaths && macOptics.tauN > 0) {
        let gasAbove = 0.5 * macProfileN[0] * nearInfraredTaken[0];
        for (let k = 1; k < K; k++) gasAbove += macProfileN[k] * 0.5 * (nearInfraredTaken[k - 1] + nearInfraredTaken[k]);
        aerosolHeatingN = -Math.max(0, beam * (1 - visibleFraction - gasAbove)) * Math.expm1(-(1 - macOptics.omegaN) * macOptics.tauN * 35 / Math.sqrt(1224 * mu * mu + 1));
        incident -= aerosolHeatingN;
        light.aerosolN = (1 - macOptics.gN) * macOptics.omegaN * macOptics.tauN;
      }
      light.share = incident > 0 ? Math.min(1, (visible - aerosolHeating) / incident) : 0;
      light.pressure = pi / REFERENCE_PRESSURE;
      light.aerosol = (1 - asymmetryV) * albedoV * aerosol;
      if (upwardAbsorption && mu > 0) {
        aerosolLoss = aerosol > 0 ? -Math.expm1(-(1 - albedoV) * aerosol * DIFFUSE_PATH) : 0;
        if (mac && macOptics.tauN > 0) aerosolLossN = -Math.expm1(-(1 - macOptics.omegaN) * macOptics.tauN * DIFFUSE_PATH);
        ozoneLoss = clirad ? -Math.expm1(-VISIBLE_OZONE * ozoneColumnAmount * DIFFUSE_PATH) : 0;
        visibleLoss = ozoneLoss > 0 ? 1 - (1 - aerosolLoss) * (1 - ozoneLoss) : aerosolLoss;
        const restAfter = sunlit - visible - vaporHeating;
        upwardVapor.fill(0);
        if (solarPaths && restAfter > 0) {
          restLoss = beam * nearInfraredUpward(i, pi, theta, q, solarPaths) / restAfter;
          for (let k = 0; k < K; k++) upwardVapor[k] *= beam / restAfter;
          if (restLoss > 1) { for (let k = 0; k < K; k++) upwardVapor[k] /= restLoss; restLoss = 1; }
        } else if (lit && restAfter > 0) {
          let path = downPath, before = waterVaporAbsorptivity(downPath);
          for (let k = K - 1; k >= 0; k--) {
            path += Math.max(0, q[k * C + i]) * pi * dSigma[k] / g * Math.sqrt(sigmaMid[k]) * 0.1 * DIFFUSE_PATH;
            const through = waterVaporAbsorptivity(path);
            upwardVapor[k] = sunlit * vaporAbsorption * (through - before) / restAfter;
            restLoss += upwardVapor[k];
            before = through;
          }
          if (restLoss > 1) { for (let k = 0; k < K; k++) upwardVapor[k] /= restLoss; restLoss = 1; }
        }
      }
    }
    shield.active = false;
    if (shielding && solarPaths && cloudPath > 0 && incident > 0 && part !== 'deck') {
      const full = shieldLoss[K - 1];
      let weighted = 0, taken = 0, before = 0, top = K;
      for (let k = 0; k < K; k++) {
        weighted += (nearInfraredTaken[k] - taken) * 0.5 * (before + shieldLoss[k]);
        taken = nearInfraredTaken[k];
        before = shieldLoss[k];
      }
      if (full > 0 && weighted > 0) {
        let below = 0;
        for (let k = K - 1; k >= 0; k--) {
          below += nearInfraredTaken[k] - (k > 0 ? nearInfraredTaken[k - 1] : 0);
          if (full * below >= weighted) { top = k; break; }
        }
      }
      if (top < K) {
        nearInfraredShielded(bandAir, 35 / Math.sqrt(1224 * mu * mu + 1), DIFFUSE_PATH, bandMixing, vaporAbsorption, top, shieldedGas);
        let directDown = 0, diffuseDown = 0, directUp = 0, diffuseUp = 0;
        for (let k = top; k < K; k++) {
          directDown += nearInfraredTaken[k] - (k > 0 ? nearInfraredTaken[k - 1] : 0);
          diffuseDown += shieldedGas.down[k];
          directUp += bandUpward[k];
          diffuseUp += shieldedGas.up[k];
        }
        const rest = (1 - light.share) * incident, entering = rest + beam * directDown;
        const lostDirect = beam * (directDown + directUp) / entering, lostDiffuse = beam * (diffuseDown + diffuseUp) / entering;
        if (rest > 0 && lostDirect < 0.95 && lostDiffuse < 0.95) {
          shield.active = true;
          shield.top = top;
          shield.scale = entering / rest;
          shield.directDown = beam * directDown / entering;
          shield.diffuseDown = beam * diffuseDown / entering;
          shield.directUp = beam * directUp / entering;
          shield.diffuseUp = beam * diffuseUp / entering;
        }
      }
    }
    const columns = cloudColumns && cloudPath > 0 && (depthIn + depthOut) / columnCover > COLUMN_DEPTH_FLOOR;
    const columnDepth = columns ? (depthIn + depthOut) / columnCover : 0, columnPath = columns ? (pathIn + pathOut) / columnCover : 0;
    const columnVariance = columns ? Math.min(COLUMN_VARIANCE_CAP, Math.max(0, (squareIn + squareOut) / (depthIn + depthOut) / columnDepth - 1)) : 0;
    layeredStep.active = false; budget.layeredClearAbsorbed = NaN; budget.layeredClearSurface = NaN;
    if (layering && solarPaths && cloudPath > 0 && incident > 0 && part !== 'deck') {
      let count = 0;
      for (let k = 0; k < K; k++) {
        layeredVaporPath[k] = Math.max(0, q[k * C + i]) * pi * dSigma[k] / g * 0.1 * vaporScaling(bandAir.p[k], bandAir.T[k]);
        if (cloudWater[k] > 0) cloudyLayers[count++] = k;
      }
      layeredColumn.airmass = 35 / Math.sqrt(1224 * mu * mu + 1); layeredColumn.pressureScale = light.pressure; layeredColumn.aerosol = aerosolCell[i]; layeredColumn.aerosolLayers = macLayers;
      layeredColumn.surfaceAlbedo = surfaceAlbedo; layeredColumn.diffuseAlbedo = diffuseAlbedo;
      layeredCloud.count = count; layeredCloud.cover = columnCover; layeredCloud.reLiquid = continental[i] === 1 ? optics.landDropletRadius : optics.seaDropletRadius;
      layeredCloud.nodes = columns ? lognormalNodes(columnVariance) : UNIT_NODE;
      layered.solve(layeredColumn);
      const { clear, cloudy } = layered;
      let clearHeat = 0;
      for (let k = 0; k < K; k++) clearHeat += clear.heat[k];
      budget.layeredClearAbsorbed = beam * (clear.surface + clearHeat); budget.layeredClearSurface = beam * clear.surface;
      for (let k = 0; k < K; k++) layeredHeat[k] = cloudy.heat[k] - clear.heat[k];
      layeredStep.surface = cloudy.surface - clear.surface; layeredStep.reflected = cloudy.reflected - clear.reflected; layeredStep.down = cloudy.down - clear.down; layeredStep.direct = cloudy.direct - clear.direct;
      layeredStep.clearDirect = clear.direct; layeredStep.cloudyDirect = cloudy.direct;
      layeredStep.active = true;
    }
    if (shield.active) {
      const inCloud = cloudPath / columnCover;
      if (columns) shieldedSky(lognormalNodes(columnVariance), columnDepth, columnPath, mu, surfaceAlbedo, diffuseAlbedo);
      else shieldedSky(UNIT_NODE, graySolar ? cloudScattering * inCloud : cloudDepth / columnCover, inCloud, mu, surfaceAlbedo, diffuseAlbedo);
    } else if (columns) cloudyColumns(sky, lognormalNodes(columnVariance), columnDepth, columnPath, mu, surfaceAlbedo, diffuseAlbedo, 1);
    else {
      const inCloud = cloudPath / columnCover;
      shortwave(sky, graySolar ? cloudScattering * inCloud : cloudDepth / columnCover, Math.exp(-cloudSolarAbsorption * inCloud), mu, surfaceAlbedo, diffuseAlbedo);
    }
    if (columnCover < 1) {
      shortwave(clearSky, 0, 1, mu, surfaceAlbedo, diffuseAlbedo);
      for (const key of SHORTWAVE_KEYS) sky[key] = columnCover * sky[key] + (1 - columnCover) * clearSky[key];
    }
    let clearShare = cloudPath > 0 ? incident * sky.cloud / cloudPath : 0, deckShare = 0;
    let fraction = 0, deck = 0, index = NaN;
    budget.mlmCover = 0; budget.mlmWater = 0; budget.mlmEntrainment = 0; budget.mlmSolar = 0; budget.mlmTop = 0; budget.mlmLayer = 0; budget.mlmShare = 0; budget.deckLayer = stratusLayer; budget.deckFrom = K; budget.mlmThetaL = NaN; budget.mlmTotalWater = NaN; budget.mlmThetaLAbove = NaN; budget.mlmTotalWaterAbove = NaN;
    if (part === 'radiation') { fraction = stratusCover[i]; deck = stratusPath[i]; if (deckAtTop) budget.deckLayer = deckLayer[i]; if (countOnce) budget.deckFrom = deckFrom[i]; }
    else if (stratus && openSea > 0 && qAir !== null && mixedDepth > 0) {
      const lower = bottom * C + i, upper = stabilityLayer * C + i, lowerT = theta[lower] * exnerLayer[lower];
      const lcl = liftingCondensationLevel(lowerT, qAir, pi * sigmaMid[bottom], kappa);
      if (lcl) {
        const base = Math.max(0, cp * (lowerT - lcl.temperature) / g);
        const inversion = inversionStrength(theta[upper] - theta[lower], lowerT, theta[upper] * exnerLayer[upper], (geopotential[upper] - geopotential[lower]) / g - base, cp, R, g, latentHeat);
        index = entraining ? entrainmentIndex(inversion, qAir, q ? q[upper] : qAir, cp, latentHeat) : inversion;
        if (!shadow) {
          fraction = stratusFraction(index, surfaceT) * openSea;
          if (fraction > 0) deck = deckWater(lcl, base, mixedDepth);
        }
      }
      if (shadow && q) {
        let deckRate = clearShare;
        if ((deckFix || deckSolarFix) && cloudPath > 0) {
          shortwave(probe, graySolar ? cloudScattering * cloudPath : cloudDepth, Math.exp(-cloudSolarAbsorption * cloudPath), mu, surfaceAlbedo, diffuseAlbedo);
          deckRate = incident * probe.cloud / cloudPath;
        }
        deckLight.incident = incident; deckLight.mu = mu; deckLight.direct = surfaceAlbedo; deckLight.diffuse = diffuseAlbedo;
        deckLight.path = cloudPath; deckLight.depth = cloudDepth; deckLight.layer = cloudWater[stratusLayer]; deckLight.clear = deckRate * cloudWater[stratusLayer]; deckLight.rate = deckRate; deckLight.unit = (memory ? rampSolar : solarDepth)[stratusLayer];
        if (shadowDeck(i, pi, theta, q, qc, mixedDepth, sensible, evaporation, dt, stratusSolar ? deckAbsorption : null)) {
          fraction = budget.mlmCover * openSea;
          if (fraction > 0) deck = Math.min(stratusWaterMax, budget.mlmWater);
        }
      }
      if (deck <= 0) fraction = 0;
    }
    if (cloudMask) { fraction = cloudMask.fraction; deck = cloudMask.deck; }
    const deckK = budget.deckLayer, replaced = countOnce && deck > 0 ? budget.deckFrom : K;
    let replacedLow = 0;
    for (let k = replaced; k < K; k++) if (pi * sigmaMid[k] > LOW_CLOUD_PRESSURE) replacedLow += cloudWater[k];
    if (part === 'deck') {
      budget.sensibleHeat = sensible;
      budget.evaporation = evaporation;
      const resolvedCover = cloudPath > 0 ? columnCover : 0;
      const deckCuFrac = cumulusSubcolumn && cuPath > 0 ? cuFraction : 0;
      budget.cloudCover = deckCuFrac > 0 ? 1 - (1 - resolvedCover) * (1 - deckCuFrac) : resolvedCover;
      const lowResolved = cloudCover !== 'pdf' ? (lowPath > 0 ? 1 : 0) : exponential ? lowCumulative : cloudOverlap === 'maximumRandom' ? 1 - lowClear : lowMaximum;
      budget.lowCover = 1 - (1 - lowResolved) * (1 - fraction);
      budget.lowWater = lowPath + fraction * (deck - replacedLow);
      budget.stratus = deck;
      budget.stratusFraction = fraction;
      budget.stabilityIndex = index;
      budget.airTemperature = airTemperature;
      budget.airDensity = airDensity;
      budget.conductance = (referenceCoefficients ? referenceCoefficients[i] : exchangeCoefficientAt) * Math.max(windSpeed, gustiness);
      return 0;
    }
    for (let k = 0; k < K; k++) {
      const mass = pi * dSigma[k] / g;
      emissivity[k] = 1 - Math.exp(coupled ? -vaporCoupling * Math.max(0, q[k * C + i]) * mass : -tau0 * shape[k]);
      const water = cloudWater[k];
      if (cumulusSubcolumn && cuWaterLayer[k] > 0) {
        const wC = cuWaterLayer[k], fC = cuCoverLayer[k], ir = infrared[k], cuIr = memory ? rampInfrared[k] : ir;
        if (water > 0) {
          const fR = layerCover[k], fBoth = Math.min(fR, fC);
          cloudEmissivity[k] = fBoth * (1 - transmitted(ir * water / fR + cuIr * wC / fC)) + (fR - fBoth) * (1 - transmitted(ir * water / fR)) + (fC - fBoth) * (1 - transmitted(cuIr * wC / fC));
        } else cloudEmissivity[k] = fC * (1 - transmitted(cuIr * wC / fC));
      } else {
        cloudEmissivity[k] = water > 0 ? layerCover[k] * (1 - transmitted(infrared[k] * water / layerCover[k])) : 0;
      }
      const totalLayerWater = water + (cumulusSubcolumn ? cuWaterLayer[k] : 0);
      if (deck > 0 && k === deckK) cloudEmissivity[k] = fraction * (1 - transmitted(memory ? infrared[k] * (k >= replaced ? 0 : water) + rampInfrared[k] * ((cumulusSubcolumn && k < replaced ? cuWaterLayer[k] : 0) + deck) : infrared[k] * ((k >= replaced ? 0 : totalLayerWater) + deck))) + (1 - fraction) * cloudEmissivity[k];
      else if (k >= replaced) cloudEmissivity[k] *= 1 - fraction;
      const clear = 1 - cloudEmissivity[k];
      vaporEmissivity[k] = 1 - (1 - emissivity[k]) * clear;
      mixedEmissivity[k] = 1 - (1 - gasEmissivity[k]) * clear;
      temperature[k] = theta[k * C + i] * exnerLayer[k * C + i];
      netFlux[k] = solarPaths ? beam * (ozoneTaken[k] - (k > 0 ? ozoneTaken[k - 1] : 0)) : ozoneHeating * ozoneFraction[k];
      if (aerosolHeating > 0) netFlux[k] += aerosolHeating * profileV[k];
      if (aerosolHeatingN > 0) netFlux[k] += aerosolHeatingN * macProfileN[k];
    }
    if (lit) {
      let taken = 0;
      for (let k = 0; k < K; k++) {
        const through = vaporTaken[k];
        netFlux[k] += sunlit * (through - taken);
        taken = through;
      }
    } else if (solarPaths) {
      let taken = 0;
      for (let k = 0; k < K; k++) {
        const through = visibleVaporTaken[k] + nearInfraredTaken[k];
        netFlux[k] += beam * (through - taken);
        taken = through;
      }
    }
    if (layeredStep.active) {
      shortwave(clearSky, 0, 1, mu, surfaceAlbedo, diffuseAlbedo);
      for (const key of SHORTWAVE_KEYS) sky[key] = clearSky[key];
      clearShare = 0;
    }
    const cuActive = cumulusSubcolumn && cuFraction > 0 && cuPath > 0;
    const cuFrac = cuActive ? cuFraction : 0;
    let cuShare = 0;
    if (cuActive) {
      const cuInPath = cuPath / cuFrac, cuInDepth = cuDepth / cuFrac, cuAbsPath = 0.3 * -Math.expm1(-cuInPath / 0.3);
      if (cloudColumns) {
        const resolved = columns ? columnCover : 0;
        cloudyColumns(cuSky, spreadNodes, cuInDepth, cuAbsPath, mu, surfaceAlbedo, diffuseAlbedo, 1 - resolved);
        if (resolved > 0) {
          const both = columnDepth + cuInDepth, variance = (columnVariance * columnDepth * columnDepth + cloudSpread * cloudSpread * cuInDepth * cuInDepth) / (both * both);
          cloudyColumns(cuSky, lognormalNodes(variance), both, Math.min(0.35, columnPath + cuAbsPath), mu, surfaceAlbedo, diffuseAlbedo, resolved, true);
        }
      } else shortwave(cuSky, graySolar ? cloudScattering * (cloudPath + cuInPath) : cloudDepth + cuInDepth, Math.exp(-cloudSolarAbsorption * Math.min(0.35, cloudPath + cuAbsPath)), mu, surfaceAlbedo, diffuseAlbedo);
      cuShare = cuFrac * incident * cuSky.cloud / (cloudPath + cuInPath);
      clearShare *= 1 - cuFrac;
      for (const key of SHORTWAVE_KEYS) sky[key] = cuFrac * cuSky[key] + (1 - cuFrac) * sky[key];
    }
    if (deck > 0) {
      const over = replaced < K, path = over ? abovePath[replaced] : cloudPath, total = path + deck, deckDepth = (graySolar ? cloudScattering : (memory ? rampSolar : solarDepth)[deckK]) * deck;
      if (cloudColumns) {
        let resolved = columns ? columnCover : 0, depth = columnDepth, spread = columnVariance, water = columnPath;
        if (over) {
          const cover = aboveCover[replaced] > 0 ? aboveCover[replaced] : 1, sum = aboveDepth[replaced];
          depth = sum / cover;
          resolved = path > 0 && depth > COLUMN_DEPTH_FLOOR ? cover : 0;
          water = resolved > 0 ? aboveColumn[replaced] / cover : 0;
          spread = resolved > 0 ? Math.min(COLUMN_VARIANCE_CAP, Math.max(0, aboveSquare[replaced] / sum / depth - 1)) : 0;
        }
        cloudyColumns(decked, spreadNodes, deckDepth, deck, mu, surfaceAlbedo, diffuseAlbedo, 1 - resolved);
        if (resolved > 0) {
          const both = depth + deckDepth, variance = (spread * depth * depth + cloudSpread * cloudSpread * deckDepth * deckDepth) / (both * both);
          cloudyColumns(decked, lognormalNodes(variance), both, water + deck, mu, surfaceAlbedo, diffuseAlbedo, resolved, true);
        }
      } else shortwave(decked, graySolar ? cloudScattering * total : (over ? aboveSolar[replaced] : cloudDepth) + (memory ? rampSolar : solarDepth)[deckK] * deck, Math.exp(-cloudSolarAbsorption * total), mu, surfaceAlbedo, diffuseAlbedo);
      deckShare = fraction * incident * decked.cloud / total;
      clearShare *= 1 - fraction;
      cuShare *= 1 - fraction;
      sky.absorbed = fraction * decked.absorbed + (1 - fraction) * sky.absorbed;
      sky.down = fraction * decked.down + (1 - fraction) * sky.down;
      sky.direct = fraction * decked.direct + (1 - fraction) * sky.direct;
      sky.reflectance = fraction * decked.reflectance + (1 - fraction) * sky.reflectance;
      sky.cloud = fraction * decked.cloud + (1 - fraction) * sky.cloud;
      sky.visibleEscape = fraction * decked.visibleEscape + (1 - fraction) * sky.visibleEscape;
      sky.restEscape = fraction * decked.restEscape + (1 - fraction) * sky.restEscape;
      sky.visibleReflectance = fraction * decked.visibleReflectance + (1 - fraction) * sky.visibleReflectance;
    }
    let cloudHeating = 0;
    if (incident > 0 && sky.cloud > 0) {
      for (let k = 0; k < K; k++) {
        const kept = k >= replaced ? 0 : cloudWater[k], share = clearShare * cloudWater[k] + (cuShare > 0 ? cuShare * (cloudWater[k] + cuWaterLayer[k] / cuFrac) : 0) + deckShare * (k === deckK ? kept + deck : kept);
        netFlux[k] += share;
        cloudHeating += share;
      }
    }
    let upwardHeating = 0, upwardAerosol = 0, upwardAerosolN = 0, upwardOzoneHeating = 0;
    if (restLoss > 0 || visibleLoss > 0 || aerosolLossN > 0) {
      const rest = incident * sky.restEscape;
      for (let k = 0; k < K; k++) netFlux[k] += rest * upwardVapor[k];
      upwardAerosol = incident * sky.visibleEscape * aerosolLoss;
      if (upwardAerosol > 0) for (let k = 0; k < K; k++) netFlux[k] += upwardAerosol * profileV[k];
      if (aerosolLossN > 0) {
        upwardAerosolN = rest * (1 - restLoss) * aerosolLossN;
        for (let k = 0; k < K; k++) netFlux[k] += upwardAerosolN * macProfileN[k];
      }
      upwardOzoneHeating = incident * (sky.visibleEscape * (1 - aerosolLoss) + sky.visibleReflectance) * ozoneLoss;
      if (upwardOzoneHeating > 0) for (let k = 0; k < K; k++) netFlux[k] += upwardOzoneHeating * layerOzone[k] / ozoneColumnAmount;
      upwardHeating = rest * restLoss + upwardAerosol + upwardAerosolN + upwardOzoneHeating;
    }
    let shieldHeating = 0;
    if (shield.active) {
      const weight = (1 - fraction) * (1 - cuFrac) * columnCover;
      for (let k = 0; k < K; k++) {
        const downward = nearInfraredTaken[k] - (k > 0 ? nearInfraredTaken[k - 1] : 0);
        const change = k >= shield.top
          ? beam * (shield.direct * downward - downward + shield.diffuse * shieldedGas.down[k] + shield.upDirect * bandUpward[k] + shield.upDiffuse * shieldedGas.up[k])
          : beam * (shield.reflected * shieldedGas.climb[k] + shield.escape * bandUpward[k]);
        netFlux[k] += weight * change;
        shieldHeating += weight * change;
      }
    }
    let layeredHeating = 0, layeredClouds = 0, layeredSurface = 0, layeredDown = 0, layeredDirectFactor = 1, layeredReflected = 0;
    if (layeredStep.active) {
      const weight = beam * (1 - fraction) * (1 - cuFrac) * columnCover;
      for (let k = 0; k < K; k++) {
        const change = weight * layeredHeat[k];
        netFlux[k] += change;
        layeredHeating += change;
        if (cloudWater[k] > 0) layeredClouds += change;
      }
      layeredSurface = Math.max(weight * layeredStep.surface, -incident * sky.absorbed); layeredDown = Math.max(weight * layeredStep.down, -incident * sky.down);
      layeredDirectFactor = 1 - columnCover * (1 - (layeredStep.clearDirect > 0 ? layeredStep.cloudyDirect / layeredStep.clearDirect : 0)); layeredReflected = weight * layeredStep.reflected;
    }
    const absorbedSolar = incident * sky.absorbed + layeredSurface;
    beforeBands.set(netFlux);
    let outgoing = 0, back = 0, clearOutgoing = 0, escape = 0, clearEscape = 0;
    if (part === 'radiation') liftShare.fill(0);
    if (correlated) {
      for (let k = 0; k < K; k++) {
        const idx = k * C + i, dry = Math.max(0, 1 - Math.max(0, q[idx]));
        layerPaths(pathRow, pi * sigmaMid[k], pi * dSigma[k] / g, temperature[k], q[idx], layerOzone[k] * OZONE_CM_ATM, wellMixed[0] * dry, wellMixed[1] * dry, wellMixed[2] * dry, gasTable);
        for (let j = 0; j < paths.length; j++) paths[j][k] = pathRow[j];
      }
      if (chained) {
        for (let k = 0; k < K; k++) {
          const water = cloudWater[k], wC = cumulusSubcolumn ? cuWaterLayer[k] : 0, totalW = water + wC, decked = deck > 0 && k === deckK;
          const fUnion = cumulusSubcolumn ? (water > 0 && wC > 0 ? Math.max(layerCover[k], cuCoverLayer[k]) : water > 0 ? layerCover[k] : cuCoverLayer[k]) : layerCover[k];
          chainCover[k] = totalW > 0 && !decked ? fUnion * (k >= replaced ? 1 - fraction : 1) : 0;
          chainCloud[k] = chainCover[k] > 0 ? (cumulusSubcolumn ? cloudEmissivity[k] / chainCover[k] : cloudSpread > 0 ? 1 - transmitted(infrared[k] * water / layerCover[k]) : -Math.expm1(-infrared[k] * water / layerCover[k])) : 0;
          if (traceCloudPath !== null && chainCover[k] > 0 && totalW < fUnion * traceCloudPath) { const kept = Math.max(totalW / (fUnion * traceCloudPath), Math.min(1, TRACE_CHAIN_FLOOR / chainCover[k])); chainCloud[k] /= kept; chainCover[k] *= kept; }
          chainOutside[k] = decked ? cloudEmissivity[k] : 0;
          clearShareInverse[k] = chainCover[k] < 1 ? 1 / (1 - chainCover[k]) : 0;
          cloudShareInverse[k] = chainCover[k] > 0 ? 1 / chainCover[k] : 0;
          if (k === 0) continue;
          const a = chainCover[k - 1], b = chainCover[k], alpha = Math.exp(-(geopotential[(k - 1) * C + i] - geopotential[k * C + i]) / (g * decorrelation[i]));
          const both = a + b - (alpha * Math.max(a, b) + (1 - alpha) * (a + b - a * b));
          joint[0][k] = 1 - a - b + both; joint[1][k] = b - both; joint[2][k] = a - both; joint[3][k] = both;
        }
      }
      for (const row of gasTable.points) {
        for (let k = 0; k < K; k++) {
          const tau = LONGWAVE_CONSTANTS.diffusivity * (row[0] * paths[0][k] + row[1] * paths[1][k] + row[2] * paths[2][k] + row[3] * paths[3][k] + row[4] * paths[4][k] + row[5] * paths[5][k] + (cored ? coreDepth(row, paths, k) : 0));
          gasEmissivityG[k] = -Math.expm1(-tau);
          totalEmissivity[k] = 1 - (1 - gasEmissivityG[k]) * (1 - cloudEmissivity[k]);
          planck[k] = planckShare(row, temperature[k]) * STEFAN_BOLTZMANN * temperature[k] ** 4;
        }
        const surfaceUp = planckShare(row, surfaceT) * surfaceEmission;
        const [up, down] = chained ? chainPlanck(planck, gasEmissivityG, surfaceUp) : bandPlanck(planck, totalEmissivity, surfaceUp);
        outgoing += up; back += down;
        if (clearSkyPass) clearOutgoing += upwardPlanck(planck, gasEmissivityG, surfaceUp);
        if (part === 'radiation') {
          const surfaceShare = planckShare(row, surfaceT);
          escape += chained ? chainShare(gasEmissivityG, surfaceShare) : bandShare(totalEmissivity, surfaceShare);
          clearEscape += transmission(gasEmissivityG, surfaceShare);
        }
      }
    } else {
      const [outVapor, backVapor] = band(vaporFraction, vaporEmissivity, surfaceEmission);
      const [outGas, backGas] = band(gasFraction, mixedEmissivity, surfaceEmission);
      const [outWindow, backWindow] = band(window, cloudEmissivity, surfaceEmission);
      outgoing = outVapor + outGas + outWindow;
      back = backVapor + backGas + backWindow;
      if (clearSkyPass) clearOutgoing = upward(vaporFraction, emissivity, surfaceEmission) + upward(gasFraction, gasEmissivity, surfaceEmission) + window * surfaceEmission;
      if (part === 'radiation') {
        escape = bandShare(vaporEmissivity, vaporFraction) + bandShare(mixedEmissivity, gasFraction) + bandShare(cloudEmissivity, window);
        clearEscape = transmission(emissivity, vaporFraction) + transmission(gasEmissivity, gasFraction) + window;
      }
    }
    for (let k = 0; k < K; k++) longwave[k * C + i] = netFlux[k] - beforeBands[k];
    const sealed = !subgridInversion ? 0 : part === 'radiation' ? mlmLayer[i] : budget.mlmLayer;
    if (sealed > 0) {
      const moved = deck > 0 ? 1 : 1 - (part === 'radiation' ? mlmShare[i] : budget.mlmShare), from = sealed * C + i;
      handOff(netFlux, sealed, sealed + 1, moved); handOff(beforeBands, sealed, sealed + 1, moved); handOff(longwave, from, from + C, moved);
      if (part === 'radiation') handOff(liftShare, sealed, sealed + 1, moved);
    }
    if (clearSkyPass) {
      shortwave(clearSky, 0, 1, mu, surfaceAlbedo, diffuseAlbedo);
      const clearUpward = restLoss > 0 || visibleLoss > 0 || aerosolLossN > 0 ? incident * clearSky.restEscape * restLoss + incident * clearSky.visibleEscape * aerosolLoss + (aerosolLossN > 0 ? incident * clearSky.restEscape * (1 - restLoss) * aerosolLossN : 0) + (ozoneLoss > 0 ? incident * (clearSky.visibleEscape * (1 - aerosolLoss) + clearSky.visibleReflectance) * ozoneLoss : 0) : 0;
      budget.clearAbsorbedSolar = incident * clearSky.absorbed + ozoneHeating + vaporHeating + aerosolHeating + aerosolHeatingN + clearUpward;
      budget.clearSurfaceSolar = incident * clearSky.absorbed;
      budget.clearOutgoingLongwave = clearOutgoing;
    }
    netFlux[bottom] += sensible;
    const net = absorbedSolar - surfaceEmission + back - sensible - latentHeat * evaporation;
    budget.absorbedSolar = absorbedSolar + ozoneHeating + vaporHeating + aerosolHeating + aerosolHeatingN + cloudHeating + upwardHeating;
    budget.atmosphereSolar = ozoneHeating + vaporHeating + aerosolHeating + aerosolHeatingN + cloudHeating + upwardHeating;
    budget.aerosolSolar = aerosolHeating + aerosolHeatingN + upwardAerosol + upwardAerosolN;
    budget.ozoneSolar = ozoneHeating + upwardOzoneHeating;
    budget.vaporSolar = solarPaths ? beam * gasSplit.vapour : vaporHeating;
    budget.oxygenSolar = solarPaths ? beam * gasSplit.oxygen : 0;
    budget.carbonDioxideSolar = solarPaths ? beam * gasSplit.co2 : 0;
    budget.methaneSolar = solarPaths ? beam * gasSplit.methane : 0;
    budget.upwardGasSolar = (restLoss > 0 ? incident * sky.restEscape * restLoss : 0) + upwardOzoneHeating;
    budget.shieldedGasSolar = shieldHeating;
    if (shield.active) {
      budget.absorbedSolar += shieldHeating;
      budget.atmosphereSolar += shieldHeating;
    }
    if (layeredStep.active) {
      budget.absorbedSolar += layeredHeating;
      budget.atmosphereSolar += layeredHeating;
    }
    budget.downwardLongwave = back;
    budget.surfaceSolar = absorbedSolar;
    budget.escape = escape;
    budget.clearEscape = clearEscape;
    budget.cloudSolar = cloudHeating + layeredClouds;
    budget.outgoingLongwave = outgoing;
    budget.sensibleHeat = sensible;
    budget.evaporation = evaporation;
    budget.potentialEvaporation = qAir === null ? 0 : referenceEvaporation(absorbedSolar - surfaceEmission + back, airTemperature, qAir, pi, airDensity, (referenceCoefficients ? referenceCoefficients[i] : exchangeCoefficientAt) * Math.max(windSpeed, gustiness), cp, latentHeat);
    budget.surfaceFlux = net;
    budget.insolation = beam;
    budget.reflectedSolar = shield.active || layeredStep.active ? beam - budget.absorbedSolar : incident - absorbedSolar - cloudHeating - upwardHeating;
    budget.surfaceShortwave = incident * sky.down + layeredDown;
    budget.surfaceDirect = layeredStep.active ? Math.min(budget.surfaceShortwave, Math.max(0, incident * sky.direct * layeredDirectFactor)) : incident * sky.direct;
    budget.cloudReflectance = sky.reflectance + (layeredStep.active ? layeredReflected / incident : 0);
    const resolvedCover = cloudPath > 0 ? columnCover : 0;
    budget.cloudCover = cuFrac > 0 ? 1 - (1 - resolvedCover) * (1 - cuFrac) : resolvedCover;
    const lowResolved = cloudCover !== 'pdf' ? (lowPath > 0 ? 1 : 0) : exponential ? lowCumulative : cloudOverlap === 'maximumRandom' ? 1 - lowClear : lowMaximum;
    budget.lowCover = 1 - (1 - lowResolved) * (1 - fraction);
    budget.lowWater = lowPath + fraction * (deck - replacedLow);
    budget.stratus = deck;
    budget.stratusFraction = fraction;
    budget.stabilityIndex = index;
    return net;
  }

  /*
   * Heating tendencies of the layers and the evaporation tendency of the
   * lowest layer for the cells in range; the net surface flux of each
   * cell is left in `surfaceFlux` for the surface model to apply, with
   * the sunlight reaching the surface in `surfaceShortwave`, of which
   * `surfaceDirect` is the direct beam and `surfaceSolar` the part the
   * surface absorbs, and the stratocumulus deck's
   * water path and cover in `stratus` and `stratusFraction`, with the
   * EIS or ECTEI its cover follows in `stabilityIndex` (NaN where the
   * deck is not diagnosed: over land or full ice, without humidity or a
   * boundary layer, or with `stratus: false`). `depth` is the height of
   * each cell's boundary-layer top; `dt` is the physics step the
   * mixed-layer deck advances by. Each cell's absorbed, atmosphere-absorbed,
   * incoming and reflected sunlight and its outgoing longwave add to
   * `summed` (shared, one array per name in SUMMED) until restartSums;
   * readMeans(steps) turns the sums of that many steps into the per-cell
   * means meanAbsorbedSolar and meanOutgoingLongwave and the albedo
   * meanPlanetaryAlbedo, reflected over incoming summed (0 where no sun
   * rose). With clearSkyPass each column also finds its clear-sky
   * absorbed sunlight and outgoing longwave, the same column with no
   * resolved cloud, deck or cumulus (the clear two-stream; the vapour and
   * gas bands' upward pass without cloud emissivity and the open window),
   * summed in clearAbsorbedSolar and clearOutgoingLongwave, and readMeans
   * also gives meanShortwaveCloudEffect (absorbed less clear-sky absorbed)
   * and meanLongwaveCloudEffect (clear-sky less all-sky outgoing).
   * useCloudMask(mask) (this engine only; null clears it) weighs each
   * column's resolved water by mask.resolved[k] and its cumulus by
   * mask.cumulus[k] and gives it the deck mask.fraction and mask.deck in
   * place of the deck it diagnoses, for scripts/cloudClasses.mjs.
   * With surfaceLayer the sensible heat flux is that of the dry static
   * energy, ρ C_H U (c_p T_s − c_p T − g z) with z the lowest layer's
   * height (IFS Cy47r3 Part IV eq. 8.6), and the reference evaporation
   * takes referenceCoefficients. The evaporation takes the saturation
   * humidity at the skin times 1 − (1 − seaHumidity) o, o the cell's
   * `openSea` share (seaHumidity 0.98: COARE's salinity factor over open
   * water, Fairall et al. 2003). Each cell's surface buoyancy flux from
   * the sensible and latent fluxes, g/θ (H/(ρ c_p Π) + 0.61 θ E/ρ), goes
   * to `surfaceBuoyancy`.
   */
  function apply(state, out, windSpeed, totals, iFrom = 0, iTo = C, surfaceAlbedo = null, diffuseAlbedo = null, wetness = null, openSea = null, depth = null, dt = 0, callAlbedo = null) {
    const [pi, theta, , surfaceT] = state;
    const [, dTheta] = out;
    const q = state[4] ?? null, dQ = out[4] ?? null, qc = state[5] ?? null;
    const bottom = (K - 1) * C;
    if (totals) for (const name of ['absorbedSolar', 'atmosphereSolar', 'outgoingLongwave', 'sensibleHeat', 'evaporation', 'insolation', 'reflectedSolar']) totals[name] = 0;
    if (holding) { applyHeld(state, out, windSpeed, totals, iFrom, iTo, surfaceAlbedo, diffuseAlbedo, wetness, openSea, depth, dt, callAlbedo); return; }
    for (let i = iFrom; i < iTo; i++) {
      surfaceFlux[i] = column(i, pi[i], theta, surfaceT[i], windSpeed[i], tauCell[i], undefined, q && dQ ? q[bottom + i] : null, q && dQ ? q : null, q && dQ ? qc : null, surfaceAlbedo ? surfaceAlbedo[i] : albedo, diffuseAlbedo ? diffuseAlbedo[i] : surfaceAlbedo ? surfaceAlbedo[i] : albedo, wetness ? wetness[i] : 1, exchangeCoefficients ? exchangeCoefficients[i] : exchangeCoefficient, openSea ? openSea[i] : 0, depth ? depth[i] - geopotential[bottom + i] / g : 0, dt, boundaryTop ? boundaryTop[i] - geopotential[bottom + i] / g : 0);
      outgoing[i] = budget.outgoingLongwave;
      stratusPath[i] = budget.stratus;
      stratusCover[i] = budget.stratusFraction;
      stabilityIndex[i] = budget.stabilityIndex;
      mlmCover[i] = budget.mlmCover;
      mlmWater[i] = budget.mlmWater;
      mlmEntrainment[i] = budget.mlmEntrainment;
      mlmTop[i] = budget.mlmTop;
      mlmLayer[i] = budget.mlmLayer;
      mlmShare[i] = budget.mlmShare;
      deckLayer[i] = budget.deckLayer;
      deckFrom[i] = budget.deckFrom;
      stratiformShare[i] = budget.stratiform;
      lowCover[i] = budget.lowCover;
      lowWater[i] = budget.lowWater;
      evaporation[i] = budget.evaporation;
      sensibleHeat[i] = budget.sensibleHeat;
      surfaceBuoyancy[i] = budget.surfaceBuoyancy;
      potentialEvaporation[i] = budget.potentialEvaporation;
      surfaceShortwave[i] = budget.surfaceShortwave;
      surfaceDirect[i] = budget.surfaceDirect;
      surfaceSolar[i] = budget.surfaceSolar;
      for (let k = 0; k < K; k++) {
        const massPerArea = pi[i] * dSigma[k] / g;
        dTheta[k * C + i] += netFlux[k] / (cp * massPerArea) / exnerLayer[k * C + i];
      }
      if (q && dQ) dQ[bottom + i] += budget.evaporation * g / (pi[i] * dSigma[K - 1]);
      summed.absorbedSolar[i] += budget.absorbedSolar;
      summed.atmosphereSolar[i] += budget.atmosphereSolar;
      summed.outgoingLongwave[i] += budget.outgoingLongwave;
      summed.insolation[i] += budget.insolation;
      summed.reflectedSolar[i] += budget.reflectedSolar;
      if (clearSkyPass) {
        summed.clearAbsorbedSolar[i] += budget.clearAbsorbedSolar;
        summed.clearOutgoingLongwave[i] += budget.clearOutgoingLongwave;
      }
      if (totals) {
        const a = mesh.areaCell[i];
        totals.absorbedSolar += a * budget.absorbedSolar;
        totals.atmosphereSolar += a * budget.atmosphereSolar;
        totals.outgoingLongwave += a * budget.outgoingLongwave;
        totals.sensibleHeat += a * budget.sensibleHeat;
        totals.evaporation += a * budget.evaporation;
        totals.insolation += a * budget.insolation;
        totals.reflectedSolar += a * budget.reflectedSolar;
      }
    }
  }

  /*
   * apply() when radiationEvery holds the radiation: every step each
   * column diagnoses its cloud and steps its deck under the current sun
   * and takes its surface fluxes of heat and vapour; at a step whose
   * number is a multiple of radiationEvery (and at a column's first) the
   * full longwave and shortwave run under callCosZenith's sun with the
   * direct albedos `callAlbedo` for that cosine, and the layers' heating
   * and the surface and top-of-atmosphere fluxes are kept. Between calls
   * the shortwave scales by the cosine of the zenith angle times the
   * sun's distance factor over the call's (held.mu keeps the call's
   * product), and a change in the surface's emission since the call,
   * σT⁴ less the call's, is absorbed by the layers in the shares the
   * call found and the rest reaches space (Hogan and Bozzo 2015): the
   * layers' longwave heating, the downward longwave at the surface and
   * the column's emission otherwise stay the call's.
   */
  function applyHeld(state, out, windSpeed, totals, iFrom, iTo, surfaceAlbedo, diffuseAlbedo, wetness, openSea, depth, dt, callAlbedo) {
    const [pi, theta, , surfaceT] = state;
    const [, dTheta] = out;
    const q = state[4] ?? null, dQ = out[4] ?? null, qc = state[5] ?? null;
    const bottom = (K - 1) * C, index = Math.round(now / dt), start = index - index % radiationEvery;
    for (let i = iFrom; i < iTo; i++) {
      const qAir = q && dQ ? q[bottom + i] : null, direct = surfaceAlbedo ? surfaceAlbedo[i] : albedo, diffuse = diffuseAlbedo ? diffuseAlbedo[i] : surfaceAlbedo ? surfaceAlbedo[i] : albedo;
      const args = [i, pi[i], theta, surfaceT[i], windSpeed[i], tauCell[i]], rest = [wetness ? wetness[i] : 1, exchangeCoefficients ? exchangeCoefficients[i] : exchangeCoefficient, openSea ? openSea[i] : 0, depth ? depth[i] - geopotential[bottom + i] / g : 0, dt, boundaryTop ? boundaryTop[i] - geopotential[bottom + i] / g : 0];
      column(...args, undefined, qAir, q && dQ ? q : null, q && dQ ? qc : null, direct, diffuse, ...rest, 'deck');
      stratusPath[i] = budget.stratus;
      stratusCover[i] = budget.stratusFraction;
      stabilityIndex[i] = budget.stabilityIndex;
      mlmCover[i] = budget.mlmCover;
      mlmWater[i] = budget.mlmWater;
      mlmEntrainment[i] = budget.mlmEntrainment;
      mlmTop[i] = budget.mlmTop;
      mlmLayer[i] = budget.mlmLayer;
      mlmShare[i] = budget.mlmShare;
      deckLayer[i] = budget.deckLayer;
      deckFrom[i] = budget.deckFrom;
      stratiformShare[i] = budget.stratiform;
      lowCover[i] = budget.lowCover;
      lowWater[i] = budget.lowWater;
      evaporation[i] = budget.evaporation;
      sensibleHeat[i] = budget.sensibleHeat;
      surfaceBuoyancy[i] = budget.surfaceBuoyancy;
      const sensible = budget.sensibleHeat, evaporated = budget.evaporation, airTemperature = budget.airTemperature, airDensity = budget.airDensity, conductance = budget.conductance;
      const emission = seaIceTile !== null && seaIceTile.area[i] > 0 && seaIceTile.area[i] < 1
        ? seaIceTile.area[i] * STEFAN_BOLTZMANN * seaIceTile.iceT[i] ** 4 + (1 - seaIceTile.area[i]) * STEFAN_BOLTZMANN * seaIceTile.leadT[i] ** 4
        : STEFAN_BOLTZMANN * surfaceT[i] * surfaceT[i] * surfaceT[i] * surfaceT[i];
      if (!(held.step[i] >= start && held.step[i] <= index)) {
        const mu = callCosZenith(i, dt);
        callSunlight.beam = strength * mu; callSunlight.mu = callSunlight.beam / strength;
        column(...args, callSunlight, qAir, q && dQ ? q : null, q && dQ ? qc : null, callAlbedo ? callAlbedo[i] : direct, diffuse, ...rest, 'radiation');
        held.step[i] = index; held.mu[i] = mu * distance; held.emission[i] = emission;
        held.absorbed[i] = budget.surfaceSolar; held.back[i] = budget.downwardLongwave; held.outgoing[i] = budget.outgoingLongwave; held.escape[i] = budget.escape;
        held.down[i] = budget.surfaceShortwave; held.direct[i] = budget.surfaceDirect;
        held.atmosphere[i] = budget.atmosphereSolar; held.top[i] = budget.absorbedSolar; held.reflected[i] = budget.reflectedSolar;
        held.clearAbsorbed[i] = budget.clearAbsorbedSolar; held.clearOutgoing[i] = budget.clearOutgoingLongwave; held.clearEscape[i] = budget.clearEscape;
        for (let k = 0; k < K; k++) { held.shortwave[k * C + i] = beforeBands[k]; held.share[k * C + i] = liftShare[k]; }
      }
      const scale = held.mu[i] > 0 ? distance * cosZenith(i) / held.mu[i] : 0, lift = emission - held.emission[i];
      const absorbed = scale * held.absorbed[i], back = held.back[i], net = absorbed - emission + back - sensible - latentHeat * evaporated;
      const top = scale * held.top[i], atmosphere = scale * held.atmosphere[i], reflected = scale * held.reflected[i], rising = held.outgoing[i] + held.escape[i] * lift, beam = insolation(i);
      surfaceFlux[i] = net;
      outgoing[i] = rising;
      potentialEvaporation[i] = qAir === null ? 0 : referenceEvaporation(absorbed - emission + back, airTemperature, qAir, pi[i], airDensity, conductance, cp, latentHeat);
      surfaceShortwave[i] = scale * held.down[i];
      surfaceDirect[i] = scale * held.direct[i];
      surfaceSolar[i] = absorbed;
      for (let k = 0; k < K; k++) {
        const massPerArea = pi[i] * dSigma[k] / g, idx = k * C + i;
        dTheta[idx] += (scale * held.shortwave[idx] + longwave[idx] + held.share[idx] * lift + (k === K - 1 ? sensible : 0)) / (cp * massPerArea) / exnerLayer[idx];
      }
      if (q && dQ) dQ[bottom + i] += evaporated * g / (pi[i] * dSigma[K - 1]);
      summed.absorbedSolar[i] += top;
      summed.atmosphereSolar[i] += atmosphere;
      summed.outgoingLongwave[i] += rising;
      summed.insolation[i] += beam;
      summed.reflectedSolar[i] += reflected;
      if (clearSkyPass) {
        summed.clearAbsorbedSolar[i] += scale * held.clearAbsorbed[i];
        summed.clearOutgoingLongwave[i] += held.clearOutgoing[i] + held.clearEscape[i] * lift;
      }
      if (totals) {
        const a = mesh.areaCell[i];
        totals.absorbedSolar += a * top;
        totals.atmosphereSolar += a * atmosphere;
        totals.outgoingLongwave += a * rising;
        totals.sensibleHeat += a * sensible;
        totals.evaporation += a * evaporated;
        totals.insolation += a * beam;
        totals.reflectedSolar += a * reflected;
      }
    }
  }

  function readMeans(steps) {
    for (let i = 0; i < C; i++) {
      meanAbsorbedSolar[i] = summed.absorbedSolar[i] / steps;
      meanOutgoingLongwave[i] = summed.outgoingLongwave[i] / steps;
      meanPlanetaryAlbedo[i] = summed.insolation[i] > 0 ? summed.reflectedSolar[i] / summed.insolation[i] : 0;
      if (clearSkyPass) {
        meanShortwaveCloudEffect[i] = (summed.absorbedSolar[i] - summed.clearAbsorbedSolar[i]) / steps;
        meanLongwaveCloudEffect[i] = (summed.clearOutgoingLongwave[i] - summed.outgoingLongwave[i]) / steps;
      }
    }
  }

  function restartSums() {
    for (const name of [...SUMMED, ...CLEAR_SUMMED]) summed[name].fill(0);
  }

  function useBoundaryLayer(regime, mixingTop, buoyancyFlux = null, friction = null) {
    boundaryRegime = regime;
    boundaryTop = mixingTop;
    boundaryBuoyancy = buoyancyFlux;
    boundaryFriction = friction;
  }

  function useCloudMask(mask) {
    cloudMask = mask;
  }

  function useCondensation(settings) {
    condensing = settings;
  }

  function useCloudIce(share) {
    if (memory && !share) throw new Error("cloudPhase 'memory' needs moist.iceDeposition: the memory is the share of each layer's cloud that is ice");
    cloudIce = share;
  }

  function useCumulus(cover, water) {
    const on = cumulusCloud && cloudCover === 'pdf' && cover && water;
    cumulusCover = on ? cover : null;
    cumulusWater = on ? water : null;
  }

  const deckGates = { subsidenceSmoothing, subsidenceMemory, stratusSubsidence, minimumInversion, ceilingInversion: ceilingJump, gateMemory, deckRest, deckReentry, cumulusCeiling, deckRegime, deckBypass, stratusWaterMax };
  return { setTime, aerosolFields: macFields, aerosolProfiles: mac ? { heights: macHeights, fine: macFine, coarse: macCoarse, visible: macProfileV, nearInfrared: macProfileN, optics: macOptics } : null, seaDropletRadius: optics.seaDropletRadius, dmsTwomey, sun, cosZenith, callCosZenith, radiationEvery, shortwave: shortwaveScheme, held, insolation, column, apply, readMeans, restartSums, summed, clearSkyPass, useCloudMask, useCondensation, solarDepth, infrared, meanAbsorbedSolar, meanOutgoingLongwave, meanPlanetaryAlbedo, meanShortwaveCloudEffect, meanLongwaveCloudEffect, useCumulus, useCloudIce, useBoundaryLayer, longwave, layerCover, lowCover, lowWater, deckGates, layerFlux: netFlux, surfaceFlux, outgoing, surfaceShortwave, surfaceDirect, surfaceSolar, evaporation, sensibleHeat, potentialEvaporation, surfaceBuoyancy, stratus: stratusPath, stratusFraction: stratusCover, stabilityIndex, mlmCover, mlmWater, mlmEntrainment, mlmSubsidence, mlmHeight, mlmGate, mlmTop, mlmLayer, mlmShare, deckLayer, deckFrom, deckInversion, deckCloud, deckResolved, stratiform: stratiformShare, stratusLayer, stabilityLayer, budget, emissivity, opticalDepth, ozoneFraction, shared: { outgoing: outgoingBuffer, surfaceShortwave: shortwaveBuffer, surfaceSolar: solarBuffer, evaporation: evaporationBuffer, sensibleHeat: sensibleBuffer, surfaceBuoyancy: surfaceBuoyancyBuffer, stratus: stratusBuffer, stratusFraction: coverBuffer, stabilityIndex: indexBuffer, mlmCover: mlmCoverBuffer, mlmWater: mlmWaterBuffer, mlmEntrainment: mlmEntrainmentBuffer, mlmSubsidence: mlmSubsidenceBuffer, mlmHeight: mlmHeightBuffer, mlmGate: mlmGateBuffer, mlmTop: mlmTopBuffer, mlmLayer: mlmLayerBuffer, mlmShare: mlmShareBuffer, deckLayer: deckLayerBuffer, deckFrom: deckFromBuffer, stratiform: stratiformBuffer, longwave: longwaveBuffer, summed: summedBuffers, held: heldBuffer } };
}
