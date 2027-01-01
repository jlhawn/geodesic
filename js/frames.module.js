/*
 * The page and the model worker talk as client and server. The page
 * subscribes to what it draws,
 *   { type: 'subscribe', subscription: { level, depth, fields, diagnostics } },
 * with level 'surface' (the lowest layer) or a pressure in hPa, depth
 * 'surface' (the mixed layer) or a depth in metres for the ocean
 * fields that vary with depth, fields a list of names from FIELDS, and
 * diagnostics true while it shows the global summary. Every frame the
 * worker posts carries exactly that:
 *   { type: 'frame', frame, time, day, level, depth, engine, pause, fields: { name: Float32Array }, diagnostics }
 * with diagnostics null unless subscribed and pause the worker's idle
 * time after each GPU step in ms. A frame built before the latest
 * subscription arrived may lack a field the page now wants. The page
 * also reports { type: 'pace', late } once a second while it runs.
 */
export const FIELDS = {
  temperature: 'air temperature at the level, K',
  height: 'geopotential height of the level, m',
  humidity: 'relative humidity at the level, fraction',
  speed: 'wind speed at the level, m/s',
  wind: 'wind at the level, m/s, three components per cell',
  dewPoint: 'dew point at the level, K',
  wetBulb: 'wet-bulb temperature at the level, K',
  misery: 'heat index above 26.7 °C, wind chill below 10 °C, air temperature between, at the level, K',
  vertical: 'vertical velocity at the level, m/s, positive upward, averaged with the neighbouring cells and over a two-hour memory',
  ps: 'surface pressure, Pa',
  mslp: 'sea-level pressure, Pa',
  water: 'precipitable water, kg/m²',
  cloud: 'column cloud water: the resolved condensate, the cumulus cloud\'s condensate times its cover and the stratocumulus deck\'s water times its cover, kg/m²',
  cloudLow: 'the resolved condensate in the layers below 800 hPa, kg/m²',
  cloudMid: 'the resolved condensate in the layers between 800 and 500 hPa, kg/m²',
  cloudHigh: 'the resolved condensate in the layers above 500 hPa, kg/m²',
  cloudCumulus: 'the cumulus cloud\'s condensate times its cover, kg/m²',
  cloudDeck: 'the stratocumulus deck\'s water times its cover, kg/m²',
  cloudTop: 'height above sea level where light from above first meets the column\'s cloud, averaged over where it does, 0 where the column is less than 1% opaque, m',
  cloudBase: 'height above sea level where light from below first meets the column\'s cloud, averaged over where it does, 0 where the column is less than 1% opaque, m',
  rain: 'recent rain, mm, with a three-hour exponential memory',
  radar: 'weather radar precipitation rate, mm/h, with a 45-minute exponential memory',
  precipType: 'precipitation phase diagnosed from the column temperature profile: 0 rain, 1 wintry mix, 2 ice, 3 snow',
  ice: 'sea-ice thickness over the part of the cell the ice covers, m',
  concentration: 'sea-ice concentration, the fraction of the cell the ice covers, 0 to 1',
  albedo: 'surface albedo for diffuse light',
  shortwave: 'sunlight reaching the surface, W/m²',
  longwave: 'outgoing longwave radiation, W/m²',
  soil: 'land water, kg/m²: the surface layer, the root zone and the deep store together',
  snow: 'snow water, kg/m²',
  vegetation: 'vegetation cover, 0 (bare ground) to 1 (dense forest)',
  sst: 'sea temperature at the depth, K',
  sss: 'sea surface salinity, psu',
  layerDepth: 'mixed layer depth, m',
  thermocline: 'thermocline depth, m',
  ssh: 'sea surface height, m',
  current: 'current speed at the depth, m/s',
  currents: 'current at the depth, m/s, three components per cell',
  upwelling: 'vertical velocity at the depth, m/s, positive upward, from the ocean\'s layer mass fluxes, its running mean over upwellingTimescale(depth): 5 days at 50 m and above, 30 days from 150 m down',
  surfaceT: 'surface temperature: the skin of the sea, the sea ice or the ground, K',
  precipitation: 'precipitation over the model\'s last step as a rate, mm/d',
  latentHeat: 'surface latent heat flux, the evaporation times the latent heat of vaporization, W/m², positive upward',
  sensibleHeat: 'surface sensible heat flux, W/m², positive upward',
  t2m: 'air temperature 2 m above the ground, interpolated between the skin and the lowest layer along the surface layer\'s heat profile as the IFS interpolates its 2 m temperature: the WMO\'s open-terrain roughness (z0m 0.03 m, z0h 0.003 m) where the cell\'s z0m exceeds 0.03 m, the profile uniform above z/L = 5, and L from the exchange\'s own z/L, which no cap limits (NaN under the fixed exchange), K',
  zonalStress: 'eastward surface stress of the air on the surface, reconstructed at the cell from the edges\' as the wind is, N/m²',
  meridionalStress: 'northward surface stress of the air on the surface, reconstructed at the cell from the edges\' as the wind is, N/m²',
  dust: 'column mineral dust optical depth at 550 nm',
  seaSalt: 'column sea-salt optical depth at 550 nm',
  smoke: 'column wildfire smoke optical depth at 550 nm',
  dms: 'column marine DMS sulfate optical depth at 550 nm',
  aerosol: 'column total aerosol optical depth at 550 nm (fine plus coarse)',
  inp: 'ice-nucleating particle freezing factor (0 to 1)',
  ccn: 'cloud condensation nuclei optical depth proxy (sea salt plus half fine mode)',
  dropletRadius: 'diagnosed liquid cloud droplet effective radius, um',
  meltPond: 'open sea-ice melt pond areal fraction over ice, 0 to 0.5',
  canopyWater: 'rainwater intercepted on vegetation canopy, kg/m²',
  chlorophyll: 'surface ocean phytoplankton chlorophyll concentration, mg/m³',
  nutrients: 'surface ocean normalized nutrient concentration, 0 to 1',
  riverDischarge: 'routed river volumetric discharge along the drainage network, m³/s',
  groundwater: 'subsurface groundwater reservoir storage beneath land, kg/m²',
};

export const LEVEL_FIELDS = new Set(['temperature', 'height', 'humidity', 'speed', 'wind', 'dewPoint', 'wetBulb', 'misery', 'vertical']);
export const OCEAN_FIELDS = new Set(['sst', 'sss', 'layerDepth', 'thermocline', 'ssh', 'current', 'currents', 'upwelling', 'chlorophyll', 'nutrients', 'groundwater']);
export const DEPTH_FIELDS = new Set(['sst', 'current', 'currents', 'upwelling']);

// A layer's group goes by the pressure at its middle, Pa.
export const CLOUD_LOW_PRESSURE = 80000, CLOUD_HIGH_PRESSURE = 50000;
export const CLOUD_TYPES = ['cloudLow', 'cloudMid', 'cloudHigh', 'cloudCumulus', 'cloudDeck'];
// The cloud overlays' legend ranges, g/m², the top near the 95th percentile of the cells holding each type.
export const CLOUD_RANGES = { cloud: 100, cloudLow: 200, cloudMid: 500, cloudHigh: 400, cloudCumulus: 40, cloudDeck: 150 };

// The cloud water path, kg/m², over which a column's opacity rises by a factor e, and the opacity below which it counts as clear.
export const CLOUD_OPACITY_PATH = 0.040, CLOUD_SEEN = 0.01;

/*
 * Whether a frame still comes from a finite model. A model gone non-finite
 * fills every prognostic field within a few steps, so each field is read
 * on a stride of FINITE_STRIDE and counts as gone when most of those
 * samples are not numbers; the ocean's fields are left out, as they carry
 * NaN over land by design, and the mean surface temperature, when the
 * diagnostics carry it, is read whole.
 */
export const FINITE_STRIDE = 61;
export function frameIsFinite(fields, diagnostics = null) {
  if (diagnostics && diagnostics.meanSurfaceT !== undefined && !Number.isFinite(diagnostics.meanSurfaceT)) return false;
  for (const [name, values] of Object.entries(fields)) {
    if (OCEAN_FIELDS.has(name) || !values || typeof values.length !== 'number') continue;
    let bad = 0, seen = 0;
    for (let i = 0; i < values.length; i += FINITE_STRIDE) { seen++; if (!Number.isFinite(values[i])) bad++; }
    if (seen && 2 * bad > seen) return false;
  }
  return true;
}

/*
 * Where light first meets a column's cloud, for layers k = 0 (top) to K-1
 * (bottom) with mid heights z[k] above sea level over ground at 'ground':
 * each layer spans halfway to its neighbours (the top layer as far above
 * its middle as halfway down, the bottom one down to the ground) and holds
 * the cloud water path[k], kg/m², and the deck's path joins the lowest
 * layer reaching deckTop (the top layer if none does). With the opacity
 * 1 - exp(-P / CLOUD_OPACITY_PATH) of a path P, light from above stops in a
 * layer with the layer's own opacity times the clearness of all above it;
 * out[0] is that layer's upper bound averaged with those weights, which
 * sum to the column's opacity, and out[1] the same for light from below
 * and lower bounds. Both are 0 where the column is less than CLOUD_SEEN
 * opaque.
 */
export function visibleCloudHeights(K, z, ground, path, deck, deckTop, out) {
  let total = deck;
  for (let k = 0; k < K; k++) total += path[k];
  const opacity = 1 - Math.exp(-total / CLOUD_OPACITY_PATH);
  out[0] = 0; out[1] = 0;
  if (opacity < CLOUD_SEEN) return out;
  let below = 0, fromBelow = 1, left = deck, top = 0, base = 0;
  for (let k = K - 1; k >= 0; k--) {
    const lower = k === K - 1 ? ground : 0.5 * (z[k] + z[k + 1]);
    const upper = k === 0 ? z[0] + 0.5 * (z[0] - z[1]) : 0.5 * (z[k] + z[k - 1]);
    let p = path[k];
    if (left > 0 && (upper >= deckTop || k === 0)) { p += left; left = 0; }
    if (p > 0) {
      const through = Math.exp(-p / CLOUD_OPACITY_PATH);
      base += fromBelow * (1 - through) * lower;
      fromBelow *= through;
      top += Math.exp(-Math.max(0, total - below - p) / CLOUD_OPACITY_PATH) * (1 - through) * upper;
      below += p;
    }
  }
  out[0] = top / opacity; out[1] = base / opacity;
  return out;
}

export const RAIN_MEMORY = 3 * 3600;
export const RADAR_MEMORY = 45 * 60;
export const VERTICAL_MEMORY = 2 * 3600;
export const UPWELLING_FAST = 5 * 86400, UPWELLING_SLOW = 30 * 86400;
export const UPWELLING_FAST_DEPTH = 50, UPWELLING_SLOW_DEPTH = 150;
export const SURFACE_UPWELLING_DEPTH = 50;
export const SURFACE_VERTICAL_SIGMA = 0.9;

/*
 * The upwelling memory of a layer's base is the running mean of the
 * vertical velocity there, folded in at each frame as memory ← memory +
 * α·(value − memory). Its timescale runs from UPWELLING_FAST at
 * UPWELLING_FAST_DEPTH and above to UPWELLING_SLOW at UPWELLING_SLOW_DEPTH
 * and below, linear in depth between. α is the larger of the
 * exponential's 1 − exp(−Δt / timescale) and the plain mean's
 * 1 / (folds + 1), `folds` being how many frames the memory already
 * holds, so a memory that has just restarted is the mean of its frames
 * until they span the timescale.
 */
export function upwellingTimescale(depth) {
  const share = Math.min(1, Math.max(0, (depth - UPWELLING_FAST_DEPTH) / (UPWELLING_SLOW_DEPTH - UPWELLING_FAST_DEPTH)));
  return UPWELLING_FAST + share * (UPWELLING_SLOW - UPWELLING_FAST);
}
export function upwellingWeight(dt, folds, timescale) {
  return Math.max(1 - Math.exp(-dt / timescale), 1 / (folds + 1));
}
