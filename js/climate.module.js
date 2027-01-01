import { Grid } from "./grid.module.js";
import { initUnifiedViewer } from "./unifiedViewer.module.js";
import { createWindParticles } from "./windParticles.module.js";
import { stateName, decodeState, encodeState, listedStates, stateDay, groupArrays } from './stateFile.module.js';
import { seasonPhrase } from "./levels.module.js";
import { sigmaInterfaces } from "./dynamics/sigmaCore.module.js";
import { HYBRID_LAYERS } from "./ocean/column.module.js";
import { sunDirection, orbitOf, DAY, YEAR } from "./physics/radiation.module.js";
import { createDisplayClock } from "./displayClock.module.js";
import { listSnapshots, saveSnapshot, getSnapshot, renameSnapshot, deleteSnapshot, cloneSnapshot, listRuns, deleteRun, messageState, toSnapshot, restoreMessage, exportState } from "./snapshots.module.js";
import { Stats } from "./stats.module.js";
import { pickDevice, isMobileBrowser, probeN, PROBE_VERSION, DESKTOP_MAX_N, MOBILE_MAX_N } from "./deviceChoice.module.js";
import { defaultRunFor } from "./defaultRun.module.js";
import { CLOUD_RANGES, CLOUD_OPACITY_PATH } from "./frames.module.js";
import { buildRiverNetworkFromGrid, accumulateDiagnosticDischarge } from "./ocean/river.module.js";
import { createCrossSectionView } from "./crossSectionView.module.js";

const WIND_MAX = { surface: 25, 1000: 30, 850: 40, 700: 40, 500: 50, 250: 70, 70: 100, 10: 150 };
const VERTICAL_MAX = { surface: 10, 1000: 3, 850: 10, 700: 10, 500: 10, 250: 10, 70: 3, 10: 1 };
const LEVEL_KEYS = [1000, 850, 700, 500, 250, 70, 10], LEVEL_TOP = 10, LEVEL_BOTTOM = 1000, DEPTH_BOTTOM = 5500;
/*
 * A table keyed by the standard levels, read at any pressure by
 * interpolation in ln p (clamped beyond the ends), element by element
 * for a range; 'surface' has its own entry.
 */
function atLevel(table, level) {
  if (level === 'surface') return table.surface;
  const p = Math.min(LEVEL_BOTTOM, Math.max(LEVEL_TOP, Number(level)));
  let k = 0;
  while (k < LEVEL_KEYS.length - 2 && LEVEL_KEYS[k + 1] > p) k++;
  const a = LEVEL_KEYS[k], b = LEVEL_KEYS[k + 1], t = Math.log(a / p) / Math.log(a / b);
  const mix = (x, y) => x + t * (y - x);
  return Array.isArray(table[a]) ? table[a].map((x, j) => mix(x, table[b][j])) : mix(table[a], table[b]);
}
/*
 * The sliders give every model layer the same width: the level slider
 * runs over the running model's σ interfaces from 1000 hPa up to the
 * 10 hPa one, interpolating in ln p within a layer, and the depth slider
 * over the ocean layers' nominal bases — the mixed layer, the interior
 * layers' subtropical bases above the bottom, and the bottom.
 */
const levelStops = (levels) => Array.from(levels, (sigma) => Math.round(LEVEL_BOTTOM * sigma)).filter((p) => p >= LEVEL_TOP);
let LEVEL_STOPS = levelStops(sigmaInterfaces());
const DEPTH_STOPS = [0, 60, ...new Set(Array.from(HYBRID_LAYERS.depths, Math.round).filter((depth) => depth > 60 && depth < DEPTH_BOTTOM)), DEPTH_BOTTOM];
function levelFromSlider(t) {
  const m = (LEVEL_STOPS.length - 1) * (1 - Math.min(1, Math.max(0, t))), i = Math.min(LEVEL_STOPS.length - 2, Math.floor(m)), fraction = m - i;
  return Math.round(LEVEL_STOPS[i] * Math.pow(LEVEL_STOPS[i + 1] / LEVEL_STOPS[i], fraction));
}
function sliderFromLevel(level) {
  let i = 0;
  while (i < LEVEL_STOPS.length - 2 && LEVEL_STOPS[i + 1] < level) i++;
  return Math.min(1, Math.max(0, 1 - (i + Math.log(level / LEVEL_STOPS[i]) / Math.log(LEVEL_STOPS[i + 1] / LEVEL_STOPS[i])) / (LEVEL_STOPS.length - 1)));
}
function depthFromSlider(t) {
  const m = (DEPTH_STOPS.length - 1) * Math.min(1, Math.max(0, t)), i = Math.min(DEPTH_STOPS.length - 2, Math.floor(m)), fraction = m - i;
  return Math.max(1, Math.round(DEPTH_STOPS[i] + fraction * (DEPTH_STOPS[i + 1] - DEPTH_STOPS[i])));
}
function sliderFromDepth(depth) {
  let i = 0;
  while (i < DEPTH_STOPS.length - 2 && DEPTH_STOPS[i + 1] < depth) i++;
  return Math.min(1, Math.max(0, (i + (depth - DEPTH_STOPS[i]) / (DEPTH_STOPS[i + 1] - DEPTH_STOPS[i])) / (DEPTH_STOPS.length - 1)));
}
const validLevel = (value) => (value === 'surface' ? 'surface' : Number(value) >= LEVEL_TOP && Number(value) <= LEVEL_BOTTOM ? Number(value) : null);
const validDepth = (value) => (value === 'surface' ? 'surface' : Number(value) >= 1 && Number(value) <= DEPTH_BOTTOM ? Number(value) : null);
const TEMP_RANGE = { surface: [-35, 35], 1000: [-35, 35], 850: [-45, 25], 700: [-55, 15], 500: [-65, 5], 250: [-85, -25], 70: [-95, -35], 10: [-75, 5] };
const FIXED_TEMP_RANGE = [-85, 45];
const CELSIUS = -273.15;
const REFERENCE_SPEED = { surface: 15, 1000: 20, 850: 25, 700: 25, 500: 30, 250: 40, 70: 50, 10: 60 };

const OVERLAYS = {
  wind: { label: 'Wind speed', short: 'WIND', unit: 'm/s', kind: 'sequential', palette: 'plasma', field: 'speed', scale: 1, range: (level) => [0, atLevel(WIND_MAX, level)] },
  temp: { label: 'Temperature', short: 'TEMP', unit: '°C', kind: 'sequential', palette: 'thermal', field: 'temperature', scale: 1, offset: CELSIUS, range: (level, s) => (s?.tempScale === 'level' ? atLevel(TEMP_RANGE, level) : FIXED_TEMP_RANGE) },
  rh: { label: 'Relative humidity', short: 'RH', unit: '%', kind: 'sequential', palette: 'moisture', field: 'humidity', scale: 100, range: () => [0, 100] },
  vertical: { label: 'Vertical motion', short: 'W', unit: 'cm/s', kind: 'diverging', palette: 'blue-gray-red', field: 'vertical', scale: 100, decimals: 1, range: (level) => [-atLevel(VERTICAL_MAX, level), atLevel(VERTICAL_MAX, level)] },
  mi: { label: 'Misery index', short: 'MI', unit: '°C', kind: 'sequential', palette: 'spectrum', field: 'misery', scale: 1, offset: CELSIUS, range: () => [-40, 45] },
  wbt: { label: 'Wet-bulb temperature', short: 'WBT', unit: '°C', kind: 'sequential', palette: 'spectrum', field: 'wetBulb', scale: 1, offset: CELSIUS, range: () => [-40, 35] },
  dp: { label: 'Dew point', short: 'DP', unit: '°C', kind: 'sequential', palette: 'spectrum', field: 'dewPoint', scale: 1, offset: CELSIUS, range: () => [-40, 30] },
  radar: { label: 'Weather radar', short: 'RADAR', unit: 'mm/h', kind: 'radar', field: 'radar', fields: ['radar', 'precipType'], scale: 1, decimals: 1, range: () => [0, 15], logRange: () => [0.1, 30], log: true, radarFade: [0.03, 0.20, 0.45], radarSmooth: true },
  rain: { label: 'Recent rain', short: 'RAIN', unit: 'mm', kind: 'radar', field: 'rain', fields: ['rain', 'precipType'], scale: 1, decimals: 1, range: () => [0, 20], logRange: () => [0.2, 30], log: true, radarFade: [0.04, 0.35, 0.60] },
  tpw: { label: 'Total precipitable water', short: 'TPW', unit: 'kg/m²', kind: 'sequential', palette: 'moisture', field: 'water', scale: 1, range: () => [0, 60] },
  tcw: { label: 'Total cloud water', short: 'TCW', unit: 'g/m²', kind: 'sequential', palette: 'inferno', field: 'cloud', scale: 1000, range: () => [0, 500], logRange: () => [5, 500] },
  cloudcover: { label: 'All clouds', short: 'CLOUD', unit: 'g/m²', kind: 'clouds', field: 'cloud', scale: 1000, range: () => [0, COVER_RANGE] },
  cloudlow: { label: 'Low cloud', short: 'LOW', unit: 'g/m²', kind: 'clouds', field: 'cloudLow', scale: 1000, range: () => [0, CLOUD_RANGES.cloudLow] },
  cloudmid: { label: 'Mid cloud', short: 'MID', unit: 'g/m²', kind: 'clouds', field: 'cloudMid', scale: 1000, range: () => [0, CLOUD_RANGES.cloudMid] },
  cloudhigh: { label: 'High cloud', short: 'HIGH', unit: 'g/m²', kind: 'clouds', field: 'cloudHigh', scale: 1000, range: () => [0, CLOUD_RANGES.cloudHigh] },
  cloudcumulus: { label: 'Cumulus', short: 'CU', unit: 'g/m²', kind: 'clouds', field: 'cloudCumulus', scale: 1000, range: () => [0, CLOUD_RANGES.cloudCumulus] },
  clouddeck: { label: 'Stratocumulus deck', short: 'DECK', unit: 'g/m²', kind: 'clouds', field: 'cloudDeck', scale: 1000, range: () => [0, CLOUD_RANGES.cloudDeck] },
  aerosols: { label: 'Aerosol plumes', short: 'AER', unit: 'AOD', kind: 'plumes', field: 'aerosol', fields: ['dust', 'seaSalt', 'smoke', 'dms', 'aerosol'], scale: 1, decimals: 2, range: () => [0, 0.8] },
  dust: { label: 'Mineral dust', short: 'DUST', unit: 'AOD', kind: 'sequential', palette: 'inferno', field: 'dust', scale: 1, decimals: 2, range: () => [0, 0.8], logRange: () => [0.01, 1], log: true },
  seasalt: { label: 'Sea salt', short: 'SALT', unit: 'AOD', kind: 'sequential', palette: 'moisture', field: 'seaSalt', scale: 1, decimals: 2, range: () => [0, 0.35], logRange: () => [0.01, 0.4] },
  dms: { label: 'Marine DMS', short: 'DMS', unit: 'AOD', kind: 'sequential', palette: 'moisture', field: 'dms', scale: 1, decimals: 3, range: () => [0, 0.04], logRange: () => [0.002, 0.05], log: true },
  smoke: { label: 'Wildfire smoke', short: 'SMK', unit: 'AOD', kind: 'sequential', palette: 'inferno', field: 'smoke', scale: 1, decimals: 2, range: () => [0, 0.5], logRange: () => [0.005, 0.5], log: true },
  aod: { label: 'Total aerosol', short: 'AOD', unit: 'AOD', kind: 'sequential', palette: 'inferno', field: 'aerosol', scale: 1, decimals: 2, range: () => [0, 0.8], logRange: () => [0.02, 1], log: true },
  inp: { label: 'Ice nucleators', short: 'INP', unit: '', kind: 'sequential', palette: 'inferno', field: 'inp', scale: 1, decimals: 2, range: () => [0, 1], logRange: () => [0.01, 1] },
  ccn: { label: 'Droplet seeds', short: 'CCN', unit: 'AOD', kind: 'sequential', palette: 'moisture', field: 'ccn', scale: 1, decimals: 2, range: () => [0, 0.25], logRange: () => [0.01, 0.3] },
  droplet: { label: 'Droplet radius', short: 'RE', unit: 'µm', kind: 'sequential', palette: 'viridis', field: 'dropletRadius', scale: 1, decimals: 1, range: () => [8.5, 15] },
  albedo: { label: 'Surface albedo', short: 'ALB', unit: '', kind: 'sequential', palette: 'viridis', field: 'albedo', scale: 1, range: () => [0, 0.8] },
  swdown: { label: 'Surface sunlight', short: 'SSI', unit: 'W/m²', kind: 'sequential', palette: 'plasma', field: 'shortwave', scale: 1, range: () => [0, 1200] },
  olr: { label: 'Outgoing longwave radiation', short: 'OLR', unit: 'W/m²', kind: 'sequential', palette: 'inferno', field: 'longwave', scale: 1, range: () => [100, 320] },
  ice: { label: 'Sea ice thickness', short: 'ICE', unit: 'm', kind: 'sequential', palette: 'moisture', field: 'ice', fields: ['ice', 'concentration'], scale: 1, decimals: 2, range: () => [0, 3], logRange: () => [0.05, 3] },
  icecover: { label: 'Sea ice cover', short: 'ICEC', unit: '%', kind: 'sequential', palette: 'moisture', field: 'concentration', scale: 100, decimals: 0, range: () => [0, 100] },
  meltponds: { label: 'Melt ponds', short: 'POND', unit: '%', kind: 'sequential', palette: 'moisture', field: 'meltPond', fields: ['meltPond', 'concentration'], scale: 100, decimals: 0, range: () => [0, 50] },
  mslp: { label: 'Sea-level pressure', short: 'MSLP', unit: 'hPa', kind: 'diverging', palette: 'blue-gray-red', field: 'mslp', scale: 0.01, range: () => [960, 1060] },
  ps: { label: 'Surface pressure', short: 'PS', unit: 'hPa', kind: 'sequential', palette: 'viridis', field: 'ps', scale: 0.01, range: () => [500, 1050] },
  soil: { label: 'Soil water', short: 'SOIL', unit: 'kg/m²', kind: 'sequential', palette: 'moisture', field: 'soil', scale: 1, range: () => [0, 600], logRange: () => [10, 600] },
  groundwater: { label: 'Groundwater', short: 'GW', unit: 'kg/m²', kind: 'sequential', palette: 'moisture', field: 'groundwater', scale: 1, range: () => [0, 300], logRange: () => [1, 500], log: true },
  canopywater: { label: 'Canopy water', short: 'CAN', unit: 'kg/m²', kind: 'sequential', palette: 'moisture', field: 'canopyWater', scale: 1, decimals: 2, range: () => [0, 1], logRange: () => [0.01, 1] },
  veg: { label: 'Vegetation', short: 'VEG', unit: '', kind: 'sequential', palette: 'viridis', field: 'vegetation', scale: 1, decimals: 2, range: () => [0, 1] },
  snow: { label: 'Snow', short: 'SNOW', unit: 'kg/m²', kind: 'sequential', palette: 'moisture', field: 'snow', scale: 1, range: () => [0, 100], logRange: () => [1, 200] },
  elevation: { label: 'Elevation', short: 'ELEV', unit: 'm', kind: 'diverging', palette: 'topo', field: 'elevation', scale: 1, range: () => [-4000, 4000] },
  seatemp: { label: 'Sea temperature', short: 'TEMP', unit: '°C', kind: 'sequential', palette: 'spectrum', field: 'sst', scale: 1, offset: CELSIUS, range: () => [-2, 32] },
  current: { label: 'Current speed', short: 'CUR', unit: 'm/s', kind: 'sequential', palette: 'plasma', field: 'current', scale: 1, range: (depth) => [0, depth === 'surface' ? 1 : 0.5] },
  upwelling: { label: 'Upwelling, running mean', short: 'UPW', unit: 'm/day', kind: 'diverging', palette: 'blue-gray-red', field: 'upwelling', scale: 86400, decimals: 1, range: () => [-5, 5] },
  layer: { label: 'Mixed layer depth', short: 'MLD', unit: 'm', kind: 'sequential', palette: 'moisture', field: 'layerDepth', scale: 1, range: () => [10, 300], logRange: () => [10, 300] },
  thermocline: { label: 'Thermocline depth', short: 'THD', unit: 'm', kind: 'sequential', palette: 'moisture', field: 'thermocline', scale: 1, range: () => [0, 400] },
  sss: { label: 'Sea surface salinity', short: 'SSS', unit: 'psu', kind: 'sequential', palette: 'moisture', field: 'sss', scale: 1, range: () => [32, 38] },
  ssh: { label: 'Sea surface height', short: 'SSH', unit: 'm', kind: 'diverging', palette: 'blue-gray-red', field: 'ssh', scale: 1, decimals: 2, range: () => [-1.5, 1.5] },
  chlorophyll: { label: 'Chlorophyll', short: 'CHL', unit: 'mg/m³', kind: 'sequential', palette: 'viridis', field: 'chlorophyll', scale: 1, decimals: 2, range: () => [0, 1.5], logRange: () => [0.03, 3], log: true },
  nutrients: { label: 'Surface nutrients', short: 'NUTR', unit: '', kind: 'sequential', palette: 'viridis', field: 'nutrients', scale: 1, decimals: 2, range: () => [0, 1], logRange: () => [0.01, 1], log: true },
  none: { label: 'None', short: 'None' },
};
const MODE_OVERLAYS = {
  atmosphere: [['none'], ['wind', 'temp', 'rh', 'vertical'], ['mi', 'wbt', 'dp'], ['radar', 'rain', 'tpw', 'tcw'], ['cloudcover', 'cloudlow', 'cloudmid', 'cloudhigh', 'cloudcumulus', 'clouddeck'], ['aerosols', 'dust', 'seasalt', 'dms', 'smoke', 'aod'], ['inp', 'ccn', 'droplet'], ['albedo', 'swdown', 'olr'], ['mslp', 'ps', 'elevation'], ['ice', 'icecover', 'meltponds', 'snow', 'soil', 'groundwater', 'canopywater', 'veg']],
  ocean: [['none'], ['seatemp', 'current', 'upwelling'], ['layer', 'thermocline', 'sss', 'ssh'], ['chlorophyll', 'nutrients'], ['ice', 'icecover', 'meltponds']],
};
const MODE_DEFAULT_OVERLAY = { atmosphere: 'wind', ocean: 'seatemp' };
const OVERLAY_GUARDS = {
  chlorophyll: (o) => !!o?.ocean?.biology,
  nutrients: (o) => !!o?.ocean?.biology,
  dms: (o) => !!o?.radiation?.marineDms,
  meltponds: (o) => !!o?.ice?.meltPonds,
  canopywater: (o) => !!o?.land?.canopyInterception,
  groundwater: (o) => !!o?.ocean?.riverGroundwater,
};

const OVERLAY_NAMES = Object.fromEntries(Object.entries(OVERLAYS).map(([key, overlay]) => [key, overlay.label]));

/*
 * The cloud view: open water is ocean blue, ice whitens with thickness,
 * and cloud is white composited on top by its albedo, τ / (τ + 7.7) for
 * the optical depth τ of CLOUD_OPTICAL_DEPTH per g/m² of cloud water (a
 * non-absorbing cloud of 10 µm drops under the overhead sun), so clear
 * sky is transparent, 50 g/m² is half white and 300 g/m² is 85 % white;
 * the light pass recovers τ from it for the shadows. The cloud overlays
 * use their own opacity, 1 − exp(−water / CLOUD_OPACITY_SCALE), stretched
 * over each type's range, as the All clouds overlay's COVER_RANGE is to
 * CLOUD_OPACITY_SCALE, so every legend shares COVER_STOPS.
 */
const OCEAN_COLOR = [0.05, 0.22, 0.45], BLOOM_COLOR = [0.06, 0.34, 0.36], ICE_COLOR = [0.85, 0.90, 0.95], POND_COLOR = [0.24, 0.56, 0.72], CLOUD_COLOR = [1, 1, 1], CLOUD_OPACITY_SCALE = 1000 * CLOUD_OPACITY_PATH, COVER_RANGE = CLOUD_RANGES.cloud;
const DRY_LAND = [0.45, 0.36, 0.22], WET_LAND = [0.16, 0.30, 0.12], SNOW_COLOR = [0.9, 0.92, 0.95];
const COVER_BASE = [0.22, 0.22, 0.22];
const PLUME_SEA = [0.06, 0.09, 0.14], PLUME_DUST = [0.96, 0.64, 0.18], PLUME_SALT = [0.24, 0.82, 0.96], PLUME_BIO = [0.34, 0.78, 0.46], PLUME_DMS = [0.56, 0.46, 0.96], PLUME_SMOKE = [0.92, 0.34, 0.42];
const PLUME_STOPS = [PLUME_SALT, [0.15, 0.45, 0.55], PLUME_SEA, PLUME_DUST, PLUME_SMOKE];
const RADAR_RAMPS = [
  [[0.27, 0.84, 0.31], [0.09, 0.61, 0.17], [0.96, 0.88, 0.09], [0.95, 0.49, 0.06], [0.85, 0.08, 0.08], [0.55, 0.00, 0.13]],
  [[0.96, 0.64, 0.80], [0.85, 0.29, 0.57], [0.61, 0.08, 0.37]],
  [[0.74, 0.63, 0.98], [0.53, 0.33, 0.88], [0.33, 0.16, 0.62]],
  [[0.47, 0.93, 1.00], [0.22, 0.68, 0.92], [0.12, 0.45, 0.84], [0.10, 0.31, 0.72]],
];
const PRECIP_TYPE_NAMES = ['rain', 'mix', 'ice', 'snow'];
const cloudOpacity = (grams) => 1 - Math.exp(-Math.max(0, grams) / CLOUD_OPACITY_SCALE);
const CLOUD_OPTICAL_DEPTH = 0.15, CLOUD_ALBEDO_SCALE = 7.7;
const cloudAlbedo = (grams) => { const tau = CLOUD_OPTICAL_DEPTH * Math.max(0, grams); return tau / (tau + CLOUD_ALBEDO_SCALE); };
const toLinear = (s) => (s <= 0.04045 ? s / 12.92 : ((s + 0.055) / 1.055) ** 2.4);
const NO_OVERLAY = Array(3).fill(toLinear(40 / 255)), NO_DATA = Array(3).fill(toLinear(70 / 255));
const COVER_STOPS = Array.from({ length: 11 }, (_, k) => { const a = cloudOpacity(COVER_RANGE * k / 10); return COVER_BASE.map((c) => c + a * (1 - c)); });

/*
 * Palettes as sRGB stops. The sequential ones are perceptually uniform
 * colormaps that stay distinguishable under the common colour-vision
 * deficiencies; the diverging ones pair hues that do the same, around a
 * neutral gray so the white wind trails read on top.
 */
const PALETTES = {
  thermal: [[0.16, 0.04, 0.28], [0.28, 0.08, 0.52], [0.18, 0.20, 0.68], [0.08, 0.42, 0.82], [0.06, 0.68, 0.88], [0.18, 0.82, 0.74], [0.32, 0.84, 0.36], [0.84, 0.88, 0.16], [0.97, 0.56, 0.10], [0.88, 0.18, 0.12], [0.62, 0.04, 0.24]],
  spectrum: [[0.12, 0.14, 0.56], [0.08, 0.40, 0.84], [0.08, 0.70, 0.88], [0.22, 0.84, 0.46], [0.84, 0.88, 0.16], [0.97, 0.54, 0.10], [0.88, 0.18, 0.12], [0.60, 0.04, 0.24]],
  moisture: [[0.05, 0.09, 0.20], [0.08, 0.22, 0.42], [0.09, 0.40, 0.60], [0.12, 0.60, 0.74], [0.30, 0.78, 0.82], [0.66, 0.90, 0.88], [0.95, 0.98, 0.92]],
  plasma: [[0.050, 0.030, 0.528], [0.295, 0.012, 0.631], [0.494, 0.012, 0.658], [0.660, 0.133, 0.590], [0.798, 0.280, 0.470], [0.903, 0.431, 0.357], [0.973, 0.586, 0.252], [0.993, 0.761, 0.163], [0.940, 0.975, 0.131]],
  topo: [
    [0.03, 0.09, 0.28], [0.05, 0.19, 0.44], [0.09, 0.33, 0.59], [0.18, 0.52, 0.75], [0.46, 0.75, 0.88],
    [0.17, 0.48, 0.24], [0.54, 0.68, 0.28], [0.84, 0.76, 0.36], [0.52, 0.34, 0.20], [0.95, 0.96, 0.97],
  ],
  viridis: [[0.267, 0.005, 0.329], [0.283, 0.141, 0.458], [0.254, 0.265, 0.530], [0.207, 0.372, 0.553], [0.164, 0.471, 0.558], [0.128, 0.567, 0.551], [0.135, 0.659, 0.518], [0.267, 0.749, 0.441], [0.478, 0.821, 0.318], [0.741, 0.873, 0.150], [0.993, 0.906, 0.144]],
  cividis: [[0.000, 0.135, 0.304], [0.127, 0.196, 0.416], [0.256, 0.263, 0.437], [0.367, 0.336, 0.446], [0.472, 0.409, 0.458], [0.578, 0.484, 0.463], [0.690, 0.562, 0.450], [0.807, 0.645, 0.411], [0.926, 0.734, 0.339], [0.994, 0.831, 0.243]],
  inferno: [[0.001, 0.000, 0.014], [0.087, 0.036, 0.209], [0.258, 0.039, 0.406], [0.416, 0.090, 0.433], [0.578, 0.148, 0.404], [0.735, 0.216, 0.330], [0.865, 0.317, 0.226], [0.954, 0.462, 0.109], [0.988, 0.645, 0.040], [0.965, 0.844, 0.146], [0.988, 0.998, 0.645]],
  magma: [[0.001, 0.000, 0.014], [0.098, 0.062, 0.259], [0.269, 0.060, 0.478], [0.446, 0.122, 0.507], [0.617, 0.183, 0.499], [0.792, 0.253, 0.446], [0.933, 0.372, 0.375], [0.987, 0.541, 0.383], [0.996, 0.719, 0.518], [0.987, 0.898, 0.729]],
  dusk: [[0.16, 0.10, 0.45], [0.15, 0.35, 0.65], [0.15, 0.60, 0.45], [0.55, 0.70, 0.20], [0.85, 0.30, 0.15]],
  'blue-gray-red': [[0.13, 0.30, 0.75], [0.35, 0.42, 0.62], [0.50, 0.50, 0.50], [0.68, 0.38, 0.32], [0.80, 0.20, 0.15]],
  'purple-gray-orange': [[0.33, 0.15, 0.53], [0.50, 0.45, 0.67], [0.50, 0.50, 0.50], [0.88, 0.51, 0.08], [0.70, 0.35, 0.02]],
  'teal-gray-brown': [[0.00, 0.40, 0.37], [0.35, 0.64, 0.60], [0.50, 0.50, 0.50], [0.75, 0.55, 0.30], [0.55, 0.32, 0.04]],
};

/*
 * Small screens get the phone layout (html.phone in climate.html's
 * stylesheet): the settings panel is a bottom sheet, closed at first,
 * where elsewhere it is a drawer at the left edge, open at first.
 */
const PHONE = matchMedia('(max-width: 600px), (max-height: 500px) and (pointer: coarse)');

const DEFAULTS = { view: 'atmosphere', overlay: 'wind', level: 'surface', depth: 'surface', tempScale: 'fixed', animate: 'particles', isobars: 'off', isobarStep: 5, heightStep: 60, rivers: 'off', clouds: 'on', graticule: '15', projection: 'sphere', palette: 'auto', colorScale: 'auto', panel: PHONE.matches ? 'closed' : 'open', sun: 1, ambient: 0.004, frame: 0, stats: 'off', sectionSlice: 'hadley', sectionLon: -150, sectionLat: 0, sectionField: 'psi', sectionFlow: 'particles', sectionContours: 'on', sectionSmooth: 'off', sectionOcean: 'temp' };

/*
 * The contour row draws isobars of surface pressure at the surface and
 * height contours of the pressure surface at any other level.
 */
const ISOLINES = {
  surface: { label: 'Isobars', unit: 'hPa', setting: 'isobarStep', steps: [1, 2.5, 5, 10], subscribe: 'mslp', field: (frame) => frame.mslp && Float32Array.from(frame.mslp, (p) => p / 100) },
  level: { label: 'Height lines', unit: 'm', setting: 'heightStep', steps: [20, 30, 60, 120, 240], subscribe: 'height', field: (frame) => frame.height },
};
const isolinesFor = (level) => (level === 'surface' ? ISOLINES.surface : ISOLINES.level);

function loadSettings() {
  try {
    const stored = JSON.parse(localStorage.getItem('climate.settings') || '{}');
    const { palettes: oldPalettes, ...rest } = stored;
    const settings = { ...DEFAULTS, ...rest };
    if (settings.palette !== 'auto' && !PALETTES[settings.palette]) settings.palette = DEFAULTS.palette;
    if (!['auto', 'linear', 'log'].includes(settings.colorScale)) settings.colorScale = DEFAULTS.colorScale;
    if (settings.tempScale !== 'fixed' && settings.tempScale !== 'level') settings.tempScale = DEFAULTS.tempScale;
    if (settings.clouds !== 'on' && settings.clouds !== 'off') settings.clouds = DEFAULTS.clouds;
    if (!['hadley', 'walker', 'meridian', 'latitude'].includes(settings.sectionSlice)) settings.sectionSlice = DEFAULTS.sectionSlice;
    if (!['psi', 'wind', 'temp', 'moisture'].includes(settings.sectionField)) settings.sectionField = DEFAULTS.sectionField;
    if (!['particles', 'arrows', 'none'].includes(settings.sectionFlow)) settings.sectionFlow = DEFAULTS.sectionFlow;
    if (settings.sectionContours !== 'on' && settings.sectionContours !== 'off') settings.sectionContours = DEFAULTS.sectionContours;
    if (settings.sectionSmooth !== 'on' && settings.sectionSmooth !== 'off') settings.sectionSmooth = DEFAULTS.sectionSmooth;
    if (!['temp', 'current', 'off'].includes(settings.sectionOcean)) settings.sectionOcean = DEFAULTS.sectionOcean;
    if (!Number.isFinite(Number(settings.sectionLon))) settings.sectionLon = DEFAULTS.sectionLon;
    if (!Number.isFinite(Number(settings.sectionLat))) settings.sectionLat = DEFAULTS.sectionLat;
    if (settings.overlay === 'clouds') { settings.overlay = 'none'; settings.view = 'space'; }
    reconcile(settings);
    return settings;
  } catch { return { ...DEFAULTS }; }
}
/*
 * Settings named in the page's query string override the stored ones;
 * a value is accepted when the panel offers it, and naming something
 * only the data view shows implies that view.
 */
function applyOverrides(settings, overrides) {
  if (!('view' in overrides)) {
    if ('overlay' in overrides) settings.view = modeOf(OVERLAY_ALIASES[overrides.overlay] ?? overrides.overlay);
    else if (['level', 'isobars', 'isobarStep', 'heightStep'].some((key) => key in overrides)) settings.view = 'atmosphere';
    else if ('depth' in overrides) settings.view = 'ocean';
    else if ('animate' in overrides && settings.view === 'space') settings.view = modeOf(settings.overlay);
  }
  if (overrides.overlay === 'sst' && !('depth' in overrides)) settings.depth = 'surface';
  for (const key of ['level', 'depth']) if (key in overrides) { const value = (key === 'level' ? validLevel : validDepth)(overrides[key]); if (value !== null) settings[key] = value; }
  for (const key of Object.keys(DEFAULTS)) {
    if (!(key in overrides) || key === 'level' || key === 'depth') continue;
    let value = overrides[key];
    if (typeof DEFAULTS[key] === 'number') { if (Number.isFinite(Number(value)) && (key === 'sectionLon' || key === 'sectionLat' || (Number(value) >= 0 && (Number(value) > 0 || key === 'sun' || key === 'ambient' || key === 'frame')))) settings[key] = Number(value); continue; }
    if (key === 'overlay') value = OVERLAY_ALIASES[value] ?? value;
    const known = key === 'palette' ? (value === 'auto' || PALETTES[value]) : key === 'colorScale' ? ['auto', 'linear', 'log'].includes(value) : key === 'tempScale' ? ['fixed', 'level'].includes(value) : key === 'overlay' ? OVERLAYS[value] : key === 'view' ? ['space', 'atmosphere', 'ocean', 'section', 'data'].includes(value) : key === 'panel' ? ['open', 'closed'].includes(value) : key === 'isobars' || key === 'rivers' || key === 'clouds' || key === 'sectionContours' || key === 'sectionSmooth' ? ['on', 'off'].includes(value) : document.querySelector(`[data-setting="${key}"] [data-value="${CSS.escape(value)}"]`);
    if (known) settings[key] = value;
  }
  reconcile(settings);
}
/*
 * Every mode shows only its own overlays: an overlay names its mode,
 * the old data view is whichever mode its overlay belongs to, and a
 * mode switch that leaves an overlay behind takes the mode's default.
 */
const OVERLAY_ALIASES = { precip: 'rain', p3h: 'rain', instantrain: 'radar', rainrate: 'radar', sst: 'seatemp' };
const OCEAN_OVERLAYS = new Set(MODE_OVERLAYS.ocean.flat().filter((key) => key !== 'none'));
function modeOf(overlay) { return OCEAN_OVERLAYS.has(overlay) ? 'ocean' : 'atmosphere'; }
function reconcile(settings) {
  if (settings.overlay === 'sst' && !('depth' in settings)) settings.depth = 'surface';
  settings.overlay = OVERLAY_ALIASES[settings.overlay] ?? settings.overlay;
  settings.level = validLevel(settings.level) ?? DEFAULTS.level;
  settings.depth = validDepth(settings.depth) ?? DEFAULTS.depth;
  if (!OVERLAYS[settings.overlay]) settings.overlay = DEFAULTS.overlay;
  if (!['space', 'atmosphere', 'ocean', 'section'].includes(settings.view)) settings.view = modeOf(settings.overlay);
  if (settings.view !== 'space' && settings.view !== 'section' && !MODE_OVERLAYS[settings.view].flat().includes(settings.overlay)) settings.overlay = MODE_DEFAULT_OVERLAY[settings.view];
}
function saveSettings(settings) {
  try { localStorage.setItem('climate.settings', JSON.stringify(settings)); } catch { /* storage unavailable */ }
}

const SPLIT_PALETTES = new Set(['topo']);

function color(t, stops, out, at, split = false) {
  const tc = Math.max(0, Math.min(1, t));
  let start = 0, len = stops.length, u = tc;
  if (split) {
    const half = stops.length >> 1;
    if (tc < 0.5) { len = half; u = tc * 2; }
    else { start = half; len = stops.length - half; u = (tc - 0.5) * 2; }
  }
  const x = Math.max(0, Math.min(1, u)) * (len - 1);
  const k = Math.min(len - 2, Math.floor(x)), f = x - k;
  const a = stops[start + k], b = stops[start + k + 1];
  out[at] = Math.round(255 * (a[0] + f * (b[0] - a[0])));
  out[at + 1] = Math.round(255 * (a[1] + f * (b[1] - a[1])));
  out[at + 2] = Math.round(255 * (a[2] + f * (b[2] - a[2])));
}

// The viewer takes vertex colors in linear light and encodes to sRGB on
// output, so palette bytes (sRGB) are linearized before upload.
const LINEAR = Uint8Array.from({ length: 256 }, (_, v) => {
  const s = v / 255;
  return Math.round(255 * (s <= 0.04045 ? s / 12.92 : ((s + 0.055) / 1.055) ** 2.4));
});

function setScaleTicks(labels, radar = false) {
  const box = document.getElementById('scaleTicks');
  box.classList.toggle('radar', radar);
  while (box.children.length < labels.length) box.appendChild(document.createElement('span'));
  while (box.children.length > labels.length) box.lastChild.remove();
  for (let i = 0; i < labels.length; i++) box.children[i].textContent = labels[i];
}

function renderScale(stops, min, max, unit, log = false, split = false) {
  const canvas = document.getElementById('scale');
  const context = canvas.getContext('2d');
  const image = context.createImageData(canvas.width, 1);
  const rgb = new Uint8Array(3);
  for (let x = 0; x < canvas.width; x++) {
    color(x / (canvas.width - 1), stops, rgb, 0, split);
    image.data.set([rgb[0], rgb[1], rgb[2], 255], 4 * x);
  }
  context.putImageData(image, 0, 0);
  const tick = (v) => (Math.abs(v) < 0.05 ? String(Math.round(1000 * v) / 1000) : Math.abs(v) >= 10 ? String(Math.round(v)) : String(Math.round(100 * v) / 100));
  const mid = log ? Math.sqrt(min * max) : (min + max) / 2;
  setScaleTicks([`≤ ${tick(min)} ${unit}`.trim(), tick(mid), `≥ ${tick(max)} ${unit}`.trim()]);
}

function renderPlumeScale() {
  const canvas = document.getElementById('scale');
  const context = canvas.getContext('2d');
  const image = context.createImageData(canvas.width, 1);
  const swatch = new Uint8Array(3);
  for (let x = 0; x < canvas.width; x++) {
    color(x / (canvas.width - 1), PLUME_STOPS, swatch, 0);
    image.data.set([swatch[0], swatch[1], swatch[2], 255], 4 * x);
  }
  context.putImageData(image, 0, 0);
  setScaleTicks(['Salt (cyan)', 'Bio (green)', 'Dust / Smoke']);
}

function renderRadarScale() {
  const canvas = document.getElementById('scale');
  const context = canvas.getContext('2d');
  const image = context.createImageData(canvas.width, 1);
  const swatch = new Uint8Array(3);
  const bands = [[0, 59, 3], [63, 121, 1], [125, 183, 2], [187, 255, 0]];
  for (let x = 0; x < canvas.width; x++) {
    image.data.set([22, 22, 22, 255], 4 * x);
    for (const [x0, x1, type] of bands) {
      if (x >= x0 && x <= x1) {
        color((x - x0) / (x1 - x0), RADAR_RAMPS[type], swatch, 0);
        image.data.set([swatch[0], swatch[1], swatch[2], 255], 4 * x);
        break;
      }
    }
  }
  context.putImageData(image, 0, 0);
  setScaleTicks(['Snow', 'Mix', 'Ice', 'Rain'], true);
}

function levelLabel(level) { return level === 'surface' ? 'Surface' : `${level} hPa`; }

function formatTime(time) {
  const day = Math.floor(time / 86400), seconds = time - 86400 * day;
  const hh = String(Math.floor(seconds / 3600)).padStart(2, '0'), mm = String(Math.floor((seconds % 3600) / 60)).padStart(2, '0');
  return `Day ${day} ${hh}:${mm}`;
}

/*
 * The neighbours of a saved state among the run's files, for the ‹ ›
 * controls: files of the same tag listed by the server's directory
 * index, ordered by day.
 */
/*
 * The saved runs the server lists in its runs/ directory index, as
 * built-in snapshots the page can download into its own store; a
 * server without directory listings still offers the runs the page
 * knows it serves (`known`: the default runs and the one it started from).
 */
async function builtinSnapshots(known = []) {
  const entry = (file) => ({ file, url: new URL(file, location.href).href, name: stateName(file.replace(/.*\//, '')) });
  try {
    const html = await (await fetch('runs/')).text();
    const files = listedStates(html);
    const newest = new Map(files.map((file) => [stateName(file), file]));
    if (newest.size) return [...newest.values()].map((file) => entry(`runs/${file}`));
  } catch {}
  return [...new Set(known)].map(entry);
}

const HEIGHT_OVERLAYS = new Set(['wind', 'temp', 'rh', 'vertical', 'mi', 'wbt', 'dp', 'none']);
const DEPTH_OVERLAYS = new Set(['seatemp', 'current', 'upwelling', 'none']);
const CURRENT_REFERENCE = 0.2;
// The light sliders run on a square law, position = √(value / max), for fine control near dark.
const LIGHT_MAX = { sun: 2, ambient: 1.5 };

const VIEW_NOTES = [
  ['Projection', 'The first row of the panel, shown as two icons: the globe, orthographic in the Atmosphere and Ocean modes and seen through a perspective camera that flies in as you zoom in the Satellite mode, or the outline of the Equal Earth map; both can be dragged to any orientation.'],
  ['Graticule', 'Parallels and meridians at the chosen spacing; the meridians stop at the outermost parallel.'],
  ['Camera', 'In the Satellite view, where the camera keeps station: at Geosynchronous it hangs over one point of the surface while the sun and the stars wheel past; at Stars it holds still against the star field while the planet turns beneath it once per sidereal day and the sun creeps along the ecliptic by about a degree a day; between, it circles at that share of the planet\'s rate.'],
  ['Clouds', 'In the Satellite view, switches the cloud layer and its shadows on or off so ocean chlorophyll, sea ice, rivers, and terrain can be seen unobstructed.'],
  ['Lighting', 'In the Satellite view, the strength of the sunlight and of the ambient light that keeps the night side from going black; both sliders follow a square law, so the left half covers the faint end finely.'],
  ['Satellite', 'Renders the planet as it would look from space: ocean, ice and cloud lit by the sun in its true direction for the model date and time, a dark ambient on the night side, and the stars turning behind it once a sidereal day. Sunlight is reddened and dimmed by the air it crosses, so seen from above the terminator is a dim blue-gray twilight rather than a band of color, and the picture passes through a camera\'s toe that crushes that dim light as a photograph does. Cloud is white by its albedo, which rises more slowly with the water than the overlays\' opacity does, so thin cloud stays translucent and only thick cloud reads white. Clouds stand at their diagnosed heights, so near the terminator high cloud catches the last, reddening light after the ground below has gone dark (its reddening deepened so that it reads), then the twilight sky\'s orange, pink and purple as the planet\'s shadow climbs; its tops shade toward and away from the sun at every hour, and it casts long shadows on the cloud and ground beyond, as mountains do. Heights are drawn at their real size, the terrain\'s and the cloud tops\' slopes twenty times for their shading, so that they read at the globe\'s scale. Sunset colors appear only where you look through a long path of air: along the limb near the setting sun, a band layered red, yellow-white and blue with a haze glow around the sun, while the day side keeps a thin blue rim. The sun reddens as it sinks into the air at the limb, and when it is in the frame a faint camera flare follows it, a halo, a streak and rays on the sun with ghost discs across the view, tinted as the sun is and fading out as the globe hides it.'],
  ['Atmosphere', 'Paints the chosen atmosphere overlay on an evenly lit globe; the wind at the chosen height is what the animation follows, and this mode alone offers isobars and height lines.'],
  ['Ocean', 'Paints the chosen ocean overlay on an evenly lit globe; the current at the chosen depth is what the animation follows.'],
  ['Slice', 'Cuts vertically through the atmosphere (1000 to 10 hPa, roughly 0 to 31 km altitude) and upper ocean (0 to 500 m depth) to reveal global overturning circulations. Click or drag directly on the top-right minimap to position a custom north-south meridian or west-east latitude cut.'],
  ['Circulation slice', 'Hadley averages around every circle of latitude from 90°S to 90°N to show the tropical Hadley cells, midlatitude Ferrel cells and Polar cells. Walker averages the 10°S–10°N equatorial band centered on the Pacific (60°E to 60°E) to show air rising over the warm West Pacific and sinking over the cool East Pacific above the tilted ocean thermocline. Meridian and Latitude cut a narrow band along any chosen longitude or latitude.'],
  ['Atmosphere shading', 'In Slice mode, chooses the background color field: Ψ Cells shades overturning mass streamfunction (warm red/orange rotates clockwise ↻, cool blue rotates counter-clockwise ↺, in ×10⁹ kg/s); Jets shades east-west zonal wind (warm orange/red eastward jet streams, blue westward trade winds); Temp shades air temperature (°C) with dashed potential-temperature θ contours; Clouds shades relative humidity from dry brown to saturated teal with bright white cloud water plumes.'],
  ['Overturning flow', 'In Slice mode, draws the circulation within the cut plane: Particles are density-balanced dots that glide along the overturning loops (and upper-ocean currents below); Vectors draw local flow arrows; Off hides flow motion.'],
  ['Streamfunction contours', 'In Slice mode, draws lines of constant overturning mass flow Ψ (×10⁹ kg/s). Air circulates directly along these closed loops: solid warm contours surround clockwise (↻) cells, dashed blue contours surround counter-clockwise (↺) cells, and tighter spacing indicates stronger overturning.'],
  ['Time averaging', 'In Slice mode, Instant shows the current model step, including transient midlatitude Rossby waves and mountain gravity waves that can break the Ferrel cell into vertical stripes. Running mean averages exponentially over simulated days so temporary weather ripples smooth out into the classic mean cells.'],
  ['Subsurface ocean', 'In Walker, Meridian and Latitude slices, pairs the atmosphere above a 0 to 500 m ocean cross-section showing either sea temperature (°C) or current speed, the bright 20 °C thermocline contour separating warm surface water from the cold deep ocean, continental/sea-floor bathymetry, and animated subsurface currents including the eastward Equatorial Undercurrent.'],
  ['Wind animation', 'Particles trace the wind at the chosen height as fading trails, brighter where it blows faster; Vectors draw one arrow per cell; None hides the motion.'],
  ['Height', 'The pressure level shown by the wind, temperature, humidity and vertical-motion views and followed by the animation: Surface is the lowest layer, 20 to 60 m up depending on the model\'s layers, except for vertical motion, which there is taken at nine-tenths of the surface pressure, and the slider climbs from 1000 to 10 hPa giving each of the model\'s layers the same width, so the thin layers near the ground get as much room as the deep ones aloft. Where the ground rises above the level the map shows its relief in gray and the particles stop. Column views hide it and use the surface wind.'],
  ['Depth', 'The depth shown by the sea temperature, current and upwelling views and followed by the animation: Surface is the mixed layer (50 m for upwelling), and the slider descends to 5500 m giving each of the ocean\'s layers the same width by its subtropical depth, each cell showing the layer that holds the depth. Where the sea floor rises above the depth the map shows its relief in gray, as it shows the land. Column views hide it and use the surface current.'],
  ['Vertical motion', 'The air\'s vertical velocity at the chosen height, upward positive: rising air in warm fronts, storms and the tropical rain belt, sinking air under the subtropical highs. Diagnosed from the convergence of the flow, then averaged with the neighboring cells and over a two-hour memory, so gravity waves and single convecting cells do not speckle it. At Surface it is taken at nine-tenths of the surface pressure, about 900 m up at the top of the boundary layer, since nearer the ground the air can only follow the terrain.'],
  ['Wind speed', 'Speed at the chosen height.'],
  ['Temperature', 'Air temperature at the chosen height. Uses a fixed −85 to +45 °C thermal spectrum across all vertical layers by default so cooling aloft is immediately visible; switch Temperature scale to Per level to stretch contrast at a single altitude.'],
  ['Relative humidity', 'At the chosen height.'],
  ['Weather radar', 'Short-window precipitation rate (mm/h) smoothed over a 45-minute rolling memory (~6 timesteps) with gentle spatial softening — crisp moving fronts and convective echoes without single-step flicker — shaded by column temperature: green through yellow and red for rain, pink for wintry mix, purple for freezing rain or ice, and cyan to deep blue for snow.'],
  ['Recent rain', 'Precipitation accumulated over a three-hour exponential memory, painted like weather radar from each column\'s temperature profile: green through yellow and red for rain, pink for wintry mix near freezing, purple for freezing rain or ice pellets (a warm layer aloft over sub-freezing surface air), and cyan to deep blue for snow.'],
  ['Surface pressure', 'The pressure at the ground itself, about 1000 hPa at the coast and 550 hPa on the Tibetan plateau; the weather signal is the small variation on top of the elevation.'],
  ['All clouds', 'The column\'s whole cloud water, every type together, drawn as white over gray and more opaque where the water is thicker; each type below shows on its own, its legend stretched to the type\'s range.'],
  ['Low cloud', 'The resolved condensate of the layers below 800 hPa, stratus, fog and the low cloud of fronts, without the cumulus plumes, which are counted apart. A layer clouds where its water, spread evenly about its mean, passes saturation, which it does once its humidity passes a critical value of 97.5 % at the ground falling to about 89 % at 800 hPa.'],
  ['Mid cloud', 'The grid-scale condensate of the layers between 800 and 500 hPa, the altostratus and altocumulus of fronts and storms; a layer here clouds once its humidity passes a critical value between about 89 % and 81 % of saturation.'],
  ['High cloud', 'The grid-scale condensate of the layers above 500 hPa: cirrus and the anvils of the tropical storms, which cloud once a layer\'s humidity passes a critical value of about 81 % at 500 hPa falling to 75 % at the top, so they cloud well before they saturate.'],
  ['Cumulus', 'The convective plumes\' cloud, counted apart from the three resolved layers: the condensate in the shallow and deep updrafts times the part of the cell they cover, at whatever height the plumes reach, over the trade-wind seas and in the tropical rain belt. What a plume detrains into its surroundings joins the resolved cloud of that layer, the deep plumes\' anvils the high cloud.'],
  ['Stratocumulus deck', 'The marine deck of the mixed-layer model, its liquid water path times its cover: the sheets under the strong inversions of the subtropical highs off Peru, Namibia and California.'],
  ['Aerosol plumes', 'Column airborne aerosols painted by species over dark relief: amber plumes of desert dust, cyan bands of ocean sea-salt spray, violet marine DMS sulfate haze, green forest and soil biological haze, and crimson plumes of wildfire smoke.'],
  ['Mineral dust', 'Column mineral dust optical depth at 550 nm: airborne sand and silt raised from dry bare soils by strong winds and carried aloft across ocean basins.'],
  ['Sea salt', 'Column sea-salt optical depth at 550 nm: fine droplets and salt particles ejected by breaking waves over ice-free stormy seas.'],
  ['Marine DMS', 'Column marine dimethyl sulfide (DMS) sulfate optical depth at 550 nm: biogenic sulfate haze oxidized from sunlit ocean phytoplankton emissions over windy seas, seeding bright marine cloud droplets without acting as ice nucleators.'],
  ['Wildfire smoke', 'Column wildfire smoke optical depth at 550 nm: absorbing carbonaceous smoke emitted where live vegetation fuel dries out under warm, windy fire weather.'],
  ['Total aerosol', 'Total column aerosol optical depth (AOD) at 550 nm, combining mineral dust, sea salt, biological aerosols, and wildfire smoke.'],
  ['Ice nucleators', 'Ice-nucleating particle (INP) freezing index from 0 to 1, driven by mineral dust, boreal biological particles, and wildfire smoke (sea salt does not trigger freezing). High values let supercooled clouds freeze; near-zero values over the Southern Ocean keep clouds liquid and bright.'],
  ['Droplet seeds', 'Cloud condensation nuclei (CCN) proxy (sea-salt spray plus half the fine aerosol optical depth): high over stormy oceans and smoke plumes where liquid clouds form smaller, brighter droplets; lower over calm tropical oceans.'],
  ['Droplet radius', 'Diagnosed liquid cloud droplet effective radius in µm from prognostic CCN: small (~10–12 µm) in salty Southern Ocean storm tracks and wildfire smoke, larger (~13–15 µm) over cleaner tropical oceans.'],
  ['Sea temperature', 'The temperature of the ocean at the chosen depth: at the surface the wind-driven mixed layer, the freezing point under ice; gray over land.'],
  ['Current speed', 'The current at the chosen depth, up to a meter a second in the surface boundary currents and weaker below. With any ocean view selected, Particles and Vectors trace the current instead of the wind.'],
  ['Upwelling, running mean', 'The water\'s vertical velocity through the chosen depth, upward positive, from the convergence of the flow above it: up along the equator and the eastern boundaries where the wind drives the surface water away, down under the subtropical gyres. At Surface, the flow through 50 m, the base of the wind-driven layer. Averaged over a memory of five days down to 50 m and thirty days from 150 m, so the near-inertial and other gravity waves that dominate the instantaneous field do not hide it; the average runs whatever view is shown and starts over only when a state loads, and settles within a day or two near the surface and a few weeks deep.'],
  ['Mixed layer depth', 'The thickness of the surface mixed layer: deep where winter cooling and wind stirring reach down, shallow under summer warming and along upwelling coasts.'],
  ['Thermocline depth', 'The depth where the water reaches 1024 kg/m³, interpolated between the ocean\'s layers, the 20 °C isotherm: deep in the western tropical Pacific and the subtropical gyres where the wind piles warm water up, shallow in the east and toward the poles, where it outcrops.'],
  ['Sea surface salinity', 'The salinity of the ocean\'s upper layer: saltier where evaporation outpaces rain, as under the subtropical highs, and fresher under heavy rain and where rivers reach the sea.'],
  ['Sea surface height', 'The free surface: high over the subtropical gyres and low around the poles, with the currents flowing along its contours.'],
  ['Chlorophyll', 'Surface ocean phytoplankton chlorophyll concentration (mg/m³): deep blue oligotrophic subtropical gyres contrast with bright spring and summer blooms across the Southern Ocean, subpolar North Atlantic, and upwelling zones.'],
  ['Surface nutrients', 'Relative surface-ocean nutrient concentration (0 = depleted, 1 = deep-ocean maximum; growth becomes nutrient-limited below 0.12): recharged by winter deep mixing, Ekman upwelling, continental shelves, and rivers, then drawn down during spring and summer phytoplankton blooms.'],
  ['Sea-level pressure', 'Surface pressure reduced to sea level through a standard-lapse-rate column below the terrain; the isobars use it too. Where a pressure level lies below the ground, wind, temperature and humidity show the lowest layer of that column, and only the height is extrapolated hydrostatically so its contours stay a pressure field.'],
  ['Soil water', 'The land\'s water, summed: a 15 kg/m² surface layer that dries within a day, the 300 kg/m² root zone the cover transpires from, and the 300 kg/m² deep store the trees reach; evaporation slows as the root zone dries, and rain beyond what the stores hold runs off.'],
  ['Groundwater', 'Subsurface aquifer storage beneath land (kg/m²): recharged by infiltrating runoff during wet seasons and snowmelt, seeping nonlinearly back into rivers to sustain dry-season baseflow.'],
  ['Canopy water', 'Rainwater intercepted and held on forest foliage (kg/m²), which evaporates directly back into the boundary layer before reaching the soil.'],
  ['Vegetation', 'Plant cover from 0, bare ground, to 1, dense forest. It grows where the root zone stays wet and dies back where it stays dry, over about half a year to a year, and fades under lasting snow; denser cover darkens the ground, and its trees draw on the deep store.'],
  ['Snow', 'Snow on land in water equivalent; it falls when the lowest air is below freezing and melts into the bucket.'],
  ['Elevation', 'The mean elevation of each cell from ETOPO 2022 (ETOPO1 for states saved before it), the top of the ice where there are ice sheets; negative under the sea.'],
  ['Coastlines', 'The mesh edges between land and ocean cells, drawn in the Atmosphere and Ocean modes.'],
  ['Misery index', 'How the air feels: the heat index where it is warmer than 26.7 °C, the wind chill where it is colder than 10 °C, the air temperature between.'],
  ['Wet-bulb temperature', 'The coolest a wet surface can get by evaporation at the chosen height; above about 35 °C the body can no longer shed heat.'],
  ['Dew point', 'The temperature the air would have to cool to for its vapor to condense; close to the air temperature means humid air.'],
  ['Recent rain', 'Rain from convection and from cloud that rained out, as an exponentially weighted accumulation with a three-hour memory: steady rain settles at its three-hour total and a shower fades over the hours after it.'],
  ['Total precipitable water', 'All the vapor in the column, as the depth of rain it would make.'],
  ['Total cloud water', 'All the condensed water in the column, plus the marine stratocumulus deck\'s water weighted by the part of the cell it covers, so a patchy deck shows as a fainter sheet.'],
  ['Sea ice thickness', 'Cell-mean effective sea-ice thickness (ice cover times floe thickness), in metres.'],
  ['Sea ice cover', 'Fraction of each ocean cell covered by sea ice (0 to 100%).'],
  ['Melt ponds', 'Open liquid melt-pond fraction over summer sea ice (0 to 50%), darkening pack ice during peak melt and refreezing beneath ice lids as temperatures drop.'],
  ['Surface albedo', 'The surface albedo for diffuse light: 0.06 over water, rising to 0.5 over half a meter of ice.'],
  ['Surface sunlight', 'Shortwave reaching the surface, direct and diffuse, before the surface reflects its share. The gases, the cloud and the airborne aerosols take their shares on the way down: dust lifted from dry deserts, sea salt sprayed by ocean waves, and continental biogenic particles carried by the model\'s winds.'],
  ['Outgoing longwave radiation', 'Infrared leaving the top of the atmosphere: low over cold cloud tops and the poles, high over clear warm regions.'],
  ['Isobars / Height lines', 'Contours of surface pressure at the surface, of geopotential height on a pressure level, at the chosen interval.'],
  ['Frame rate', 'How often the page redraws, in frames per second, in the top-right corner; click it to switch to the milliseconds between frames and, where the browser reports it, the memory in use.'],
  ['Snapshots', 'Save the paused state in this browser, restore it later, download one of the runs saved on the server, or import and export snapshot files to share them. The run the page starts from stays in this browser once it has been downloaded, so later visits load it without the network; the Built in tab shows what is kept and can forget it.'],
];
const SECTION_NOTES = {
  slice: {
    hadley: 'Global average around every latitude from 90°S to 90°N: rising air in the tropical ITCZ feeds the Hadley cells, eddy-driven midlatitude Ferrel cells, and high-latitude Polar cells.',
    walker: 'Equatorial 10°S–10°N band centered on the Pacific (60°E→60°E): warm West Pacific air rises, flows east aloft, sinks over the cool East Pacific, and returns via westward trade winds.',
    meridian: 'South-to-north vertical cut (±7.5° wide) along the chosen longitude. Click or drag horizontally on the top-right minimap to move the cut.',
    latitude: 'West-to-east vertical cut (±6° wide) along the chosen latitude. Click or drag vertically on the top-right minimap to move the cut.',
  },
  field: {
    psi: 'Mass streamfunction Ψ (×10⁹ kg/s): warm orange/red cells overturn clockwise (↻), cool blue cells overturn counter-clockwise (↺).',
    wind: 'East–west zonal wind (m/s): orange/red/white marks eastward westerly jet streams near 200–300 hPa; blue marks westward trade easterlies.',
    temp: 'Air temperature (°C) overlaid with dashed white potential-temperature (θ) contours that mark the tropopause and thermal stratification.',
    moisture: 'Relative humidity from dry descending deserts (dark brown) to humid air (teal), topped with glowing white cloud condensate plumes.',
  },
  flow: {
    particles: 'Density-balanced dots gliding along the overturning loops (and upper-ocean currents below), fading smoothly in and out like the globe animation.',
    arrows: 'Static arrows indicating local overturning direction and relative circulation strength.',
    none: 'Hides flow particles and arrows.',
  },
  contours: {
    on: 'Lines of constant overturning mass flow (Ψ): air circulates along these loops. Solid warm lines enclose clockwise (↻) cells; dashed blue lines enclose counter-clockwise (↺) cells. Tighter spacing means stronger flow.',
    off: 'Streamfunction contour lines hidden.',
  },
  smooth: {
    off: 'Shows the current step, including transient midlatitude Rossby waves and mountain gravity waves that can split the Northern Ferrel cell into vertical stripes.',
    on: 'Exponential running mean over simulated days — lets temporary weather ripples cancel out into textbook Hadley, Ferrel, Polar, and Walker cells as the model runs.',
  },
  ocean: {
    temp: 'Upper-ocean temperature (0–500 m) with the bright 20 °C thermocline contour separating the warm surface layer from deep cold water.',
    current: 'Upper-ocean current speed (blue westward, warm eastward), highlighting westward surface trade currents above the eastward Equatorial Undercurrent.',
    off: 'Subsurface ocean panel hidden; atmosphere uses the full height.',
  },
};

const NOTES = new Map(VIEW_NOTES);

export default function runClimate({ N = null, from = null, levels = null, workers = 1, engine = 'cpu', paused = false, land = true, topography = null, climatology = null, terrain = true, settings: overrides = {}, view = null, pace = true, auto = false, defaults = {}, seasonal = [] } = {}) {
  const settings = loadSettings();
  applyOverrides(settings, overrides);
  const isMobile = isMobileBrowser(navigator);
  const maxN = isMobile ? MOBILE_MAX_N : DESKTOP_MAX_N;
  const panel = document.getElementById('panel');
  const overlayNote = document.createElement('div');
  overlayNote.className = 'overlayNote';
  /*
   * The date line holds the model time and the season phrase in two
   * spans, which the phone layout stacks; a status message replaces them
   * as plain text until the next date.
   */
  const dateLine = document.getElementById('date'), dateTime = document.createElement('span'), dateSeason = document.createElement('span');
  dateSeason.className = 'season';
  const modelOrbit = () => orbitOf(ready?.options);
  function showDate(time) {
    if (dateTime.parentNode !== dateLine) dateLine.replaceChildren(dateTime, dateSeason);
    const text = formatTime(time), phrase = seasonPhrase(time, modelOrbit());
    if (dateTime.textContent !== text) dateTime.textContent = text;
    if (dateSeason.textContent !== phrase) dateSeason.textContent = phrase;
  }
  // While the settings panel is open, the globe centres right of the drawer, or on the phone between the top bar and the sheet.
  function frameGlobe() {
    if (!viewer) return;
    if (settings.panel !== 'open') { viewer.setInsets(); return; }
    if (!PHONE.matches) { viewer.setInsets({ left: panel.offsetWidth }); return; }
    const area = document.getElementById('globe').getBoundingClientRect();
    viewer.setInsets({ top: document.getElementById('clock').getBoundingClientRect().bottom - area.top, bottom: area.bottom - panel.getBoundingClientRect().top });
  }
  const activeLevel = () => (settings.view === 'atmosphere' && HEIGHT_OVERLAYS.has(settings.overlay) ? settings.level : 'surface');
  const shownLevel = () => latest?.level ?? activeLevel();
  const activeDepth = () => (settings.view === 'ocean' && DEPTH_OVERLAYS.has(settings.overlay) ? settings.depth : 'surface');
  const shownDepth = () => latest?.depth ?? activeDepth();
  const depthLabel = (depth) => (depth === 'surface' ? 'Surface' : `${depth} m`);
  const recent = { level: 850, depth: 200 };
  let latest = null, grid = null, viewer = null, particles = null, arrows = null, isobars = null, graticule = null, coast = null, highlight = null, rivers = null, riverNet = null, riverFlow = null, riverCellArea = null, rgb = null, running = !paused, animatedSource = null, seaCells = null;
  let cells = null, centres = null, selected = -1, hoverTip = null, sectionTip = null, neighbours = null, surface = null;
  const sectionView = createCrossSectionView(document.getElementById('section'), {
    onHover: (html) => { sectionTip = html; refreshTip(); },
    onSelectSlice: (changes) => update(changes),
  });
  let geographyFields = {}, hasLand = false;
  const clock = [];
  let haltedAt = null, haltedReason = null;
  function secondsPerSimulatedDay() {
    if (clock.length < 2) return null;
    const first = clock[0], last = clock[clock.length - 1];
    if (last.wall - first.wall < 2000 || last.time <= first.time) return null;
    return ((last.wall - first.wall) / 1000) / ((last.time - first.time) / 86400);
  }

  const display = createDisplayClock();
  function recentFrames(count = 5) {
    if (clock.length < 2) return { rate: 0, interval: 500 };
    const from = Math.max(0, clock.length - count);
    const first = clock[from], last = clock[clock.length - 1];
    if (last.wall <= first.wall) return { rate: 0, interval: 500 };
    return { rate: (last.time - first.time) / (last.wall - first.wall), interval: (last.wall - first.wall) / (clock.length - 1 - from) };
  }
  /*
   * The address bar always holds a link to the current view: every
   * setting, the globe's orientation and whether the model is paused,
   * rewritten in place a moment after the last change. The page reads
   * the query string only when it starts.
   */
  let urlVersion = -1, urlRunning = null, urlTimer = 0;
  function reflectUrl() {
    const url = new URL(location.href);
    for (const key of Object.keys(DEFAULTS)) url.searchParams.set(key, String(settings[key]));
    if (viewer) {
      const orientation = viewer.view();
      const tenth = (x) => String(Math.round(10 * x) / 10 || 0);
      url.searchParams.set('lat', tenth(orientation.lat));
      url.searchParams.set('lon', tenth(orientation.lon));
      url.searchParams.set('zoom', String(Math.round(orientation.zoom)));
      if (Math.abs(orientation.roll) >= 0.05) url.searchParams.set('roll', tenth(orientation.roll)); else url.searchParams.delete('roll');
      for (const axis of ['x', 'y']) { const offset = Math.round(1e4 * orientation[axis]) / 1e4; if (offset) url.searchParams.set(axis, String(offset)); else url.searchParams.delete(axis); }
    }
    if (running) url.searchParams.delete('paused'); else url.searchParams.set('paused', '');
    history.replaceState(null, '', url);
  }
  function scheduleUrl() { clearTimeout(urlTimer); urlTimer = setTimeout(reflectUrl, 300); }

  let stats = null;
  /*
   * Frames that came late for want of the GPU, counted each second and
   * sent to the worker, whose pacer decides whether a pause between its
   * steps helps. A frame is late when it comes more than half an interval
   * after the display's own frame interval (the median of the last
   * second's), unless the page's own work since the last frame (frame
   * messages, this loop, and the globe's and the particles' drawing)
   * accounts for the delay.
   */
  const pacing = { last: 0, start: 0, late: 0, busy: 0, interval: 1000 / 60, gaps: [] };
  function measurePace(now) {
    if (pacing.last) {
      const gap = now - pacing.last;
      pacing.gaps.push(gap);
      if (gap > 1.5 * pacing.interval && gap - pacing.busy > 1.5 * pacing.interval) pacing.late++;
    }
    pacing.last = now;
    pacing.busy = 0;
    if (now - pacing.start < 1000) return;
    if (pacing.gaps.length >= 10) pacing.interval = pacing.gaps.sort((a, b) => a - b)[pacing.gaps.length >> 1];
    if (running && pacing.start && pace) worker.postMessage({ type: 'pace', late: pacing.late });
    pacing.start = now;
    pacing.late = 0;
    pacing.gaps.length = 0;
  }
  function tick(now) {
    requestAnimationFrame(tick);
    const started = performance.now();
    if (viewer) pacing.busy += viewer.takeBusyTime();
    if (particles) pacing.busy += particles.takeBusyTime();
    measurePace(now);
    try { perFrame(now); } finally { pacing.busy += performance.now() - started; }
  }
  function perFrame(now) {
    if (stats && settings.stats === 'on') stats.update();
    if (viewer && (viewer.viewVersion() !== urlVersion || running !== urlRunning)) { urlVersion = viewer.viewVersion(); urlRunning = running; scheduleUrl(); }
    if (!latest) return;
    const time = display.advance(now, latest.time, { ...recentFrames(), running });
    if (running) showDate(time);
    if (settings.view === 'space' && viewer) viewer.setSpace({ enabled: true, sun: sunDirection(time, undefined, modelOrbit()), sidereal: 2 * Math.PI * time * (1 / DAY + 1 / YEAR), frame: settings.frame, ambient: settings.ambient, intensity: settings.sun });
  }
  requestAnimationFrame(tick);

  const worker = new Worker(new URL('./model.worker.js', import.meta.url), { type: 'module' });

  function setup(size, relax) {
    grid = new Grid(size, { relax });
    rgb = new Uint8Array(3 * grid.size);
    viewer = initUnifiedViewer(document.getElementById('globe'), grid, { backgroundColor: 0x151515, controls: false, getColor: () => ({ r: 0.25, g: 0.25, b: 0.25 }) });
    uploaded = null;
    arrows = viewer.addArrowLayer({ opacity: 0.5 });
    isobars = viewer.addContourLayer({ opacity: 0.25 });
    graticule = viewer.addGraticuleLayer({ opacity: 0.25 });
    coast = viewer.addSegmentLayer({ opacity: 0.6 });
    rivers = viewer.addRiverLayer({ opacity: 0.92 });
    highlight = viewer.addSegmentLayer({ color: 0xffe8a0, opacity: 1 });
    cells = [...grid];
    centres = new Float32Array(3 * cells.length);
    for (const cell of cells) { const c = cell.centerVertex, r = Math.hypot(c.x, c.y, c.z); centres[3 * cell.index] = c.x / r; centres[3 * cell.index + 1] = c.y / r; centres[3 * cell.index + 2] = c.z / r; }
    selected = -1;
    neighbours = new Int32Array(6 * cells.length).fill(-1);
    for (const cell of cells) (cell.neighbors || []).forEach((other, k) => { if (k < 6) neighbours[6 * cell.index + k] = other.index; });
    surface = new Float32Array(4 * cells.length);
    particles = createWindParticles(document.getElementById('globe'), viewer, grid);
    viewer.setProjection(settings.projection);
    if (view) viewer.setView(view);
  }
  function teardown() {
    if (particles) particles.dispose();
    if (viewer) viewer.dispose();
    particles = viewer = arrows = isobars = graticule = coast = rivers = highlight = null;
    riverNet = riverFlow = riverCellArea = null;
    cells = centres = null; selected = -1;
  }

  /*
   * Terrain shading for the satellite view: each cell's normal is tilted
   * against the elevation gradient fitted over its neighbours, with the
   * slope exaggerated twenty-fold so that a kilometre over a hundred
   * kilometres reads as a hillside, which lengthens into shadow as the sun
   * sets.
   */
  const SLOPE_EXAGGERATION = 20, EARTH_RADIUS = 6.371e6;
  function uploadSlopes() {
    if (!viewer || !cells || !latest || !latest.elevation) return;
    const slopes = new Float32Array(3 * cells.length), height = (i) => Math.max(0, latest.elevation[i]);
    for (let i = 0; i < cells.length; i++) {
      const cx = centres[3 * i], cy = centres[3 * i + 1], cz = centres[3 * i + 2];
      let gx = 0, gy = 0, gz = 0, count = 0;
      for (let k = 0; k < 6; k++) {
        const j = neighbours[6 * i + k];
        if (j < 0) continue;
        const dx = centres[3 * j] - cx, dy = centres[3 * j + 1] - cy, dz = centres[3 * j + 2] - cz, d2 = dx * dx + dy * dy + dz * dz;
        const rise = (height(j) - height(i)) / d2;
        gx += rise * dx; gy += rise * dy; gz += rise * dz; count++;
      }
      const scale = count ? SLOPE_EXAGGERATION * 2 / count / EARTH_RADIUS : 0;
      let nx = cx - scale * gx, ny = cy - scale * gy, nz = cz - scale * gz;
      const r = Math.hypot(nx, ny, nz) || 1;
      slopes[3 * i] = nx / r; slopes[3 * i + 1] = ny / r; slopes[3 * i + 2] = nz / r;
    }
    viewer.updateSlopes(slopes);
  }

  function paintSatellite() {
    const cloud = latest.cloud, ice = latest.ice, cover = latest.concentration, land = latest.land, soil = latest.soil, snow = latest.snow, vegetation = latest.vegetation, cloudTop = latest.cloudTop, cloudBase = latest.cloudBase, chl = latest.chlorophyll, meltPond = latest.meltPond;
    if (!cloud || !ice || !cloudTop || !cloudBase || (land && (!soil || !snow))) return;
    document.querySelector('.scaleRow').classList.add('hidden');
    overlayLabel = 'Satellite view';
    const showClouds = settings.clouds !== 'off';
    let highest = 0;
    for (let i = 0; i < grid.size; i++) {
      const opacity = showClouds ? cloudAlbedo(cloud[i] * 1000) : 0;
      if (opacity > 0.01 && cloudTop[i] > highest) highest = cloudTop[i];
      const onLand = land && land[i];
      const frozen = onLand ? Math.min(1, snow[i] / 20) : (cover && cover[i] > 0 ? cover[i] : 1) * Math.min(1, ice[i] / 0.5);
      const wet = !onLand ? 0 : vegetation ? vegetation[i] : Math.min(1, soil[i] / 150);
      const bloom = !onLand && chl && Number.isFinite(chl[i]) ? Math.min(0.65, Math.max(0, (chl[i] - 0.12) / 1.4)) : 0;
      const pond = !onLand && frozen > 0 && meltPond && meltPond[i] > 0 ? Math.min(0.75, 1.5 * meltPond[i]) : 0;
      for (let j = 0; j < 3; j++) {
        const ground = onLand ? DRY_LAND[j] + wet * (WET_LAND[j] - DRY_LAND[j]) : OCEAN_COLOR[j] + bloom * (BLOOM_COLOR[j] - OCEAN_COLOR[j]);
        const white = onLand ? SNOW_COLOR[j] : ICE_COLOR[j] + pond * (POND_COLOR[j] - ICE_COLOR[j]);
        const base = ground + frozen * (white - ground);
        rgb[3 * i + j] = LINEAR[Math.round(255 * (base + opacity * (CLOUD_COLOR[j] - base)))];
      }
      surface[4 * i] = onLand ? 0.06 : 1 - 0.85 * frozen;
      surface[4 * i + 1] = opacity;
      surface[4 * i + 2] = showClouds ? cloudTop[i] : 0;
      surface[4 * i + 3] = showClouds ? cloudBase[i] : 0;
    }
    viewer.updateColors(rgb);
    viewer.updateSurface(surface, highest);
    uploaded = null;
  }

  function paintAerosolPlumes() {
    const dust = latest.dust, salt = latest.seaSalt, smoke = latest.smoke, dms = latest.dms, total = latest.aerosol;
    if (!dust || !salt || !total) return;
    const land = latest.land, elevation = latest.elevation;
    for (let i = 0; i < grid.size; i++) {
      const onLand = land && land[i];
      const elev = onLand && elevation ? Math.min(1, Math.max(0, elevation[i] / 4000)) : 0;
      const landShade = 0.14 + 0.09 * elev;
      const br = onLand ? landShade * 1.04 : PLUME_SEA[0];
      const bg = onLand ? landShade * 0.98 : PLUME_SEA[1];
      const bb = onLand ? landShade * 0.90 : PLUME_SEA[2];
      const aDust = 1 - Math.exp(-Math.max(0, dust[i]) / 0.28);
      const aSalt = 1 - Math.exp(-Math.max(0, salt[i]) / 0.18);
      const smk = smoke ? Math.max(0, smoke[i]) : 0;
      const aSmoke = 1 - Math.exp(-smk / 0.22);
      const dmsVal = dms ? Math.max(0, dms[i]) : 0;
      const aDms = 0.85 * (1 - Math.exp(-dmsVal / 0.025));
      const bio = Math.max(0, total[i] - dust[i] - salt[i] - smk - dmsVal);
      const aBio = 0.55 * (1 - Math.exp(-bio / 0.22));
      const aSum = aDust + aSalt + aSmoke + aBio + aDms;
      const alpha = Math.min(1, 1 - (1 - aDust) * (1 - aSalt) * (1 - aSmoke) * (1 - aBio) * (1 - aDms));
      let r = br, g = bg, b = bb;
      if (aSum > 1e-6) {
        const pr = (aDust * PLUME_DUST[0] + aSalt * PLUME_SALT[0] + aSmoke * PLUME_SMOKE[0] + aBio * PLUME_BIO[0] + aDms * PLUME_DMS[0]) / aSum;
        const pg = (aDust * PLUME_DUST[1] + aSalt * PLUME_SALT[1] + aSmoke * PLUME_SMOKE[1] + aBio * PLUME_BIO[1] + aDms * PLUME_DMS[1]) / aSum;
        const pb = (aDust * PLUME_DUST[2] + aSalt * PLUME_SALT[2] + aSmoke * PLUME_SMOKE[2] + aBio * PLUME_BIO[2] + aDms * PLUME_DMS[2]) / aSum;
        r = br + alpha * (pr - br);
        g = bg + alpha * (pg - bg);
        b = bb + alpha * (pb - bb);
      }
      rgb[3 * i] = LINEAR[Math.round(255 * Math.min(1, Math.max(0, r)))];
      rgb[3 * i + 1] = LINEAR[Math.round(255 * Math.min(1, Math.max(0, g)))];
      rgb[3 * i + 2] = LINEAR[Math.round(255 * Math.min(1, Math.max(0, b)))];
    }
    viewer.updateColors(rgb);
    renderPlumeScale();
    overlayLabel = `${OVERLAY_NAMES[settings.overlay]} · wind @ ${levelLabel(shownLevel())}`;
    document.querySelector('.scaleRow').classList.remove('hidden');
    uploaded = null;
  }

  function paintPrecipRadar(overlay) {
    const precip = latest[overlay.field], ptype = latest.precipType;
    if (!precip || !ptype) return;
    const land = latest.land, elevation = latest.elevation;
    const isLog = useLogScale(overlay);
    const [min, max] = (isLog ? overlay.logRange : overlay.range)(shownLevel(), settings);
    const logMin = Math.log(min), logSpan = Math.log(max / min);
    const [fadeLo, fadeLog, fadeLin] = overlay.radarFade ?? [0.04, 0.35, 0.6];
    const fadeHi = isLog ? fadeLog : fadeLin;
    const swatch = new Uint8Array(3);
    const smooth = !!overlay.radarSmooth && neighbours;
    for (let i = 0; i < grid.size; i++) {
      const onLand = land && land[i];
      const elev = onLand && elevation ? Math.min(1, Math.max(0, elevation[i] / 4000)) : 0;
      const landShade = 0.14 + 0.10 * elev;
      const br = onLand ? landShade * 1.03 : PLUME_SEA[0];
      const bg = onLand ? landShade * 0.99 : PLUME_SEA[1];
      const bb = onLand ? landShade * 0.93 : PLUME_SEA[2];
      let v = precip[i] * overlay.scale;
      if (smooth) {
        let sum = 0, count = 0;
        for (let k = 0; k < 6; k++) {
          const j = neighbours[6 * i + k];
          if (j >= 0) { sum += precip[j]; count++; }
        }
        if (count > 0) v = 0.75 * v + 0.25 * (sum / count) * overlay.scale;
      }
      let r = br, g = bg, b = bb;
      if (v > fadeLo) {
        const a = Math.min(1, (v - fadeLo) / (fadeHi - fadeLo));
        const alpha = a * a * (3 - 2 * a);
        const t = isLog ? (Math.log(Math.max(min, v)) - logMin) / logSpan : (v - min) / (max - min);
        const kind = Math.max(0, Math.min(3, Math.round(ptype[i])));
        color(t, RADAR_RAMPS[kind], swatch, 0);
        r = br + alpha * (swatch[0] / 255 - br);
        g = bg + alpha * (swatch[1] / 255 - bg);
        b = bb + alpha * (swatch[2] / 255 - bb);
      }
      rgb[3 * i] = LINEAR[Math.round(255 * Math.min(1, Math.max(0, r)))];
      rgb[3 * i + 1] = LINEAR[Math.round(255 * Math.min(1, Math.max(0, g)))];
      rgb[3 * i + 2] = LINEAR[Math.round(255 * Math.min(1, Math.max(0, b)))];
    }
    viewer.updateColors(rgb);
    renderRadarScale();
    overlayLabel = `${OVERLAY_NAMES[settings.overlay]} (${min}–${max} ${overlay.unit}) · wind @ ${levelLabel(shownLevel())}`;
    document.querySelector('.scaleRow').classList.remove('hidden');
    uploaded = null;
  }

  /*
   * The overlay is coloured on the GPU: the page sets the colour map and
   * uploads the field only when a new one arrives. Until the frame
   * carries the chosen field, the globe and legend keep the last one.
   */
  let overlayLabel = '', uploaded = null, iceCache = { ice: null, cover: null, sea: null, values: null }, iceCoverCache = { cover: null, sea: null, values: null }, pondCache = { pond: null, cover: null, sea: null, values: null }, elevCache = { elev: null, land: null, values: null };
  function overlayValues(overlay) {
    if (overlay.field === 'ice' && latest.ice && latest.concentration) {
      if (iceCache.ice !== latest.ice || iceCache.cover !== latest.concentration || iceCache.sea !== seaCells) {
        const ice = latest.ice, cover = latest.concentration, out = new Float32Array(ice.length);
        for (let i = 0; i < ice.length; i++) out[i] = seaCells && !seaCells[i] ? NaN : ice[i] * cover[i];
        iceCache = { ice, cover, sea: seaCells, values: out };
      }
      return iceCache.values;
    }
    if (overlay.field === 'concentration' && latest.concentration) {
      if (iceCoverCache.cover !== latest.concentration || iceCoverCache.sea !== seaCells) {
        const cover = latest.concentration, out = new Float32Array(cover.length);
        for (let i = 0; i < cover.length; i++) out[i] = seaCells && !seaCells[i] ? NaN : cover[i];
        iceCoverCache = { cover, sea: seaCells, values: out };
      }
      return iceCoverCache.values;
    }
    if (overlay.field === 'meltPond' && latest.meltPond && latest.concentration) {
      if (pondCache.pond !== latest.meltPond || pondCache.cover !== latest.concentration || pondCache.sea !== seaCells) {
        const pond = latest.meltPond, cover = latest.concentration, out = new Float32Array(pond.length);
        for (let i = 0; i < pond.length; i++) out[i] = seaCells && !seaCells[i] ? NaN : pond[i] * cover[i];
        pondCache = { pond, cover, sea: seaCells, values: out };
      }
      return pondCache.values;
    }
    if (overlay.field === 'elevation' && latest.elevation && latest.land) {
      if (elevCache.elev !== latest.elevation || elevCache.land !== latest.land) {
        const elev = latest.elevation, land = latest.land, out = new Float32Array(elev.length);
        for (let i = 0; i < elev.length; i++) out[i] = land[i] ? Math.max(0, elev[i]) : Math.min(-1e-3, elev[i]);
        elevCache = { elev, land, values: out };
      }
      return elevCache.values;
    }
    return aloft(latest[overlay.field]);
  }
  function defaultPaletteFor(overlay) {
    if (overlay.field === 'temperature' && settings.tempScale === 'level') return 'spectrum';
    return overlay.palette ?? (overlay.kind === 'clouds' ? 'cloud white' : overlay.kind === 'plumes' ? 'RGB plumes' : overlay.kind === 'radar' ? 'weather radar' : 'viridis');
  }
  const defaultScaleFor = (overlay) => (overlay.log ? 'log' : 'linear');
  const useLogScale = (overlay) => !!overlay.logRange && (settings.colorScale === 'log' || (settings.colorScale === 'auto' && !!overlay.log));
  function paintOverlay() {
    if (settings.view === 'space') { paintSatellite(); return; }
    const overlay = OVERLAYS[settings.overlay];
    const scaleRow = document.querySelector('.scaleRow');
    if (!overlay.field) {
      viewer.setColorMap({ kind: 'flat', color: NO_OVERLAY });
      scaleRow.classList.add('hidden');
      overlayLabel = settings.view === 'ocean' ? `Current @ ${depthLabel(shownDepth())} · no overlay` : `Wind @ ${levelLabel(shownLevel())} · no overlay`;
      return;
    }
    if (overlay.kind === 'plumes' && settings.palette === 'auto') { paintAerosolPlumes(); return; }
    if (overlay.kind === 'radar' && settings.palette === 'auto') { paintPrecipRadar(overlay); return; }
    const values = overlayValues(overlay);
    if (!values) return;
    const contextArg = settings.view === 'ocean' ? shownDepth() : shownLevel();
    const isLog = useLogScale(overlay);
    const [min, max] = (isLog ? overlay.logRange : overlay.range)(contextArg, settings);
    if (overlay.kind === 'clouds' && settings.palette === 'auto') {
      viewer.setColorMap({ kind: 'cover', a: overlay.scale * COVER_RANGE / (CLOUD_OPACITY_SCALE * max), base: COVER_BASE, terrain: hasLand });
      renderScale(COVER_STOPS, min, max, overlay.unit);
      overlayLabel = `${OVERLAY_NAMES[settings.overlay]} · wind @ ${levelLabel(shownLevel())}`;
    } else {
      const paletteName = settings.palette === 'auto' ? defaultPaletteFor(overlay) : settings.palette;
      const stops = PALETTES[paletteName] ?? PALETTES.viridis;
      const split = SPLIT_PALETTES.has(paletteName);
      if (isLog) {
        const span = Math.log(max / min);
        viewer.setColorMap({ kind: 'palette', stops, a: 1 / span, b: -Math.log(min) / span, log: true, logScale: overlay.scale, logMin: min, split, missing: NO_DATA, terrain: hasLand });
      } else {
        viewer.setColorMap({ kind: 'palette', stops, a: overlay.scale / (max - min), b: ((overlay.offset || 0) - min) / (max - min), split, missing: NO_DATA, terrain: hasLand });
      }
      renderScale(stops, min, max, overlay.unit, isLog, split);
      const columnField = ['ps', 'mslp', 'rain', 'radar', 'precipitation', 'water', 'cloud', 'cloudLow', 'cloudMid', 'cloudHigh', 'cloudCumulus', 'cloudDeck', 'dust', 'seaSalt', 'dms', 'smoke', 'aerosol', 'inp', 'ccn', 'dropletRadius', 'ice', 'concentration', 'meltPond', 'albedo', 'shortwave', 'longwave', 'soil', 'groundwater', 'canopyWater', 'snow', 'vegetation', 'elevation'].includes(overlay.field);
      overlayLabel = settings.view === 'ocean' ? (DEPTH_OVERLAYS.has(settings.overlay) ? `${OVERLAY_NAMES[settings.overlay]} @ ${depthLabel(shownDepth())}` : `${OVERLAY_NAMES[settings.overlay]} · current @ ${depthLabel(shownDepth())}`) : columnField ? `${OVERLAY_NAMES[settings.overlay]} · wind @ ${levelLabel(shownLevel())}` : `${OVERLAY_NAMES[settings.overlay]} @ ${levelLabel(shownLevel())}`;
    }
    scaleRow.classList.remove('hidden');
    if (values !== uploaded) { viewer.updateValues(values); uploaded = values; }
  }

  /*
   * Where a pressure level lies under the ground, its surface pressure
   * below the level's, the level's fields are masked and the particles
   * are kept out, so the relief shows through the field.
   */
  let clipped = { source: null, ps: null, pressure: 0, values: null, cells: null };
  const clipping = () => (settings.view === 'atmosphere' && HEIGHT_OVERLAYS.has(settings.overlay) && shownLevel() !== 'surface' && latest.ps ? 100 * shownLevel() : 0);
  function clip(source) {
    const pressure = clipping(), ps = latest.ps;
    if (clipped.source !== source || clipped.ps !== ps || clipped.pressure !== pressure) {
      const values = source ? Float32Array.from(source, (v, i) => (ps[i] < pressure ? NaN : v)) : null;
      const cells = Uint8Array.from(ps, (p) => (p < pressure ? 0 : 1));
      clipped = { source, ps, pressure, values, cells };
    }
    return clipped;
  }
  const aloft = (values) => (values && clipping() ? clip(values).values : values);
  const aloftCells = () => (clipping() ? clip(null).cells : null);

  function paintWind() {
    const ocean = settings.view === 'ocean' && ready.ocean;
    const reference = ocean ? (shownDepth() === 'surface' ? CURRENT_REFERENCE : CURRENT_REFERENCE / 2) : atLevel(REFERENCE_SPEED, shownLevel());
    const field = ocean ? latest.currents : latest.wind;
    const animate = settings.view === 'space' ? 'none' : settings.animate;
    arrows.setVisible(animate === 'arrows');
    particles.setVisible(animate === 'particles');
    if (animate === 'arrows' && field) arrows.update(field, { referenceSpeed: reference });
    const source = ocean ? `current ${shownDepth()}` : `wind ${shownLevel()}`;
    if (animate === 'particles' && field && source !== animatedSource) { particles.reset(); animatedSource = source; }
    if (animate === 'particles' && field) particles.setField(field, reference, ocean ? seaCells : aloftCells());
    const shown = reference < 1 ? reference.toFixed(1) : reference.toFixed(0);
    const note = animate === 'particles' ? `full pace at ${shown} m/s` : animate === 'arrows' ? `full arrow at ${shown} m/s` : '';
    document.getElementById('data').textContent = note ? `${overlayLabel} · ${note}` : overlayLabel;
  }

  function paintGraticule() {
    if (!graticule) return;
    graticule.setVisible(settings.graticule !== 'off');
    if (settings.graticule !== 'off') graticule.update(Number(settings.graticule));
  }

  function paintIsobars() {
    const on = settings.isobars === 'on' && settings.view !== 'space';
    isobars.setVisible(on);
    if (!on) return;
    const isolines = isolinesFor(shownLevel()), field = isolines.field(latest);
    if (field) isobars.update(field, Number(settings[isolines.setting]));
  }

  function paintRivers() {
    if (!rivers) return;
    const on = (settings.view === 'space' || settings.rivers === 'on') && hasLand && !!riverNet;
    rivers.setVisible(on);
    if (!on || !latest) return;
    const raw = latest.riverDischarge;
    let hasPrognostic = false;
    if (raw) {
      for (let i = 0; i < raw.length; i++) if (raw[i] > 1) { hasPrognostic = true; break; }
    }
    if (hasPrognostic) {
      riverFlow = raw;
    } else if (latest.soil && riverCellArea) {
      const C = riverCellArea.length;
      const proxy = new Float32Array(C);
      const rain = latest.rain, soil = latest.soil, land = latest.land;
      for (let i = 0; i < C; i++) {
        if (!land || !land[i]) continue;
        const wet = Math.max(0, Math.min(1, (soil[i] - 120) / 420));
        const r = rain ? Math.max(0, rain[i]) / 10800 : 0;
        proxy[i] = wet * wet * 1.4e-5 + 0.35 * wet * r;
      }
      riverFlow = accumulateDiagnosticDischarge(riverNet, riverCellArea, proxy, riverFlow);
    }
    if (riverFlow) rivers.update(riverFlow);
  }

  function fillSelect(select, items, value) {
    const entries = items.map((item) => (Array.isArray(item) ? item : [item, item]));
    const sig = entries.map(([v, label]) => `${v}=${label}`).join('\n');
    if (select.dataset.sig !== sig) {
      select.dataset.sig = sig;
      select.replaceChildren(...entries.map(([v, label]) => { const option = document.createElement('option'); option.value = v; option.textContent = label; return option; }));
    }
    if (select.value !== value) select.value = value;
  }

  function fillSegments(group, values, labels) {
    if ([...group.children].map((button) => button.dataset.value).join('\n') !== values.join('\n')) {
      group.replaceChildren(...values.map((v, k) => { const button = document.createElement('button'); button.dataset.value = v; button.textContent = labels[k]; return button; }));
    }
  }

  function isolineChoice() {
    const isolines = isolinesFor(activeLevel());
    return settings.isobars === 'off' ? 'off' : String(settings[isolines.setting]);
  }

  const overlayAvailable = (key) => { const guard = OVERLAY_GUARDS[key]; return !guard || !ready ? true : guard(ready.options); };

  function renderSectionLegend() {
    const meta = sectionView.legendMeta();
    const scaleRow = document.querySelector('.scaleRow');
    scaleRow.classList.remove('hidden');
    const stops = meta.palette.map(([, r, g, b]) => [r / 255, g / 255, b / 255]);
    const canvas = document.getElementById('scale'), c = canvas.getContext('2d'), image = c.createImageData(canvas.width, 1);
    for (let x = 0; x < canvas.width; x++) {
      const t = x / (canvas.width - 1);
      let rgbAt = stops[stops.length - 1];
      for (let i = 1; i < meta.palette.length; i++) {
        if (t <= meta.palette[i][0]) {
          const [t0, r0, g0, b0] = meta.palette[i - 1], [t1, r1, g1, b1] = meta.palette[i];
          const f = (t - t0) / Math.max(1e-6, t1 - t0);
          rgbAt = [(r0 + f * (r1 - r0)) / 255, (g0 + f * (g1 - g0)) / 255, (b0 + f * (b1 - b0)) / 255];
          break;
        }
      }
      image.data[4 * x] = Math.round(255 * rgbAt[0]);
      image.data[4 * x + 1] = Math.round(255 * rgbAt[1]);
      image.data[4 * x + 2] = Math.round(255 * rgbAt[2]);
      image.data[4 * x + 3] = 255;
    }
    c.putImageData(image, 0, 0);
    setScaleTicks(meta.ticks);
    const sliceNames = { hadley: 'Hadley / Ferrel / Polar', walker: 'Walker circulation', meridian: `Meridian ${Math.abs(settings.sectionLon)}°${settings.sectionLon >= 0 ? 'E' : 'W'}`, latitude: `Latitude ${Math.abs(settings.sectionLat)}°${settings.sectionLat >= 0 ? 'N' : 'S'}` };
    document.getElementById('data').textContent = `${sliceNames[settings.sectionSlice] ?? 'Cross-section'} · ${meta.title}`;
  }

  function render() {
    const mode = settings.view === 'ocean' ? 'ocean' : 'atmosphere', overlayBox = document.getElementById('overlayOptions');
    const sec = settings.view === 'section';
    if (settings.view !== 'space' && !sec && !overlayAvailable(settings.overlay)) {
      settings.overlay = MODE_DEFAULT_OVERLAY[mode];
      saveSettings(settings);
    }
    subscribe();
    const isolines = isolinesFor(activeLevel());
    if (!isolines.steps.includes(settings[isolines.setting])) {
      settings[isolines.setting] = isolines.steps.reduce((a, b) => (Math.abs(b - settings[isolines.setting]) < Math.abs(a - settings[isolines.setting]) ? b : a));
      saveSettings(settings);
    }
    fillSegments(document.getElementById('isolineSegments'), ['off', ...isolines.steps.map(String)], ['Off', ...isolines.steps.map(String)]);
    const rows = MODE_OVERLAYS[mode].map((row) => row.filter(overlayAvailable)).filter((row) => row.length);
    const overlaySig = `${mode}:${rows.map((r) => r.join(',')).join('|')}`;
    if (overlayBox.dataset.sig !== overlaySig) {
      overlayBox.dataset.sig = overlaySig;
      overlayBox.replaceChildren(...rows.map((row) => {
        const segment = document.createElement('div');
        segment.className = 'segmented';
        for (const key of row) {
          const button = document.createElement('button'), { short, label, unit = '' } = OVERLAYS[key];
          button.dataset.value = key;
          button.dataset.tip = label;
          button.append(...[['short', short], ['name', label], ['unit', unit]].map(([className, text]) => { const span = document.createElement('span'); span.className = className; span.textContent = text; return span; }));
          segment.append(button);
        }
        return segment;
      }));
    }
    for (const group of panel.querySelectorAll('.options[data-setting]')) {
      const current = group.dataset.setting === 'isolines' ? isolineChoice() : String(settings[group.dataset.setting]);
      for (const button of group.querySelectorAll('button[data-value]')) button.classList.toggle('selected', button.dataset.value === current);
    }
    const chosen = overlayBox.querySelector('button.selected'), note = NOTES.get(OVERLAYS[settings.overlay].note ?? OVERLAYS[settings.overlay].label);
    if (!sec && chosen && note) { overlayNote.textContent = note; chosen.after(overlayNote); } else overlayNote.remove();
    const space = settings.view === 'space';
    const heights = settings.view === 'atmosphere' && HEIGHT_OVERLAYS.has(settings.overlay);
    document.getElementById('globeRow').classList.toggle('hidden', sec);
    document.getElementById('heightLabel').classList.toggle('hidden', !heights);
    document.getElementById('heightOptions').classList.toggle('hidden', !heights);
    const tempScale = settings.view === 'atmosphere' && settings.overlay === 'temp';
    document.getElementById('tempScaleLabel').classList.toggle('hidden', !tempScale);
    document.getElementById('tempScaleOptions').classList.toggle('hidden', !tempScale);
    const depths = settings.view === 'ocean' && DEPTH_OVERLAYS.has(settings.overlay);
    document.getElementById('depthLabel').classList.toggle('hidden', !depths);
    document.getElementById('depthOptions').classList.toggle('hidden', !depths);
    for (const id of ['overlayLabel', 'overlayOptions', 'animateLabel', 'animateOptions']) document.getElementById(id).classList.toggle('hidden', space || sec);
    for (const id of ['cloudsLabel', 'cloudsOptions', 'lightLabel', 'lightOptions', 'frameLabel', 'frameOptions']) document.getElementById(id).classList.toggle('hidden', !space);
    for (const id of ['sectionSliceLabel', 'sectionSliceOptions', 'sectionSliceNote', 'sectionFieldLabel', 'sectionFieldOptions', 'sectionFieldNote', 'sectionFlowLabel', 'sectionFlowOptions', 'sectionFlowNote', 'sectionContoursLabel', 'sectionContoursOptions', 'sectionContoursNote', 'sectionSmoothLabel', 'sectionSmoothOptions', 'sectionSmoothNote']) document.getElementById(id).classList.toggle('hidden', !sec);
    if (sec) {
      document.getElementById('sectionSliceNote').textContent = SECTION_NOTES.slice[settings.sectionSlice] ?? '';
      document.getElementById('sectionFieldNote').textContent = SECTION_NOTES.field[settings.sectionField] ?? '';
      document.getElementById('sectionFlowNote').textContent = SECTION_NOTES.flow[settings.sectionFlow] ?? '';
      document.getElementById('sectionContoursNote').textContent = SECTION_NOTES.contours[settings.sectionContours] ?? '';
      document.getElementById('sectionSmoothNote').textContent = SECTION_NOTES.smooth[settings.sectionSmooth] ?? '';
    }
    const customPos = sec && (settings.sectionSlice === 'meridian' || settings.sectionSlice === 'latitude');
    document.getElementById('sectionPosLabel').classList.toggle('hidden', !customPos);
    document.getElementById('sectionPosOptions').classList.toggle('hidden', !customPos);
    if (customPos) {
      const isLon = settings.sectionSlice === 'meridian';
      const slider = document.getElementById('sectionPosSlider');
      document.getElementById('sectionPosLabel').textContent = isLon ? 'Slice longitude' : 'Slice latitude';
      slider.min = isLon ? '-180' : '-75';
      slider.max = isLon ? '180' : '75';
      const val = isLon ? settings.sectionLon : settings.sectionLat;
      slider.value = String(val);
      document.getElementById('sectionPosReadout').textContent = isLon ? (Math.abs(val) === 180 ? '180°' : val === 0 ? '0°' : `${Math.abs(val)}°${val > 0 ? 'E' : 'W'}`) : (val === 0 ? 'EQ' : `${Math.abs(val)}°${val > 0 ? 'N' : 'S'}`);
    }
    const showSecOcean = sec && settings.sectionSlice !== 'hadley' && (!ready || ready.ocean);
    document.getElementById('sectionOceanLabel').classList.toggle('hidden', !showSecOcean);
    document.getElementById('sectionOceanOptions').classList.toggle('hidden', !showSecOcean);
    document.getElementById('sectionOceanNote').classList.toggle('hidden', !showSecOcean);
    if (showSecOcean) document.getElementById('sectionOceanNote').textContent = SECTION_NOTES.ocean[settings.sectionOcean] ?? '';
    const sphereButton = document.querySelector('[data-setting="projection"] [data-value="sphere"]');
    sphereButton.dataset.tip = space ? 'Perspective' : 'Orthographic';
    sphereButton.setAttribute('aria-label', sphereButton.dataset.tip);
    if (settings.level !== 'surface') recent.level = settings.level;
    if (settings.depth !== 'surface') recent.depth = settings.depth;
    document.getElementById('levelSlider').value = String(sliderFromLevel(recent.level));
    document.getElementById('levelReadout').textContent = levelLabel(recent.level);
    document.getElementById('levelSurface').classList.toggle('selected', settings.level === 'surface');
    document.getElementById('levelRange').classList.toggle('selected', settings.level !== 'surface');
    document.getElementById('depthSlider').value = String(sliderFromDepth(recent.depth));
    document.getElementById('depthReadout').textContent = depthLabel(recent.depth);
    document.getElementById('depthSurface').classList.toggle('selected', settings.depth === 'surface');
    document.getElementById('depthRange').classList.toggle('selected', settings.depth !== 'surface');
    document.getElementById('sunSlider').value = String(Math.sqrt(Math.min(LIGHT_MAX.sun, settings.sun) / LIGHT_MAX.sun));
    document.getElementById('ambientSlider').value = String(Math.sqrt(Math.min(LIGHT_MAX.ambient, settings.ambient) / LIGHT_MAX.ambient));
    document.getElementById('frameSlider').value = String(settings.frame);
    for (const id of ['isolineLabel', 'isolineOptions']) document.getElementById(id).classList.toggle('hidden', settings.view !== 'atmosphere');
    for (const id of ['riversLabel', 'riversOptions']) document.getElementById(id).classList.toggle('hidden', !hasLand || space || sec);
    document.getElementById('animateLabel').textContent = settings.view === 'ocean' ? 'Current animation' : 'Wind animation';
    document.getElementById('isolineLabel').textContent = isolines.label;
    document.getElementById('isolineUnit').textContent = isolines.unit;
    const paletteSelect = document.getElementById('palette');
    const colorScaleSelect = document.getElementById('colorScale');
    const overlay = OVERLAYS[settings.overlay];
    const palettes = !space && !sec && !!overlay.kind;
    const scalable = palettes && !!overlay.logRange && !(overlay.kind === 'clouds' && settings.palette === 'auto') && !(overlay.kind === 'plumes' && settings.palette === 'auto');
    paletteSelect.style.display = palettes ? '' : 'none';
    colorScaleSelect.style.display = scalable ? '' : 'none';
    if (palettes) fillSelect(paletteSelect, [['auto', `auto (${defaultPaletteFor(overlay)})`], ...Object.keys(PALETTES)], settings.palette);
    if (scalable) fillSelect(colorScaleSelect, [['auto', `auto (${defaultScaleFor(overlay)})`], ['linear', 'linear'], ['log', 'log']], settings.colorScale);
    for (const id of ['paletteLabel', 'paletteOptions']) document.getElementById(id).classList.toggle('hidden', !PHONE.matches || !palettes);
    document.querySelector('[data-control="play"]').textContent = running ? '❚❚' : '▶';
    panel.classList.toggle('hidden', settings.panel !== 'open');
    panel.inert = settings.panel !== 'open';
    document.documentElement.classList.toggle('panel-open', settings.panel === 'open');
    frameGlobe();
    document.getElementById('globe').style.visibility = sec ? 'hidden' : '';
    sectionView.setVisible(sec);
    sectionView.setOptions({ field: settings.sectionField, oceanField: settings.sectionOcean === 'current' ? 'current' : 'temp', flow: settings.sectionFlow, contours: settings.sectionContours === 'on', ocean: showSecOcean && settings.sectionOcean !== 'off' });
    if (sec) {
      sectionView.resize();
      renderSectionLegend();
    }
    if (settings.stats === 'on' && !stats) {
      stats = new Stats();
      stats.dom.style.cssText = 'position:absolute;right:12px;top:calc(56px + env(safe-area-inset-top));cursor:pointer;opacity:0.9;z-index:11';
      document.body.appendChild(stats.dom);
    }
    if (stats) stats.dom.style.display = settings.stats === 'on' ? '' : 'none';
    if (viewer) viewer.setSpace({ enabled: space, frame: settings.frame, ambient: settings.ambient, intensity: settings.sun });
    refreshTip();
    if (!latest) return;
    if (!sec) {
      paintOverlay();
      paintWind();
      paintIsobars();
      paintRivers();
      paintGraticule();
    }
    if (coast) coast.setVisible(hasLand && settings.view !== 'space' && !sec);
    showDate(latest.time);
    const rate = secondsPerSimulatedDay();
    document.getElementById('rate').textContent = !running ? (haltedAt !== null ? `halted at day ${Math.floor(haltedAt)}: ${haltedReason ?? "the model's state is no longer finite — restore a snapshot or reload"}` : 'paused') : rate === null ? 'measuring…' : `${rate.toFixed(1)} seconds per simulated day`;
    if (!document.getElementById('modelModal').classList.contains('hidden')) renderModelDetails();
  }

  function renderModelDetails() {
    if (!latest) return;
    const d = latest.diagnostics;
    const rows = d ? [
      ['Surface pressure', `<b>${(d.piMin / 100).toFixed(0)}–${(d.piMax / 100).toFixed(0)} hPa</b> — the lowest and highest on the globe right now.`],
      ['Surface temperature', `<b>${(d.meanSurfaceT + CELSIUS).toFixed(1)} °C</b> — area-weighted global mean of the skin temperature.`],
      ['Absorbed solar', `<b>${d.absorbedSolar.toFixed(0)} W/m²</b> — global mean sunlight absorbed by atmosphere and surface.`],
      ['Outgoing longwave', `<b>${d.outgoingLongwave.toFixed(0)} W/m²</b> — infrared leaving the top; absorbed solar minus this is the planet's energy imbalance, <b>${(d.absorbedSolar - d.outgoingLongwave).toFixed(0)} W/m²</b>.`],
      ...(d.energy && d.energy.day ? [['Energy balance', `${['day', 'week', 'month', 'year'].map((w) => { const x = d.energy[w]; return x ? `${w} <b>${x.net >= 0 ? '+' : ''}${x.net.toFixed(1)}</b>${x.n < x.width ? ` (${x.n} of ${x.width} d)` : ''}` : `${w} —`; }).join(', ')} W/m² — absorbed solar minus outgoing longwave, mean over whole model days to day ${d.energyDay}; only the year cancels the seasonal cycle.`]] : []),
      ['Latent heat', `<b>${d.latentHeat.toFixed(0)} W/m²</b> — heat leaving the surface as evaporation.`],
      ['Sensible heat', `<b>${d.sensibleHeat.toFixed(0)} W/m²</b> — heat conducted from the surface into the air.`],
      ['Precipitation', `<b>${(d.precipitation * 86400).toFixed(2)} mm/day</b> — global mean rain rate since the last frame, or over the last three hours while paused.`],
      ['Precipitable water', `<b>${d.columnWater.toFixed(1)} kg/m²</b> — all the vapor in a column, global mean; the same number in mm of rain.`],
      ['Cloud water', `<b>${(1000 * d.columnCloud).toFixed(0)} g/m²</b> — condensed water in a column, global mean.`],
      ['Sea ice', `<b>${(100 * d.iceFraction).toFixed(0)}%</b> of the area${d.iceThickness ? `, <b>${d.iceThickness.toFixed(2)} m</b> thick on average` : ''}.`],
      ['Planetary albedo', `<b>${d.planetaryAlbedo.toFixed(2)}</b> — the fraction of sunlight reflected back to space by clouds, ice and water.`],
    ] : [['Global state', 'waiting for the model\'s next frame…']];
    rows.push(
      ['Resolution', `<b>N=${latest.N}</b> — icosahedral grid, cells about <b>${(7720 / latest.N).toFixed(0)} km</b> across, ${ready ? `${ready.cells.toLocaleString()} cells × ${ready.layers} layers` : ''}.`],
      ['Time step', ready ? `<b>${ready.dt} s</b> per step.` : ''],
      ['Engine', latest.engine === 'gpu' ? '<b>GPU</b> — every kernel runs on the graphics processor through WebGPU in single precision.' : `<b>${latest.workers > 1 ? `${latest.workers} worker threads` : 'one thread'}</b> — the CPU engine in double precision.`],
      ...(latest.engine === 'gpu' ? [['Pacing', latest.pause ? `<b>${latest.pause} ms</b> of idle GPU after each step, so the page can draw every frame.` : '<b>none</b> — the steps run back to back.']] : []),
      ['Chosen by', deviceChoice ? `the device test: <b>${deviceChoice.engine === 'gpu' ? 'GPU' : 'CPU'} at N=${deviceChoice.N}</b>, projected ${(1440 / deviceChoice.rate).toFixed(0)} seconds per simulated day from ${deviceChoice.measured}. <button class="flat" data-action="retest">Test again</button>` : 'the page\'s address, which names the resolution, the engine or the saved run.'],
    );
    if (d && d.oceanUpperDepth !== undefined) rows.push(['Ocean', `${ready && ready.oceanLayers ? `<b>${ready.oceanLayers} hybrid layers</b>, isopycnal below the mixed layer and in depth where the water is light or shallow; ` : ''}mixed layer <b>${d.oceanUpperDepth.toFixed(0)} m</b> deep on average, currents to <b>${d.oceanSpeed.toFixed(2)} m/s</b>${d.oceanTransport !== undefined ? `, the strongest transport <b>${d.oceanTransport.toFixed(0)} Sv</b>` : ''}${d.oceanThermoclineDepth !== undefined ? `, thermocline <b>${d.oceanThermoclineDepth.toFixed(0)} m</b>` : ''}.`]);
    if (d && d.landFraction !== undefined) rows.push(['Land', `<b>${(100 * d.landFraction).toFixed(0)}%</b> of the area${ready && ready.terrain ? ' with terrain' : ', flat'}; surface <b>${(d.landMeanT + CELSIUS).toFixed(1)} °C</b>, soil water <b>${d.soilWater.toFixed(0)} kg/m²</b>, snow on <b>${(100 * d.snowFraction).toFixed(0)}%</b> of it.`]);
    document.getElementById('modelDetails').innerHTML = rows.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('');
  }

  function update(changes) {
    const before = activeLevel();
    if ('isolines' in changes) {
      const { isolines, ...rest } = changes;
      changes = isolines === 'off' ? { ...rest, isobars: 'off' } : { ...rest, isobars: 'on', [isolinesFor(before).setting]: Number(isolines) };
    }
    Object.assign(settings, changes);
    reconcile(settings);
    saveSettings(settings);
    scheduleUrl();
    if ('projection' in changes && viewer) viewer.setProjection(settings.projection);
    render();
  }

  /*
   * The worker's subscription: exactly the fields the current view
   * draws, at the level it draws them, and the global diagnostics while
   * the Model dialog is open. Sent whenever it changes.
   */
  const modelShown = () => !document.getElementById('modelModal').classList.contains('hidden');
  function subscription() {
    if (settings.view === 'section') {
      return {
        level: activeLevel(),
        depth: activeDepth(),
        fields: [],
        diagnostics: modelShown(),
        section: {
          kind: settings.sectionSlice,
          lon: settings.sectionLon,
          lat: settings.sectionLat,
          nBins: isMobile ? 60 : 72,
          ocean: settings.sectionSlice !== 'hadley' && settings.sectionOcean !== 'off',
          smooth: settings.sectionSmooth === 'on',
          tauDays: 5,
        },
      };
    }
    const fields = new Set();
    if (settings.view === 'space') for (const name of ['cloud', 'cloudTop', 'cloudBase', 'ice', 'concentration', 'meltPond', 'chlorophyll', 'soil', 'snow', 'vegetation']) fields.add(name);
    else {
      const overlay = OVERLAYS[settings.overlay];
      for (const name of overlay.fields ?? (overlay.field ? [overlay.field] : [])) {
        if (!(name in geographyFields)) fields.add(name);
      }
      if (settings.animate !== 'none') fields.add(settings.view === 'ocean' && (!ready || ready.ocean) ? 'currents' : 'wind');
      if (settings.isobars === 'on') fields.add(isolinesFor(activeLevel()).subscribe);
      if (settings.view === 'atmosphere' && HEIGHT_OVERLAYS.has(settings.overlay) && activeLevel() !== 'surface') fields.add('ps');
    }
    if (settings.view === 'space' || settings.rivers === 'on') {
      fields.add('riverDischarge');
      if (!ready?.options?.ocean?.riverRouting) { fields.add('soil'); fields.add('rain'); }
    }
    return { level: activeLevel(), depth: activeDepth(), fields: [...fields].sort(), diagnostics: modelShown(), section: null };
  }
  let subscribed = '';
  function subscribe() {
    const next = subscription(), key = JSON.stringify(next);
    if (key === subscribed) return;
    subscribed = key;
    worker.postMessage({ type: 'subscribe', subscription: next });
  }

  /*
   * The tip box in the bottom-right corner shows the full name of the
   * panel button under the pointer, or, when a cell has been clicked,
   * that cell's value of the current overlay and its position; the
   * highlighted cell's boundary follows the globe.
   */
  const DECIMALS = { '°C': 1, '%': 0, 'm/s': 2, mm: 1, 'mm/h': 1, 'kg/m²': 1, 'g/m²': 0, 'W/m²': 0, hPa: 1, m: 0, psu: 2, AOD: 2, 'mg/m³': 2, '': 2 };
  function valueAt(overlay, i) {
    if (!overlay.field) return null;
    if (seaCells && !seaCells[i] && (overlay.field === 'ice' || overlay.field === 'concentration' || overlay.field === 'meltPond')) return NaN;
    if (overlay.field === 'ice' && latest.ice && latest.concentration) {
      return latest.ice.length > i && latest.concentration.length > i ? latest.ice[i] * latest.concentration[i] * overlay.scale : NaN;
    }
    if (overlay.field === 'meltPond' && latest.meltPond && latest.concentration) {
      return latest.meltPond.length > i && latest.concentration.length > i ? latest.meltPond[i] * latest.concentration[i] * overlay.scale : NaN;
    }
    const field = latest[overlay.field];
    return field && field.length > i ? field[i] * overlay.scale + (overlay.offset || 0) : NaN;
  }
  function positionText(i) {
    const lat = Math.asin(Math.max(-1, Math.min(1, centres[3 * i + 2]))) * 180 / Math.PI, lon = Math.atan2(centres[3 * i + 1], centres[3 * i]) * 180 / Math.PI;
    const place = latest && latest.land ? (latest.land[i] ? 'land' : 'sea') : null;
    return `${Math.abs(lat).toFixed(1)}°${lat < 0 ? 'S' : 'N'} ${Math.abs(lon).toFixed(1)}°${lon < 0 ? 'W' : 'E'}${place ? ` · ${place}` : ''}`;
  }
  function readoutHtml() {
    if (selected < 0 || !latest) return null;
    const overlay = settings.view === 'space' ? null : OVERLAYS[settings.overlay];
    const value = overlay ? valueAt(overlay, selected) : null;
    let text = value === null ? 'no overlay' : Number.isNaN(value) ? `${overlay.label}: —` : `${overlay.label}: ${value.toFixed(overlay.decimals ?? DECIMALS[overlay.unit] ?? 1)} ${overlay.unit}`.trim();
    const radarFadeLo = overlay?.radarFade?.[0] ?? 0.04;
    if (overlay && overlay.kind === 'radar' && value !== null && !Number.isNaN(value) && value >= radarFadeLo && latest.precipType && latest.precipType.length > selected) {
      const kind = PRECIP_TYPE_NAMES[Math.max(0, Math.min(3, Math.round(latest.precipType[selected])))] ?? 'rain';
      text = `${text} (${kind})`;
    }
    if (overlay && overlay.kind === 'plumes' && value !== null && !Number.isNaN(value)) {
      const d = latest.dust && latest.dust.length > selected ? latest.dust[selected] : NaN;
      const s = latest.seaSalt && latest.seaSalt.length > selected ? latest.seaSalt[selected] : NaN;
      const k = latest.smoke && latest.smoke.length > selected ? latest.smoke[selected] : NaN;
      const m = latest.dms && latest.dms.length > selected ? latest.dms[selected] : NaN;
      if (!Number.isNaN(d) && !Number.isNaN(s)) {
        const parts = [`dust ${d.toFixed(2)}`, `salt ${s.toFixed(2)}`];
        if (!Number.isNaN(m) && m >= 0.001) parts.push(`dms ${m.toFixed(3)}`);
        if (!Number.isNaN(k) && k >= 0.005) parts.push(`smoke ${k.toFixed(2)}`);
        text = `${overlay.label}: ${value.toFixed(2)} AOD (${parts.join(' · ')})`;
      }
    }
    if (overlay && overlay.field === 'ice' && value !== null && !Number.isNaN(value) && latest.concentration && latest.concentration.length > selected) {
      text = `${overlay.label}: ${value.toFixed(2)} m (cover ${(100 * latest.concentration[selected]).toFixed(0)}%)`;
    }
    if (overlay && overlay.field === 'meltPond' && value !== null && !Number.isNaN(value) && latest.concentration && latest.concentration.length > selected) {
      text = `${overlay.label}: ${value.toFixed(0)}% (ice ${(100 * latest.concentration[selected]).toFixed(0)}%)`;
    }
    if ((settings.view === 'space' || settings.rivers === 'on') && riverFlow && riverFlow.length > selected && riverFlow[selected] >= 100) {
      const q = riverFlow[selected];
      const qText = q >= 1000 ? `${Math.round(q).toLocaleString()} m³/s` : `${q.toFixed(0)} m³/s`;
      text = text === 'no overlay' ? `River flow: ${qText}` : `${text} · river ${qText}`;
    }
    return `<div class="value">${text}</div><div>${positionText(selected)}</div>`;
  }
  const COARSE_POINTER = matchMedia('(pointer: coarse)');
  let usingTouch = COARSE_POINTER.matches;
  COARSE_POINTER.addEventListener('change', (event) => { usingTouch = event.matches; refreshTip(); });
  const CONTROLS_HINT = {
    mouse: '<span><b>Left-click &amp; drag</b> rotate</span> · <span><b>Right-click &amp; drag</b> translate</span> · <span><b>Alt+click &amp; drag</b> roll</span> · <span><b>Scroll</b> zoom</span>',
    touch: '<span><b>1-finger drag</b> rotate</span> · <span><b>2-finger drag</b> translate</span> · <span><b>Pinch</b> zoom</span> · <span><b>2-finger twist</b> roll</span>',
  };
  function refreshTip() {
    const tip = document.getElementById('tip');
    const primary = hoverTip !== null ? `<div class="value">${hoverTip}</div>` : settings.view === 'section' ? sectionTip : readoutHtml();
    const isHint = primary === null && settings.view !== 'section';
    const html = isHint ? (usingTouch ? CONTROLS_HINT.touch : CONTROLS_HINT.mouse) : primary;
    tip.classList.toggle('hint', isHint);
    tip.classList.toggle('hidden', html === null);
    if (html !== null && tip.innerHTML !== html) tip.innerHTML = html;
  }
  function select(i) {
    selected = i;
    if (!highlight) return;
    if (i < 0) { highlight.setVisible(false); refreshTip(); return; }
    const verts = cells[i].vertices || [], positions = new Float32Array(6 * verts.length), which = new Int32Array(verts.length);
    for (let k = 0; k < verts.length; k++) {
      const a = verts[k], b = verts[(k + 1) % verts.length], ra = Math.hypot(a.x, a.y, a.z), rb = Math.hypot(b.x, b.y, b.z);
      positions.set([a.x / ra, a.y / ra, a.z / ra, b.x / rb, b.y / rb, b.z / rb], 6 * k);
      which[k] = i;
    }
    highlight.set(positions, which);
    highlight.setVisible(true);
    refreshTip();
  }
  function nearestCell(point) {
    let best = -1, bestDot = -Infinity;
    for (let i = 0; i < cells.length; i++) {
      const d = point[0] * centres[3 * i] + point[1] * centres[3 * i + 1] + point[2] * centres[3 * i + 2];
      if (d > bestDot) { bestDot = d; best = i; }
    }
    return best;
  }
  {
    const globe = document.getElementById('globe');
    /*
     * A tap selects the cell under it: one pointer, pressed and lifted
     * within half a second without moving more than `slack` pixels. A
     * second finger landing turns the press into a gesture. On a phone a
     * tap closes the open settings sheet instead.
     */
    let press = null;
    const down = new Set();
    globe.addEventListener('pointerdown', (event) => {
      const touched = event.pointerType === 'touch';
      if (touched !== usingTouch) { usingTouch = touched; refreshTip(); }
      down.add(event.pointerId);
      press = event.button === 0 && down.size === 1 ? { id: event.pointerId, x: event.clientX, y: event.clientY, at: performance.now(), slack: event.pointerType === 'touch' ? 10 : 4 } : null;
    });
    globe.addEventListener('pointercancel', (event) => { down.delete(event.pointerId); press = null; });
    globe.addEventListener('pointerup', (event) => {
      down.delete(event.pointerId);
      if (!press || press.id !== event.pointerId) return;
      const moved = Math.hypot(event.clientX - press.x, event.clientY - press.y), held = performance.now() - press.at, { slack } = press;
      press = null;
      if (moved > slack || held > 500 || !viewer || !cells) return;
      if (PHONE.matches && settings.panel === 'open') { update({ panel: 'closed' }); return; }
      const rect = globe.getBoundingClientRect(), point = viewer.unprojectPoint(event.clientX - rect.left, event.clientY - rect.top, [0, 0, 0]);
      select(point ? nearestCell(point) : -1);
    });
    const handle = document.getElementById('sheetHandle');
    let grabbed = null;
    handle.addEventListener('pointerdown', (event) => { grabbed = event.clientY; handle.setPointerCapture(event.pointerId); });
    handle.addEventListener('pointerup', (event) => { if (grabbed !== null && event.clientY >= grabbed) update({ panel: 'closed' }); grabbed = null; });
    window.addEventListener('keydown', (event) => { if (event.key === 'Escape' && selected >= 0) select(-1); });
    panel.addEventListener('mouseover', (event) => { const tipped = !PHONE.matches && event.target.closest('[data-tip]'); if (tipped) { hoverTip = tipped.dataset.tip; refreshTip(); } });
    panel.addEventListener('mouseout', (event) => { const tipped = event.target.closest('[data-tip]'); if (tipped && hoverTip !== null) { hoverTip = null; refreshTip(); } });
    document.getElementById('levelSurface').addEventListener('click', () => update({ level: 'surface' }));
    document.getElementById('levelSlider').addEventListener('input', (event) => update({ level: levelFromSlider(Number(event.target.value)) }));
    document.getElementById('depthSurface').addEventListener('click', () => update({ depth: 'surface' }));
    document.getElementById('depthSlider').addEventListener('input', (event) => update({ depth: depthFromSlider(Number(event.target.value)) }));
    document.getElementById('sunSlider').addEventListener('input', (event) => update({ sun: Math.round(1e3 * LIGHT_MAX.sun * Number(event.target.value) ** 2) / 1e3 }));
    document.getElementById('ambientSlider').addEventListener('input', (event) => update({ ambient: Math.round(1e4 * LIGHT_MAX.ambient * Number(event.target.value) ** 2) / 1e4 }));
    document.getElementById('frameSlider').addEventListener('input', (event) => update({ frame: Number(event.target.value) }));
    document.getElementById('sectionPosSlider').addEventListener('input', (event) => update(settings.sectionSlice === 'meridian' ? { sectionLon: Number(event.target.value) } : { sectionLat: Number(event.target.value) }));
  }

  let ready = null, slopesUploaded = false;
  worker.onmessage = (event) => {
    const started = performance.now();
    try { handleMessage(event); } finally { pacing.busy += performance.now() - started; }
  };
  function handleMessage(event) {
    const message = event.data;
    if (message.type === 'status') {
      document.getElementById('date').textContent = message.text;
      const progress = document.getElementById('progress');
      if (message.fraction !== null && message.fraction !== undefined) {
        progress.classList.add('visible');
        document.getElementById('progressBar').style.width = `${Math.round(100 * message.fraction)}%`;
        document.getElementById('progressText').textContent = message.text;
      }
    }
    if (message.type === 'ready') {
      const rebuild = !viewer || !ready || ready.cells !== message.cells || ready.relax !== message.relax;
      ready = message;
      if (message.levels) LEVEL_STOPS = levelStops(message.levels);
      if (rebuild) { teardown(); setup(message.N, message.relax); latest = null; }
      animatedSource = null;
      hasLand = !!message.land;
      geographyFields = hasLand ? { land: message.land, landFraction: message.landFraction, elevation: message.elevation } : {};
      seaCells = hasLand ? Uint8Array.from(message.land, (l) => 1 - l) : null;
      viewer.updateTerrain(hasLand ? message.elevation : null);
      if (hasLand) {
        coast.set(message.coast, message.coastCells);
        if (centres) sectionView.buildMiniMap(centres, message.land);
        riverNet = buildRiverNetworkFromGrid(centres, neighbours, message.land, message.elevation, EARTH_RADIUS);
        riverCellArea = new Float64Array(cells.length).fill(4 * Math.PI * EARTH_RADIUS * EARTH_RADIUS / cells.length);
        riverFlow = null;
        rivers.setNetwork(riverNet.next);
      } else {
        riverNet = riverFlow = riverCellArea = null;
      }
      slopesUploaded = false;
      if (settings.view !== 'space' && settings.view !== 'section' && !overlayAvailable(settings.overlay)) {
        settings.overlay = MODE_DEFAULT_OVERLAY[settings.view];
        saveSettings(settings);
        subscribe();
      }
      document.getElementById('date').textContent = `model ready: ${message.cells} cells × ${message.layers} layers, dt ${message.dt} s, ${message.workers > 1 ? `${message.workers} workers` : 'one thread'}`;
    }
    if (message.type === 'halted') { running = false; haltedAt = message.day; haltedReason = message.reason ?? null; clock.length = 0; scheduleUrl(); render(); }
    if (message.type === 'snapshotData') storeSnapshot(message);
    if (message.type === 'profile') showProfile(message);
    if (message.type === 'probe' && probed) { probed(message); probed = null; }
    if (message.type === 'frame') {
      document.getElementById('progress').classList.remove('visible');
      latest = { ...message.fields, ...geographyFields, time: message.time, level: message.level, depth: message.depth, diagnostics: message.diagnostics, engine: message.engine, pause: message.pause, N: ready.N, workers: ready.workers };
      if (message.section) sectionView.setData(message.section);
      if (!slopesUploaded) { uploadSlopes(); slopesUploaded = true; }
      clock.push({ wall: performance.now(), time: message.time });
      while (clock.length > 2 && clock[clock.length - 1].wall - clock[0].wall > 30000) clock.shift();
      render();
    }
  }
  worker.onerror = (error) => { document.getElementById('date').textContent = `worker error: ${error.message}`; };
  subscribed = JSON.stringify(subscription());
  const topographyUrl = topography ? new URL(topography, location.href).href : null, threads = crossOriginIsolated ? workers : 1;
  const climatologyUrl = climatology === 'off' ? false : climatology ? new URL(climatology, location.href).href : null;
  let currentRunUrl = from ? new URL(from, location.href).href : null;
  const begin = (choice = auto ? { N: maxN } : {}) => {
    const run = (auto && choice.N && Object.keys(defaults).length && defaultRunFor(choice.N, defaults)) || from;
    currentRunUrl = run ? new URL(run, location.href).href : null;
    worker.postMessage({ type: 'start', N: choice.N ?? N, from: currentRunUrl, levels, workers: threads, engine: choice.engine ?? engine, paused: !running, mobile: isMobile, subscription: JSON.parse(subscribed), land, terrain, topography: topographyUrl, climatology: climatologyUrl });
  };
  const PROBE_TIMEOUT = 120000;
  let deviceChoice = null, probed = null;
  async function deviceKey() {
    let adapter = '';
    try { const found = navigator.gpu && await navigator.gpu.requestAdapter(), info = found && found.info; if (info) adapter = [info.vendor, info.architecture, info.device, info.description].join('/'); } catch { /* no adapter to name */ }
    return [navigator.userAgent, navigator.hardwareConcurrency, adapter].join('|');
  }
  async function chooseDevice() {
    const key = await deviceKey();
    try {
      const stored = JSON.parse(localStorage.getItem('climate.device') || 'null');
      if (stored && stored.key === key && stored.version === PROBE_VERSION) return (deviceChoice = stored);
    } catch { /* storage unavailable */ }
    const reply = await new Promise((resolve, reject) => {
      probed = resolve;
      setTimeout(() => { probed = null; reject(new Error('the device test did not answer')); }, PROBE_TIMEOUT);
      worker.postMessage({ type: 'probe', engine, land, terrain, topography: topographyUrl, N: probeN(maxN) });
    });
    const choice = reply.result && pickDevice(reply.result, threads, { maxN });
    if (!choice) throw new Error(reply.error ?? 'the device test found nothing to run on');
    deviceChoice = { ...choice, key, version: PROBE_VERSION, at: Date.now() };
    try { localStorage.setItem('climate.device', JSON.stringify(deviceChoice)); } catch { /* storage unavailable */ }
    return deviceChoice;
  }
  document.getElementById('modelDetails').addEventListener('click', (event) => {
    if (!event.target.closest('[data-action="retest"]')) return;
    try { localStorage.removeItem('climate.device'); } catch { /* storage unavailable */ }
    location.reload();
  });
  if (auto) chooseDevice().then(begin, () => begin());
  else begin();

  for (const group of panel.querySelectorAll('.options[data-setting]')) {
    group.addEventListener('click', (event) => {
      const button = event.target.closest('button[data-value]');
      if (button) update({ [group.dataset.setting]: button.dataset.value });
    });
  }
  document.getElementById('palette').addEventListener('change', (event) => update({ palette: event.target.value }));
  document.getElementById('colorScale').addEventListener('change', (event) => update({ colorScale: event.target.value }));
  const localList = document.getElementById('localList'), builtinList = document.getElementById('builtinList');
  const item = (name, meta, tag, buttons) => {
    const li = document.createElement('li');
    const label = document.createElement('span'); label.className = 'name'; label.textContent = name; li.append(label);
    if (tag) { const t = document.createElement('span'); t.className = 'tag'; t.textContent = tag; li.append(t); }
    const m = document.createElement('span'); m.className = 'meta'; m.textContent = meta; li.append(m);
    for (const [text, handler] of buttons) { const b = document.createElement('button'); b.className = 'flat'; b.textContent = text; b.addEventListener('click', handler); li.append(b); }
    return li;
  };
  function selectSnapshotTab(name) {
    for (const button of document.querySelectorAll('#snapshotModal .tabs button[data-tab]')) button.classList.toggle('selected', button.dataset.tab === name);
    for (const section of document.querySelectorAll('#snapshotModal .tab[data-tab]')) section.classList.toggle('hidden', section.dataset.tab !== name);
  }
  function runResolution(name) {
    const m = name.match(/(\d+)_day\d+/);
    return m ? Number(m[1]) : null;
  }
  function loadBuiltin(entry) {
    running = false;
    haltedAt = haltedReason = null;
    clock.length = 0;
    currentRunUrl = entry.url;
    closeModals();
    scheduleUrl();
    render();
    document.getElementById('date').textContent = `loading ${entry.name}…`;
    const progress = document.getElementById('progress');
    progress.classList.add('visible');
    document.getElementById('progressBar').style.width = '0%';
    document.getElementById('progressText').textContent = `loading ${entry.name}…`;
    worker.postMessage({ type: 'load', from: entry.url, paused: true, mobile: isMobile });
  }
  function renderSeasonButtons() {
    const href = (file) => new URL(file, location.href).href;
    const activeSeasons = Array.isArray(seasonal) ? seasonal : (seasonal?.[maxN] ?? seasonal?.[String(maxN)] ?? seasonal?.[128] ?? seasonal?.['128'] ?? Object.values(seasonal ?? {})[0] ?? []);
    const seasonBox = document.getElementById('seasonActions');
    if (!seasonBox) return activeSeasons;
    if (activeSeasons.length) {
      const seg = document.createElement('div');
      seg.className = 'segmented';
      for (const s of activeSeasons) {
        const url = href(s.file);
        const entry = { file: s.file, url, name: stateName(s.file.replace(/.*\//, '')) };
        const btn = document.createElement('button');
        btn.textContent = s.season;
        btn.title = `${s.label} (N=${maxN})`;
        if (currentRunUrl && currentRunUrl === url) btn.classList.add('selected');
        btn.addEventListener('click', () => loadBuiltin(entry));
        seg.append(btn);
      }
      seasonBox.replaceChildren(seg);
      seasonBox.style.display = '';
    } else {
      seasonBox.replaceChildren();
      seasonBox.style.display = 'none';
    }
    return activeSeasons;
  }
  async function refreshSnapshots({ pickTab = false } = {}) {
    renderSeasonButtons();
    if (pickTab) selectSnapshotTab('builtin');
    const list = await listSnapshots().catch(() => []);
    if (pickTab && list.length) selectSnapshotTab('local');
    localList.replaceChildren(...list.map((meta) => item(meta.name, `day ${meta.day.toFixed(0)} · N=${meta.N} · ${(meta.bytes / 1048576).toFixed(0)} MB`, meta.source ? 'built in' : '', [
      ['Restore', () => restoreSnapshot(meta.id)],
      ['Rename', async () => { const name = prompt('Snapshot name', meta.name); if (name && name !== meta.name) { await renameSnapshot(meta.id, name); refreshSnapshots(); } }],
      ['Clone', async () => { const name = prompt('Name for the copy', `${meta.name} (copy)`); if (name) { await cloneSnapshot(meta.id, name); refreshSnapshots(); } }],
      ['Export', () => exportSnapshot(meta)],
      ['Delete', async () => { if (confirm(`Delete "${meta.name}"?`)) { await deleteSnapshot(meta.id); refreshSnapshots(); } }],
    ])));
    document.getElementById('localEmpty').style.display = list.length ? 'none' : '';
    for (const button of document.querySelectorAll('[data-snapshot="latest"]')) button.disabled = list.length === 0;
    const href = (file) => new URL(file, location.href).href;
    const allSeasons = Array.isArray(seasonal) ? seasonal.map((entry, idx) => ({ ...entry, res: null, idx })) : Object.entries(seasonal ?? {}).flatMap(([res, list]) => (Array.isArray(list) ? list.map((entry, idx) => ({ ...entry, res: Number(res), idx })) : []));
    const seasonByUrl = new Map(allSeasons.map((entry) => [href(entry.file), entry]));
    const roles = new Map(Object.entries(defaults).map(([n, file]) => [href(file), Number(n) === MOBILE_MAX_N ? 'the default on phones and tablets' : Number(n) === DESKTOP_MAX_N ? 'the default on desktops' : `the default at N=${n}`]));
    if (from && !roles.has(href(from))) roles.set(href(from), 'this page\'s run');
    const own = defaults[maxN] ? href(defaults[maxN]) : null;
    const rank = (entry) => {
      if (entry.url === own) return 4;
      const s = seasonByUrl.get(entry.url);
      if (s) return (s.res === null || s.res === maxN ? 3 : 2) - s.idx * 0.05;
      return roles.has(entry.url) ? 1 : 0;
    };
    const kept = await listRuns().catch(() => []);
    const allBuiltin = (await builtinSnapshots([...Object.values(defaults), ...allSeasons.map((s) => s.file), ...(from ? [from] : [])])).sort((a, b) => rank(b) - rank(a));
    for (const run of kept) if (!allBuiltin.some((entry) => entry.url === run.url)) allBuiltin.push({ file: run.url.replace(/.*\//, ''), url: run.url, name: run.name });
    const builtin = isMobile ? allBuiltin.filter((entry) => {
      const s = seasonByUrl.get(entry.url);
      const res = s?.res ?? runResolution(entry.name);
      return res === null || res <= maxN || entry.url === currentRunUrl;
    }) : allBuiltin;
    builtinList.replaceChildren(...builtin.map((entry) => {
      const run = kept.find((run) => run.url === entry.url);
      const day = stateDay(entry.file);
      const seasonInfo = seasonByUrl.get(entry.url);
      const tags = [...(currentRunUrl === entry.url ? ['active'] : []), ...(run ? [`cached · ${(run.bytes / 1048576).toFixed(0)} MB`] : [])];
      const metaParts = [seasonInfo ? seasonInfo.label : null, day !== null ? `day ${day}` : null, roles.has(entry.url) ? roles.get(entry.url) : null].filter(Boolean);
      return item(entry.name, metaParts.join(' · '), tags.join(' · '), [
        ['Load', () => loadBuiltin(entry)],
        ...(run ? [['Forget', async () => { await deleteRun(run.id); refreshSnapshots(); }]] : []),
      ]);
    }));
    document.getElementById('builtinNote').style.display = builtin.length ? '' : 'none';
    return list;
  }
  async function storeSnapshot(message) {
    const { meta, data } = toSnapshot(messageState(message));
    const name = `Day ${Math.floor(message.day)} · ${new Date().toLocaleString()}`;
    await saveSnapshot({ name, created: Date.now(), ...meta }, data);
    await refreshSnapshots();
    document.getElementById('date').textContent = `saved "${name}"`;
  }
  async function restoreSnapshot(id) {
    const { meta, data } = await getSnapshot(id);
    if (!meta) return;
    running = false;
    haltedAt = haltedReason = null;
    clock.length = 0;
    currentRunUrl = null;
    closeModals();
    scheduleUrl();
    render();
    const transfer = [...Object.values(data.arrays), ...(data.ocean ? Object.values(groupArrays(data.ocean)) : []), ...(data.land ? Object.values(data.land) : [])];
    worker.postMessage({ type: 'restore', snapshot: restoreMessage(meta, data) }, transfer);
  }
  const slug = (name) => name.replace(/[^A-Za-z0-9]+/g, '_').replace(/^_+|_+$/g, '') || 'snapshot';
  async function exportSnapshot(meta) {
    const { data } = await getSnapshot(meta.id);
    if (!data) return;
    document.getElementById('date').textContent = `exporting "${meta.name}"…`;
    const { saved, wide } = exportState(meta, data);
    const gz = await new Response(new Blob([encodeState(saved, { f64: wide })]).stream().pipeThrough(new CompressionStream('gzip'))).blob();
    const link = document.createElement('a');
    link.href = URL.createObjectURL(gz);
    link.download = `${slug(meta.name)}_day${Math.round(meta.day)}.bin.gz`;
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 60000);
    document.getElementById('date').textContent = `exported ${link.download} (${(gz.size / 1048576).toFixed(0)} MB)`;
  }
  async function importSnapshots(files) {
    for (const file of files) {
      try {
        document.getElementById('date').textContent = `importing ${file.name}…`;
        const saved = await decodeState(new Uint8Array(await file.arrayBuffer()));
        if (!saved || !saved.N || !saved.pi) throw new Error('not a saved state');
        const { meta, data } = toSnapshot(saved);
        await saveSnapshot({ name: stateName(file.name), created: Date.now(), ...meta }, data);
        document.getElementById('date').textContent = `imported ${file.name}`;
      } catch (error) { document.getElementById('date').textContent = `import failed: ${error.message}`; }
    }
    await refreshSnapshots();
  }
  document.getElementById('snapshotFile').addEventListener('change', async (event) => { const files = [...event.target.files]; event.target.value = ''; await importSnapshots(files); });
  for (const button of document.querySelectorAll('[data-snapshot]')) {
    button.addEventListener('click', async () => {
      const action = button.dataset.snapshot;
      if (action === 'import') document.getElementById('snapshotFile').click();
      if (action === 'save') { running = false; clock.length = 0; render(); worker.postMessage({ type: 'pause' }); worker.postMessage({ type: 'snapshot' }); }
      if (action === 'latest') { const list = await listSnapshots(); if (list.length) await restoreSnapshot(list[0].id); }
    });
  }
  const closeModals = () => { for (const modal of document.querySelectorAll('.modal')) modal.classList.add('hidden'); subscribe(); };
  for (const tab of document.querySelectorAll('.tabs button[data-tab]')) {
    tab.addEventListener('click', () => {
      for (const button of tab.parentElement.children) button.classList.toggle('selected', button === tab);
      for (const section of document.querySelectorAll('.tab[data-tab]')) section.classList.toggle('hidden', section.dataset.tab !== tab.dataset.tab);
    });
  }
  document.getElementById('modelButton').addEventListener('click', () => { document.getElementById('modelModal').classList.remove('hidden'); renderModelDetails(); subscribe(); });
  /*
   * The GPU profile (js/gpu/profile.module.js) as text to read in the
   * dialog and copy, with what the page knows about the browser and the
   * display.
   */
  const profileButton = document.getElementById('profileButton'), profileCopy = document.getElementById('profileCopy'), profileOut = document.getElementById('profileOut');
  let profileText = '', rateBefore = null;
  profileButton.addEventListener('click', () => {
    rateBefore = running ? secondsPerSimulatedDay() : null;
    profileButton.disabled = true;
    profileCopy.disabled = true;
    profileText = '';
    profileOut.textContent = 'profiling…';
    profileOut.classList.remove('hidden');
    worker.postMessage({ type: 'profile' });
  });
  profileCopy.addEventListener('click', async () => {
    try { await navigator.clipboard.writeText(profileText); profileCopy.textContent = 'Copied'; } catch { profileCopy.textContent = 'Copy failed'; }
    setTimeout(() => { profileCopy.textContent = 'Copy'; }, 1500);
  });
  function showProfile({ result: r, error }) {
    profileButton.disabled = false;
    if (error) { profileOut.textContent = `The profile failed: ${error}`; return; }
    const ms = (x) => `${x.toFixed(2)} ms`;
    const lines = [
      `WebGCM GPU profile: N=${r.N}, ${r.steps} steps of ${r.dt} s, ${new Date().toISOString().slice(0, 16).replace('T', ' ')} UTC`,
      `Device: ${r.device}`,
      `Browser: ${navigator.userAgent}`,
      `Screen: ${innerWidth}×${innerHeight} CSS px at ${devicePixelRatio}×, a frame every ${pacing.interval.toFixed(1)} ms`,
      `Running before: ${rateBefore === null ? 'paused or still measuring' : `${rateBefore.toFixed(0)} seconds per simulated day`}, pause ${r.pause} ms, ${r.queueDepth} frames' steps in flight`,
      `Step, one at a time: ${ms(r.stepMedian)} median (${ms(r.stepMin)} to ${ms(r.stepMax)})`,
      r.gpuMs === null ? 'GPU timestamps: not offered by this browser' : `GPU time per step, from timestamps: ${ms(r.gpuMs)}`,
      `Empty round trip to the GPU: ${ms(r.roundTrip)}`,
      `One frame, computed and read back: ${ms(r.frame)}`,
      'These steps ran one at a time with the loop stopped; the loop keeps two in flight, so it runs faster than they suggest.',
    ];
    if (r.kernels) {
      lines.push('Kernels by GPU time, ms per step (passes per step):');
      for (const k of r.kernels.slice(0, 24)) lines.push(`${k.ms.toFixed(3).padStart(9)}  ${k.name} (${+k.passes.toFixed(2)}${k.unresolved ? `, ${+k.unresolved.toFixed(2)} too short for the timer` : ''})`);
    }
    profileText = lines.join('\n');
    profileOut.textContent = profileText;
    profileCopy.disabled = false;
  }
  for (const id of ['snapshotsButton', 'snapshotsIcon']) document.getElementById(id).addEventListener('click', () => { document.getElementById('snapshotModal').classList.remove('hidden'); refreshSnapshots({ pickTab: true }); });
  for (const button of document.querySelectorAll('[data-close]')) button.addEventListener('click', closeModals);
  for (const modal of document.querySelectorAll('.modal')) modal.addEventListener('click', (event) => { if (event.target === modal) closeModals(); });
  window.addEventListener('keydown', (event) => { if (event.key === 'Escape') closeModals(); });
  document.getElementById('viewDetails').innerHTML = VIEW_NOTES.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('');

  document.querySelector('[data-control="play"]').addEventListener('click', () => {
    running = !running;
    if (running) haltedAt = haltedReason = null;
    clock.length = 0;
    worker.postMessage({ type: running ? 'resume' : 'pause' });
    scheduleUrl();
    render();
  });
  document.getElementById('menu').addEventListener('click', () => update({ panel: settings.panel === 'open' ? 'closed' : 'open' }));
  const bottom = document.getElementById('bottom');
  new ResizeObserver(() => document.documentElement.style.setProperty('--legend-height', `${bottom.offsetHeight}px`)).observe(bottom);
  new ResizeObserver(() => { frameGlobe(); if (settings.view === 'section') sectionView.resize(); }).observe(panel);
  function arrange() {
    document.documentElement.classList.toggle('phone', PHONE.matches);
    (PHONE.matches ? document.getElementById('paletteOptions') : document.querySelector('.scaleRow')).append(document.getElementById('colorScale'), document.getElementById('palette'));
  }
  PHONE.addEventListener('change', () => { arrange(); render(); });
  arrange();
  render();
}
