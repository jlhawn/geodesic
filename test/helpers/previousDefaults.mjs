import { sigmaInterfaces } from '../../js/dynamics/sigmaCore.module.js';

/*
 * The settings the pinned digests and figures were made with, where the
 * model's defaults differ.
 */
export const PREVIOUS_LEVELS = sigmaInterfaces('cam26');
export const PREVIOUS_SHORTWAVE = { shortwave: 'sequential' };
export const PREVIOUS_BERGERON = { bergeronAutoconversion: false };
export const PREVIOUS_PCAPE_MINIMUM = { pcapeMinimum: 0 };
export const PREVIOUS_AEROSOL = { aerosol: 'flat' };
export const PREVIOUS_RADIATION = { cloudColumns: false, cloudSpread: 0, varianceCover: 'deficit', buoyancyLength: null, deckResolved: 'added', deckReentry: false, cumulusCeiling: 2000, orbit: 'circular', phaseExponent: 1, aerosolPhase: false, ...PREVIOUS_SHORTWAVE, ...PREVIOUS_AEROSOL };
export const PREVIOUS_MOIST = { stratocumulusInversion: null, cumulusEntrainmentHeight: null, cumulusAscent: 'buoyant', iceFallMelt: 'ramp', phaseExponent: 1, aerosolPhase: false, bergeronScaling: 'temperature', ...PREVIOUS_BERGERON, ...PREVIOUS_PCAPE_MINIMUM };
export const PREVIOUS_LAND = { soil: 'slab' };
export const PREVIOUS_AIR_SEA = { relativeWind: false, coolSkin: false, virtualDensity: false };
export const PREVIOUS_SURFACE = { seaHumidity: 1, seaIceTiles: 'single', ...PREVIOUS_AIR_SEA };
export const PREVIOUS_BOUNDARY_LAYER = { diagnoseFirst: false, profileHeight: 'midpoint', stableProfile: 'flat', prandtlCoefficient: 7.2 };
export const PREVIOUS_OCEAN = { rotationLimit: 'algebraic', langmuirIce: 'none', shelfMeltLayer: 0, iceDrift: false, mstarScheme: 'fixed', langmuirScheme: 'factor', mixedLayerRestratification: false, iceExchange: 'instant', convectivePe: 'raw', saltTiming: 'after', edgeThickness: 'min', interiorShear: 'pp81', backgroundLatitude: 'uniform', isoneutralDiffusion: false };
export const PREVIOUS_ICE = { iceAlbedoPhases: false, leadClosure: 'squared', leadClosing: 0.3, leadPenetration: false, snowIceFlooding: 'snow' };
export const PREVIOUS_SEA_ICE = { ...PREVIOUS_ICE, iceExchange: 'instant' };

const lowestLayer = (levels) => levels[levels.length - 1] - levels[levels.length - 2];
export const ROWS = [['cam26', PREVIOUS_LEVELS], ['bl48', sigmaInterfaces('bl48')]];
export const lowestLayerRatio = (levels) => lowestLayer(PREVIOUS_LEVELS) / lowestLayer(levels);
