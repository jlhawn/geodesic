/*
 * The model settings the published parts' live figures were made with,
 * where the model's own defaults differ, so the figures keep matching
 * the text that describes them.
 */
export const PUBLISHED_RADIATION = { cloudColumns: false, cloudSpread: 0, varianceCover: 'deficit', buoyancyLength: null, deckResolved: 'added', orbit: 'circular', shortwave: 'sequential', aerosol: 'flat', phaseExponent: 1, aerosolPhase: false };
export const PUBLISHED_MOIST = { stratocumulusInversion: null, cumulusEntrainmentHeight: null, cumulusAscent: 'buoyant', bergeronAutoconversion: false, pcapeMinimum: 0, iceFallMelt: 'ramp', phaseExponent: 1, aerosolPhase: false };
export const PUBLISHED_OCEAN = { rotationLimit: 'algebraic', langmuirIce: 'none', shelfMeltLayer: 0, mstarScheme: 'fixed', langmuirScheme: 'factor', mixedLayerRestratification: false, iceExchange: 'instant', convectivePe: 'raw', saltTiming: 'after', edgeThickness: 'min' };
export const PUBLISHED_ICE = { iceExchange: 'instant', iceAlbedoPhases: false };
export const PUBLISHED_SURFACE = { seaHumidity: 1 };
