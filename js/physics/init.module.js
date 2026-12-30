import { cellVector } from '../dynamics/operators.module.js';
import { SOLAR_CONSTANT } from './radiation.module.js';
import { saturationHumidity } from './moist.module.js';
import { FREEZING_POINT } from './ice.module.js';

const REFERENCE_SURFACE_T = 305.086;
const AVERAGE_SURFACE_T = 288;
const EQUATOR_POLE_CONTRAST = 45;
const STRATOSPHERE_BLEND = [0.1, 0.3];

/*
 * Radiative–convective equilibrium θ(σ) of a single column over a surface
 * held at surfaceT: the model's own gray radiation and sensible heat
 * flux, with convective adjustment after every step, integrated until
 * the column stops changing. Computed on column 0 of the given model, with
 * the flat aerosol whatever its option: the column describes no place.
 */
export function equilibriumProfile(model, { surfaceT = REFERENCE_SURFACE_T, days = 1200, dt = 900, windSpeed = 3, p0 = 101325 } = {}) {
  const { core, radiation, surface } = model;
  const { K, C, dSigma, cp, g, sigmaMid, exnerLayer } = core.diagnostics;
  const pi = new Float64Array(C).fill(p0);
  const theta = new Float64Array(K * C);
  core.diagnoseColumn(0, pi, theta);
  for (let k = 0; k < K; k++) theta[k * C] = surfaceT * Math.pow(sigmaMid[k], 0.19) / exnerLayer[k * C];
  const steps = Math.round(days * 86400 / dt);
  const meanOpticalDepth = radiation.opticalDepth(Math.asin(Math.sqrt(1 / 3)));
  for (let n = 0; n < steps; n++) {
    core.diagnoseColumn(0, pi, theta);
    radiation.column(0, p0, theta, surfaceT, windSpeed, meanOpticalDepth, { beam: SOLAR_CONSTANT / 4, mu: 1 / 4, aerosol: 'flat' });
    for (let k = 0; k < K; k++) {
      const massPerArea = p0 * dSigma[k] / g;
      theta[k * C] += dt * radiation.layerFlux[k] / (cp * massPerArea) / exnerLayer[k * C];
    }
    surface.convectiveAdjustColumn(0, pi, theta);
  }
  return Float64Array.from({ length: K }, (_, k) => theta[k * C]);
}

export function surfaceTemperature(lat) {
  const s = Math.sin(lat);
  return AVERAGE_SURFACE_T + EQUATOR_POLE_CONTRAST * (1 / 3 - s * s);
}

/*
 * Geopotential height of a pressure level in column i, interpolated in
 * ln p between the layer midpoints that bracket it. Needs the column's
 * diagnostics to be current.
 */
function geopotentialHeightAt(core, i, pi, pressure) {
  const { K, C, sigmaMid, geopotential, g } = core.diagnostics;
  let upper = 0;
  while (upper < K - 2 && pi * sigmaMid[upper + 1] < pressure) upper++;
  const lower = upper + 1;
  const pUpper = pi * sigmaMid[upper], pLower = pi * sigmaMid[lower];
  const t = (Math.log(pressure) - Math.log(pUpper)) / (Math.log(pLower) - Math.log(pUpper));
  return (geopotential[upper * C + i] + t * (geopotential[lower * C + i] - geopotential[upper * C + i])) / g;
}

/*
 * Initial state: the equilibrium profile shifted by each column's
 * surface-temperature offset (tapered by σ), a
 * wavenumber-5 θ seed at ±45°, surface pressure set by bisection so the
 * 500 hPa surface is level, the profile read at each layer's pressure
 * rather than its σ above σ 0.1 (blended in over σ 0.3-0.1, so that the
 * stratosphere over high ground is not that of sea level lifted), and winds in geostrophic balance with the
 * model's own pressure gradient force, tapered to zero inside ±15°.
 * Over the sea the surface is a zonal climatological SST, 28 °C at the
 * equator falling to the freezing point near 70°, with 1.5 m of ice on
 * the Arctic Ocean poleward of 72°N and 0.7 m around Antarctica
 * poleward of 68°S over water at the freezing point, as in March,
 * covering its cells completely: the model's sea-ice concentration is
 * set to match. Given `seaIce` (js/physics/seaIceStart.module.js) the ice
 * is instead the observed March ice, its concentration, the thickness of
 * its covered part and the snow on it, at the freezing point. Either way
 * the sea's cells of the snow array (the land's, which holds the snow on
 * the sea ice, or the sea ice's own without land) take the start's snow,
 * and a lake's cells none.
 */
/*
 * Initial humidity: a relative humidity that falls from
 * surfaceHumidity at the ground as σ², times saturation at the layer's
 * temperature and pressure.
 */
export function initialHumidity(model, pi, theta, { surfaceHumidity = 0.7 } = {}) {
  const { core } = model;
  const { K, C, sigmaMid, exnerLayer } = core.diagnostics;
  core.diagnose(pi, theta);
  const q = new Float64Array(K * C);
  for (let k = 0; k < K; k++) {
    const humidity = surfaceHumidity * sigmaMid[k] * sigmaMid[k];
    for (let i = 0; i < C; i++) {
      const idx = k * C + i;
      q[idx] = humidity * saturationHumidity(theta[idx] * exnerLayer[idx], pi[i] * sigmaMid[k]);
    }
  }
  return q;
}

export function initializeState(model, {
  p0 = 101325, seedAmplitude = 2, seedWavenumber = 5, seedLatitude = 45, seedWidth = 15,
  geostrophic = true, referencePressure = 50000, taperLatitude = 15, profile = null, surfaceHumidity = 0.7, seaIce = null,
} = {}) {
  const { mesh, core } = model;
  const { K, C, E, sigmaMid, cp, R, exnerLayer, dExnerDpi, geopotential } = core.diagnostics;
  const reference = profile ?? equilibriumProfile(model, { p0 });
  const { nCells, latCell, lonCell, areaCell, cellsOnEdge, dcEdge, nEdge, xCell, fCell } = mesh;
  const deg = Math.PI / 180;
  const pi = new Float64Array(C).fill(p0);
  const theta = new Float64Array(K * C);
  const u = new Float64Array(K * E);
  const surfaceT = Float64Array.from(latCell, surfaceTemperature);
  const land = model.geography ? model.geography.land : null;
  const ice = new Float64Array(C), cover = seaIce ? new Float64Array(C) : null;
  const snow = model.land ? model.land.snow : model.seaIce ? model.seaIce.snow : null, lakeCell = model.lake ? model.lake.isLake : null;
  for (let i = 0; i < C; i++) {
    if (land && land[i]) continue;
    const lat = latCell[i] / deg, polar = Math.max(0, Math.min(1, (Math.abs(lat) - 50) / 20));
    const observed = seaIce ? seaIce.at(latCell[i], lonCell[i]) : null;
    ice[i] = observed ? observed.thickness : lat > 72 ? 1.5 : lat < -68 ? 0.7 : 0;
    if (observed) cover[i] = observed.concentration;
    if (snow) snow[i] = observed && !(lakeCell && lakeCell[i]) ? observed.snow : 0;
    surfaceT[i] = ice[i] > 0 ? FREEZING_POINT : Math.max(FREEZING_POINT + 0.3, 273.15 + 30 * Math.cos(latCell[i]) ** 2 - 2 - 4 * polar);
  }
  if (model.seaIce) model.seaIce.load(ice, cover, null, { surfaceT, snow });

  for (let i = 0; i < C; i++) {
    const offset = surfaceT[i] - REFERENCE_SURFACE_T;
    const lat = latCell[i] / deg;
    const north = (lat - seedLatitude) / seedWidth, south = (lat + seedLatitude) / seedWidth;
    const envelope = Math.exp(-north * north) + Math.exp(-south * south);
    const wave = Math.cos(seedWavenumber * lonCell[i]);
    for (let k = 0; k < K; k++) {
      theta[k * C + i] = reference[k] + offset * sigmaMid[k] + seedAmplitude * envelope * wave * sigmaMid[k];
    }
  }

  let warmest = 0;
  for (let i = 1; i < C; i++) if (surfaceT[i] > surfaceT[warmest]) warmest = i;
  core.diagnoseColumn(warmest, pi, theta);
  const targetHeight = geopotentialHeightAt(core, warmest, pi[warmest], referencePressure);
  for (let i = 0; i < C; i++) {
    let lo = 0.3 * p0, hi = 1.3 * p0;
    for (let iteration = 0; iteration < 48; iteration++) {
      pi[i] = 0.5 * (lo + hi);
      core.diagnoseColumn(i, pi, theta);
      if (geopotentialHeightAt(core, i, pi[i], referencePressure) > targetHeight) hi = pi[i]; else lo = pi[i];
    }
  }
  const phis = model.surfaceGeopotential ?? null;
  const bottom = (K - 1) * C;
  let area = 0, piSum = 0;
  for (let i = 0; i < C; i++) {
    core.diagnoseColumn(i, pi, theta);
    const seaLevel = phis ? pi[i] * Math.exp(phis[i] / (R * theta[bottom + i] * exnerLayer[bottom + i])) : pi[i];
    area += areaCell[i]; piSum += areaCell[i] * seaLevel;
  }
  const scale = p0 / (piSum / area);
  for (let i = 0; i < C; i++) pi[i] *= scale;
  const logP = Float64Array.from(sigmaMid, (s) => Math.log(s * p0));
  const referenceAt = (lnP) => {
    let k = 0;
    while (k < K - 2 && logP[k + 1] < lnP) k++;
    return reference[k] + (reference[k + 1] - reference[k]) * (lnP - logP[k]) / (logP[k + 1] - logP[k]);
  };
  for (let k = 0; k < K; k++) {
    const weight = Math.max(0, Math.min(1, (STRATOSPHERE_BLEND[1] - sigmaMid[k]) / (STRATOSPHERE_BLEND[1] - STRATOSPHERE_BLEND[0])));
    if (weight === 0) continue;
    for (let i = 0; i < C; i++) {
      const n = k * C + i;
      theta[n] += weight * (referenceAt(Math.log(sigmaMid[k] * pi[i])) - reference[k]);
    }
  }

  if (geostrophic) {
    core.diagnose(pi, theta);
    const force = new Float64Array(E);
    const vector = new Float64Array(3 * C);
    const wind = new Float64Array(3 * C);
    const sinTaper = Math.sin(taperLatitude * deg) ** 2;
    for (let k = 0; k < K; k++) {
      const off = k * C;
      for (let e = 0; e < E; e++) {
        const i = cellsOnEdge[2 * e], j = cellsOnEdge[2 * e + 1];
        const gradPhi = (geopotential[off + j] - geopotential[off + i]) / dcEdge[e];
        const pgfPi = cp * 0.5 * (theta[off + i] * dExnerDpi[off + i] + theta[off + j] * dExnerDpi[off + j]) * (pi[j] - pi[i]) / dcEdge[e];
        force[e] = gradPhi + pgfPi;
      }
      cellVector(mesh, force, vector);
      for (let i = 0; i < C; i++) {
        const s = Math.sin(latCell[i]);
        const taper = Math.min(1, s * s / sinTaper);
        const f = fCell[i];
        if (f === 0 || taper === 0) { wind[3 * i] = wind[3 * i + 1] = wind[3 * i + 2] = 0; continue; }
        const kx = xCell[3 * i], ky = xCell[3 * i + 1], kz = xCell[3 * i + 2];
        const gx = vector[3 * i], gy = vector[3 * i + 1], gz = vector[3 * i + 2];
        wind[3 * i] = taper * (ky * gz - kz * gy) / f;
        wind[3 * i + 1] = taper * (kz * gx - kx * gz) / f;
        wind[3 * i + 2] = taper * (kx * gy - ky * gx) / f;
      }
      for (let e = 0; e < E; e++) {
        const i = cellsOnEdge[2 * e], j = cellsOnEdge[2 * e + 1];
        u[k * E + e] = 0.5 * ((wind[3 * i] + wind[3 * j]) * nEdge[3 * e] + (wind[3 * i + 1] + wind[3 * j + 1]) * nEdge[3 * e + 1] + (wind[3 * i + 2] + wind[3 * j + 2]) * nEdge[3 * e + 2]);
      }
    }
  }

  return [pi, theta, u, surfaceT, initialHumidity(model, pi, theta, { surfaceHumidity }), new Float64Array(K * C), ice];
}
