import { VIRTUAL_FACTOR } from '../dynamics/sigmaCore.module.js';
import { saturationHumidity } from './moist.module.js';
import { SEA_DRAG, LAND_DRAG } from './surface.module.js';

/*
 * The surface layer: per cell the transfer coefficients C_D (momentum)
 * and C_H (heat and vapour) between the surface and the lowest layer,
 * at that layer's own height z above the ground, from the roughness
 * lengths of what the cell carries and the stability of its bulk
 * Richardson number.
 *
 * Roughness (z0m for momentum, z0h for heat and vapour, m):
 *  - land: forest, grass and bare soil at the IFS's values (IFS Cy47r3
 *    Part IV, Table 8.3, calibrated so that the 10 m wind's error against
 *    SYNOP vanishes per vegetation type: evergreen and deciduous trees
 *    2.0 / 2.0, short grass 0.1 / 0.001, desert 0.013 / 0.00013). Snow
 *    covers grass and bare soil over the share min(1, S / snowCover) of
 *    their area (the IFS's c_sn with its 0.1 m depth at 300 kg/m³) and
 *    leaves the trees standing; snow and the ice sheets take the IFS's
 *    ice caps' z0m 1.3e-3 m. With the land's vegetation off the land is
 *    grass.
 *  - open sea: COARE 3.5 (Edson et al. 2013), z0m = α u*²/g + 0.11 ν/u*
 *    with Charnock's α = 0.0017 U10N − 0.005 (U10N at most 19 m/s, α at
 *    least 0) and ν the air's viscosity at its temperature, iterated
 *    from the neutral u*; z0h = min(1.6e-4, 5.8e-5 Rr^−0.72), Rr = z0m u* / ν.
 *  - sea ice of concentration A: the IFS's (Cy47r3 eq. 3.30, after
 *    Andreas et al. 2010) z0m = max(1e-3, 0.93e-3 (1 − A) + 6.05e-3
 *    exp(−17 (A − 0.5)²)).
 *  - the scalar roughness over snow, ice sheets and sea ice: Andreas
 *    (1987, Table 2 of Andreas 2002), ln(z0h/z0m) = b0 + b1 ln R* +
 *    b2 (ln R*)², R* = u* z0m / ν with the tile's neutral u*.
 * A cell's tiles are blended as the IFS aggregates its tiles' roughness:
 * the area-weighted neutral coefficients at blendingHeight (10 m) give
 * the cell's z0m and, with it, z0h.
 *
 * Stability: Monin–Obukhov with the IFS's surface-layer functions
 * (Cy47r3 eqs. 3.16–3.26): Dyer–Hicks integrated by Paulson when
 * unstable, Holtslag and De Bruin (1988) with a = 1, b = 2/3, c = 5,
 * d = 0.35 when stable, ζ = z/L found from
 * Ri_b = g z (θv − θv_s) / (θ̄v U²) by `iterations` steps (fixed point
 * when unstable, Newton in ln ζ when stable). θv_s is the surface's
 * virtual potential temperature, with the saturation humidity at the skin
 * over sea and sea ice (over the open water times `seaHumidity`, by
 * default 0.98 for seawater's salinity as in COARE, Fairall et al. 2003,
 * so a cell iced at concentration A takes 1 − (1 − seaHumidity)(1 − A)
 * of it), and over land (landHumidity 'wetness') the
 * humidity the evaporation implies, q₁ + w max(0, q_s(T_s) − q₁) with w
 * the land's wetness (`wetness`, 1 under snow), so that Ri_b has the sign
 * and size of the surface's moist buoyancy flux; 'air' takes q₁. The
 * air's θv counts its vapour only: with its cloud water as loading, a
 * fog-filled lowest layer over a warmer surface reads as unstable, and
 * the fluxes that follow feed the fog.
 *
 * U is the lowest wind with a free-convection gustiness (convectiveGust
 * [β_sea, β_land, floor]): U² = |v|² + u_g², u_g = max(floor, β w*) where
 * the surface buoyancy flux B₀ = −Ri_b U³ C_H / z is positive, w*³ = B₀ z_i
 * with z_i the boundary layer's depth of the step before (at least z), and
 * u_g = floor otherwise, so that u_g is continuous where B₀ changes sign
 * (COARE's code takes β w* alone there), found with the coefficients by
 * gustIterations fixed-point passes from u_g = floor as COARE iterates
 * its gust with its fluxes: COARE 3.5 (Fairall et al. 1996, 2003; Edson
 * et al. 2013) with β 1.2 and its 0.2 m/s over the sea and sea ice, the
 * IFS (Cy47r3 eqs. 3.19–3.20, Beljaars 1994) with β 1 over land, where
 * z_i is the boundary layer's depth in place of the IFS's fixed 1000 m
 * and COARE's 0.2 m/s stands for the floor. `wind` keeps U per cell, the
 * speed every surface flux and the drag take. convectiveGust false keeps
 * max(|v|, gustiness).
 *
 * `reference` is the FAO-56 reference grass's neutral C_H at the same
 * height (Allen et al. 1998 eq. 4: crop height 0.12 m, d = 2/3 h,
 * z0m = 0.123 h, z0h = 0.1 z0m, κ 0.41), which the radiation's reference
 * evapotranspiration takes.
 *
 * `temperature2m` is the air's temperature 2 m above the ground, the IFS's
 * 2 m interpolation (Cy41r2 Part IV eq. 3.95): the dry static energy
 * cp T + g h runs from the surface's, cp T_s, to the lowest layer's along
 * the heat profile F(h) = ln((h + z0m)/z0h) − ψh((h + z0m)/L) + ψh(z0h/L),
 * L = z/ζ with the step's ζ, the exchange's own, which no cap limits. The
 * profile takes the WMO's open-terrain z0m 0.03 m and z0h 0.003 m where the
 * cell's blended z0m exceeds 0.03 m (eq. 3.91), and the cell's own below;
 * in stable air it is uniform above h = 5 L (section 3.2), so 2 m lies at
 * F(min(2, 5 L))/F(min(z, 5 L)) of the way. It is NaN under 'fixed', which
 * has no profile.
 *
 * exchange 'fixed' gives constant coefficients: the sea's dragCoefficient
 * (SEA_DRAG) and the land's (LAND_DRAG) for momentum, heat and vapour
 * alike. An option set that names either coefficient and no `exchange` is
 * fixed.
 */
export const KARMAN = 0.4;
export const FAO_KARMAN = 0.41;
export const ROUGHNESS = { forest: [2.0, 2.0], grass: [0.1, 1e-3], bare: [0.013, 1.3e-4], snow: 1.3e-3 };
export const ICE_SKIN_ROUGHNESS = 1e-3;
export const SEA_ICE_TILES = ['single', 'two'];
export const EXCHANGE_DEFAULTS = { roughness: ROUGHNESS, snowCover: 30, blendingHeight: 10, charnock: [0.0017, -0.005, 19], smoothFlow: 0.11, iterations: 5, referenceCrop: 0.12, convectiveGust: [1.2, 1, 0.2], gustIterations: 4, landHumidity: 'wetness', seaHumidity: 0.98, seaIceTiles: 'single' };
export const ANDREAS = [[0.135, 1.25, 0, 0], [2.5, 0.149, -0.55, 0], [Infinity, 0.317, -0.565, -0.183]];
const GRAVITY = 9.81;
const STABLE = { a: 1, b: 2 / 3, c: 5, d: 0.35 };

export function exchangeMode(surface = {}, land = {}) {
  const named = surface.dragCoefficient !== undefined || land.dragCoefficient !== undefined;
  const mode = surface.exchange ?? (named ? 'fixed' : 'roughness');
  if (mode !== 'roughness' && mode !== 'fixed') throw new Error(`exchange must be 'roughness' or 'fixed', not ${mode}`);
  if (mode === 'roughness' && named) throw new Error('a dragCoefficient belongs to exchange \'fixed\'');
  return mode;
}

export function exchangeOptions(surface = {}) {
  const o = { ...EXCHANGE_DEFAULTS, ...Object.fromEntries(Object.keys(EXCHANGE_DEFAULTS).filter((key) => surface[key] !== undefined).map((key) => [key, surface[key]])) };
  if (o.landHumidity !== 'wetness' && o.landHumidity !== 'air') throw new Error(`landHumidity must be 'wetness' or 'air', not ${o.landHumidity}`);
  if (!(o.seaHumidity > 0 && o.seaHumidity <= 1)) throw new Error(`seaHumidity must be in (0, 1], not ${o.seaHumidity}`);
  if (!SEA_ICE_TILES.includes(o.seaIceTiles)) throw new Error(`seaIceTiles must be ${SEA_ICE_TILES.join(' or ')}, not ${o.seaIceTiles}`);
  return { ...o, roughness: { ...ROUGHNESS, ...o.roughness } };
}

export const airViscosity = (celsius) => 1.326e-5 * (1 + 6.542e-3 * celsius + 8.301e-6 * celsius * celsius - 4.84e-9 * celsius * celsius * celsius);

export function psiMomentum(zeta) {
  if (zeta < 0) {
    const x = Math.pow(1 - 16 * zeta, 0.25);
    return Math.PI / 2 - 2 * Math.atan(x) + Math.log((1 + x) * (1 + x) * (1 + x * x) / 8);
  }
  const { a, b, c, d } = STABLE;
  return -b * (zeta - c / d) * Math.exp(-d * zeta) - a * zeta - b * c / d;
}

export function psiHeat(zeta) {
  if (zeta < 0) return 2 * Math.log((1 + Math.sqrt(1 - 16 * zeta)) / 2);
  const { a, b, c, d } = STABLE;
  return -b * (zeta - c / d) * Math.exp(-d * zeta) - Math.pow(1 + 2 * a * zeta / 3, 1.5) - b * c / d + 1;
}

const slopeMomentum = (zeta) => { const { a, b, c, d } = STABLE; return -b * Math.exp(-d * zeta) * (1 + c - d * zeta) - a; };
const slopeHeat = (zeta) => { const { a, b, c, d } = STABLE; return -b * Math.exp(-d * zeta) * (1 + c - d * zeta) - a * Math.sqrt(1 + 2 * a * zeta / 3); };

/*
 * The denominators of C_D = κ²/F_m² and C_H = κ²/(F_m F_h) at ζ = z/L.
 */
function profiles(zeta, z, z0m, z0h, out) {
  const top = zeta * (1 + z0m / z);
  out.m = Math.log((z + z0m) / z0m) - psiMomentum(top) + psiMomentum(zeta * z0m / z);
  out.h = Math.log((z + z0m) / z0h) - psiHeat(top) + psiHeat(zeta * z0h / z);
  return out;
}

const scratch = { m: 0, h: 0 };
export function transfer(ri, z, z0m, z0h, iterations = EXCHANGE_DEFAULTS.iterations, out = { drag: 0, heat: 0, zeta: 0 }) {
  let f = profiles(0, z, z0m, z0h, scratch);
  let zeta = ri * f.m * f.m / f.h;
  if (ri > 0) {
    const target = Math.log(ri);
    let s = Math.log(zeta);
    for (let n = 0; n < iterations; n++) {
      zeta = Math.exp(s);
      f = profiles(zeta, z, z0m, z0h, scratch);
      const top = zeta * (1 + z0m / z), lowM = zeta * z0m / z, lowH = zeta * z0h / z;
      const dm = -slopeMomentum(top) * top + slopeMomentum(lowM) * lowM, dh = -slopeHeat(top) * top + slopeHeat(lowH) * lowH;
      s -= (s - target - Math.log(f.m * f.m / f.h)) / (1 - 2 * dm / f.m + dh / f.h);
    }
    zeta = Math.exp(s);
  } else {
    for (let n = 0; n < iterations; n++) { f = profiles(zeta, z, z0m, z0h, scratch); zeta = ri * f.m * f.m / f.h; }
  }
  f = profiles(zeta, z, z0m, z0h, scratch);
  out.drag = KARMAN * KARMAN / (f.m * f.m);
  out.heat = KARMAN * KARMAN / (f.m * f.h);
  out.zeta = zeta;
  return out;
}

export function heatProfile(height, zeta, z, z0m, z0h) {
  return Math.log((height + z0m) / z0h) - psiHeat(zeta * (height + z0m) / z) + psiHeat(zeta * z0h / z);
}

export const SCREEN_LEVEL = { height: 2, rough: 0.03, momentum: 0.03, heat: 0.003, stable: 5 };

export function screenWeight(height, zeta, z, z0m, z0h) {
  const open = z0m > SCREEN_LEVEL.rough, m = open ? SCREEN_LEVEL.momentum : z0m, h = open ? SCREEN_LEVEL.heat : z0h;
  const top = zeta > 0 ? SCREEN_LEVEL.stable * z / zeta : Infinity;
  return heatProfile(Math.min(height, top), zeta, z, m, h) / heatProfile(Math.min(z, top), zeta, z, m, h);
}

export function profileTemperature(height, surfaceT, airT, z, zeta, z0m, z0h, g, cp) {
  return surfaceT + (airT + g * z / cp - surfaceT) * screenWeight(height, zeta, z, z0m, z0h) - g * height / cp;
}

export function andreasScalar(z0, ustar, viscosity) {
  const reynolds = ustar * z0 / viscosity, l = Math.log(Math.min(1000, reynolds));
  const [, b0, b1, b2] = ANDREAS.find(([limit]) => reynolds <= limit) ?? ANDREAS[2];
  return z0 * Math.exp(b0 + b1 * l + b2 * l * l);
}

export const seaIceRoughness = (concentration) => Math.max(1e-3, 0.93e-3 * (1 - concentration) + 6.05e-3 * Math.exp(-17 * (concentration - 0.5) ** 2));

export function charnockRoughness(wind, z, viscosity, { charnock: [slope, offset, ceiling], smoothFlow } = EXCHANGE_DEFAULTS, iterations = 4, out = { momentum: 0, heat: 0 }) {
  let z0 = 1e-4, ustar = 0;
  for (let n = 0; n < iterations; n++) {
    ustar = KARMAN * wind / Math.log((z + z0) / z0);
    const wind10 = ustar / KARMAN * Math.log((10 + z0) / z0);
    const alpha = Math.max(0, slope * Math.min(wind10, ceiling) + offset);
    z0 = alpha * ustar * ustar / GRAVITY + smoothFlow * viscosity / ustar;
  }
  ustar = KARMAN * wind / Math.log((z + z0) / z0);
  out.momentum = z0;
  out.heat = Math.min(1.6e-4, 5.8e-5 / Math.pow(z0 * ustar / viscosity, 0.72));
  return out;
}

/*
 * Accumulates tiles' neutral coefficients at the blending height and
 * backs out the blend's roughness lengths.
 */
export function createBlend(height) {
  let drag = 0, heat = 0;
  const blend = {
    momentum: 0, heat: 0,
    clear() { drag = 0; heat = 0; return blend; },
    add(share, z0m, z0h) {
      if (!(share > 0)) return blend;
      const lm = Math.log(height / z0m);
      drag += share * KARMAN * KARMAN / (lm * lm);
      heat += share * KARMAN * KARMAN / (lm * Math.log(height / z0h));
      return blend;
    },
    finish() {
      const lm = KARMAN / Math.sqrt(drag);
      blend.momentum = height * Math.exp(-lm);
      blend.heat = height * Math.exp(-KARMAN * KARMAN / (heat * lm));
      return blend;
    },
  };
  return blend;
}

export function referenceCoefficient(z, crop = EXCHANGE_DEFAULTS.referenceCrop) {
  const d = 2 / 3 * crop, z0m = 0.123 * crop, z0h = 0.1 * z0m;
  return FAO_KARMAN * FAO_KARMAN / (Math.log((z - d) / z0m) * Math.log((z - d) / z0h));
}

export function createSurfaceExchange(mesh, core, { geography = null, vegetated = true, mode = 'roughness', seaDrag = SEA_DRAG, landDrag = LAND_DRAG, gustiness = 3, buffers = null, ...options } = {}) {
  const C = mesh.nCells;
  const { K, cp, g, exnerLayer, exnerLower } = core.diagnostics;
  const thetaV = core.arrays.thetaV;
  const landMask = geography ? geography.land : null, iceSheet = geography ? geography.iceSheet : null;
  const shared = (name) => (buffers && buffers[name] ? buffers[name] : new SharedArrayBuffer(8 * C));
  const dragBuffer = shared('drag'), windBuffer = shared('wind');
  const wind = new Float64Array(windBuffer);
  const drag = new Float64Array(dragBuffer);
  const fixed = mode === 'fixed';
  const heatBuffer = fixed ? dragBuffer : shared('heat'), referenceBuffer = fixed ? dragBuffer : shared('reference');
  const heat = fixed ? drag : new Float64Array(heatBuffer), reference = fixed ? drag : new Float64Array(referenceBuffer);
  const temperature2mBuffer = shared('temperature2m'), temperature2m = new Float64Array(temperature2mBuffer);
  const o = exchangeOptions(options);
  const { roughness: { forest, grass, bare, snow: snowRoughness }, snowCover, iterations, convectiveGust, gustIterations } = o;
  const gusty = !fixed && !!convectiveGust, wetSurface = o.landHumidity === 'wetness', seaReduction = 1 - o.seaHumidity, twoTileIce = !fixed && o.seaIceTiles === 'two';
  const iceAeroBuffer = twoTileIce ? shared('iceAero') : null, leadAeroBuffer = twoTileIce ? shared('leadAero') : null;
  const iceAero = twoTileIce ? new Float64Array(iceAeroBuffer) : null, leadAero = twoTileIce ? new Float64Array(leadAeroBuffer) : null;
  if (!(buffers && buffers.drag)) {
    temperature2m.fill(NaN);
    for (let i = 0; i < C; i++) {
      drag[i] = landMask && landMask[i] ? landDrag : seaDrag;
      if (!fixed) { heat[i] = drag[i]; reference[i] = drag[i]; }
      wind[i] = gustiness;
    }
  }
  const blend = createBlend(o.blendingHeight), sea = { momentum: 0, heat: 0 }, coefficients = { drag: 0, heat: 0, zeta: 0 }, tileCoeff = { drag: 0, heat: 0, zeta: 0 }, last = { z: 0, ri: 0, momentum: 0, heat: 0 };
  const bottom = K - 1;

  function solveSeaTile(tileT, isIce, pi, airV, exS, z, lowest, concentration, viscosity, scale, floor, mixed, hasQ) {
    let sp = gusty ? Math.sqrt(lowest * lowest + floor * floor) : Math.max(lowest, gustiness);
    const surfQ = !hasQ ? 0 : saturationHumidity(tileT, pi) * (isIce ? 1 : 1 - seaReduction);
    const surfV = tileT / exS * (1 + VIRTUAL_FACTOR * surfQ);
    let ri = 0, z0m = 0, z0h = 0;
    for (let pass = 0, passes = gusty ? gustIterations + 1 : 1; pass < passes; pass++) {
      if (pass > 0) {
        const buoyancy = -ri * sp * sp * sp * tileCoeff.heat / z;
        const gust = buoyancy > 0 ? Math.max(floor, scale * Math.cbrt(buoyancy * mixed)) : floor;
        sp = Math.sqrt(lowest * lowest + gust * gust);
      }
      if (isIce) {
        z0m = seaIceRoughness(concentration);
        const ustar = KARMAN * sp / Math.log((z + ICE_SKIN_ROUGHNESS) / ICE_SKIN_ROUGHNESS);
        z0h = andreasScalar(ICE_SKIN_ROUGHNESS, ustar, viscosity);
      } else {
        charnockRoughness(sp, z, viscosity, o, 4, sea);
        z0m = sea.momentum; z0h = sea.heat;
      }
      ri = g * z * (airV - surfV) / (0.5 * (airV + surfV) * sp * sp);
      transfer(ri, z, z0m, z0h, iterations, tileCoeff);
    }
    return { drag: tileCoeff.drag, heat: tileCoeff.heat, zeta: tileCoeff.zeta, speed: sp, z0m, z0h, ri };
  }

  /*
   * Cell i from the state, its skin temperature `skin`, its lowest wind
   * `lowest`, its sea-ice concentration, on land its snow (kg/m²), cover,
   * trees and wetness, and the boundary layer's depth (m) of the step
   * before; returns the height, bulk Richardson number and roughness
   * lengths it used.
   */
  function cell(i, pi, theta, q, qc, skin, lowest, concentration = 0, snow = 0, cover = 0, trees = 0, wetness = 0, depth = 0, leadT = skin) {
    const b = bottom * C + i;
    const z = cp * thetaV[b] * (exnerLower[b] - exnerLayer[b]) / g;
    const onLand = landMask && landMask[i];
    const [seaGust, landGust, floor] = gusty ? convectiveGust : [0, 0, 0];
    const scale = onLand ? landGust : seaGust, mixed = Math.max(depth, z);
    const viscosity = airViscosity(theta[b] * exnerLayer[b] - 273.15);
    const exS = exnerLower[b];
    const airV = theta[b] * (1 + VIRTUAL_FACTOR * (q ? q[b] : 0));
    if (twoTileIce && !onLand && concentration > 0 && concentration < 1) {
      const iceTile = solveSeaTile(skin, true, pi[i], airV, exS, z, lowest, concentration, viscosity, scale, floor, mixed, !!q);
      const leadTile = solveSeaTile(leadT, false, pi[i], airV, exS, z, lowest, concentration, viscosity, scale, floor, mixed, !!q);
      const open = 1 - concentration;
      const speed = concentration * iceTile.speed + open * leadTile.speed;
      const airT = theta[b] * exnerLayer[b];
      wind[i] = speed;
      drag[i] = (concentration * iceTile.drag * iceTile.speed + open * leadTile.drag * leadTile.speed) / speed;
      heat[i] = (concentration * iceTile.heat * iceTile.speed + open * leadTile.heat * leadTile.speed) / speed;
      iceAero[i] = iceTile.heat * iceTile.speed;
      leadAero[i] = leadTile.heat * leadTile.speed;
      reference[i] = referenceCoefficient(z, o.referenceCrop);
      temperature2m[i] = concentration * profileTemperature(SCREEN_LEVEL.height, skin, airT, z, iceTile.zeta, iceTile.z0m, iceTile.z0h, g, cp) + open * profileTemperature(SCREEN_LEVEL.height, leadT, airT, z, leadTile.zeta, leadTile.z0m, leadTile.z0h, g, cp);
      last.z = z; last.ri = concentration * iceTile.ri + open * leadTile.ri; last.momentum = iceTile.z0m; last.heat = iceTile.z0h;
      return last;
    }
    let speed = gusty ? Math.sqrt(lowest * lowest + floor * floor) : Math.max(lowest, gustiness);
    const surfaceQ = !q ? 0 : !onLand ? saturationHumidity(skin, pi[i]) * (1 - seaReduction * (1 - concentration)) : wetSurface ? q[b] + wetness * Math.max(0, saturationHumidity(skin, pi[i]) - q[b]) : q[b];
    const surfaceV = skin / exS * (1 + VIRTUAL_FACTOR * surfaceQ);
    let ri = 0;
    for (let pass = 0, passes = gusty ? gustIterations + 1 : 1; pass < passes; pass++) {
      if (pass > 0) {
        const buoyancy = -ri * speed * speed * speed * coefficients.heat / z;
        const gust = buoyancy > 0 ? Math.max(floor, scale * Math.cbrt(buoyancy * mixed)) : floor;
        speed = Math.sqrt(lowest * lowest + gust * gust);
      }
      blend.clear();
      const snowTile = (share) => {
        const ustar = KARMAN * speed / Math.log((z + snowRoughness) / snowRoughness);
        blend.add(share, snowRoughness, andreasScalar(snowRoughness, ustar, viscosity));
      };
      if (onLand && iceSheet && iceSheet[i]) snowTile(1);
      else if (onLand) {
        const t = vegetated ? Math.min(1, trees) : 0, gr = vegetated ? Math.max(0, cover - t) : 1, bareShare = Math.max(0, 1 - t - gr);
        const covered = Math.min(1, snow / snowCover);
        blend.add(t, forest[0], forest[1]).add(gr * (1 - covered), grass[0], grass[1]).add(bareShare * (1 - covered), bare[0], bare[1]);
        snowTile((gr + bareShare) * covered);
      } else {
        charnockRoughness(speed, z, viscosity, o, 4, sea);
        blend.add(1 - concentration, sea.momentum, sea.heat);
        if (concentration > 0) {
          const z0 = seaIceRoughness(concentration), ustar = KARMAN * speed / Math.log((z + z0) / z0);
          blend.add(concentration, z0, andreasScalar(z0, ustar, viscosity));
        }
      }
      blend.finish();
      ri = g * z * (airV - surfaceV) / (0.5 * (airV + surfaceV) * speed * speed);
      transfer(ri, z, blend.momentum, blend.heat, iterations, coefficients);
    }
    wind[i] = speed;
    drag[i] = coefficients.drag;
    heat[i] = coefficients.heat;
    if (twoTileIce) { iceAero[i] = 0; leadAero[i] = 0; }
    reference[i] = referenceCoefficient(z, o.referenceCrop);
    temperature2m[i] = profileTemperature(SCREEN_LEVEL.height, skin, theta[b] * exnerLayer[b], z, coefficients.zeta, blend.momentum, blend.heat, g, cp);
    last.z = z; last.ri = ri; last.momentum = blend.momentum; last.heat = blend.heat;
    return last;
  }

  return { mode, fixed, gusty, seaIceTiles: o.seaIceTiles, drag, heat, reference, wind, temperature2m, iceAero, leadAero, cell, options: o, shared: { drag: dragBuffer, heat: heatBuffer, reference: referenceBuffer, wind: windBuffer, temperature2m: temperature2mBuffer, ...(twoTileIce ? { iceAero: iceAeroBuffer, leadAero: leadAeroBuffer } : {}) } };
}
