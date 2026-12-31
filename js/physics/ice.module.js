export const FREEZING_POINT = 271.35;
export const MELTING_POINT = 273.15;
const DEVICE_MELTING_POINT = Math.fround(MELTING_POINT);
export const MINIMUM_CONCENTRATION = 0.01;
export const MINIMUM_VOLUME = 1e-4;
export const NEGLIGIBLE_CONCENTRATION = 1e-6;
export const NEGLIGIBLE_VOLUME = 1e-6;
export const COVER_GRAIN = 2 ** -24;

/*
 * Open water forms ice only from MINIMUM_CONCENTRATION of its cell and
 * MINIMUM_VOLUME of volume up. Ice that exists melts away, its latent heat
 * drawn from the water, below the same area or volume; with `keepSmallIce`
 * (a drift carries ice into open cells a few thousandths of a cell at a time)
 * only below NEGLIGIBLE_CONCENTRATION or NEGLIGIBLE_VOLUME, what single-
 * precision arithmetic cannot tell from zero: floats near one are 2^-23
 * apart, and a cover or a volume is a sum of several terms of order one.
 * CICE removes ice by the same rule, at `puny` = 1e-11 of the cell in double
 * precision (Hunke et al., the CICE Consortium's CICE documentation, index
 * of primary variables; Icepack's icepack_itd.F90 zap_small_areas and
 * icepack_parameters.F90, itd_area_min = 1e-11), and sends the enthalpy,
 * fresh water and salt of what it removes to the ocean as meltAway does.
 */
export const seaIceRemoval = (keepSmallIce) => (keepSmallIce ? { concentration: NEGLIGIBLE_CONCENTRATION, volume: NEGLIGIBLE_VOLUME } : { concentration: MINIMUM_CONCENTRATION, volume: MINIMUM_VOLUME });

/*
 * How the ice and the water under it trade heat, `iceExchange`. 'instant'
 * gives the ice all the heat the ocean's top layer holds above freezing,
 * through `oceanFlux`, and the ocean holds that layer at the freezing point
 * under ice; the heat the leads gain melts ice. 'turbulent' lets the water
 * under the ice keep the heat it holds above freezing, `waterHeat` in J/m² of
 * cell, and the ice take it at the rates real ice does. The turbulent
 * boundary layer under the ice carries heat to its base at
 *   F_bot = ρ_w c_p c_h u* (T_w − T_f)
 * per unit ice area (McPhee 1992; Maykut and McPhee 1995; the form of CICE and
 * Icepack, Hunke et al., the Icepack documentation, "Basal heat flux"), with
 * c_h = 0.006 and u* = max(u*_min, √C_w |u_ice − u_ocean|), the friction
 * velocity of the ice–ocean stress. The ocean hands the ice ρ_w c_p c_h u*
 * as `conductance` (W m⁻² K⁻¹) each time it steps, and u*_min is 5·10⁻⁴ m/s,
 * the value of CICE's namelist and the one Icepack's documentation
 * recommends (Icepack's source default is 5·10⁻³ and the documentation
 * allows 0). A floor of 2·10⁻² m/s stands in for stirring the model does not
 * resolve (tides, internal waves, eddies): √C_w |u_ice − u_ocean| passes it
 * only above about 0.27 m/s, so the drift then barely sets the conductance,
 * about 490 W m⁻² K⁻¹. Floes also melt at their sides, at the rate
 *   w_lat = m1 (T_w − T_f)^m2,  m1 = 1.6·10⁻⁶ m s⁻¹ K^−m2,  m2 = 1.36
 * (Maykut and Perovich 1987), which takes the fraction w_lat π/(α D) of their
 * area per second for floes of diameter D = 300 m and shape α = 0.66
 * (Steele 1992; Rothrock 1984), and the same fraction of their volume, so
 * that the thickness stays. T_w − T_f is waterHeat over the top layer's heat
 * capacity. Bottom and lateral melt are scaled together where they would take
 * more than waterHeat in the step, as CICE scales them against the heat the
 * ocean can give. The constants are ICE_EXCHANGE; `iceExchange` is the mode
 * name or an object of them with a `mode`. Its `leadTemperature` is the
 * temperature the air sees in the leads: 'freezing', T_f, or, under
 * 'turbulent' only, 'water', T_w. With its `traceMelt`, under 'turbulent'
 * only, ice below MINIMUM_CONCENTRATION melts whole from waterHeat, as far
 * as waterHeat goes, as 'instant' melts it from the ocean's heat.
 */
export const ICE_EXCHANGES = ['instant', 'turbulent'];
export const DEFAULT_ICE_EXCHANGE = { mode: 'turbulent', frictionMinimum: 2e-2, leadTemperature: 'water' };
export const DEFAULT_ICE_ALBEDO_PHASES = true;
export const ICE_EXCHANGE = { heatTransfer: 0.006, frictionMinimum: 5e-4, lateralMelt: 1.6e-6, lateralExponent: 1.36, floeDiameter: 300, floeShape: 0.66, leadTemperature: 'freezing', traceMelt: false };
export const LEAD_TEMPERATURES = ['freezing', 'water'];
export function iceExchangeOptions(option = DEFAULT_ICE_EXCHANGE) {
  const given = typeof option === 'string' ? { mode: option } : option;
  if (given === null || typeof given !== 'object') throw new Error(`iceExchange is ${ICE_EXCHANGES.join(' or ')} or an object of ${Object.keys(ICE_EXCHANGE).join(', ')} with a mode, not ${option}`);
  const { mode, turbulent, lateralRate, ...rest } = given;
  if (mode === undefined) throw new Error(`iceExchange given as an object names its mode, ${ICE_EXCHANGES.join(' or ')}: ${JSON.stringify(given)}`);
  if (!ICE_EXCHANGES.includes(mode)) throw new Error(`iceExchange is one of ${ICE_EXCHANGES.join(', ')}, not ${mode}`);
  for (const key of Object.keys(rest)) if (!(key in ICE_EXCHANGE)) throw new Error(`iceExchange has no option ${key}; its options are ${Object.keys(ICE_EXCHANGE).join(', ')}`);
  const set = { ...ICE_EXCHANGE, ...rest };
  for (const key of ['heatTransfer', 'lateralExponent', 'floeDiameter', 'floeShape']) if (!(set[key] > 0)) throw new Error(`iceExchange.${key} is positive, not ${set[key]}`);
  for (const key of ['frictionMinimum', 'lateralMelt']) if (!(set[key] >= 0)) throw new Error(`iceExchange.${key} is not negative, not ${set[key]}`);
  if (!LEAD_TEMPERATURES.includes(set.leadTemperature)) throw new Error(`iceExchange.leadTemperature is one of ${LEAD_TEMPERATURES.join(', ')}, not ${set.leadTemperature}`);
  if (set.leadTemperature === 'water' && mode !== 'turbulent') throw new Error(`iceExchange.leadTemperature water needs the turbulent mode, under which the water holds heat above freezing, not ${mode}`);
  if (typeof set.traceMelt !== 'boolean') throw new Error(`iceExchange.traceMelt is true or false, not ${set.traceMelt}`);
  if (set.traceMelt && mode !== 'turbulent') throw new Error(`iceExchange.traceMelt needs the turbulent mode, under which ice below MINIMUM_CONCENTRATION can outlast the heat under it, not ${mode}`);
  const resolved = { mode, turbulent: mode === 'turbulent', ...set, lateralRate: set.lateralMelt * Math.PI / (set.floeShape * set.floeDiameter) };
  if (turbulent !== undefined && turbulent !== resolved.turbulent) throw new Error(`iceExchange.turbulent follows its mode ${mode}, not ${turbulent}`);
  if (lateralRate !== undefined && lateralRate !== resolved.lateralRate) throw new Error(`iceExchange.lateralRate follows lateralMelt, floeShape and floeDiameter (${resolved.lateralRate}), not ${lateralRate}`);
  return resolved;
}

// A header that records no exchange, in its ocean group or, where that records none, its ice group, as a run without an ocean does, is an instant save, and one that records no iceAlbedoPhases ran without the phases, whatever the defaults are; scripts/savedLand.mjs resumedIceExchange refuses one that holds ocean.iceWater.
export const savedIceExchange = (saved) => saved?.given?.ocean?.iceExchange ?? saved?.options?.ocean?.iceExchange ?? saved?.given?.ice?.iceExchange ?? saved?.options?.ice?.iceExchange ?? 'instant';
export const savedIceAlbedoPhases = (saved) => saved?.given?.ice?.iceAlbedoPhases ?? saved?.options?.ice?.iceAlbedoPhases ?? false;
export const frictionMinimumNote = (exchange) => {
  if (exchange === undefined || iceExchangeOptions(exchange).mode !== 'turbulent' || (typeof exchange === 'object' && exchange.frictionMinimum !== undefined)) return null;
  const standard = iceExchangeOptions(DEFAULT_ICE_EXCHANGE).frictionMinimum;
  return ICE_EXCHANGE.frictionMinimum === standard ? null : `iceExchange turbulent takes frictionMinimum ${ICE_EXCHANGE.frictionMinimum.toExponential()}; the default is ${standard.toExponential()}`;
};

/*
 * The slab ocean and its sea ice, a zero-layer thermodynamic model: the
 * E1, E3 and E4 simplifications of Fichefet and Morales Maqueda (1997, JGR
 * 102, 12609; their Table 2: no heat stored in the ice, no sunlight into
 * it, one thickness) to Semtner's (1976) three-layer model, by default with
 * no brine reservoir; iceLight lifts E3, brineReservoir the latent half of
 * E1. Open water is a mixed layer of heat capacity slabHeatCapacity; when
 * it cools to the freezing point the deficit freezes into ice of that
 * latent heat. Ice has a skin of small heat capacity whose temperature
 * answers the surface flux and the conduction through the ice from its
 * base at the freezing point; the conducted heat freezes water onto the
 * base, and a skin that would
 * pass the melting point melts the ice from the top instead. Ice that
 * melts away returns its leftover energy to the mixed layer. The surface
 * energy — mixed-layer heat over the freezing point, skin heat, minus
 * the ice's latent heat — changes by exactly the surface flux plus
 * `oceanFlux`, the heat above freezing that the ocean's mixed layer
 * hands to the base of the ice. surfaceT is the skin temperature of
 * the ice, or of the water where there is none. Open water reflects
 * the direct beam with the zenith-angle albedo of Briegleb et al.
 * (1986), 0.02 under a high sun and 0.3 near the horizon, and diffuse
 * light (`albedo` without a zenith cosine) with diffuseWaterAlbedo,
 * unless oceanAlbedo fixes both. With `heatCapacity` given, that per-cell
 * array (a dynamic ocean's upper layer) replaces slabHeatCapacity in the
 * cell update; with `transmission` and `penetrated` too, open water keeps
 * the share transmission[i] of the absorbed sunlight `solar` out of its
 * temperature and adds it to penetrated[i] (J/m²) for the ocean to take
 * below its mixed layer; with `leadPenetration`, so do the leads of an
 * iced cell with the sunlight they absorb, (1 − A)(solar + A contrast).
 *
 * Ice covers the fraction `concentration` of its cell (A), with the
 * thickness `ice` over that part, so the volume per cell area is A·h;
 * the open part, the leads, is water. The
 * atmosphere sees the area-weighted albedo and, for its fluxes, the
 * area-weighted surface temperature. The cell's net flux is split
 * between the parts by the sunlight the leads absorb beyond the ice
 * (`contrast` in update) and by the heat the leads lose beyond the
 * ice, leadExchange per kelvin of the ice skin's difference from the
 * leads' temperature, so that the ice's flux per unit ice area
 * and the water's per unit water area average back to it. The ice part
 * evolves as above; the heat the leads gain or lose, with the ocean's
 * flux under them, melts ice or freezes new ice. Melting takes area as
 * Hibler (1979) does, half the relative loss of volume from the area,
 * times areaLossFactor. The half assumes thickness spread evenly from 0
 * to 2h: melting δ off the pack removes the ice thinner than δ, a share
 * δ/(2h) of the ice's area, whether the heat comes through the ice's
 * top, its base or the leads. A summer pack, whose leads do not refreeze,
 * holds less thin ice than that, which areaLossFactor below 1 represents;
 * ice frozen in the leads closes them as (1 − A) of new ice leadClosing
 * thick, so the open area closes as its square, or with leadClosure
 * 'hibler' as all of it, Hibler's (1979) h₀ law with h₀ = leadClosing
 * (Hibler and FMM97's Table 1 take 0.5 m). Open
 * water that cools below freezing forms ice leadClosing thick over the
 * area its volume covers. Ice below the floors of seaIceRemoval melts
 * away, and open water forms ice only from MINIMUM_CONCENTRATION and
 * MINIMUM_VOLUME up, so water cools a little below freezing before its
 * first ice forms. When the area shrinks the lost
 * area's snow melts, its latent heat drawn from the water at freezing,
 * which freezes the same mass onto the ice, and its skin heat goes to
 * the ice volume; new area joins at the freezing point without snow.
 * A cell whose ice carries no concentration is fully covered.
 *
 * Snow lies on the ice: deposit() adds precipitation that falls on an
 * iced cell from air below the melting point, in water equivalent per
 * unit ice area, to `snow` — the ocean cells of the array the land
 * surface keeps its own snow in, when its buffer is shared. Snow
 * brightens the surface toward iceSnowAlbedo over iceFullSnow kg/m²,
 * conducts in series with the ice (snowConductivity over its depth at
 * snowDensity), melts before the ice does, and goes into the water when
 * the ice is gone, its latent heat drawn from the mixed layer. Snow
 * that falls on open water melts at once, cooling the water by that
 * latent heat; what falls on the leads of an iced cell freezes the same
 * mass of water onto the ice. The ocean's freshwater counts
 * precipitation when it falls, snow or not. Snow heavier than the ice's
 * freeboard (waterDensity − iceDensity per metre of ice) floods and
 * freezes into snow-ice: the surplus mass leaves `snow` and joins the
 * ice at iceDensity, which conserves both mass and energy.
 *
 * The bare ice's albedo depends on its skin temperature as CCSM3's sea
 * ice does (Briegleb et al. 2004): iceAlbedo while cold, falling linearly
 * over the last iceMeltingRange kelvin below the melting point to
 * meltingIceAlbedo, which stands for melting ice with its ponds; ice
 * thinner than fullAlbedoThickness blends toward the water's albedo. With
 * snowAgeing the snow on the ice has its own albedo in `snowAlbedo` (the
 * ocean cells of the land's array when its buffer is shared), aged by
 * agedSnowAlbedo toward iceSnowFloor and refreshed by snowfall
 * (refreshedSnowAlbedo); without it the snow's albedo is iceSnowAlbedo.
 *
 * With iceAlbedoPhases the ice follows the phases Perovich et al. (2002,
 * JGR 107(C10) 8044; the sequence of Perovich et al. 2011, Ann. Glaciol.
 * 52(57) 192) observed on SHEBA's multiyear ice: dry snow keeps its
 * albedo until it melts, ageing in the cold toward iceDrySnowFloor, and
 * ages wet toward iceMeltingSnowFloor only in a step in which its surface
 * melts (phasedSnowAlbedo); neither ageing brightens snow. Melting bare ice
 * is white ice with melt ponds over pondFraction of it (pondedIceAlbedo),
 * in place of meltingIceAlbedo: white ice 0.64 (MOSAiC, Light et al. 2022),
 * ponds 0.2 (0.1-0.3 observed), the fraction 0.25 the MODIS peak in July
 * (Ding et al. 2019; Rösel et al. 2012); dry snow 0.84 and melting snow
 * 0.77 as the HIRHAM scheme of Køltzow (2007) has them.
 *
 * With `iceLight` the share i0 = 0.18 (1 - c) + 0.35 c (FMM97, with c the
 * diffuse share of the sunlight reaching the surface, `diffuse` in update)
 * of the sunlight the ice absorbs passes its surface, none under snow and
 * blended over iceFullSnow as the albedo is, and leaves the skin's balance.
 * Of it, exp(-1.5 (h - 0.1)) reaches the water: the share transmission[i]
 * goes to penetrated[i] and the rest melts the base. What the ice holds
 * back returns to the surface, or with `brineReservoir`, once the skin is
 * at the melting point and while any is held, fills `brine` (J/m² of ice),
 * Semtner's reservoir, which holds at most half the latent heat of the ice
 * at the end of a step, the rest melting ice. It stands in for FMM97's
 * eq. 9: while it lasts and the skin is below the melting point, an upper
 * half-layer of the ice (its midpoint at h/4) is held at the melting
 * point, the skin taking (T_m - T) / (h / 4k + snow's resistance) and the base
 * (T_f - T_m) / (3h / 4k), and the reservoir pays the difference. With no
 * heat in the ice to hold, this only approximates eq. 9.
 *
 * With iceExchange 'turbulent' (ICE_EXCHANGE above) the ocean does not hand
 * the ice the heat of its top layer above freezing. The layer keeps it as
 * `waterHeat`, which the ocean writes after its step, the ice changes in its
 * steps and the ocean reads back before the next, and the ice draws on it at
 * the bottom and lateral rates of conductance[i] and w_lat. The leads' net
 * heat gain goes into waterHeat and melts no ice; a net loss first takes
 * the heat above freezing and freezes new ice for what remains, as the
 * open water of CICE does.
 * Lateral melt takes the fraction r of the area and, with it, of the volume
 * and snow, the lost area's snow and skin heat going where area loss sends
 * them, so that the thickness stays; the heat of what melts, the volume's
 * latent heat, comes from waterHeat. Ice that forms in open water leaves the
 * water at freezing and ice that melts away leaves it with waterHeat. Water
 * the ocean finds supercooled under ice freezes onto the base through
 * `oceanFlux`, as with the instant exchange, which then holds no heat for the
 * ice to melt. The ice's surface energy plus waterHeat changes by exactly the
 * surface flux plus `oceanFlux`. Over a cell with no ocean column under it
 * (`oceanCells` 0: a lake, or any cell of a model without an ocean) nothing is held and the ice takes the instant exchange.
 */
export const ICE_LIGHT = { clear: 0.18, cloudy: 0.35, extinction: 1.5, surfaceLayer: 0.1, reservoirShare: 0.5 };

export const LEAD_CLOSURES = ['squared', 'hibler'];
export const SNOW_ICE_FLOODINGS = ['snow', 'pores'];
export const MELT_PONDS = {
  aspect: 0.8, maxFraction: 0.5, runoffMin: 0.15, runoffMax: 0.85,
  drainDays: 10, refreezeDays: 7, opticalDepth: 0.1, lidFull: 0.05,
  snowMask: 5, deepAlbedo: 0.2, whiteAlbedo: 0.64,
};
export const MELT_PONDS_V2 = {
  ...MELT_PONDS, maxFraction: 0.30, runoffMin: 0.40, runoffMax: 0.90,
  drainDays: 5, deepAlbedo: 0.25, opticalDepth: 0.15,
};
export const ICE_ITD_BOUNDS = [0, 0.6445072, 1.3914335, 2.4701794, 4.5672879, Infinity];
const STEFAN = 5.670374419e-8;

function catBracket(h, bounds = ICE_ITD_BOUNDS) {
  const nMax = bounds.length - 2;
  for (let n = 0; n < nMax; n++) if (h < bounds[n + 1]) return n;
  return nMax;
}

function cat0MeltOutFraction(hOld, delta, H1) {
  if (!(delta > 0 && hOld > 0)) return 0;
  const hm = Math.min(hOld, H1);
  if (hm <= H1 / 3) {
    const L = 3 * hm, x = Math.min(delta, L) / L;
    return 2 * x - x * x;
  }
  if (hm >= 2 * H1 / 3) {
    const xL = 3 * hm - 2 * H1;
    if (delta <= xL) return 0;
    const L = H1 - xL, x = L > 0 ? Math.min(delta - xL, L) / L : 1;
    return x * x;
  }
  const x = Math.min(delta, H1) / H1, r = hm / H1;
  return x * (4 - 6 * r + (6 * r - 3) * x);
}

function linearPdfTransfer(aD, vD, sD, eD, xL, xR, u1, u2) {
  const W = xR - xL;
  if (!(aD > 0 && W > 0)) return [0, 0, 0, 0];
  const etaM = vD / aD - xL;
  if (!(etaM > 0 && etaM < W)) return [0, 0, 0, 0];
  let etaL = 0, etaR = W, g0 = 0, g1 = 0;
  if (etaM <= W / 3) {
    etaR = 3 * etaM;
    g0 = 2 / etaR;
    g1 = -2 / (etaR * etaR);
  } else if (etaM >= 2 * W / 3) {
    etaL = 3 * etaM - 2 * W;
    const L = W - etaL;
    g0 = -2 * etaL / (L * L);
    g1 = 2 / (L * L);
  } else {
    g0 = (4 * W - 6 * etaM) / (W * W);
    g1 = (12 * etaM - 6 * W) / (W * W * W);
  }
  const p1 = Math.max(u1, etaL), p2 = Math.min(u2, etaR);
  if (!(p2 > p1)) return [0, 0, 0, 0];
  const dp = p2 - p1, dp2 = p2 * p2 - p1 * p1, dp3 = p2 * p2 * p2 - p1 * p1 * p1;
  const da = Math.min(aD, Math.max(0, aD * (g0 * dp + 0.5 * g1 * dp2)));
  const dv = Math.min(vD, Math.max(0, xL * da + aD * (0.5 * g0 * dp2 + (1 / 3) * g1 * dp3)));
  const f = da / aD;
  return [da, dv, f * sD, f * eD];
}

export function itdRemap(a, v, s, e, hOld = null, bounds = ICE_ITD_BOUNDS) {
  const N = bounds.length - 1;
  if (hOld) {
    const dh = new Float64Array(N), Hnew = new Float64Array(N + 1);
    for (let n = 0; n < N; n++) dh[n] = a[n] > 0 && hOld[n] > 0 ? v[n] / a[n] - hOld[n] : 0;
    Hnew[0] = 0;
    Hnew[N] = Infinity;
    let mono = true;
    for (let k = 1; k < N; k++) {
      const leftOn = a[k - 1] > 0 && hOld[k - 1] > 0, rightOn = a[k] > 0 && hOld[k] > 0;
      let dH = 0;
      if (leftOn && rightOn) {
        const span = hOld[k] - hOld[k - 1];
        const raw = span > 1e-12 ? dh[k - 1] + (bounds[k] - hOld[k - 1]) / span * (dh[k] - dh[k - 1]) : 0.5 * (dh[k - 1] + dh[k]);
        dH = Math.min(Math.max(dh[k - 1], dh[k]), Math.max(Math.min(dh[k - 1], dh[k]), raw));
      } else if (leftOn) dH = dh[k - 1];
      else if (rightOn) dH = dh[k];
      Hnew[k] = bounds[k] + dH;
      if (!(Hnew[k] > Hnew[k - 1] && Hnew[k] > bounds[k - 1] && Hnew[k] < bounds[k + 1])) mono = false;
    }
    if (mono) {
      const da = new Float64Array(N), dv = new Float64Array(N), ds = new Float64Array(N), de = new Float64Array(N);
      for (let k = 1; k < N; k++) {
        if (Hnew[k] > bounds[k]) {
          const d = k - 1, r = k, xL = Hnew[k - 1], xR = Hnew[k];
          const [ta, tv, ts, te] = linearPdfTransfer(a[d], v[d], s[d], e[d], xL, xR, Math.max(0, bounds[k] - xL), xR - xL);
          da[d] -= ta; dv[d] -= tv; ds[d] -= ts; de[d] -= te;
          da[r] += ta; dv[r] += tv; ds[r] += ts; de[r] += te;
        } else if (Hnew[k] < bounds[k]) {
          const d = k, r = k - 1, xL = Hnew[k], hD = a[d] > 0 ? v[d] / a[d] : 0;
          const xR = d === N - 1 ? 3 * hD - 2 * xL : Hnew[k + 1];
          const [ta, tv, ts, te] = linearPdfTransfer(a[d], v[d], s[d], e[d], xL, xR, 0, Math.min(xR - xL, bounds[k] - xL));
          da[d] -= ta; dv[d] -= tv; ds[d] -= ts; de[d] -= te;
          da[r] += ta; dv[r] += tv; ds[r] += ts; de[r] += te;
        }
      }
      for (let n = 0; n < N; n++) {
        a[n] = Math.max(0, a[n] + da[n]);
        v[n] = Math.max(0, v[n] + dv[n]);
        s[n] = Math.max(0, s[n] + ds[n]);
        e[n] += de[n];
      }
    }
  }
  const na = new Float64Array(N), nv = new Float64Array(N), ns = new Float64Array(N), ne = new Float64Array(N);
  for (let n = 0; n < N; n++) {
    if (a[n] > 0) {
      const m = catBracket(v[n] / a[n], bounds);
      na[m] += a[n]; nv[m] += v[n]; ns[m] += s[n]; ne[m] += e[n];
    } else if (v[n] !== 0 || s[n] !== 0 || e[n] !== 0) {
      na[n] += a[n]; nv[n] += v[n]; ns[n] += s[n]; ne[n] += e[n];
    }
  }
  for (let n = 0; n < N; n++) { a[n] = na[n]; v[n] = nv[n]; s[n] = ns[n]; e[n] = ne[n]; }
}

export function openWaterAlbedo(mu) {
  return 0.026 / (Math.pow(mu, 1.7) + 0.065) + 0.15 * (mu - 0.1) * (mu - 0.5) * (mu - 1);
}

/*
 * The snow-albedo ageing of Douville et al. (1995) as the ECMWF land
 * scheme carries it (Dutra et al. 2010, appendix eq. A7 and eq. 9): snow
 * whose surface lies within wetSnowRange kelvin of the melting point
 * relaxes toward `floor` at meltingSnowAgeing per day; colder snow loses
 * coldSnowAgeing per day, down to `floor`, scaled with ageingActivation
 * by exp(ageingActivation (1/T_melt − 1/T)), the temperature dependence of
 * grain growth in BATS (Dickinson et al. 1993), so that cold dry snow
 * keeps its brightness. A snowfall of `fall` kg/m² moves the albedo
 * min(1, fall / refreshSnowfall) of the way to freshSnowAlbedo.
 */
export const SNOW_AGEING = { freshSnowAlbedo: 0.85, coldSnowAgeing: 0.008, meltingSnowAgeing: 0.24, refreshSnowfall: 10, wetSnowRange: 2, ageingActivation: 5000 };
export function agedSnowAlbedo(albedo, temperature, dt, floor, { coldSnowAgeing, meltingSnowAgeing, wetSnowRange, ageingActivation } = SNOW_AGEING) {
  const days = dt / 86400;
  if (temperature >= MELTING_POINT - wetSnowRange) return floor + (albedo - floor) * Math.exp(-meltingSnowAgeing * days);
  const pace = ageingActivation > 0 ? Math.min(1, Math.exp(ageingActivation * (temperature - MELTING_POINT) / (MELTING_POINT * temperature))) : 1;
  return Math.max(floor, albedo - coldSnowAgeing * pace * days);
}
export function refreshedSnowAlbedo(albedo, fall, { freshSnowAlbedo, refreshSnowfall } = SNOW_AGEING) {
  return albedo + Math.min(1, fall / refreshSnowfall) * (freshSnowAlbedo - albedo);
}

export const ALBEDO_PHASES = { iceDrySnowFloor: 0.84, iceMeltingSnowFloor: 0.77, whiteIceAlbedo: 0.64, pondAlbedo: 0.2, pondFraction: 0.25 };
export function phasedSnowAlbedo(albedo, temperature, melting, dt, dryFloor, wetFloor, { coldSnowAgeing, meltingSnowAgeing, ageingActivation } = SNOW_AGEING) {
  const days = dt / 86400;
  if (melting) return Math.min(albedo, wetFloor + (albedo - wetFloor) * Math.exp(-meltingSnowAgeing * days));
  const pace = ageingActivation > 0 ? Math.min(1, Math.exp(ageingActivation * (temperature - MELTING_POINT) / (MELTING_POINT * temperature))) : 1;
  return Math.min(albedo, Math.max(dryFloor, albedo - coldSnowAgeing * pace * days));
}
export const pondedIceAlbedo = ({ whiteIceAlbedo, pondAlbedo, pondFraction } = ALBEDO_PHASES) => (1 - pondFraction) * whiteIceAlbedo + pondFraction * pondAlbedo;

export function createSeaIce(mesh, options = {}) {
  const {
  slabHeatCapacity = 2.1e7, skinHeatCapacity = 2e5, conductivity = 2.0, minimumThickness = 0.1,
  iceDensity = 917, latentHeatFusion = 3.34e5, oceanAlbedo = null, diffuseWaterAlbedo = 0.06, iceAlbedo = 0.62, meltingIceAlbedo = 0.48, iceMeltingRange = 1, fullAlbedoThickness = 0.5,
  iceSnowAlbedo = 0.75, iceFullSnow = 20, snowConductivity = 0.31, snowDensity = 300, waterDensity = 1026, leadClosing = 0.5, leadExchange = 10, areaLossFactor = 1, iceExchange = DEFAULT_ICE_EXCHANGE,
  leadClosure = 'hibler', snowIceFlooding = 'pores', snowAgeing = true, iceSnowFloor = 0.70, freshSnowAlbedo = SNOW_AGEING.freshSnowAlbedo, coldSnowAgeing = SNOW_AGEING.coldSnowAgeing, meltingSnowAgeing = SNOW_AGEING.meltingSnowAgeing,
  refreshSnowfall = SNOW_AGEING.refreshSnowfall, wetSnowRange = SNOW_AGEING.wetSnowRange, ageingActivation = SNOW_AGEING.ageingActivation,
  heatCapacity = null, oceanCells = null, transmission = null, penetrated = null, buffers = null, keepSmallIce = false,
  iceLight = false, brineReservoir = false, leadPenetration = true, iceAlbedoPhases = DEFAULT_ICE_ALBEDO_PHASES, iceDrySnowFloor = ALBEDO_PHASES.iceDrySnowFloor, iceMeltingSnowFloor = ALBEDO_PHASES.iceMeltingSnowFloor,
  whiteIceAlbedo = ALBEDO_PHASES.whiteIceAlbedo, pondAlbedo = ALBEDO_PHASES.pondAlbedo, pondFraction = ALBEDO_PHASES.pondFraction,
  meltPonds = false, pondV2 = false, thinAlbedoCurve = false, categories = 1,
  } = options;
  const unread = iceAlbedoPhases ? ['meltingIceAlbedo', 'iceSnowFloor', 'wetSnowRange'].filter((name) => options[name] !== undefined) : [];
  if (unread.length) console.warn(`iceAlbedoPhases leaves ${unread.join(', ')} unread: the phases set the melting ice's albedo and age the snow on the ice their own way; give iceAlbedoPhases false to use them`);
  if (typeof meltPonds !== 'boolean') throw new Error(`meltPonds is true or false, not ${meltPonds}`);
  if (typeof pondV2 !== 'boolean') throw new Error(`pondV2 is true or false, not ${pondV2}`);
  if (typeof thinAlbedoCurve !== 'boolean') throw new Error(`thinAlbedoCurve is true or false, not ${thinAlbedoCurve}`);
  if (categories !== 1 && categories !== 5) throw new Error(`categories is 1 or 5, not ${categories}`);
  if (categories > 1 && brineReservoir) throw new Error('categories > 1 does not support brineReservoir');
  if (brineReservoir && !iceLight) throw new Error('brineReservoir holds the light iceLight lets through the surface');
  if (!LEAD_CLOSURES.includes(leadClosure)) throw new Error(`leadClosure is ${LEAD_CLOSURES.join(' or ')}, not ${leadClosure}`);
  if (!SNOW_ICE_FLOODINGS.includes(snowIceFlooding)) throw new Error(`snowIceFlooding is ${SNOW_ICE_FLOODINGS.join(' or ')}, not ${snowIceFlooding}`);
  const C = mesh.nCells, multiCat = categories > 1;
  const latent = iceDensity * latentHeatFusion, openShare = leadClosure === 'hibler' ? () => 1 : (A) => 1 - A, poreFlood = snowIceFlooding === 'pores';
  const removal = seaIceRemoval(keepSmallIce);
  const transfer = iceExchangeOptions(iceExchange), turbulent = transfer.turbulent, holds = (i) => turbulent && (!oceanCells || oceanCells[i] > 0);
  const budget = { frozen: 0, melted: 0, snowfall: 0, snowMelted: 0, snowIce: 0, leadFrozen: 0, lateralMelted: 0 };
  const oceanFlux = new Float64Array(buffers && buffers.oceanFlux ? buffers.oceanFlux : new SharedArrayBuffer(8 * C));
  const waterHeat = new Float64Array(buffers && buffers.waterHeat ? buffers.waterHeat : new SharedArrayBuffer(8 * C));
  const conductance = new Float64Array(buffers && buffers.conductance ? buffers.conductance : new SharedArrayBuffer(8 * C));
  const snow = new Float64Array(buffers && buffers.snow ? buffers.snow : new SharedArrayBuffer(8 * C));
  const concentration = new Float64Array(buffers && buffers.concentration ? buffers.concentration : new SharedArrayBuffer(8 * C));
  const snowAlbedo = new Float64Array(buffers && buffers.snowAlbedo ? buffers.snowAlbedo : new SharedArrayBuffer(8 * C));
  if (!(buffers && buffers.snowAlbedo)) snowAlbedo.fill(freshSnowAlbedo);
  const brine = brineReservoir ? new Float64Array(buffers && buffers.brine ? buffers.brine : new SharedArrayBuffer(8 * C)) : null;
  const pondVol = meltPonds ? new Float64Array(buffers && buffers.pondVol ? buffers.pondVol : new SharedArrayBuffer(8 * C)) : null;
  const pondLid = meltPonds ? new Float64Array(buffers && buffers.pondLid ? buffers.pondLid : new SharedArrayBuffer(8 * C)) : null;
  const catArea = multiCat ? new Float64Array(buffers && buffers.catArea ? buffers.catArea : new SharedArrayBuffer(8 * categories * C)) : null;
  const catVol = multiCat ? new Float64Array(buffers && buffers.catVol ? buffers.catVol : new SharedArrayBuffer(8 * categories * C)) : null;
  const catSnow = multiCat ? new Float64Array(buffers && buffers.catSnow ? buffers.catSnow : new SharedArrayBuffer(8 * categories * C)) : null;
  const catSkin = multiCat ? new Float64Array(buffers && buffers.catSkin ? buffers.catSkin : new SharedArrayBuffer(8 * categories * C)) : null;
  if (catSkin && !(buffers && buffers.catSkin)) catSkin.fill(FREEZING_POINT);
  const ageing = { freshSnowAlbedo, coldSnowAgeing, meltingSnowAgeing, refreshSnowfall, wetSnowRange, ageingActivation };

  const waterAlbedo = (mu) => oceanAlbedo ?? (mu === null ? diffuseWaterAlbedo : openWaterAlbedo(mu));
  const meltingEnd = iceAlbedoPhases ? pondedIceAlbedo({ whiteIceAlbedo, pondAlbedo, pondFraction }) : meltingIceAlbedo;
  const bareIceAlbedo = (temperature) => iceAlbedo + (meltingEnd - iceAlbedo) * Math.min(1, Math.max(0, (temperature - MELTING_POINT + iceMeltingRange) / iceMeltingRange));
  const mp = pondV2 ? MELT_PONDS_V2 : MELT_PONDS;
  function coverAlbedo(thickness, water, snowCover, temperature, snowy, vp = 0, lid = 0) {
    if (thickness <= 0) return water;
    const thickFactor = thinAlbedoCurve ? Math.min(1, Math.atan(4 * thickness) / Math.atan(4 * fullAlbedoThickness)) : Math.min(1, thickness / fullAlbedoThickness);
    if (meltPonds) {
      const bareT = iceAlbedo + (mp.whiteAlbedo - iceAlbedo) * Math.min(1, Math.max(0, (temperature - MELTING_POINT + iceMeltingRange) / iceMeltingRange));
      const unpond = water + (bareT - water) * thickFactor;
      const ap = Math.min(mp.maxFraction, Math.sqrt(Math.max(0, vp) / mp.aspect));
      const hp = Math.min(0.9 * thickness, mp.aspect * ap);
      const apEff = ap * Math.max(0, 1 - snowCover / mp.snowMask);
      const aPondOpen = mp.deepAlbedo + (unpond - mp.deepAlbedo) * Math.exp(-hp / mp.opticalDepth);
      const aPondEff = aPondOpen + (unpond - aPondOpen) * Math.min(1, lid / mp.lidFull);
      const snowPart = unpond + Math.min(1, snowCover / iceFullSnow) * ((snowAgeing ? snowy : iceSnowAlbedo) - unpond);
      return (1 - apEff) * snowPart + apEff * aPondEff;
    }
    const bare = water + (bareIceAlbedo(temperature) - water) * thickFactor;
    return bare + ((snowAgeing ? snowy : iceSnowAlbedo) - bare) * Math.min(1, snowCover / iceFullSnow);
  }

  function cellCoverAlbedo(thickness, water, snowCover, temperature, snowy, cell) {
    const vp = meltPonds && cell >= 0 ? pondVol[cell] : 0, lid = meltPonds && cell >= 0 ? pondLid[cell] : 0;
    if (multiCat && cell >= 0 && thickness > 0) {
      let sumA = 0, sumAlb = 0;
      for (let n = 0; n < categories; n++) {
        const idx = n * C + cell, an = catArea[idx];
        if (an > 0) {
          sumA += an;
          sumAlb += an * coverAlbedo(catVol[idx] / an, water, catSnow[idx] / an, catSkin[idx], snowy, vp, lid);
        }
      }
      if (sumA > 0) return sumAlb / sumA;
    }
    return coverAlbedo(thickness, water, snowCover, temperature, snowy, vp, lid);
  }

  function albedo(thickness, mu = null, snowCover = 0, fraction = thickness > 0 ? 1 : 0, temperature = -Infinity, snowy = freshSnowAlbedo, cell = -1) {
    const water = waterAlbedo(mu);
    return fraction * cellCoverAlbedo(thickness, water, snowCover, temperature, snowy, cell) + (1 - fraction) * water;
  }

  function albedoContrast(thickness, mu = null, snowCover = 0, temperature = -Infinity, snowy = freshSnowAlbedo, cell = -1) {
    const water = waterAlbedo(mu);
    return cellCoverAlbedo(thickness, water, snowCover, temperature, snowy, cell) - water;
  }

  function cover(i, thickness) {
    return thickness > 0 ? (concentration[i] > 0 ? concentration[i] : 1) : 0;
  }

  function evolvePond(i, dm, T, hCur, Aold, Anew, dt) {
    const r = mp.runoffMin + (mp.runoffMax - mp.runoffMin) * (1 - Aold);
    let vp = pondVol[i] + (1 - r) * dm, lid = pondLid[i];
    if (T < MELTING_POINT - 0.5) {
      if (T < MELTING_POINT - 2.0) vp *= Math.exp(-dt / (mp.refreezeDays * 86400));
      const ap0 = Math.min(mp.maxFraction, Math.sqrt(Math.max(0, vp) / mp.aspect));
      const hp0 = Math.min(0.9 * hCur, mp.aspect * ap0);
      lid = vp > 0 ? Math.min(hp0, lid + conductivity * (MELTING_POINT - T) / (latent * Math.max(lid, 0.01)) * dt) : 0;
    } else {
      lid = Math.max(0, lid - dm);
      const hClamp = Math.min(1.5, Math.max(0.2, hCur));
      vp *= Math.exp(-dt / (mp.drainDays * 86400 * hClamp));
    }
    const ap = Math.min(mp.maxFraction, Math.sqrt(Math.max(0, vp) / mp.aspect));
    const hp = Math.min(0.9 * hCur, mp.aspect * ap);
    vp = Math.min(vp, ap * hp);
    lid = Math.min(lid, hp);
    if (Anew > Aold && Anew > 0) { const sc = Aold / Anew; vp *= sc; lid *= sc; }
    pondVol[i] = vp;
    pondLid[i] = lid;
  }

  function seedCategories(i, A, h, s, T) {
    for (let n = 0; n < categories; n++) {
      const idx = n * C + i;
      catArea[idx] = 0; catVol[idx] = 0; catSnow[idx] = 0; catSkin[idx] = FREEZING_POINT;
    }
    if (A > 0 && h > 0) {
      const idx = catBracket(h) * C + i;
      catArea[idx] = A; catVol[idx] = A * h; catSnow[idx] = A * s; catSkin[idx] = T;
    }
  }

  function load(ice, saved = null, savedBrine = null, savedExtra = null) {
    for (let i = 0; i < C; i++) concentration[i] = ice[i] > 0 ? (saved && saved[i] > 0 ? Math.min(1, saved[i]) : 1) : 0;
    if (brine) for (let i = 0; i < C; i++) brine[i] = ice[i] > 0 && savedBrine ? savedBrine[i] : 0;
    else if (savedBrine) {
      let heat = 0, area = 0;
      for (let i = 0; i < C; i++) { area += mesh.areaCell[i]; if (ice[i] > 0) heat += mesh.areaCell[i] * concentration[i] * savedBrine[i]; }
      if (heat > 0) console.warn(`the saved sea ice holds ${(heat / area).toExponential(2)} J/m² of brine (a global mean), dropped: this run has no ice.brineReservoir`);
    }
    if (pondVol) {
      const pv = savedExtra && savedExtra.pondVol && savedExtra.pondVol.length === C ? savedExtra.pondVol : null;
      const pl = savedExtra && savedExtra.pondLid && savedExtra.pondLid.length === C ? savedExtra.pondLid : null;
      for (let i = 0; i < C; i++) { pondVol[i] = ice[i] > 0 && pv ? pv[i] : 0; pondLid[i] = ice[i] > 0 && pl ? pl[i] : 0; }
    }
    if (multiCat) {
      const hasCats = savedExtra && savedExtra.catArea && savedExtra.catArea.length === categories * C && savedExtra.catVol && savedExtra.catVol.length === categories * C && savedExtra.catSnow && savedExtra.catSnow.length === categories * C && savedExtra.catSkin && savedExtra.catSkin.length === categories * C;
      if (hasCats) {
        catArea.set(savedExtra.catArea); catVol.set(savedExtra.catVol); catSnow.set(savedExtra.catSnow); catSkin.set(savedExtra.catSkin);
        for (let i = 0; i < C; i++) {
          if (!(ice[i] > 0)) {
            for (let n = 0; n < categories; n++) { const idx = n * C + i; catArea[idx] = 0; catVol[idx] = 0; catSnow[idx] = 0; catSkin[idx] = FREEZING_POINT; }
            concentration[i] = 0;
            continue;
          }
          let A = 0, V = 0, S = 0, E = 0;
          for (let n = 0; n < categories; n++) {
            const idx = n * C + i, an = catArea[idx];
            if (an > 0) { A += an; V += catVol[idx]; S += catSnow[idx]; E += an * skinHeatCapacity * (catSkin[idx] - FREEZING_POINT); }
          }
          if (A > 0) {
            concentration[i] = A;
            ice[i] = V / A;
            snow[i] = S / A;
            if (savedExtra.surfaceT && savedExtra.surfaceT.length === C) savedExtra.surfaceT[i] = FREEZING_POINT + E / (A * skinHeatCapacity);
          } else seedCategories(i, concentration[i], ice[i], snow[i], savedExtra.surfaceT && savedExtra.surfaceT.length === C ? savedExtra.surfaceT[i] : FREEZING_POINT);
        }
      } else {
        const snowSrc = savedExtra?.snow ?? savedExtra?.land?.snow ?? snow;
        const surfSrc = savedExtra?.surfaceT ?? null;
        for (let i = 0; i < C; i++) seedCategories(i, ice[i] > 0 ? concentration[i] : 0, ice[i], snowSrc ? snowSrc[i] : 0, surfSrc ? surfSrc[i] : FREEZING_POINT);
      }
    }
  }

  function energy(surfaceT, ice, snowCover = 0, area = ice > 0 ? 1 : 0, reservoir = 0) {
    return ice > 0 ? area * (skinHeatCapacity * (surfaceT - FREEZING_POINT) - latent * ice - latentHeatFusion * snowCover + reservoir) : slabHeatCapacity * (surfaceT - FREEZING_POINT);
  }

  function meltAway(surfaceT, ice, i, energyLeft, volume, snowMass, base = FREEZING_POINT) {
    budget.melted += volume;
    budget.snowMelted += snowMass;
    surfaceT[i] = base + energyLeft / (heatCapacity ? heatCapacity[i] : slabHeatCapacity);
    ice[i] = 0;
    snow[i] = 0;
    snowAlbedo[i] = freshSnowAlbedo;
    concentration[i] = 0;
    if (brine) brine[i] = 0;
    if (pondVol) { pondVol[i] = 0; pondLid[i] = 0; }
    if (multiCat) for (let n = 0; n < categories; n++) { const idx = n * C + i; catArea[idx] = 0; catVol[idx] = 0; catSnow[idx] = 0; catSkin[idx] = FREEZING_POINT; }
    if (turbulent) waterHeat[i] = 0;
  }

  const capacityOf = (i) => (heatCapacity ? heatCapacity[i] : slabHeatCapacity);
  const waterTemperature = (i) => (holds(i) ? FREEZING_POINT + waterHeat[i] / capacityOf(i) : FREEZING_POINT);
  const holdWater = (i, temperature) => { if (holds(i)) waterHeat[i] = capacityOf(i) * (temperature - FREEZING_POINT); };
  const leadTemperature = transfer.leadTemperature === 'water' ? waterTemperature : () => FREEZING_POINT;

  function deposit(i, amount, airTemperature, ice, surfaceT) {
    if (airTemperature >= MELTING_POINT || amount <= 0) return false;
    budget.snowfall += mesh.areaCell[i] * amount;
    if (ice[i] > 0) {
      const area = cover(i, ice[i]), leads = (1 - area) * amount, leadVol = leads / iceDensity;
      if (multiCat) {
        let sumA = 0, sumV = 0;
        for (let n = 0; n < categories; n++) { const idx = n * C + i; sumA += catArea[idx]; sumV += catVol[idx]; }
        if (!(sumA > 0)) { seedCategories(i, area, ice[i], snow[i], surfaceT[i]); sumA = area; sumV = area * ice[i]; }
        for (let n = 0; n < categories; n++) {
          const idx = n * C + i, an = catArea[idx];
          if (an > 0) {
            catSnow[idx] += an * amount;
            catVol[idx] += sumV > 0 ? leadVol * (catVol[idx] / sumV) : leadVol * (an / sumA);
          }
        }
      }
      snow[i] += amount;
      ice[i] += leads / (iceDensity * area);
      snowAlbedo[i] = refreshedSnowAlbedo(snowAlbedo[i], amount, ageing);
      budget.snowMelted += mesh.areaCell[i] * leads;
      budget.frozen += mesh.areaCell[i] * leadVol;
    } else { surfaceT[i] -= latentHeatFusion * amount / (heatCapacity ? heatCapacity[i] : slabHeatCapacity); budget.snowMelted += mesh.areaCell[i] * amount; }
    return true;
  }

  function updateCategories(surfaceT, ice, flux, i, dt, contrast, solar, diffuse, tileSplit) {
    const ocean = oceanFlux[i], capacity = heatCapacity ? heatCapacity[i] : slabHeatCapacity, cellArea = mesh.areaCell[i];
    if (ice[i] <= 0) {
      concentration[i] = 0;
      if (snow[i] > 0) { surfaceT[i] -= latentHeatFusion * snow[i] / capacity; budget.snowMelted += cellArea * snow[i]; snow[i] = 0; }
      snowAlbedo[i] = freshSnowAlbedo;
      if (pondVol) { pondVol[i] = 0; pondLid[i] = 0; }
      for (let n = 0; n < categories; n++) { const idx = n * C + i; catArea[idx] = 0; catVol[idx] = 0; catSnow[idx] = 0; catSkin[idx] = FREEZING_POINT; }
      const pen = transmission ? solar * transmission[i] : 0;
      surfaceT[i] += dt * (flux[i] + ocean - pen) / capacity;
      if (transmission) penetrated[i] += dt * pen;
      if (surfaceT[i] < FREEZING_POINT) {
        const volume = (FREEZING_POINT - surfaceT[i]) * capacity / latent, area = Math.min(1, volume / leadClosing);
        if (area >= MINIMUM_CONCENTRATION && volume >= MINIMUM_VOLUME) {
          const hNew = volume / area;
          ice[i] = hNew;
          concentration[i] = area;
          surfaceT[i] = FREEZING_POINT;
          seedCategories(i, area, hNew, 0, FREEZING_POINT);
          if (turbulent) waterHeat[i] = 0;
          budget.frozen += cellArea * volume;
        }
      }
      return;
    }
    const a = new Float64Array(categories), v = new Float64Array(categories), s = new Float64Array(categories), Tcat = new Float64Array(categories), hOld = new Float64Array(categories), hCur = new Float64Array(categories), sCat = new Float64Array(categories);
    let A = 0, V0 = 0, S0 = 0, E0 = 0;
    for (let n = 0; n < categories; n++) {
      const idx = n * C + i;
      a[n] = catArea[idx]; v[n] = catVol[idx]; s[n] = catSnow[idx]; Tcat[n] = catSkin[idx];
      if (a[n] > 0) { A += a[n]; V0 += v[n]; S0 += s[n]; E0 += a[n] * skinHeatCapacity * (Tcat[n] - FREEZING_POINT); }
    }
    if (!(A > 0)) {
      const hInit = ice[i], aInit = cover(i, hInit), sInit = snow[i], tInit = surfaceT[i];
      seedCategories(i, aInit, hInit, sInit, tInit);
      const b = catBracket(hInit);
      a[b] = aInit; v[b] = aInit * hInit; s[b] = aInit * sInit; Tcat[b] = tInit;
      A = aInit; V0 = v[b]; S0 = s[b]; E0 = aInit * skinHeatCapacity * (tInit - FREEZING_POINT);
    }
    const Tice = FREEZING_POINT + E0 / (A * skinHeatCapacity);
    const split = contrast + (tileSplit !== null ? tileSplit : -leadExchange * (leadTemperature(i) - Tice));
    const iceFlux = flux[i] - (1 - A) * split, waterFlux = flux[i] + A * split;
    const leadLight = leadPenetration && transmission ? (1 - A) * (solar + A * contrast) * transmission[i] : 0;
    if (leadLight) penetrated[i] += dt * leadLight;
    const lambdaCat = Math.min(4 * STEFAN * Tice * Tice * Tice + leadExchange, 0.25 * skinHeatCapacity / dt);
    let anyMelting = false, pondMeltSum = 0;
    for (let n = 0; n < categories; n++) {
      if (!(a[n] > 0)) continue;
      const hn0 = v[n] / a[n];
      let sn = s[n] / a[n], Tn = Tcat[n], Fn = iceFlux - lambdaCat * (Tn - Tice);
      hOld[n] = hn0;
      let through = 0;
      if (iceLight) {
        const passed = Math.max(0, solar - (1 - A) * contrast) * (ICE_LIGHT.clear + (ICE_LIGHT.cloudy - ICE_LIGHT.clear) * diffuse) * Math.max(0, 1 - sn / iceFullSnow);
        through = passed * Math.exp(-ICE_LIGHT.extinction * Math.max(0, hn0 - ICE_LIGHT.surfaceLayer));
        Fn -= through;
      }
      const depth = Math.max(hn0, minimumThickness), insulation = sn / (snowDensity * snowConductivity);
      const conduction = (FREEZING_POINT - Tn) / (depth / conductivity + insulation);
      Tn += dt * (Fn + conduction) / skinHeatCapacity;
      let hn = hn0 + dt * (conduction - ocean) / latent;
      if (iceLight) {
        const share = transmission ? transmission[i] : 0;
        hn -= dt * through * (1 - share) / latent;
        if (transmission) penetrated[i] += dt * a[n] * through * share;
      }
      if (Tn > MELTING_POINT) {
        anyMelting = true;
        let exc = (Tn - MELTING_POINT) * skinHeatCapacity;
        Tn = MELTING_POINT;
        const fromSnow = Math.min(sn, exc / latentHeatFusion);
        sn -= fromSnow;
        budget.snowMelted += cellArea * a[n] * fromSnow;
        exc -= fromSnow * latentHeatFusion;
        const topMelt = exc / latent;
        hn -= topMelt;
        if (meltPonds) pondMeltSum += a[n] * (fromSnow / 1000 + (iceDensity / 1000) * topMelt);
      }
      hCur[n] = hn; sCat[n] = sn; Tcat[n] = Tn;
    }
    let leadHeat = ((1 - A) * (waterFlux + ocean) - leadLight) * dt, excess = 0, side = 0, lost = 0;
    if (holds(i)) {
      const stored = waterHeat[i] + leadHeat, rise = Math.max(0, stored) / capacity;
      leadHeat = Math.min(0, stored);
      excess = Math.max(0, stored);
      const wantBasal = conductance[i] * rise * dt, lateral = Math.min(1, transfer.lateralRate * Math.pow(rise, transfer.lateralExponent) * dt);
      const wantSide = transfer.traceMelt && rise > 0 && A < MINIMUM_CONCENTRATION ? 1 : lateral >= COVER_GRAIN ? lateral : 0;
      let vPos = 0;
      for (let n = 0; n < categories; n++) if (a[n] > 0) vPos += a[n] * Math.max(0, hCur[n]);
      const wanted = A * wantBasal + latent * wantSide * vPos;
      const share = wanted > excess ? excess / wanted : 1;
      side = share * wantSide;
      const basalDh = share * wantBasal / latent;
      for (let n = 0; n < categories; n++) {
        if (!(a[n] > 0)) continue;
        hCur[n] -= basalDh;
        lost += side * a[n] * Math.max(0, hCur[n]);
      }
      excess = Math.max(0, excess - A * share * wantBasal - latent * lost);
    }
    const leadMelt = Math.max(0, leadHeat / latent), leadIce = Math.max(0, -leadHeat / latent);
    budget.leadFrozen += cellArea * leadIce;
    budget.lateralMelted += cellArea * (leadMelt + lost);
    if (leadMelt > 0) {
      const dhLead = leadMelt / A;
      for (let n = 0; n < categories; n++) if (a[n] > 0) hCur[n] -= dhLead;
    }
    const e = new Float64Array(categories);
    let surplusEnergy = 0;
    for (let n = 0; n < categories; n++) {
      if (!(a[n] > 0)) { a[n] = 0; v[n] = 0; s[n] = 0; e[n] = 0; Tcat[n] = FREEZING_POINT; continue; }
      const an = a[n], sn = sCat[n], Tn = Tcat[n], hn = hCur[n];
      const dAside = side * an, aKeep = an - dAside;
      const latLostVol = side * an * Math.max(0, hn);
      let vn = an * hn - latLostVol + dAside * (sn / iceDensity - skinHeatCapacity * (Tn - FREEZING_POINT) / latent);
      let sKeep = aKeep * sn;
      if (dAside > 0) budget.snowMelted += cellArea * dAside * sn;
      let aNext = aKeep;
      if (n === 0 && aNext > 0 && hn > 0 && hn < hOld[0]) {
        const fOut = cat0MeltOutFraction(hOld[0], hOld[0] - hn, ICE_ITD_BOUNDS[1]);
        const dA0 = aNext * fOut;
        if (dA0 > 0) {
          aNext -= dA0;
          vn += dA0 * (sn / iceDensity - skinHeatCapacity * (Tn - FREEZING_POINT) / latent);
          sKeep = aNext * sn;
          budget.snowMelted += cellArea * dA0 * sn;
        }
      }
      if (aNext <= 0 || vn <= 0) {
        surplusEnergy += aNext * skinHeatCapacity * (Tn - FREEZING_POINT) - latent * vn - latentHeatFusion * sKeep;
        if (sKeep > 0) budget.snowMelted += cellArea * sKeep;
        a[n] = 0; v[n] = 0; s[n] = 0; e[n] = 0; Tcat[n] = FREEZING_POINT;
      } else {
        a[n] = aNext; v[n] = vn; s[n] = sKeep; e[n] = aNext * skinHeatCapacity * (Tn - FREEZING_POINT);
      }
    }
    let Acur = 0, Vsurv = 0;
    for (let n = 0; n < categories; n++) { Acur += a[n]; Vsurv += v[n]; }
    if (surplusEnergy !== 0 && Acur > 0) {
      if (surplusEnergy > 0) {
        const meltNeed = surplusEnergy / latent;
        if (Vsurv > meltNeed) {
          const keep = 1 - meltNeed / Vsurv;
          for (let n = 0; n < categories; n++) v[n] *= keep;
          surplusEnergy = 0;
        } else {
          for (let n = 0; n < categories; n++) {
            if (a[n] > 0) { surplusEnergy += e[n] - latent * v[n] - latentHeatFusion * s[n]; if (s[n] > 0) budget.snowMelted += cellArea * s[n]; }
            a[n] = 0; v[n] = 0; s[n] = 0; e[n] = 0; Tcat[n] = FREEZING_POINT;
          }
          Acur = 0; Vsurv = 0;
        }
      } else {
        const addVol = -surplusEnergy / latent;
        for (let n = 0; n < categories; n++) if (a[n] > 0) v[n] += (a[n] / Acur) * addVol;
        surplusEnergy = 0;
      }
    }
    if (leadIce > 0) {
      const dAlead = Math.min(Math.max(0, 1 - Acur), openShare(A) * leadIce / leadClosing);
      a[0] += dAlead;
      v[0] += leadIce;
      Acur += dAlead;
    }
    let Atot = 0, Vtot = 0, Stot = 0, Etot = 0;
    for (let n = 0; n < categories; n++) { Atot += a[n]; Vtot += v[n]; Stot += s[n]; Etot += e[n]; }
    const energyLeft = Etot - latent * Vtot - latentHeatFusion * Stot + surplusEnergy;
    if (Atot < removal.concentration || Vtot < removal.volume) {
      meltAway(surfaceT, ice, i, energyLeft, cellArea * V0, cellArea * S0, turbulent ? FREEZING_POINT + excess / capacity : FREEZING_POINT);
      return;
    }
    for (let n = 0; n < categories; n++) {
      if (!(a[n] > 0)) continue;
      const hn = v[n] / a[n], sn = s[n] / a[n];
      let Tn = FREEZING_POINT + e[n] / (a[n] * skinHeatCapacity), snowUsed = 0, iceGain = 0;
      if (poreFlood) {
        const floodedH = Math.max(0, sn - (waterDensity - iceDensity) * hn) / (waterDensity - iceDensity + snowDensity);
        snowUsed = snowDensity * floodedH;
        const poreHeat = latentHeatFusion * (iceDensity - snowDensity) * floodedH;
        const skinRoom = Math.max(0, (FREEZING_POINT - Tn) * skinHeatCapacity);
        const toSkin = Math.min(poreHeat, skinRoom);
        Tn += toSkin / skinHeatCapacity;
        const remHeat = poreHeat - toSkin;
        iceGain = floodedH;
        if (remHeat > 0) {
          if (holds(i)) excess += a[n] * remHeat;
          else iceGain -= remHeat / latent;
        }
      } else {
        snowUsed = Math.max(0, sn - (waterDensity - iceDensity) * hn) * iceDensity / waterDensity;
        iceGain = snowUsed / iceDensity;
      }
      s[n] -= a[n] * snowUsed;
      v[n] += a[n] * iceGain;
      e[n] = a[n] * skinHeatCapacity * (Tn - FREEZING_POINT);
      budget.snowIce += cellArea * a[n] * snowUsed;
    }
    itdRemap(a, v, s, e, hOld);
    let Anew = 0, Vnew = 0, Snew = 0, Enew = 0;
    for (let n = 0; n < categories; n++) {
      const idx = n * C + i;
      catArea[idx] = a[n]; catVol[idx] = v[n]; catSnow[idx] = s[n];
      catSkin[idx] = a[n] > 0 ? FREEZING_POINT + e[n] / (a[n] * skinHeatCapacity) : FREEZING_POINT;
      Anew += a[n]; Vnew += v[n]; Snew += s[n]; Enew += e[n];
    }
    if (turbulent) waterHeat[i] = excess;
    const Tnew = FREEZING_POINT + Enew / (Anew * skinHeatCapacity), hNew = Vnew / Anew, sNew = Snew / Anew;
    surfaceT[i] = Tnew;
    snow[i] = sNew;
    ice[i] = hNew;
    concentration[i] = Anew;
    budget.frozen += cellArea * (Vnew - V0);
    snowAlbedo[i] = sNew > 0 ? (iceAlbedoPhases ? phasedSnowAlbedo(snowAlbedo[i], Tnew, anyMelting, dt, iceDrySnowFloor, iceMeltingSnowFloor, ageing) : agedSnowAlbedo(snowAlbedo[i], Tnew, dt, iceSnowFloor, ageing)) : freshSnowAlbedo;
    if (meltPonds) evolvePond(i, pondMeltSum / A, Tnew, hNew, A, Anew, dt);
  }

  function update(surfaceT, ice, flux, i, dt, contrast = 0, solar = 0, diffuse = 0, tileSplit = null) {
    if (multiCat) { updateCategories(surfaceT, ice, flux, i, dt, contrast, solar, diffuse, tileSplit); return; }
    const ocean = oceanFlux[i];
    const capacity = heatCapacity ? heatCapacity[i] : slabHeatCapacity;
    const cellArea = mesh.areaCell[i];
    if (ice[i] <= 0) {
      concentration[i] = 0;
      if (snow[i] > 0) { surfaceT[i] -= latentHeatFusion * snow[i] / capacity; budget.snowMelted += cellArea * snow[i]; snow[i] = 0; }
      snowAlbedo[i] = freshSnowAlbedo;
      if (pondVol) { pondVol[i] = 0; pondLid[i] = 0; }
      const pen = transmission ? solar * transmission[i] : 0;
      surfaceT[i] += dt * (flux[i] + ocean - pen) / capacity;
      if (transmission) penetrated[i] += dt * pen;
      if (surfaceT[i] < FREEZING_POINT) {
        const volume = (FREEZING_POINT - surfaceT[i]) * capacity / latent, area = Math.min(1, volume / leadClosing);
        if (area >= MINIMUM_CONCENTRATION && volume >= MINIMUM_VOLUME) {
          ice[i] = volume / area;
          concentration[i] = area;
          surfaceT[i] = FREEZING_POINT;
          if (brine) brine[i] = 0;
          if (pondVol) { pondVol[i] = 0; pondLid[i] = 0; }
          if (turbulent) waterHeat[i] = 0;
          budget.frozen += cellArea * volume;
        }
      }
      return;
    }
    const h = ice[i], A = cover(i, h);
    let T = surfaceT[i], s = snow[i];
    const split = contrast + (tileSplit !== null ? tileSplit : -leadExchange * (leadTemperature(i) - T));
    let iceFlux = flux[i] - (1 - A) * split;
    const waterFlux = flux[i] + A * split;
    const leadLight = leadPenetration && transmission ? (1 - A) * (solar + A * contrast) * transmission[i] : 0;
    if (leadLight) penetrated[i] += dt * leadLight;
    let through = 0, held = 0;
    if (iceLight) {
      const passed = Math.max(0, solar - (1 - A) * contrast) * (ICE_LIGHT.clear + (ICE_LIGHT.cloudy - ICE_LIGHT.clear) * diffuse) * Math.max(0, 1 - s / iceFullSnow);
      through = passed * Math.exp(-ICE_LIGHT.extinction * Math.max(0, h - ICE_LIGHT.surfaceLayer));
      held = brine && (T >= DEVICE_MELTING_POINT || brine[i] > 0) ? passed - through : 0;
      iceFlux -= through + held;
    }
    const depth = Math.max(h, minimumThickness), insulation = s / (snowDensity * snowConductivity);
    let conduction = (FREEZING_POINT - T) / (depth / conductivity + insulation), base = conduction;
    let Q = brine ? brine[i] + dt * held : 0;
    if (Q > 0 && T < DEVICE_MELTING_POINT) {
      const upper = (MELTING_POINT - T) / (depth / (4 * conductivity) + insulation), lower = (FREEZING_POINT - MELTING_POINT) / (3 * depth / (4 * conductivity));
      const cost = dt * (upper - lower), part = Math.min(1, Q / cost);
      conduction += part * (upper - conduction);
      base += part * (lower - base);
      Q = part < 1 ? 0 : Q - cost;
    }
    T += dt * (iceFlux + conduction) / skinHeatCapacity;
    let thickness = h + dt * (base - ocean) / latent;
    if (iceLight) {
      const share = transmission ? transmission[i] : 0;
      thickness -= dt * through * (1 - share) / latent;
      if (transmission) penetrated[i] += dt * A * through * share;
    }
    const melting = T > MELTING_POINT;
    let pondDm = 0;
    if (melting) {
      let excess = (T - MELTING_POINT) * skinHeatCapacity;
      T = MELTING_POINT;
      const fromSnow = Math.min(s, excess / latentHeatFusion);
      s -= fromSnow;
      budget.snowMelted += cellArea * A * fromSnow;
      excess -= fromSnow * latentHeatFusion;
      const topMelt = excess / latent;
      thickness -= topMelt;
      if (meltPonds) pondDm = fromSnow / 1000 + (iceDensity / 1000) * topMelt;
    }
    let leadHeat = ((1 - A) * (waterFlux + ocean) - leadLight) * dt, excess = 0, side = 0, lost = 0;
    if (holds(i)) {
      const stored = waterHeat[i] + leadHeat, rise = Math.max(0, stored) / capacity;
      leadHeat = Math.min(0, stored);
      excess = Math.max(0, stored);
      const wantBasal = conductance[i] * rise * dt, lateral = Math.min(1, transfer.lateralRate * Math.pow(rise, transfer.lateralExponent) * dt), wantSide = transfer.traceMelt && rise > 0 && A < MINIMUM_CONCENTRATION ? 1 : lateral >= COVER_GRAIN ? lateral : 0;
      const wanted = A * wantBasal + latent * wantSide * A * Math.max(0, thickness);
      const share = wanted > excess ? excess / wanted : 1;
      side = share * wantSide;
      thickness -= share * wantBasal / latent;
      lost = side * A * Math.max(0, thickness);
      excess = Math.max(0, excess - A * share * wantBasal - latent * lost);
    }
    const grown = A * (thickness - h), leadMelt = Math.max(0, leadHeat / latent), leadIce = Math.max(0, -leadHeat / latent);
    const melted = Math.max(0, -grown) + leadMelt;
    budget.leadFrozen += cellArea * leadIce;
    budget.lateralMelted += cellArea * (leadMelt + lost);
    let volume = A * thickness - lost - leadHeat / latent;
    const energyLeft = A * skinHeatCapacity * (T - FREEZING_POINT) - latent * volume - latentHeatFusion * A * s + A * Q;
    const area = Math.min(1, (A - areaLossFactor * melted / (2 * h)) * (1 - side) + openShare(A) * leadIce / leadClosing);
    let skin = T, snowOnIce = s, kept = Q;
    if (area < A) volume += (A - area) * (s / iceDensity - (skinHeatCapacity * (T - FREEZING_POINT) + Q) / latent);
    else if (area > A) { skin = FREEZING_POINT + A * (T - FREEZING_POINT) / area; snowOnIce = A * s / area; kept = A * Q / area; }
    if (brine && area > 0) {
      const over = Math.min(kept, Math.max(0, kept - ICE_LIGHT.reservoirShare * latent * Math.max(0, volume) / area) / (1 - ICE_LIGHT.reservoirShare));
      kept -= over;
      volume -= area * over / latent;
    }
    if (area < removal.concentration || volume < removal.volume) {
      meltAway(surfaceT, ice, i, energyLeft, cellArea * A * h, cellArea * A * s, turbulent ? FREEZING_POINT + excess / capacity : FREEZING_POINT);
      return;
    }
    if (area < A) budget.snowMelted += cellArea * (A - area) * s;
    budget.frozen += cellArea * (volume - A * h);
    const newThickness = volume / area;
    let snowUsed = 0, iceGain = 0;
    if (poreFlood) {
      const floodedH = Math.max(0, snowOnIce - (waterDensity - iceDensity) * newThickness) / (waterDensity - iceDensity + snowDensity);
      snowUsed = snowDensity * floodedH;
      const poreHeat = latentHeatFusion * (iceDensity - snowDensity) * floodedH;
      const skinRoom = Math.max(0, (FREEZING_POINT - skin) * skinHeatCapacity);
      const toSkin = Math.min(poreHeat, skinRoom);
      skin += toSkin / skinHeatCapacity;
      const remHeat = poreHeat - toSkin;
      iceGain = floodedH;
      if (remHeat > 0) {
        if (holds(i)) excess += area * remHeat;
        else iceGain -= remHeat / latent;
      }
    } else {
      snowUsed = Math.max(0, snowOnIce - (waterDensity - iceDensity) * newThickness) * iceDensity / waterDensity;
      iceGain = snowUsed / iceDensity;
    }
    if (turbulent) waterHeat[i] = excess;
    surfaceT[i] = skin;
    snow[i] = snowOnIce - snowUsed;
    snowAlbedo[i] = snow[i] > 0 ? (iceAlbedoPhases ? phasedSnowAlbedo(snowAlbedo[i], skin, melting, dt, iceDrySnowFloor, iceMeltingSnowFloor, ageing) : agedSnowAlbedo(snowAlbedo[i], skin, dt, iceSnowFloor, ageing)) : freshSnowAlbedo;
    budget.snowIce += cellArea * area * snowUsed;
    ice[i] = newThickness + iceGain;
    concentration[i] = area;
    if (brine) brine[i] = kept;
    if (meltPonds) evolvePond(i, pondDm, skin, ice[i], A, area, dt);
  }

  return {
    albedo, albedoContrast, cover, load, energy, update, deposit, meltAway, budget, removal, slabHeatCapacity, skinHeatCapacity, freshSnowAlbedo, latent, latentHeatFusion, leadClosing, leadExchange, oceanFlux, snow, snowAlbedo, concentration, brine, iceLight,
    iceExchange: transfer, turbulent, iceAlbedoPhases, waterHeat, conductance, waterTemperature, holdWater, leadTemperature,
    meltPonds, pondV2, thinAlbedoCurve, pondVol, pondLid, categories, catArea, catVol, catSnow, catSkin,
    shared: {
      oceanFlux: oceanFlux.buffer, snow: snow.buffer, snowAlbedo: snowAlbedo.buffer, concentration: concentration.buffer, waterHeat: waterHeat.buffer, conductance: conductance.buffer,
      ...(brine ? { brine: brine.buffer } : {}),
      ...(pondVol ? { pondVol: pondVol.buffer, pondLid: pondLid.buffer } : {}),
      ...(catArea ? { catArea: catArea.buffer, catVol: catVol.buffer, catSnow: catSnow.buffer, catSkin: catSkin.buffer } : {}),
    },
  };
}
