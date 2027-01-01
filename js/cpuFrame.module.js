import { cellVector } from './dynamics/operators.module.js';
import { levelFields, dewPoint, wetBulb, miseryIndex, verticalVelocity, smoothCells } from './levels.module.js';
import { LEVEL_FIELDS, OCEAN_FIELDS, CLOUD_TYPES, VERTICAL_MEMORY, SURFACE_UPWELLING_DEPTH } from './frames.module.js';
import { LATENT_HEAT, saturationHumidity } from './physics/moist.module.js';
import { MELT_PONDS, MELT_PONDS_V2 } from './physics/ice.module.js';
import { AEROSOL_FIELD, AEROSOL_PHASE_SCALE, PROGNOSTIC_PHASE_SCALE, aerosolComponents } from './aerosol.module.js';

const FREEZING = 273.15;

/*
 * The fields of frames.module.js for the CPU engines, from the model's
 * own arrays, only those named: the cell-center winds of a layer are
 * reconstructed only when that layer bounds the level somewhere. `step`
 * is the seconds of the model's last step, which the precipitation rate
 * is over. A frame's `memories` are the three-hour rain, `rain`, and
 * the vertical velocity's, `vertical` ({ values, level, time }, which
 * this folds the level's into); a caller that passes none gets none of
 * the rain, vertical and upwelling fields, and changes nothing of the
 * model's.
 */
export function cpuFrameFields(model, { level = 'surface', depth = 'surface', fields = [] } = {}, { step = 0, memories = null } = {}) {
  const { mesh, core, state } = model;
  const C = mesh.nCells, E = mesh.nEdges, [pi, theta, u, , q, , iceField] = state, time = model.time;
  const want = new Set(fields), out = {}, { rain = null, radar = null, vertical = null } = memories ?? {};
  const onLand = model.geography ? model.geography.land : null;
  const sea = (source) => Float32Array.from({ length: C }, (_, i) => (onLand && onLand[i] ? NaN : source[i]));
  if (fields.some((name) => LEVEL_FIELDS.has(name))) {
    const layerWinds = new Array(core.K).fill(null);
    const layerWind = (k) => layerWinds[k] ??= cellVector(mesh, u.subarray(k * E, (k + 1) * E), new Float64Array(3 * C));
    const f = levelFields(core, pi, theta, layerWind, level, q);
    for (const [name, values] of Object.entries({ temperature: f.temperature, height: f.height, humidity: f.humidity, speed: f.speed, wind: f.vector })) if (want.has(name)) out[name] = values;
    const comfort = (fn) => Float32Array.from(f.temperature, (t, i) => fn(t - FREEZING, f.humidity[i], f.speed[i]) + FREEZING);
    if (want.has('dewPoint')) out.dewPoint = comfort(dewPoint);
    if (want.has('wetBulb')) out.wetBulb = comfort(wetBulb);
    if (want.has('misery')) out.misery = comfort(miseryIndex);
    if (vertical && want.has('vertical')) {
      const smoothed = smoothCells(mesh, verticalVelocity(mesh, core, pi, u, level, theta));
      const keep = vertical.values && vertical.level === level ? Math.exp(-Math.max(0, time - vertical.time) / VERTICAL_MEMORY) : 0;
      if (!vertical.values || vertical.values.length !== C) vertical.values = new Float32Array(C);
      for (let i = 0; i < C; i++) vertical.values[i] = keep * vertical.values[i] + (1 - keep) * smoothed[i];
      vertical.level = level; vertical.time = time;
      out.vertical = Float32Array.from(vertical.values);
    } else if (vertical) vertical.level = null;
  }
  if (want.has('ps')) out.ps = Float32Array.from(pi);
  if (want.has('mslp')) {
    out.mslp = Float32Array.from(pi);
    if (model.surfaceGeopotential) {
      const phis = model.surfaceGeopotential, { R, g, exnerLayer } = core.diagnostics, bottom = (core.K - 1) * C;
      for (let i = 0; i < C; i++) out.mslp[i] = pi[i] * Math.exp(phis[i] / (R * (theta[bottom + i] * exnerLayer[bottom + i] + 0.00325 * phis[i] / g)));
    }
  }
  if (want.has('water')) out.water = Float32Array.from({ length: C }, (_, i) => model.moist.columnWater(pi, q, i));
  if (want.has('cloud')) out.cloud = Float32Array.from({ length: C }, (_, i) => model.cloudWater(i));
  if (CLOUD_TYPES.some((name) => want.has(name))) {
    const parts = Array.from({ length: C }, (_, i) => model.cloudParts(i));
    for (const name of CLOUD_TYPES) if (want.has(name)) out[name] = Float32Array.from(parts, (part) => part[name]);
  }
  if (want.has('cloudTop') || want.has('cloudBase')) {
    const heights = model.cloudHeights();
    if (want.has('cloudTop')) out.cloudTop = heights.top;
    if (want.has('cloudBase')) out.cloudBase = heights.base;
  }
  if (rain && want.has('rain')) out.rain = Float32Array.from(rain);
  if (radar && want.has('radar')) out.radar = Float32Array.from(radar);
  if (want.has('precipType')) {
    const { K, sigmaMid, exnerLayer } = core.diagnostics;
    const t2m = model.exchange && model.exchange.temperature2m ? model.exchange.temperature2m : null;
    const outType = new Float32Array(C);
    const bot = (K - 1) * C;
    for (let i = 0; i < C; i++) {
      const tb = theta[bot + i] * exnerLayer[bot + i];
      const lowest = pi[i] * sigmaMid[K - 1];
      const rhBot = Math.min(1.5, q[bot + i] / saturationHumidity(tb, lowest));
      const t2mVal = t2m ? t2m[i] : NaN;
      const hasT2m = t2mVal > 100 && t2mVal < 400;
      const tSfc = (hasT2m ? t2mVal : tb) - FREEZING;
      const twSfc = wetBulb(tSfc, rhBot);
      let tWarmAloft = hasT2m ? tb - FREEZING : -999;
      for (let j = K - 2; j >= 0; j--) {
        if (sigmaMid[j] < 0.55) break;
        const tj = theta[j * C + i] * exnerLayer[j * C + i] - FREEZING;
        if (tj > tWarmAloft) tWarmAloft = tj;
      }
      let ptype = 0;
      if (twSfc < 1.5) {
        if (twSfc <= 0 && tWarmAloft >= 1.5) ptype = 2;
        else if (twSfc > -0.5 || tWarmAloft >= 0.5) ptype = 1;
        else ptype = 3;
      }
      outType[i] = ptype;
    }
    out.precipType = outType;
  }
  if (want.has('ice')) out.ice = Float32Array.from(iceField);
  if (want.has('concentration')) out.concentration = Float32Array.from(model.seaIce.concentration);
  if (want.has('meltPond')) {
    const pv = model.seaIce && model.seaIce.pondVol, pl = model.seaIce && model.seaIce.pondLid;
    const mp = model.seaIce && model.seaIce.pondV2 ? MELT_PONDS_V2 : MELT_PONDS;
    const pond = new Float32Array(C);
    if (pv) {
      for (let i = 0; i < C; i++) {
        if ((onLand && onLand[i]) || !(iceField[i] > 0)) continue;
        const ap = Math.min(mp.maxFraction, Math.sqrt(Math.max(0, pv[i]) / mp.aspect));
        const lid = pl ? Math.max(0, pl[i]) : 0;
        pond[i] = ap * Math.max(0, 1 - lid / mp.lidFull);
      }
    }
    out.meltPond = pond;
  }
  if (want.has('albedo')) out.albedo = Float32Array.from({ length: C }, (_, i) => model.diffuseAlbedoAt(i));
  if (want.has('shortwave')) out.shortwave = Float32Array.from(model.radiation.surfaceShortwave);
  if (want.has('longwave')) out.longwave = Float32Array.from(model.radiation.outgoing);
  if (model.land && want.has('soil')) out.soil = Float32Array.from(model.land.soil, (w, i) => w + model.land.surface[i] + (model.land.deepWater ? model.land.deepWater[i] : 0) + (model.land.canopyWater ? model.land.canopyWater[i] : 0));
  if (want.has('canopyWater')) out.canopyWater = model.land && model.land.canopyWater ? Float32Array.from(model.land.canopyWater) : new Float32Array(C);
  if (model.land && want.has('snow')) out.snow = Float32Array.from(model.land.snow);
  if (model.land && want.has('vegetation')) out.vegetation = Float32Array.from(model.land.vegetation);
  if (want.has('surfaceT')) out.surfaceT = Float32Array.from(state[3]);
  if (model.moist && model.moist.rain && step > 0 && want.has('precipitation')) out.precipitation = Float32Array.from(model.moist.rain, (r) => r * 86400 / step);
  if (want.has('latentHeat')) out.latentHeat = Float32Array.from(model.radiation.evaporation, (e) => LATENT_HEAT * e);
  if (want.has('sensibleHeat')) out.sensibleHeat = Float32Array.from(model.radiation.sensibleHeat);
  if (want.has('t2m')) out.t2m = model.exchange && model.exchange.temperature2m ? Float32Array.from(model.exchange.temperature2m) : new Float32Array(C).fill(NaN);
  if (model.surface && model.surface.stress && (want.has('zonalStress') || want.has('meridionalStress'))) {
    const stress = cellVector(mesh, model.surface.stress(state, new Float64Array(E))), { latCell, lonCell } = mesh;
    if (want.has('zonalStress')) out.zonalStress = Float32Array.from({ length: C }, (_, i) => -Math.sin(lonCell[i]) * stress[3 * i] + Math.cos(lonCell[i]) * stress[3 * i + 1]);
    if (want.has('meridionalStress')) out.meridionalStress = Float32Array.from({ length: C }, (_, i) => { const s = Math.sin(latCell[i]); return -s * Math.cos(lonCell[i]) * stress[3 * i] - s * Math.sin(lonCell[i]) * stress[3 * i + 1] + Math.cos(latCell[i]) * stress[3 * i + 2]; });
  }
  const aerNames = ['dust', 'seaSalt', 'smoke', 'dms', 'aerosol', 'inp', 'ccn', 'dropletRadius'];
  if (aerNames.some((name) => want.has(name))) {
    if (model.aerosol && model.aerosol.fields) {
      if (model.aerosol.update) model.aerosol.update(time);
      const f = model.aerosol.fields;
      const iceSheet = model.geography ? model.geography.iceSheet : null;
      const land = onLand ? Uint8Array.from({ length: C }, (_, i) => (onLand[i] && !(iceSheet && iceSheet[i]) ? 1 : 0)) : null;
      const parts = aerosolComponents(
        f.subarray(AEROSOL_FIELD.fineDepth * C, (AEROSOL_FIELD.fineDepth + 1) * C),
        f.subarray(AEROSOL_FIELD.coarseDepth * C, (AEROSOL_FIELD.coarseDepth + 1) * C),
        f.subarray(AEROSOL_FIELD.coarseAbsorption * C, (AEROSOL_FIELD.coarseAbsorption + 1) * C),
        C,
        f.subarray(AEROSOL_FIELD.fineAbsorption * C, (AEROSOL_FIELD.fineAbsorption + 1) * C),
        { phaseScale: model.aerosol.prognostic ? PROGNOSTIC_PHASE_SCALE : AEROSOL_PHASE_SCALE, land, seaBase: model.radiation ? model.radiation.seaDropletRadius : undefined, dms: model.aerosol.dmsDepth ?? null, dmsTwomey: !!model.radiation?.dmsTwomey },
      );
      for (const name of aerNames) if (want.has(name)) out[name] = parts[name];
    } else {
      for (const name of aerNames) if (want.has(name)) out[name] = name === 'dropletRadius' ? new Float32Array(C).fill(NaN) : new Float32Array(C);
    }
  }
  if (want.has('riverDischarge')) {
    out.riverDischarge = model.ocean && model.ocean.riverDischarge ? Float32Array.from(model.ocean.riverDischarge) : new Float32Array(C);
  }
  if (want.has('groundwater')) {
    const field = new Float32Array(C).fill(NaN);
    if (model.ocean && model.ocean.riverGroundwater) {
      const gw = model.ocean.riverGroundwater, land = model.geography?.land, area = model.mesh.areaCell;
      for (let i = 0; i < C; i++) if (!land || land[i]) field[i] = gw[i] * 1000 / area[i];
    }
    out.groundwater = field;
  }
  const ocean = model.oceanFields && fields.some((name) => OCEAN_FIELDS.has(name)) ? model.oceanFields(depth === 'surface' ? 0 : Number(depth), depth === 'surface' ? SURFACE_UPWELLING_DEPTH : Number(depth)) : null;
  if (ocean) {
    for (const [name, values] of Object.entries({ sst: ocean.temperature, sss: ocean.surfaceSalinity, layerDepth: ocean.h1, thermocline: ocean.thermoclineDepth, ssh: ocean.eta, current: ocean.speed, upwelling: ocean.upwelling })) if (want.has(name) && (name !== 'upwelling' || memories)) out[name] = sea(values);
    if (want.has('chlorophyll')) out.chlorophyll = ocean.chlorophyll ? sea(ocean.chlorophyll) : new Float32Array(C).fill(NaN);
    if (want.has('nutrients')) out.nutrients = ocean.nutrients ? sea(ocean.nutrients) : new Float32Array(C).fill(NaN);
    if (want.has('currents')) {
      const vector = ocean.current;
      if (onLand) for (let i = 0; i < C; i++) if (onLand[i]) vector.fill(0, 3 * i, 3 * i + 3);
      out.currents = Float32Array.from(vector);
    }
  }
  return out;
}
