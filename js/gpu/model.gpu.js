import { buildMesh } from '../mesh.module.js';
import { createEnergyRecord } from '../physics/energyRecord.module.js';
import { createSigmaCore, sigmaInterfaces, sigmaGridName, DIVERGENCE_DAMPING, GRAVITY, dynamicsOptions } from '../dynamics/sigmaCore.module.js';
import { createSeaIce, SNOW_AGEING, iceExchangeOptions, DEFAULT_ICE_EXCHANGE } from '../physics/ice.module.js';
import { createPrognosticAerosol } from '../physics/prognosticAerosol.module.js';
import { AEROSOL_FIELDS } from '../aerosol.module.js';
import { createSurface, relativeWindOf, SEA_DRAG, LAND_DRAG, TOP_DRAG } from '../physics/surface.module.js';
import { spongeRates, spongeSigmaFor, SPONGE, lidFrictionRates, lidFrictionFor } from '../dynamics/sponge.module.js';
import { createRadiation, memoryLimitMismatch } from '../physics/radiation.module.js';
import { createMoistPhysics } from '../physics/moist.module.js';
import { LATENT_HEAT } from '../physics/moist.module.js';
import { SIDEREAL_DAY, orographyFields, dragConstants } from '../model.module.js';
import { createGpuCore, GOAL_SLOTS } from './core.gpu.js';
import { createLayeredOcean, oceanStateLength, OCEAN_DEFAULTS } from './layeredOcean.gpu.js';
import { oceanPacking } from './oceanPacking.gpu.js';
import { createGeography, surfaceGeopotential, terrainOptions, geographyRecordOf } from '../geography.module.js';
import { readRanges } from './device.module.js';
import { RAIN_MEMORY, VERTICAL_MEMORY, SURFACE_UPWELLING_DEPTH, OCEAN_FIELDS } from '../frames.module.js';
import { createLandSurface, soilColumn, SOIL_CARBON } from '../physics/land.module.js';
import { loadClimatology } from '../ocean/climatology.module.js';
import { createSurfaceExchange, exchangeMode, exchangeOptions } from '../physics/exchange.module.js';
import { skinOptions, skinRequiresRoughness } from '../physics/skin.module.js';
import { JERLOV } from '../ocean/layered.module.js';
import { createLake, lakeWater, lakeModelOf } from '../physics/lake.module.js';
import { lakeUpload, lakeDownload, LAKE_SLOTS } from './lake.gpu.js';
import { COUPLED_ICE_DRIFT, iceDriftMoves } from '../ocean/iceDrift.module.js';
import { createGpuCrossSection } from './crossSection.gpu.js';
import { refuseBorrowedOptions, DIAGNOSE_FIRST } from '../physics/boundaryLayer.module.js';

export const VEGETATION_OPTIONS = ['soilGoal', 'soilGoalTime', 'vegetation', 'bareAlbedo', 'vegetatedAlbedo', 'soilDarkening', 'wetSoilAlbedo', 'darkeningWetness', 'rootZoneCapacity', 'dryWetness', 'wetWetness', 'growthTime', 'declineTime', 'snowDeclineTime', 'snowHold', 'oldSnowAlbedo', 'snowMasking', 'forestSnowAlbedo', 'closedCanopy', 'canopyMemory', 'treeline', 'seasonThreshold', 'minimumSeason', 'treelineWarmth', 'seasonMemory', 'treeGrowthTime', 'treeDeclineTime', 'surfaceCapacity', 'percolationTime', 'stomatalResistance', 'forestResistance', 'grassResistance', 'canopyInterception', 'growthColdest', 'growthWarmest', 'iceSheetAlbedo', 'iceSheetBalance', 'snowCap', 'bareIceAlbedo', 'treeMoisture', 'moistureMemory', 'forestAridity', 'grassland', 'forestAlbedo', 'grassAlbedo', 'grassSnowDarkening', 'coverGoal', 'deepCapacity', ...Object.keys(SOIL_CARBON)];
const AGEING_OPTIONS = ['snowAgeing', ...Object.keys(SNOW_AGEING)];

/*
 * The whole model on the GPU behind the CPU model's interface: `state`,
 * `seaIce.concentration` and the deck's carried state — the running-mean
 * subsidence, inversion height and gate `radiation.mlmSubsidence`,
 * `mlmHeight` and `mlmGate` — the boundary layer's depth
 * `boundaryLayer.depth` (the height of its top, which the next step's
 * physics reads before it diagnoses its own) with the moist scheme's
 * mixing top, regime and surface buoyancy flux `boundaryLayer.mixingTop`,
 * `regime` and `buoyancyFlux` (the radiation's variance cover reads the
 * flux of the step before), the lowest layer's wind speed
 * `surface.windSpeed`, the evaporation `radiation.evaporation`, the
 * surface layer's C_H and gusty wind `exchange.heat` and `exchange.wind`
 * (the land's surface humidity reads both) and the
 * shallow cumulus `moist.cumulusCover` and `moist.cumulusWater` (the
 * layers from `moist.cumulusK0` down) that the next step reads before it
 * diagnoses its own, the per-cell convective and
 * large-scale rain `moist.convectiveRain` and `moist.largeScaleRain`
 * (and the fog's part of the latter, `moist.fogRain`, which a load
 * leaves at 0 on the device), the means in mm/d that each diagnostics frame takes over the interval
 * since the frame before, and the per-cell absorbed sunlight, outgoing
 * longwave and planetary albedo `radiation.meanAbsorbedSolar`,
 * `meanOutgoingLongwave` and `meanPlanetaryAlbedo` (with clearSkyPass
 * also the cloud effects `meanShortwaveCloudEffect` and
 * `meanLongwaveCloudEffect`), the means each
 * diagnostics frame takes over the steps since the frame before, hold
 * double-precision mirrors that only
 * `sync` refreshes from the device and `load` sends to it (the land's
 * soil, snow, snow albedo, vegetation, tree cover, season and moisture
 * means and topsoil carbon and its record only
 * `land.serialize` and `land.jump`, its runoff when the
 * diagnostics are taken), `step` only queues work, `beginFrame`
 * computes the page's fields and the diagnostics on the device, and
 * `ocean` carries the same initialize/load/serialize contract (starting
 * from a climatology, initialize also sends the device the sea-surface
 * temperature it sets).
 */
export async function createGpuModel(gridOrMesh, {
  radius, nu4Hours = 3, divergenceDamping = DIVERGENCE_DAMPING, dynamics = {}, radiation = {}, ice = {}, moist = {}, boundaryLayer = {}, ocean: oceanOptions = {}, surface = {},
  topography = null, geography: geographyOptions = {}, land: landOptions = {}, lake: lakeOptions = {}, terrain = true, orography: orographyOptions = {}, subgrid: givenSubgrid = undefined, levels = sigmaInterfaces(), gravityWaves = {}, dragEvery = 1,
} = {}) {
  if (oceanOptions !== false && oceanOptions.gustiness !== undefined) throw new Error('ocean.gustiness is not an option: the ocean and the ice drift take surface.gustiness');
  if (boundaryLayer === false) throw new Error('createGpuModel runs no model without the boundary layer: boundaryLayer is false');
  if (moist === false) throw new Error('createGpuModel runs no model without moisture: moist is false');
  if (radiation.cloudPhase === 'memory' && memoryLimitMismatch(radiation, moist)) throw new Error(`radiation.cloudPhase 'memory' needs the same ${memoryLimitMismatch(radiation, moist)} in radiation and moist: the stored share is the moist physics' and the optics' ramp must be its own`);
  const mesh = gridOrMesh.nCells ? gridOrMesh : buildMesh(gridOrMesh, { radius, omega: 2 * Math.PI / SIDEREAL_DAY });
  const geography = topography ? createGeography(mesh, topography, geographyOptions) : null;
  const phis = geography && terrain ? surfaceGeopotential(mesh, geography, terrainOptions(terrain)) : null;
  const lakeCpu = geography && lakeModelOf(geography, lakeOptions) !== 'off' ? createLake(mesh, geography, lakeOptions) : null;
  const mode = exchangeMode(surface, landOptions);
  const implicitDrag = mode === 'roughness' && surface.implicitDrag !== false, skinSet = skinOptions(surface, mode), skinOn = skinSet.warmLayer || skinSet.coolSkin;
  skinRequiresRoughness(skinSet, mode);
  const subgrid = geography && orographyOptions !== false ? orographyFields(mesh, topography, geography, phis, givenSubgrid, GRAVITY, terrain) : null;
  const { formDrag: formDragOptions = {}, ...dragOptions } = orographyOptions || {};
  const orography = subgrid ? dragConstants(subgrid, dragOptions) : dragOptions;
  const formDrag = subgrid && subgrid.filtered && formDragOptions !== false ? formDragOptions : false;
  let spacing = 0;
  for (let e = 0; e < mesh.nEdges; e++) spacing += mesh.dcEdge[e];
  spacing /= mesh.nEdges;
  const nu4 = Math.pow(spacing / Math.PI, 4) / (nu4Hours * 3600);
  const core = createSigmaCore(mesh, { levels, surfaceGeopotential: phis });
  const { K, C, E } = core.diagnostics;
  const exchange = geography || mode === 'roughness' ? createSurfaceExchange(mesh, core, { ...surface, geography, mode, seaDrag: surface.dragCoefficient ?? SEA_DRAG, landDrag: landOptions.dragCoefficient ?? LAND_DRAG }) : null;
  const ageingOf = (options, key) => options[key] ?? (key === 'snowAgeing' ? true : SNOW_AGEING[key]);
  if (geography) for (const key of AGEING_OPTIONS) if (ageingOf(ice, key) !== ageingOf(landOptions, key)) throw new Error(`the GPU's land and sea ice share ${key}: ${ageingOf(landOptions, key)} on the land, ${ageingOf(ice, key)} on the ice`);
  if (geography && landOptions.latentHeatFusion !== undefined && landOptions.latentHeatFusion !== (ice.latentHeatFusion ?? 3.34e5)) throw new Error(`the GPU's land and sea ice share latentHeatFusion: ${landOptions.latentHeatFusion} on the land, ${ice.latentHeatFusion ?? 3.34e5} on the ice`);
  refuseBorrowedOptions(boundaryLayer);
  const oceanExchange = oceanOptions !== false ? { ...OCEAN_DEFAULTS, ...oceanOptions }.iceExchange : undefined;
  if (oceanExchange !== undefined && ice.iceExchange !== undefined && iceExchangeOptions(ice.iceExchange).mode !== iceExchangeOptions(oceanExchange).mode) throw new Error(`the ocean's iceExchange is ${iceExchangeOptions(oceanExchange).mode} and the sea ice's is ${iceExchangeOptions(ice.iceExchange).mode}`);
  const physics = {
    ...radiation, ...ice, ...moist, ...boundaryLayer,
    ...Object.fromEntries(AGEING_OPTIONS.map((key) => [key, ageingOf(geography ? landOptions : ice, key)])),
    orography: subgrid ? orography : false, formDrag, dragEvery, surfaceExchange: mode, implicitDrag, relativeWind: relativeWindOf(surface, implicitDrag), virtualDensity: surface.virtualDensity !== false, exchangeOptions: exchangeOptions(surface),
    penetration: oceanOptions !== false && !!{ ...OCEAN_DEFAULTS, ...oceanOptions }.penetration,
    oceanBiology: oceanOptions !== false && !!{ ...OCEAN_DEFAULTS, ...oceanOptions }.biology,
    keepSmallIce: ice.keepSmallIce ?? (oceanOptions !== false && iceDriftMoves({ iceDrift: COUPLED_ICE_DRIFT, ...oceanOptions }.iceDrift)),
    iceExchange: oceanExchange ?? ice.iceExchange ?? DEFAULT_ICE_EXCHANGE,
    ...skinSet, skinLight: JERLOV[(oceanOptions !== false && { ...OCEAN_DEFAULTS, ...oceanOptions }.penetration) || 'IB'],
    landed: !!geography, soilColumn: geography ? soilColumn(landOptions) : null, landHeatCapacity: landOptions.heatCapacity ?? 1e6, bucketCapacity: landOptions.bucketCapacity ?? 150, wetnessThreshold: landOptions.wetnessThreshold ?? 0.75,
    landAlbedo: landOptions.albedo ?? 0.2, snowAlbedo: landOptions.snowAlbedo ?? 0.55, fullSnow: landOptions.fullSnow ?? 20,
    ...Object.fromEntries(VEGETATION_OPTIONS.filter((key) => landOptions[key] !== undefined).map((key) => [key, landOptions[key]])),
  };
  const sponge = spongeRates(core.sigmaMid, surface.spongeSigma ?? spongeSigmaFor(sigmaGridName(levels)), surface.spongeDays ?? SPONGE.days);
  const lidFriction = lidFrictionRates(levels, surface.lidFriction === undefined ? lidFrictionFor(sigmaGridName(levels)) : surface.lidFriction);
  const oceanGeography = lakeCpu ? lakeWater(mesh, geography) : geography;
  const packing = oceanOptions === false ? null : oceanPacking(mesh, oceanGeography, { packed: oceanOptions.packed !== false });
  const gpu = await createGpuCore(mesh, { levels, nu4, nu4Theta: nu4, divergenceDamping, ...dynamicsOptions(dynamics), physics, gustiness: surface.gustiness ?? 3, topSigma: surface.topSigma ?? TOP_DRAG.sigma, topDragDays: surface.topDragDays ?? TOP_DRAG.days, spongeRates: sponge, spongeMeanRates: lidFriction, gravityWaves, surfaceGeopotential: phis, registerLength: packing ? oceanStateLength(packing.C, packing.E, oceanOptions) : 0, lake: !!lakeCpu });
  const oceanlessCells = oceanOptions === false ? ice.oceanCells ?? new Uint8Array(mesh.nCells) : null;
  const seaIce = createSeaIce(mesh, { keepSmallIce: physics.keepSmallIce, ...ice, ...(oceanlessCells ? { oceanCells: oceanlessCells } : {}), iceExchange: physics.iceExchange });
  const radiationCpu = createRadiation(mesh, core, { surfaceLayer: mode === 'roughness', virtualDensity: physics.virtualDensity, ...(surface.gustiness !== undefined && !(exchange && exchange.gusty) ? { gustiness: surface.gustiness } : {}), ...radiation, radiationEvery: 1 });
  const surfaceCpu = createSurface(mesh, core, { topSigma: TOP_DRAG.sigma, topDragDays: TOP_DRAG.days, virtualDensity: physics.virtualDensity, ...surface });
  const seaFlow = physics.relativeWind ? new Float64Array(mesh.nEdges) : null;
  const moistCpu = createMoistPhysics(mesh, core, { virtualDensity: physics.virtualDensity, ...(radiationCpu.aerosolFields ? { aerosolFields: radiationCpu.aerosolFields, aerosolPrognostic: physics.aerosol === 'prognostic' } : {}), ...Object.fromEntries(['liquidTemperature', 'iceTemperature', 'phaseExponent', 'aerosolPhase'].filter((key) => physics[key] !== undefined).map((key) => [key, physics[key]])), ...moist, stabilityLayer: radiationCpu.stabilityLayer });
  if (moistCpu.cloudIceShare) radiationCpu.useCloudIce(moistCpu.cloudIceShare);
  const gpuOcean = oceanOptions === false ? null : createLayeredOcean(gpu, { iceDrift: COUPLED_ICE_DRIFT, gustiness: surface.gustiness ?? 3, ...oceanOptions, climatology: await loadClimatology(oceanOptions.climatology ?? null), geography: oceanGeography, packing, registers: { T: gpu.buffers.T, K1: gpu.buffers.K1, K2: gpu.buffers.K2, K3: gpu.buffers.K3, K4: gpu.buffers.K4 } });
  if (gpuOcean) gpuOcean.useSeaIce(seaIce.concentration);
  const landCpu = geography ? createLandSurface(mesh, geography, landOptions) : null;
  if (landCpu) gpu.hooks.landWeights = landCpu.weights;
  let oceanCounter = 0;
  if (gpuOcean) gpu.hooks.beforePhysics = async (dt) => {
    gpuOcean.accumulateFreshwater(dt);
    if (++oceanCounter % gpuOcean.everySteps !== 0) return;
    await gpuOcean.advanceCoupled(gpuOcean.everySteps * dt, model.time + dt);
  };
  const lengths = [C, K * C, K * E, C, K * C, K * C, C];
  const state = lengths.map((n) => new Float64Array(n));
  let changes = 1, mirrored = 0, reading = null, lastFrameTime = 0, lastFrameStep = 0;

  const skin = skinOn ? {
    on: true, options: skinSet, warm: new Float64Array(C), cool: new Float64Array(C),
    load(saved) {
      skin.warm.fill(0); skin.cool.fill(0);
      if (saved && saved.warmLayer && saved.warmLayer.length === C) skin.warm.set(saved.warmLayer);
      if (saved && saved.coolSkin && saved.coolSkin.length === C) skin.cool.set(saved.coolSkin);
    },
    serialize() { return { warmLayer: Float64Array.from(skin.warm), coolSkin: Float64Array.from(skin.cool) }; },
  } : null;
  const model = { skin, mesh, core, seaIce, radiation: radiationCpu, surface: surfaceCpu, geography, geographyRecord: geographyRecordOf(topography, geographyOptions), subgridOrography: subgrid, exchange, surfaceGeopotential: phis, seaFlow, state, time: 0, energyRecord: createEnergyRecord(), physics: true, moistOn: true, gpu, engine: 'gpu', get oceanCounter() { return oceanCounter; } };
  const cumulusLength = gpu.layout.PH.CUWATER - gpu.layout.PH.CUCOVER;
  model.moist = { columnWater: moistCpu.columnWater, latentHeat: LATENT_HEAT, budget: moistCpu.budget, convectiveRain: moistCpu.convectiveRain, largeScaleRain: moistCpu.largeScaleRain, fogRain: moistCpu.fogRain, cumulusK0: K - cumulusLength / C, cumulusCover: new Float64Array(cumulusLength), cumulusWater: new Float64Array(cumulusLength), subcloudVirtual: new Float64Array(gpu.physics.subcloudLayers * C), cloudIceShare: moistCpu.cloudIceShare, liquidTemperature: moistCpu.liquidTemperature, iceTemperature: moistCpu.iceTemperature, phaseExponent: moistCpu.phaseExponent };
  const prognosticAerosol = gpu.physics.aerosol === 'prognostic' ? createPrognosticAerosol(mesh, core, { ...(gpu.physics.prognosticAerosol || {}), marineDms: !!gpu.physics.marineDms, aridAerosolFix: !!gpu.physics.aridAerosolFix }) : null;
  model.aerosol = prognosticAerosol ?? gpu.aerosol;
  model.boundaryLayer = { depth: new Float64Array(C), mixingTop: new Float64Array(C), regime: new Float64Array(C), buoyancyFlux: new Float64Array(C), diagnoseFirst: physics.diagnoseFirst ?? DIAGNOSE_FIRST, momentumPrandtl: physics.momentumPrandtl ?? false };
  model.oceanEngine = gpuOcean;
  model.cadence = { radiationEvery: gpu.physics.radiationEvery, dragEvery: gpu.physics.dragEvery, oceanEvery: gpuOcean ? gpuOcean.everySteps : 1 };
  const freshwater = [['rain', 'RAIN', 'RAINSEEN'], ['runoff', 'RUNOFF', 'RUNOFFSEEN'], ['discharge', 'DISCHARGE', 'DISCHARGESEEN']];
  const lakePending = lakeCpu ? gpu.layout.PH.LAKE + LAKE_SLOTS.indexOf('pending') * C : null;
  model.readFreshwater = async () => {
    const totals = await readRanges(gpu.device, gpu.buffers.PH, [...freshwater.map(([, key]) => gpu.layout.PH[key]), ...(lakeCpu ? [lakePending] : [])].map((offset) => ({ offset, length: C })));
    const seen = gpuOcean ? await Promise.all(freshwater.map(([, , section]) => gpuOcean.readSection(section))) : null;
    return Object.fromEntries([...freshwater.flatMap(([name], n) => [[`${name}Total`, Float64Array.from(totals[n])], ...(seen ? [[`${name}Seen`, Float64Array.from(seen[n])]] : [])]), ...(lakeCpu ? [['lakePending', Float64Array.from(totals[freshwater.length])]] : [])]);
  };
  model.writeFreshwater = (saved) => {
    for (const [name, key, section] of freshwater) {
      const total = saved[`${name}Total`], seen = saved[`${name}Seen`];
      if (total && total.length === C) gpu.device.queue.writeBuffer(gpu.buffers.PH, 4 * gpu.layout.PH[key], Float32Array.from(total));
      if (gpuOcean && seen && seen.length === C) gpuOcean.putSection(section, seen);
    }
    if (gpuOcean && !(saved.rainTotal && saved.rainTotal.length === C) && saved.rainStep && saved.rainStep.length === C) {
      gpu.device.queue.writeBuffer(gpu.buffers.PH, 4 * gpu.layout.PH.RAIN, new Float32Array(C));
      gpuOcean.putSection('RAINSEEN', Float64Array.from(saved.rainStep, (rain) => -rain));
    }
    const owed = saved.lakePending && saved.lakePending.length === C ? saved.lakePending : saved.lakePassed && saved.lakePassed.length === C && saved.lakeSeen && saved.lakeSeen.length === C ? Float64Array.from(saved.lakePassed, (passed, i) => passed - saved.lakeSeen[i]) : null;
    if (lakeCpu && owed) gpu.device.queue.writeBuffer(gpu.buffers.PH, 4 * lakePending, Float32Array.from(owed));
  };

  function pushState(ocean) {
    gpu.upload(state);
    gpu.uploadPhysics({ ...(gpuOcean ? {} : { oceanCells: Float32Array.from(oceanlessCells ?? new Uint8Array(mesh.nCells)) }), orography: subgrid, wind: exchange ? exchange.wind : null, land: geography ? Float32Array.from(geography.land, (l, i) => (l ? (geography.iceSheet && geography.iceSheet[i] ? 2 : 1) : lakeCpu && lakeCpu.isLake[i] ? -1 : 0)) : null, drag: exchange ? exchange.drag : null, heat: exchange && !exchange.fixed ? exchange.heat : null, reference: exchange && !exchange.fixed ? exchange.reference : null, treeCover: geography ? geography.treeCover ?? null : null, wetnessMonthly: geography ? geography.wetnessMonthly ?? null : null, greenMax: geography ? geography.greenMax ?? null : null, soil: landCpu ? landCpu.soil : null, snow: landCpu ? landCpu.snow : seaIce.snow, vegetation: landCpu ? landCpu.vegetation : null, snowAlbedo: landCpu ? landCpu.snowAlbedo : seaIce.snowAlbedo, canopy: landCpu ? landCpu.canopy : null, seasonLength: landCpu ? landCpu.seasonLength : null, seasonWarmth: landCpu ? landCpu.seasonWarmth : null, rainMean: landCpu ? landCpu.rainMean : null, demandMean: landCpu ? landCpu.demandMean : null, soilCarbon: landCpu ? landCpu.soilCarbon : null, litterMean: landCpu ? landCpu.litterMean : null, decayMean: landCpu ? landCpu.decayMean : null, snowFreeCover: landCpu ? landCpu.snowFreeCover : null, surface: landCpu ? landCpu.surface : null, concentration: seaIce.concentration, brine: seaIce.brine, pondVol: seaIce.pondVol, pondLid: seaIce.pondLid, catArea: seaIce.catArea, catVol: seaIce.catVol, catSnow: seaIce.catSnow, catSkin: seaIce.catSkin, mlmSubsidence: radiationCpu.mlmSubsidence, mlmHeight: radiationCpu.mlmHeight, mlmGate: radiationCpu.mlmGate, convectiveRain: model.moist.convectiveRain, largeScaleRain: model.moist.largeScaleRain, meanAbsorbedSolar: radiationCpu.meanAbsorbedSolar, meanOutgoingLongwave: radiationCpu.meanOutgoingLongwave, meanPlanetaryAlbedo: radiationCpu.meanPlanetaryAlbedo, meanShortwaveCloudEffect: radiationCpu.meanShortwaveCloudEffect, meanLongwaveCloudEffect: radiationCpu.meanLongwaveCloudEffect, boundaryDepth: model.boundaryLayer.depth, mixingTop: model.boundaryLayer.mixingTop, regime: model.boundaryLayer.regime, buoyancyFlux: model.boundaryLayer.buoyancyFlux, seaFlow, evaporation: radiationCpu.evaporation, cumulusCover: model.moist.cumulusCover, cumulusWater: model.moist.cumulusWater, subcloudVirtual: model.moist.subcloudVirtual, cloudIceShare: model.moist.cloudIceShare, ...(skin ? { warmLayer: skin.warm, coolSkin: skin.cool } : {}), ...(landCpu && landCpu.layered ? { soilDeep: landCpu.deep } : {}), ...(landCpu && landCpu.deepWater ? { deepWater: landCpu.deepWater } : {}), ...(landCpu && landCpu.canopyWater ? { canopyWater: landCpu.canopyWater } : {}), ...(prognosticAerosol ? { prognosticDust: prognosticAerosol.dust, prognosticSalt: prognosticAerosol.salt, prognosticBio: prognosticAerosol.bio, prognosticSmoke: prognosticAerosol.smoke, ...(prognosticAerosol.dms ? { prognosticDms: prognosticAerosol.dms, dmsDepth: prognosticAerosol.dmsDepth } : {}), aerosolFields: prognosticAerosol.fields } : {}) });
    gpu.setWindSpeed(surfaceCpu.windSpeed);
    if (lakeCpu) pushLake();
    gpu.clearFrame();
    if (gpuOcean && ocean) gpuOcean.initialize(state[3], state[6], { climatology: null });
    lastFrameTime = model.time;
    lastFrameStep = gpu.stepCount;
    mirrored = ++changes;
  }
  /*
   * With `ocean` false the ocean on the device is left for the caller to
   * fill by ocean.load or ocean.initialize, which must follow before a step.
   */
  model.load = function load({ ocean = true } = {}) { pushState(ocean); };

  /*
   * Every read is queued at the call, so steps queued behind it leave what
   * it reads unchanged: the mirrors take the device as it stood then,
   * unless a read queued later has landed first.
   */
  function sync() {
    if (mirrored === changes) return Promise.resolve();
    if (!reading || reading.at !== changes) reading = { at: changes, done: mirror(changes, [gpu.download(), readRanges(gpu.device, gpu.buffers.PH, [...['CONC', 'MLMSUB', 'MLMH', 'MLMGATE', 'CONVMEAN', 'CONDMEAN', 'ASRMEAN', 'OLRMEAN', 'ALBMEAN', 'SWCREMEAN', 'LWCREMEAN', 'DEPTH', 'MIXTOP', 'REGIME', 'BUOY', 'EVAP', 'FOGMEAN'].map((name) => ({ offset: gpu.layout.PH[name], length: C })), ...['CUCOVER', 'CUWATER'].map((name) => ({ offset: gpu.layout.PH[name], length: cumulusLength })), { offset: gpu.layout.PH.SUBTV, length: model.moist.subcloudVirtual.length }, ...(model.moist.cloudIceShare ? [{ offset: gpu.layout.PH.CICE, length: model.moist.cloudIceShare.length }] : [])]), readRanges(gpu.device, gpu.buffers.D, [{ offset: gpu.layout.D.WIND, length: C }]), exchange ? readRanges(gpu.device, gpu.buffers.PH, ['HEATX', 'XWIND'].map((name) => ({ offset: gpu.layout.PH[name], length: C }))) : null, skin ? readRanges(gpu.device, gpu.buffers.PH, ['WARM', 'COOL'].map((name) => ({ offset: gpu.layout.PH[name], length: C }))) : null, seaFlow ? readRanges(gpu.device, gpu.buffers.PH, [{ offset: gpu.layout.PH.UO, length: seaFlow.length }]) : null, seaIce.brine ? readRanges(gpu.device, gpu.buffers.PH, [{ offset: gpu.layout.PH.BRINE, length: C }]) : null, prognosticAerosol ? readRanges(gpu.device, gpu.buffers.PH, [{ offset: gpu.layout.PH.DUST, length: K * C }, { offset: gpu.layout.PH.SALT, length: K * C }, { offset: gpu.layout.PH.BIO, length: K * C }, { offset: gpu.layout.PH.SMOKE, length: K * C }, { offset: gpu.layout.PH.AER, length: AEROSOL_FIELDS * C }, ...(prognosticAerosol.dms ? [{ offset: gpu.layout.PH.DMS, length: K * C }, { offset: gpu.layout.PH.DMSTAU, length: C }] : [])]) : null, seaIce.pondVol ? readRanges(gpu.device, gpu.buffers.PH, [{ offset: gpu.layout.PH.PONDV, length: C }, { offset: gpu.layout.PH.PONDL, length: C }]) : null, seaIce.catArea ? readRanges(gpu.device, gpu.buffers.PH, ['CATA', 'CATV', 'CATS', 'CATT'].map((name) => ({ offset: gpu.layout.PH[name], length: seaIce.categories * C }))) : null]) };
    return reading.done;
  }
  async function mirror(at, reads) {
    const [arrays, [concentration, mean, height, gate, convective, largeScale, absorbed, outgoing, albedo, shortwaveEffect, longwaveEffect, depth, mixingTop, regime, buoyancy, evaporation, fog, cumulusCover, cumulusWater, subcloudVirtual, cloudIce], [windSpeed], exchanged, skinned, flowed, brined, aerosoled, ponded, catted] = await Promise.all(reads);
    if (at <= mirrored) return;
    if (skinned) { skin.warm.set(skinned[0]); skin.cool.set(skinned[1]); }
    if (flowed) seaFlow.set(flowed[0]);
    if (aerosoled && prognosticAerosol) { prognosticAerosol.dust.set(aerosoled[0]); prognosticAerosol.salt.set(aerosoled[1]); prognosticAerosol.bio.set(aerosoled[2]); prognosticAerosol.smoke.set(aerosoled[3]); prognosticAerosol.fields.set(aerosoled[4]); if (prognosticAerosol.dms) { prognosticAerosol.dms.set(aerosoled[5]); prognosticAerosol.dmsDepth.set(aerosoled[6]); } }
    if (exchanged) {
      if (!exchange.fixed) exchange.heat.set(exchanged[0]);
      exchange.wind.set(exchanged[1]);
    }
    arrays.forEach((a, i) => state[i].set(a));
    seaIce.concentration.set(concentration);
    if (brined) seaIce.brine.set(brined[0]);
    if (ponded) { seaIce.pondVol.set(ponded[0]); seaIce.pondLid.set(ponded[1]); }
    if (catted) { seaIce.catArea.set(catted[0]); seaIce.catVol.set(catted[1]); seaIce.catSnow.set(catted[2]); seaIce.catSkin.set(catted[3]); }
    radiationCpu.mlmSubsidence.set(mean);
    radiationCpu.mlmHeight.set(height);
    radiationCpu.mlmGate.set(gate);
    model.moist.convectiveRain.set(convective);
    model.moist.largeScaleRain.set(largeScale);
    model.moist.fogRain.set(fog);
    radiationCpu.meanAbsorbedSolar.set(absorbed);
    radiationCpu.meanOutgoingLongwave.set(outgoing);
    radiationCpu.meanPlanetaryAlbedo.set(albedo);
    radiationCpu.meanShortwaveCloudEffect.set(shortwaveEffect);
    radiationCpu.meanLongwaveCloudEffect.set(longwaveEffect);
    model.boundaryLayer.depth.set(depth);
    model.boundaryLayer.mixingTop.set(mixingTop);
    model.boundaryLayer.regime.set(regime);
    model.boundaryLayer.buoyancyFlux.set(buoyancy);
    radiationCpu.evaporation.set(evaporation);
    model.moist.cumulusCover.set(cumulusCover);
    model.moist.subcloudVirtual.set(subcloudVirtual);
    if (cloudIce) model.moist.cloudIceShare.set(cloudIce);
    model.moist.cumulusWater.set(cumulusWater);
    surfaceCpu.windSpeed.set(windSpeed);
    mirrored = at;
  }
  model.sync = sync;

  model.step = async function step(dt) {
    await gpu.stepModel(dt, model.time);
    landCpu?.setTime(model.time);
    landCpu?.advance(dt);
    model.time += dt;
    changes++;
  };
  /*
   * `count` steps recorded exactly as `step` queues them, submitted
   * together (see `batched` in core.gpu.js) and waited for once; resolves
   * to the number of submissions. `afterStep` runs after each step's
   * recording, and whatever it records through the core lands after that
   * step in the same submission. The mirrors stay lazy, as after `step`.
   * With `wait` false it resolves once the batch is submitted, as `step`
   * does, and `settle` or `settleBehind` waits for it.
   */
  model.stepBatch = async function stepBatch(count, dt, afterStep = null, wait = true) {
    const submissions = await gpu.batched(async () => {
      for (let n = 0; n < count; n++) {
        await gpu.stepModel(dt, model.time);
        landCpu?.setTime(model.time);
        landCpu?.advance(dt);
        model.time += dt;
        if (afterStep) afterStep();
      }
    });
    changes++;
    if (wait) await gpu.device.queue.onSubmittedWorkDone();
    return submissions;
  };
  model.settle = () => gpu.device.queue.onSubmittedWorkDone();
  /*
   * Resolves once the device has finished what was queued before the
   * previous call: a host that calls it after queuing each batch of steps
   * records the next batch while the device runs this one, with at most
   * two batches queued.
   */
  let behind = Promise.resolve();
  model.settleBehind = function settleBehind() {
    const before = behind;
    behind = gpu.device.queue.onSubmittedWorkDone();
    return before;
  };
  let gpuSection = null;
  model.sampleCrossSection = (plan) => {
    if (!gpuSection) gpuSection = createGpuCrossSection(gpu, gpuOcean);
    return gpuSection.sample(plan);
  };
  model.destroy = () => {
    if (gpuSection) { gpuSection.destroy(); gpuSection = null; }
    for (const buffer of [...Object.values(gpu.buffers), ...(gpuOcean ? Object.values(gpuOcean.buffers) : [])]) buffer.destroy();
  };

  /*
   * One frame of output: the named fields (see frames.module.js) at the
   * pressure level, and the diagnostics when asked, all computed on the
   * device and read back alone. The work is queued before this returns,
   * so a caller can queue steps behind it; the promise resolves once the
   * copies land. Every frame also advances the three-hour rain and the
   * runoff tally. The diagnostics' absorbed sunlight, its part absorbed
   * in the atmosphere, outgoing longwave and planetary albedo are means
   * over the steps since the last frame (the albedo their reflected over
   * their incoming sunlight), the last step's under `instantaneous`, and
   * the last step's alone when no step came between; with clearSkyPass
   * and a step between, the clear-sky absorbed sunlight and outgoing
   * longwave and the two cloud effects are means over the same steps.
   */
  let verticalLevel = null;
  model.beginFrame = function beginFrame({ level = 'surface', depth = 'surface', fields = [], diagnostics: summarize = false } = {}) {
    if (gpuOcean) gpuOcean.accumulateFreshwater(0);
    const time = model.time, interval = time - lastFrameTime, steps = gpu.stepCount - lastFrameStep;
    lastFrameTime = time;
    lastFrameStep = gpu.stepCount;
    const vertical = fields.includes('vertical');
    const keepVertical = vertical && verticalLevel === level ? Math.exp(-Math.max(0, interval) / VERTICAL_MEMORY) : 0;
    verticalLevel = vertical ? level : null;
    const rainScale = summarize && interval > 0 ? 86400 / interval : 0, meanScale = summarize && steps > 0 ? 1 / steps : 0;
    if (rainScale || meanScale) changes++;
    const atmosphere = gpu.frame({ pressure: level === 'surface' ? 0 : 100 * level, keep: Math.exp(-Math.max(0, interval) / RAIN_MEMORY), keepVertical, fields, diagnostics: summarize, rainScale, meanScale, time });
    if (gpuOcean) { gpuOcean.forgetAccumulated('rain'); gpuOcean.forgetAccumulated('runoff'); }
    const ocean = gpuOcean ? gpuOcean.frame({ fields, diagnostics: summarize, depth: depth === 'surface' ? 0 : Number(depth), upwellingDepth: depth === 'surface' ? SURFACE_UPWELLING_DEPTH : Number(depth), time }) : null;
    return Promise.all([atmosphere, ocean]).then(([a, o]) => {
      const out = { time, level, depth, fields: { ...a.fields, ...(o ? o.fields : {}) }, diagnostics: null };
      if (!a.sums) return out;
      const s = a.sums, area = s.area;
      if (landCpu) {
        let total = 0;
        for (let i = 0; i < C; i++) { landCpu.runoff[i] += a.runoff[i]; total += mesh.areaCell[i] * a.runoff[i]; }
        landCpu.budget.runoff += total;
      }
      const instantaneous = {
        absorbedSolar: s.absorbedSolar / area, atmosphereSolar: s.atmosphereSolar / area, outgoingLongwave: s.outgoingLongwave / area,
        planetaryAlbedo: s.insolation > 0 ? s.reflectedSolar / s.insolation : 0,
      };
      out.diagnostics = {
        mass: s.mass / area, meanSurfaceT: s.surfaceT / area, piMin: s.piMin, piMax: s.piMax, maxWind: s.maxWind,
        ...(steps > 0 ? {
          absorbedSolar: s.absorbedSum / area / steps, atmosphereSolar: s.atmosphereSum / area / steps, outgoingLongwave: s.outgoingSum / area / steps,
          planetaryAlbedo: s.insolationSum > 0 ? s.reflectedSum / s.insolationSum : 0,
        } : instantaneous),
        ...(radiationCpu.clearSkyPass && steps > 0 ? {
          clearAbsorbedSolar: s.clearAbsorbedSum / area / steps, clearOutgoingLongwave: s.clearOutgoingSum / area / steps,
          shortwaveCloudEffect: (s.absorbedSum - s.clearAbsorbedSum) / area / steps, longwaveCloudEffect: (s.clearOutgoingSum - s.outgoingSum) / area / steps,
        } : {}),
        instantaneous, meanSteps: steps, sensibleHeat: s.sensibleHeat / area,
        evaporation: s.evaporation / area, latentHeat: LATENT_HEAT * s.evaporation / area,
        columnWater: s.water / area, columnCloud: s.cloud / area, precipitation: interval > 0 ? s.rain / area / interval : s.recentRain / area / RAIN_MEMORY,
        iceFraction: s.iceArea / area, iceThickness: s.iceArea > 0 ? s.iceVolume / s.iceArea : 0, surfaceAlbedo: s.albedo / area,
        ...(landCpu ? { landFraction: s.landArea / area, landMeanT: s.landArea > 0 ? s.landT / s.landArea : 0, snowFraction: s.landArea > 0 ? s.snowArea / s.landArea : 0, soilWater: s.landArea > 0 ? s.soil / s.landArea : 0, runoff: landCpu.budget.runoff / area } : {}),
        ...(o && o.diagnostics ? o.diagnostics : {}),
      };
      return out;
    });
  };
  model.diagnostics = async function diagnostics() { return (await model.beginFrame({ diagnostics: true })).diagnostics; };
  /*
   * The named fields as beginFrame gives them, read without a frame's
   * folds and clears (see `sample` in core.gpu.js), so that a host may
   * sample between frames without changing them; the rain, vertical and
   * upwelling memories are not among them. `frameFields` names the
   * fields the frames give.
   */
  model.frameFields = new Set([...gpu.frameFields, ...(gpuOcean ? OCEAN_FIELDS : [])]);
  model.sampleFrame = function sampleFrame({ level = 'surface', depth = 'surface', fields = [] } = {}) {
    const time = model.time, sea = fields.filter((name) => OCEAN_FIELDS.has(name) && name !== 'upwelling');
    const atmosphere = gpu.sample({ pressure: level === 'surface' ? 0 : 100 * level, fields, time });
    const ocean = gpuOcean && sea.length ? gpuOcean.frame({ fields: sea, depth: depth === 'surface' ? 0 : Number(depth), upwellingDepth: depth === 'surface' ? SURFACE_UPWELLING_DEPTH : Number(depth) }) : null;
    return Promise.all([atmosphere, ocean]).then(([a, o]) => ({ time, level, depth, fields: { ...a, ...(o ? o.fields : {}) } }));
  };

  model.ocean = gpuOcean ? {
    initialize(surfaceT, iceField, options) {
      const started = gpuOcean.initialize(surfaceT, iceField, options);
      if (started) gpu.uploadSurfaceTemperature(surfaceT);
      return started;
    },
    load(saved, surfaceT, iceField, concentration = null, phase = 0) { oceanCounter = phase; if (gpuOcean.upload(saved, surfaceT, iceField)) gpu.uploadSurfaceTemperature(surfaceT); },
    async serialize({ restart = false } = {}) { return { ...(await gpuOcean.serialize()), ...(await (restart ? gpuOcean.restartArrays() : gpuOcean.heldArrays())) }; },
  } : null;

  const LAND_BUFFERS = { soil: 'SOIL', snow: 'SNOW', vegetation: 'VEG', surface: 'SURF', snowAlbedo: 'SNOWALB', canopy: 'CANOPY', seasonLength: 'SEASONL', seasonWarmth: 'SEASONW', rainMean: 'RAINMEAN', demandMean: 'DEMAND', soilCarbon: 'SOILC', litterMean: 'LITTERM', decayMean: 'DECAYM', snowFreeCover: 'SNOWFREEV', iceLoss: 'ICELOSS', ...Object.fromEntries((landCpu ? landCpu.deepNames : []).map((name) => [name, name.toUpperCase()])), ...(landCpu && landCpu.deepWater ? { deepWater: 'DEEP' } : {}), ...(landCpu && landCpu.canopyWater ? { canopyWater: 'CANOPYW' } : {}), ...(landCpu && landCpu.goaled ? Object.fromEntries(GOAL_SLOTS) : {}) };
  let goalBooked = 0;
  const goalNet = () => { let total = 0; for (let i = 0; i < C; i++) total += mesh.areaCell[i] * (landCpu.goalAdded[i] - landCpu.goalRemoved[i]); return total; };
  const uploaded = () => ({ ...Object.fromEntries(Object.keys(LAND_BUFFERS).map((name) => [name, landCpu[name]])), ...(landCpu.layered ? { soilDeep: landCpu.deep } : {}) });
  async function pullLand() {
    const fields = await readRanges(gpu.device, gpu.buffers.PH, Object.values(LAND_BUFFERS).map((name) => ({ offset: gpu.layout.PH[name], length: C })));
    Object.keys(LAND_BUFFERS).forEach((name, n) => landCpu[name].set(fields[n]));
    if (landCpu.goaled) landCpu.budget.goal = goalBooked + goalNet();
  }
  /*
   * jump() reads the land back, sets the trees and topsoil carbon as the
   * CPU land's jump does (each value rounded to float32 as stored) and
   * writes those two fields back; the hold the step parameters carry ends
   * with it.
   */
  model.land = landCpu ? {
    ...Object.fromEntries(landCpu.deepNames.map((name) => [name, landCpu[name]])), layered: landCpu.layered, column: landCpu.column, deepNames: landCpu.deepNames, deep: landCpu.deep,
    soil: landCpu.soil, surface: landCpu.surface, snow: landCpu.snow, runoff: landCpu.runoff, vegetation: landCpu.vegetation, snowAlbedo: landCpu.snowAlbedo, canopy: landCpu.canopy, seasonLength: landCpu.seasonLength, seasonWarmth: landCpu.seasonWarmth, rainMean: landCpu.rainMean, demandMean: landCpu.demandMean, soilCarbon: landCpu.soilCarbon, litterMean: landCpu.litterMean, decayMean: landCpu.decayMean, snowFreeCover: landCpu.snowFreeCover, iceLoss: landCpu.iceLoss, record: landCpu.record, placeholders: landCpu.placeholders, dryAlbedo: landCpu.dryAlbedo, treeFactor: landCpu.treeFactor, moistureFactor: landCpu.moistureFactor, capacity: landCpu.capacity, land: geography.land, budget: landCpu.budget, albedo: landCpu.albedo, wetness: landCpu.wetness, water: landCpu.water, bucketCapacity: landCpu.bucketCapacity, deepWater: landCpu.deepWater, deepCapacity: landCpu.deepCapacity, canopyWater: landCpu.canopyWater,
    goaled: landCpu.goaled, goalAdded: landCpu.goalAdded, goalRemoved: landCpu.goalRemoved, goalCover: landCpu.goalCover, goalTrees: landCpu.goalTrees,
    async resetIncrements() {
      if (!landCpu.goaled) return;
      await pullLand();
      goalBooked += goalNet();
      landCpu.resetIncrements();
      landCpu.budget.goal = goalBooked;
      for (const [, part] of GOAL_SLOTS) gpu.device.queue.writeBuffer(gpu.buffers.PH, 4 * gpu.layout.PH[part], new Float32Array(C));
    },
    initialize(time = 0) { landCpu.initialize(time); gpu.uploadLand(uploaded()); },
    load(saved, ice = state[6], time = 0, skin = null) { landCpu.load(saved, ice, time, skin); if (landCpu.goaled) goalBooked = -goalNet(); gpu.uploadLand(uploaded()); },
    async serialize() {
      await pullLand();
      return landCpu.serialize();
    },
    async jump() {
      await pullLand();
      const report = landCpu.jump(Math.fround);
      gpu.device.queue.writeBuffer(gpu.buffers.PH, 4 * gpu.layout.PH.CANOPY, Float32Array.from(landCpu.canopy));
      gpu.device.queue.writeBuffer(gpu.buffers.PH, 4 * gpu.layout.PH.SOILC, Float32Array.from(landCpu.soilCarbon));
      return report;
    },
  } : null;

  function pushLake() { gpu.uploadLake(lakeUpload(lakeCpu, C)); }
  model.lake = lakeCpu ? {
    cells: lakeCpu.cells, depth: lakeCpu.depth, isLake: lakeCpu.isLake,
    ...Object.fromEntries(LAKE_SLOTS.filter((name) => name !== 'pending' && name !== 'depth' && name !== 'coriolis').map((name) => [name, lakeCpu[name]])),
    async read() {
      const [values] = await readRanges(gpu.device, gpu.buffers.PH, [{ offset: gpu.layout.PH.LAKE, length: LAKE_SLOTS.length * C }]);
      lakeDownload(lakeCpu, values, C);
      return model.lake;
    },
    enthalpy: (i) => lakeCpu.enthalpy(i),
    initialize(surfaceT) { lakeCpu.initialize(surfaceT); pushLake(); gpu.uploadSurfaceTemperature(surfaceT); },
    load(saved) { lakeCpu.load(saved); pushLake(); },
    async serialize() { await model.lake.read(); return lakeCpu.serialize(); },
  } : null;

  return model;
}
