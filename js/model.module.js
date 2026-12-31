import { buildMesh } from './mesh.module.js';
import { createEnergyRecord } from './physics/energyRecord.module.js';
import { createSigmaCore, sigmaInterfaces, sigmaGridName, DIVERGENCE_DAMPING, dynamicsOptions, VIRTUAL_FACTOR } from './dynamics/sigmaCore.module.js';
import { spongeRates, spongeSigmaFor, SPONGE, lidFrictionRates, lidFrictionFor } from './dynamics/sponge.module.js';
import { createRK4Arrays } from './dynamics/integrators.module.js';
import { createRadiation, memoryLimitMismatch } from './physics/radiation.module.js';
import { createAerosolSampler, loadAerosol, climatologyOn, prognosticAerosolOn } from './aerosol.module.js';
import { createPrognosticAerosol } from './physics/prognosticAerosol.module.js';
import { createSurface, relativeWindOf, SEA_DRAG, LAND_DRAG, TOP_DRAG } from './physics/surface.module.js';
import { createMoistPhysics } from './physics/moist.module.js';
import { createSeaIce, MELTING_POINT, iceExchangeOptions } from './physics/ice.module.js';
import { createOcean, JERLOV } from './ocean/layered.module.js';
import { COUPLED_ICE_DRIFT, iceDriftMoves, coverOf } from './ocean/iceDrift.module.js';
import { createSkin, skinOptions, skinRequiresRoughness } from './physics/skin.module.js';
import { createBoundaryLayer, refuseBorrowedOptions } from './physics/boundaryLayer.module.js';
import { createLake, lakeWater, lakeModelOf, FLAKE } from './physics/lake.module.js';
import { createGeography, surfaceGeopotential, terrainOptions, terrainKey, subgridOrography, meshSubgrid, landSubgrid, rebuiltSubgrid, subgridFallbackNote, subgridKeptNote, geographyRecordOf } from './geography.module.js';
import { createLandSurface } from './physics/land.module.js';
import { CLOUD_LOW_PRESSURE, CLOUD_HIGH_PRESSURE, visibleCloudHeights } from './frames.module.js';
import { createSurfaceExchange, exchangeMode, exchangeOptions } from './physics/exchange.module.js';
import { createGravityWaveDrag } from './physics/gravityWaves.module.js';
import { createOrographicDrag, LOTT_MILLER, namedConstants } from './physics/orography.module.js';

export const SIDEREAL_DAY = 86164.0905;
export const STATE_NAMES = ['pi', 'theta', 'u', 'surfaceT', 'q', 'qc', 'ice'];
export const stateLengths = ({ K, C, E }) => ({ pi: C, theta: K * C, u: K * E, surfaceT: C, q: K * C, qc: K * C, ice: C });

/*
 * The climate model: the sigma-coordinate core with gray radiation, a
 * slab-ocean surface, bulk surface fluxes of heat and moisture,
 * boundary-layer drag, large-scale condensation, the convective plume
 * and dry convective adjustment, the top sponge on the zonally asymmetric
 * wind (dynamics/sponge.module.js; `surface` spongeSigma and spongeDays,
 * SPONGE and spongeSigmaFor the grid) with the lid friction on the zonal-mean
 * wind (`surface` lidFriction, a profile of LID_FRICTION or null,
 * lidFrictionFor the grid) and the non-orographic gravity-wave drag
 * (physics/gravityWaves.module.js; `gravityWaves`, false for none). State is
 * [pi, theta, u, surfaceT, q, qc, ice] (vapour, cloud condensate, sea
 * ice thickness), each on a SharedArrayBuffer; with `moist: false` q
 * and qc are carried but never sourced, so they stay zero. surfaceT is
 * the skin temperature: the mixed layer's over open water, the ice's
 * over ice. With `surface` warmLayer or coolSkin (physics/skin.module.js)
 * the air's exchange and radiation take T_slab + s ΔT_w − ΔT_c over open
 * water while the slab keeps surfaceT.
 *
 * One time-step tendency is four phases; each takes an index range so
 * the same code runs whole on one thread or sliced across workers:
 *   flux(layers)   mass flux and divergence
 *   column(cells)  dπ/dt, σ̇, Exner and geopotential
 *   vertex(verts)  kite-weighted π
 *   layer(layers)  θ and momentum tendencies, drag
 * After the RK4 step, once per step and applied to the state directly:
 *   ocean()        the dynamic ocean step (main thread only, before
 *                  physics)
 *   physics(cells) radiation, surface fluxes, evaporation, sea ice
 *   closure(layers) the ∇⁴ closures, the divergence damping
 *                  (`divergenceDamping`, DIVERGENCE_DAMPING, along the
 *                  surfaces of `dynamics.divergenceSurfaces`; 'hybrid'
 *                  closes the momentum of all layers at once) and the sponge
 *   adjust(cells)  boundary-layer mixing, condensation, convection, filler
 *   mixMomentum(edges) boundary-layer mixing of the normal velocity and
 *                  the gravity-wave drag the physics phase computed
 *   dissipate(cells) the kinetic energy the closure and the mixing
 *                  removed, returned as heat
 * With `dragEvery` k above 1 the physics phase lays the gravity-wave and
 * orographic drags only at a column's first step and at the steps whose
 * number is a multiple of k, and mixMomentum applies what it laid last at
 * every step; the orographic waves' limiter then takes the k steps.
 * `dragsDue()` has every column lay them at its next step, as a state
 * placed into the model needs.
 * Arrays read across phases live in `shared`; `buffers` adopts another
 * instance's so a worker computes on the same memory.
 */
/*
 * The subgrid orography of a mesh: data/subgrid_N<N>.bin's fields from
 * GMTED2010 (`subgrid`, or under node the bundled file), else the 0.25°
 * raster's (`raster` true), which carry no σ_flt and so no form drag and
 * take LOTT_MILLER's C_d 1 and G 1, not the IFS's for 5 km fields. The
 * files' fields hold the scales below the default terrain's resolved
 * surface on the bundled land mask of the mesh whose Lloyd passes they
 * record, so a run without terrain, on another mask or on a mesh of other
 * passes takes the raster's. A run over terrain of other options (see
 * terrainOptions) takes the files' fields rebuilt below its own surface
 * (rebuiltSubgrid) where the fine grids are in reach, and keeps the
 * files', saying so, where they are not.
 */
export function orographyFields(mesh, topography, geography, phis, subgrid, g, terrain = true) {
  const mask = geography.mask ?? 'raster', fields = phis ? meshSubgrid(mesh, subgrid, topography?.name, mask) : null;
  const otherMesh = fields && Number.isInteger(fields.relax) && Number.isInteger(mesh.relax) && fields.relax !== mesh.relax;
  const fitted = fields && !otherMesh ? landSubgrid(fields, geography.land) : null;
  if (fitted && terrainKey(terrain) !== terrainKey(true)) {
    const own = rebuiltSubgrid(mesh, geography.land, phis, g);
    if (own) return landSubgrid(own, geography.land) ?? fitted;
    subgridKeptNote(mesh, terrainOptions(terrain), topography?.name, mask);
  }
  if (fitted) return fitted;
  subgridFallbackNote(mesh, !phis ? 'terrain' : otherMesh ? 'relax' : fields ? 'land' : subgrid === false ? 'off' : 'missing', fields, topography?.name, mask);
  return { ...subgridOrography(mesh, topography, phis ? Float64Array.from(phis, (p) => p / g) : null, geography.land), raster: true };
}

export const dragConstants = (fields, options) => (fields.raster ? { ...LOTT_MILLER, ...namedConstants(options) } : namedConstants(options));

export function createModel(gridOrMesh, {
  radius, core: coreOptions = {}, radiation: radiationOptions = {}, surface: surfaceOptions = {}, moist: moistOptions = {}, ice: iceOptions = {}, ocean: oceanOptions = {}, boundaryLayer: boundaryLayerOptions = {},
  topography = null, geography: geographyOptions = {}, land: landOptions = {}, lake: lakeOptions = {}, terrain = true, gravityWaves: gravityWaveOptions = {}, orography: orographyOptions = {}, subgrid = undefined,
  physics = true, moist = true, nu4Hours = 3, divergenceDamping = DIVERGENCE_DAMPING, dynamics = {}, buffers = null, levels = sigmaInterfaces(), dragEvery = 1,
} = {}) {
  if (!(Number.isInteger(dragEvery) && dragEvery >= 1)) throw new Error(`dragEvery must be a whole number of steps, 1 or more, not ${dragEvery}`);
  if (oceanOptions && oceanOptions.gustiness !== undefined) throw new Error('ocean.gustiness is not an option: the ocean and the ice drift take surface.gustiness');
  const mesh = gridOrMesh.nCells ? gridOrMesh : buildMesh(gridOrMesh, { radius, omega: 2 * Math.PI / SIDEREAL_DAY });
  const geography = topography ? createGeography(mesh, topography, geographyOptions) : null;
  const phis = geography && terrain ? surfaceGeopotential(mesh, geography, terrainOptions(terrain)) : null;
  const mode = exchangeMode(surfaceOptions, landOptions), rough = mode === 'roughness';
  const { seaHumidity } = exchangeOptions(surfaceOptions);
  const skinSet = skinOptions(surfaceOptions, mode);
  skinRequiresRoughness(skinSet, mode);
  const implicitDrag = rough && physics && boundaryLayerOptions !== false && surfaceOptions.implicitDrag !== false;
  let spacing = 0;
  for (let e = 0; e < mesh.nEdges; e++) spacing += mesh.dcEdge[e];
  spacing /= mesh.nEdges;
  const nu4 = Math.pow(spacing / Math.PI, 4) / (nu4Hours * 3600);
  const sigmaMid = Float64Array.from({ length: levels.length - 1 }, (_, k) => 0.5 * (levels[k] + levels[k + 1]));
  const sponge = physics ? spongeRates(sigmaMid, surfaceOptions.spongeSigma ?? spongeSigmaFor(sigmaGridName(levels)), surfaceOptions.spongeDays ?? SPONGE.days) : null;
  const lidFriction = physics ? lidFrictionRates(levels, surfaceOptions.lidFriction === undefined ? lidFrictionFor(sigmaGridName(levels)) : surfaceOptions.lidFriction) : null;
  const core = createSigmaCore(mesh, { levels, storeOmega: !!moistOptions.midLevelConvection, nu4, nu4Theta: nu4, divergenceDamping, ...dynamicsOptions(dynamics), splitClosure: true, buffers: buffers ? buffers.core : null, surfaceGeopotential: phis, spongeRates: sponge, spongeMeanRates: lidFriction, ...coreOptions });
  const { K, C, E, V } = core.diagnostics;
  const openSea = new Float64Array(C);
  const subgridFields = physics && geography && orographyOptions !== false ? orographyFields(mesh, topography, geography, phis, subgrid, core.diagnostics.g, terrain) : null;
  const { formDrag: formDragOptions = {}, ...dragOptions } = orographyOptions || {};
  const formDrag = subgridFields && subgridFields.filtered && formDragOptions !== false ? { ...formDragOptions, sigma: Float64Array.from(subgridFields.filtered, (value, i) => (geography.land[i] ? value : 0)) } : null;
  const exchange = geography || rough ? createSurfaceExchange(mesh, core, { ...surfaceOptions, geography, vegetated: landOptions.vegetation !== false, mode, seaDrag: surfaceOptions.dragCoefficient ?? SEA_DRAG, landDrag: landOptions.dragCoefficient ?? LAND_DRAG, gustiness: surfaceOptions.gustiness ?? 3, buffers: buffers ? buffers.exchange : null }) : null;
  const dragCoefficients = exchange ? exchange.drag : null, heatCoefficients = exchange ? exchange.heat : null, gusty = !!(exchange && exchange.gusty);
  const aerosol = !physics ? null : climatologyOn(radiationOptions) ? createAerosolSampler(mesh, loadAerosol(radiationOptions.aerosolData)) : prognosticAerosolOn(radiationOptions) ? createPrognosticAerosol(mesh, core, { ...(radiationOptions.prognosticAerosol || {}), marineDms: radiationOptions.marineDms ?? false, aridAerosolFix: radiationOptions.aridAerosolFix ?? false }) : null;
  const gustiness = surfaceOptions.gustiness ?? 3;
  const virtualDensity = surfaceOptions.virtualDensity !== false;
  const twoTileIce = !!(rough && exchange && exchange.seaIceTiles === 'two');
  const seaIceTile = twoTileIce ? { iceT: new Float64Array(C), leadT: new Float64Array(C), area: new Float64Array(C), iceAero: exchange.iceAero, leadAero: exchange.leadAero, tileSplit: new Float64Array(C) } : null;
  const radiation = createRadiation(mesh, core, { buffers: buffers ? buffers.radiation : null, ...(aerosol ? { aerosolFields: aerosol.fields, ...(aerosol.dmsDepth ? { aerosolDmsDepth: aerosol.dmsDepth } : {}) } : {}), gustiness: gusty ? 0 : gustiness, virtualDensity, seaIceTile, exchangeCoefficients: heatCoefficients, referenceCoefficients: rough ? exchange.reference : null, surfaceLayer: rough, land: geography ? geography.land : null, iceSheet: geography ? geography.iceSheet : null, seaHumidity, ...radiationOptions });
  const relativeWind = relativeWindOf(surfaceOptions, !!implicitDrag);
  if (relativeWind && !implicitDrag) throw new Error('surface.relativeWind needs the implicit drag of the roughness exchange');
  const seaFlow = relativeWind ? new Float64Array(buffers && buffers.seaFlow ? buffers.seaFlow : new SharedArrayBuffer(8 * mesh.nEdges)) : null;
  const virtualBefore = virtualDensity ? new Float64Array(C).fill(1) : null;
  refuseBorrowedOptions(boundaryLayerOptions);
  const boundaryLayer = physics && boundaryLayerOptions !== false ? createBoundaryLayer(mesh, core, { buffers: buffers ? buffers.boundaryLayer : null, dragCoefficients, heatCoefficients: rough ? heatCoefficients : null, surfaceBuoyancy: rough ? radiation.surfaceBuoyancy : null, surfaceHeat: rough ? radiation.sensibleHeat : null, surfaceEvaporation: rough ? radiation.evaporation : null, implicitDrag, formDrag, ...(gusty ? { surfaceWind: exchange.wind, gustiness: 0 } : { gustiness }), land: geography ? geography.land : null, deckTop: radiation.mlmTop, deckGate: radiation.mlmGate, deckLayer: radiation.deckInversion === 'subgrid' ? radiation.mlmLayer : null, deckShare: radiation.mlmShare, deckEntrainment: radiation.mlmEntrainment, deckEntrain: !!radiationOptions.deckFix, stratiform: radiation.stratiform, longwave: radiation.longwave, openSea, seaHumidity, depositedHeat: radiation.sensibleHeat, depositedWater: moist ? radiation.evaporation : null, seaFlow, virtualDensity, ...boundaryLayerOptions }) : null;
  if (boundaryLayer && boundaryLayer.turbulence === 'moist') radiation.useBoundaryLayer(boundaryLayer.regime, boundaryLayer.mixingTop, boundaryLayer.buoyancyFlux, boundaryLayer.friction);
  const gravityWaves = physics && gravityWaveOptions !== false ? createGravityWaveDrag(mesh, core, { buffers: buffers ? buffers.gravityWaves : null, ...gravityWaveOptions }) : null;
  const surface = createSurface(mesh, core, { topSigma: TOP_DRAG.sigma, topDragDays: TOP_DRAG.days, buffers: buffers ? buffers.surface : null, dragCoefficients, virtualDensity, ...surfaceOptions, seaFlow, implicitStress: implicitDrag ? boundaryLayer : null });
  const moistPhysics = createMoistPhysics(mesh, core, {
    buffers: buffers ? buffers.moist : null, boundaryDepth: boundaryLayer ? boundaryLayer.depth : null, boundaryRegime: boundaryLayer ? boundaryLayer.regime : null, deckGate: radiation.mlmGate, stabilityLayer: radiation.stabilityLayer,
    boundaryTop: boundaryLayer && boundaryLayer.turbulence === 'moist' ? boundaryLayer.mixingTop : null, boundaryCloudLayer: boundaryLayer && boundaryLayer.turbulence === 'moist' ? boundaryLayer.cloudLayer : null, stratiform: radiation.stratiform,
    surfaceBuoyancy: boundaryLayer ? boundaryLayer.buoyancyFlux : null, frictionVelocity: boundaryLayer ? boundaryLayer.friction : null, land: geography ? geography.land : null, iceSheet: geography ? geography.iceSheet : null, surfaceDrag: boundaryLayer && boundaryLayer.implicitDrag ? boundaryLayer.surfaceDrag : null, surfaceSensible: radiation.sensibleHeat, virtualDensity, surfaceEvaporation: radiation.evaporation,
    ...(aerosol ? { aerosolFields: aerosol.fields, aerosolPrognostic: !!aerosol.prognostic, ...(aerosol.prognostic ? { aerosolDust: aerosol.dust, aerosolBio: aerosol.bio, aerosolSmoke: aerosol.smoke, ...(aerosol.dmsDepth ? { aerosolDmsDepth: aerosol.dmsDepth } : {}) } : {}) } : {}),
    ...Object.fromEntries(['liquidTemperature', 'iceTemperature', 'phaseExponent', 'aerosolPhase'].filter((key) => key in radiationOptions).map((key) => [key, radiationOptions[key]])), ...moistOptions,
  });
  if (moist) radiation.useCumulus(moistPhysics.cumulusCover, moistPhysics.cumulusWater);
  if (radiationOptions.cloudPhase === 'memory') {
    if (!(moist && moistPhysics.cloudIceShare)) throw new Error("radiation.cloudPhase 'memory' needs moist.iceDeposition");
    const mismatch = memoryLimitMismatch(radiationOptions, moistOptions);
    if (mismatch) throw new Error(`radiation.cloudPhase 'memory' needs the same ${mismatch} in radiation and moist: the stored share is the moist physics' and the optics' ramp must be its own`);
  }
  if (moist && moistPhysics.cloudIceShare) radiation.useCloudIce(moistPhysics.cloudIceShare);
  if (moist) radiation.useCondensation(moistPhysics.condensation);
  const lake = physics && geography && lakeModelOf(geography, lakeOptions) !== 'off' ? createLake(mesh, geography, lakeOptions) : null, lakeCell = lake ? lake.isLake : null;
  const ocean = physics && oceanOptions !== false ? createOcean(mesh, { buffers: buffers ? buffers.ocean : null, geography: lake ? lakeWater(mesh, geography) : geography, iceDrift: COUPLED_ICE_DRIFT, ...oceanOptions }) : null;
  const flowShelf = seaFlow && geography && geography.cavity ? geography.cavity : null;
  function seaFlowOf(ice, concentration) {
    const { u: water, edgeOcean, iceDrift: drift } = ocean, cover = (i) => (flowShelf && flowShelf[i] ? 0 : coverOf(ice, concentration, i));
    for (let e = 0; e < seaFlow.length; e++) {
      const a = mesh.cellsOnEdge[2 * e], b = mesh.cellsOnEdge[2 * e + 1], area = 0.5 * (cover(a) + cover(b)), open = flowShelf ? 1 - 0.5 * (flowShelf[a] + flowShelf[b]) : 1;
      seaFlow[e] = edgeOcean[e] ? open * ((1 - area) * water[e] + (drift && drift.valid[e] ? area * drift.velocity[e] : 0)) : 0;
    }
  }
  if (seaFlow && ocean && ocean.iceDrift) {
    const solve = ocean.iceDrift.advance;
    ocean.iceDrift.advance = (given) => { const moved = solve(given); seaFlowOf(given.ice, given.concentration); return moved; };
  }
  const land = physics && geography ? createLandSurface(mesh, geography, { buffers: buffers ? buffers.land : null, ...landOptions }) : null;
  const landMask = geography ? geography.land : null;
  const orography = subgridFields ? createOrographicDrag(mesh, core, subgridFields, { buffers: buffers ? buffers.orography : null, ...dragConstants(subgridFields, dragOptions) }) : null;
  const sharedCapacity = !ocean && buffers && buffers.ocean ? new Float64Array(buffers.ocean.capacity) : null;
  if (ocean && iceOptions.iceExchange !== undefined && iceExchangeOptions(iceOptions.iceExchange).mode !== ocean.iceExchange.mode) throw new Error(`the ocean's iceExchange is ${ocean.iceExchange.mode} and the sea ice's is ${iceExchangeOptions(iceOptions.iceExchange).mode}`);
  const seaIce = createSeaIce(mesh, {
    buffers: { ...(buffers && buffers.ice ? buffers.ice : {}), ...(land ? { snow: land.shared.snow, snowAlbedo: land.shared.snowAlbedo } : {}) },
    ...(ocean ? { oceanCells: ocean.cellOcean } : { oceanCells: new Uint8Array(mesh.nCells) }),
    ...(ocean || sharedCapacity ? { heatCapacity: ocean ? ocean.capacity : sharedCapacity } : {}),
    ...(ocean && ocean.penetration ? { transmission: ocean.transmission, penetrated: ocean.penetrated } : {}),
    keepSmallIce: !!ocean && iceDriftMoves({ iceDrift: COUPLED_ICE_DRIFT, ...oceanOptions }.iceDrift),
    ...iceOptions,
    ...(ocean ? { iceExchange: ocean.iceExchange } : {}),
  });
  const heatCapacity = ocean ? ocean.capacity : sharedCapacity, capacityOf = (i) => (heatCapacity ? heatCapacity[i] : seaIce.slabHeatCapacity);
  const seaSkin = physics && (skinSet.warmLayer || skinSet.coolSkin) ? createSkin(C, skinSet, { light: JERLOV[ocean && ocean.penetration ? ocean.penetration : 'IB'], buffers: buffers ? buffers.skin : null }) : null;
  moistPhysics.useSeaIce(seaIce.concentration);
  if (ocean) { ocean.useSeaIce(seaIce.concentration, seaIce); ocean.useShortwave(radiation.surfaceShortwave); }
  const totals = { absorbedSolar: 0, atmosphereSolar: 0, outgoingLongwave: 0, sensibleHeat: 0, evaporation: 0, insolation: 0, reflectedSolar: 0 };
  const surfaceAlbedo = new Float64Array(C), diffuseAlbedo = new Float64Array(C), wetness = new Float64Array(C).fill(1), stressScratch = new Float64Array(E);
  const fluxT = new Float64Array(C), directContrast = new Float64Array(C), diffuseContrast = new Float64Array(C), callAlbedo = radiation.callCosZenith && (radiationOptions.radiationEvery ?? 1) > 1 ? new Float64Array(C) : null;
  const runoffSeen = land ? new Float64Array(C) : null, runoffStep = land || lake ? new Float64Array(C) : null, dischargeSeen = land ? new Float64Array(C) : null, dischargeStep = land ? new Float64Array(C) : null, airBefore = new Float64Array(C);
  const dragBuffer = buffers && buffers.drags ? buffers.drags : new SharedArrayBuffer(8 * C), dragStep = new Float64Array(dragBuffer);
  if (!(buffers && buffers.drags)) dragStep.fill(-1);
  let physicsTime = 0;
  const setRadiationTime = radiation.setTime;
  // parallel.worker.js gives the physics phase its time through the radiation's clock alone.
  radiation.setTime = (t) => { physicsTime = t; if (aerosol) aerosol.update(t); setRadiationTime(t); };
  if (aerosol) aerosol.update(0);

  const lengths = stateLengths({ K, C, E });
  const stateArray = (name) => new Float64Array(buffers && buffers.state && buffers.state[name] ? buffers.state[name] : new SharedArrayBuffer(8 * lengths[name]));
  const state = STATE_NAMES.map(stateArray);
  const forcing = STATE_NAMES.map((name) => new Float64Array(lengths[name]));
  const fluxState = state.map((array, a) => (a === 3 ? fluxT : array)), dryFluxState = fluxState.slice(0, 4);

  const phases = {
    flux(input, kFrom, kTo) { core.phaseFlux(input, kFrom, kTo); },
    column(input, out, iFrom, iTo) { core.phaseColumn(input, out, iFrom, iTo); },
    vertex(input, vFrom, vTo) { core.phaseVertex(input, vFrom, vTo); },
    layer(input, out, kFrom, kTo, part = 'all') {
      core.phaseLayer(input, out, kFrom, kTo, part);
      if (physics && part !== 'tracers') surface.applyLayers(input, out, kFrom, kTo);
      if (physics && part !== 'momentum') surface.heatLayers(input, out, kFrom, kTo);
    },
    ocean(dt) {
      if (!physics || !ocean) return;
      if (land) for (let i = 0; i < C; i++) {
        const total = land.runoff[i]; runoffStep[i] = total >= runoffSeen[i] ? total - runoffSeen[i] : total; runoffSeen[i] = total;
        const shed = land.discharge[i]; dischargeStep[i] = shed >= dischargeSeen[i] ? shed - dischargeSeen[i] : shed; dischargeSeen[i] = shed;
      }
      if (lake) for (const i of lake.cells) { runoffStep[i] = lake.passed[i] - lake.seen[i]; lake.seen[i] = lake.passed[i]; }
      ocean.accumulate(radiation.evaporation, moist ? moistPhysics.rain : null, dt, runoffStep, dischargeStep);
      ocean.advance(state[3], state[6], seaIce.oceanFlux, () => { const stress = surface.stress(state, stressScratch); if (seaFlow && ocean.u && !ocean.iceDrift) seaFlowOf(state[6], seaIce.concentration); return stress; }, dt, seaIce.concentration, model.time + dt);
    },
    physics(iFrom, iTo, dt, sums) {
      if (!physics) return;
      surface.lowestWindSpeed(state[2], iFrom, iTo);
      const bottom = (K - 1) * C;
      forcing[3].fill(0, iFrom, iTo);
      for (let k = 0; k < K; k++) { forcing[1].fill(0, k * C + iFrom, k * C + iTo); forcing[4].fill(0, k * C + iFrom, k * C + iTo); }
      const { R, g, sigmaMid: sMid, dSigma: dSig, exnerLayer: exLayer } = core.diagnostics;
      const canopyImplicit = land && land.canopyWater ? { pi: 0, qAir: 0, exchange: 0, dt, latentHeat: moistPhysics.latentHeat } : null;
      const fillImplicit = (i, aero) => {
        if (!canopyImplicit) return null;
        const qAir = moist ? state[4][bottom + i] : 0, airT = state[1][bottom + i] * exLayer[bottom + i];
        const rho = state[0][i] * sMid[K - 1] / (R * airT * (virtualDensity && moist ? 1 + VIRTUAL_FACTOR * qAir : 1));
        const maxEx = dt > 0 ? state[0][i] * dSig[K - 1] / (g * dt) : Infinity;
        canopyImplicit.pi = state[0][i]; canopyImplicit.qAir = qAir; canopyImplicit.exchange = Math.min(rho * aero, maxEx);
        return canopyImplicit;
      };
      for (let i = iFrom; i < iTo; i++) {
        fluxT[i] = state[3][i];
        const onLand = land && landMask[i], onLake = !!(lakeCell && lakeCell[i]), h = state[6][i], area = onLand ? 0 : seaIce.cover(i, h);
        const partialIce = !onLand && !onLake && h > 0 && area < 1;
        const leadTemp = partialIce ? seaIce.leadTemperature(i) : state[3][i];
        if (partialIce) fluxT[i] = area * state[3][i] + (1 - area) * leadTemp;
        if (twoTileIce) { seaIceTile.area[i] = partialIce ? area : 0; seaIceTile.iceT[i] = state[3][i]; seaIceTile.leadT[i] = leadTemp; }
        if (seaSkin && !onLand && !(h > 0) && !onLake) fluxT[i] += seaSkin.offset(i, capacityOf(i));
        if (rough) {
          const aeroBefore = onLand ? heatCoefficients[i] * (gusty ? exchange.wind[i] : Math.max(surface.windSpeed[i], gustiness)) : 0;
          const before = onLand ? land.wetness(i, aeroBefore, state[3][i], fillImplicit(i, aeroBefore)) : 0;
          const depthAbove = boundaryLayer ? boundaryLayer.depth[i] - core.diagnostics.geopotential[bottom + i] / core.diagnostics.g : 0;
          exchange.cell(i, state[0], state[1], moist ? state[4] : null, moist ? state[5] : null, twoTileIce && partialIce ? state[3][i] : fluxT[i], surface.windSpeed[i], area, land ? land.snow[i] : 0, land ? land.vegetation[i] : 0, land ? land.canopy[i] : 0, before, depthAbove, leadTemp);
        }
        if (onLand) {
          surfaceAlbedo[i] = diffuseAlbedo[i] = land.albedo(i);
          if (callAlbedo) callAlbedo[i] = surfaceAlbedo[i];
          const aero = heatCoefficients[i] * (gusty ? exchange.wind[i] : Math.max(surface.windSpeed[i], gustiness));
          wetness[i] = land.wetness(i, aero, state[3][i], fillImplicit(i, aero));
          continue;
        }
        const mu = radiation.cosZenith(i);
        const skin = state[3][i], snowy = seaIce.snowAlbedo[i];
        surfaceAlbedo[i] = seaIce.albedo(h, mu, seaIce.snow[i], area, skin, snowy, i); diffuseAlbedo[i] = seaIce.albedo(h, null, seaIce.snow[i], area, skin, snowy, i);
        if (callAlbedo) callAlbedo[i] = seaIce.albedo(h, radiation.callCosZenith(i, dt), seaIce.snow[i], area, skin, snowy, i);
        openSea[i] = 1 - area;
        const lakeIce = lakeCell && lakeCell[i] ? lake.albedo(state[6][i], skin) : null;
        if (lakeIce !== null) { surfaceAlbedo[i] = diffuseAlbedo[i] = lakeIce; if (callAlbedo) callAlbedo[i] = lakeIce; continue; }
        if (h > 0 && area < 1) {
          directContrast[i] = seaIce.albedoContrast(h, mu, seaIce.snow[i], skin, snowy, i); diffuseContrast[i] = seaIce.albedoContrast(h, null, seaIce.snow[i], skin, snowy, i);
        }
      }
      radiation.apply(moist ? fluxState : dryFluxState, forcing, gusty ? exchange.wind : surface.windSpeed, sums, iFrom, iTo, surfaceAlbedo, diffuseAlbedo, land ? wetness : null, moist ? openSea : null, boundaryLayer ? boundaryLayer.depth : null, dt, callAlbedo);
      if (rough) for (let i = iFrom; i < iTo; i++) airBefore[i] = state[1][bottom + i] * core.diagnostics.exnerLayer[bottom + i];
      if (virtualBefore && moist) for (let i = iFrom; i < iTo; i++) virtualBefore[i] = 1 + VIRTUAL_FACTOR * state[4][bottom + i];
      for (let k = 0; k < K; k++) for (let i = k * C + iFrom; i < k * C + iTo; i++) state[1][i] += dt * forcing[1][i];
      const { surfaceShortwave, surfaceDirect, surfaceSolar } = radiation;
      for (let i = iFrom; i < iTo; i++) {
        if (land && landMask[i]) { land.update(i, state[3], radiation.surfaceFlux, radiation.evaporation[i], dt, rough ? airBefore[i] : state[1][bottom + i] * core.diagnostics.exnerLayer[bottom + i], radiation.potentialEvaporation[i]); continue; }
        if (lakeCell && lakeCell[i]) {
          const airDensity = state[0][i] * core.diagnostics.sigmaMid[K - 1] / (core.diagnostics.R * (rough ? airBefore[i] : state[1][bottom + i] * core.diagnostics.exnerLayer[bottom + i]) * (virtualBefore ? virtualBefore[i] : 1));
          lake.step(i, state[3], state[6], seaIce.concentration, surfaceSolar[i], radiation.surfaceFlux[i] - surfaceSolar[i], Math.sqrt(airDensity / FLAKE.rhoWater * exchange.drag[i]) * exchange.wind[i], dt);
          lake.evaporate(i, radiation.evaporation[i], dt);
          if (seaSkin) seaSkin.clear(i);
          continue;
        }
        const h = state[6][i], partial = h > 0 && seaIce.cover(i, h) < 1;
        seaIce.update(state[3], state[6], radiation.surfaceFlux, i, dt, partial ? surfaceDirect[i] * directContrast[i] + (surfaceShortwave[i] - surfaceDirect[i]) * diffuseContrast[i] : 0, surfaceSolar[i], surfaceShortwave[i] > 0 ? 1 - surfaceDirect[i] / surfaceShortwave[i] : 0, partial && twoTileIce ? seaIceTile.tileSplit[i] : null);
        if (seaSkin && (h > 0 || state[6][i] > 0)) seaSkin.clear(i);
        else if (seaSkin) {
          const airDensity = state[0][i] * core.diagnostics.sigmaMid[K - 1] / (core.diagnostics.R * airBefore[i] * (virtualBefore ? virtualBefore[i] : 1));
          seaSkin.step(i, radiation.surfaceFlux[i] - surfaceSolar[i], surfaceSolar[i], Math.sqrt(exchange.drag[i]) * exchange.wind[i], airDensity, state[3][i], capacityOf(i), dt);
        }
      }
      if (moist) for (let i = bottom + iFrom; i < bottom + iTo; i++) state[4][i] += dt * forcing[4][i];
      if (boundaryLayer) boundaryLayer.diagnose(state, iFrom, iTo, dt);
      if (dragEvery === 1) {
        if (gravityWaves) gravityWaves.compute(state, iFrom, iTo);
        if (orography) orography.diagnose(state, iFrom, iTo, dt);
      } else if (gravityWaves || orography) {
        const index = Math.round(physicsTime / dt), start = index - index % dragEvery, held = (i) => dragStep[i] >= start && dragStep[i] <= index;
        for (let i = iFrom; i < iTo;) {
          if (held(i)) { i++; continue; }
          let j = i;
          while (j < iTo && !held(j)) dragStep[j++] = index;
          if (gravityWaves) gravityWaves.compute(state, i, j);
          if (orography) orography.diagnose(state, i, j, dt * dragEvery);
          i = j;
        }
      }
    },
    closure(kFrom, kTo, dt, part = 'all') { core.phaseClosure(state, kFrom, kTo, dt, part); },
    adjust(iFrom, iTo, dt) {
      if (!physics) return;
      const cloudIce = moist ? moistPhysics.cloudIceShare : null;
      if (cloudIce) {
        const qc = state[5];
        for (let i = iFrom; i < iTo; i++) for (let k = 0; k < K; k++) cloudIce[k * C + i] *= Math.max(0, qc[k * C + i]);
      }
      if (boundaryLayer) for (let i = iFrom; i < iTo; i++) boundaryLayer.mixColumn(i, state[0], state[1], moist ? state[4] : null, moist ? state[5] : null, dt, cloudIce);
      if (moist) moistPhysics.adjust(state, iFrom, iTo, dt, !!cloudIce);
      if (moist) {
        const bottom = (K - 1) * C, { exnerLayer: exner, cp, g, dSigma } = core.diagnostics;
        for (let i = iFrom; i < iTo; i++) {
          const airTemperature = state[1][bottom + i] * exner[bottom + i], amount = moistPhysics.rain[i];
          let frozen;
          if (land && landMask[i]) { land.deposit(i, amount, airTemperature, dt); frozen = airTemperature < MELTING_POINT; }
          else if (lakeCell && lakeCell[i]) frozen = lake.deposit(i, amount, airTemperature);
          else frozen = seaIce.deposit(i, amount, airTemperature, state[6], state[3]);
          const fusion = (frozen ? amount : 0) - moistPhysics.convectiveSnow[i];
          if (fusion !== 0) state[1][bottom + i] += seaIce.latentHeatFusion * fusion * g / (cp * state[0][i] * dSigma[K - 1] * exner[bottom + i]);
        }
      }
      surface.convectiveAdjustment(state[0], state[1], iFrom, iTo, moist ? state[4] : null, moist ? state[5] : null);
      if (moist && moistPhysics.bechtold) for (let i = iFrom; i < iTo; i++) moistPhysics.saveSubcloud(i, state[1], state[4], state[5]);
    },
    mixMomentum(eFrom, eTo, dt) {
      if (physics && boundaryLayer) boundaryLayer.mixEdges(state[0], state[2], eFrom, eTo, dt, core.arrays.dissipation);
      if (physics && moist) moistPhysics.transportMomentum(state[0], state[2], eFrom, eTo, dt, core.arrays.dissipation);
      if (orography) orography.apply(state[0], state[2], eFrom, eTo, dt, core.arrays.dissipation);
      if (gravityWaves) gravityWaves.applyEdges(state[2], eFrom, eTo, dt, core.arrays.dissipation);
    },
    dissipate(iFrom, iTo) {
      if (!physics) return;
      const theta = state[1], lost = core.arrays.dissipation, { exnerLayer, cp } = core.diagnostics;
      const { nEdgesOnCell, edgesOnCell, maxEdges, dcEdge, dvEdge, areaCell } = mesh;
      for (let k = 0; k < K; k++) {
        for (let i = iFrom; i < iTo; i++) {
          let sum = 0;
          for (let m = 0; m < nEdgesOnCell[i]; m++) { const e = edgesOnCell[maxEdges * i + m]; sum += dcEdge[e] * dvEdge[e] * lost[k * E + e]; }
          theta[k * C + i] += 0.25 * sum / areaCell[i] / (cp * exnerLayer[k * C + i]);
        }
      }
    },
  };

  function tendency(input, out) {
    phases.flux(input, 0, K);
    phases.column(input, out, 0, C);
    phases.vertex(input, 0, V);
    phases.layer(input, out, 0, K);
    out[3].fill(0);
    out[6].fill(0);
  }

  let rk4 = null;
  const model = {
    mesh, core, radiation, aerosol, surface, exchange, moist: moistPhysics, seaIce, ocean, lake, skin: seaSkin, boundaryLayer, gravityWaves, geography, geographyRecord: geographyRecordOf(topography, geographyOptions), land, orography, surfaceGeopotential: phis, surfaceAlbedo, seaFlow, state, totals, phases, tendency, physics, moistOn: physics && moist, time: 0,
    radiationSteps: 0,
    energyRecord: createEnergyRecord(),
    shared: { skin: seaSkin ? seaSkin.shared : null, core: core.shared, surface: surface.shared, exchange: exchange ? exchange.shared : null, moist: moistPhysics.shared, ice: seaIce.shared, radiation: radiation.shared, ocean: ocean ? ocean.shared : (buffers && buffers.ocean ? buffers.ocean : null), boundaryLayer: boundaryLayer ? boundaryLayer.shared : null, gravityWaves: gravityWaves ? gravityWaves.shared : null, orography: orography ? orography.shared : null, drags: dragBuffer, ...(seaFlow ? { seaFlow: seaFlow.buffer } : {}), land: land ? land.shared : null, state: Object.fromEntries(STATE_NAMES.map((name, a) => [name, state[a].buffer])) },
  };

  model.oceanFields = (depth = 0, upwellingDepth = depth) => (ocean ? ocean.fields(depth, upwellingDepth) : null);
  model.foldUpwelling = (time = model.time) => { if (ocean) ocean.foldUpwelling(time); };
  model.cadence = { radiationEvery: radiationOptions.radiationEvery ?? 1, dragEvery, oceanEvery: ocean ? ocean.everySteps : 1 };
  const freshwater = [['runoffTotal', land ? land.runoff : null], ['dischargeTotal', land ? land.discharge : null], ['runoffSeen', runoffSeen], ['dischargeSeen', dischargeSeen], ['lakeSeen', lake ? lake.seen : null], ['rainStep', moist ? moistPhysics.rain : null]].filter(([, values]) => values);
  model.readFreshwater = () => Object.fromEntries(freshwater.map(([name, values]) => [name, Float64Array.from(values)]));
  model.writeFreshwater = (saved) => {
    for (const [name, target] of freshwater) { if (saved[name] && saved[name].length === target.length) target.set(saved[name]); else target.fill(0); }
    const rainTotal = saved.rainTotal && saved.rainTotal.length === C ? saved.rainTotal : null, rainSeen = saved.rainSeen && saved.rainSeen.length === C ? saved.rainSeen : null;
    if (moist && !(saved.rainStep && saved.rainStep.length === C) && rainTotal && rainSeen) for (let i = 0; i < C; i++) moistPhysics.rain[i] = rainTotal[i] >= rainSeen[i] ? rainTotal[i] - rainSeen[i] : rainTotal[i];
    const pending = saved.lakePending && saved.lakePending.length === C ? saved.lakePending : null;
    if (lake && !(saved.lakeSeen && saved.lakeSeen.length === C)) for (let i = 0; i < C; i++) lake.seen[i] = lake.passed[i] - (pending ? pending[i] : 0);
  };
  model.dragsDue = () => dragStep.fill(-1);
  model.cloudWater = (i) => moistPhysics.columnWater(state[0], state[5], i) + moistPhysics.cumulusCloudPath(state[0], i) + radiation.stratusFraction[i] * radiation.stratus[i];
  model.cloudParts = (i) => {
    const pi = state[0][i], qc = state[5], { sigmaMid, dSigma, g } = core.diagnostics;
    let low = 0, mid = 0, high = 0;
    for (let k = 0; k < K; k++) {
      const path = pi * dSigma[k] / g * qc[k * C + i], p = pi * sigmaMid[k];
      if (p > CLOUD_LOW_PRESSURE) low += path; else if (p > CLOUD_HIGH_PRESSURE) mid += path; else high += path;
    }
    return { cloudLow: low, cloudMid: mid, cloudHigh: high, cloudCumulus: moistPhysics.cumulusCloudPath(state[0], i), cloudDeck: radiation.stratusFraction[i] * radiation.stratus[i] };
  };
  /*
   * Where light from above and from below first meets each column's cloud
   * (visibleCloudHeights), from the layer heights of the last diagnosis.
   */
  model.cloudHeights = () => {
    const top = new Float32Array(C), base = new Float32Array(C), z = new Float64Array(K), path = new Float64Array(K), out = [0, 0];
    const pi = state[0], qc = state[5], { dSigma, g, geopotential } = core.diagnostics;
    const cover = moistPhysics.cumulusCover, water = moistPhysics.cumulusWater;
    for (let i = 0; i < C; i++) {
      for (let k = 0; k < K; k++) {
        const n = k * C + i;
        z[k] = geopotential[n] / g;
        path[k] = pi[i] * dSigma[k] / g * (Math.max(0, qc[n]) + cover[n] * water[n]);
      }
      const ground = (phis ? phis[i] : 0) / g;
      const deckTop = Math.max(boundaryLayer ? boundaryLayer.depth[i] : 0, radiation.mlmTop[i]);
      visibleCloudHeights(K, z, ground, path, radiation.stratusFraction[i] * radiation.stratus[i], deckTop, out);
      top[i] = out[0]; base[i] = out[1];
    }
    return { top, base };
  };

  model.step = function step(dt) {
    rk4 ??= createRK4Arrays(STATE_NAMES.map((name) => lengths[name]));
    radiation.setTime(model.time);
    if (land) land.setTime(model.time);
    rk4(tendency, state, dt);
    phases.ocean(dt);
    phases.physics(0, C, dt, totals);
    phases.closure(0, K, dt);
    phases.adjust(0, C, dt);
    phases.mixMomentum(0, E, dt);
    phases.dissipate(0, C);
    if (aerosol && aerosol.prognostic) aerosol.step(state, dt, { landMask, iceSheet: geography ? geography.iceSheet : null, lakeCell, land, seaIce, wind: gusty ? exchange.wind : surface.windSpeed, boundaryLayer, rain: moist ? moistPhysics.rain : null, ocean, surfaceShortwave: radiation.surfaceShortwave });
    if (land) land.advance(dt);
    model.time += dt;
    model.radiationSteps++;
  };

  /*
   * Global means, the precipitation over the interval since the last
   * restartPrecipitation, which each call ends; over the same interval
   * the per-cell convective and large-scale rain go to
   * moist.convectiveRain and moist.largeScaleRain in mm/d. The absorbed
   * sunlight (and its part absorbed in the atmosphere) and the outgoing
   * longwave are means over the radiationSteps physics steps of the
   * interval, the planetary albedo its reflected over its incoming
   * sunlight, and the per-cell means go to radiation.meanAbsorbedSolar,
   * meanOutgoingLongwave and meanPlanetaryAlbedo; `instantaneous` holds
   * the last step's. Without a step in the interval they are the last
   * step's and the per-cell means stay. With the radiation's clearSkyPass
   * and a step in the interval, the clear-sky absorbed sunlight and
   * outgoing longwave and the cloud effects, shortwave (absorbed less
   * clear-sky absorbed) and longwave (clear-sky less all-sky outgoing),
   * are means over the same steps, the per-cell effects in
   * radiation.meanShortwaveCloudEffect and meanLongwaveCloudEffect.
   */
  let lastPrecipTime = 0;
  model.surfaceAlbedoAt = (i, mu = null) => {
    if (land && landMask[i]) return land.albedo(i);
    const h = state[6][i], lakeIce = lakeCell && lakeCell[i] ? lake.albedo(h, state[3][i]) : null;
    return lakeIce ?? seaIce.albedo(h, mu, seaIce.snow[i], seaIce.cover(i, h), state[3][i], seaIce.snowAlbedo[i], i);
  };
  model.diffuseAlbedoAt = (i) => model.surfaceAlbedoAt(i);
  model.diagnostics = function diagnostics(sums = totals) {
    const [pi, theta, u, surfaceT, q, qc, ice] = state;
    const precipitation = moistPhysics.precipitation;
    let area = 0, mass = 0, meanSurfaceT = 0, piMin = Infinity, piMax = -Infinity, maxWind = 0, water = 0, cloud = 0, rain = 0, iceArea = 0, iceVolume = 0, albedoSum = 0;
    let landArea = 0, landT = 0, snowArea = 0, soilSum = 0;
    let absorbedSum = 0, atmosphereSum = 0, outgoingSum = 0, insolationSum = 0, reflectedSum = 0, clearAbsorbedSum = 0, clearOutgoingSum = 0;
    const summed = radiation.summed;
    for (let i = 0; i < C; i++) {
      const a = mesh.areaCell[i];
      area += a;
      absorbedSum += a * summed.absorbedSolar[i]; atmosphereSum += a * summed.atmosphereSolar[i]; outgoingSum += a * summed.outgoingLongwave[i];
      insolationSum += a * summed.insolation[i]; reflectedSum += a * summed.reflectedSolar[i];
      clearAbsorbedSum += a * summed.clearAbsorbedSolar[i]; clearOutgoingSum += a * summed.clearOutgoingLongwave[i];
      if (land && landMask[i]) { landArea += a; landT += a * surfaceT[i]; soilSum += a * land.soil[i]; if (land.snow[i] > 1) snowArea += a; }
      mass += a * pi[i];
      meanSurfaceT += a * surfaceT[i];
      piMin = Math.min(piMin, pi[i]);
      piMax = Math.max(piMax, pi[i]);
      water += a * moistPhysics.columnWater(pi, q, i);
      cloud += a * moistPhysics.columnWater(pi, qc, i);
      rain += a * precipitation[i];
      const cover = seaIce.cover(i, ice[i]);
      if (ice[i] > 0 && !(lakeCell && lakeCell[i])) { iceArea += a * cover; iceVolume += a * cover * ice[i]; }
      albedoSum += a * model.diffuseAlbedoAt(i);
    }
    for (let x = 0; x < u.length; x++) maxWind = Math.max(maxWind, Math.abs(u[x]));
    const interval = model.time - lastPrecipTime, steps = model.radiationSteps;
    if (interval > 0) moistPhysics.readRain(interval);
    if (steps > 0) radiation.readMeans(steps);
    const instantaneous = {
      absorbedSolar: sums.absorbedSolar / area, atmosphereSolar: sums.atmosphereSolar / area, outgoingLongwave: sums.outgoingLongwave / area,
      planetaryAlbedo: sums.insolation > 0 ? sums.reflectedSolar / sums.insolation : 0,
    };
    const result = {
      mass: mass / area, meanSurfaceT: meanSurfaceT / area, piMin, piMax, maxWind,
      ...(steps > 0 ? {
        absorbedSolar: absorbedSum / area / steps, atmosphereSolar: atmosphereSum / area / steps, outgoingLongwave: outgoingSum / area / steps,
        planetaryAlbedo: insolationSum > 0 ? reflectedSum / insolationSum : 0,
      } : instantaneous),
      ...(radiation.clearSkyPass && steps > 0 ? {
        clearAbsorbedSolar: clearAbsorbedSum / area / steps, clearOutgoingLongwave: clearOutgoingSum / area / steps,
        shortwaveCloudEffect: (absorbedSum - clearAbsorbedSum) / area / steps, longwaveCloudEffect: (clearOutgoingSum - outgoingSum) / area / steps,
      } : {}),
      instantaneous, meanSteps: steps, sensibleHeat: sums.sensibleHeat / area,
      evaporation: sums.evaporation / area, latentHeat: moistPhysics.latentHeat * sums.evaporation / area,
      columnWater: water / area, columnCloud: cloud / area, precipitation: interval > 0 ? rain / area / interval : 0,
      iceFraction: iceArea / area, iceThickness: iceArea > 0 ? iceVolume / iceArea : 0, surfaceAlbedo: albedoSum / area,
      ...(ocean ? ocean.diagnostics() : {}),
      ...(land ? { landFraction: landArea / area, landMeanT: landArea > 0 ? landT / landArea : 0, snowFraction: landArea > 0 ? snowArea / landArea : 0, soilWater: landArea > 0 ? soilSum / landArea : 0, runoff: land.budget.runoff / area } : {}),
    };
    model.restartPrecipitation();
    return result;
  };
  model.restartPrecipitation = function restartPrecipitation() {
    moistPhysics.precipitation.fill(0);
    moistPhysics.convectivePrecipitation.fill(0);
    moistPhysics.largeScalePrecipitation.fill(0);
    moistPhysics.fogPrecipitation.fill(0);
    radiation.restartSums();
    model.radiationSteps = 0;
    lastPrecipTime = model.time;
  };

  return model;
}
