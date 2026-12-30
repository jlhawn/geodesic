// One spin-up segment on the GPU engine with the page's configuration:
// continue from the newest <TAG>_dayDDDD.bin in OUT (or start from the
// fresh initial state when there is none), step until MINUTES of wall
// time have passed or DAYS is reached, finishing the simulated day, save a
// binary snapshot and keep the KEEP newest. Logs one line a day to
// <TAG>.log, with the sea-ice extent of each hemisphere (the area of the
// cells at least 15% covered; with the means, a second line gives the
// extent and area of the sea cells on the Sea Ice Index's grids
// (js/seaIceIndex.module.js), the day's mean concentration cut at 15 %, the
// index's daily definition, on each day the recorder sampled), and at the end of the segment the rain,
// vegetation and surface temperature of the regions in BOXES, the
// equatorial Pacific's surface temperatures and thermocline, and the
// convection and equator lines of js/audit.module.js, and exits with 2 on
// NaN. The daily line's ASR (with its part absorbed in the atmosphere),
// OLR and albedo are means over the day's steps, the albedo the day's
// reflected over its incoming sunlight: the last step alone sees the sun
// at the same UTC hour every day, over whatever cloud lies under it then,
// which between runs with different cloud geography moves the albedo by
// up to 0.04 and the fluxes by up to 15 W/m². The radiation's clear-sky
// pass is on unless RADIATION sets clearSkyPass false, and the line gives
// the day-mean shortwave and longwave cloud effects after the albedo
// (SWCRE, ASR less clear-sky ASR; LWCRE, clear-sky OLR less OLR) and the
// clear-sky reflectance (the day's clear-sky reflected over its incoming
// sunlight), then the day-mean sunlight absorbed and net longwave
// (downward less emitted) at the surface of the cells off land (sea ice
// and lakes included), and the sunlight absorbed at the surface of the
// cells poleward of 60° that hold sea ice at the day's end, leads
// included, in each hemisphere. The extents and these iced cells
// (js/seaIceExtent.module.js), like the ice share, leave out a lake the
// lake model holds, and the extents' text then ends "lakes left out"; with
// the lake model off a lake is sea and its ice counts. After the
// precipitation it gives the day-mean fog (what
// settled or deposited out of the lowest layer) globally, over land and
// over sea, and the cells with more than 0.1 mm/d; a second line gives the
// lowest layer's cloud water at the day's end over the cells holding more
// than 0.01 g/kg. The
// state saved carries the last day's per-cell convective and large-scale
// rain, absorbed sunlight, outgoing longwave, albedo and cloud effects,
// the boundary layer's depth, mixing top, regime and surface buoyancy
// flux, what the next step reads from the last before it computes its
// own (the lowest layer's wind speed, the evaporation and the shallow
// cumulus) and the ocean's restart arrays, so that a run continued from
// a day's snapshot steps on bit for bit as the run that did not stop.
// It also carries the daily means of the sea surface temperature over the
// last SST_WINDOW days and their days (js/sstMeans.module.js), each the
// mean of the ocean's top layer after every ocean step of its day, which
// a day's end adds when the whole day was stepped, and the means over the
// MEANS_WINDOW (30) days to the save of the fields MEANS names
// (js/intervalMeans.module.js: each field sampled every MEANS_EVERY steps
// at the lowest layer and the ocean's top, each day's samples averaged
// into a ring of daily means, the group `means`), the ring starting empty
// with the segment, so that a segment of 30 days or more ends with a full
// window.
//
// SIGTERM or SIGINT stops the segment at the next step that ends an
// ocean step, a held radiation interval (the radiation's radiationEvery)
// and a held drag interval (the model's dragEvery) and exits 0: at a
// day's end it saves <TAG>_dayDDDD.bin as usual, inside a day
// <TAG>_dayDDDD_stepSSSS.bin (DDDD days and SSSS steps done, with
// the running rain and runoff totals the ocean takes its freshwater from
// as differences and, when RECORD is set, the forcing recorder's part of
// the day), which the next segment continues from and deletes once it has
// saved a whole day. Either save at a stop also keeps the means' ring and
// the sums of the day under way, from which the run continuing it carries
// the window on.
// Whole-day names alone count towards KEEP, and only whole-day names match
// the day patterns of the shell drivers.
// The header records the radiation's shortwave scheme and aerosol, the moist
// physics' bergeronAutoconversion and pcapeMinimum, the land's soil and the
// boundary layer's diagnoseFirst, with the RADIATION, MOIST, LAND and
// BOUNDARY_LAYER given, as the options the page starts the state with
// (scripts/stateOptions.mjs).
//
// Environment: N (128), TAG (spin<N>), MINUTES (15), DAYS (none), KEEP (2), OUT
// (runs/), OCEAN (JSON options for the ocean, e.g. '{"closureHours":3}';
// everySteps by default from js/cadence.module.js; iceExchange, '"turbulent"' or an object of
// the constants of js/physics/ice.module.js's ICE_EXCHANGE with a mode, is recorded in the state's header,
// the default among them, and a resumed run whose OCEAN names none takes the one its save was made under:
// the one its header records, or 'instant' where it records none),
// RADIATION (JSON options for the radiation, e.g. '{"cloudSolarAbsorption":0}';
// radiationEvery by default from js/cadence.module.js),
// DRAG_EVERY (the steps the gravity-wave and orographic drags' profiles
// are held for, the model's dragEvery; by default from js/cadence.module.js),
// MOIST (JSON options for the moist physics, e.g. '{"plumeEntrainment":0.15}'),
// BOUNDARY_LAYER (JSON options for the boundary layer, e.g.
// '{"entrainment":{"efficiency":0.3}}'), SURFACE (JSON options for the
// surface layer, e.g. '{"exchange":"fixed"}' for constant coefficients or
// '{"dragCoefficient":1.3e-3}', a fixed sea drag coefficient, which its
// heat and vapour exchange share, and the model top's sponge and Rayleigh
// drag), GRAVITY_WAVES (JSON options for the gravity-wave drag of
// js/physics/gravityWaves.module.js, e.g. '{"flux":3e-3}', or false),
// OROGRAPHY (JSON options for the subgrid orography's drag of
// js/physics/orography.module.js, e.g. '{"constants":"cy41r2"}' for the
// IFS's operational G, GKDRAG 0.3, or false),
// TERRAIN (JSON options for the surface geopotential, see terrainOptions in
// js/geography.module.js, e.g. '{"conserveVolume":true}' to smooth by
// trading volume between land neighbors only, so the sea never enters a
// land cell's smoothing and each land mass keeps its own; without it a run
// keeps the terrain its state records, and a state saved over other
// terrain has its surface pressure moved onto this one; over terrain other
// than the default the sub-grid orography's drag needs the fine grids of a
// geodesic-terrain-cache to rebuild its fields below the surface, and the
// run refuses to start without them),
// LAND (JSON options for the land surface, e.g. '{"treeMoisture":false}';
// a fresh start's land is 'observed' by default: its cover is the observed
// annual maximum of the green fraction and its trees the observed tree
// cover (data/landCover.bin, resampled onto the mesh), free from day 0,
// with only the topsoil carbon held, at the neutral value;
// '{"start":"neutral"}', '{"start":"bare"}' or '{"start":"green"}' hold
// the trees and the carbon at those placeholders instead, see
// START_CODES in js/physics/land.module.js; a spin-up gives
// '{"coverGoal":"observed"}' unless LAND says otherwise, relaxing the
// snow-free cover toward the observed green maximum and the trees toward
// the observed tree cover in place of the bucket's fill and the treeline,
// a goal the page never runs; under snow the trees hold but the cover
// decays over snowDeclineTime unless '{"snowHold":true}' is given;
// '{"coverGoal":"water"}' lets the cover follow the bucket as the page
// does; '{"soilGoal":"observed"}' relaxes the root zone's and the surface
// layer's water of open snow-free land toward CPC's monthly soil moisture
// as a fill fraction (soilGoalTime, 30 days by default), a goal the page
// never runs, kept out of the header's options, and books per cell what it
// added and removed and what the cover goal's observed target changed
// beyond the model's own as land.goalAdded, goalRemoved, goalCover and
// goalTrees in each save, the water in the land's budget as `goal`; a
// save that ends whole days of a segment closes the window those sums
// cover (header goalSince, the window's first day, and goalOpen false) and
// the next segment starts a new one, a save inside a day or at a stop
// leaves it open and the next segment carries it on),
// LAND_JUMPS (the
// model days at whose end land.jump() sets every land cell's topsoil
// carbon, and the trees unless the start was observed, to the
// equilibrium of its own record and ends a fresh
// start's hold, logging the change by land area globally and by 10° band,
// e.g. '365,730'; 'fresh', the default, jumps as the land's record passes
// 365 and 730 days when the land started fresh, which a state saved
// without a record never does; 'none' never),
// DIVERGENCE_DAMPING (the model's DIVERGENCE_DAMPING: the coefficient c of the
// core's divergence damping, the tendency c d²/dt ∇δ with d the mean
// distance between cell centres),
// DYNAMICS (JSON options for the dynamical core, e.g.
// '{"divergenceSurfaces":"hybrid"}' for the divergence damping along hybrid
// σ–p surfaces; see dynamicsOptions in js/dynamics/sigmaCore.module.js),
// ICE (JSON options for the sea ice of js/physics/ice.module.js, e.g.
// '{"areaLossFactor":0.5}', recorded in the state's header with the iceAlbedoPhases the run took; a
// resumed run whose ICE names none takes its save's, false where its header records none),
// RECORD (a directory to write each day's ocean and sea-ice forcing into as
// forcing-DDDD.bin, see js/forcing.module.js), BATCH (1: the steps are queued
// one at a time, and every eighth waits for the device to finish the eight
// before; more: that many steps go to the GPU in one submission, each
// waiting for the one before, byte-identical, for drivers where submitting
// costs more than it does on Metal), LEVELS (bl48: the sigma grid of a
// fresh start, one of SIGMA_GRIDS in js/dynamics/sigmaCore.module.js; a
// run continues on its snapshot's grid), OCEAN_FROM (a state of the same
// N whose ocean, sea ice and sea surface replace the snapshot's, see
// js/oceanHandOff.module.js; the snapshots name it as oceanFrom, and a
// snapshot that already does is continued without replacing again),
// SST_WINDOW (30: the daily means of sea surface temperature the states
// keep; 0 keeps none and adds nothing to the steps),
// MEANS (the fields of js/frames.module.js whose 30-day means the states
// keep, as a JSON list, MEANS in
// js/intervalMeans.module.js by default: sea-level and surface pressure,
// the lowest layer's wind speed, temperature and relative humidity, the
// sea's top-layer temperature, the surface temperature, the last step's
// precipitation rate, column cloud water, the surface's diffuse albedo, the
// sunlight reaching the surface, the outgoing longwave at the top, sea-ice
// thickness and concentration, the eastward and northward surface stress,
// the surface latent and sensible heat fluxes and the 2 m temperature, less any the model's frames
// do not give (the GPU engine's stress needs the implicit drag); 'none' keeps none and
// adds nothing to the steps), MEANS_EVERY (the steps between samples, by
// default 64 samples a day: 8 at N=128; with BATCH above 1 a sample falls
// at the end of each batch that passes a multiple of it),
// SYNC_CMD (a shell command run after every snapshot, forcing file and log
// update with the file's path as $1, see scripts/runControl.mjs),
// STOP_AFTER_STEPS (for tests: stop as on SIGTERM once this many steps
// have run), STRATOSPHERE (1: two more daily lines, the layer-mean
// temperature of every layer above 200 hPa, global and by zone, and those
// layers' winds, see scripts/upperAtmosphere.mjs), TOP_BUDGET (a number of
// steps a day, dividing the day's, at which the zonal-mean budgets of the top
// six layers' wind and temperature are sampled, read out daily as the 'top
// budget' line, see createTopBudget in scripts/upperAtmosphere.mjs; with
// BATCH 1 only), PERTURB (a replicate of a continued run: every θ of the
// snapshot scaled by 1 + PERTURB·u, u uniform in ±1/2 from a fixed seed),
// POLAR_LINES (1, or a file: each whole day's polar sea-ice and cloud
// numbers of scripts/polarLines.mjs as a JSON line, in TAG_polar.jsonl
// beside the log for 1),
// SKIN_WATCH (a path prefix: the sea's daily skin and exchange record of
// scripts/skinWatch.mjs, with its per-cell fields on the SKIN_FIELD_DAYS,
// from the day SKIN_WATCH_FROM).
// A fresh start can take from saved states: FROM, a state at
// the same N, gives the ocean, the land, the sea-surface temperature of
// its mixed layer and the land-surface temperature and, with
// ATMOSPHERE=carry (the default), its atmosphere (pi, theta, u, q, qc and
// the surface temperature, which fresh sea ice takes as its skin) and the
// mixed-layer deck's carried state, remapped onto the run's sigma grid
// when FROM is on another (remapLevels in js/physics/regrid.module.js);
// ATMOSPHERE=fresh starts the atmosphere and the deck from the initial
// state on the run's grid. The sea ice starts fresh and the clock at day
// 0; ICE_FROM=1 takes FROM's sea ice (thickness, concentration, snow, skin
// temperature) too; LAND_FROM, a state at any N, then gives the land.
// Fresh sea ice is SEA_ICE (a file in js/physics/seaIceStart.module.js's
// format; data/seaice_march.bin when it exists: ERA5's March concentration
// with GIOMAS's thickness and snow); SEA_ICE=rule lays it by latitude.
// A fresh start's observed soil water is SOIL_SEED (a file in
// js/geography.module.js's soil-water format, as scripts/soilWater.mjs
// writes with --out), else data/soilwater_march.bin; the saved header's
// soilSeed names the file and its sha256, and a start from FROM or
// LAND_FROM carries that state's. SOIL_SEED is refused with FROM, with
// LAND_FROM, with a land start other than 'observed', and on a
// continuation unless the state records that file.
// Without FROM, the ocean starts from the climatology CLIMATOLOGY (a file
// in js/ocean/climatology.module.js's format; data/woa_march_1deg.bin
// when it exists, the World Ocean Atlas's March) and the sea surface from
// its mixed layer; CLIMATOLOGY=none starts it from the analytic
// climatology under the atmosphere's initial sea surface.
// OCEAN_START=climatology with FROM keeps FROM's atmosphere, land and
// (with ICE_FROM) sea ice but starts the ocean and the open sea's surface
// from the climatology, as a run without FROM does.
// A run from nothing is on FRESH_GEOGRAPHY (js/geography.module.js):
// ETOPO 2022 with the ice sheets and their thickness from
// data/landice_0p25.bin and the land's iceSheetBalance (LAND can turn it
// off), on the n1024 mask with FLake in its lakes (LAKE='{"model":"off"}'
// turns them off; '{"missingBed":"hydrolakes"}' gives the lakes without an
// ETOPO bed HydroLAKES' mean depth in place of 10 m). TOPOGRAPHY,
// ICE_SHEETS, ICE_SHELVES and MASK set its parts
// (TOPOGRAPHY=etopo1 ICE_SHEETS=rule is the geography of the states saved
// before it). A run continued or seeded with FROM keeps its state's
// geography, which the states record.
// scripts/spinup.sh runs segments back to back, scripts/asyncSpinup.sh
// alternates them with ocean-only spin-ups.
import { readFileSync, writeFileSync, readdirSync, renameSync, unlinkSync, appendFileSync, mkdirSync, existsSync } from 'node:fs';
import { basename, dirname } from 'node:path';
import { Grid } from '../js/grid.module.js';
import { stateGrid, gridHeader, savedRelax, savedDryColumns, maskMismatches } from '../js/stateGrid.module.js';
import { createGeography, stateGeography, savedGeography, checkGeography, geographyHeader, readTopography, geographyOptions, FRESH_GEOGRAPHY, surfaceGeopotential, terrainOptions } from '../js/geography.module.js';
import { initializeState } from '../js/physics/init.module.js';
import { createGpuModel } from '../js/gpu/model.gpu.js';
import { decodeState, encodeState, savedLevels } from '../js/stateFile.module.js';
import { sigmaInterfaces, sigmaGridName, R_DRY, CP_DRY, P0 } from '../js/dynamics/sigmaCore.module.js';
import { savedDeckField, DECK_FIELDS, savedMoistField, MOIST_FIELDS, savedRadiationField, RADIATION_FIELDS, regridLand, remapLevels } from '../js/physics/regrid.module.js';
import { placeCumulus, placeCloudIce } from '../js/physics/moist.module.js';
import { readRanges } from '../js/gpu/device.module.js';
import { THERMOCLINE_DENSITY } from '../js/ocean/layered.module.js';
import { createForcingRecorder } from '../js/gpu/forcing.gpu.js';
import { createGpuSstRecorder } from '../js/gpu/sstMeans.gpu.js';
import { createSstRing, SST_WINDOW } from '../js/sstMeans.module.js';
import { createIntervalMeans, meansFields, meansEvery, availableMeans, meansGroup, savedMeansPart, MEANS_WINDOW } from '../js/intervalMeans.module.js';
import { forcingName } from '../js/forcing.module.js';
import { withOceanOf } from '../js/oceanHandOff.module.js';
import { START_CLIMATOLOGY_FILE } from '../js/ocean/climatology.module.js';
import { SEA_ICE_START_FILE, loadSeaIceStart } from '../js/physics/seaIceStart.module.js';
import { seaCells, seaIceExtent, polarIcedCells } from '../js/seaIceExtent.module.js';
import { stopOnSignal, syncAfterSave } from './runControl.mjs';
import { withCadence } from '../js/cadence.module.js';
import { headerOptions, resumeNotes, runTerrain, moveOntoTerrain, requireOwnSubgrid } from './stateOptions.mjs';
import { freshJumpDue } from '../js/physics/land.module.js';
import { balanceLine } from '../js/physics/energyRecord.module.js';
import { convectionLine, equatorLine } from '../js/audit.module.js';
import { upperWindLine, createTopBudget } from './upperAtmosphere.mjs';
import { watchSkin } from './skinWatch.mjs';
import { lakeArrays } from '../js/physics/lake.module.js';
import { loadSavedLand, loadSavedLake, resumedIceExchange, recordedIceExchange } from './savedLand.mjs';
import { savedIceAlbedoPhases, frictionMinimumNote, DEFAULT_ICE_EXCHANGE, DEFAULT_ICE_ALBEDO_PHASES } from '../js/physics/ice.module.js';
import { refuseUnreadOptions } from './optionEnvironment.mjs';
import { startGeography } from './soilWater.mjs';
import { indexCells, seaIceIndexCut } from '../js/seaIceIndex.module.js';
import { polarLine } from './polarLines.mjs';

refuseUnreadOptions(import.meta.url);
const BOXES = {
  sahara: [16, 30, -10, 32], arabia: [16, 30, 38, 55], sahel: [8, 16, -15, 35], india: [15, 28, 72, 88], congo: [-5, 5, 12, 30], amazon: [-10, 3, -70, -50],
  seAsia: [10, 25, 95, 110], borneo: [-4, 7, 108, 119], europe: [45, 55, 0, 30], eastUS: [32, 45, -95, -75], siberia: [55, 65, 60, 120],
  ausInterior: [-30, -20, 120, 145], kalahari: [-27, -20, 17, 25], gobi: [38, 46, 90, 110], usSouthwest: [30, 37, -117, -106], cerrado: [-20, -10, -55, -42],
  ausNorth: [-18, -11, 125, 145], ausEast: [-37, -25, 148, 154], ausSoutheast: [-43, -34, 140, 150], ausWest: [-30, -20, 114, 120], newGuinea: [-11, -1, 130, 151],
};

const N = Number(process.env.N ?? 128), TAG = process.env.TAG ?? `spin${N}`, MINUTES = Number(process.env.MINUTES ?? 15), DAYS = Number(process.env.DAYS ?? Infinity), KEEP = Number(process.env.KEEP ?? 2);
const OUT = process.env.OUT ?? new URL('../runs/', import.meta.url).pathname;
const OCEAN = withCadence({ ocean: JSON.parse(process.env.OCEAN ?? '{}') }, 1350 * 16 / N, N).ocean, LAKE = JSON.parse(process.env.LAKE ?? '{}'), ICE = JSON.parse(process.env.ICE ?? '{}');
if (OCEAN === false) throw new Error('OCEAN is false, and spinup.mjs runs no model without its ocean: give its options as JSON or leave it unset; fixedSst.mjs runs the atmosphere over a fixed sea');
const GIVEN_RADIATION = JSON.parse(process.env.RADIATION ?? '{}'), RADIATION = withCadence({ radiation: { clearSkyPass: true, ...GIVEN_RADIATION } }, 1350 * 16 / N, N).radiation, MOIST = JSON.parse(process.env.MOIST ?? '{}'), BOUNDARY_LAYER = JSON.parse(process.env.BOUNDARY_LAYER ?? '{}'), SURFACE = JSON.parse(process.env.SURFACE ?? '{}'), LAND = JSON.parse(process.env.LAND ?? '{}'), DYNAMICS = JSON.parse(process.env.DYNAMICS ?? '{}'), DAMPING = process.env.DIVERGENCE_DAMPING === undefined ? {} : { divergenceDamping: Number(process.env.DIVERGENCE_DAMPING) };
const GRAVITY_WAVES = process.env.GRAVITY_WAVES === undefined ? {} : { gravityWaves: JSON.parse(process.env.GRAVITY_WAVES) };
const OROGRAPHY = process.env.OROGRAPHY === undefined ? {} : { orography: JSON.parse(process.env.OROGRAPHY) };
const GIVEN_TERRAIN = process.env.TERRAIN === undefined ? undefined : JSON.parse(process.env.TERRAIN);
const DRAG_EVERY = withCadence({ dragEvery: process.env.DRAG_EVERY === undefined ? undefined : Number(process.env.DRAG_EVERY) }, 1350 * 16 / N, N).dragEvery;
const OCEAN_FROM = process.env.OCEAN_FROM, STOP_AFTER_STEPS = Number(process.env.STOP_AFTER_STEPS ?? Infinity);
const SST_DAYS = Number(process.env.SST_WINDOW ?? SST_WINDOW);
if (!(Number.isInteger(SST_DAYS) && SST_DAYS >= 0)) throw new Error(`SST_WINDOW is a number of days, not ${process.env.SST_WINDOW}`);
const ATMOSPHERE = process.env.ATMOSPHERE ?? 'carry', STRATOSPHERE = process.env.STRATOSPHERE === '1';
const LAND_JUMPS = process.env.LAND_JUMPS ?? 'fresh', jumpDays = LAND_JUMPS === 'fresh' || LAND_JUMPS === 'none' ? [] : LAND_JUMPS.split(',').map(Number);
if (jumpDays.some((d) => !(Number.isInteger(d) && d > 0))) throw new Error(`LAND_JUMPS is 'fresh', 'none' or model days such as 365,730, not ${LAND_JUMPS}`);
if (ATMOSPHERE !== 'carry' && ATMOSPHERE !== 'fresh') throw new Error(`ATMOSPHERE is carry or fresh, not ${ATMOSPHERE}`);
const log = (line) => { console.log(line); appendFileSync(`${OUT}/${TAG}.log`, line + '\n'); };
const stop = stopOnSignal(log), hook = syncAfterSave(process.env.SYNC_CMD, log);
const positionOf = (file) => { const [, day, step] = file.match(/_day(\d+)(?:_step(\d+))?\.bin$/); return Number(day) * 1e6 + Number(step ?? 0); };
const inDay = (file) => /_step\d+\.bin$/.test(file);
const snapshots = () => readdirSync(OUT).filter((f) => f.startsWith(`${TAG}_day`) && /_day\d+(?:_step\d+)?\.bin$/.test(f)).sort((a, b) => positionOf(a) - positionOf(b));

const t0 = performance.now();
const existing = snapshots(), file = existing[existing.length - 1];
let saved = file ? await decodeState(new Uint8Array(readFileSync(`${OUT}/${file}`))) : null;
if (saved && saved.N !== N) throw new Error(`${file} is N=${saved.N}`);
if (saved && (saved.given?.ocean === false || saved.options?.ocean === false)) throw new Error(`${file} records no ocean, and spinup.mjs runs no model without its ocean`);
const RESUMED_EXCHANGE = resumedIceExchange(saved, OCEAN), RUN_OCEAN = RESUMED_EXCHANGE === undefined ? OCEAN : { ...OCEAN, iceExchange: RESUMED_EXCHANGE };
const RUN_ICE = saved && ICE.iceAlbedoPhases === undefined ? { ...ICE, iceAlbedoPhases: savedIceAlbedoPhases(saved) } : ICE;
if (RESUMED_EXCHANGE !== undefined) log(`iceExchange ${JSON.stringify(RESUMED_EXCHANGE)}, as ${file} ${recordedIceExchange(saved) === undefined ? 'was made under, recording none' : 'records'}`);
if (RUN_ICE !== ICE) log(`iceAlbedoPhases ${RUN_ICE.iceAlbedoPhases}, as ${file} ${(saved.given?.ice?.iceAlbedoPhases ?? saved.options?.ice?.iceAlbedoPhases) === undefined ? 'was made with, recording none' : 'records'}`);
const exchangeNote = frictionMinimumNote(RUN_OCEAN.iceExchange);
if (exchangeNote) log(exchangeNote);
const PERTURB = Number(process.env.PERTURB ?? 0);
if (saved && PERTURB) {
  let seed = 12345;
  const uniform = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648 - 0.5; };
  saved.theta = Float64Array.from(saved.theta, (x) => x * (1 + PERTURB * uniform()));
}
const levels = saved ? savedLevels(saved) : sigmaInterfaces(process.env.LEVELS ?? 'bl48');
const grid = `${sigmaGridName(levels) ?? 'a saved grid'} (${levels.length - 1} layers)`;
if (saved && process.env.LEVELS && sigmaGridName(levels) !== process.env.LEVELS) throw new Error(`${file} is on ${grid}, not ${process.env.LEVELS}`);
const fallback = new URL(`../${START_CLIMATOLOGY_FILE}`, import.meta.url).pathname, chosen = process.env.CLIMATOLOGY ?? (existsSync(fallback) ? fallback : 'none');
const iceFallback = new URL(`../${SEA_ICE_START_FILE}`, import.meta.url).pathname, iceStart = process.env.SEA_ICE ?? (existsSync(iceFallback) ? iceFallback : 'rule');
const OCEAN_START = process.env.OCEAN_START ?? 'from';
if (OCEAN_START !== 'from' && OCEAN_START !== 'climatology') throw new Error(`OCEAN_START is from or climatology, not ${OCEAN_START}`);
const oceanFromAtlas = !saved && !!process.env.FROM && OCEAN_START === 'climatology';
const climatology = !saved && (!process.env.FROM || oceanFromAtlas) && chosen !== 'none' ? chosen : null;
const fromState = !saved && process.env.FROM ? await decodeState(new Uint8Array(readFileSync(process.env.FROM))) : null;
if (fromState && fromState.N !== N) throw new Error(`FROM ${process.env.FROM} is N=${fromState.N}, not ${N}`);
const base = saved ?? fromState, chosenParts = [['topography', 'TOPOGRAPHY'], ['iceSheets', 'ICE_SHEETS'], ['iceShelves', 'ICE_SHELVES'], ['mask', 'MASK']].filter(([, name]) => process.env[name]);
const GEOGRAPHY = checkGeography({ ...(base ? savedGeography(base) : FRESH_GEOGRAPHY), ...Object.fromEntries(chosenParts.map(([key, name]) => [key, process.env[name]])) });
if (base) for (const [key, value] of Object.entries(savedGeography(base))) if (GEOGRAPHY[key] !== value) throw new Error(`${saved ? file : process.env.FROM} is on ${key} ${value}, not ${GEOGRAPHY[key]}`);
const TERRAIN = runTerrain(GIVEN_TERRAIN, base);
if (GIVEN_TERRAIN === undefined && TERRAIN !== undefined) log(`terrain ${JSON.stringify(TERRAIN)}, as ${saved ? file : process.env.FROM} records`);
const GIVEN_GROUPS = [['boundaryLayer', 'BOUNDARY_LAYER'], ['surface', 'SURFACE'], ['ocean', 'OCEAN'], ['lake', 'LAKE'], ['ice', 'ICE'], ['dynamics', 'DYNAMICS'], ['gravityWaves', 'GRAVITY_WAVES'], ['orography', 'OROGRAPHY']].filter(([, name]) => process.env[name] !== undefined);
if (process.env.BOUNDARY_LAYER !== undefined && JSON.parse(process.env.BOUNDARY_LAYER) === false) throw new Error('BOUNDARY_LAYER is false, and createGpuModel runs no model without the boundary layer: give its options as JSON or leave it unset');
const topography = readTopography(GEOGRAPHY.topography), sheets = geographyOptions(GEOGRAPHY);
let landFromState = !saved && process.env.LAND_FROM ? await decodeState(new Uint8Array(readFileSync(process.env.LAND_FROM))) : null;
const { geography: startingGeography, soilSeed, soilNote } = startGeography(sheets.geography, process.env, { saved, from: fromState, landFrom: landFromState });
const geographyNote = `${GEOGRAPHY.topography}, ${GEOGRAPHY.iceSheets} ice sheets${GEOGRAPHY.iceShelves !== 'land' ? `, ice shelves at ${GEOGRAPHY.iceShelves}` : ''}, ${soilNote}`;
const found = base ? stateGrid(base, topography) : null;
requireOwnSubgrid(TERRAIN, OROGRAPHY.orography);
const { options: OPTIONS, given: GIVEN } = headerOptions({ radiation: GIVEN_RADIATION, moist: MOIST, land: { coverGoal: 'observed', ...LAND }, ...Object.fromEntries(GIVEN_GROUPS.map(([group, name]) => [group, JSON.parse(process.env[name])])), ocean: { ...JSON.parse(process.env.OCEAN ?? '{}'), iceExchange: RUN_OCEAN.iceExchange ?? DEFAULT_ICE_EXCHANGE }, ice: { ...RUN_ICE, iceAlbedoPhases: RUN_ICE.iceAlbedoPhases ?? DEFAULT_ICE_ALBEDO_PHASES }, ...(TERRAIN === undefined ? {} : { terrain: TERRAIN }) });
for (const note of resumeNotes(GIVEN, base, saved ? file : process.env.FROM)) log(note);
const model = await createGpuModel(found ? found.mesh : new Grid(N), { topography, geography: LAND.soilGoal === 'observed' ? { ...startingGeography, soilWaterMonthly: true } : startingGeography, ocean: climatology ? { ...RUN_OCEAN, climatology } : RUN_OCEAN, radiation: RADIATION, moist: MOIST, boundaryLayer: BOUNDARY_LAYER, surface: SURFACE, land: { ...sheets.land, coverGoal: 'observed', ...LAND }, lake: LAKE, ice: RUN_ICE, dynamics: DYNAMICS, ...DAMPING, ...GRAVITY_WAVES, ...OROGRAPHY, ...(TERRAIN === undefined ? {} : { terrain: TERRAIN }), dragEvery: DRAG_EVERY, levels });
const { mesh, core, state } = model;
const meshNote = `${mesh.relax} Lloyd passes${found ? `, ${found.source === 'mask' ? `matched by the coast of ${saved ? file : process.env.FROM}` : found.source === 'header' ? 'as its header records' : 'the default'}` : ''}`;
const C = mesh.nCells, dt = 1350 * 16 / N, perDay = Math.round(86400 / dt), BATCH = Math.max(1, Math.round(Number(process.env.BATCH ?? 1)));
const deepNote = (land) => (model.land.deepWater ? `deep store of ${model.land.deepCapacity} kg/m² under the trees, ${land && land.deep ? 'from the saved land.deep' : 'started at the root zone\'s fill'}` : '');
function rebalanceTerrain(source) {
  const to = TERRAIN ?? true, from = moveOntoTerrain(source, to, { core, mesh, geography: model.geography }, state, model.surfaceGeopotential);
  if (from !== null) log(`surface pressure moved from terrain ${JSON.stringify(from)} onto ${JSON.stringify(to)}`);
}

function loadSaved(saved) {
  ['pi', 'theta', 'u', 'surfaceT', 'q', 'qc', 'ice'].forEach((name, a) => state[a].set(saved[name]));
  model.seaIce.load(state[6], saved.concentration ?? null, saved.brine ?? null, saved);
  for (const field of Object.keys(DECK_FIELDS)) model.radiation[field].set(savedDeckField(saved, field, model));
  for (const field of Object.keys(MOIST_FIELDS)) model.moist[field].set(savedMoistField(saved, field, model));
  for (const field of Object.keys(RADIATION_FIELDS)) model.radiation[field].set(savedRadiationField(saved, field, model));
  if (saved.boundaryDepth) model.boundaryLayer.depth.set(saved.boundaryDepth);
  if (saved.mixingTop) model.boundaryLayer.mixingTop.set(saved.mixingTop);
  if (saved.boundaryRegime) model.boundaryLayer.regime.set(saved.boundaryRegime);
  if (saved.boundaryBuoyancy) model.boundaryLayer.buoyancyFlux.set(saved.boundaryBuoyancy);
  if (saved.windSpeed) model.surface.windSpeed.set(saved.windSpeed);
  if (model.seaFlow) { if (saved.seaFlow && saved.seaFlow.length === model.seaFlow.length) model.seaFlow.set(saved.seaFlow); else model.seaFlow.fill(0); }
  if (saved.evaporation) model.radiation.evaporation.set(saved.evaporation);
  if (saved.exchangeHeat && model.exchange && !model.exchange.fixed) model.exchange.heat.set(saved.exchangeHeat);
  if (saved.exchangeWind && model.exchange) model.exchange.wind.set(saved.exchangeWind);
  if (model.skin) model.skin.load(saved);
  placeCumulus(model, saved);
  placeCloudIce(model, saved);
  if (model.aerosol?.prognostic) model.aerosol.load(saved.prognosticDust, saved.prognosticSalt, state[0], saved.prognosticBio, saved.prognosticSmoke, saved.prognosticDms);
  if (saved.subcloudVirtual && saved.subcloudVirtual.length === model.moist.subcloudVirtual.length) model.moist.subcloudVirtual.set(saved.subcloudVirtual); else model.moist.subcloudVirtual.fill(0);
  model.time = saved.time;
  rebalanceTerrain(saved);
  model.load();
  model.ocean.load(saved.ocean, state[3], state[6]);
  loadSavedLand(model, saved);
  const lakes = loadSavedLake(model, saved);
  if (saved.energyRecord) model.energyRecord.load(saved.energyRecord);
  return lakes;
}
let startStep = 0, oceanYears = 0, oceanFrom = null;
if (saved) {
  startStep = saved.step ?? 0;
  oceanYears = saved.oceanYears ?? 0;
  oceanFrom = saved.oceanFrom ?? null;
  if (OCEAN_FROM && oceanFrom === basename(OCEAN_FROM)) log(`${file} already carries the ocean of ${OCEAN_FROM}`);
  else if (OCEAN_FROM) {
    const alone = await decodeState(new Uint8Array(readFileSync(OCEAN_FROM))), aloneDry = savedDryColumns(alone);
    if (savedRelax(alone) !== null ? savedRelax(alone) !== mesh.relax : aloneDry && maskMismatches(aloneDry, model.geography.land) > 0) throw new Error(`${OCEAN_FROM} was not made on this run's mesh of ${mesh.relax} Lloyd passes`);
    saved = withOceanOf(saved, alone, model.geography.land);
    oceanYears = saved.oceanYears;
    oceanFrom = basename(OCEAN_FROM);
    log(`ocean, sea ice and sea surface of ${file} replaced by those of ${OCEAN_FROM} (day ${alone.day}, ${alone.oceanYears ?? 0} years alone; ${oceanYears} in all)`);
  }
  await loadSaved(saved);
  if (model.land.goaled && !saved.goalOpen) await model.land.resetIncrements();
  if (model.land.deepWater) log(`land: ${deepNote(saved.land)}`);
  log(`--- ${new Date().toISOString()} continuing from ${file} (day ${saved.day}${startStep ? `, step ${startStep} of ${perDay}` : ''}) on ${grid}, mesh of ${meshNote}, ${geographyNote}, after ${((performance.now() - t0) / 1000).toFixed(0)} s of setup`);
} else {
  if (OCEAN_FROM) throw new Error(`OCEAN_FROM needs a ${TAG}_dayDDDD.bin in ${OUT} to hand the ocean to`);
  initializeState(model, { geostrophic: !model.surfaceGeopotential, seaIce: iceStart === 'rule' ? null : await loadSeaIceStart(iceStart) }).forEach((values, a) => state[a].set(values));
  for (let i = 0; i < C; i++) if (model.geography.land[i]) state[6][i] = 0;
  const from = fromState, iceFrom = !!from && process.env.ICE_FROM === '1';
  if (!iceFrom) log(`sea ice ${iceStart === 'rule' ? 'laid by latitude' : `from ${iceStart}`}`);
  const fromLevels = from ? savedLevels(from) : null, fromGrid = from ? sigmaGridName(fromLevels) ?? 'a saved grid' : null;
  let atmosphere = `a fresh atmosphere on ${grid}`;
  if (from) {
    if (ATMOSPHERE === 'carry') {
      const { pi, theta, u, q, qc } = remapLevels(fromLevels, levels, from, mesh);
      [pi, theta, u, from.surfaceT, q, qc].forEach((values, a) => { if (values) state[a].set(values); });
      for (const field of Object.keys(DECK_FIELDS)) model.radiation[field].set(savedDeckField(from, field, model));
      for (const field of Object.keys(MOIST_FIELDS)) model.moist[field].set(savedMoistField(from, field, model));
      for (const field of Object.keys(RADIATION_FIELDS)) model.radiation[field].set(savedRadiationField(from, field, model));
      const same = fromLevels.length === levels.length && fromLevels.every((sigma, k) => sigma === levels[k]);
      atmosphere = `its atmosphere${same ? '' : ` remapped from ${fromGrid}`} on ${grid} and its deck`;
    }
    const land = model.geography.land;
    for (let i = 0; i < C; i++) {
      if (land[i]) { state[3][i] = from.surfaceT[i]; continue; }
      if (iceFrom) state[6][i] = from.ice[i];
      if (iceFrom && state[6][i] > 0) state[3][i] = from.surfaceT[i];
      else if (!oceanFromAtlas && !(state[6][i] > 0) && from.ocean.h[i] > 1) state[3][i] = from.ocean.T[i];
    }
    if (iceFrom) model.seaIce.load(state[6], from.concentration ?? null, from.brine && from.brine.length === C ? from.brine : null, from.N === N ? from : { surfaceT: state[3], snow: from.land?.snow });
  }
  if (from && ATMOSPHERE === 'carry') rebalanceTerrain(from);
  placeCloudIce(model, null);
  if (model.aerosol?.prognostic) model.aerosol.load(null, null, state[0], null, null, null);
  model.load();
  if (from) {
    const started = oceanFromAtlas ? model.ocean.initialize(state[3], state[6]) : null;
    if (!oceanFromAtlas) model.ocean.load(from.ocean, state[3], state[6]);
    model.land.load(from.land, iceFrom ? state[6] : null, model.time, state[3]);
    log(`seeded from ${process.env.FROM} (N=${from.N}, day ${from.day}, ${fromGrid}): ${oceanFromAtlas ? '' : 'the ocean, '}the land (soil, snow, ${from.land.snowAlbedo ? 'snow albedo, ' : ''}${from.land.vegetation ? 'vegetation, ' : ''}${from.land.canopy ? 'standing cover, ' : ''}${from.land.seasonLength ? 'season means, ' : ''}${from.land.surface ? 'surface water, ' : ''}surface temperature)${oceanFromAtlas ? '' : ' and the sea-surface temperature of its mixed layer'}, ${iceFrom ? 'and its sea ice (thickness, concentration, snow, skin temperature)' : 'with fresh sea ice'}; ${atmosphere}; the clock at day 0`);
    if (started) log(`ocean and the open sea's surface from ${climatology}: ${started.atlas} sea cells, ${started.analytic} from the analytic climatology where it has no water`);
  } else {
    const started = model.ocean.initialize(state[3], state[6]);
    model.land.initialize(model.time);
    log(started ? `ocean and sea surface from ${climatology}: ${started.atlas} sea cells, ${started.analytic} from the analytic climatology where it has no water` : 'ocean from the analytic climatology');
  }
  if (landFromState) {
    const seed = landFromState;
    const seedGeography = stateGeography(seed), sameGround = JSON.stringify(seedGeography.record) === JSON.stringify(GEOGRAPHY);
    const sourceMesh = seed.N === N ? mesh : stateGrid(seed, seedGeography.topography).mesh;
    const source = { mesh: sourceMesh, geography: seed.N === N && sameGround ? model.geography : createGeography(sourceMesh, seedGeography.topography, seedGeography.geography) };
    model.land.load(regridLand(source, { mesh, geography: model.geography, land: model.land }, seed.land, null, { ice: seed.ice, surfaceT: seed.surfaceT }), state[6], model.time, state[3]);
    log(`land seeded from ${process.env.LAND_FROM} (N=${seed.N}, day ${seed.day})`);
    landFromState = null;
  }
  const { record } = model.land, held = ['', 'the trees at half the cover and the topsoil carbon at', 'no trees and the topsoil carbon at', 'the trees at the cover times their record\'s factor and the topsoil carbon at', 'the topsoil carbon, the trees free, at'][record[1]];
  log(`land: record ${record[0] < 0 ? 'taken over (exponential means)' : `${(record[0] / 86400).toFixed(0)} days old`}${held ? `, ${['', 'neutral', 'bare', 'green', 'observed'][record[2]]} start holding ${held} ${Object.values(model.land.placeholders)[record[1] - 1].carbon.toFixed(3)} kg/m²` : ''}; jumps ${LAND_JUMPS === 'fresh' ? (record[2] >= 1 ? 'as the record passes 365 and 730 days' : 'none (the land did not start fresh)') : LAND_JUMPS}${model.land.deepWater ? `; ${deepNote(process.env.LAND_FROM ? null : fromState ? fromState.land : null)}` : ''}`);
  log(`--- ${new Date().toISOString()} fresh start at N=${N} on ${grid}, mesh of ${meshNote}, ${geographyNote} (${C} cells, dt ${dt} s, ${perDay} steps a day) after ${((performance.now() - t0) / 1000).toFixed(0)} s of setup`);
}
const everySteps = model.oceanEngine ? model.oceanEngine.everySteps : 1, radiationEvery = model.gpu.physics.radiationEvery;
const gcd = (a, b) => (b ? gcd(b, a % b) : a), lcm = (a, b) => a * b / gcd(a, b), cadence = lcm(lcm(everySteps, radiationEvery), DRAG_EVERY);
if (startStep % everySteps) throw new Error(`the snapshot stopped at step ${startStep}, off the ocean's ${everySteps}-step cadence`);

const deg = 180 / Math.PI, land = model.geography.land, seaCell = seaCells(model);
const onIndexGrids = indexCells(mesh, model.geography), seaIceCut = (concentration) => seaIceIndexCut(mesh, onIndexGrids, concentration);
const inBox = Object.fromEntries(Object.entries(BOXES).map(([k, [a, b, c, e]]) => [k, [...Array(C).keys()].filter((i) => land[i] && mesh.latCell[i] * deg >= a && mesh.latCell[i] * deg <= b && mesh.lonCell[i] * deg >= c && mesh.lonCell[i] * deg <= e)]));
const PH = model.gpu.layout.PH;
const split = { convective: new Float64Array(C), largeScale: new Float64Array(C), wet: new Float64Array(C), seconds: 0 };
let splitTime = model.time;
const readSplit = async () => {
  const time = model.time, read = readRanges(model.gpu.device, model.gpu.buffers.PH, [{ offset: PH.CONVMEAN, length: C }, { offset: PH.CONDMEAN, length: C }, { offset: PH.FOGMEAN, length: C }]);
  const [convective, largeScale, fog] = await read;
  split.fog = fog;
  const seconds = time - splitTime, days = seconds / 86400;
  splitTime = time;
  if (!(seconds > 0)) return;
  for (let i = 0; i < C; i++) { split.convective[i] += days * convective[i]; split.largeScale[i] += days * largeScale[i]; if (convective[i] > 0) split.wet[i] += days; }
  split.seconds += seconds;
};
const fogLine = () => {
  let all = 0, onLand = 0, landArea = 0, seaArea = 0, onSea = 0, cells = 0, there = 0;
  for (let i = 0; i < C; i++) {
    const a = mesh.areaCell[i], f = split.fog ? split.fog[i] : 0;
    all += a * f;
    if (land[i]) { onLand += a * f; landArea += a; } else { onSea += a * f; seaArea += a; }
    if (f > 0.1) { cells++; there += f; }
  }
  return `fog ${(all / (landArea + seaArea)).toFixed(3)} mm/d global (land ${(onLand / landArea).toFixed(3)}, sea ${(onSea / seaArea).toFixed(3)}; ${cells} cells over 0.1 mm/d, mean there ${(cells ? there / cells : 0).toFixed(3)} mm/d)`;
};
const lowestCloudLine = async (day) => {
  const K = levels.length - 1, [qc] = await readRanges(model.gpu.device, model.gpu.buffers.S, [{ offset: model.gpu.layout.S.QC + (K - 1) * C, length: C }]);
  const foggy = Array.from(qc).filter((x) => x > 1e-5).sort((a, b) => a - b), at = (p) => (foggy.length ? 1e3 * foggy[Math.min(foggy.length - 1, Math.floor(p * foggy.length))] : 0);
  const over = (x) => foggy.filter((v) => v > x).length;
  return `lowest-layer cloud day ${day}: ${foggy.length} cells over 0.01 g/kg, p50 ${at(0.5).toFixed(3)} p90 ${at(0.9).toFixed(3)} p99 ${at(0.99).toFixed(3)} max ${(foggy.length ? 1e3 * foggy[foggy.length - 1] : 0).toFixed(3)} g/kg; over 0.5/1/5 g/kg ${over(5e-4)}/${over(1e-3)}/${over(5e-3)} cells`;
};
const iceArea = async () => { const { fields } = await model.beginFrame({ fields: ['concentration', 'ice'] }); return [...seaIceExtent(mesh, seaCell, fields.concentration), fields.ice]; };
await model.diagnostics();
if (startStep && saved.rainTotal) model.writeFreshwater(saved);
const MEANS_FIELDS_FOR_POLAR = ['concentration', 'ice', 'surfaceT', 'shortwave', 'cloud', 't2m'];
const RECORD = process.env.RECORD;
const POLAR_LINES = process.env.POLAR_LINES ? (process.env.POLAR_LINES === '1' ? `${OUT}/${TAG}_polar.jsonl` : process.env.POLAR_LINES) : null;
if (POLAR_LINES && !(MEANS_FIELDS_FOR_POLAR.every((name) => meansFields(process.env.MEANS).includes(name)))) throw new Error(`POLAR_LINES reads the day means of ${MEANS_FIELDS_FOR_POLAR.join(', ')}`);
if (POLAR_LINES && !RADIATION.clearSkyPass) throw new Error('POLAR_LINES reads the clear-sky pass: leave RADIATION.clearSkyPass on');
if (POLAR_LINES) mkdirSync(dirname(POLAR_LINES), { recursive: true });
if (RECORD) mkdirSync(RECORD, { recursive: true });
const partOfDay = RECORD && startStep && saved.forcingSums ? { sums: saved.forcingSums, steps: saved.forcingSteps, oceanSteps: saved.forcingOceanSteps, seconds: saved.forcingSeconds, rain: saved.forcingRain, runoff: saved.forcingRunoff } : null;
if (RECORD && startStep && !partOfDay) log(`the snapshot holds no recorded part of its day, so forcing day ${saved.day + 1} covers its last ${perDay - startStep} steps alone`);
const recorder = RECORD ? await createForcingRecorder(model, partOfDay) : null;
const sstRing = SST_DAYS && model.oceanEngine ? createSstRing(C, saved, SST_DAYS) : null, oceanSteps = perDay / everySteps;
const sstPart = sstRing && startStep && saved.sstSum && saved.sstSamples === startStep / everySteps ? { sum: saved.sstSum, samples: saved.sstSamples } : null;
const sstRecorder = sstRing ? createGpuSstRecorder(model, sstPart) : null;
if (sstRing) {
  const held = sstRing.days, span = held.length ? `days ${held[0]}–${held[held.length - 1]}` : 'none yet';
  log(`SST means: the daily mean of the ocean's top layer over its ${oceanSteps} steps a day, the last ${SST_DAYS} days kept (${span})${startStep && !sstPart ? `; day ${saved.day + 1}'s covers only its last ${perDay - startStep} steps and stays out` : ''}`);
}
const ASKED_MEANS = meansFields(process.env.MEANS), MEANS = availableMeans(model, ASKED_MEANS), unoffered = ASKED_MEANS.filter((name) => !MEANS.includes(name)), MEANS_EVERY = process.env.MEANS_EVERY === undefined ? meansEvery(dt) : Number(process.env.MEANS_EVERY);
if (!(Number.isInteger(MEANS_EVERY) && MEANS_EVERY >= 1)) throw new Error(`MEANS_EVERY is a whole number of steps, not ${process.env.MEANS_EVERY}`);
if (unoffered.length && process.env.MEANS) throw new Error(`MEANS names ${unoffered.join(', ')}, which this model's frames do not give`);
const meansPart = MEANS.length ? savedMeansPart(saved) : null, meansGoOn = !!meansPart && meansPart.every === MEANS_EVERY && meansPart.fields.join() === MEANS.join();
const meansRecorder = MEANS.length ? createIntervalMeans(model, { fields: MEANS, every: MEANS_EVERY, offset: startStep, from: meansGoOn ? meansPart : null }) : null;
if (meansRecorder) log(`means over the ${MEANS_WINDOW} days to each save: ${MEANS.join(', ')}, every ${MEANS_EVERY} steps (${(perDay / MEANS_EVERY).toFixed(1)} a day)${unoffered.length ? `, without ${unoffered.join(' and ')}, which this model's frames do not give` : ''}${meansGoOn ? `, carrying on the ring of ${file} (${meansPart.days.length} days, and ${meansPart.daySamples} samples of the day under way)` : startStep ? `; ${file} carries no ring of these fields, so the window starts with the next day` : ''}`);
if (stop.requested) { log(`stopped by ${stop.requested} before the first step; nothing to save`); await hook.drain(); process.exit(0); }
const start = performance.now();
const day0 = Math.round((model.time - startStep * dt) / 86400);
let day = day0, step = startStep, dayStart = startStep, taken = 0, iceNorth = 0, iceSouth = 0;
const goaled = !!model.land?.goaled, goalSince = goaled && saved?.goalOpen ? saved.goalSince : day0;
log(`ASR, atmosphere, OLR and albedo below are day means over the day's ${perDay} steps${startStep ? ` (day ${day0 + 1}'s over its last ${perDay - startStep})` : ''}, the albedo the day's reflected over its incoming sunlight${RADIATION.clearSkyPass ? ', and so are SWCRE and LWCRE, the shortwave (ASR less clear-sky ASR) and longwave (clear-sky OLR less OLR) cloud effects' : ''}`);
const halted = () => stop.requested || taken >= STOP_AFTER_STEPS;
const TOP_BUDGET = Number(process.env.TOP_BUDGET ?? 0), budget = TOP_BUDGET ? createTopBudget(mesh, levels, { surface: SURFACE }) : null;
let budgetArmed = false;
if (budget) {
  if (BATCH !== 1 || perDay % TOP_BUDGET) throw new Error(`TOP_BUDGET needs BATCH 1 and a number of samples dividing the day's ${perDay} steps`);
  const S = model.gpu.layout.S, top = 6 * C, ocean = model.gpu.hooks.beforePhysics;
  let before = null;
  model.gpu.hooks.beforePhysics = async (dt, n) => {
    if (ocean) await ocean(dt, n);
    if (budgetArmed) [before] = await readRanges(model.gpu.device, model.gpu.buffers.S, [{ offset: S.TH, length: top }]);
  };
  model.gpu.hooks.afterPhysics = async (dt) => {
    if (!budgetArmed) return;
    const [after, pi] = await readRanges(model.gpu.device, model.gpu.buffers.S, [{ offset: S.TH, length: top }, { offset: S.PI, length: C }]);
    const [east] = await readRanges(model.gpu.device, model.gpu.buffers.PH, [{ offset: PH.GWE, length: top }]);
    budget.radiation(before, after, pi, dt);
    budget.waves(east);
  };
  await model.sync();
  budget.start(state, model.time);
}
if (process.env.SKIN_WATCH) watchSkin(model, { prefix: process.env.SKIN_WATCH, sea: (i) => !land[i], surface: SURFACE, fieldDays: (process.env.SKIN_FIELD_DAYS ?? '').split(',').filter(Boolean), from: Number(process.env.SKIN_WATCH_FROM ?? 0) });
const ZONES = [['global', -90, 90], ['20S-20N', -20, 20], ['35-55N', 35, 55], ['35-55S', -55, -35], ['70-90N', 70, 90], ['70-90S', -90, -70]];
function stratosphereLine(day) {
  const kappa = R_DRY / CP_DRY, K = levels.length - 1, rows = [];
  for (let k = 0; k < K && 0.5 * (levels[k] + levels[k + 1]) < 0.2; k++) {
    const shape = (levels[k + 1] ** (1 + kappa) - levels[k] ** (1 + kappa)) / ((1 + kappa) * (levels[k + 1] - levels[k]));
    const means = ZONES.map(([, a, b]) => {
      let sum = 0, area = 0;
      for (let i = 0; i < C; i++) { const lat = mesh.latCell[i] * deg; if (lat < a || lat > b) continue; sum += mesh.areaCell[i] * state[1][k * C + i] * (state[0][i] / P0) ** kappa * shape; area += mesh.areaCell[i]; }
      return (sum / area).toFixed(1);
    });
    rows.push(`${(500 * (levels[k] + levels[k + 1])).toPrecision(3)} hPa ${means.join('/')}`);
  }
  return `stratosphere day ${day}, layer-mean temperature (K; ${ZONES.map(([name]) => name).join('/')}), layers at their pressure under 1000 hPa: ${rows.join('; ')}`;
}
const band = (b) => `${Math.abs(b.from)}${b.from > 0 ? 'N' : b.from < 0 ? 'S' : ''}–${Math.abs(b.to)}${b.to > 0 ? 'N' : b.to < 0 ? 'S' : ''}`;
const change = ([before, after], digits) => `${before.toFixed(digits)} → ${after.toFixed(digits)}`;
const jumpLine = (day, r) => `land jump at the end of day ${day} (record ${r.age < 0 ? 'taken over (exponential means)' : `${(r.age / 86400).toFixed(2)} days`}): land means trees ${change(r.global.trees, 3)}, topsoil carbon ${change(r.global.carbon, 2)} kg/m², dry soil albedo ${change(r.global.dry, 3)}, land albedo ${change(r.global.albedo, 3)}; by band (share of the land: trees, carbon, land albedo) ${r.bands.map((b) => `${band(b)} (${b.share.toFixed(3)}: ${change(b.trees, 2)}, ${change(b.carbon, 1)}, ${change(b.albedo, 3)})`).join(', ')}`;
/*
 * A day's end queues the reads of the day's numbers and resolves, once
 * the forcing recorder has written and cleared its day (it takes the
 * land's runoff from the diagnostics, so it waits for them), to `landed`,
 * which logs the day's lines as they arrive, and `ready`, after which the
 * next day's steps may be queued behind those reads: at once, unless a
 * land jump must read and rewrite the land or the top budget is kept.
 */
async function dayEnd(day, stepsToday, jump) {
  const time = model.time;
  const sums = readRanges(model.gpu.device, model.gpu.buffers.PH, [{ offset: PH.ABSSUM, length: C }, { offset: PH.ATMSUM, length: C }, { offset: PH.LWSFCSUM, length: C }]);
  const polarRead = POLAR_LINES ? readRanges(model.gpu.device, model.gpu.buffers.PH, [{ offset: PH.SNOW, length: C }, { offset: PH.SNOWALB, length: C }, { offset: PH.ABSCLRSUM, length: C }]) : null;
  const diagnosed = model.diagnostics(), splitRead = readSplit(), sstDay = sstRecorder ? sstRecorder.day() : null;
  meansRecorder?.day();
  if (recorder) {
    await diagnosed;
    const file = `${RECORD}/${forcingName(day)}`;
    writeFileSync(`${file}.partial`, await recorder.day(day));
    renameSync(`${file}.partial`, file);
    hook.after(file);
  }
  const dayIce = meansRecorder && MEANS.includes('concentration') && stepsToday === perDay ? meansRecorder.latest() : null;
  const ice = iceArea(), lowest = lowestCloudLine(day), synced = STRATOSPHERE || budget ? model.sync() : null;
  const landed = (async () => {
    const [absorbedSum, atmosphereSum, longwaveSum] = await sums;
    let seaSolar = 0, seaLongwave = 0, seaArea = 0;
    for (let i = 0; i < C; i++) if (!land[i]) { seaSolar += mesh.areaCell[i] * (absorbedSum[i] - atmosphereSum[i]); seaLongwave += mesh.areaCell[i] * longwaveSum[i]; seaArea += mesh.areaCell[i]; }
    seaSolar /= seaArea * stepsToday;
    seaLongwave /= seaArea * stepsToday;
    const d = await diagnosed;
    model.energyRecord.add(day, stepsToday === perDay && d.meanSteps === perDay ? { asr: d.absorbedSolar, olr: d.outgoingLongwave, ts: d.meanSurfaceT } : null);
    await splitRead;
    const [north, south, iceNow] = await ice;
    const iceSolar = [0, 0], icedArea = [0, 0];
    for (const i of polarIcedCells(mesh, seaCell, iceNow)) { const s = mesh.latCell[i] > 0 ? 0 : 1; iceSolar[s] += mesh.areaCell[i] * (absorbedSum[i] - atmosphereSum[i]); icedArea[s] += mesh.areaCell[i]; }
    const iceSurface = iceSolar.map((x, s) => (icedArea[s] > 0 ? x / (icedArea[s] * stepsToday) : 0));
    iceNorth += north; iceSouth += south;
    const iceDay = dayIce ? await dayIce : null, seaIceDay = iceDay ? seaIceCut(iceDay.values.concentration) : null;
    if (polarRead && iceDay) { const [snow, snowAlbedo, clear] = await polarRead; appendFileSync(POLAR_LINES, JSON.stringify(polarLine({ mesh, land, day, steps: stepsToday, values: iceDay.values, snow, snowAlbedo, absorbed: absorbedSum, atmosphere: atmosphereSum, clear })) + '\n'); }
    const minutes = (performance.now() - start) / 60000;
    log(`day ${day} (${minutes.toFixed(1)} min): Ts ${(d.meanSurfaceT - 273.15).toFixed(2)} °C, ASR ${d.absorbedSolar.toFixed(1)} (atmosphere ${d.atmosphereSolar.toFixed(1)}) OLR ${d.outgoingLongwave.toFixed(1)} W/m², ps ${(d.piMin / 100).toFixed(0)}–${(d.piMax / 100).toFixed(0)} hPa, max wind ${d.maxWind.toFixed(1)} m/s, precip ${(86400 * d.precipitation).toFixed(2)} mm/d, ${fogLine()}, ice ${(100 * d.iceFraction).toFixed(1)}% (N ${north.toFixed(1)} S ${south.toFixed(1)} Mkm²${model.lake ? ', lakes left out' : ''}), albedo ${d.planetaryAlbedo.toFixed(3)}, ${d.shortwaveCloudEffect === undefined ? '' : `SWCRE ${d.shortwaveCloudEffect.toFixed(1)} LWCRE ${d.longwaveCloudEffect.toFixed(1)}, clear-sky reflectance ${(1 - d.clearAbsorbedSolar * (1 - d.planetaryAlbedo) / d.absorbedSolar).toFixed(4)}, `}sea surface shortwave ${seaSolar.toFixed(1)} net longwave ${seaLongwave.toFixed(1)} W/m² (iced cells poleward of 60°: N ${iceSurface[0].toFixed(1)} S ${iceSurface[1].toFixed(1)}), ocean h1 ${d.oceanUpperDepth.toFixed(0)} m, interior ${(d.oceanInteriorT - 273.15).toFixed(2)} °C, currents ≤ ${d.oceanSpeed.toFixed(2)} m/s, transport ${d.oceanTransport.toFixed(0)} Sv, clamped ${d.oceanLimited}; balance ${balanceLine(model.energyRecord)} W/m²`);
    if (seaIceDay) log(`sea ice on day ${day}'s mean concentration, sea cells on the index's grids, 15 %: N extent ${seaIceDay.N.extent.toFixed(2)} area ${seaIceDay.N.area.toFixed(2)}, S extent ${seaIceDay.S.extent.toFixed(2)} area ${seaIceDay.S.area.toFixed(2)} Mkm²`);
    log(await lowest);
    if (sstDay) {
      const { mean, samples } = await sstDay;
      if (samples === oceanSteps) sstRing.push(day, mean); else log(`SST mean of day ${day} over ${samples} of its ${oceanSteps} ocean steps left out; the window starts again`);
    }
    if (STRATOSPHERE) { await synced; await nextTurn(); log(stratosphereLine(day)); await nextTurn(); log(upperWindLine(mesh, levels, state, dt, day)); }
    if (budget) { await synced; log(budget.line(day, state, time)); }
    if (!Number.isFinite(d.meanSurfaceT) || !Number.isFinite(d.maxWind) || !Number.isFinite(d.oceanSpeed)) { log(`NaN on day ${day}; stopping`); await hook.drain(); process.exit(2); }
    if (jump) log(jumpLine(day, await model.land.jump()));
  })();
  return { landed, ready: jump || budget ? landed : null };
}
/*
 * The day's lines that take long to work out wait for the stepping to
 * reach its next settle, so that each is worked out while the device runs
 * the steps queued before it; outside the stepping they go at once.
 */
let stepping = false, turn = null;
const nextTurn = () => (stepping ? (turn ??= Promise.withResolvers()).promise : Promise.resolve());
function passTurn() { const held = turn; turn = null; held?.resolve(); }
let landAge = model.land.record[0], ended = null;
for (;;) {
  stepping = true;
  if (BATCH === 1) {
    while (step < perDay) {
      budgetArmed = !!budget && (step + 1) % (perDay / TOP_BUDGET) === 0;
      await model.step(dt); recorder?.step(); sstRecorder?.step(); meansRecorder?.step(); step++; taken++;
      if (budgetArmed) { await model.sync(); budget.sample(state); budgetArmed = false; }
      if (step % 8 === 0) { await model.settleBehind(); passTurn(); }
      if (halted() && step % cadence === 0) break;
    }
  } else {
    while (step < perDay) {
      const count = Math.min(BATCH, perDay - step);
      await model.stepBatch(count, dt, recorder || sstRecorder ? () => { recorder?.step(); sstRecorder?.step(); } : null, false);
      meansRecorder?.step(count);
      await model.settleBehind();
      passTurn();
      step += count; taken += count;
      if (halted() && step % cadence === 0) break;
    }
  }
  stepping = false;
  passTurn();
  if (step < perDay) break;
  await ended?.landed;
  const stepsToday = perDay - dayStart;
  step = 0; dayStart = 0;
  day++;
  ended = await dayEnd(day, stepsToday, jumpDays.includes(day) || (LAND_JUMPS === 'fresh' && freshJumpDue(model.land.record, landAge, model.land.record[0])));
  await ended.ready;
  landAge = model.land.record[0];
  if ((performance.now() - start) / 60000 >= MINUTES || day >= DAYS || halted()) break;
}
await ended?.landed;

const partial = step ? await model.readFreshwater() : {};
const ocean = await model.ocean.serialize({ restart: true });
if (step && recorder) {
  await model.diagnostics();
  const part = await recorder.checkpoint();
  Object.assign(partial, { forcingSteps: part.steps, forcingOceanSteps: part.oceanSteps, forcingSeconds: part.seconds, forcingSums: part.sums, forcingRain: part.rain, forcingRunoff: part.runoff });
}
await model.sync();
const sstFields = sstRing ? { ...sstRing.serialize(), ...(step ? await sstRecorder.checkpoint().then(({ sum, samples }) => ({ sstSum: sum, sstSamples: samples })) : {}) } : {};
const meansSaved = meansRecorder ? meansGroup(await meansRecorder.checkpoint(), { inside: !!step || !!halted() }) : {};
const days = day - day0;
const windowOpen = !!step || !!halted();
const landState = await model.land.serialize(), lakeState = model.lake ? lakeArrays(await model.lake.serialize()) : {};
const kT = ocean.densities.filter((r) => r < THERMOCLINE_DENSITY).length;
const sea = (a, b, c, e) => [...Array(C).keys()].filter((i) => !land[i] && mesh.latCell[i] * deg >= a && mesh.latCell[i] * deg <= b && (c <= e ? mesh.lonCell[i] * deg >= c && mesh.lonCell[i] * deg <= e : mesh.lonCell[i] * deg >= c || mesh.lonCell[i] * deg <= e));
const meanOf = (cells, f) => cells.reduce((s, i) => s + f(i), 0) / Math.max(1, cells.length);
const sst = (cells) => meanOf(cells, (i) => ocean.T[i] - 273.15), classTop = (cells) => meanOf(cells, (i) => { let d = 0; for (let k = 0; k <= kT; k++) d += ocean.h[k * C + i]; return d; });
const warmPool = sea(-10, 10, 120, 160), coldTongue = sea(-2, 2, -110, -90), westPacific = sea(-5, 5, 140, 170), eastPacific = sea(-5, 5, -120, -90);
if (days > 0 && !step) {
  const splitDays = split.seconds / 86400, rainOf = (i) => (split.convective[i] + split.largeScale[i]) / splitDays;
  log(`regions after ${days} days (rain mm/d / vegetation / surface °C): ` + Object.entries(inBox).map(([name, cells]) => {
    let r = 0, v = 0, t = 0;
    for (const i of cells) { r += rainOf(i); v += landState.vegetation ? landState.vegetation[i] : 0; t += state[3][i]; }
    const n = Math.max(1, cells.length);
    return `${name} ${(r / n).toFixed(1)}/${(v / n).toFixed(2)}/${(t / n - 273.15).toFixed(0)}`;
  }).join(', ') + `; sea ice mean N ${(iceNorth / days).toFixed(1)} S ${(iceSouth / days).toFixed(1)} Mkm²`);
  log(`ocean after ${days} days: warm pool ${sst(warmPool).toFixed(1)} °C, cold tongue ${sst(coldTongue).toFixed(1)} °C (W−E ${(sst(westPacific) - sst(eastPacific)).toFixed(1)} K), ${THERMOCLINE_DENSITY} class top W Pac ${classTop(westPacific).toFixed(0)} m, E Pac ${classTop(eastPacific).toFixed(0)} m`);
  const daily = (sums) => Float64Array.from(sums, (x) => x / splitDays);
  log(convectionLine(mesh, { land, ice: state[6] }, { convective: daily(split.convective), largeScale: daily(split.largeScale), wet: daily(split.wet) }, days));
  const stress = await model.oceanEngine.readSection('STRESS');
  log(equatorLine(mesh, land, ocean, stress, days));
}
if (goaled) {
  const { areaCell } = mesh, sheet = model.geography.iceSheet;
  let added = 0, removed = 0, cover = 0, trees = 0, area = 0;
  for (let i = 0; i < C; i++) {
    if (!land[i] || (sheet && sheet[i] > 0)) continue;
    const a = areaCell[i];
    added += a * landState.goalAdded[i]; removed += a * landState.goalRemoved[i]; cover += a * landState.goalCover[i]; trees += a * landState.goalTrees[i]; area += a;
  }
  const gt = (x) => (x / 1e12).toFixed(2);
  log(`soil goal, days ${goalSince}–${day}${windowOpen ? ' (window open)' : ''}: water added ${gt(added)} Gt, removed ${gt(removed)} Gt, net ${gt(added - removed)} Gt (${((added - removed) / area).toFixed(1)} kg/m² over the open land); cover ${(cover / area).toFixed(4)}, trees ${(trees / area).toFixed(4)} (area means of the increments)`);
}
const name = `${TAG}_day${String(day).padStart(4, '0')}${step ? `_step${String(step).padStart(4, '0')}` : ''}.bin`;
const [pi, theta, u, surfaceT, q, qc, ice] = state, { concentration } = model.seaIce, { mlmSubsidence, mlmHeight, mlmGate, meanAbsorbedSolar, meanOutgoingLongwave, meanPlanetaryAlbedo, meanShortwaveCloudEffect, meanLongwaveCloudEffect, evaporation } = model.radiation, { convectiveRain, largeScaleRain, cumulusCover, cumulusWater, subcloudVirtual } = model.moist, { windSpeed } = model.surface, boundaryDepth = model.boundaryLayer.depth, mixingTop = model.boundaryLayer.mixingTop, boundaryRegime = model.boundaryLayer.regime, boundaryBuoyancy = model.boundaryLayer.buoyancyFlux;
const exchangeFields = model.exchange ? { ...(model.exchange.fixed ? {} : { exchangeHeat: model.exchange.heat }), exchangeWind: model.exchange.wind } : {};
const header = { N, ...gridHeader(mesh), K: core.K, day, ...(step ? { step } : {}), time: model.time, terrain: !!model.surfaceGeopotential, ...(TERRAIN === undefined ? {} : { terrainOptions: TERRAIN }), ...geographyHeader(GEOGRAPHY), ...(soilSeed ? { soilSeed } : {}), levels: core.levels, options: OPTIONS, given: GIVEN, ...(goaled ? { goalSince, goalOpen: windowOpen } : {}), ...(oceanYears ? { oceanYears } : {}), ...(oceanFrom ? { oceanFrom } : {}) };
writeFileSync(`${OUT}/${name}.partial`, encodeState({ ...header, ...lakeState, energyRecord: model.energyRecord.values, pi, theta, u, surfaceT, q, qc, ice, concentration, ...(model.seaIce.brine ? { brine: model.seaIce.brine } : {}), ...(model.seaIce.pondVol ? { pondVol: model.seaIce.pondVol, pondLid: model.seaIce.pondLid } : {}), ...(model.seaIce.catArea ? { catArea: model.seaIce.catArea, catVol: model.seaIce.catVol, catSnow: model.seaIce.catSnow, catSkin: model.seaIce.catSkin } : {}), mlmSubsidence, mlmHeight, mlmGate, convectiveRain, largeScaleRain, meanAbsorbedSolar, meanOutgoingLongwave, meanPlanetaryAlbedo, ...(RADIATION.clearSkyPass ? { meanShortwaveCloudEffect, meanLongwaveCloudEffect } : {}), boundaryDepth, mixingTop, boundaryRegime, boundaryBuoyancy, windSpeed, ...(model.seaFlow ? { seaFlow: model.seaFlow } : {}), evaporation, ...exchangeFields, cumulusCover, cumulusWater, subcloudVirtual, ...(model.moist.cloudIceShare ? { cloudIceShare: model.moist.cloudIceShare } : {}), ...(model.aerosol?.prognostic ? { prognosticDust: model.aerosol.dust, prognosticSalt: model.aerosol.salt, prognosticBio: model.aerosol.bio, prognosticSmoke: model.aerosol.smoke, ...(model.aerosol.dms ? { prognosticDms: model.aerosol.dms } : {}), aerosolFields: model.aerosol.fields } : {}), ...(model.skin ? model.skin.serialize() : {}), ocean, land: landState, ...sstFields, ...meansSaved, ...partial }, { f64: ['forcingRain', 'forcingRunoff'] }));
renameSync(`${OUT}/${name}.partial`, `${OUT}/${name}`);
const kept = snapshots(), whole = kept.filter((f) => !inDay(f));
for (const old of whole.slice(0, Math.max(0, whole.length - KEEP))) unlinkSync(`${OUT}/${old}`);
for (const old of kept) if (inDay(old) && old !== name) unlinkSync(`${OUT}/${old}`);
log(`saved ${name} after ${((performance.now() - t0) / 60000).toFixed(1)} min${meansSaved.means ? `, with ${meansSaved.means.days ? `${meansSaved.means.days}-day means ending at the save (${meansSaved.means.samples} samples)` : 'no whole day of means'}${'daySamples' in meansSaved.means ? ', and their ring to carry on' : ''}` : ''}; keeping ${snapshots().join(', ')}`);
if (halted()) log(`stopped by ${stop.requested ?? `STOP_AFTER_STEPS=${STOP_AFTER_STEPS}`} at day ${day}${step ? ` and ${step} of ${perDay} steps` : ''}`);
if (goaled && !windowOpen) await model.land.resetIncrements();
hook.after(`${OUT}/${name}`);
hook.after(`${OUT}/${TAG}.log`);
await hook.drain();
process.exit(0);
