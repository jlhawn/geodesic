import { Grid } from './grid.module.js';
import { createModel } from './model.module.js';
import { createParallelModel } from './parallel.module.js';
import { createGpuModel } from './gpu/model.gpu.js';
import { withCadence } from './cadence.module.js';
import { initializeState } from './physics/init.module.js';
import { regridState, regridOcean, regridLand, regridConcentration, regridIceField, savedDeckField, DECK_FIELDS, savedMoistField, MOIST_FIELDS, savedRadiationField, RADIATION_FIELDS } from './physics/regrid.module.js';
import { CUMULUS_FIELDS, placeCumulus, placeCloudIce } from './physics/moist.module.js';
import { topographyFromInt16, rebalanceSurfacePressure, surfaceGeopotential, terrainKey, terrainOptions, decodeSubgrid, subgridUrl, maskUrl, missingMask, decodeMask, decodeLandIce, landIceUrl, decodeLandCover, landCoverUrl, decodeSoilWater, soilWaterUrl, geographyOptions, savedGeography, geographyHeader, checkGeography, topographyUrl, LEGACY_GEOGRAPHY, FRESH_GEOGRAPHY } from './geography.module.js';
import { decodeClimatology, CLIMATOLOGY_FILE } from './ocean/climatology.module.js';
import { regridCellField } from './physics/regrid.module.js';
import { initialHumidity } from './physics/init.module.js';
import { fetchState, stateName, savedLevels, groupHeader, groupArrays, savedTerrain, stateTerrain } from './stateFile.module.js';
import { stateGrid, stateRelax, savedRelax, gridHeader } from './stateGrid.module.js';
import { runStore, startOptions, withIceRecords } from './snapshots.module.js';
import { frictionMinimumNote } from './physics/ice.module.js';
import { sigmaInterfaces } from './dynamics/sigmaCore.module.js';
import { RAIN_MEMORY, RADAR_MEMORY, frameIsFinite } from './frames.module.js';
import { cpuFrameFields } from './cpuFrame.module.js';
import { createPacer } from './pace.module.js';
import { profileGpu } from './gpu/profile.module.js';
import { freshJumpDue } from './physics/land.module.js';
import { lakeArrays, savedLake, savedLakeOptions, decodeLakeDepths, lakeDepthsUrl } from './physics/lake.module.js';
import { AEROSOL_FILE, climatologyOn } from './aerosol.module.js';
import { buildSlicePlan, sampleCrossSectionCpu, deriveCrossSection, createSectionAverager, sliceKey } from './crossSection.module.js';

let model = null, serving = false, running = false, dt = 450, stepsPerFrame = 24, frame = 0;
let subscription = { level: 'surface', depth: 'surface', fields: [], diagnostics: false, section: null };
let sectionPlan = null;
const sectionAverager = createSectionAverager();
const rain = { total: null, radar: null, time: 0 };
const vertical = { values: null, level: null, time: 0 };

function restartRain() { rain.total = null; rain.radar = null; rain.time = model.time; if (model.restartPrecipitation) model.restartPrecipitation(); }

/*
 * A frame for the CPU engines (cpuFrame.module.js): the rain folds into
 * its three-hour memory every frame, and only the subscribed fields and
 * diagnostics are built.
 */
async function cpuFrame({ level, depth, fields, diagnostics: summarize }) {
  const { mesh } = model;
  const C = mesh.nCells, time = model.time, interval = time - rain.time;
  if (!rain.total || interval < 0) { rain.total = new Float32Array(C); rain.radar = new Float32Array(C); }
  const keep = Math.exp(-Math.max(0, interval) / RAIN_MEMORY), keepR = Math.exp(-Math.max(0, interval) / RADAR_MEMORY), fallen = model.moist.precipitation;
  const rateScale = interval > 0 ? 3600 / interval : 0;
  for (let i = 0; i < C; i++) {
    rain.total[i] = rain.total[i] * keep + fallen[i];
    if (interval > 0) rain.radar[i] = rain.radar[i] * keepR + fallen[i] * rateScale * (1 - keepR);
  }
  rain.time = time;
  let diagnostics = null;
  if (summarize) {
    diagnostics = await model.diagnostics();
    if (interval <= 0) {
      let area = 0, recent = 0;
      for (let i = 0; i < C; i++) { area += mesh.areaCell[i]; recent += mesh.areaCell[i] * rain.total[i]; }
      diagnostics.precipitation = recent / area / RAIN_MEMORY;
    }
  } else {
    model.restartPrecipitation();
  }
  if (model.foldUpwelling) model.foldUpwelling(time);
  return { time, level, depth, fields: cpuFrameFields(model, { level, depth, fields }, { step: dt, memories: { rain: rain.total, radar: rain.radar, vertical } }), diagnostics };
}

async function sampleSection() {
  if (!subscription.section || !model) return null;
  try {
    const key = sliceKey(subscription.section);
    if (!sectionPlan || sectionPlan.key !== key) {
      sectionPlan = buildSlicePlan(model.mesh, subscription.section, model.oceanEngine ?? model.ocean);
      sectionAverager.reset();
    }
    const raw = model.sampleCrossSection ? await model.sampleCrossSection(sectionPlan) : sampleCrossSectionCpu(model, sectionPlan);
    const smooth = Boolean(subscription.section.smooth);
    const tauDays = Number(subscription.section.tauDays) || 90;
    const chosen = smooth ? sectionAverager.fold(raw, sectionPlan, model.time, tauDays) : { raw, samples: 1, spanDays: 0, tauDays };
    const derived = deriveCrossSection(chosen.raw, sectionPlan, model.time);
    return { ...derived, smooth, samples: chosen.samples, spanDays: chosen.spanDays, tauDays: chosen.tauDays };
  } catch (error) {
    console.error('cross-section sample failed:', error);
    return null;
  }
}

function captureFrame() {
  const basePromise = model.beginFrame ? model.beginFrame(subscription) : cpuFrame(subscription);
  const secPromise = sampleSection();
  return Promise.all([basePromise, secPromise]).then(([base, section]) => ({ ...base, section }));
}

/*
 * The energy record takes a day from the frames' diagnostics: each frame's
 * means, over the steps since the diagnostics before it, are summed into
 * the day its last step falls in, and the day goes in once its sum holds a
 * whole day's steps to within a frame (the frames do not end on the day).
 * A frame whose means span more than a frame (the panel was closed, so no
 * diagnostics were taken) restarts the sum, so the record gains days only
 * while the panel stays open; the state's own record stands otherwise.
 */
let energyDay = { day: 0, steps: 0, asr: 0, olr: 0, ts: 0 };
function feedEnergy(d, time) {
  if (!(d.meanSteps > 0)) return;
  const perDay = Math.round(86400 / dt), day = Math.ceil(time / 86400 - 1e-9);
  if (d.meanSteps > stepsPerFrame || day !== energyDay.day) {
    if (day === energyDay.day + 1 && Math.abs(energyDay.steps - perDay) <= stepsPerFrame && d.meanSteps <= stepsPerFrame) model.energyRecord.add(energyDay.day, { asr: energyDay.asr / energyDay.steps, olr: energyDay.olr / energyDay.steps, ts: energyDay.ts });
    energyDay = { day, steps: 0, asr: 0, olr: 0, ts: 0 };
    if (d.meanSteps > stepsPerFrame) return;
  }
  energyDay.steps += d.meanSteps; energyDay.asr += d.meanSteps * d.absorbedSolar; energyDay.olr += d.meanSteps * d.outgoingLongwave; energyDay.ts = d.meanSurfaceT;
}
function placeEnergy(model, saved) {
  if (!model.energyRecord) return;
  model.energyRecord.clear();
  if (saved && saved.energyRecord && saved.energyRecord.length === model.energyRecord.values.length) model.energyRecord.load(saved.energyRecord);
  energyDay = { day: 0, steps: 0, asr: 0, olr: 0, ts: 0 };
}

// A frame that is no longer finite stops the loop and tells the page so, in place of the frame.
function postFrame({ time, level, depth, fields, diagnostics, section = null }) {
  if (!frameIsFinite(fields, diagnostics)) { running = false; self.postMessage({ type: 'halted', day: time / 86400 }); return; }
  if (diagnostics && model.energyRecord) { feedEnergy(diagnostics, time); diagnostics.energy = model.energyRecord.windows(); diagnostics.energyDay = model.energyRecord.newest; }
  const transferSet = new Set(Object.values(fields).map((values) => values.buffer));
  if (section) {
    for (const k of ['u', 'v', 'T', 'theta', 'rh', 'qc', 'ps', 'elev', 'psi', 'flowX', 'flowP']) {
      if (section[k]?.buffer) transferSet.add(section[k].buffer);
    }
    if (section.ocean) {
      for (const k of ['T', 'u', 'v', 'bed', 'oceanFraction', 'thermocline20']) {
        if (section.ocean[k]?.buffer) transferSet.add(section.ocean[k].buffer);
      }
    }
  }
  self.postMessage({ type: 'frame', frame: frame++, time, day: time / 86400, level, depth, engine: model.engine ?? 'cpu', pause: model.beginFrame ? pace.pause : 0, fields, diagnostics, section }, [...transferSet]);
}

async function sendFrame() { postFrame(await captureFrame()); }

/*
 * A frame outside the loop, reporting any failure on the status line.
 * While a batch of steps is still finishing after a pause, it waits for
 * that batch's own frame, so that the page's last frame carries the
 * latest subscription. halt() pauses and resolves once no batch is
 * stepping.
 */
let stepping = false, resend = false, batchDone = Promise.resolve();
async function halt() { running = false; resend = false; await batchDone; }
const report = (error) => status(`error: ${error && error.stack ? error.stack : error}`);
function refresh() {
  if (stepping) { resend = true; return; }
  sendFrame().catch(report);
}

async function runFrame(steps) {
  const landAge = model.land ? model.land.record[0] : -1;
  if (model.beginFrame) {
    const capturing = captureFrame();
    capturing.catch(() => {}); // when a step fails first, its error is the one reported
    await model.stepBatch(steps, dt, null, false);
    await yieldToPage();
    postFrame(await capturing);
  } else {
    for (let n = 0; n < steps; n++) await model.step(dt);
    await sendFrame();
  }
  if (model.land && freshJumpDue(model.land.record, landAge, model.land.record[0])) await model.land.jump();
}

/*
 * Work on the model outside the loop (the start, a snapshot, a restore, a
 * profile, the device test) holds it, one holder at a time: the loop
 * stops first, pause and resume requests that arrive meanwhile are kept
 * in `held.resume` and take effect when the holder is done, and a frame
 * asked for meanwhile follows then. `resume` is whether the loop runs
 * afterwards unless told otherwise. A restore that comes before the first
 * start waits in `pendingRestore` and follows it.
 */
let held = null, pendingRestore = null, pendingLoad = null;
async function hold(work, { resume = false } = {}) {
  while (held) await held.done;
  let release;
  held = { resume, done: new Promise((resolve) => { release = resolve; }) };
  let finish;
  try {
    await halt();
    batchDone = new Promise((resolve) => { finish = resolve; });
    stepping = true;
    await work();
  } finally {
    stepping = false;
    if (finish) finish();
    const again = held.resume;
    held = null;
    release();
    if (again && model) { running = true; loop(); } else if (resend) { resend = false; refresh(); }
  }
}

/*
 * The GPU draws the page's globe too, and it takes queued work in order,
 * so the worker keeps at most QUEUE_DEPTH frames' steps in flight: after
 * queuing a frame's batch it waits for the one before to finish, which keeps the device
 * busy without letting the queue run ahead of the page's frames. The page
 * reports once a second how many of its frames came late for want of the
 * GPU, and the pacer (js/pace.module.js) turns that into an idle pause:
 * the worker lets the device drain and then waits that long. Without
 * reports (the page hidden) there is no pause.
 */
const QUEUE_DEPTH = 2;
const MOBILE_RUN_STORE_LIMIT = 256 * 1048576;
let maxQueueDepth = QUEUE_DEPTH, mobileMode = false;
const pacer = createPacer(), inFlight = [];
const pace = { pause: 0, heard: -Infinity };
function adjustPace({ late }) {
  pace.heard = performance.now();
  pace.pause = pacer.report(late);
}
const sleep = (ms) => new Promise((resolve) => setTimeout(resolve, ms));
async function yieldToPage() {
  inFlight.push(model.settle());
  if (pace.pause > 0 && performance.now() - pace.heard < 3000) { await Promise.all(inFlight.splice(0)); await sleep(pace.pause); }
  else if (inFlight.length >= maxQueueDepth) await inFlight.shift();
}

/*
 * On the GPU a step only queues work: the frame's kernels and read-backs
 * are queued ahead of the frame's steps, which go to the device together
 * as one batch (model.stepBatch) yielding to the page once, and the frame
 * is posted after them. The CPU engines step their arrays in place, so they build the
 * frame after the steps. A land that started fresh jumps once its
 * record passes each of FRESH_JUMPS, as the spin-up's default does.
 */
async function loop() {
  if (!running) return;
  stepping = true;
  let finish;
  batchDone = new Promise((resolve) => { finish = resolve; });
  try {
    await runFrame(stepsPerFrame);
  } catch (error) {
    running = false;
    report(error);
    self.postMessage({ type: 'halted', day: (model?.time ?? 0) / 86400, reason: String(error?.message || error) });
  } finally {
    stepping = false;
    finish();
  }
  if (running) setTimeout(loop, 0);
  else if (resend) refresh();
  resend = false;
}

const status = (text, fraction = null) => self.postMessage({ type: 'status', text, fraction });

/*
 * Fetches a saved state while reporting the bytes received against the
 * total, which is most of the wait for a large snapshot.
 */
async function fetchWithProgress(url, from, to, { mobile = mobileMode } = {}) {
  const name = stateName(url.replace(/.*\//, '').replace(/[?#].*/, ''));
  let reported = null;
  status(`loading ${name}…`, from);
  const store = mobile ? { ...runStore, trimRuns: () => runStore.trimRuns(MOBILE_RUN_STORE_LIMIT) } : runStore;
  return fetchState(url, (received, total, source) => {
    if (!total) return;
    if (received >= total) { status(`parsing ${name}…`, to); return; }
    const percent = Math.floor(100 * received / total), step = `${source} ${percent}`;
    if (step !== reported) { reported = step; status(`${source === 'store' ? `loading ${name} from this browser` : `downloading ${name}`}: ${(received / 1048576).toFixed(0)} of ${(total / 1048576).toFixed(0)} MB`, from + (to - from) * received / total); }
  }, { store, concurrency: mobile ? 1 : 3 });
}

/*
 * The initial state comes from a saved run (a *_state_*.json written by
 * the emergence driver) when the start message names one, regridded if
 * it was saved at another resolution and otherwise written straight into
 * the model's own state arrays; without one from initializeState. A saved
 * run's surface pressure is rebalanced from its terrain, the current
 * topography's under the terrain options it records, to the model's,
 * which start builds on those options; the CPU engines' first frame
 * reads the core's diagnosis, so they diagnose even when the two match.
 */
function initialState(model, saved, N) {
  if (!saved) {
    const fresh = initializeState(model, { geostrophic: !model.surfaceGeopotential });
    if (model.geography) for (let i = 0; i < fresh[6].length; i++) if (model.geography.land[i]) fresh[6][i] = 0;
    return fresh;
  }
  const kept = [saved.pi, saved.theta, saved.u, saved.surfaceT];
  if (saved.q) kept.push(saved.q);
  if (saved.q && saved.qc) kept.push(saved.qc);
  if (saved.q && saved.qc && saved.ice) kept.push(saved.ice);
  model.time = saved.time;
  let carried, fromPhi = null;
  if (saved.N === N) {
    carried = kept.map((values, a) => { model.state[a].set(values); return model.state[a]; });
    if (saved.terrain) fromPhi = model.surfaceGeopotential ?? (model.geography ? surfaceGeopotential(model.mesh, model.geography, terrainOptions(savedTerrain(saved) ?? true)) : null);
  } else {
    const source = sourceFor(saved);
    carried = regridState(source, model, kept.map((a) => Float64Array.from(a)), (fraction, text) => status(`regridding day ${saved.day} from N=${saved.N} to N=${N}: ${text}…`, 0.8 + 0.12 * fraction), { land: saved.land ?? null });
    if (saved.terrain) fromPhi = regridCellField(source, model, source.surfaceGeopotential);
  }
  if (fromPhi !== model.surfaceGeopotential || (fromPhi && !model.beginFrame)) {
    model.core.diagnose(carried[0], carried[1], null, null);
    rebalanceSurfacePressure(model.core, carried[0], carried[1], fromPhi, model.surfaceGeopotential);
  }
  if (carried.length < 5) carried.push(initialHumidity(model, carried[0], carried[1]));
  if (carried.length < 6) carried.push(new Float64Array(carried[1].length));
  if (carried.length < 7) carried.push(Float64Array.from(carried[3], (t) => (t < 271.35 ? 0.5 : 0)));
  if (model.geography) for (let i = 0; i < carried[6].length; i++) if (model.geography.land[i]) carried[6][i] = 0;
  return carried;
}

/*
 * The sea-ice concentration and brine that go with the placed ice: the
 * saved run's, regridded if it was saved at another resolution, or full cover
 * wherever a run saved without one has ice.
 */
function placeIce(model, saved, N) {
  const kept = !saved ? model.seaIce.concentration : !saved.concentration ? null : saved.N === N ? saved.concentration : regridConcentration(sourceFor(saved), model, saved.concentration, { land: saved.land ?? null, surfaceT: saved.surfaceT });
  const extra = !saved ? { pondVol: model.seaIce.pondVol, pondLid: model.seaIce.pondLid, catArea: model.seaIce.catArea, catVol: model.seaIce.catVol, catSnow: model.seaIce.catSnow, catSkin: model.seaIce.catSkin, surfaceT: model.state[3], snow: model.land ? model.land.snow : model.seaIce.snow }
    : saved.N === N ? { ...saved, surfaceT: model.state[3], snow: saved.land?.snow ?? (model.land ? model.land.snow : model.seaIce.snow) }
    : { pondVol: saved.pondVol ? regridIceField(sourceFor(saved), model, saved.pondVol) : null, pondLid: saved.pondLid ? regridIceField(sourceFor(saved), model, saved.pondLid) : null, surfaceT: model.state[3], snow: model.land ? model.land.snow : model.seaIce.snow };
  model.seaIce.load(model.state[6], kept, !saved ? model.seaIce.brine : !saved.brine ? null : saved.N === N ? saved.brine : regridIceField(sourceFor(saved), model, saved.brine), extra);
}

/*
 * The mixed-layer deck's carried state (running-mean subsidence,
 * inversion height and gate), the last means of the convective and
 * large-scale rain and those of the absorbed sunlight, outgoing longwave
 * and planetary albedo: the saved run's,
 * regridded if it was saved at another resolution, or each field's
 * starting value for a fresh start or a run saved without it.
 */
function placeDeck(model, saved, N) {
  for (const name of Object.keys(DECK_FIELDS)) model.radiation[name].set(savedDeckField(saved, name, model, saved && saved[name] && saved.N !== N ? sourceFor(saved) : null));
  for (const name of Object.keys(MOIST_FIELDS)) model.moist[name].set(savedMoistField(saved, name, model, saved && saved[name] && saved.N !== N ? sourceFor(saved) : null));
  for (const name of Object.keys(RADIATION_FIELDS)) model.radiation[name].set(savedRadiationField(saved, name, model, saved && saved[name] && saved.N !== N ? sourceFor(saved) : null));
  placeCumulus(model, saved && saved.N === N ? saved : null);
  placeCloudIce(model, saved && saved.N === N ? saved : null);
  if (model.skin) model.skin.load(saved && saved.N === N ? saved : null);
  placeCarried(model, saved && saved.N === N ? saved : null);
  if (model.seaFlow) { const flow = saved && saved.N === N ? saved.seaFlow : null; if (flow && flow.length === model.seaFlow.length) model.seaFlow.set(flow); else model.seaFlow.fill(0); }
  if (model.aerosol && model.aerosol.prognostic) {
    if (saved && saved.N === N && (saved.prognosticDust || saved.prognosticSalt || saved.prognosticBio || saved.prognosticSmoke || saved.prognosticDms)) {
      model.aerosol.load(saved.prognosticDust, saved.prognosticSalt, model.state[0], saved.prognosticBio, saved.prognosticSmoke, saved.prognosticDms);
      if (saved.aerosolFields && saved.aerosolFields.length === model.aerosol.fields.length) model.aerosol.fields.set(saved.aerosolFields);
    } else {
      model.aerosol.load(null, null, model.state[0], null, null, null);
    }
  }
}

/*
 * A lake's columns come with a saved run at the same resolution; otherwise
 * each starts mixed at its surface temperature on its first step.
 */
function placeLake(model, saved, N) {
  if (!model.lake || !saved || saved.N !== N || !savedLake(saved)) return false;
  model.lake.load(savedLake(saved));
  return true;
}

const lakeWater = (saved, placed) => (placed ? saved : { ...saved, lakeSeen: null, lakePending: null });

function savedCumulus(model) {
  const C = model.mesh.nCells, K = model.core.K, K0 = model.moist.cumulusK0 ?? 0, out = {};
  for (const name of CUMULUS_FIELDS) {
    const values = model.moist[name];
    if (values) out[name] = Float64Array.from(values.length === K * C ? values.subarray(K0 * C) : values).buffer;
  }
  if (model.moist.cloudIceShare) out.cloudIceShare = Float64Array.from(model.moist.cloudIceShare).buffer;
  return out;
}

/*
 * The physics-free model a state saved at another N is regridded from:
 * the saved run's mesh (stateGrid), sigma grid and ground (savedGround),
 * whose land mask steers the regrid, under the terrain the state stands
 * on; kept for the ocean and land that follow the state, until the start
 * is done. The saved state keeps the grid found for it.
 */
let sourceModel = null, sourceGround = null;
const startTerrain = (message, saved) => (message.terrain === false ? false : savedTerrain(saved ?? {}) ?? true);
const sameLevels = (a, b) => a.length === b.length && a.every((sigma, k) => sigma === b[k]);
function sourceFor(saved) {
  const levels = savedLevels(saved), terrain = stateTerrain(saved);
  if (!sourceModel || sourceModel.N !== saved.N || sourceModel.relax !== savedRelax(saved) || sourceModel.ground !== sourceGround || sourceModel.terrain !== terrainKey(terrain) || !sameLevels(sourceModel.model.core.levels, levels)) {
    const { mesh, relax } = stateGrid(saved, sourceGround?.topography ?? null);
    saved.grid = { relax };
    sourceModel = { N: saved.N, relax, ground: sourceGround, terrain: terrainKey(terrain), model: createModel(mesh, { physics: false, levels, terrain, ...(sourceGround ?? {}) }) };
  }
  return sourceModel.model;
}

/*
 * The topography and geography options of the model a state was saved
 * from, with its land mask at its own N, for the model sourceFor regrids
 * it from.
 */
async function savedGround(saved) {
  const record = savedGeography(saved);
  const topography = await loadTopography(topographyUrl(record.topography).href, record.topography);
  const { geography } = geographyOptions(record, record.iceSheets === 'rule' ? null : await loadLandIce());
  return { topography, geography: { ...geography, ...(record.mask && record.mask !== 'raster' ? { maskData: await loadMask(saved.N, record.mask) } : {}) } };
}

/*
 * The land state comes with a saved run when it has one, regridded if
 * needed; otherwise it starts as `initialize` makes it.
 */
function placeLand(model, saved, N) {
  if (!model.land) return;
  if (saved && saved.land) model.land.load(saved.N === N ? saved.land : regridLand(sourceFor(saved), model, saved.land, (fraction, text) => status(`regridding ${text}…`, 0.94), { ice: saved.ice ?? null, surfaceT: saved.surfaceT ?? null }), model.state[6], saved.time, model.state[3]);
  else model.land.initialize(model.time);
}

let currentTopography = null;
let currentGeography = { ...LEGACY_GEOGRAPHY };
const topographies = new Map();
async function loadTopography(url, name = 'etopo1') {
  if (topographies.has(url)) return topographies.get(url);
  const response = await fetch(url);
  if (!response.ok) throw new Error(`topography ${url}: ${response.status}`);
  const topography = topographyFromInt16(await response.arrayBuffer(), 720, 1440, name);
  topographies.set(url, topography);
  return topography;
}

const subgrids = new Map();
async function loadSubgrid(N, topography = 'etopo1', mask = 'raster') {
  const key = `${topography} ${mask} ${N}`;
  if (subgrids.has(key)) return subgrids.get(key);
  const response = await fetch(subgridUrl(N, topography, mask)).catch(() => null);
  const fields = response && response.ok ? await response.arrayBuffer().then(decodeSubgrid).catch(() => null) : null;
  subgrids.set(key, fields);
  return fields;
}

async function loadMask(N, mask) {
  const response = await fetch(maskUrl(N, mask));
  if (response.status === 404) throw missingMask(N, mask);
  if (!response.ok) throw new Error(`the ${mask} land mask for N=${N}: ${response.status}`);
  return decodeMask(await response.arrayBuffer());
}

let landIce = null;
async function loadLandIce() {
  if (landIce) return landIce;
  const response = await fetch(landIceUrl);
  if (!response.ok) throw new Error(`land ice ${landIceUrl}: ${response.status}`);
  return (landIce = decodeLandIce(await response.arrayBuffer()));
}

let landCover = null;
async function loadLandCover() {
  if (landCover) return landCover;
  const response = await fetch(landCoverUrl);
  if (!response.ok) throw new Error(`land cover ${landCoverUrl}: ${response.status}`);
  return (landCover = decodeLandCover(await response.arrayBuffer()));
}

let soilWater = null;
async function loadSoilWater() {
  if (soilWater) return soilWater;
  const response = await fetch(soilWaterUrl);
  if (!response.ok) throw new Error(`soil water ${soilWaterUrl}: ${response.status}`);
  return (soilWater = decodeSoilWater(await response.arrayBuffer()));
}

let lakeDepthsRead = null;
async function loadLakeDepths() {
  if (lakeDepthsRead) return lakeDepthsRead;
  const response = await fetch(lakeDepthsUrl);
  if (!response.ok) throw new Error(`HydroLAKES lake depths data/lakedepth.bin: ${response.status}`);
  return (lakeDepthsRead = decodeLakeDepths(await response.arrayBuffer()));
}

let aerosolBytes = null;
async function loadAerosolFile() {
  if (aerosolBytes) return aerosolBytes;
  const url = new URL(`../${AEROSOL_FILE}`, import.meta.url);
  const response = await fetch(url);
  if (!response.ok) throw new Error(`aerosol climatology ${AEROSOL_FILE}: ${response.status}`);
  return (aerosolBytes = new Uint8Array(await response.arrayBuffer()));
}

/*
 * The ocean climatology a fresh start takes its ocean and sea surface
 * from, fetched with the bytes received on the status line. Without a
 * `url` it is the repository's World Ocean Atlas file, and a start goes on
 * from the analytic climatology when that cannot be had.
 */
const climatologies = new Map();
async function loadOceanClimatology(url, from, to) {
  const source = url ?? new URL(`../${CLIMATOLOGY_FILE}`, import.meta.url).href;
  if (climatologies.has(source)) return climatologies.get(source);
  try {
    status('loading the ocean climatology…', from);
    const response = await fetch(source);
    if (!response.ok) throw new Error(`ocean climatology ${source}: ${response.status}`);
    const total = Number(response.headers.get('content-length')) || 0, parts = [];
    let received = 0;
    for (const reader = response.body.getReader(); ;) {
      const { done, value } = await reader.read();
      if (done) break;
      parts.push(value); received += value.length;
      if (total) status(`loading the ocean climatology: ${(received / 1048576).toFixed(1)} of ${(total / 1048576).toFixed(1)} MB`, from + (to - from) * Math.min(1, received / total));
    }
    const bytes = new Uint8Array(received);
    let at = 0;
    for (const part of parts) { bytes.set(part, at); at += part.length; }
    const climatology = decodeClimatology(bytes);
    climatologies.set(source, climatology);
    return climatology;
  } catch (error) {
    if (url) throw error;
    console.warn(`starting from the analytic ocean: ${error}`);
    return null;
  }
}

/*
 * The geography the page draws once: the land mask, the land fraction
 * and elevation of every cell, and the coast as segments between the
 * vertices of each edge that separates land from ocean, each with its
 * land cell for the projection.
 */
function geographyMessage(model) {
  const { geography, mesh } = model;
  if (!geography) return { land: null };
  const { coastEdges } = geography;
  const coast = new Float32Array(6 * coastEdges.length), coastCells = new Int32Array(coastEdges.length);
  for (let n = 0; n < coastEdges.length; n++) {
    const e = coastEdges[n];
    for (let side = 0; side < 2; side++) {
      const v = mesh.verticesOnEdge[2 * e + side];
      const r = Math.hypot(mesh.xVertex[3 * v], mesh.xVertex[3 * v + 1], mesh.xVertex[3 * v + 2]);
      for (let axis = 0; axis < 3; axis++) coast[6 * n + 3 * side + axis] = mesh.xVertex[3 * v + axis] / r;
    }
    const a = mesh.cellsOnEdge[2 * e], b = mesh.cellsOnEdge[2 * e + 1];
    coastCells[n] = geography.land[a] ? a : b;
  }
  return { land: Uint8Array.from(geography.land), landFraction: Float32Array.from(geography.landFraction), elevation: Float32Array.from(geography.elevation), coast, coastCells, terrain: !!model.surfaceGeopotential };
}

self.onmessage = async (event) => {
  const message = event.data;
  if (message.type === 'start') {
    await hold(() => start(message), { resume: !message.paused }).catch(report);
    if (pendingLoad) {
      const next = pendingLoad;
      pendingLoad = null;
      await hold(() => loadRun(next), { resume: !next.paused }).catch(report);
    }
    if (pendingRestore) {
      const saved = pendingRestore;
      pendingRestore = null;
      if (model) await hold(() => restore(saved), { resume: running }).catch(report);
      else report('the snapshot was not restored: the model failed to start');
    }
  } else if (message.type === 'pause') {
    if (held) held.resume = false;
    else running = false;
  } else if (message.type === 'resume') {
    if (held) held.resume = true;
    else if (model && !running) { inFlight.length = 0; running = true; if (!stepping) loop(); }
  } else if (message.type === 'pace') {
    adjustPace(message);
  } else if (message.type === 'subscribe') {
    const prevKey = subscription.section ? sliceKey(subscription.section) : null;
    const prevSmooth = Boolean(subscription.section?.smooth);
    subscription = { level: 'surface', depth: 'surface', fields: [], diagnostics: false, section: null, ...message.subscription };
    const nextKey = subscription.section ? sliceKey(subscription.section) : null;
    if (nextKey !== prevKey || Boolean(subscription.section?.smooth) !== prevSmooth) {
      sectionPlan = null;
      sectionAverager.reset();
    }
    if (serving && !running) refresh();
  } else if (message.type === 'snapshot') {
    if (serving) await hold(snapshot).catch(report);
    else report('the model is not ready yet');
  } else if (message.type === 'restore') {
    if (lastStart) await hold(() => restore(message.snapshot)).catch(report);
    else pendingRestore = message.snapshot;
  } else if (message.type === 'load') {
    if (lastStart) await hold(() => loadRun(message), { resume: !message.paused }).catch(report);
    else pendingLoad = message;
  } else if (message.type === 'profile') {
    if (serving) await hold(profile, { resume: running }).catch((error) => self.postMessage({ type: 'profile', error: String(error && error.stack ? error.stack : error) }));
    else self.postMessage({ type: 'profile', error: 'the model is not ready yet' });
  } else if (message.type === 'probe') {
    await hold(() => probe(message)).catch((error) => self.postMessage({ type: 'probe', error: String(error && error.stack ? error.stack : error) }));
  }
};

/*
 * The device test the page runs before its first start on a device: a
 * model on the GPU at the message's N (64 on desktops, 32 on phones) from
 * the fresh initial state, stepped as the loop steps it after a short
 * warm-up, reporting milliseconds a step. Without a GPU, or when that
 * fails, one thread of the CPU engine at N=16 instead. It runs alone:
 * anything else on the worker's thread slows the steps.
 */
const PROBE = { gpuN: 64, cpuN: 16, warmup: 4, steps: 12, cpuSteps: 3 };
async function probe(message) {
  const result = { gpu: null, cpu: null }, gpuN = message.N ?? PROBE.gpuN;
  const topography = message.land === false ? null : await loadTopography(message.topography ?? new URL('../data/topography_0p25.bin', import.meta.url).href);
  const options = { ...(topography ? { topography } : {}), terrain: message.terrain !== false, land: { start: 'neutral' }, ...(climatologyOn() ? { radiation: { aerosolData: await loadAerosolFile() } } : {}) };
  const prepare = async (test, N) => {
    for (const [a, values] of initialState(test, null, N).entries()) test.state[a].set(values);
    placeIce(test, null, N);
    placeDeck(test, null, N);
    if (test.load) test.load({ ocean: false });
    await test.settle?.();
    if (test.ocean) test.ocean.initialize(test.state[3], test.state[6]);
    await test.settle?.();
    if (test.land) test.land.initialize();
    await test.settle?.();
  };
  if (message.engine === 'gpu' && typeof navigator !== 'undefined' && navigator.gpu) {
    let test = null;
    try {
      status('testing the GPU…', 0.1);
      test = await createGpuModel(new Grid(gpuN), { ...options, ...withCadence(options, 1350 * 16 / gpuN, gpuN), ...(topography ? { subgrid: await loadSubgrid(gpuN) } : {}) });
      await prepare(test, gpuN);
      const step = 1350 * 16 / gpuN, queued = [];
      for (let n = 0; n < PROBE.warmup; n++) await test.step(step);
      await test.settle();
      const begin = performance.now();
      for (let n = 0; n < PROBE.steps; n++) {
        await test.step(step);
        queued.push(test.settle());
        if (queued.length >= QUEUE_DEPTH) await queued.shift();
      }
      await Promise.all(queued);
      result.gpu = { N: gpuN, ms: (performance.now() - begin) / PROBE.steps };
    } catch (error) {
      result.gpu = { N: gpuN, error: String(error) };
    } finally {
      if (test && test.destroy) test.destroy();
    }
  }
  if (!result.gpu || result.gpu.error) {
    status('testing the CPU…', 0.3);
    const test = createModel(new Grid(PROBE.cpuN), { ...options, ...withCadence(options, 1350 * 16 / PROBE.cpuN, PROBE.cpuN), ...(topography ? { subgrid: await loadSubgrid(PROBE.cpuN) } : {}) });
    await prepare(test, PROBE.cpuN);
    const step = 1350 * 16 / PROBE.cpuN;
    await test.step(step);
    const begin = performance.now();
    for (let n = 0; n < PROBE.cpuSteps; n++) await test.step(step);
    result.cpu = { N: PROBE.cpuN, ms: (performance.now() - begin) / PROBE.cpuSteps };
  }
  self.postMessage({ type: 'probe', result });
}

/*
 * A GPU profile for the page (js/gpu/profile.module.js), with the time
 * one frame of the current subscription takes to compute and read back.
 * It runs while holding the model.
 */
async function profile() {
  if (!model.beginFrame) { self.postMessage({ type: 'profile', error: 'the profile needs the GPU engine' }); return; }
  const result = await profileGpu(model, { steps: 16, dt });
  const start = performance.now();
  const captured = await model.beginFrame(subscription);
  result.frame = performance.now() - start;
  postFrame(captured);
  self.postMessage({ type: 'profile', result: { ...result, N: currentN, dt, queueDepth: QUEUE_DEPTH, pause: pace.pause } });
}

let lastStart = null, currentN = null, currentOptions = {}, currentTerrain = true, currentSoilSeed = null;

const canonical = (value) => (value && typeof value === 'object' && !Array.isArray(value) ? `{${Object.keys(value).sort().map((key) => `${JSON.stringify(key)}:${canonical(value[key])}`).join(',')}}` : JSON.stringify(value));
const sameOptions = (a, b) => canonical(a) === canonical(b);

/*
 * What the page is told of the ocean a model runs: its generator and its
 * layer count. A saved state's generator is kept on a start from it.
 */
const oceanMessage = (model) => (model.ocean ? { ocean: true, generator: (model.oceanEngine ?? model.ocean).generator ?? null, oceanLayers: (model.oceanEngine ?? model.ocean).layers ?? null } : { ocean: false });

/*
 * While holding the model: refreshes the mirrors from the device if the
 * engine keeps them there, and hands the page a copy of the state and the
 * ocean as transferable buffers.
 */
async function snapshot() {
  const steps = stepsToCadence(model, dt);
  if (steps) await runFrame(steps);
  const { arrays, ocean, land } = await snapshotArrays(model);
  const transfer = [...Object.values(arrays), ...(ocean ? Object.values(groupArrays(ocean)) : []), ...(land ? Object.values(land) : [])];
  self.postMessage({ type: 'snapshotData', N: currentN, K: model.core.K, day: model.time / 86400, time: model.time, terrain: !!model.surfaceGeopotential, ...(model.surfaceGeopotential && terrainKey(currentTerrain) !== terrainKey(true) ? { terrainOptions: terrainOptions(currentTerrain) } : {}), ...gridHeader(model.mesh), ...geographyHeader(currentGeography), options: currentOptions, soilSeed: currentSoilSeed, arrays, ocean, land }, transfer);
  refresh();
}

// Each cadence numbers its steps from the model's time, the ocean's from the phase its load is given.
export function stepsToCadence(model, dt) {
  const { radiationEvery = 1, dragEvery = 1, oceanEvery = 1 } = model.cadence ?? {};
  const gcd = (a, b) => (b ? gcd(b, a % b) : a), every = [radiationEvery, dragEvery, oceanEvery].reduce((a, b) => (a * b) / gcd(a, b));
  return (every - (Math.round(model.time / dt) % every)) % every;
}

export const oceanPhase = (model, time, step) => Math.round(time / step) % (model.cadence?.oceanEvery ?? 1);

export async function snapshotArrays(model) {
  if (model.sync) await model.sync();
  const names = ['pi', 'theta', 'u', 'surfaceT', 'q', 'qc', 'ice'];
  const arrays = Object.fromEntries(names.map((name, a) => [name, Float64Array.from(model.state[a]).buffer]));
  arrays.concentration = Float64Array.from(model.seaIce.concentration).buffer;
  if (model.seaIce.brine) arrays.brine = Float64Array.from(model.seaIce.brine).buffer;
  if (model.seaIce.pondVol) { arrays.pondVol = Float64Array.from(model.seaIce.pondVol).buffer; arrays.pondLid = Float64Array.from(model.seaIce.pondLid).buffer; }
  if (model.seaIce.catArea) {
    arrays.catArea = Float64Array.from(model.seaIce.catArea).buffer;
    arrays.catVol = Float64Array.from(model.seaIce.catVol).buffer;
    arrays.catSnow = Float64Array.from(model.seaIce.catSnow).buffer;
    arrays.catSkin = Float64Array.from(model.seaIce.catSkin).buffer;
  }
  for (const name of Object.keys(DECK_FIELDS)) arrays[name] = Float64Array.from(model.radiation[name]).buffer;
  for (const name of Object.keys(MOIST_FIELDS)) arrays[name] = Float64Array.from(model.moist[name]).buffer;
  Object.assign(arrays, savedCumulus(model));
  for (const name of Object.keys(RADIATION_FIELDS)) arrays[name] = Float64Array.from(model.radiation[name]).buffer;
  arrays.levels = Float64Array.from(model.core.levels).buffer;
  if (model.seaFlow) arrays.seaFlow = Float64Array.from(model.seaFlow).buffer;
  if (model.aerosol && model.aerosol.prognostic) {
    arrays.prognosticDust = Float64Array.from(model.aerosol.dust).buffer;
    arrays.prognosticSalt = Float64Array.from(model.aerosol.salt).buffer;
    arrays.prognosticBio = Float64Array.from(model.aerosol.bio).buffer;
    arrays.prognosticSmoke = Float64Array.from(model.aerosol.smoke).buffer;
    if (model.aerosol.dms) arrays.prognosticDms = Float64Array.from(model.aerosol.dms).buffer;
    arrays.aerosolFields = Float64Array.from(model.aerosol.fields).buffer;
  }
  if (model.skin) for (const [name, values] of Object.entries(model.skin.serialize())) arrays[name] = values.buffer;
  if (model.lake) for (const [name, values] of Object.entries(lakeArrays(await model.lake.serialize()))) arrays[name] = values.buffer;
  for (const [name, values] of Object.entries(savedCarried(model))) arrays[name] = values.buffer;
  if (model.readFreshwater) for (const [name, values] of Object.entries(await model.readFreshwater())) arrays[name] = values.buffer;
  let ocean = null, land = null;
  if (model.ocean) {
    const { Qref, Wref, ...o } = await model.ocean.serialize({ restart: true });
    ocean = { ...groupHeader(o), ...Object.fromEntries(Object.entries(groupArrays(o)).map(([k, v]) => [k, Float64Array.from(v).buffer])) };
  }
  if (model.land) {
    const l = await model.land.serialize();
    land = Object.fromEntries(Object.entries(l).map(([k, v]) => [k, Float64Array.from(v).buffer]));
  }
  return { arrays, ocean, land };
}

/*
 * Restores a snapshot while holding the model: into the running model
 * when the resolution, the mesh and the sigma grid match, otherwise by
 * starting over with the snapshot as the saved state. The model stays
 * paused afterwards unless the page asked meanwhile for it to run.
 */
function destroyModel() {
  serving = false;
  inFlight.length = 0;
  sourceModel = sourceGround = null;
  sectionPlan = null;
  sectionAverager.reset();
  if (model) {
    try { model.destroy?.(); } catch {}
    model = null;
  }
}

async function placeOrRestart(saved, { from = null, paused = true, mobile = mobileMode } = {}) {
  const sameGeography = JSON.stringify(savedGeography(saved)) === JSON.stringify(currentGeography);
  if (model && saved.N === currentN && sameGeography && savedRelax(saved) === null) saved.grid = { relax: stateRelax(saved, currentTopography).relax };
  const lakeGiven = savedLakeOptions(saved);
  const nextOptions = withIceRecords(startOptions({ ...saved.options, ...(Object.keys(lakeGiven).length ? { lake: lakeGiven } : {}) }, lastStart?.options), saved);
  if (!model || saved.N !== currentN || !sameGeography || savedRelax(saved) !== model.mesh.relax || !sameLevels(savedLevels(saved), model.core.levels) || terrainKey(startTerrain(lastStart, saved)) !== terrainKey(currentTerrain) || !sameOptions(nextOptions, currentOptions)) {
    await start({ ...lastStart, from: from ?? lastStart?.from ?? null, saved, paused, mobile });
    return;
  }
  serving = false;
  status('restoring the snapshot…', 0.85);
  await placeSaved(model, saved, currentN);
  currentSoilSeed = saved.soilSeed ?? null;
  sectionAverager.reset();
  restartRain();
  serving = true;
  self.postMessage({ type: 'ready', N: currentN, relax: model.mesh.relax, cells: model.mesh.nCells, layers: model.core.K, levels: Array.from(model.core.levels), dt, day: model.time / 86400, workers: lastStart?.workers ?? 1, options: currentOptions, diagnoseFirst: model.boundaryLayer ? model.boundaryLayer.diagnoseFirst : null, ...oceanMessage(model), ...geographyMessage(model) });
  await sendFrame();
  sourceModel = sourceGround = null;
}

async function loadRun(message) {
  const mobile = Boolean(message.mobile ?? mobileMode);
  let saved = await fetchWithProgress(message.from, 0, 0.75, { mobile });
  await placeOrRestart(saved, { from: message.from, paused: message.paused ?? true, mobile });
  saved = null;
}

async function restore(snapshot) {
  const saved = { N: snapshot.N, K: snapshot.K, day: snapshot.day, time: snapshot.time, terrain: !!snapshot.terrain, ...(snapshot.terrainOptions ? { terrainOptions: snapshot.terrainOptions } : {}), ...(snapshot.grid ? { grid: snapshot.grid } : {}), ...geographyHeader(savedGeography(snapshot)) };
  for (const [name, buffer] of Object.entries(snapshot.arrays)) saved[name] = new Float64Array(buffer);
  if (snapshot.ocean) saved.ocean = { ...groupHeader(snapshot.ocean), ...Object.fromEntries(Object.entries(groupArrays(snapshot.ocean)).map(([k, buffer]) => [k, new Float64Array(buffer)])) };
  if (snapshot.land) saved.land = Object.fromEntries(Object.entries(snapshot.land).map(([k, buffer]) => [k, new Float64Array(buffer)]));
  if (snapshot.options) saved.options = snapshot.options;
  if (snapshot.soilSeed) saved.soilSeed = snapshot.soilSeed;
  await placeOrRestart(saved, { paused: true });
}

async function start(message) {
  mobileMode = Boolean(message.mobile ?? mobileMode);
  maxQueueDepth = mobileMode ? 1 : QUEUE_DEPTH;
  lastStart = { ...message, saved: null };
  destroyModel();
  let saved = message.saved ?? null;
  if (!saved && message.from) {
    saved = await fetchWithProgress(message.from, 0, 0.5, { mobile: mobileMode });
  }
  const N = message.N ?? saved?.N ?? 16;
  const gpuWanted = message.engine === 'gpu' && typeof navigator !== 'undefined' && navigator.gpu;
  const lakeGiven = saved ? savedLakeOptions(saved) : {};
  const given = withIceRecords(startOptions(saved ? { ...saved.options, ...(Object.keys(lakeGiven).length ? { lake: lakeGiven } : {}) } : null, message.options), saved), options = { ...given };
  const exchangeNote = given.ocean ? frictionMinimumNote(given.ocean.iceExchange) : null;
  if (exchangeNote) console.warn(exchangeNote);
  if (options.lake?.missingBed === 'hydrolakes') options.lake = { ...options.lake, lakeDepths: await loadLakeDepths() };
  const geography = message.land === false ? { ...LEGACY_GEOGRAPHY } : saved ? savedGeography(saved) : checkGeography({ ...FRESH_GEOGRAPHY, ...(message.geography ?? {}) });
  if (message.land !== false) {
    status('loading the topography…', 0.52);
    options.topography = await loadTopography(message.topography ?? topographyUrl(geography.topography).href, geography.topography);
    options.subgrid = await loadSubgrid(N, geography.topography, geography.mask);
    const sheets = geographyOptions(geography, geography.iceSheets === 'rule' ? null : await loadLandIce());
    options.geography = { ...(options.geography ?? {}), ...sheets.geography, ...(geography.mask && geography.mask !== 'raster' ? { maskData: await loadMask(N, geography.mask) } : {}) };
    options.land = { ...sheets.land, ...(options.land ?? {}) };
    if (options.land.coverGoal === 'observed' || (!saved && (options.land.start ?? 'observed') === 'observed')) options.geography.landCover = await loadLandCover();
    if (!saved && (options.land.start ?? 'observed') === 'observed') options.geography.soilWater = await loadSoilWater();
  }
  if (!saved && message.land !== false && message.climatology !== false) {
    const climatology = await loadOceanClimatology(message.climatology ?? null, 0.53, 0.55);
    if (climatology) options.ocean = { ...(options.ocean ?? {}), climatology };
  }
  if (climatologyOn(options.radiation)) options.radiation = { ...options.radiation, aerosolData: await loadAerosolFile() };
  options.terrain = startTerrain(message, saved);
  sourceGround = saved && saved.N !== N ? await savedGround(saved) : null;
  if (saved?.ocean?.generator) options.ocean = { ...(options.ocean ?? {}), generator: saved.ocean.generator };
  if (saved) options.levels = savedLevels(saved);
  else if (message.levels) options.levels = sigmaInterfaces(message.levels);
  const workers = message.workers ?? 1;
  const step = message.dt ?? 1350 * 16 / N;
  Object.assign(options, withCadence(options, step, N));
  status(`building the N=${N} grid…`, 0.55);
  const found = saved && saved.N === N ? stateGrid(saved, options.topography ?? null) : null;
  if (found) saved.grid = { relax: found.relax };
  const grid = found ? found.mesh : new Grid(N);
  status(gpuWanted ? 'compiling the GPU model…' : workers > 1 ? `starting ${workers} workers…` : 'building the model…', 0.65);
  const built = gpuWanted ? await createGpuModel(grid, options) : workers > 1 ? await createParallelModel(grid, options, workers) : createModel(grid, options);
  await built.settle?.();
  serving = false;
  model = built;
  if (built.gpu) built.gpu.device.lost.then((info) => { if (info.reason === 'destroyed' || model !== built) return; running = false; self.postMessage({ type: 'halted', day: model.time / 86400, reason: `the GPU device was lost (${info.message || info.reason}) — reload the page` }); });
  currentN = N;
  currentTerrain = options.terrain;
  currentOptions = given;
  currentSoilSeed = saved?.soilSeed ?? null;
  currentTopography = options.topography ?? null;
  currentGeography = geography;
  dt = step;
  stepsPerFrame = message.stepsPerFrame ?? Math.max(2, Math.round((gpuWanted ? (mobileMode ? 12 : 24) : (mobileMode ? 6 : 8)) * 16 / N));
  status(saved ? 'placing the saved state…' : 'building the initial state…', 0.8);
  const init = initialState(model, saved, N);
  for (let a = 0; a < init.length; a++) model.state[a].set(init[a]);
  placeIce(model, saved, N);
  placeDeck(model, saved, N);
  const lakePlaced = placeLake(model, saved, N);
  status('uploading the state…', 0.92);
  if (model.load) model.load({ ocean: false });
  await model.settle?.();
  if (model.ocean) {
    if (saved && saved.ocean) model.ocean.load(saved.N === N ? saved.ocean : regridOcean(sourceFor(saved), model, saved.ocean, (fraction, text) => status(`regridding ${text}…`, 0.93)), model.state[3], model.state[6], undefined, oceanPhase(model, saved.time, dt));
    else model.ocean.initialize(model.state[3], model.state[6]);
  }
  await model.settle?.();
  placeLand(model, saved, N);
  await model.settle?.();
  placeEnergy(model, saved);
  if (saved && saved.N === N && model.writeFreshwater) model.writeFreshwater(lakeWater(saved, lakePlaced));
  saved = null;
  if (message.subscription) subscription = { ...subscription, ...message.subscription };
  restartRain();
  serving = true;
  self.postMessage({ type: 'ready', N, relax: model.mesh.relax, cells: model.mesh.nCells, layers: model.core.K, levels: Array.from(model.core.levels), dt, day: model.time / 86400, workers, options: currentOptions, diagnoseFirst: model.boundaryLayer ? model.boundaryLayer.diagnoseFirst : null, ...oceanMessage(model), ...geographyMessage(model) });
  refresh();
  sourceModel = sourceGround = null;
}

export async function placeSaved(model, saved, N, step = dt) {
  const init = initialState(model, saved, N);
  for (let a = 0; a < init.length; a++) model.state[a].set(init[a]);
  placeIce(model, saved, N);
  placeDeck(model, saved, N);
  const lakePlaced = placeLake(model, saved, N);
  if (model.load) model.load({ ocean: false });
  await model.settle?.();
  if (model.dragsDue) model.dragsDue();
  if (model.ocean) { if (saved.ocean) model.ocean.load(saved.ocean, model.state[3], model.state[6], undefined, oceanPhase(model, saved.time, step)); else model.ocean.initialize(model.state[3], model.state[6]); }
  await model.settle?.();
  placeLand(model, saved, N);
  await model.settle?.();
  placeEnergy(model, saved);
  if (model.writeFreshwater) model.writeFreshwater(lakeWater(saved, lakePlaced));
  model.time = saved.time;
}

const CARRIED_FIELDS = [
  ['boundaryDepth', (model) => model.boundaryLayer?.depth, true],
  ['mixingTop', (model) => model.boundaryLayer?.mixingTop, true],
  ['boundaryRegime', (model) => model.boundaryLayer?.regime, false],
  ['boundaryBuoyancy', (model) => model.boundaryLayer?.buoyancyFlux, false],
  ['subcloudVirtual', (model) => model.moist?.subcloudVirtual, false],
  ['windSpeed', (model) => model.surface?.windSpeed, false],
  ['evaporation', (model) => model.radiation?.evaporation, false],
  ['exchangeHeat', (model) => (model.exchange && !model.exchange.fixed ? model.exchange.heat : null), false],
  ['exchangeWind', (model) => model.exchange?.wind, false],
];

export function savedCarried(model) {
  const ground = model.gpu ? null : model.surfaceGeopotential, saved = {};
  for (const [name, field, height] of CARRIED_FIELDS) {
    const values = field(model);
    if (!values) continue;
    saved[name] = Float64Array.from(values, (v, i) => (height && ground ? v - ground[i] / model.core.diagnostics.g : v));
    // (h − a) + a can miss h by an ulp: the run steps on from the heights a restore places.
    if (height && ground) for (let i = 0; i < values.length; i++) values[i] = saved[name][i] + ground[i] / model.core.diagnostics.g;
  }
  return saved;
}

export function placeCarried(model, saved) {
  const ground = model.gpu ? null : model.surfaceGeopotential;
  if (!saved) return;
  for (const [name, field, height] of CARRIED_FIELDS) {
    const value = saved[name], target = field(model);
    if (!value || !target || value.length !== target.length) continue;
    target.set(value);
    if (height && ground) for (let i = 0; i < target.length; i++) target[i] += ground[i] / model.core.diagnostics.g;
  }
  const flux = model.gpu ? null : model.seaIce?.oceanFlux;
  if (flux && saved.iceOceanFlux?.length === flux.length && !saved.ocean?.flux) flux.set(saved.iceOceanFlux);
}
