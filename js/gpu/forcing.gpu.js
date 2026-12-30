import { emptyBuffer, storageBuffer, readRanges } from './device.module.js';
import { physicsConstants, physicsFunctions, seaSurfaceWgsl, snowOnSea } from './physics.gpu.js';
import { nearestLayer, STABILITY_SIGMA } from '../physics/radiation.module.js';
import { encodeForcing } from '../forcing.module.js';
import { gridHeader } from '../stateGrid.module.js';

/*
 * The GPU side of forcing.module.js for a model of model.gpu.js.
 *
 * createForcingRecorder sums, after each model step, what the step
 * handed the ocean and sea ice, and `day` turns the sums into one day's
 * forcing file. It counts the model's steps from its own creation to
 * know which were ocean steps, so it must be created before the model's
 * first step and see every step after; `step` records through the
 * model's core, so inside model.stepBatch it belongs in the per-step
 * callback, where it lands after its step. Runoff comes from
 * model.land.runoff, a running total the model's diagnostics frame
 * advances, rather than from the sums, so `day` belongs after the day's
 * model.diagnostics().
 * `checkpoint` returns the part of a day summed so far (after a
 * model.diagnostics() for the runoff), and a recorder created with it as
 * `from`, on a model loaded from the state saved at that step, carries
 * the day on; either must fall on an ocean step, since the new recorder
 * counts its ocean steps afresh.
 *
 * createForcedOcean steps the ocean and sea ice alone under a recorded
 * day. Each `step` is one atmosphere step of the physics kernel's
 * sea-cell surface (seaSurfaceWgsl) under the recorded net flux plus
 * the restoring −restore·(SST − recorded SST) on the open water, and of
 * the recorded snowfall; every everySteps-th, counted from creation as
 * the coupled model counts, also takes the recorded freshwater and steps
 * the ocean as advanceCoupled does, with the recorded stress in place of
 * the lowest wind's, and returns true.
 * The lead/ice split of the flux takes the recorded shortwave reaching
 * the surface times the diffuse albedo contrast of the ice as it stands,
 * and the sunlight passing the top layer is the recorded absorbed
 * shortwave's share.
 * Surface temperature, ice and concentration stay on the device in the
 * atmosphere's buffers, where the coupled model keeps them.
 */
const WORKGROUP = 64;

function seq(names) { const out = {}; let off = 0; for (const [name, n] of names) { out[name] = off; off += n; } out.total = off; return out; }

function compile(model, name, body, prefix, offsets, out) {
  const { gpu, oceanEngine: ocean } = model;
  const { device, buffers } = gpu;
  const phys = gpu.physics;
  const constants = physicsConstants({ ...phys, kTop: gpu.kTop, stratusLayer: nearestLayer(gpu.sigmaMid, phys.stratusSigma), stabilityLayer: nearestLayer(gpu.sigmaMid, STABILITY_SIGMA) });
  const names = ['MI', 'MF', 'LV', 'IN', 'OUT', 'D', 'P', 'PH', 'OD', 'OMI'];
  const code = `${gpu.preludeConstants}
${names.map((n, b) => `@group(0) @binding(${b}) var<storage, read_write> ${n}: array<${n === 'MI' || n === 'OMI' ? 'i32' : 'f32'}>;`).join('\n')}
${constants}
${physicsFunctions(phys)}
const O_STRESS: i32 = ${ocean.layout.OD.STRESS};
const O_GEE: i32 = ${ocean.layout.MI.GEE};
const O_EDGES: i32 = ${ocean.packing.edges.length};
${ocean.layout.OD.TAUA === undefined ? '' : `const O_TAUA: i32 = ${ocean.layout.OD.TAUA};`}
${Object.entries(offsets).filter(([k]) => k !== 'total').map(([k, v]) => `const ${prefix}${k}: i32 = ${v};`).join('\n')}
@compute @workgroup_size(${WORKGROUP}) fn main(@builtin(global_invocation_id) id: vec3<u32>) {
  let n = i32(id.x) + i32(id.y) * ${65535 * WORKGROUP};
${body}
}`;
  const layout = device.createBindGroupLayout({ entries: names.map((_, binding) => ({ binding, visibility: GPUShaderStage.COMPUTE, buffer: { type: 'storage' } })) });
  const pipeline = device.createComputePipeline({ label: name, layout: device.createPipelineLayout({ bindGroupLayouts: [layout] }), compute: { module: device.createShaderModule({ code, label: name }), entryPoint: 'main' } });
  const params = storageBuffer(device, new Float32Array(8));
  const group = device.createBindGroup({ layout, entries: [buffers.MI, buffers.MF, buffers.LV, buffers.S, out, buffers.D, params, buffers.PH, ocean.buffers.OD, ocean.buffers.MI].map((buffer, binding) => ({ binding, resource: { buffer } })) });
  return function run(values, count) {
    gpu.writeParams(Float32Array.from({ length: 8 }, (_, k) => values[k] ?? 0), params);
    gpu.compute((pass) => {
      pass.setPipeline(pipeline);
      pass.setBindGroup(0, group);
      const groups = Math.ceil(count / WORKGROUP);
      pass.dispatchWorkgroups(Math.min(groups, 65535), Math.ceil(groups / 65535));
    });
  };
}

export async function createForcingRecorder(model, from = null) {
  const { gpu, mesh, oceanEngine: ocean } = model;
  const { device } = gpu;
  const C = mesh.nCells, E = mesh.nEdges, PH = gpu.layout.PH;
  const SUMMED = ['netFlux', 'shortwave', 'shortwaveDown', 'sensible', 'evaporation', 'surfaceT', 'sst', 'ice', 'concentration', 'snowfall', 'rain'];
  const PER_SECOND = new Set(['snowfall', 'rain']);
  const drifting = ocean.layout.OD.TAUA !== undefined;
  const A = seq([...SUMMED.map((name) => [name, C]), ['stress', E], ...(drifting ? [['airStress', E]] : [])]);
  const acc = emptyBuffer(device, 4 * A.total);
  const run = compile(model, 'recordForcing', `
  if (n < O_EDGES && P[0] > 0.5) { let e = OMI[O_GEE + n]; OUT[A_stress + e] += OD[O_STRESS + n];${drifting ? ' OUT[A_airStress + e] += OD[O_TAUA + n];' : ''} }
  if (n >= C) { return; }
  let i = n; let ice = IN[S_ICE + i]; let conc = PH[PH_CONC + i];
  OUT[A_netFlux + i] += PH[PH_SFLUX + i];
  OUT[A_shortwave + i] += PH[PH_ABS + i] - PH[PH_ATMSW + i];
  OUT[A_shortwaveDown + i] += PH[PH_SWDN + i];
  OUT[A_sensible + i] += PH[PH_SH + i];
  OUT[A_evaporation + i] += PH[PH_EVAP + i];
  OUT[A_surfaceT + i] += IN[S_TS + i];
  OUT[A_sst + i] += select(IN[S_TS + i], FREEZING, ice > 0.0);
  OUT[A_ice + i] += ice;
  OUT[A_concentration + i] += select(0.0, select(conc, 1.0, conc <= 0.0), ice > 0.0);
  let amount = PH[PH_STEPRAIN + i];
  OUT[A_rain + i] += amount;
  let bottom = (K - 1) * C + i;
  if (PH[PH_LAND + i] < 0.5 && amount > 0.0 && IN[S_TH + bottom] * D[D_EXM + bottom] < MELTING) { OUT[A_snowfall + i] += amount; }`, 'A_', A, acc);

  const runoffNow = model.land ? Float64Array.from(model.land.runoff) : null;
  let runoffBefore = runoffNow && from ? Float64Array.from(runoffNow, (x, i) => x - from.runoff[i]) : runoffNow;
  let timeBefore = model.time - (from ? from.seconds : 0);
  if (from) {
    if (from.sums.length !== A.total) throw new Error(`the recorder checkpoint holds ${from.sums.length} sums, not ${A.total}`);
    device.queue.writeBuffer(acc, 0, Float32Array.from(from.sums));
    device.queue.writeBuffer(acc, 4 * A.rain, Float32Array.from(from.rain));
  }
  let counted = 0, steps = from ? from.steps : 0, oceanSteps = from ? from.oceanSteps : 0;

  return {
    step() {
      const oceanStep = ++counted % ocean.everySteps === 0;
      steps++;
      if (oceanStep) oceanSteps++;
      run([oceanStep ? 1 : 0], Math.max(C, E));
    },
    async checkpoint() {
      const [sums] = await readRanges(device, acc, [{ offset: 0, length: A.total }]);
      return {
        sums: Float32Array.from(sums), steps, oceanSteps, seconds: model.time - timeBefore,
        rain: Float64Array.from(sums.subarray(A.rain, A.rain + C)),
        runoff: model.land ? Float64Array.from(model.land.runoff, (x, i) => x - runoffBefore[i]) : new Float64Array(C),
      };
    },
    async day(day) {
      const views = await readRanges(device, acc, [...SUMMED.map((name) => ({ offset: A[name], length: C })), { offset: A.stress, length: E }, ...(drifting ? [{ offset: A.airStress, length: E }] : [])]);
      const seconds = model.time - timeBefore;
      const fields = Object.fromEntries(SUMMED.map((name, n) => [name, Float32Array.from(views[n], (x) => x / (PER_SECOND.has(name) ? seconds : steps))]));
      fields.stress = Float32Array.from(views[SUMMED.length], (x) => x / Math.max(1, oceanSteps));
      if (drifting) fields.airStress = Float32Array.from(views[SUMMED.length + 1], (x) => x / Math.max(1, oceanSteps));
      fields.runoff = model.land ? Float32Array.from(model.land.runoff, (x, i) => (x - runoffBefore[i]) / seconds) : new Float32Array(C);
      const bytes = encodeForcing({ N: Math.round(Math.sqrt((C - 2) / 10)), ...gridHeader(mesh), geography: model.geographyRecord ?? null, day, time: model.time, seconds, steps, oceanSteps }, fields);
      device.queue.writeBuffer(acc, 0, new Float32Array(A.total));
      runoffBefore = model.land ? Float64Array.from(model.land.runoff) : null; timeBefore = model.time;
      steps = 0; oceanSteps = 0;
      return bytes;
    },
  };
}

export function createForcedOcean(model) {
  const { gpu, mesh, oceanEngine: ocean } = model;
  const { device } = gpu;
  for (const option of ['iceLight', 'leadPenetration']) if (gpu.physics[option]) throw new Error(`the forced surface restores the sea through the leads' share of the sunlight contrast, so it takes no ice.${option}`);
  if ((gpu.physics.categories ?? 1) > 1) throw new Error('the forced surface does not support multi-category ice (ice.categories > 1)');
  const C = mesh.nCells, E = mesh.nEdges, PH = gpu.layout.PH;
  const F = seq([['netFlux', C], ['shortwave', C], ['shortwaveDown', C], ['sst', C], ['snowfall', C], ['stress', E]]);
  const forcing = emptyBuffer(device, 4 * F.total);
  const run = compile(model, 'forcedSurface', `
  let i = n; if (i >= C) { return; }
  if (PH[PH_LAND + i] > 0.5) { return; }
  let dt = P[0];
  let skin = IN[S_TS + i]; let ice = IN[S_ICE + i];
  let conc0 = PH[PH_CONC + i]; let snow0 = PH[PH_SNOW + i];
  let cover = select(0.0, select(conc0, 1.0, conc0 <= 0.0), ice > 0.0);
  let pull = -P[1] * (select(skin, FREEZING, ice > 0.0) - OUT[FC_sst + i]);
  let net = OUT[FC_netFlux + i] + (1.0 - cover) * pull;
  let absorbed = OUT[FC_shortwave + i];
  let contrast = OUT[FC_shortwaveDown + i] * (${gpu.physics.meltPonds ? 'iceCellAlbedo(i, ice, ALB_DIF_WATER, snow0, skin, PH[PH_SNOWALB + i])' : 'surfaceAlbedo(ice, ALB_DIF_WATER, snow0, skin, PH[PH_SNOWALB + i])'} - ALB_DIF_WATER) + pull;
  let ocean = PH[PH_OFLUX + i]; let capacity = PH[PH_CAP + i];
  var T = skin; var h = ice;
  ${seaSurfaceWgsl({ ...gpu.physics, exchangeOptions: { ...gpu.physics.exchangeOptions, seaIceTiles: 'single' } })}
  IN[S_TS + i] = T; IN[S_ICE + i] = h;
  let snowfall = OUT[FC_snowfall + i] * dt;
  if (snowfall > 0.0) {
    ${snowOnSea('snowfall')}
  }`, 'FC_', F, forcing);
  const loadStress = compile(model, 'forcedStress', `
  if (n >= O_EDGES) { return; }
  OD[O_STRESS + n] = OUT[FC_stress + OMI[O_GEE + n]];`, 'FC_', F, forcing);
  let counted = 0, perInterval = 0;

  return {
    /*
     * The day's forcing (forcing.module.js fields), with the freshwater
     * written as the amounts of one ocean step of `oceanDt` seconds.
     */
    setDay(fields, oceanDt) {
      for (const name of ['netFlux', 'shortwave', 'shortwaveDown', 'sst', 'snowfall', 'stress']) device.queue.writeBuffer(forcing, 4 * F[name], Float32Array.from(fields[name]));
      if (ocean.iceDrift) {
        if (!fields.airStress) throw new Error('a drifting ocean replays only forcing that records the air stress (version 2)');
        ocean.setAirStress(fields.airStress);
      }
      device.queue.writeBuffer(gpu.buffers.PH, 4 * PH.EVAP, Float32Array.from(fields.evaporation));
      device.queue.writeBuffer(gpu.buffers.PH, 4 * PH.RAIN, Float32Array.from(fields.rain, (x) => x * oceanDt));
      device.queue.writeBuffer(gpu.buffers.PH, 4 * PH.RUNOFF, Float32Array.from(fields.runoff, (x) => x * oceanDt));
      perInterval = oceanDt;
    },
    step(dt, restore, time = null) {
      run([dt, restore], C);
      if (++counted % ocean.everySteps !== 0) return false;
      const oceanDt = ocean.everySteps * dt;
      if (Math.abs(oceanDt - perInterval) > 1e-6 * oceanDt) throw new Error(`setDay was given an ocean step of ${perInterval} s, not ${oceanDt} s`);
      ocean.forgetAccumulated('rain');
      ocean.forgetAccumulated('runoff');
      ocean.accumulateFreshwater(oceanDt);
      if (ocean.iceDrift) ocean.driftStep(oceanDt);
      ocean.readSurfaceFromAtmosphere();
      loadStress([], ocean.packing.edges.length);
      ocean.step(oceanDt);
      ocean.phases.regrid(oceanDt); ocean.phases.column(oceanDt);
      ocean.salt(oceanDt);
      ocean.writeSurface(oceanDt);
      return true;
    },
  };
}
