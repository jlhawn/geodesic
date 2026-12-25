import { test } from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { mkdtempSync, writeFileSync, readFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { createHash } from 'node:crypto';
import { gunzipSync } from 'node:zlib';
import { runId, encodeState, decodeState } from '../js/stateFile.module.js';
import { SST_FIELDS } from '../js/sstMeans.module.js';

const SCRIPT = new URL('../scripts/splitState.mjs', import.meta.url).pathname;
const hex = (bytes) => createHash('sha256').update(bytes).digest('hex');

test('splitState writes hashed parts with a manifest naming the run by its content, and rewrites a manifest in place', async () => {
  const dir = mkdtempSync(join(tmpdir(), 'split-'));
  const state = { N: 4, day: 7, pi: Array.from({ length: 4000 }, (_, i) => Math.sin(i)) };
  writeFileSync(join(dir, 'c_state_day7.json'), JSON.stringify(state));
  execFileSync('node', [SCRIPT, join(dir, 'c_state_day7.json'), String(1 / 1024)]);
  const manifest = JSON.parse(readFileSync(join(dir, 'c_state_day7.parts.json'), 'utf8'));
  assert.equal(manifest.name, 'c_state_day7');
  assert.ok(manifest.parts.length > 1);
  for (const part of manifest.parts) {
    const bytes = readFileSync(join(dir, part.file));
    assert.equal(part.bytes, bytes.length);
    assert.equal(part.sha256, hex(bytes));
  }
  assert.equal(manifest.id, await runId(manifest.parts));
  assert.deepEqual(JSON.parse(gunzipSync(Buffer.concat(manifest.parts.map((part) => readFileSync(join(dir, part.file))))).toString()), state);
  const written = readFileSync(join(dir, 'c_state_day7.parts.json'), 'utf8');
  execFileSync('node', [SCRIPT, join(dir, 'c_state_day7.parts.json')]);
  assert.equal(readFileSync(join(dir, 'c_state_day7.parts.json'), 'utf8'), written);
});

test('splitState leaves a binary state\'s SST ring out of its parts and the rest as it was saved, and splits a state without one byte for byte', async () => {
  const dir = mkdtempSync(join(tmpdir(), 'split-'));
  const C = 42, values = (length, from) => Float64Array.from({ length }, (_, i) => from + i / 3);
  const state = {
    N: 2, K: 3, day: 12, time: 12 * 86400, terrain: true, grid: { relax: 30 },
    pi: values(C, 1e5), theta: Float32Array.from(values(3 * C, 290)), levels: Float64Array.of(0, 0.3, 0.7, 1), energyRecord: values(6, 1),
    ocean: { vertical: 'hybrid', generator: 'hybrid', h: values(2 * C, 10), T: Float32Array.from(values(2 * C, 280)), densities: Float64Array.of(1024.5, 1027.25) },
    land: { snow: Float32Array.from(values(C, 0)), record: values(4, 2) },
  };
  const f64 = ['pi', 'ocean.h'], ring = { sstMeans: Float32Array.from(values(2 * C, 280)), sstMeanDays: Float64Array.of(11, 12), sstSum: values(C, 0), sstSamples: 5 };
  const split = (name, bytes) => {
    writeFileSync(join(dir, `${name}.bin`), bytes);
    execFileSync(process.execPath, [SCRIPT, join(dir, `${name}.bin`), String(1 / 1024)]);
    const { parts } = JSON.parse(readFileSync(join(dir, `${name}.parts.json`), 'utf8'));
    return gunzipSync(Buffer.concat(parts.map((part) => readFileSync(join(dir, part.file)))));
  };
  const plain = encodeState(state, { f64 });
  assert.ok(split('plain_day0012', plain).equals(plain));
  const parted = await decodeState(new Uint8Array(split('ringed_day0012', encodeState({ ...state, ...ring }, { f64 }))));
  for (const name of SST_FIELDS) assert.ok(!(name in parted), name);
  assert.deepEqual(parted, await decodeState(plain));
});

test('splitState leaves a binary state\'s 30-day means out of its parts and the rest as it was saved', async () => {
  const dir = mkdtempSync(join(tmpdir(), 'split-'));
  const C = 42, values = (length, from) => Float64Array.from({ length }, (_, i) => from + i / 3);
  const state = { N: 2, K: 3, day: 12, time: 12 * 86400, grid: { relax: 30 }, pi: values(C, 1e5), theta: Float32Array.from(values(3 * C, 290)), ocean: { vertical: 'hybrid', h: values(2 * C, 10) }, land: { snow: Float32Array.from(values(C, 0)) } };
  const f64 = ['pi', 'ocean.h'], means = { fields: ['mslp'], every: 8, samples: 4, days: 1, start: 0, mslp: Float32Array.from(values(C, 1e5)), mslpSum: values(C, 4e5) };
  writeFileSync(join(dir, 'meaned_day0012.bin'), encodeState({ ...state, means }, { f64 }));
  const out = execFileSync(process.execPath, [SCRIPT, join(dir, 'meaned_day0012.bin'), String(1 / 1024)], { encoding: 'utf8' });
  assert.match(out, /its 30-day means left out/);
  const { parts } = JSON.parse(readFileSync(join(dir, 'meaned_day0012.parts.json'), 'utf8'));
  const parted = await decodeState(new Uint8Array(gunzipSync(Buffer.concat(parts.map((part) => readFileSync(join(dir, part.file)))))));
  assert.ok(!('means' in parted));
  assert.deepEqual(parted, await decodeState(encodeState(state, { f64 })));
});

test('splitState leaves the soil goal\'s increments and window out of its parts and the rest of the land as it was saved', async () => {
  const dir = mkdtempSync(join(tmpdir(), 'split-'));
  const C = 42, values = (length, from) => Float64Array.from({ length }, (_, i) => from + i / 3);
  const land = { snow: Float32Array.from(values(C, 0)), soil: Float32Array.from(values(C, 100)) };
  const state = { N: 2, K: 3, day: 12, time: 12 * 86400, grid: { relax: 30 }, pi: values(C, 1e5), theta: Float32Array.from(values(3 * C, 290)), ocean: { vertical: 'hybrid', h: values(2 * C, 10) }, land };
  const goal = { goalAdded: Float32Array.from(values(C, 1)), goalRemoved: Float32Array.from(values(C, 2)), goalCover: Float32Array.from(values(C, 0)), goalTrees: Float32Array.from(values(C, 0)) };
  const f64 = ['pi', 'ocean.h'];
  writeFileSync(join(dir, 'goaled_day0012.bin'), encodeState({ ...state, goalSince: 0, goalOpen: false, land: { ...land, ...goal } }, { f64 }));
  const out = execFileSync(process.execPath, [SCRIPT, join(dir, 'goaled_day0012.bin'), String(1 / 1024)], { encoding: 'utf8' });
  assert.match(out, /its soil-goal increments left out/);
  const { parts } = JSON.parse(readFileSync(join(dir, 'goaled_day0012.parts.json'), 'utf8'));
  const parted = await decodeState(new Uint8Array(gunzipSync(Buffer.concat(parts.map((part) => readFileSync(join(dir, part.file)))))));
  assert.ok(!('goalSince' in parted) && !('goalOpen' in parted));
  assert.deepEqual(Object.keys(parted.land).sort(), ['snow', 'soil']);
  assert.deepEqual(parted, await decodeState(encodeState(state, { f64 })));
});

test('splitState records RADIATION and MOIST in the header of a binary state\'s parts as its options with the shortwave scheme, the aerosol, bergeronAutoconversion, pcapeMinimum, the land\'s soil at their defaults where not given, and the boundary layer\'s order as made only where the header records one, and keeps the arrays as they were saved', async () => {
  const dir = mkdtempSync(join(tmpdir(), 'split-'));
  const C = 42, values = (length, from) => Float64Array.from({ length }, (_, i) => from + i / 3);
  const state = { N: 2, K: 3, day: 12, time: 12 * 86400, grid: { relax: 30 }, pi: values(C, 1e5), theta: Float32Array.from(values(3 * C, 290)), ocean: { vertical: 'hybrid', h: values(2 * C, 10) } };
  const f64 = ['pi', 'ocean.h'], radiation = { cloudColumns: true, cloudSpread: 0.75 }, moist = { stratocumulusInversion: 7, cumulusAscent: 'kinetic' };
  const plain = encodeState(state, { f64 });
  const split = async (name, input, env) => {
    writeFileSync(join(dir, `${name}.bin`), input);
    execFileSync(process.execPath, [SCRIPT, join(dir, `${name}.bin`), String(1 / 1024)], { env: { ...process.env, RADIATION: '', MOIST: '', ...env } });
    const { parts } = JSON.parse(readFileSync(join(dir, `${name}.parts.json`), 'utf8'));
    return decodeState(new Uint8Array(gunzipSync(Buffer.concat(parts.map((part) => readFileSync(join(dir, part.file)))))));
  };
  const both = await split('f_day0012', plain, { RADIATION: JSON.stringify(radiation), MOIST: JSON.stringify(moist) });
  assert.deepEqual(both.options, { radiation: { shortwave: 'layered', aerosol: 'prognostic', ...radiation }, moist: { bergeronAutoconversion: true, bergeronScaling: 'inp', pcapeMinimum: 0.05, ...moist }, land: { soil: 'layers' } });
  const arrays = { ...both };
  delete arrays.options;
  assert.deepEqual(arrays, await decodeState(plain));
  const moistOnly = await split('g_day0012', plain, { MOIST: JSON.stringify(moist) });
  assert.deepEqual(moistOnly.options, { radiation: { shortwave: 'layered', aerosol: 'prognostic' }, moist: { bergeronAutoconversion: true, bergeronScaling: 'inp', pcapeMinimum: 0.05, ...moist }, land: { soil: 'layers' } });
  const previous = await split('h_day0012', plain, { RADIATION: JSON.stringify({ shortwave: 'sequential', aerosol: 'flat' }), MOIST: JSON.stringify({ bergeronAutoconversion: false, bergeronScaling: 'temperature', pcapeMinimum: 0 }) });
  assert.deepEqual(previous.options, { radiation: { shortwave: 'sequential', aerosol: 'flat' }, moist: { bergeronAutoconversion: false, bergeronScaling: 'temperature', pcapeMinimum: 0 }, land: { soil: 'layers' } });
  const recorded = await split('i_day0012', encodeState({ ...state, options: { radiation: { shortwave: 'sequential' }, ocean: { everySteps: 8 } } }, { f64 }), { MOIST: JSON.stringify(moist) });
  assert.deepEqual(recorded.options, { radiation: { shortwave: 'sequential', aerosol: 'prognostic' }, ocean: { everySteps: 8 }, moist: { bergeronAutoconversion: true, bergeronScaling: 'inp', pcapeMinimum: 0.05, ...moist }, land: { soil: 'layers' } });
  const slab = await split('j_day0012', plain, { LAND: JSON.stringify({ soil: 'slab', treeMoisture: false }) });
  assert.deepEqual(slab.options, { radiation: { shortwave: 'layered', aerosol: 'prognostic' }, moist: { bergeronAutoconversion: true, bergeronScaling: 'inp', pcapeMinimum: 0.05 }, land: { soil: 'slab' } });
  const control = await split('k_day0012', encodeState({ ...state, given: { radiation: {}, moist: {}, land: { soil: 'layers' } } }, { f64 }), { MOIST: JSON.stringify(moist) });
  const ordered = await split('l_day0012', encodeState({ ...state, given: { boundaryLayer: { diagnoseFirst: true } } }, { f64 }), { MOIST: JSON.stringify(moist) });
  const exported = await split('m_day0012', encodeState({ ...state, options: { boundaryLayer: { diagnoseFirst: false } } }, { f64 }), { MOIST: JSON.stringify(moist) });
  assert.deepEqual([control.options.boundaryLayer, ordered.options.boundaryLayer, exported.options.boundaryLayer], [{ diagnoseFirst: false }, { diagnoseFirst: true }, { diagnoseFirst: false }]);
});
