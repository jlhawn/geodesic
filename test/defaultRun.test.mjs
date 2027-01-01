import { test } from 'node:test';
import assert from 'node:assert/strict';
import { DEFAULT_RUNS, SEASONAL_RUNS, DEFAULT_RUN, defaultRunFor, loadRunCatalog } from '../js/defaultRun.module.js';

test('a resolution starts from the lowest saved run at least as fine, and above the finest from the finest', () => {
  assert.equal(DEFAULT_RUN, DEFAULT_RUNS[128]);
  for (const N of [8, 16, 32, 48, 64]) assert.equal(defaultRunFor(N), DEFAULT_RUNS[64], `N=${N}`);
  for (const N of [65, 96, 128]) assert.equal(defaultRunFor(N), DEFAULT_RUNS[128], `N=${N}`);
  for (const N of [129, 160, 192, 256]) assert.equal(defaultRunFor(N), DEFAULT_RUNS[192], `N=${N}`);
  assert.equal(defaultRunFor(48, { 32: 'a', 64: 'b', 128: 'c' }), 'b');
  assert.equal(defaultRunFor(32, { 32: 'a', 64: 'b', 128: 'c' }), 'a');
  assert.equal(defaultRunFor(300, { 32: 'a', 64: 'b', 128: 'c' }), 'c');
});

test('seasonal fallback catalog provides four seasons at N=64 and N=128 and survives catalog fetch failure', async () => {
  assert.equal(SEASONAL_RUNS[64].length, 4);
  assert.equal(SEASONAL_RUNS[128].length, 4);
  const realFetch = globalThis.fetch;
  globalThis.fetch = async () => { throw new TypeError('offline'); };
  try {
    const { defaults, seasonal } = await loadRunCatalog(DEFAULT_RUNS, SEASONAL_RUNS);
    assert.deepEqual(defaults, DEFAULT_RUNS);
    assert.deepEqual(seasonal, SEASONAL_RUNS);
  } finally {
    globalThis.fetch = realFetch;
  }
});
