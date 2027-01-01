import { test } from 'node:test';
import assert from 'node:assert/strict';
import worker from '../worker.js';

function fakeEnv(store) {
  const RUNS = {
    async list() {
      return { objects: [...store.keys()].map((key) => ({ key })), truncated: false };
    },
    async head(key) {
      const item = store.get(key);
      return item ? { httpEtag: item.etag, size: item.body.length } : null;
    },
    async get(key, opts) {
      const item = store.get(key);
      if (!item) return null;
      if (opts?.onlyIf?.get('if-none-match') === item.etag) return { httpEtag: item.etag, size: item.body.length };
      return { httpEtag: item.etag, size: item.body.length, body: item.body };
    },
  };
  const ASSETS = {
    async fetch(req) {
      return new Response(`asset:${new URL(req.url).pathname}`, { status: 200 });
    },
  };
  return { RUNS, ASSETS };
}

test('worker lists R2 state snapshots at /runs/ and streams objects with COEP/COOP headers', async () => {
  const env = fakeEnv(new Map([
    ['catalog.json', { etag: '"e1"', body: '{"defaults":{}}' }],
    ['w4128_day18615.parts.json', { etag: '"e2"', body: '{"name":"w4128_day18615"}' }],
    ['w4128_day18615.bin.gz.000', { etag: '"e3"', body: new Uint8Array([1, 2, 3]) }],
  ]));

  const idx = await worker.fetch(new Request('https://webgcm.app/runs/'), env);
  assert.equal(idx.status, 200);
  assert.equal(idx.headers.get('Cross-Origin-Embedder-Policy'), 'require-corp');
  const html = await idx.text();
  assert.match(html, /w4128_day18615\.parts\.json/);
  assert.doesNotMatch(html, /catalog\.json/);
  assert.doesNotMatch(html, /\.bin\.gz\.000/);

  const cat = await worker.fetch(new Request('https://webgcm.app/runs/catalog.json'), env);
  assert.equal(cat.status, 200);
  assert.match(cat.headers.get('Cache-Control'), /max-age=60/);
  assert.equal(await cat.text(), '{"defaults":{}}');

  const part = await worker.fetch(new Request('https://webgcm.app/runs/w4128_day18615.bin.gz.000'), env);
  assert.equal(part.status, 200);
  assert.match(part.headers.get('Cache-Control'), /immutable/);
  assert.equal(part.headers.get('Cross-Origin-Resource-Policy'), 'same-origin');

  const notMod = await worker.fetch(new Request('https://webgcm.app/runs/catalog.json', { headers: { 'If-None-Match': '"e1"' } }), env);
  assert.equal(notMod.status, 304);

  const fallback = await worker.fetch(new Request('https://webgcm.app/runs/legacy.parts.json'), env);
  assert.equal(await fallback.text(), 'asset:/runs/legacy.parts.json');

  const bad = await worker.fetch(new Request('https://webgcm.app/runs/..%2Fsecret'), env);
  assert.equal(bad.status, 404);
});
