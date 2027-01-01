const SECURITY_HEADERS = {
  'Cross-Origin-Opener-Policy': 'same-origin',
  'Cross-Origin-Embedder-Policy': 'require-corp',
  'Cross-Origin-Resource-Policy': 'same-origin',
};

const STATE_FILE = /\.(?:parts\.json|bin(?:\.gz)?|json(?:\.gz)?)$/;

function contentTypeFor(key) {
  if (key.endsWith('.json')) return 'application/json; charset=utf-8';
  if (key.endsWith('.gz')) return 'application/gzip';
  return 'application/octet-stream';
}

function cacheControlFor(key) {
  if (key === 'catalog.json') return 'public, max-age=60, stale-while-revalidate=300';
  return 'public, max-age=31536000, immutable';
}

async function listRunKeys(bucket) {
  const keys = [];
  let cursor;
  while (true) {
    const page = await bucket.list({ cursor, limit: 1000 });
    for (const obj of page.objects) keys.push(obj.key);
    if (!page.truncated) break;
    cursor = page.cursor;
  }
  return keys;
}

function applyHeaders(headers, key, etag, size) {
  for (const [k, v] of Object.entries(SECURITY_HEADERS)) headers.set(k, v);
  headers.set('Content-Type', contentTypeFor(key));
  headers.set('Cache-Control', cacheControlFor(key));
  if (etag) headers.set('ETag', etag);
  if (size !== undefined) headers.set('Content-Length', String(size));
}

export default {
  async fetch(request, env) {
    const url = new URL(request.url);
    if (!url.pathname.startsWith('/runs')) return env.ASSETS.fetch(request);
    if (request.method !== 'GET' && request.method !== 'HEAD') {
      return new Response('Method Not Allowed', { status: 405, headers: { Allow: 'GET, HEAD', ...SECURITY_HEADERS } });
    }
    if (!env.RUNS) return env.ASSETS.fetch(request);

    if (url.pathname === '/runs' || url.pathname === '/runs/') {
      const keys = (await listRunKeys(env.RUNS)).filter((k) => k !== 'catalog.json' && STATE_FILE.test(k)).sort();
      const body = `<!doctype html><meta charset="utf-8"><ul>${keys.map((k) => `<li><a href="${encodeURIComponent(k)}">${k}</a></li>`).join('')}</ul>`;
      return new Response(request.method === 'HEAD' ? null : body, {
        headers: { 'Content-Type': 'text/html; charset=utf-8', 'Cache-Control': 'public, max-age=60, stale-while-revalidate=300', ...SECURITY_HEADERS },
      });
    }

    const rawKey = url.pathname.slice('/runs/'.length);
    let key;
    try { key = decodeURIComponent(rawKey); } catch { return new Response('Bad Request', { status: 400, headers: SECURITY_HEADERS }); }
    if (!key || key.includes('..') || key.includes('/')) {
      return new Response('Not Found', { status: 404, headers: SECURITY_HEADERS });
    }

    if (request.method === 'HEAD') {
      const head = await env.RUNS.head(key);
      if (!head) return env.ASSETS.fetch(request);
      const headers = new Headers();
      applyHeaders(headers, key, head.httpEtag, head.size);
      return new Response(null, { status: 200, headers });
    }

    const obj = await env.RUNS.get(key, { onlyIf: request.headers });
    if (!obj) return env.ASSETS.fetch(request);
    const headers = new Headers();
    applyHeaders(headers, key, obj.httpEtag, obj.size);
    if (!('body' in obj) || obj.body === null) {
      return new Response(null, { status: 304, headers });
    }
    return new Response(obj.body, { status: 200, headers });
  },
};
