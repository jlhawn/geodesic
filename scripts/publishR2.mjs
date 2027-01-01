import { readdirSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { spawn } from 'node:child_process';

const [dirArg, bucket = 'geodesic-runs', concurrencyArg = '6'] = process.argv.slice(2);
if (!dirArg) {
  console.error('usage: node scripts/publishR2.mjs <stageDir> [bucket=geodesic-runs] [concurrency=6]');
  process.exit(1);
}

const dir = resolve(dirArg);
const concurrency = Math.max(1, Number(concurrencyArg) || 6);
const files = readdirSync(dir)
  .filter((name) => name === 'catalog.json' || /\.(?:parts\.json|bin\.gz\.\d{3}|bin\.gz|bin|json\.gz)$/.test(name))
  .sort((a, b) => (a === 'catalog.json' ? 1 : b === 'catalog.json' ? -1 : a.localeCompare(b)));

if (!files.length) {
  console.error(`no uploadable run files found in ${dir}`);
  process.exit(1);
}

function contentType(name) {
  if (name.endsWith('.json')) return 'application/json; charset=utf-8';
  if (name.endsWith('.gz')) return 'application/gzip';
  return 'application/octet-stream';
}

function putFile(name) {
  return new Promise((resolvePromise, reject) => {
    const filePath = join(dir, name);
    const args = ['wrangler', 'r2', 'object', 'put', `${bucket}/${name}`, '--file', filePath, '--content-type', contentType(name), '--remote'];
    const child = spawn('npx', args, { stdio: ['ignore', 'pipe', 'pipe'] });
    let err = '';
    child.stderr.on('data', (d) => { err += d; });
    child.on('close', (code) => {
      if (code === 0) resolvePromise();
      else reject(new Error(`${name}: exit ${code}\n${err.trim()}`));
    });
  });
}

let next = 0, done = 0;
const t0 = Date.now();
const catalogLast = files[files.length - 1] === 'catalog.json';
const batch = catalogLast ? files.slice(0, -1) : files;

async function worker() {
  while (true) {
    const idx = next++;
    if (idx >= batch.length) return;
    const name = batch[idx];
    await putFile(name);
    done++;
    if (done % 10 === 0 || done === batch.length) {
      const s = ((Date.now() - t0) / 1000).toFixed(1);
      console.log(`uploaded ${done}/${batch.length} (${s}s)`);
    }
  }
}

await Promise.all(Array.from({ length: Math.min(concurrency, Math.max(1, batch.length)) }, () => worker()));
if (catalogLast) {
  await putFile('catalog.json');
  console.log('uploaded catalog.json');
}
console.log(`done: ${files.length} objects -> r2://${bucket}`);
