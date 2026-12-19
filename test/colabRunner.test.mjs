import test from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { mkdtempSync, mkdirSync, writeFileSync, readFileSync, readdirSync, rmSync, statSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const root = new URL('..', import.meta.url).pathname;
const dir = mkdtempSync(join(tmpdir(), 'colab-runner-'));
test.after(() => rmSync(dir, { recursive: true, force: true }));

const run = (script, args = [], env = {}) => spawnSync('bash', [join(root, script), ...args], {
  cwd: root,
  env: { ...process.env, ENV_FILE: join(dir, 'absent.env'), ...env },
  encoding: 'utf8',
});

function gcmsHeader(day) {
  const json = Buffer.from(JSON.stringify({ N: 128, K: 48, day }));
  const head = Buffer.alloc(8 + json.length);
  head.write('GCMS', 0, 'ascii');
  head.writeUInt32LE(json.length, 4);
  json.copy(head, 8);
  return head;
}

test('colabSetup.sh and colabRun.sh pass bash -n and are executable, and colabSetup.sh succeeds with SKIP_GPU_CHECK=1', () => {
  for (const rel of ['scripts/colabSetup.sh', 'scripts/colabRun.sh']) {
    const full = join(root, rel);
    assert.equal(spawnSync('bash', ['-n', full], { encoding: 'utf8' }).status, 0, `${rel} syntax`);
    assert.ok((statSync(full).mode & 0o111) !== 0, `${rel} executable`);
  }
  const fakeRepo = join(dir, 'setup-repo');
  mkdirSync(join(fakeRepo, 'scripts'), { recursive: true });
  mkdirSync(join(fakeRepo, 'node_modules', 'webgpu'), { recursive: true });
  writeFileSync(join(fakeRepo, 'scripts', 'colabSetup.sh'), readFileSync(join(root, 'scripts/colabSetup.sh')));
  writeFileSync(join(fakeRepo, 'node_modules', 'webgpu', 'package.json'), '{"version":"0.6.1"}');
  const envFile = join(dir, 'setup.env');
  const r = spawnSync('bash', [join(fakeRepo, 'scripts/colabSetup.sh')], {
    cwd: fakeRepo,
    env: { ...process.env, SKIP_GPU_CHECK: '1', ENV_FILE: envFile },
    encoding: 'utf8',
  });
  assert.equal(r.status, 0, r.stderr);
  assert.match(r.stdout, /GPU check skipped/);
});

test('webgcm_colab.ipynb is valid nbformat 4 JSON and its code cells compile as Python', () => {
  const nb = JSON.parse(readFileSync(join(root, 'notebooks/webgcm_colab.ipynb'), 'utf8'));
  assert.equal(nb.nbformat, 4);
  assert.ok(Array.isArray(nb.cells) && nb.cells.length >= 4);
  const codeCells = nb.cells.filter((c) => c.cell_type === 'code');
  for (const [idx, cell] of codeCells.entries()) {
    const src = cell.source.join('');
    const lines = src.split('\n');
    for (let i = 1; i < lines.length; i++) {
      assert.ok(!lines[i].startsWith('%%'), `cell ${idx} puts cell magic on line ${i + 1}`);
    }
    const py = spawnSync('python3', ['-c', 'import ast, sys; ast.parse(sys.stdin.read())'], { input: src, encoding: 'utf8' });
    assert.equal(py.status, 0, `cell ${idx} python syntax: ${py.stderr}`);
  }
});

test('colabRun.sh --sync-one copies atomically and preserves relative paths under LOCAL_OUT', () => {
  const localOut = join(dir, 'sync-local'), driveDir = join(dir, 'sync-drive');
  mkdirSync(join(localOut, 'forcing'), { recursive: true });
  mkdirSync(driveDir, { recursive: true });

  const top = join(localOut, 'test_day0030.bin');
  const nested = join(localOut, 'forcing', 'forcing-001.bin');
  writeFileSync(top, 'snapshot-v1');
  writeFileSync(nested, 'forcing-v1');

  for (const file of [top, nested]) {
    const r = run('scripts/colabRun.sh', ['--sync-one', file], { LOCAL_OUT: localOut, DRIVE_DIR: driveDir });
    assert.equal(r.status, 0, r.stderr);
  }
  assert.equal(readFileSync(join(driveDir, 'test_day0030.bin'), 'utf8'), 'snapshot-v1');
  assert.equal(readFileSync(join(driveDir, 'forcing', 'forcing-001.bin'), 'utf8'), 'forcing-v1');
  assert.equal(readdirSync(driveDir).filter((n) => n.includes('.tmp.')).length, 0);

  writeFileSync(top, 'snapshot-v2');
  assert.equal(run('scripts/colabRun.sh', ['--sync-one', top], { LOCAL_OUT: localOut, DRIVE_DIR: driveDir }).status, 0);
  assert.equal(readFileSync(join(driveDir, 'test_day0030.bin'), 'utf8'), 'snapshot-v2');
});

test('colabRun.sh steps segments, syncs to Drive, resumes after local wipe, and handles seeds, STOP, NaN, and stuck runs', () => {
  const mock = join(dir, 'mockSpinup.mjs');
  writeFileSync(mock, `
    import { writeFileSync, appendFileSync, readdirSync } from 'node:fs';
    import { spawnSync } from 'node:child_process';
    import { join } from 'node:path';
    const out = process.env.OUT, tag = process.env.TAG, days = Number(process.env.DAYS);
    if (process.env.MOCK_MODE === 'nan') process.exit(2);
    if (process.env.MOCK_MODE === 'stuck') process.exit(0);
    const pad = (n) => String(n).padStart(4, '0');
    const snap = join(out, tag + '_day' + pad(days) + '.bin');
    const log = join(out, tag + '.log');
    writeFileSync(snap, JSON.stringify({ days, from: process.env.FROM || null, existing: readdirSync(out).sort() }));
    appendFileSync(log, 'day ' + days + ' done\\n');
    if (process.env.SYNC_CMD) {
      for (const file of [snap, log]) {
        const res = spawnSync('/bin/sh', ['-c', process.env.SYNC_CMD, 'sync', file], { encoding: 'utf8' });
        if (res.status !== 0) { console.error(res.stderr); process.exit(res.status || 1); }
      }
    }
  `);

  const local1 = join(dir, 'run1-local'), drive1 = join(dir, 'run1-drive');
  let r = run('scripts/colabRun.sh', [], {
    RUN_NAME: 'demo', TAG: 'demo', N: '64', PER_YEAR: '12', UNTIL: '61',
    LOCAL_OUT: local1, DRIVE_DIR: drive1, SPINUP_CMD: mock,
  });
  assert.equal(r.status, 0, r.stderr);
  assert.ok(readdirSync(drive1).includes('demo_day0030.bin'));
  assert.ok(readdirSync(drive1).includes('demo_day0061.bin'));
  assert.ok(readdirSync(drive1).includes('STARTED_demo'));
  assert.ok(readdirSync(drive1).includes('ENDED_demo'));
  assert.match(readFileSync(join(drive1, 'demo.log'), 'utf8'), /day 61 done/);

  writeFileSync(join(drive1, 'demo_day0030_step0010.bin'), 'stale-step');
  writeFileSync(join(drive1, 'demo_day0061_step0005.bin'), 'fresh-step');
  rmSync(local1, { recursive: true, force: true });
  r = run('scripts/colabRun.sh', [], {
    RUN_NAME: 'demo', TAG: 'demo', N: '64', PER_YEAR: '12', UNTIL: '91',
    LOCAL_OUT: local1, DRIVE_DIR: drive1, SPINUP_CMD: mock,
  });
  assert.equal(r.status, 0, r.stderr);
  const localFiles = readdirSync(local1);
  assert.ok(!localFiles.includes('demo_day0030.bin'), 'old whole snapshot not restored when RESTORE_ALL=0');
  assert.ok(!localFiles.includes('demo_day0030_step0010.bin'), 'stale step checkpoint ignored');
  assert.ok(localFiles.includes('demo_day0061.bin'), 'newest whole snapshot restored');
  assert.ok(localFiles.includes('demo_day0061_step0005.bin'), 'newer step checkpoint restored');
  assert.ok(readdirSync(drive1).includes('demo_day0091.bin'));

  const seedDrive = join(dir, 'seed-drive'), seedLocal = join(dir, 'seed-local');
  mkdirSync(seedDrive, { recursive: true });
  writeFileSync(join(seedDrive, 'confirm128_day7543.bin'), gcmsHeader(7543));
  r = run('scripts/colabRun.sh', [], {
    RUN_NAME: 'arm', TAG: 'li128', N: '128', PER_YEAR: '12', UNTIL: '7604',
    SEED_FILE: 'confirm128_day7543.bin',
    LOCAL_OUT: seedLocal, DRIVE_DIR: seedDrive, SPINUP_CMD: mock,
  });
  assert.equal(r.status, 0, r.stderr);
  assert.ok(readdirSync(seedDrive).includes('li128_day7574.bin'));
  assert.ok(readdirSync(seedDrive).includes('li128_day7604.bin'));

  const stopLocal = join(dir, 'stop-local'), stopDrive = join(dir, 'stop-drive');
  mkdirSync(stopDrive, { recursive: true });
  writeFileSync(join(stopDrive, 'STOP_demo'), '');
  r = run('scripts/colabRun.sh', [], {
    RUN_NAME: 'stop', TAG: 'demo', N: '64', PER_YEAR: '12', UNTIL: '61',
    LOCAL_OUT: stopLocal, DRIVE_DIR: stopDrive, SPINUP_CMD: mock,
  });
  assert.equal(r.status, 0, r.stderr);
  assert.ok(!readdirSync(stopDrive).includes('demo_day0030.bin'));

  const nanLocal = join(dir, 'nan-local'), nanDrive = join(dir, 'nan-drive');
  r = run('scripts/colabRun.sh', [], {
    RUN_NAME: 'nan', TAG: 'nan', N: '64', PER_YEAR: '12', UNTIL: '30',
    LOCAL_OUT: nanLocal, DRIVE_DIR: nanDrive, SPINUP_CMD: mock, MOCK_MODE: 'nan',
  });
  assert.equal(r.status, 2);

  const stuckLocal = join(dir, 'stuck-local'), stuckDrive = join(dir, 'stuck-drive');
  r = run('scripts/colabRun.sh', [], {
    RUN_NAME: 'stuck', TAG: 'stuck', N: '64', PER_YEAR: '12', UNTIL: '30',
    LOCAL_OUT: stuckLocal, DRIVE_DIR: stuckDrive, SPINUP_CMD: mock, MOCK_MODE: 'stuck',
  });
  assert.notEqual(r.status, 0);
});
