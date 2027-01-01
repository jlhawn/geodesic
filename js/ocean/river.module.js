export const RIVER_DEFAULTS = {
  minSlope: 1e-4,
  baseSpeed: 0.35,
  minSpeed: 0.35,
  maxSpeed: 2.5,
  waterDensity: 1000,
};

export const GROUNDWATER_DEFAULTS = {
  fastShare: 0.25,
  baseTimeDays: 90,
  refDepthMeters: 0.15,
};

function heapPush(keys, vals, size, key, val) {
  let i = size;
  keys[i] = key;
  vals[i] = val;
  while (i > 0) {
    const p = (i - 1) >> 1;
    if (keys[p] <= keys[i]) break;
    const tk = keys[p]; keys[p] = keys[i]; keys[i] = tk;
    const tv = vals[p]; vals[p] = vals[i]; vals[i] = tv;
    i = p;
  }
  return size + 1;
}

function heapPop(keys, vals, size) {
  const top = vals[0];
  const n = size - 1;
  if (n > 0) {
    keys[0] = keys[n];
    vals[0] = vals[n];
    let i = 0;
    while (true) {
      const l = 2 * i + 1, r = l + 1;
      let s = i;
      if (l < n && keys[l] < keys[s]) s = l;
      if (r < n && keys[r] < keys[s]) s = r;
      if (s === i) break;
      const tk = keys[i]; keys[i] = keys[s]; keys[s] = tk;
      const tv = vals[i]; vals[i] = vals[s]; vals[s] = tv;
      i = s;
    }
  }
  return top;
}

export function buildRiverNetwork(mesh, geography, options = {}) {
  const { nCells: C, maxEdges, nEdgesOnCell, cellsOnCell, xCell, radius = 6.371e6 } = mesh;
  const cfg = { ...RIVER_DEFAULTS, ...options };
  const next = new Int32Array(C).fill(-1);
  const distance = new Float64Array(C);
  const speed = new Float64Array(C);
  const rate = new Float64Array(C);
  const upStart = new Int32Array(C + 1);
  const upCells = new Int32Array(C);
  const order = new Int32Array(C);
  let nLand = 0;
  if (!geography) return { next, distance, speed, rate, upStart, upCells: upCells.subarray(0, 0), order: order.subarray(0, 0), nLand: 0 };

  const land = geography.runoffLand ?? geography.land;
  const elev = geography.runoffElevation ?? geography.elevation;
  const visited = new Uint8Array(C);
  const filled = new Float64Array(C);
  const heapKeys = new Float64Array(C);
  const heapVals = new Int32Array(C);
  let heapSize = 0;

  for (let i = 0; i < C; i++) {
    if (!land[i]) {
      visited[i] = 1;
      filled[i] = -1e9;
      next[i] = i;
      heapSize = heapPush(heapKeys, heapVals, heapSize, -1e9, i);
    }
  }

  const visitSeq = new Int32Array(C);
  let seqLen = 0;
  const eps = 1e-3;
  while (heapSize > 0) {
    const c = heapPop(heapKeys, heapVals, heapSize);
    heapSize--;
    if (land[c]) visitSeq[seqLen++] = c;
    const fc = filled[c];
    for (let m = 0; m < nEdgesOnCell[c]; m++) {
      const j = cellsOnCell[maxEdges * c + m];
      if (visited[j]) continue;
      visited[j] = 1;
      next[j] = c;
      const fj = Math.max(elev[j], fc + eps);
      filled[j] = fj;
      heapSize = heapPush(heapKeys, heapVals, heapSize, fj, j);
    }
  }

  nLand = seqLen;
  for (let k = 0; k < nLand; k++) order[k] = visitSeq[nLand - 1 - k];

  const counts = new Int32Array(C);
  for (let i = 0; i < C; i++) {
    if (!land[i]) continue;
    const dst = next[i];
    if (dst < 0 || dst === i) continue;
    counts[dst]++;
    const dot = Math.max(-1, Math.min(1, xCell[3 * i] * xCell[3 * dst] + xCell[3 * i + 1] * xCell[3 * dst + 1] + xCell[3 * i + 2] * xCell[3 * dst + 2]));
    const d = Math.max(1, radius * Math.acos(dot));
    distance[i] = d;
    const rawSlope = (elev[i] - elev[dst]) / d;
    const slope = Math.max(cfg.minSlope, rawSlope);
    const v = Math.min(cfg.maxSpeed, Math.max(cfg.minSpeed, cfg.baseSpeed * Math.sqrt(slope / cfg.minSlope)));
    speed[i] = v;
    rate[i] = v / d;
  }

  let totalUp = 0;
  for (let i = 0; i < C; i++) {
    upStart[i] = totalUp;
    totalUp += counts[i];
  }
  upStart[C] = totalUp;
  const cursor = Int32Array.from(upStart);
  for (let i = 0; i < C; i++) {
    if (!land[i]) continue;
    const dst = next[i];
    if (dst >= 0 && dst !== i) upCells[cursor[dst]++] = i;
  }

  return {
    next,
    distance,
    speed,
    rate,
    upStart,
    upCells: upCells.subarray(0, totalUp),
    order: order.subarray(0, nLand),
    nLand,
  };
}

export function buildRiverNetworkFromGrid(centres, neighbours, land, elevation, radius = 6.371e6, options = {}) {
  const C = land.length;
  const nEdgesOnCell = new Int32Array(C);
  const cellsOnCell = new Int32Array(6 * C);
  for (let i = 0; i < C; i++) {
    let n = 0;
    for (let k = 0; k < 6; k++) {
      const j = neighbours[6 * i + k];
      if (j >= 0) cellsOnCell[6 * i + n++] = j;
    }
    nEdgesOnCell[i] = n;
  }
  return buildRiverNetwork({ nCells: C, maxEdges: 6, nEdgesOnCell, cellsOnCell, xCell: centres, radius }, { land, elevation }, options);
}

export function accumulateDiagnosticDischarge(network, areaCell, runoffRateKgM2S, out = null) {
  const C = areaCell.length;
  const q = out ?? new Float32Array(C);
  q.fill(0);
  const { order, next, nLand } = network;
  for (let k = 0; k < nLand; k++) {
    const i = order[k];
    const local = Math.max(0, runoffRateKgM2S[i]) * areaCell[i] / RIVER_DEFAULTS.waterDensity;
    q[i] += local;
    const dst = next[i];
    if (dst >= 0 && dst !== i && next[dst] !== dst) q[dst] += q[i];
  }
  return q;
}
