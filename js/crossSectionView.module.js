const LN_P_MIN = Math.log(10);
const LN_P_MAX = Math.log(1000);
const Z_MAX = 500;

const PRESSURE_TICKS = [10, 20, 50, 100, 200, 300, 500, 700, 850, 1000];
const PRESSURE_ALT_KM = { 10: '31', 20: '26', 50: '21', 100: '16', 200: '12', 300: '9', 500: '5.5', 700: '3', 850: '1.5', 1000: '0' };
const OCEAN_TICKS = [0, 100, 200, 300, 400, 500];

const WALKER_LANDMARKS = [
  { lon: 80, label: 'Indian Ocn' },
  { lon: 125, label: 'Maritime' },
  { lon: 165, label: 'W. Pacific' },
  { lon: -135, label: 'E. Pacific' },
  { lon: -65, label: 'S. America' },
  { lon: -25, label: 'Atlantic' },
  { lon: 22, label: 'Africa' },
];

const MINI_MODES = [
  { key: 'hadley', label: 'Hadley' },
  { key: 'walker', label: 'Walker' },
  { key: 'meridian', label: '↕ N–S' },
  { key: 'latitude', label: '↔ W–E' },
];

const PALETTES = {
  psi: [
    [0.00, 16, 56, 136],
    [0.25, 42, 128, 198],
    [0.44, 70, 168, 210],
    [0.50, 26, 30, 38],
    [0.56, 208, 148, 72],
    [0.75, 216, 92, 48],
    [1.00, 150, 24, 34],
  ],
  wind: [
    [0.00, 20, 42, 124],
    [0.22, 34, 118, 192],
    [0.36, 92, 178, 212],
    [0.40, 28, 32, 40],
    [0.50, 198, 164, 72],
    [0.68, 224, 102, 40],
    [0.85, 196, 32, 68],
    [1.00, 252, 232, 246],
  ],
  temp: [
    [0.00, 20, 20, 82],
    [0.20, 40, 84, 168],
    [0.40, 42, 152, 166],
    [0.60, 102, 186, 106],
    [0.78, 226, 176, 62],
    [0.92, 216, 82, 42],
    [1.00, 148, 22, 32],
  ],
  moisture: [
    [0.00, 30, 25, 22],
    [0.22, 74, 56, 36],
    [0.45, 48, 86, 88],
    [0.72, 38, 148, 164],
    [0.92, 112, 206, 222],
    [1.00, 210, 246, 255],
  ],
  oceanT: [
    [0.00, 14, 24, 78],
    [0.20, 22, 70, 148],
    [0.42, 32, 138, 174],
    [0.64, 90, 192, 144],
    [0.80, 230, 190, 74],
    [0.92, 226, 98, 44],
    [1.00, 164, 24, 34],
  ],
  oceanU: [
    [0.00, 18, 62, 158],
    [0.28, 56, 144, 214],
    [0.50, 24, 32, 44],
    [0.72, 228, 140, 56],
    [1.00, 188, 34, 44],
  ],
};

function sampleStops(stops, t) {
  const x = Math.max(0, Math.min(1, t));
  for (let i = 1; i < stops.length; i++) {
    if (x <= stops[i][0]) {
      const [t0, r0, g0, b0] = stops[i - 1];
      const [t1, r1, g1, b1] = stops[i];
      const f = (x - t0) / Math.max(1e-6, t1 - t0);
      return [r0 + f * (r1 - r0), g0 + f * (g1 - g0), b0 + f * (b1 - b0)];
    }
  }
  const last = stops[stops.length - 1];
  return [last[1], last[2], last[3]];
}

function pToNorm(p) {
  return (Math.log(Math.max(10, Math.min(1000, p))) - LN_P_MIN) / (LN_P_MAX - LN_P_MIN);
}

function normToP(ny) {
  return Math.exp(LN_P_MIN + ny * (LN_P_MAX - LN_P_MIN));
}

function lonToWalkerNorm(lonDeg, origin = 60) {
  const l = ((lonDeg % 360) + 360) % 360;
  return (((l - origin) % 360) + 360) % 360 / 360;
}

function walkerNormToLon(nx, origin = 60) {
  const deg = (origin + nx * 360) % 360;
  return deg > 180 ? deg - 360 : deg;
}

function formatLat(deg) {
  if (Math.abs(deg) < 0.5) return 'EQ';
  return `${Math.abs(Math.round(deg))}°${deg >= 0 ? 'N' : 'S'}`;
}

function formatLon(deg) {
  const d = ((((deg + 180) % 360) + 360) % 360) - 180;
  if (Math.abs(d) < 0.5) return '0°';
  if (Math.abs(Math.abs(d) - 180) < 0.5) return '180°';
  return `${Math.abs(Math.round(d))}°${d > 0 ? 'E' : 'W'}`;
}

function sampleGrid(arr, nBins, nRows, bx, ry, periodicX = false) {
  if (ry < 0 || ry > nRows - 1) return NaN;
  const r0 = Math.floor(ry), r1 = Math.min(nRows - 1, r0 + 1);
  const fr = ry - r0;
  let b0 = Math.floor(bx);
  let b1 = b0 + 1;
  const fb = bx - b0;
  if (periodicX) {
    b0 = ((b0 % nBins) + nBins) % nBins;
    b1 = ((b1 % nBins) + nBins) % nBins;
  } else {
    b0 = Math.max(0, Math.min(nBins - 1, b0));
    b1 = Math.max(0, Math.min(nBins - 1, b1));
  }
  const v00 = arr[r0 * nBins + b0];
  const v10 = arr[r0 * nBins + b1];
  const v01 = arr[r1 * nBins + b0];
  const v11 = arr[r1 * nBins + b1];
  let sum = 0, w = 0;
  const w00 = (1 - fb) * (1 - fr), w10 = fb * (1 - fr), w01 = (1 - fb) * fr, w11 = fb * fr;
  if (Number.isFinite(v00)) { sum += v00 * w00; w += w00; }
  if (Number.isFinite(v10)) { sum += v10 * w10; w += w10; }
  if (Number.isFinite(v01)) { sum += v01 * w01; w += w01; }
  if (Number.isFinite(v11)) { sum += v11 * w11; w += w11; }
  return w > 0.35 ? sum / w : NaN;
}

function rowIndexForPressure(pressures, p) {
  const lp = Math.log(p);
  for (let k = 0; k < pressures.length - 1; k++) {
    const l0 = Math.log(pressures[k]), l1 = Math.log(pressures[k + 1]);
    if (lp <= l1) return k + Math.max(0, Math.min(1, (lp - l0) / Math.max(1e-6, l1 - l0)));
  }
  return pressures.length - 1;
}

function rowIndexForDepth(depths, z) {
  for (let k = 0; k < depths.length - 1; k++) {
    if (z <= depths[k + 1]) return k + Math.max(0, Math.min(1, (z - depths[k]) / Math.max(1e-6, depths[k + 1] - depths[k])));
  }
  return depths.length - 1;
}

function drawContours(ctx, data, nBins, nRows, xAt, yAt, levels, styleFn, periodicX = false) {
  const maxB = periodicX ? nBins : nBins - 1;
  for (const level of levels) {
    const style = styleFn(level);
    ctx.save();
    ctx.strokeStyle = style.color;
    ctx.lineWidth = style.width ?? 1;
    if (style.dash) ctx.setLineDash(style.dash);
    ctx.beginPath();
    for (let r = 0; r < nRows - 1; r++) {
      const y0 = yAt(r), y1 = yAt(r + 1);
      for (let b = 0; b < maxB; b++) {
        const bNext = b + 1 < nBins ? b + 1 : 0;
        const x0 = xAt(b), x1 = b + 1 < nBins ? xAt(b + 1) : xAt(b) + (xAt(1) - xAt(0));
        const a = data[r * nBins + b];
        const c = data[r * nBins + bNext];
        const d = data[(r + 1) * nBins + bNext];
        const e = data[(r + 1) * nBins + b];
        if (!Number.isFinite(a) || !Number.isFinite(c) || !Number.isFinite(d) || !Number.isFinite(e)) continue;
        const pts = [];
        const cross = (v1, v2, px1, py1, px2, py2) => {
          if ((v1 < level && v2 >= level) || (v2 < level && v1 >= level)) {
            const t = (level - v1) / (v2 - v1);
            pts.push([px1 + t * (px2 - px1), py1 + t * (py2 - py1)]);
          }
        };
        cross(a, c, x0, y0, x1, y0);
        cross(c, d, x1, y0, x1, y1);
        cross(d, e, x1, y1, x0, y1);
        cross(e, a, x0, y1, x0, y0);
        if (pts.length === 2) {
          ctx.moveTo(pts[0][0], pts[0][1]);
          ctx.lineTo(pts[1][0], pts[1][1]);
        } else if (pts.length === 4) {
          ctx.moveTo(pts[0][0], pts[0][1]);
          ctx.lineTo(pts[1][0], pts[1][1]);
          ctx.moveTo(pts[2][0], pts[2][1]);
          ctx.lineTo(pts[3][0], pts[3][1]);
        }
      }
    }
    ctx.stroke();
    ctx.restore();
  }
}

function createDensityParticles({ density = 0.014, size = 1.65, opacity = 0.72, fadeIn = 0.5, fadeOut = 0.5, bin = 28, fine = 7, sparse = 0.45, crowded = 1.35, crowding = 4, maximum = 12000, rgb = [255, 255, 255] } = {}) {
  const px = new Float32Array(maximum);
  const py = new Float32Array(maximum);
  const born = new Float64Array(maximum);
  const dying = new Float64Array(maximum);
  const active = new Int32Array(maximum);
  const slotOf = new Int32Array(maximum);
  const free = new Int32Array(maximum);
  const per = Math.round(bin / fine);
  const crowd = Math.max(3, Math.ceil(crowding * density * fine * fine));
  const buckets = 8;
  const alphas = Array.from({ length: buckets }, (_, b) => `rgba(${rgb[0]}, ${rgb[1]}, ${rgb[2]}, ${(opacity * (b + 1) / buckets).toFixed(3)})`);
  const retiring = [];
  const cells = [];

  let count = 0, freeCount = 0;
  let rectW = 0, rectH = 0;
  let cols = 0, rows = 0, fcols = 0, frows = 0;
  let counts = null, coverage = null, fineCounts = null, fineSeen = null;
  let coverageDirty = true;

  function reset() {
    count = 0;
    freeCount = maximum;
    for (let i = 0; i < maximum; i++) free[i] = maximum - 1 - i;
    coverageDirty = true;
  }
  reset();

  function add(nx, ny, now) {
    if (freeCount === 0) return;
    const n = free[--freeCount];
    px[n] = nx;
    py[n] = ny;
    born[n] = now;
    dying[n] = 0;
    slotOf[n] = count;
    active[count++] = n;
  }

  function remove(n) {
    const a = slotOf[n], last = active[--count];
    active[a] = last;
    slotOf[last] = a;
    free[freeCount++] = n;
  }

  function retire(n, now) {
    if (!dying[n]) dying[n] = now;
  }

  function ensureGrid(w, h) {
    const rw = Math.max(1, Math.round(w)), rh = Math.max(1, Math.round(h));
    if (rw === rectW && rh === rectH && counts) return;
    rectW = rw;
    rectH = rh;
    cols = Math.max(1, Math.ceil(rw / bin));
    rows = Math.max(1, Math.ceil(rh / bin));
    fcols = cols * per;
    frows = rows * per;
    counts = new Int32Array(cols * rows);
    coverage = new Float32Array(cols * rows);
    fineCounts = new Int32Array(fcols * frows);
    fineSeen = new Int32Array(fcols * frows);
    coverageDirty = true;
  }

  function measureCoverage(admit) {
    for (let r = 0; r < rows; r++) {
      for (let c = 0; c < cols; c++) {
        let hits = 0;
        for (let k = 0; k < 4; k++) {
          const sx = Math.min(rectW - 0.5, (c + (k & 1 ? 0.85 : 0.15)) * bin);
          const sy = Math.min(rectH - 0.5, (r + (k & 2 ? 0.85 : 0.15)) * bin);
          if (admit(sx / rectW, sy / rectH)) hits++;
        }
        coverage[r * cols + c] = hits / 4;
      }
    }
    coverageDirty = false;
  }

  function markCoverageDirty() { coverageDirty = true; }

  function stepAndDraw(ctx, rect, now, dtSec, { velocity, admit, periodicX }) {
    if (!(rect.w > 1 && rect.h > 1)) return;
    ensureGrid(rect.w, rect.h);
    if (coverageDirty) measureCoverage(admit);

    const paths = Array.from({ length: buckets }, () => new Path2D());
    counts.fill(0);
    fineCounts.fill(0);
    retiring.length = 0;

    for (let a = 0; a < count; a++) {
      const n = active[a];
      const fading = dying[n] ? 1 - (now - dying[n]) / (1000 * fadeOut) : 1;
      if (fading <= 0) { retiring.push(n); continue; }

      let nx = px[n], ny = py[n];
      const v1 = velocity(nx, ny);
      if (!v1) {
        retire(n, now);
      } else {
        const midX = periodicX ? (nx + 0.5 * v1[0] * dtSec + 1) % 1 : nx + 0.5 * v1[0] * dtSec;
        const midY = ny + 0.5 * v1[1] * dtSec;
        const v2 = velocity(midX, midY) ?? v1;
        nx += v2[0] * dtSec;
        ny += v2[1] * dtSec;
        if (periodicX) {
          if (nx < 0) nx += 1;
          if (nx >= 1) nx -= 1;
        }
        if (nx < 0 || nx >= 1 || ny < 0 || ny >= 1 || !admit(nx, ny)) {
          retire(n, now);
          nx = Math.max(0.001, Math.min(0.999, nx));
          ny = Math.max(0.001, Math.min(0.999, ny));
        }
      }
      px[n] = nx;
      py[n] = ny;

      const sx = nx * rect.w, sy = ny * rect.h;
      const c = Math.min(cols - 1, Math.max(0, (sx / bin) | 0));
      const r = Math.min(rows - 1, Math.max(0, (sy / bin) | 0));
      if (!dying[n]) {
        counts[r * cols + c]++;
        const fc = Math.min(fcols - 1, Math.max(0, (sx / fine) | 0));
        const fr = Math.min(frows - 1, Math.max(0, (sy / fine) | 0));
        const f = fr * fcols + fc;
        fineCounts[f]++;
        fineSeen[f] = n;
      }

      const ageAlpha = Math.min(1, (now - born[n]) / (1000 * fadeIn));
      const bucket = Math.min(buckets - 1, Math.max(0, Math.floor(buckets * fading * ageAlpha)));
      paths[bucket].rect(rect.x + sx - size * 0.5, rect.y + sy - size * 0.5, size, size);
    }

    for (const n of retiring) remove(n);
    for (let f = 0; f < fineCounts.length; f++) if (fineCounts[f] >= crowd) retire(fineSeen[f], now);

    let budget = 600;
    const area = bin * bin;
    for (let b = 0; b < counts.length && budget > 0; b++) {
      const target = density * area * coverage[b];
      if (target < 0.4) continue;
      const c = b % cols, r = (b - c) / cols;
      if (counts[b] > target * crowded) {
        let densest = -1, most = 0;
        for (let j = 0; j < per; j++) {
          for (let i = 0; i < per; i++) {
            const f = (r * per + j) * fcols + c * per + i;
            if (fineCounts[f] > most) { most = fineCounts[f]; densest = f; }
          }
        }
        if (densest >= 0) retire(fineSeen[densest], now);
        continue;
      }
      if (counts[b] >= target * sparse) continue;
      cells.length = 0;
      let fewest = Infinity;
      for (let j = 0; j < per; j++) {
        for (let i = 0; i < per; i++) {
          const f = (r * per + j) * fcols + c * per + i;
          if (fineCounts[f] < fewest) { fewest = fineCounts[f]; cells.length = 0; }
          if (fineCounts[f] === fewest) cells.push(f);
        }
      }
      for (let wanted = Math.min(4, Math.ceil(target * sparse - counts[b])); wanted > 0 && budget > 0 && cells.length; wanted--) {
        const pick = Math.floor(Math.random() * cells.length), f = cells[pick];
        cells[pick] = cells[cells.length - 1];
        cells.length--;
        const sx = ((f % fcols) + Math.random()) * fine;
        const sy = (Math.floor(f / fcols) + Math.random()) * fine;
        if (sx >= rect.w || sy >= rect.h) continue;
        const nx = sx / rect.w, ny = sy / rect.h;
        if (!admit(nx, ny)) continue;
        add(nx, ny, now);
        budget--;
      }
    }

    ctx.save();
    ctx.beginPath();
    ctx.rect(rect.x, rect.y, rect.w, rect.h);
    ctx.clip();
    for (let b = 0; b < buckets; b++) {
      ctx.fillStyle = alphas[b];
      ctx.fill(paths[b]);
    }
    ctx.restore();
  }

  return { stepAndDraw, reset, markCoverageDirty };
}

export function createCrossSectionView(container, { onHover = null, onSelectSlice = null } = {}) {
  const canvas = document.createElement('canvas');
  canvas.style.cssText = 'position:absolute;inset:0;width:100%;height:100%;display:block;touch-action:none;';
  container.append(canvas);
  const ctx = canvas.getContext('2d');
  const bgCanvas = document.createElement('canvas');
  const bgCtx = bgCanvas.getContext('2d');
  const miniCanvas = document.createElement('canvas');
  miniCanvas.width = 192;
  miniCanvas.height = 96;
  const miniCtx = miniCanvas.getContext('2d');
  let hasMiniMap = false;

  let width = 1, height = 1, dpr = 1;
  let visible = false;
  let section = null;
  let oceanW = null;
  let options = { field: 'psi', oceanField: 'temp', flow: 'particles', contours: true, ocean: true };
  let layout = null;
  let bgDirty = true;
  let hoverPt = null;
  let miniHover = null;
  let miniDrag = null;
  let animId = null;
  let lastAnim = 0;
  let lastSliceKey = '';

  const atmosParticles = createDensityParticles({ density: 0.014, size: 1.7, opacity: 0.72, rgb: [255, 252, 240] });
  const oceanParticles = createDensityParticles({ density: 0.016, size: 1.85, opacity: 0.78, rgb: [230, 248, 255] });

  function psiScale(sec) {
    if (!sec) return 120;
    let peak = 0;
    for (let i = 0; i < sec.psi.length; i++) {
      const a = Math.abs(sec.psi[i]);
      if (Number.isFinite(a) && a > peak) peak = a;
    }
    if (sec.spec.kind === 'hadley') return Math.max(80, Math.min(240, peak * 1.05 || 150));
    return Math.max(15, Math.min(120, peak * 1.05 || 35));
  }

  function psiAtNorm(sec, nx, ny, periodicX) {
    if (ny < 0.005 || ny > 0.995) return NaN;
    const bx = nx * (periodicX ? sec.nBins : sec.nBins - 1);
    const p = normToP(ny);
    const psBin = sampleGrid(sec.ps, sec.nBins, 1, bx, 0, periodicX) / 100;
    if (Number.isFinite(psBin) && p > psBin) return NaN;
    const ry = rowIndexForPressure(sec.pressures, p);
    return sampleGrid(sec.psi, sec.nBins, sec.nP, bx, ry, periodicX);
  }

  function contourTangent(sec, nx, ny, periodicX, scalePsi) {
    const epsX = 0.75 / sec.nBins;
    const epsY = 0.016;
    const xL = periodicX ? (nx - epsX + 1) % 1 : Math.max(0, nx - epsX);
    const xR = periodicX ? (nx + epsX) % 1 : Math.min(1, nx + epsX);
    const yU = Math.max(0.01, ny - epsY);
    const yD = Math.min(0.99, ny + epsY);
    const pL = psiAtNorm(sec, xL, ny, periodicX);
    const pR = psiAtNorm(sec, xR, ny, periodicX);
    const pU = psiAtNorm(sec, nx, yU, periodicX);
    const pD = psiAtNorm(sec, nx, yD, periodicX);
    if (!Number.isFinite(pL) || !Number.isFinite(pR) || !Number.isFinite(pU) || !Number.isFinite(pD)) return null;
    const spanX = periodicX ? 2 * epsX : Math.max(1e-4, xR - xL);
    const spanY = Math.max(1e-4, yD - yU);
    const dPsiDx = (pR - pL) / spanX;
    const dPsiDy = (pD - pU) / spanY;
    return [dPsiDy / scalePsi, -dPsiDx / scalePsi];
  }

  function buildOceanVertical(sec) {
    const oc = sec?.ocean;
    if (!oc) return null;
    const { nBins, nZ } = sec;
    const periodicX = sec.spec.kind === 'walker' || sec.spec.kind === 'latitude';
    const velArr = periodicX ? oc.u : oc.v;
    const wGrid = new Float32Array(nBins * nZ);
    const depths = oc.depths;
    for (let b = 0; b < nBins; b++) {
      const bL = b > 0 ? b - 1 : (periodicX ? nBins - 1 : 0);
      const bR = b < nBins - 1 ? b + 1 : (periodicX ? 0 : nBins - 1);
      const spanB = (bR === bL ? 1 : (b === 0 || b === nBins - 1) && !periodicX ? 1 : 2);
      let wAcc = 0;
      for (let z = 0; z < nZ; z++) {
        const uL = velArr[z * nBins + bL];
        const uR = velArr[z * nBins + bR];
        const dz = z === 0 ? depths[0] : depths[z] - depths[z - 1];
        if (Number.isFinite(uL) && Number.isFinite(uR)) {
          const duDx = (uR - uL) / spanB;
          wAcc -= duDx * (dz / Z_MAX);
        }
        wGrid[z * nBins + b] = wAcc;
      }
      const taper = wGrid[(nZ - 1) * nBins + b];
      for (let z = 0; z < nZ; z++) {
        wGrid[z * nBins + b] -= taper * (depths[z] / Z_MAX);
      }
    }
    return wGrid;
  }

  function computeLayout() {
    const phone = document.documentElement.classList.contains('phone');
    const drawerOpen = !phone && document.documentElement.classList.contains('panel-open');
    const panelEl = document.getElementById('panel');
    const drawerW = drawerOpen && panelEl ? panelEl.offsetWidth : 0;
    const bottomEl = document.getElementById('bottom');
    const bottomH = bottomEl ? bottomEl.offsetHeight : 64;
    const topPad = phone ? 84 : 78;
    const botPad = bottomH + (phone ? 28 : 34);
    const leftPad = drawerW + (phone ? 44 : 58);
    const rightPad = phone ? 28 : 50;
    const plotX = Math.max(40, leftPad);
    const plotW = Math.max(120, width - plotX - rightPad);
    const availH = Math.max(160, height - topPad - botPad);
    const showOcean = Boolean(options.ocean && section?.ocean);
    const gap = showOcean ? 22 : 0;
    const atmosH = showOcean ? Math.round((availH - gap) * 0.69) : availH;
    const oceanH = showOcean ? Math.max(60, availH - gap - atmosH) : 0;
    const atmos = { x: plotX, y: topPad, w: plotW, h: atmosH };
    const ocean = showOcean ? { x: plotX, y: topPad + atmosH + gap, w: plotW, h: oceanH } : null;
    const miniW = phone ? 140 : 192;
    const miniH = Math.round(miniW / 2);
    const barH = 20;
    const mini = { x: plotX + plotW - miniW - 8, y: topPad + 8, w: miniW, h: miniH, barY: topPad + 8 + miniH + 2, barH };
    return { atmos, ocean, mini, phone };
  }

  function resize() {
    const rect = container.getBoundingClientRect();
    if (!(rect.width > 0 && rect.height > 0)) return;
    dpr = Math.min(window.devicePixelRatio || 1, 2);
    width = rect.width;
    height = rect.height;
    canvas.width = Math.round(width * dpr);
    canvas.height = Math.round(height * dpr);
    bgCanvas.width = canvas.width;
    bgCanvas.height = canvas.height;
    layout = computeLayout();
    atmosParticles.markCoverageDirty();
    oceanParticles.markCoverageDirty();
    bgDirty = true;
  }

  function buildMiniMap(centres, land) {
    const w = miniCanvas.width, h = miniCanvas.height;
    const img = miniCtx.createImageData(w, h);
    const d = img.data;
    const landSum = new Float32Array(w * h);
    const cnt = new Uint16Array(w * h);
    const n = land.length;
    for (let i = 0; i < n; i++) {
      const cx = centres[3 * i], cy = centres[3 * i + 1], cz = centres[3 * i + 2];
      const lat = Math.asin(Math.max(-1, Math.min(1, cz))) * (180 / Math.PI);
      const lon = Math.atan2(cy, cx) * (180 / Math.PI);
      const px = Math.max(0, Math.min(w - 1, Math.floor(lonToWalkerNorm(lon, 60) * w)));
      const py = Math.max(0, Math.min(h - 1, Math.floor(((90 - lat) / 180) * h)));
      const idx = py * w + px;
      landSum[idx] += land[i];
      cnt[idx]++;
    }
    for (let idx = 0; idx < w * h; idx++) {
      const isLand = cnt[idx] > 0 && landSum[idx] / cnt[idx] >= 0.5;
      d[4 * idx] = isLand ? 92 : 20;
      d[4 * idx + 1] = isLand ? 98 : 34;
      d[4 * idx + 2] = isLand ? 86 : 54;
      d[4 * idx + 3] = 235;
    }
    miniCtx.putImageData(img, 0, 0);
    hasMiniMap = true;
    bgDirty = true;
  }

  function renderAtmosField(targetCtx, rect, sec) {
    const { nBins, nP, pressures } = sec;
    const periodicX = sec.spec.kind === 'walker' || sec.spec.kind === 'latitude';
    const scalePsi = psiScale(sec);
    const field = options.field;
    const iw = Math.max(1, Math.round(rect.w));
    const ih = Math.max(1, Math.round(rect.h));
    const off = document.createElement('canvas');
    off.width = iw;
    off.height = ih;
    const octx = off.getContext('2d');
    const img = octx.createImageData(iw, ih);
    const px = img.data;
    const rowOfY = new Float32Array(ih);
    const pOfY = new Float32Array(ih);
    for (let y = 0; y < ih; y++) {
      const p = normToP(y / Math.max(1, ih - 1));
      pOfY[y] = p;
      rowOfY[y] = rowIndexForPressure(pressures, p);
    }

    for (let x = 0; x < iw; x++) {
      const bx = (x / Math.max(1, iw - 1)) * (periodicX ? nBins : nBins - 1);
      const psBin = sampleGrid(sec.ps, nBins, 1, bx, 0, periodicX) / 100;
      for (let y = 0; y < ih; y++) {
        const offIdx = 4 * (y * iw + x);
        if (Number.isFinite(psBin) && pOfY[y] > psBin + 2) {
          px[offIdx] = 28; px[offIdx + 1] = 26; px[offIdx + 2] = 24; px[offIdx + 3] = 255;
          continue;
        }
        const ry = rowOfY[y];
        let rgb;
        if (field === 'psi') {
          const val = sampleGrid(sec.psi, nBins, nP, bx, ry, periodicX);
          rgb = Number.isFinite(val) ? sampleStops(PALETTES.psi, 0.5 + 0.5 * (val / scalePsi)) : [24, 26, 32];
        } else if (field === 'wind') {
          const val = sampleGrid(sec.u, nBins, nP, bx, ry, periodicX);
          rgb = Number.isFinite(val) ? sampleStops(PALETTES.wind, (val + 40) / 100) : [24, 26, 32];
        } else if (field === 'temp') {
          const val = sampleGrid(sec.T, nBins, nP, bx, ry, periodicX);
          rgb = Number.isFinite(val) ? sampleStops(PALETTES.temp, (val - 273.15 + 80) / 115) : [24, 26, 32];
        } else {
          const rhVal = sampleGrid(sec.rh, nBins, nP, bx, ry, periodicX);
          const qcVal = sampleGrid(sec.qc, nBins, nP, bx, ry, periodicX);
          rgb = Number.isFinite(rhVal) ? sampleStops(PALETTES.moisture, rhVal / 1.05) : [24, 26, 32];
          if (Number.isFinite(qcVal) && qcVal > 2e-6) {
            const cGlow = Math.min(0.92, Math.sqrt(qcVal / 1.2e-4));
            rgb = [
              rgb[0] + (255 - rgb[0]) * cGlow,
              rgb[1] + (255 - rgb[1]) * cGlow,
              rgb[2] + (255 - rgb[2]) * cGlow,
            ];
          }
        }
        px[offIdx] = rgb[0];
        px[offIdx + 1] = rgb[1];
        px[offIdx + 2] = rgb[2];
        px[offIdx + 3] = 255;
      }
    }
    octx.putImageData(img, 0, 0);
    targetCtx.drawImage(off, rect.x, rect.y, rect.w, rect.h);

    const xAt = (b) => rect.x + ((b + 0.5) / nBins) * rect.w;
    const yAtP = (r) => rect.y + pToNorm(pressures[r]) * rect.h;

    if (field === 'temp') {
      drawContours(targetCtx, sec.theta, nBins, nP, xAt, yAtP, [280, 300, 320, 340, 360, 380, 420, 500], () => ({ color: 'rgba(255,255,255,0.42)', width: 1, dash: [4, 4] }), periodicX);
    }

    if (options.contours) {
      const step = sec.spec.kind === 'hadley' ? 25 : Math.max(5, Math.round(scalePsi / 5 / 5) * 5);
      const levels = [];
      for (let m = 1; m <= 8; m++) { levels.push(m * step); levels.push(-m * step); }
      drawContours(targetCtx, sec.psi, nBins, nP, xAt, yAtP, levels, (lvl) => ({
        color: lvl > 0 ? 'rgba(255, 236, 178, 0.72)' : 'rgba(165, 218, 255, 0.72)',
        width: Math.abs(lvl) === step ? 1.1 : 1.3,
        dash: lvl > 0 ? null : [5, 4],
      }), periodicX);
    }

    if (options.flow === 'arrows') {
      drawArrows(targetCtx, rect, sec, periodicX, scalePsi);
    }

    drawTerrainProfile(targetCtx, rect, sec);
    drawCellAnnotations(targetCtx, rect, sec);
  }

  function drawTerrainProfile(targetCtx, rect, sec) {
    const { nBins, ps } = sec;
    targetCtx.save();
    targetCtx.beginPath();
    let started = false;
    for (let b = 0; b < nBins; b++) {
      const pHpa = Number.isFinite(ps[b]) ? ps[b] / 100 : 1000;
      const x = rect.x + ((b + 0.5) / nBins) * rect.w;
      const y = rect.y + pToNorm(Math.min(1000, pHpa)) * rect.h;
      if (!started) { targetCtx.moveTo(rect.x, rect.y + rect.h); targetCtx.lineTo(rect.x, y); started = true; }
      targetCtx.lineTo(x, y);
    }
    if (started) {
      const lastP = Number.isFinite(ps[nBins - 1]) ? ps[nBins - 1] / 100 : 1000;
      targetCtx.lineTo(rect.x + rect.w, rect.y + pToNorm(Math.min(1000, lastP)) * rect.h);
      targetCtx.lineTo(rect.x + rect.w, rect.y + rect.h);
      targetCtx.closePath();
      targetCtx.fillStyle = '#1b1a18';
      targetCtx.fill();
      targetCtx.strokeStyle = 'rgba(210, 196, 168, 0.55)';
      targetCtx.lineWidth = 1.2;
      targetCtx.stroke();
    }
    targetCtx.restore();
  }

  function drawArrows(targetCtx, rect, sec, periodicX, scalePsi) {
    const cols = 18, rows = 9;
    targetCtx.save();
    targetCtx.strokeStyle = 'rgba(255, 255, 255, 0.8)';
    targetCtx.fillStyle = 'rgba(255, 255, 255, 0.8)';
    targetCtx.lineWidth = 1.2;
    let maxMag = 1e-4;
    const samples = [];
    for (let r = 0; r < rows; r++) {
      const ny = 0.09 + (r / (rows - 1)) * 0.85;
      for (let c = 0; c < cols; c++) {
        const nx = (c + 0.5) / cols;
        const t = contourTangent(sec, nx, ny, periodicX, scalePsi);
        if (!t) continue;
        const sx = t[0] * rect.w;
        const sy = t[1] * rect.h;
        const mag = Math.hypot(sx, sy);
        if (mag > maxMag) maxMag = mag;
        samples.push([rect.x + nx * rect.w, rect.y + ny * rect.h, sx, sy, mag]);
      }
    }
    const maxLen = Math.min(rect.w / cols, rect.h / rows) * 0.65;
    for (const [x, y, sx, sy, mag] of samples) {
      if (mag < maxMag * 0.04) continue;
      const len = maxLen * Math.pow(mag / maxMag, 0.5);
      const ang = Math.atan2(sy, sx);
      const ex = x + Math.cos(ang) * len;
      const ey = y + Math.sin(ang) * len;
      targetCtx.beginPath();
      targetCtx.moveTo(x - Math.cos(ang) * len * 0.35, y - Math.sin(ang) * len * 0.35);
      targetCtx.lineTo(ex, ey);
      targetCtx.stroke();
      targetCtx.beginPath();
      targetCtx.moveTo(ex, ey);
      targetCtx.lineTo(ex - Math.cos(ang - 0.5) * 4.5, ey - Math.sin(ang - 0.5) * 4.5);
      targetCtx.lineTo(ex - Math.cos(ang + 0.5) * 4.5, ey - Math.sin(ang + 0.5) * 4.5);
      targetCtx.closePath();
      targetCtx.fill();
    }
    targetCtx.restore();
  }

  function drawCellAnnotations(targetCtx, rect, sec) {
    const { nBins, nP, pressures, psi } = sec;
    targetCtx.save();
    targetCtx.font = '600 11px system-ui, sans-serif';
    targetCtx.textAlign = 'center';
    targetCtx.textBaseline = 'middle';

    const findSignedCell = (b0, b1, sign, minStrength) => {
      if (b0 > b1) return null;
      const lo = Math.max(0, Math.min(nBins - 1, b0));
      const hi = Math.max(0, Math.min(nBins - 1, b1));
      const kMin = pressures.findIndex((p) => p >= 120);
      let kMax = nP - 2;
      while (kMax > kMin && pressures[kMax] > 940) kMax--;
      if (kMin < 0 || kMax <= kMin) return null;
      const w = hi - lo + 1, h = kMax - kMin + 1;
      const seen = new Uint8Array(w * h);
      const cut = Math.max(4, minStrength * 0.35);
      let bestCell = null;
      const queue = [];

      for (let dk = 0; dk < h; dk++) {
        for (let db = 0; db < w; db++) {
          const idx = dk * w + db;
          if (seen[idx]) continue;
          const v0 = psi[(kMin + dk) * nBins + (lo + db)];
          if (!Number.isFinite(v0) || v0 * sign < cut) continue;
          seen[idx] = 1;
          queue.length = 0;
          queue.push(idx);
          let head = 0, mass = 0, peakV = 0, peakB = -1, peakK = -1;
          while (head < queue.length) {
            const cur = queue[head++];
            const cdk = (cur / w) | 0, cdb = cur - cdk * w;
            const k = kMin + cdk, b = lo + cdb;
            const v = psi[k * nBins + b];
            const av = Math.abs(v);
            mass += av;
            if (av > Math.abs(peakV)) { peakV = v; peakB = b; peakK = k; }
            for (const [ndb, ndk] of [[cdb - 1, cdk], [cdb + 1, cdk], [cdb, cdk - 1], [cdb, cdk + 1]]) {
              if (ndb < 0 || ndb >= w || ndk < 0 || ndk >= h) continue;
              const nIdx = ndk * w + ndb;
              if (seen[nIdx]) continue;
              const nv = psi[(kMin + ndk) * nBins + (lo + ndb)];
              if (!Number.isFinite(nv) || nv * sign < cut) continue;
              seen[nIdx] = 1;
              queue.push(nIdx);
            }
          }
          if (Math.abs(peakV) >= minStrength && (!bestCell || mass > bestCell.mass)) {
            bestCell = { v: peakV, b: peakB, k: peakK, mass };
          }
        }
      }
      return bestCell;
    };

    const drawTag = (peak, title) => {
      if (!peak) return;
      const x = rect.x + ((peak.b + 0.5) / nBins) * rect.w;
      const y = rect.y + pToNorm(pressures[peak.k]) * rect.h;
      const tag = `${title} ${peak.v > 0 ? '↻' : '↺'} ${Math.abs(peak.v).toFixed(0)}`;
      const tw = targetCtx.measureText(tag).width + 10;
      targetCtx.fillStyle = 'rgba(12, 14, 18, 0.72)';
      targetCtx.fillRect(x - tw / 2, y - 9, tw, 18);
      targetCtx.fillStyle = peak.v > 0 ? '#ffe8a0' : '#a8dcff';
      targetCtx.fillText(tag, x, y + 0.5);
    };

    if (sec.spec.kind === 'hadley') {
      const binForLat = (lat) => Math.max(0, Math.min(nBins - 1, Math.floor(((lat + 90) / 180) * nBins)));
      const nHadley = findSignedCell(binForLat(-15), binForLat(38), +1, 20);
      const sHadley = findSignedCell(binForLat(-38), nHadley ? Math.min(binForLat(15), nHadley.b - 1) : binForLat(15), -1, 20);
      const sFerrel = findSignedCell(binForLat(-70), sHadley ? Math.min(binForLat(-30), sHadley.b - 1) : binForLat(-30), +1, 10);
      const nFerrel = findSignedCell(nHadley ? Math.max(binForLat(30), nHadley.b + 1) : binForLat(30), binForLat(70), -1, 10);
      const sPolar = findSignedCell(binForLat(-88), sFerrel ? Math.min(binForLat(-65), sFerrel.b - 1) : binForLat(-65), -1, 5);
      const nPolar = findSignedCell(nFerrel ? Math.max(binForLat(65), nFerrel.b + 1) : binForLat(65), binForLat(88), +1, 5);
      drawTag(sPolar, 'S. Polar');
      drawTag(sFerrel, 'S. Ferrel');
      drawTag(sHadley, 'S. Hadley');
      drawTag(nHadley, 'N. Hadley');
      drawTag(nFerrel, 'N. Ferrel');
      drawTag(nPolar, 'N. Polar');
    } else if (sec.spec.kind === 'walker') {
      const binForLon = (lon) => Math.max(0, Math.min(nBins - 1, Math.floor(lonToWalkerNorm(lon, 60) * nBins)));
      const walker = findSignedCell(binForLon(115), binForLon(-80), +1, 8);
      drawTag(walker, 'Pacific Walker');
    }
    targetCtx.restore();
  }

  function renderOceanField(targetCtx, rect, sec) {
    const oc = sec.ocean;
    if (!oc) return;
    const { nBins, nZ } = sec;
    const { depths, T, u, bed, oceanFraction, thermocline20 } = oc;
    const periodicX = sec.spec.kind === 'walker' || sec.spec.kind === 'latitude';
    const field = options.oceanField;
    const iw = Math.max(1, Math.round(rect.w));
    const ih = Math.max(1, Math.round(rect.h));
    const off = document.createElement('canvas');
    off.width = iw;
    off.height = ih;
    const octx = off.getContext('2d');
    const img = octx.createImageData(iw, ih);
    const px = img.data;
    const rowOfY = new Float32Array(ih);
    const zOfY = new Float32Array(ih);
    for (let y = 0; y < ih; y++) {
      const z = (y / Math.max(1, ih - 1)) * Z_MAX;
      zOfY[y] = z;
      rowOfY[y] = rowIndexForDepth(depths, z);
    }

    for (let x = 0; x < iw; x++) {
      const bx = (x / Math.max(1, iw - 1)) * (periodicX ? nBins : nBins - 1);
      const frac = sampleGrid(oceanFraction, nBins, 1, bx, 0, periodicX);
      const bedD = sampleGrid(bed, nBins, 1, bx, 0, periodicX);
      const landCol = !Number.isFinite(frac) || frac < 0.08;
      for (let y = 0; y < ih; y++) {
        const offIdx = 4 * (y * iw + x);
        if (landCol || (Number.isFinite(bedD) && zOfY[y] > bedD)) {
          px[offIdx] = 28; px[offIdx + 1] = 26; px[offIdx + 2] = 24; px[offIdx + 3] = 255;
          continue;
        }
        const ry = rowOfY[y];
        let rgb;
        if (field === 'current') {
          const val = sampleGrid(u, nBins, nZ, bx, ry, periodicX);
          rgb = Number.isFinite(val) ? sampleStops(PALETTES.oceanU, 0.5 + 0.5 * (val / 0.8)) : [24, 28, 36];
        } else {
          const val = sampleGrid(T, nBins, nZ, bx, ry, periodicX);
          rgb = Number.isFinite(val) ? sampleStops(PALETTES.oceanT, (val - 2) / 30) : [24, 28, 36];
        }
        px[offIdx] = rgb[0];
        px[offIdx + 1] = rgb[1];
        px[offIdx + 2] = rgb[2];
        px[offIdx + 3] = 255;
      }
    }
    octx.putImageData(img, 0, 0);
    targetCtx.drawImage(off, rect.x, rect.y, rect.w, rect.h);

    targetCtx.save();
    targetCtx.strokeStyle = 'rgba(255, 245, 200, 0.92)';
    targetCtx.lineWidth = 2;
    targetCtx.beginPath();
    let drawing = false;
    for (let b = 0; b < nBins; b++) {
      const z20 = thermocline20[b];
      if (!Number.isFinite(z20) || oceanFraction[b] < 0.08 || z20 > Z_MAX) { drawing = false; continue; }
      const x = rect.x + ((b + 0.5) / nBins) * rect.w;
      const y = rect.y + (z20 / Z_MAX) * rect.h;
      if (!drawing) { targetCtx.moveTo(x, y); drawing = true; } else targetCtx.lineTo(x, y);
    }
    targetCtx.stroke();
    targetCtx.font = '600 10.5px system-ui, sans-serif';
    targetCtx.fillStyle = 'rgba(255, 245, 200, 0.9)';
    targetCtx.fillText('20 °C thermocline', rect.x + 8, rect.y + 14);
    targetCtx.restore();
  }

  function drawMiniOverlay(targetCtx, sec) {
    if (!hasMiniMap || !layout || !sec) return;
    const { mini } = layout;
    targetCtx.save();
    targetCtx.fillStyle = 'rgba(10, 12, 16, 0.86)';
    targetCtx.fillRect(mini.x - 3, mini.y - 3, mini.w + 6, mini.h + mini.barH + 8);
    targetCtx.drawImage(miniCanvas, mini.x, mini.y, mini.w, mini.h);
    targetCtx.strokeStyle = miniHover ? 'rgba(255, 232, 160, 0.8)' : 'rgba(255, 255, 255, 0.35)';
    targetCtx.lineWidth = 1;
    targetCtx.strokeRect(mini.x, mini.y, mini.w, mini.h);

    targetCtx.fillStyle = 'rgba(255, 232, 160, 0.28)';
    targetCtx.strokeStyle = '#ffe8a0';
    targetCtx.lineWidth = 1.5;
    if (sec.spec.kind === 'hadley') {
      targetCtx.fillRect(mini.x, mini.y, mini.w, mini.h);
      targetCtx.beginPath();
      targetCtx.moveTo(mini.x + mini.w * 0.5, mini.y + 4);
      targetCtx.lineTo(mini.x + mini.w * 0.5, mini.y + mini.h - 4);
      targetCtx.stroke();
    } else if (sec.spec.kind === 'walker' || sec.spec.kind === 'latitude') {
      const latCenter = sec.spec.kind === 'walker' ? 0 : sec.spec.lat;
      const half = sec.spec.kind === 'walker' ? 10 : 6;
      const y0 = mini.y + ((90 - (latCenter + half)) / 180) * mini.h;
      const y1 = mini.y + ((90 - (latCenter - half)) / 180) * mini.h;
      targetCtx.fillRect(mini.x, y0, mini.w, Math.max(3, y1 - y0));
      targetCtx.strokeRect(mini.x, y0, mini.w, Math.max(3, y1 - y0));
    } else if (sec.spec.kind === 'meridian') {
      const nx = lonToWalkerNorm(sec.spec.lon, 60);
      const bw = Math.max(4, (15 / 360) * mini.w);
      targetCtx.fillRect(mini.x + nx * mini.w - bw / 2, mini.y, bw, mini.h);
      targetCtx.strokeRect(mini.x + nx * mini.w - bw / 2, mini.y, bw, mini.h);
    }

    if (miniHover) {
      targetCtx.strokeStyle = 'rgba(255, 255, 255, 0.65)';
      targetCtx.lineWidth = 1;
      targetCtx.setLineDash([2, 2]);
      targetCtx.beginPath();
      targetCtx.moveTo(miniHover.x, mini.y);
      targetCtx.lineTo(miniHover.x, mini.y + mini.h);
      targetCtx.moveTo(mini.x, miniHover.y);
      targetCtx.lineTo(mini.x + mini.w, miniHover.y);
      targetCtx.stroke();
      targetCtx.setLineDash([]);
      const badge = `${formatLat(miniHover.lat)} ${formatLon(miniHover.lon)}`;
      targetCtx.font = '10px ui-monospace, Menlo, Consolas, monospace';
      const tw = targetCtx.measureText(badge).width + 8;
      targetCtx.fillStyle = 'rgba(10, 12, 16, 0.85)';
      targetCtx.fillRect(mini.x + 3, mini.y + 3, tw, 15);
      targetCtx.fillStyle = '#ffe8a0';
      targetCtx.textAlign = 'left';
      targetCtx.textBaseline = 'middle';
      targetCtx.fillText(badge, mini.x + 7, mini.y + 10.5);
    }

    const bw = mini.w / MINI_MODES.length;
    targetCtx.font = '600 9.5px system-ui, sans-serif';
    targetCtx.textAlign = 'center';
    targetCtx.textBaseline = 'middle';
    MINI_MODES.forEach((m, idx) => {
      const bx = mini.x + idx * bw;
      const active = sec.spec.kind === m.key;
      targetCtx.fillStyle = active ? '#4a4a4a' : 'rgba(255, 255, 255, 0.06)';
      targetCtx.fillRect(bx, mini.barY, bw - 1, mini.barH);
      targetCtx.strokeStyle = active ? '#ffe8a0' : 'rgba(255, 255, 255, 0.16)';
      targetCtx.strokeRect(bx + 0.5, mini.barY + 0.5, bw - 2, mini.barH - 1);
      targetCtx.fillStyle = active ? '#ffe8a0' : '#bbb';
      targetCtx.fillText(m.label, bx + bw / 2, mini.barY + mini.barH / 2 + 0.5);
    });
    targetCtx.restore();
  }

  function drawAxesAndChrome(targetCtx, sec) {
    const { atmos, ocean, phone } = layout;
    const isMeridional = sec.spec.kind === 'hadley' || sec.spec.kind === 'meridian';
    targetCtx.save();
    targetCtx.font = `${phone ? 10 : 11}px ui-monospace, Menlo, Consolas, monospace`;
    targetCtx.fillStyle = '#bbb';
    targetCtx.strokeStyle = 'rgba(255, 255, 255, 0.14)';
    targetCtx.lineWidth = 1;

    targetCtx.strokeRect(atmos.x, atmos.y, atmos.w, atmos.h);
    targetCtx.textAlign = 'right';
    targetCtx.textBaseline = 'middle';
    for (const p of PRESSURE_TICKS) {
      const y = atmos.y + pToNorm(p) * atmos.h;
      targetCtx.beginPath();
      targetCtx.moveTo(atmos.x, y);
      targetCtx.lineTo(atmos.x + atmos.w, y);
      targetCtx.stroke();
      targetCtx.fillText(`${p}`, atmos.x - 6, y);
      if (!phone && PRESSURE_ALT_KM[p]) {
        targetCtx.textAlign = 'left';
        targetCtx.fillStyle = '#888';
        targetCtx.fillText(`${PRESSURE_ALT_KM[p]} km`, atmos.x + atmos.w + 6, y);
        targetCtx.fillStyle = '#bbb';
        targetCtx.textAlign = 'right';
      }
    }
    targetCtx.save();
    targetCtx.translate(atmos.x - (phone ? 34 : 44), atmos.y + atmos.h / 2);
    targetCtx.rotate(-Math.PI / 2);
    targetCtx.textAlign = 'center';
    targetCtx.fillStyle = '#999';
    targetCtx.fillText('Pressure (hPa)', 0, 0);
    targetCtx.restore();

    const axisY = ocean ? ocean.y + ocean.h + 13 : atmos.y + atmos.h + 13;
    targetCtx.textAlign = 'center';
    targetCtx.textBaseline = 'top';
    if (isMeridional) {
      const lats = [-90, -60, -30, 0, 30, 60, 90];
      for (const lat of lats) {
        const nx = (lat + 90) / 180;
        const x = atmos.x + nx * atmos.w;
        targetCtx.beginPath();
        targetCtx.moveTo(x, atmos.y);
        targetCtx.lineTo(x, atmos.y + atmos.h);
        if (ocean) { targetCtx.moveTo(x, ocean.y); targetCtx.lineTo(x, ocean.y + ocean.h); }
        targetCtx.stroke();
        targetCtx.fillStyle = '#ccc';
        targetCtx.fillText(formatLat(lat), x, axisY);
      }
    } else {
      const lons = [60, 120, 180, -120, -60, 0, 60];
      lons.forEach((lon, idx) => {
        const nx = idx / 6;
        const x = atmos.x + nx * atmos.w;
        targetCtx.beginPath();
        targetCtx.moveTo(x, atmos.y);
        targetCtx.lineTo(x, atmos.y + atmos.h);
        if (ocean) { targetCtx.moveTo(x, ocean.y); targetCtx.lineTo(x, ocean.y + ocean.h); }
        targetCtx.stroke();
        targetCtx.fillStyle = '#ccc';
        targetCtx.fillText(formatLon(lon), x, axisY);
      });
      if (sec.spec.kind === 'walker' && !phone) {
        targetCtx.font = '10.5px system-ui, sans-serif';
        targetCtx.fillStyle = 'rgba(255, 232, 160, 0.85)';
        const barY = ocean ? atmos.y + atmos.h + 4 : atmos.y + atmos.h - 15;
        for (const lm of WALKER_LANDMARKS) {
          const x = atmos.x + lonToWalkerNorm(lm.lon, 60) * atmos.w;
          targetCtx.fillText(lm.label, x, barY);
        }
      }
    }

    if (ocean) {
      targetCtx.strokeStyle = 'rgba(255, 255, 255, 0.16)';
      targetCtx.strokeRect(ocean.x, ocean.y, ocean.w, ocean.h);
      targetCtx.font = `${phone ? 10 : 11}px ui-monospace, Menlo, Consolas, monospace`;
      targetCtx.textAlign = 'right';
      targetCtx.textBaseline = 'middle';
      for (const z of OCEAN_TICKS) {
        const y = ocean.y + (z / Z_MAX) * ocean.h;
        targetCtx.beginPath();
        targetCtx.moveTo(ocean.x, y);
        targetCtx.lineTo(ocean.x + ocean.w, y);
        targetCtx.stroke();
        targetCtx.fillStyle = '#9ec5e6';
        targetCtx.fillText(`${z}m`, ocean.x - 6, y);
      }
    }

    const titleMap = {
      hadley: 'Meridional Overturning · Hadley, Ferrel & Polar Cells (Zonal Mean)',
      walker: 'Equatorial Walker Circulation · 10°S–10°N (Pacific-Centered)',
      meridian: `Meridional Slice · ${formatLon(sec.spec.lon)} (±7.5°)`,
      latitude: `Zonal Slice · ${formatLat(sec.spec.lat)} (±6°)`,
    };
    const tau = sec.tauDays || 90;
    const span = sec.spanDays || 0;
    const meanTag = !sec.smooth
      ? ' · instantaneous'
      : span >= tau
        ? ` · ${tau}d seasonal mean`
        : span >= 1
          ? ` · ${tau}d mean (${span.toFixed(1)}d / ${tau}d)`
          : ` · ${tau}d mean (${(span * 24).toFixed(1)}h / ${tau}d)`;
    targetCtx.font = `600 ${phone ? 11.5 : 13}px system-ui, sans-serif`;
    targetCtx.textAlign = 'left';
    targetCtx.textBaseline = 'bottom';
    targetCtx.fillStyle = '#eee';
    targetCtx.fillText(`${titleMap[sec.spec.kind] ?? 'Cross-section'}${meanTag}`, atmos.x, atmos.y - 6);
    targetCtx.restore();
  }

  function rebuildBackground() {
    bgDirty = false;
    layout = computeLayout();
    bgCtx.save();
    bgCtx.setTransform(dpr, 0, 0, dpr, 0, 0);
    bgCtx.fillStyle = '#151515';
    bgCtx.fillRect(0, 0, width, height);
    if (!section) {
      bgCtx.fillStyle = '#999';
      bgCtx.font = '14px system-ui, sans-serif';
      bgCtx.textAlign = 'center';
      bgCtx.fillText('waiting for cross-section data…', width / 2, height / 2);
      bgCtx.restore();
      return;
    }
    renderAtmosField(bgCtx, layout.atmos, section);
    if (layout.ocean && section.ocean) renderOceanField(bgCtx, layout.ocean, section);
    drawAxesAndChrome(bgCtx, section);
    bgCtx.restore();
  }

  function drawFrame(now) {
    if (!visible) { animId = null; return; }
    animId = requestAnimationFrame(drawFrame);
    const dtSec = lastAnim ? Math.min(0.05, (now - lastAnim) / 1000) : 0.016;
    lastAnim = now;
    if (bgDirty) rebuildBackground();
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.drawImage(bgCanvas, 0, 0);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    if (section && layout && options.flow === 'particles') {
      const { atmos, ocean } = layout;
      const periodicX = section.spec.kind === 'walker' || section.spec.kind === 'latitude';
      const scalePsi = psiScale(section);
      const aSpeed = 0.028;

      atmosParticles.stepAndDraw(ctx, atmos, now, dtSec, {
        periodicX,
        admit: (nx, ny) => ny >= 0.02 && ny <= 0.99 && Number.isFinite(psiAtNorm(section, nx, ny, periodicX)),
        velocity: (nx, ny) => {
          const t = contourTangent(section, nx, ny, periodicX, scalePsi);
          if (!t) return null;
          const mag = Math.hypot(t[0], t[1]);
          if (mag < 1e-4) return [0, 0];
          const gain = (aSpeed * Math.min(2.6, Math.pow(mag, 0.55))) / mag;
          return [t[0] * gain, t[1] * gain];
        },
      });

      if (ocean && section.ocean) {
        const oc = section.ocean;
        const { nBins, nZ } = section;
        const velArr = periodicX ? oc.u : oc.v;
        const pxPerSecPerMs = 75;
        const vxScale = pxPerSecPerMs / Math.max(120, ocean.w);
        const vzScale = 0.22;

        oceanParticles.stepAndDraw(ctx, ocean, now, dtSec, {
          periodicX,
          admit: (nx, nz) => {
            if (nz < 0.01 || nz > 0.99) return false;
            const bx = nx * (periodicX ? nBins : nBins - 1);
            const frac = sampleGrid(oc.oceanFraction, nBins, 1, bx, 0, periodicX);
            if (!Number.isFinite(frac) || frac < 0.08) return false;
            const bedD = sampleGrid(oc.bed, nBins, 1, bx, 0, periodicX);
            if (Number.isFinite(bedD) && nz * Z_MAX > bedD) return false;
            const ry = rowIndexForDepth(oc.depths, nz * Z_MAX);
            return Number.isFinite(sampleGrid(velArr, nBins, nZ, bx, ry, periodicX));
          },
          velocity: (nx, nz) => {
            const bx = nx * (periodicX ? nBins : nBins - 1);
            const ry = rowIndexForDepth(oc.depths, nz * Z_MAX);
            const uVal = sampleGrid(velArr, nBins, nZ, bx, ry, periodicX);
            if (!Number.isFinite(uVal)) return null;
            const wVal = oceanW ? sampleGrid(oceanW, nBins, nZ, bx, ry, periodicX) : 0;
            const vx = Math.max(-0.18, Math.min(0.18, uVal * vxScale));
            const vz = Number.isFinite(wVal) ? Math.max(-0.14, Math.min(0.14, wVal * vzScale)) : 0;
            return [vx, vz];
          },
        });
      }
    }

    drawMiniOverlay(ctx, section);

    if (hoverPt && section && layout) {
      ctx.save();
      ctx.strokeStyle = 'rgba(255, 232, 160, 0.5)';
      ctx.setLineDash([3, 3]);
      ctx.lineWidth = 1;
      const r = hoverPt.panel === 'ocean' ? layout.ocean : layout.atmos;
      if (r) {
        ctx.beginPath();
        ctx.moveTo(hoverPt.x, r.y); ctx.lineTo(hoverPt.x, r.y + r.h);
        ctx.moveTo(r.x, hoverPt.y); ctx.lineTo(r.x + r.w, hoverPt.y);
        ctx.stroke();
      }
      ctx.restore();
    }
  }

  function miniHit(x, y) {
    if (!hasMiniMap || !layout) return null;
    const { mini } = layout;
    if (x >= mini.x && x <= mini.x + mini.w && y >= mini.barY && y <= mini.barY + mini.barH) {
      const idx = Math.max(0, Math.min(MINI_MODES.length - 1, Math.floor(((x - mini.x) / mini.w) * MINI_MODES.length)));
      return { part: 'bar', key: MINI_MODES[idx].key };
    }
    if (x >= mini.x && x <= mini.x + mini.w && y >= mini.y && y <= mini.y + mini.h) {
      const nx = Math.max(0, Math.min(1, (x - mini.x) / mini.w));
      const ny = Math.max(0, Math.min(1, (y - mini.y) / mini.h));
      const lon = Math.round(walkerNormToLon(nx, 60) / 5) * 5;
      const lat = Math.max(-75, Math.min(75, Math.round((90 - ny * 180) / 5) * 5));
      return { part: 'map', x, y, lon, lat };
    }
    return null;
  }

  function applyMiniSlice(mode, lon, lat) {
    if (mode === 'meridian') onSelectSlice?.({ sectionSlice: 'meridian', sectionLon: lon });
    else if (mode === 'latitude') onSelectSlice?.({ sectionSlice: 'latitude', sectionLat: lat });
  }

  function inspectPoint(clientX, clientY) {
    if (!visible || !section || !layout) return null;
    const rect = canvas.getBoundingClientRect();
    const x = clientX - rect.left, y = clientY - rect.top;
    const hit = miniHit(x, y);
    if (hit) {
      hoverPt = null;
      miniHover = hit.part === 'map' ? hit : null;
      canvas.style.cursor = hit.part === 'bar' ? 'pointer' : 'crosshair';
      return hit.part === 'map'
        ? `<span class="value">${formatLat(hit.lat)} · ${formatLon(hit.lon)}</span><br>Click or drag to position slice`
        : null;
    }
    miniHover = null;
    canvas.style.cursor = '';

    const { atmos, ocean } = layout;
    const periodicX = section.spec.kind === 'walker' || section.spec.kind === 'latitude';
    const isMeridional = !periodicX;

    if (x >= atmos.x && x <= atmos.x + atmos.w && y >= atmos.y && y <= atmos.y + atmos.h) {
      const nx = (x - atmos.x) / atmos.w;
      const ny = (y - atmos.y) / atmos.h;
      const p = normToP(ny);
      const bx = nx * (periodicX ? section.nBins : section.nBins - 1);
      const ry = rowIndexForPressure(section.pressures, p);
      const coord = isMeridional ? formatLat(-90 + nx * 180) : formatLon(60 + nx * 360);
      const uVal = sampleGrid(section.u, section.nBins, section.nP, bx, ry, periodicX);
      const vVal = sampleGrid(section.v, section.nBins, section.nP, bx, ry, periodicX);
      const psiVal = sampleGrid(section.psi, section.nBins, section.nP, bx, ry, periodicX);
      const tVal = sampleGrid(section.T, section.nBins, section.nP, bx, ry, periodicX);
      const thVal = sampleGrid(section.theta, section.nBins, section.nP, bx, ry, periodicX);
      const rhVal = sampleGrid(section.rh, section.nBins, section.nP, bx, ry, periodicX);
      hoverPt = { x, y, panel: 'atmos' };
      if (!Number.isFinite(tVal)) return `${coord} · ${p.toFixed(0)} hPa · below terrain`;
      return `<span class="value">${coord} · ${p.toFixed(0)} hPa</span><br>` +
        `Ψ ${Number.isFinite(psiVal) ? `${psiVal >= 0 ? '+' : ''}${psiVal.toFixed(0)}` : '—'} ×10⁹ kg/s · ` +
        `u ${uVal.toFixed(1)} · v ${vVal.toFixed(1)} m/s<br>` +
        `T ${(tVal - 273.15).toFixed(1)} °C · θ ${thVal.toFixed(0)} K · RH ${(100 * rhVal).toFixed(0)}%`;
    }

    if (ocean && section.ocean && x >= ocean.x && x <= ocean.x + ocean.w && y >= ocean.y && y <= ocean.y + ocean.h) {
      const nx = (x - ocean.x) / ocean.w;
      const nz = (y - ocean.y) / ocean.h;
      const z = nz * Z_MAX;
      const bx = nx * (periodicX ? section.nBins : section.nBins - 1);
      const ry = rowIndexForDepth(section.ocean.depths, z);
      const coord = isMeridional ? formatLat(-90 + nx * 180) : formatLon(60 + nx * 360);
      const tVal = sampleGrid(section.ocean.T, section.nBins, section.nZ, bx, ry, periodicX);
      const uVal = sampleGrid(section.ocean.u, section.nBins, section.nZ, bx, ry, periodicX);
      const vVal = sampleGrid(section.ocean.v, section.nBins, section.nZ, bx, ry, periodicX);
      hoverPt = { x, y, panel: 'ocean' };
      if (!Number.isFinite(tVal)) return `${coord} · ${z.toFixed(0)} m · land / sea floor`;
      return `<span class="value">${coord} · Ocean ${z.toFixed(0)} m</span><br>` +
        `T ${tVal.toFixed(1)} °C · u ${uVal.toFixed(2)} · v ${vVal.toFixed(2)} m/s`;
    }

    hoverPt = null;
    return null;
  }

  canvas.addEventListener('pointerdown', (e) => {
    if (!visible || !layout) return;
    const rect = canvas.getBoundingClientRect();
    const x = e.clientX - rect.left, y = e.clientY - rect.top;
    const hit = miniHit(x, y);
    if (hit) {
      if (hit.part === 'bar') {
        onSelectSlice?.({ sectionSlice: hit.key });
        return;
      }
      const cur = section?.spec?.kind;
      const mode = cur === 'meridian' || cur === 'latitude' ? cur : (cur === 'walker' ? 'latitude' : 'meridian');
      miniDrag = { id: e.pointerId, startX: x, startY: y, mode, locked: cur === 'meridian' || cur === 'latitude', lastLon: hit.lon, lastLat: hit.lat };
      canvas.setPointerCapture(e.pointerId);
      applyMiniSlice(mode, hit.lon, hit.lat);
      return;
    }
    onHover?.(inspectPoint(e.clientX, e.clientY));
  });

  canvas.addEventListener('pointermove', (e) => {
    if (miniDrag && e.pointerId === miniDrag.id && layout) {
      const rect = canvas.getBoundingClientRect();
      const x = Math.max(layout.mini.x, Math.min(layout.mini.x + layout.mini.w, e.clientX - rect.left));
      const y = Math.max(layout.mini.y, Math.min(layout.mini.y + layout.mini.h, e.clientY - rect.top));
      const hit = miniHit(x, y);
      if (hit && hit.part === 'map') {
        miniHover = hit;
        if (!miniDrag.locked) {
          const dx = Math.abs(x - miniDrag.startX), dy = Math.abs(y - miniDrag.startY);
          if (Math.max(dx, dy) > 6) {
            miniDrag.mode = dy > dx ? 'meridian' : 'latitude';
            miniDrag.locked = true;
          }
        }
        if (hit.lon !== miniDrag.lastLon || hit.lat !== miniDrag.lastLat) {
          miniDrag.lastLon = hit.lon;
          miniDrag.lastLat = hit.lat;
          applyMiniSlice(miniDrag.mode, hit.lon, hit.lat);
        }
      }
      return;
    }
    if (e.pointerType === 'touch') return;
    onHover?.(inspectPoint(e.clientX, e.clientY));
  });

  const endDrag = (e) => {
    if (miniDrag && e.pointerId === miniDrag.id) {
      miniDrag = null;
      if (canvas.hasPointerCapture(e.pointerId)) canvas.releasePointerCapture(e.pointerId);
    }
  };
  canvas.addEventListener('pointerup', endDrag);
  canvas.addEventListener('pointercancel', endDrag);
  canvas.addEventListener('pointerleave', () => {
    if (!miniDrag) {
      hoverPt = null;
      miniHover = null;
      canvas.style.cursor = '';
      onHover?.(null);
    }
  });

  const ro = new ResizeObserver(resize);
  ro.observe(container);

  function setVisible(on) {
    visible = Boolean(on);
    container.style.display = visible ? 'block' : 'none';
    if (visible) {
      resize();
      bgDirty = true;
      lastAnim = 0;
      if (!animId) animId = requestAnimationFrame(drawFrame);
    } else {
      hoverPt = null;
      miniHover = null;
      miniDrag = null;
      if (animId) { cancelAnimationFrame(animId); animId = null; }
    }
  }

  function setData(next) {
    section = next;
    oceanW = buildOceanVertical(next);
    const key = next ? `${next.spec.kind}:${next.spec.lon}:${next.spec.lat}:${next.ocean ? 1 : 0}` : '';
    if (key !== lastSliceKey) {
      lastSliceKey = key;
      atmosParticles.reset();
      oceanParticles.reset();
    } else {
      atmosParticles.markCoverageDirty();
      oceanParticles.markCoverageDirty();
    }
    bgDirty = true;
  }

  function setOptions(next) {
    const prevFlow = options.flow;
    const prevOcean = options.ocean;
    options = { ...options, ...next };
    if (prevFlow !== options.flow || prevOcean !== options.ocean) {
      atmosParticles.reset();
      oceanParticles.reset();
    }
    layout = computeLayout();
    bgDirty = true;
  }

  function legendMeta() {
    const field = options.field;
    if (field === 'psi') {
      const s = psiScale(section);
      return { title: 'Streamfunction Ψ', palette: PALETTES.psi, ticks: [`−${s.toFixed(0)} ↺`, '0', `+${s.toFixed(0)} ↻ (×10⁹ kg/s)`] };
    }
    if (field === 'wind') return { title: 'Zonal wind (Jets)', palette: PALETTES.wind, ticks: ['−40 m/s', '0', '+60 m/s'] };
    if (field === 'temp') return { title: 'Temperature & θ isentropes', palette: PALETTES.temp, ticks: ['−80 °C', '−22', '+35 °C'] };
    return { title: 'Relative humidity & clouds', palette: PALETTES.moisture, ticks: ['0% (dry)', '50%', '100% + cloud'] };
  }

  function dispose() {
    setVisible(false);
    ro.disconnect();
    canvas.remove();
  }

  return { setVisible, setData, setOptions, buildMiniMap, resize, legendMeta, dispose };
}
