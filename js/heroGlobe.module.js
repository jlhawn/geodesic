import { Grid } from './grid.module.js';
import { initUnifiedViewer } from './unifiedViewer.module.js';
import { createWindParticles } from './windParticles.module.js';
import { isMobileBrowser } from './deviceChoice.module.js';

const DEG = Math.PI / 180;
const EARTH_RADIUS = 6.371e6, SLOPE_EXAGGERATION = 20;
const toLinear = (s) => (s <= 0.04045 ? s / 12.92 : ((s + 0.055) / 1.055) ** 2.4);
const NO_DATA = Array(3).fill(toLinear(70 / 255));
const PLASMA = [[0.050, 0.030, 0.528], [0.295, 0.012, 0.631], [0.494, 0.012, 0.658], [0.660, 0.133, 0.590], [0.798, 0.280, 0.470], [0.903, 0.431, 0.357], [0.973, 0.586, 0.252], [0.993, 0.761, 0.163], [0.940, 0.975, 0.131]];
const SPECTRUM = [[0.12, 0.14, 0.56], [0.08, 0.40, 0.84], [0.08, 0.70, 0.88], [0.22, 0.84, 0.46], [0.84, 0.88, 0.16], [0.97, 0.54, 0.10], [0.88, 0.18, 0.12], [0.60, 0.04, 0.24]];
const MOISTURE = [[0.05, 0.09, 0.20], [0.08, 0.22, 0.42], [0.09, 0.40, 0.60], [0.12, 0.60, 0.74], [0.30, 0.78, 0.82], [0.66, 0.90, 0.88], [0.95, 0.98, 0.92]];
const INFERNO = [[0.001, 0.000, 0.014], [0.087, 0.036, 0.209], [0.258, 0.039, 0.406], [0.416, 0.090, 0.433], [0.578, 0.148, 0.404], [0.735, 0.216, 0.330], [0.865, 0.317, 0.226], [0.954, 0.462, 0.109], [0.988, 0.645, 0.040], [0.965, 0.844, 0.146], [0.988, 0.998, 0.645]];

const MODES = {
  space: {
    label: 'Satellite',
    caption: 'clouds, cloud shadows, terrain relief, and sea ice from a saved run.',
    climate: (lat, lon) => `climate.html?view=space&projection=sphere&lat=${lat}&lon=${lon}&zoom=250&graticule=off&sun=1&ambient=0.004`,
  },
  aerosols: {
    label: 'Aerosol plumes',
    caption: '3D prognostic desert dust (amber), sea salt (cyan), wildfire smoke (crimson), and bio haze (green).',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=aerosols&level=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&graticule=off`,
    rgbField: 'aerosolRgb', particles: 'wind', ref: 15,
  },
  wind: {
    label: 'Surface winds',
    caption: 'surface wind speed (0–25 m/s) with animated airflow dots.',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=wind&level=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&graticule=off`,
    field: 'windSpeed', range: [0, 25], stops: PLASMA, particles: 'wind', ref: 15,
  },
  current: {
    label: 'Ocean currents',
    caption: '58-layer ocean surface currents (0–1 m/s): Gulf Stream, Kuroshio, and ACC.',
    climate: (lat, lon) => `climate.html?view=ocean&overlay=current&depth=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&graticule=off`,
    field: 'currSpeed', range: [0, 1], stops: PLASMA, particles: 'ocean', ref: 0.5,
  },
  temp: {
    label: 'Temperature',
    caption: 'surface air temperature (−35 to 35 °C) with animated surface winds.',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=temp&level=surface&tempScale=level&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&graticule=off`,
    field: 'temp', range: [-35, 35], stops: SPECTRUM, particles: 'wind', ref: 15,
  },
  tpw: {
    label: 'TPW',
    caption: 'total precipitable water (0–60 kg/m²): atmospheric rivers and tropical moisture.',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=tpw&level=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&graticule=off`,
    field: 'tpw', range: [0, 60], stops: MOISTURE, particles: 'wind', ref: 15,
  },
  tcw: {
    label: 'TCW',
    caption: 'total cloud water (0–500 g/m²): frontal bands, storm tracks, and tropical convection.',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=tcw&level=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&graticule=off`,
    field: 'tcw', range: [0, 500], stops: INFERNO, particles: 'wind', ref: 15,
  },
};

async function fetchSnapshot(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`HTTP ${res.status}`);
  const stream = res.body.pipeThrough(new DecompressionStream('gzip'));
  const buf = await new Response(stream).arrayBuffer();
  const hdr = new Uint32Array(buf, 0, 8);
  if (hdr[0] !== 0x4d434757) throw new Error('Invalid snapshot header');
  const [, version, N, relax, C, day, highest] = hdr;
  let off = 32;
  const takeU8 = (n) => { const a = new Uint8Array(buf, off, n); off += n; return a; };
  const takeI8 = (n) => { const a = new Int8Array(buf, off, n); off += n; return a; };
  const takeI16 = (n) => { const a = new Int16Array(buf, off, n); off += 2 * n; return a; };
  return {
    N, relax, C, day, highest,
    rgb: takeU8(3 * C),
    glint: takeU8(C),
    cloudOp: takeU8(C),
    cloudTopQ: takeU8(C),
    cloudBaseQ: takeU8(C),
    elevQ: takeI16(C),
    land: takeU8(C),
    windUV: takeI8(2 * C),
    currUV: takeI8(2 * C),
    tempQ: takeU8(C),
    tpwQ: takeU8(C),
    tcwQ: takeU8(C),
    aerosolRgb: version >= 2 ? takeU8(3 * C) : null,
  };
}

function buildCoast(grid, land) {
  const edgeMap = new Map();
  const positions = [];
  const coastCells = [];
  for (const cell of grid) {
    const verts = cell.vertices;
    const n = verts.length;
    for (let k = 0; k < n; k++) {
      const a = verts[k], b = verts[(k + 1) % n];
      const key = a.index < b.index ? `${a.index}:${b.index}` : `${b.index}:${a.index}`;
      const prev = edgeMap.get(key);
      if (prev === undefined) {
        edgeMap.set(key, cell.index);
      } else if (land[prev] !== land[cell.index]) {
        const ra = Math.hypot(a.x, a.y, a.z) || 1;
        const rb = Math.hypot(b.x, b.y, b.z) || 1;
        positions.push(a.x / ra, a.y / ra, a.z / ra, b.x / rb, b.y / rb, b.z / rb);
        coastCells.push(land[cell.index] ? cell.index : prev);
      }
    }
  }
  return { positions: new Float32Array(positions), cells: new Int32Array(coastCells) };
}

function computeSlopes(cells, centres, neighbours, elevation) {
  const slopes = new Float32Array(3 * cells.length);
  for (let i = 0; i < cells.length; i++) {
    const cx = centres[3 * i], cy = centres[3 * i + 1], cz = centres[3 * i + 2];
    const hi = Math.max(0, elevation[i]);
    let gx = 0, gy = 0, gz = 0, count = 0;
    for (let k = 0; k < 6; k++) {
      const j = neighbours[6 * i + k];
      if (j < 0) continue;
      const dx = centres[3 * j] - cx, dy = centres[3 * j + 1] - cy, dz = centres[3 * j + 2] - cz;
      const d2 = dx * dx + dy * dy + dz * dz;
      const rise = (Math.max(0, elevation[j]) - hi) / d2;
      gx += rise * dx; gy += rise * dy; gz += rise * dz; count++;
    }
    const scale = count ? SLOPE_EXAGGERATION * 2 / count / EARTH_RADIUS : 0;
    let nx = cx - scale * gx, ny = cy - scale * gy, nz = cz - scale * gz;
    const r = Math.hypot(nx, ny, nz) || 1;
    slopes[3 * i] = nx / r; slopes[3 * i + 1] = ny / r; slopes[3 * i + 2] = nz / r;
  }
  return slopes;
}

export function mountHeroGlobe(container, { onModeChange, onReady } = {}) {
  let mode = 'space';
  let viewer = null;
  let particles = null;
  let coast = null;
  let data = null;
  let pendingMode = 'space';
  let dragging = false;
  let visible = true;
  const reducedMotion = matchMedia('(prefers-reduced-motion: reduce)').matches;

  const io = new IntersectionObserver((entries) => { visible = entries[0]?.isIntersecting ?? true; });
  io.observe(container);

  function applyMode(next) {
    if (!MODES[next]) return;
    mode = next;
    pendingMode = next;
    onModeChange?.(mode, MODES[mode]);
    if (!viewer || !data) return;

    const cfg = MODES[mode];
    const isSpace = mode === 'space';
    coast.setVisible(!isSpace);
    if (isSpace) {
      particles.setVisible(false);
      viewer.setSpace({ enabled: true, sun: data.sunVec, sidereal: data.sidereal, frame: 1, ambient: 0.004, intensity: 1 });
      viewer.updateColors(data.rgb);
      viewer.updateSurface(data.surface, data.highest);
    } else {
      viewer.setSpace({ enabled: false });
      if (cfg.rgbField && data[cfg.rgbField]) {
        viewer.updateColors(data[cfg.rgbField]);
      } else {
        const [min, max] = cfg.range;
        viewer.setColorMap({ kind: 'palette', stops: cfg.stops, a: 1 / (max - min), b: -min / (max - min), missing: NO_DATA, terrain: true });
        viewer.updateValues(data.scalars[cfg.field]);
      }
      particles.reset();
      particles.setField(cfg.particles === 'ocean' ? data.currVec : data.windVec, cfg.ref, cfg.particles === 'ocean' ? data.seaCells : null);
      particles.setVisible(!reducedMotion);
    }
  }

  const snapUrl = isMobileBrowser(navigator) ? 'screenshots/hero/snapshot64.bin.gz' : 'screenshots/hero/snapshot128.bin.gz';
  fetchSnapshot(snapUrl).then((snap) => {
    MODES.space.caption = `Real N = ${snap.N} clouds, cloud shadows, terrain relief, and sea ice from day ${snap.day}`;
    const grid = new Grid(snap.N, { relax: snap.relax });
    const C = grid.size;
    if (C !== snap.C) throw new Error(`Grid size mismatch ${C} != ${snap.C}`);

    const cells = [...grid];
    const centres = new Float32Array(3 * C);
    const neighbours = new Int32Array(6 * C).fill(-1);
    const elevation = new Float32Array(C);
    const surface = new Float32Array(4 * C);
    const windVec = new Float32Array(3 * C);
    const currVec = new Float32Array(3 * C);
    const windSpeed = new Float32Array(C);
    const currSpeed = new Float32Array(C);
    const temp = new Float32Array(C);
    const tpw = new Float32Array(C);
    const tcw = new Float32Array(C);
    const seaCells = new Uint8Array(C);

    for (const cell of cells) {
      const i = cell.index;
      const c = cell.centerVertex;
      const r = Math.hypot(c.x, c.y, c.z) || 1;
      const x = c.x / r, y = c.y / r, z = c.z / r;
      centres[3 * i] = x; centres[3 * i + 1] = y; centres[3 * i + 2] = z;
      (cell.neighbors || []).forEach((other, k) => { if (k < 6) neighbours[6 * i + k] = other.index; });

      elevation[i] = snap.elevQ[i];
      surface[4 * i] = snap.glint[i] / 255;
      surface[4 * i + 1] = snap.cloudOp[i] / 255;
      surface[4 * i + 2] = (snap.cloudTopQ[i] / 255) * 20000;
      surface[4 * i + 3] = (snap.cloudBaseQ[i] / 255) * 20000;

      const onLand = snap.land[i];
      seaCells[i] = onLand ? 0 : 1;

      const h = Math.hypot(x, y);
      const ex = h > 1e-8 ? -y / h : 0, ey = h > 1e-8 ? x / h : 1, ez = 0;
      const nx = h > 1e-8 ? -z * x / h : -1, ny = h > 1e-8 ? -z * y / h : 0, nz = h;

      const wu = (snap.windUV[2 * i] / 127) * 30;
      const wv = (snap.windUV[2 * i + 1] / 127) * 30;
      windVec[3 * i] = wu * ex + wv * nx;
      windVec[3 * i + 1] = wu * ey + wv * ny;
      windVec[3 * i + 2] = wu * ez + wv * nz;
      windSpeed[i] = Math.hypot(wu, wv);

      if (onLand) {
        currSpeed[i] = NaN;
      } else {
        const cu = (snap.currUV[2 * i] / 127) * 1.5;
        const cv = (snap.currUV[2 * i + 1] / 127) * 1.5;
        currVec[3 * i] = cu * ex + cv * nx;
        currVec[3 * i + 1] = cu * ey + cv * ny;
        currVec[3 * i + 2] = cu * ez + cv * nz;
        currSpeed[i] = Math.hypot(cu, cv);
      }

      temp[i] = (snap.tempQ[i] / 255) * 100 - 55;
      tpw[i] = (snap.tpwQ[i] / 255) * 70;
      tcw[i] = (snap.tcwQ[i] / 255) * 600;
    }

    container.replaceChildren();
    viewer = initUnifiedViewer(container, grid, {
      backgroundColor: 0x151515,
      controls: false,
      wheelZoom: false,
      getColor: () => ({ r: 0.25, g: 0.25, b: 0.25 }),
    });
    coast = viewer.addSegmentLayer({ opacity: 0.6 });
    const builtCoast = buildCoast(grid, snap.land);
    coast.set(builtCoast.positions, builtCoast.cells);
    viewer.updateTerrain(elevation);
    viewer.updateSlopes(computeSlopes(cells, centres, neighbours, elevation));
    particles = createWindParticles(container, viewer, grid);

    const w = container.clientWidth || 540, h = container.clientHeight || 480;
    const fitZoom = Math.round(215 * Math.min(1, w / h));
    viewer.setView({ lat: 16, lon: -32, zoom: fitZoom });

    const sunLon0 = -24 * DEG;
    data = {
      rgb: snap.rgb,
      aerosolRgb: snap.aerosolRgb,
      surface,
      highest: snap.highest,
      windVec,
      currVec,
      seaCells,
      scalars: { windSpeed, currSpeed, temp, tpw, tcw },
      sunAngle: sunLon0,
      sunVec: [Math.cos(sunLon0) * 0.98, Math.sin(sunLon0) * 0.98, 0.16],
      sidereal: 0,
    };

    container.addEventListener('pointerdown', () => { dragging = true; });
    window.addEventListener('pointerup', () => { dragging = false; });
    window.addEventListener('pointercancel', () => { dragging = false; });

    applyMode(pendingMode);
    onReady?.({ day: snap.day, N: snap.N });

    let prev = performance.now();
    function spin(now) {
      requestAnimationFrame(spin);
      if (!visible || document.hidden || dragging || reducedMotion) { prev = now; return; }
      const dt = Math.min(0.05, (now - prev) / 1000);
      prev = now;
      if (mode === 'space') {
        const dAng = 0.065 * dt;
        data.sidereal += dAng;
        data.sunAngle -= dAng;
        data.sunVec[0] = Math.cos(data.sunAngle) * 0.98;
        data.sunVec[1] = Math.sin(data.sunAngle) * 0.98;
        viewer.setSpace({ enabled: true, sun: data.sunVec, sidereal: data.sidereal, frame: 1, ambient: 0.004, intensity: 1 });
      }
    }
    requestAnimationFrame(spin);
  }).catch(() => {});

  return {
    setMode: applyMode,
    modes: MODES,
    climateUrl() {
      const v = viewer ? viewer.view() : { lat: 16, lon: -32 };
      return MODES[mode].climate(Math.round(v.lat), Math.round(v.lon));
    },
  };
}
