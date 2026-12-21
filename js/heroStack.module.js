import * as THREE from './three.module.js';

const COLS = 7, ROWS = 6, K = 6, SPACING = 1.65, ARROW = 0.11;
const SQRT3 = Math.sqrt(3);
const STOPS = [
  [0.22, 0.48, 0.88],
  [0.32, 0.34, 0.38],
  [0.90, 0.36, 0.22],
];

function linear(c) {
  return c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4;
}

function rampColor(t, out) {
  const f = Math.max(0, Math.min(1, t)) * 2;
  const i = Math.min(1, Math.floor(f)), u = f - i;
  const a = STOPS[i], b = STOPS[i + 1];
  out.setRGB(
    linear(a[0] + u * (b[0] - a[0])),
    linear(a[1] + u * (b[1] - a[1])),
    linear(a[2] + u * (b[2] - a[2])),
  );
  return out;
}

function buildHexPatch(cols, rows) {
  const cells = [], at = new Map(), key = (q, r) => `${q},${r}`;
  const x0 = ((cols - 1) * SQRT3 + (rows - 1) * SQRT3 / 2) / 2;
  const z0 = (rows - 1) * 0.75;
  for (let r = 0; r < rows; r++) {
    for (let q = 0; q < cols; q++) {
      const cell = { x: q * SQRT3 + (r & 1 ? SQRT3 / 2 : 0) - x0 + ((rows - 1) * SQRT3 / 4), z: r * 1.5 - z0 };
      at.set(key(q, r), cells.length);
      cells.push(cell);
    }
  }
  const seen = new Set(), edges = [];
  for (let r = 0; r < rows; r++) {
    for (let q = 0; q < cols; q++) {
      const a = at.get(key(q, r));
      const nbrs = r & 1
        ? [[q + 1, r], [q + 1, r + 1], [q, r + 1]]
        : [[q + 1, r], [q, r + 1], [q - 1, r + 1]];
      for (const [nq, nr] of nbrs) {
        const b = at.get(key(nq, nr));
        if (b === undefined) continue;
        const id = a < b ? `${a}:${b}` : `${b}:${a}`;
        if (seen.has(id)) continue;
        seen.add(id);
        const ca = cells[a], cb = cells[b];
        const dx = cb.x - ca.x, dz = cb.z - ca.z, d = Math.hypot(dx, dz);
        edges.push({ x: (ca.x + cb.x) / 2, z: (ca.z + cb.z) / 2, nx: dx / d, nz: dz / d });
      }
    }
  }
  return { cells, edges };
}

export function mountHeroStack(container) {
  let renderer;
  try {
    renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  } catch {
    return null;
  }

  renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  renderer.domElement.style.cssText = 'display:block;width:100%;height:100%;cursor:grab;';
  container.replaceChildren(renderer.domElement);

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(34, 1, 0.1, 200);

  scene.add(new THREE.AmbientLight(0xffffff, 0.72));
  const keyLight = new THREE.DirectionalLight(0xfff4e0, 0.95);
  keyLight.position.set(14, 22, 16);
  scene.add(keyLight);
  const rimLight = new THREE.DirectionalLight(0x7fb4ff, 0.4);
  rimLight.position.set(-16, 10, -14);
  scene.add(rimLight);

  const group = new THREE.Group();
  scene.add(group);

  const ground = new THREE.Mesh(
    new THREE.CircleGeometry(8.8, 48).rotateX(-Math.PI / 2),
    new THREE.MeshLambertMaterial({ color: 0x1a1916 }),
  );
  ground.position.y = -0.15;
  group.add(ground);

  const patch = buildHexPatch(COLS, ROWS);
  const layerY = (k) => (K - 1 - k + 0.5) * SPACING;
  const theta = (c, k) => 288 + 9 * (K - 1 - k) * (1 + 0.04 * (K - 1 - k)) + 1.6 * c.z + 0.9 * Math.sin(c.x * 0.7);
  const wind = (x, z, k) => {
    const up = K - 1 - k;
    return [5 + 3.2 * up + 1.5 * Math.cos(z * 0.6), 2.2 * Math.sin(x * 0.55 + up * 0.3)];
  };

  const hexGeo = new THREE.CylinderGeometry(0.95, 0.95, 0.07, 6);
  const hexMat = new THREE.MeshLambertMaterial({ transparent: true, opacity: 0.9 });
  const tiles = new THREE.InstancedMesh(hexGeo, hexMat, patch.cells.length * K);
  const m = new THREE.Matrix4(), color = new THREE.Color();
  let n = 0;
  for (let k = 0; k < K; k++) {
    for (const c of patch.cells) {
      m.makeTranslation(c.x, layerY(k), c.z);
      tiles.setMatrixAt(n, m);
      tiles.setColorAt(n, rampColor((theta(c, k) - 285) / 60, color));
      n++;
    }
  }
  tiles.instanceMatrix.needsUpdate = true;
  if (tiles.instanceColor) tiles.instanceColor.needsUpdate = true;
  group.add(tiles);

  const totalArrows = patch.edges.length * K;
  const shaftGeo = new THREE.CylinderGeometry(0.028, 0.028, 1, 6);
  const headGeo = new THREE.ConeGeometry(0.08, 0.18, 8);
  const arrowMat = new THREE.MeshLambertMaterial({ color: 0xf2f0ea });
  const shafts = new THREE.InstancedMesh(shaftGeo, arrowMat, totalArrows);
  const heads = new THREE.InstancedMesh(headGeo, arrowMat, totalArrows);
  const q = new THREE.Quaternion(), upAxis = new THREE.Vector3(0, 1, 0), dir = new THREE.Vector3();
  const pos = new THREE.Vector3(), scl = new THREE.Vector3();

  let ai = 0;
  for (let k = 0; k < K; k++) {
    const y = layerY(k) + 0.13;
    for (const e of patch.edges) {
      const [u, v] = wind(e.x, e.z, k);
      const normal = u * e.nx + v * e.nz;
      const len = Math.abs(normal) * ARROW;
      if (len < 0.05) continue;
      const sgn = normal >= 0 ? 1 : -1;
      dir.set(e.nx * sgn, 0, e.nz * sgn);
      q.setFromUnitVectors(upAxis, dir);

      const shaftLen = Math.max(0.04, len - 0.16);
      pos.set(e.x - dir.x * 0.08, y, e.z - dir.z * 0.08);
      scl.set(1, shaftLen, 1);
      m.compose(pos, q, scl);
      shafts.setMatrixAt(ai, m);

      pos.set(e.x + dir.x * (shaftLen / 2 + 0.01), y, e.z + dir.z * (shaftLen / 2 + 0.01));
      scl.set(1, 1, 1);
      m.compose(pos, q, scl);
      heads.setMatrixAt(ai, m);
      ai++;
    }
  }
  shafts.count = heads.count = ai;
  shafts.instanceMatrix.needsUpdate = true;
  heads.instanceMatrix.needsUpdate = true;
  group.add(shafts, heads);

  const target = new THREE.Vector3(0, 4.25, 0);
  let yaw = -0.55, pitch = 0.32, dist = 24.0;
  let dragging = false, moved = false, lastX = 0, lastY = 0;
  const reducedMotion = matchMedia('(prefers-reduced-motion: reduce)').matches;

  const canvas = renderer.domElement;
  canvas.addEventListener('pointerdown', (e) => {
    dragging = true; moved = false;
    lastX = e.clientX; lastY = e.clientY;
    canvas.setPointerCapture(e.pointerId);
    canvas.style.cursor = 'grabbing';
  });
  canvas.addEventListener('pointermove', (e) => {
    if (!dragging) return;
    const dx = e.clientX - lastX, dy = e.clientY - lastY;
    if (Math.abs(dx) + Math.abs(dy) > 3) moved = true;
    lastX = e.clientX; lastY = e.clientY;
    yaw -= dx * 0.008;
    pitch = Math.max(0.08, Math.min(1.25, pitch + dy * 0.008));
  });
  const endDrag = () => { dragging = false; canvas.style.cursor = 'grab'; };
  canvas.addEventListener('pointerup', endDrag);
  canvas.addEventListener('pointercancel', endDrag);
  canvas.addEventListener('click', (e) => { if (moved) { e.preventDefault(); e.stopPropagation(); } });

  function resize() {
    const w = container.clientWidth || 480, h = container.clientHeight || 300;
    renderer.setSize(w, h, false);
    camera.aspect = w / h;
    dist = Math.max(24.0, 22.0 / Math.min(1.1, camera.aspect));
    camera.updateProjectionMatrix();
  }
  const ro = new ResizeObserver(resize);
  ro.observe(container);
  resize();

  let visible = true;
  const io = new IntersectionObserver((entries) => { visible = entries[0]?.isIntersecting ?? true; });
  io.observe(container);

  let prev = performance.now();
  function animate(now) {
    requestAnimationFrame(animate);
    if (!visible || document.hidden) { prev = now; return; }
    const dt = Math.min(0.05, (now - prev) / 1000);
    prev = now;
    if (!dragging && !reducedMotion) yaw += 0.16 * dt;

    camera.position.set(
      target.x + dist * Math.cos(pitch) * Math.sin(yaw),
      target.y + dist * Math.sin(pitch),
      target.z + dist * Math.cos(pitch) * Math.cos(yaw),
    );
    camera.lookAt(target);
    renderer.render(scene, camera);
  }
  requestAnimationFrame(animate);

  return { canvas };
}
