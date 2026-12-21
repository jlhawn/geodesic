import * as THREE from './three.module.js';

const DEG = Math.PI / 180;
const VW = 256, VH = 128;
const WIND_SCALE = 30, CURR_SCALE = 1.2;
const PARTICLE_COUNT = 2600;

const MODES = {
  space: {
    label: 'Satellite',
    caption: 'Real N = 128 clouds, continents, snow, and sea ice from day 8395',
    climate: (lat, lon) => `climate.html?view=space&projection=sphere&lat=${lat}&lon=${lon}&zoom=250&graticule=off&sun=1&ambient=0.004`,
    particles: null,
  },
  wind: {
    label: 'Surface winds',
    caption: 'Surface wind speed and animated airflow across storm tracks and trades',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=wind&level=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&palette=dusk&graticule=off`,
    particles: 'wind',
  },
  current: {
    label: 'Ocean currents',
    caption: '58-layer ocean surface currents: Gulf Stream, Kuroshio, and ACC',
    climate: (lat, lon) => `climate.html?view=ocean&overlay=current&depth=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&palette=dusk&graticule=off`,
    particles: 'ocean',
  },
  temp: {
    label: 'Temperature',
    caption: 'Global surface temperature with animated surface winds',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=temp&level=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&palette=dusk&graticule=off`,
    particles: 'wind',
  },
};

function createEarthMaterial(sunDir) {
  return new THREE.ShaderMaterial({
    uniforms: {
      uMap: { value: null },
      uClouds: { value: null },
      uSpec: { value: null },
      uSunDir: { value: sunDir.clone() },
      uSpaceMode: { value: 1.0 },
      uCloudShift: { value: 0.0 },
    },
    vertexShader: `
      varying vec2 vUv;
      varying vec3 vWorldNormal;
      varying vec3 vWorldPos;
      void main() {
        vUv = uv;
        vec4 wp = modelMatrix * vec4(position, 1.0);
        vWorldPos = wp.xyz;
        vWorldNormal = normalize(mat3(modelMatrix) * normal);
        gl_Position = projectionMatrix * viewMatrix * wp;
      }
    `,
    fragmentShader: `
      uniform sampler2D uMap;
      uniform sampler2D uClouds;
      uniform sampler2D uSpec;
      uniform vec3 uSunDir;
      uniform float uSpaceMode;
      uniform float uCloudShift;
      varying vec2 vUv;
      varying vec3 vWorldNormal;
      varying vec3 vWorldPos;
      void main() {
        vec3 base = texture2D(uMap, vUv).rgb;
        vec3 N = normalize(vWorldNormal);
        vec3 V = normalize(cameraPosition - vWorldPos);
        if (uSpaceMode < 0.5) {
          float fresnel = pow(1.0 - max(dot(N, V), 0.0), 3.0);
          vec3 col = base * (0.94 + 0.12 * max(dot(N, V), 0.0)) + vec3(0.18, 0.28, 0.42) * fresnel * 0.35;
          gl_FragColor = vec4(col, 1.0);
          return;
        }
        vec3 L = normalize(uSunDir);
        float ndl = dot(N, L);
        float day = smoothstep(-0.14, 0.22, ndl);
        float sunLit = max(ndl, 0.0);
        float sunset = exp(-pow((ndl - 0.04) / 0.14, 2.0));

        vec2 cUv = vec2(fract(vUv.x + uCloudShift - 0.0025), vUv.y);
        float cShadow = texture2D(uClouds, cUv).r;
        float shadow = 1.0 - 0.38 * cShadow * smoothstep(0.0, 0.3, ndl);

        vec3 dayTint = mix(vec3(1.0, 0.72, 0.50), vec3(1.03, 1.01, 0.99), smoothstep(-0.04, 0.32, ndl));
        vec3 nightCol = base * vec3(0.05, 0.075, 0.13);
        vec3 litCol = base * dayTint * (0.14 + 1.08 * pow(sunLit, 0.85)) * shadow;
        vec3 col = mix(nightCol, litCol, day);

        float specMask = texture2D(uSpec, vUv).r;
        vec3 H = normalize(L + V);
        float glint = pow(max(dot(N, H), 0.0), 48.0) * specMask * smoothstep(0.0, 0.25, ndl) * (1.0 - 0.85 * cShadow);
        col += vec3(1.0, 0.92, 0.80) * glint * 0.55;

        float rim = pow(1.0 - max(dot(N, V), 0.0), 3.4);
        vec3 atmoColor = mix(vec3(0.24, 0.55, 1.0), vec3(1.0, 0.48, 0.22), sunset * 0.75);
        col += atmoColor * rim * (0.08 + 0.55 * smoothstep(-0.22, 0.35, ndl));

        gl_FragColor = vec4(col, 1.0);
      }
    `,
  });
}

function createCloudMaterial(sunDir) {
  return new THREE.ShaderMaterial({
    transparent: true,
    depthWrite: false,
    uniforms: {
      uClouds: { value: null },
      uSunDir: { value: sunDir.clone() },
      uShift: { value: 0.0 },
    },
    vertexShader: `
      varying vec2 vUv;
      varying vec3 vWorldNormal;
      void main() {
        vUv = uv;
        vWorldNormal = normalize(mat3(modelMatrix) * normal);
        gl_Position = projectionMatrix * viewMatrix * modelMatrix * vec4(position, 1.0);
      }
    `,
    fragmentShader: `
      uniform sampler2D uClouds;
      uniform vec3 uSunDir;
      uniform float uShift;
      varying vec2 vUv;
      varying vec3 vWorldNormal;
      void main() {
        float a = texture2D(uClouds, vec2(fract(vUv.x + uShift), vUv.y)).r;
        if (a < 0.015) discard;
        vec3 N = normalize(vWorldNormal);
        vec3 L = normalize(uSunDir);
        float ndl = dot(N, L);
        float lit = smoothstep(-0.16, 0.24, ndl);
        float sunset = exp(-pow((ndl - 0.01) / 0.13, 2.0));
        vec3 dayC = mix(vec3(1.0, 0.78, 0.62), vec3(1.0, 1.0, 1.0), smoothstep(-0.02, 0.30, ndl));
        dayC = mix(dayC, vec3(1.0, 0.56, 0.38), sunset * 0.42);
        vec3 nightC = vec3(0.06, 0.085, 0.14);
        vec3 col = mix(nightC, dayC * (0.28 + 0.80 * pow(max(ndl, 0.0), 0.75)), lit);
        gl_FragColor = vec4(col, clamp(a * 1.06, 0.0, 0.96));
      }
    `,
  });
}

function createHaloMaterial(sunDir) {
  return new THREE.ShaderMaterial({
    side: THREE.BackSide,
    transparent: true,
    depthWrite: false,
    blending: THREE.AdditiveBlending,
    uniforms: {
      uSunDir: { value: sunDir.clone() },
      uSpaceMode: { value: 1.0 },
    },
    vertexShader: `
      varying vec3 vWorldNormal;
      varying vec3 vWorldPos;
      void main() {
        vec4 wp = modelMatrix * vec4(position, 1.0);
        vWorldPos = wp.xyz;
        vWorldNormal = normalize(mat3(modelMatrix) * normal);
        gl_Position = projectionMatrix * viewMatrix * wp;
      }
    `,
    fragmentShader: `
      uniform vec3 uSunDir;
      uniform float uSpaceMode;
      varying vec3 vWorldNormal;
      varying vec3 vWorldPos;
      void main() {
        vec3 N = normalize(vWorldNormal);
        vec3 V = normalize(cameraPosition - vWorldPos);
        float viewDot = dot(-N, V);
        float glow = pow(clamp(1.0 - viewDot, 0.0, 1.0), 3.6);
        vec3 L = normalize(uSunDir);
        float ndl = dot(N, L);
        float daySide = mix(0.65, smoothstep(-0.35, 0.45, ndl), uSpaceMode);
        float sunset = exp(-pow((ndl - 0.02) / 0.22, 2.0)) * uSpaceMode;
        vec3 tint = mix(vec3(0.22, 0.54, 1.0), vec3(1.0, 0.48, 0.22), sunset * 0.55);
        gl_FragColor = vec4(tint, glow * 0.62 * (0.14 + 0.86 * daySide));
      }
    `,
  });
}

function createStarfield() {
  const count = 900;
  const pos = new Float32Array(count * 3);
  const col = new Float32Array(count * 3);
  let seed = 4219;
  const rand = () => { seed = (seed * 1664525 + 1013904223) >>> 0; return seed / 4294967296; };
  for (let i = 0; i < count; i++) {
    const u = rand() * 2 - 1, phi = rand() * Math.PI * 2, r = 18 + rand() * 8;
    const s = Math.sqrt(1 - u * u);
    pos[3 * i] = r * s * Math.cos(phi);
    pos[3 * i + 1] = r * u;
    pos[3 * i + 2] = r * s * Math.sin(phi);
    const b = 0.35 + 0.65 * Math.pow(rand(), 2);
    const tint = rand();
    col[3 * i] = b * (tint > 0.75 ? 1.0 : 0.86);
    col[3 * i + 1] = b * 0.92;
    col[3 * i + 2] = b * (tint < 0.35 ? 1.0 : 0.84);
  }
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  geo.setAttribute('color', new THREE.BufferAttribute(col, 3));
  return new THREE.Points(geo, new THREE.PointsMaterial({ size: 0.09, vertexColors: true, transparent: true, opacity: 0.85, depthWrite: false }));
}

function createParticles(globeGroup) {
  const lat = new Float32Array(PARTICLE_COUNT);
  const lon = new Float32Array(PARTICLE_COUNT);
  const age = new Float32Array(PARTICLE_COUNT);
  const maxAge = new Float32Array(PARTICLE_COUNT);
  const positions = new Float32Array(PARTICLE_COUNT * 6);
  const colors = new Float32Array(PARTICLE_COUNT * 6);

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  geo.setAttribute('color', new THREE.BufferAttribute(colors, 3));
  const mat = new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: 0.9, blending: THREE.AdditiveBlending, depthWrite: false });
  const mesh = new THREE.LineSegments(geo, mat);
  mesh.visible = false;
  globeGroup.add(mesh);

  let vecData = null;
  let kind = null;

  function sample(la, lo, out) {
    if (!vecData) { out[0] = 0; out[1] = 0; return; }
    const u = ((lo + Math.PI) / (2 * Math.PI)) % 1;
    const fx = (u < 0 ? u + 1 : u) * VW - 0.5;
    const fy = ((Math.PI / 2 - la) / Math.PI) * VH - 0.5;
    const x0 = ((Math.floor(fx) % VW) + VW) % VW;
    const x1 = (x0 + 1) % VW;
    const y0 = Math.max(0, Math.min(VH - 1, Math.floor(fy)));
    const y1 = Math.max(0, Math.min(VH - 1, y0 + 1));
    const tx = fx - Math.floor(fx), ty = Math.max(0, Math.min(1, fy - Math.floor(fy)));
    const off = kind === 'ocean' ? 2 : 0;
    const scale = (kind === 'ocean' ? CURR_SCALE : WIND_SCALE) / 127;
    const i00 = 4 * (y0 * VW + x0) + off;
    const i10 = 4 * (y0 * VW + x1) + off;
    const i01 = 4 * (y1 * VW + x0) + off;
    const i11 = 4 * (y1 * VW + x1) + off;
    const u0 = vecData[i00] + tx * (vecData[i10] - vecData[i00]);
    const u1 = vecData[i01] + tx * (vecData[i11] - vecData[i01]);
    const v0 = vecData[i00 + 1] + tx * (vecData[i10 + 1] - vecData[i00 + 1]);
    const v1 = vecData[i01 + 1] + tx * (vecData[i11 + 1] - vecData[i01 + 1]);
    out[0] = (u0 + ty * (u1 - u0)) * scale;
    out[1] = (v0 + ty * (v1 - v0)) * scale;
  }

  function toSphere(la, lo, r, out, idx) {
    const phi = lo + Math.PI;
    const theta = Math.PI / 2 - la;
    const st = Math.sin(theta);
    out[idx] = -r * Math.cos(phi) * st;
    out[idx + 1] = r * Math.cos(theta);
    out[idx + 2] = r * Math.sin(phi) * st;
  }

  const tmp = [0, 0];
  function respawn(i, randomAge = false) {
    for (let tries = 0; tries < 10; tries++) {
      const la = Math.asin(Math.random() * 1.94 - 0.97);
      const lo = Math.random() * 2 * Math.PI - Math.PI;
      if (kind === 'ocean' && vecData) {
        sample(la, lo, tmp);
        if (Math.hypot(tmp[0], tmp[1]) < 0.025) continue;
      }
      lat[i] = la; lon[i] = lo;
      break;
    }
    maxAge[i] = 1.6 + Math.random() * 2.2;
    age[i] = randomAge ? Math.random() * maxAge[i] : 0;
  }

  for (let i = 0; i < PARTICLE_COUNT; i++) respawn(i, true);

  return {
    setData(bytes) {
      vecData = new Int8Array(bytes);
      for (let i = 0; i < PARTICLE_COUNT; i++) respawn(i, true);
    },
    setKind(next) {
      const changed = next !== kind;
      kind = next;
      mesh.visible = Boolean(next);
      if (changed && next) for (let i = 0; i < PARTICLE_COUNT; i++) respawn(i, true);
    },
    step(dt) {
      if (!kind || !vecData) return;
      const advect = kind === 'ocean' ? 0.14 : 0.0085;
      const trailScale = kind === 'ocean' ? 0.06 : 0.0036;
      const normMax = kind === 'ocean' ? 0.65 : 18;
      const R = 1.006;

      for (let i = 0; i < PARTICLE_COUNT; i++) {
        age[i] += dt;
        sample(lat[i], lon[i], tmp);
        const u = tmp[0], v = tmp[1];
        const spd = Math.hypot(u, v);
        if (age[i] >= maxAge[i] || spd < (kind === 'ocean' ? 0.015 : 0.25)) {
          respawn(i, false);
          sample(lat[i], lon[i], tmp);
        }
        const uu = tmp[0], vv = tmp[1], s2 = Math.hypot(uu, vv);
        const clat = Math.max(0.18, Math.cos(lat[i]));
        const dLon = (uu / clat) * advect * dt;
        const dLat = vv * advect * dt;
        const prevLat = lat[i], prevLon = lon[i];
        lat[i] = Math.max(-1.46, Math.min(1.46, lat[i] + dLat));
        lon[i] = ((lon[i] + dLon + 3 * Math.PI) % (2 * Math.PI)) - Math.PI;

        const tailLat = Math.max(-1.46, Math.min(1.46, prevLat - vv * trailScale));
        const tailLon = prevLon - (uu / clat) * trailScale;

        const p6 = 6 * i;
        toSphere(tailLat, tailLon, R, positions, p6);
        toSphere(lat[i], lon[i], R, positions, p6 + 3);

        const life = Math.sin((age[i] / maxAge[i]) * Math.PI);
        const bright = Math.min(1, 0.25 + 0.85 * (s2 / normMax)) * life;
        colors[p6] = bright * 0.18;
        colors[p6 + 1] = bright * 0.22;
        colors[p6 + 2] = bright * 0.28;
        colors[p6 + 3] = bright;
        colors[p6 + 4] = bright * 0.97;
        colors[p6 + 5] = bright * 0.90;
      }
      geo.attributes.position.needsUpdate = true;
      geo.attributes.color.needsUpdate = true;
    },
  };
}

export function mountHeroGlobe(container, { onModeChange } = {}) {
  let renderer;
  try {
    renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, powerPreference: 'high-performance' });
  } catch {
    return null;
  }

  renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  renderer.domElement.style.cssText = 'display:block;width:100%;height:100%;cursor:grab;';
  container.replaceChildren(renderer.domElement);

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(34, 1, 0.1, 100);
  camera.position.set(0, 0, 3.65);

  const sunDir = new THREE.Vector3(0.88, 0.18, 0.44).normalize();
  const stars = createStarfield();
  scene.add(stars);

  const globeGroup = new THREE.Group();
  scene.add(globeGroup);

  const earthMat = createEarthMaterial(sunDir);
  const earth = new THREE.Mesh(new THREE.SphereGeometry(1, 96, 64), earthMat);
  globeGroup.add(earth);

  const cloudMat = createCloudMaterial(sunDir);
  const clouds = new THREE.Mesh(new THREE.SphereGeometry(1.009, 80, 56), cloudMat);
  globeGroup.add(clouds);

  const haloMat = createHaloMaterial(sunDir);
  const halo = new THREE.Mesh(new THREE.SphereGeometry(1.052, 64, 48), haloMat);
  globeGroup.add(halo);

  const particles = createParticles(globeGroup);

  const loader = new THREE.TextureLoader();
  const textures = {};
  function loadTex(key, url, linear = false) {
    if (textures[key]) return Promise.resolve(textures[key]);
    return new Promise((resolve) => {
      loader.load(url, (tex) => {
        tex.wrapS = THREE.RepeatWrapping;
        tex.wrapT = THREE.ClampToEdgeWrapping;
        tex.colorSpace = linear ? THREE.NoColorSpace : THREE.SRGBColorSpace;
        tex.anisotropy = Math.min(8, renderer.capabilities.getMaxAnisotropy());
        textures[key] = tex;
        resolve(tex);
      });
    });
  }

  let mode = 'space';
  let vectorsLoaded = false;
  function ensureVectors() {
    if (vectorsLoaded) return;
    vectorsLoaded = true;
    fetch('screenshots/hero/vectors.bin')
      .then((r) => (r.ok ? r.arrayBuffer() : null))
      .then((buf) => { if (buf) particles.setData(buf); })
      .catch(() => {});
  }

  Promise.all([
    loadTex('surface', 'screenshots/hero/surface.jpg'),
    loadTex('clouds', 'screenshots/hero/clouds.jpg', true),
    loadTex('spec', 'screenshots/hero/spec.png', true),
  ]).then(([surf, cld, sp]) => {
    earthMat.uniforms.uMap.value = surf;
    earthMat.uniforms.uClouds.value = cld;
    earthMat.uniforms.uSpec.value = sp;
    cloudMat.uniforms.uClouds.value = cld;
  });

  function setMode(next) {
    if (!MODES[next]) return;
    mode = next;
    const isSpace = mode === 'space';
    earthMat.uniforms.uSpaceMode.value = isSpace ? 1.0 : 0.0;
    haloMat.uniforms.uSpaceMode.value = isSpace ? 1.0 : 0.0;
    clouds.visible = isSpace;
    const mapKey = isSpace ? 'surface' : mode;
    loadTex(mapKey, `screenshots/hero/${mapKey}.jpg`).then((tex) => {
      if ((mode === 'space' ? 'surface' : mode) === mapKey) earthMat.uniforms.uMap.value = tex;
    });
    if (MODES[mode].particles) {
      ensureVectors();
      particles.setKind(MODES[mode].particles);
    } else {
      particles.setKind(null);
    }
    onModeChange?.(mode, MODES[mode]);
  }

  let yaw = -0.75;
  let pitch = 0.24;
  let velYaw = 0, velPitch = 0;
  let dragging = false, lastX = 0, lastY = 0;
  let userInteracted = false;
  const reducedMotion = matchMedia('(prefers-reduced-motion: reduce)').matches;

  const canvas = renderer.domElement;
  canvas.addEventListener('pointerdown', (e) => {
    dragging = true;
    userInteracted = true;
    lastX = e.clientX; lastY = e.clientY;
    velYaw = 0; velPitch = 0;
    canvas.setPointerCapture(e.pointerId);
    canvas.style.cursor = 'grabbing';
  });
  canvas.addEventListener('pointermove', (e) => {
    if (!dragging) return;
    const dx = e.clientX - lastX, dy = e.clientY - lastY;
    lastX = e.clientX; lastY = e.clientY;
    const scale = 0.0055;
    velYaw = dx * scale;
    velPitch = dy * scale;
    yaw += velYaw;
    pitch = Math.max(-1.25, Math.min(1.25, pitch + velPitch));
  });
  const endDrag = () => { dragging = false; canvas.style.cursor = 'grab'; };
  canvas.addEventListener('pointerup', endDrag);
  canvas.addEventListener('pointercancel', endDrag);

  function resize() {
    const w = container.clientWidth || 640, h = container.clientHeight || 420;
    renderer.setSize(w, h, false);
    camera.aspect = w / h;
    camera.position.z = Math.max(4.15, 3.95 / camera.aspect);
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

    if (!dragging) {
      yaw += velYaw;
      pitch = Math.max(-1.25, Math.min(1.25, pitch + velPitch));
      velYaw *= Math.pow(0.06, dt);
      velPitch *= Math.pow(0.06, dt);
      if (!reducedMotion) {
        yaw += (userInteracted ? 0.045 : 0.075) * dt;
      }
    }

    globeGroup.rotation.set(pitch, yaw, 0, 'XYZ');
    stars.rotation.y = yaw * 0.15;

    if (!reducedMotion && mode === 'space') {
      const shift = (earthMat.uniforms.uCloudShift.value + dt * 0.0022) % 1;
      earthMat.uniforms.uCloudShift.value = shift;
      cloudMat.uniforms.uShift.value = shift;
    }
    if (!reducedMotion) particles.step(dt);

    renderer.render(scene, camera);
  }
  requestAnimationFrame(animate);

  function currentLatLon() {
    const lat = Math.round(pitch / DEG);
    let lon = Math.round((-yaw - Math.PI / 2) / DEG);
    lon = ((((lon + 180) % 360) + 360) % 360) - 180;
    return { lat, lon };
  }

  return {
    setMode,
    modes: MODES,
    climateUrl() {
      const { lat, lon } = currentLatLon();
      return MODES[mode].climate(lat, lon);
    },
  };
}
