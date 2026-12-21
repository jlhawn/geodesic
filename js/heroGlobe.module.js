import * as THREE from './three.module.js';

const DEG = Math.PI / 180;
const VW = 256, VH = 128;
const WIND_SCALE = 30, CURR_SCALE = 1.2;
const PARTICLE_COUNT = 8000;

const EARTH_RADIUS = 6.371e6, METRE = 1 / EARTH_RADIUS;
const SCALE_HEIGHT = 8000 * METRE, AEROSOL_HEIGHT = 1500 * METRE;
const OZONE_LOW = 1 + 15000 * METRE, OZONE_HIGH = 1 + 35000 * METRE;
const RAYLEIGH = [0.06, 0.12, 0.29], AEROSOL = [0.05, 0.06, 0.07], OZONE = [0.035, 0.025, 0.003];
const CLOUD_ROUGHNESS = 0.2, CLOUD_TINT = 2.5, DAY_START = 0.05, DAY_FULL = 0.175, NIGHT_DEEP = -0.35;
const CAMERA_TOE = 0.08, TOE_SATURATION = 0.5;
const SUNSET_START = 0.08, SUNSET_ORANGE = 0.08, SUNSET_PINK = 0.1, SUNSET_PURPLE = 0.12, SUNSET_DIM = 0.3, SUNSET_GONE = -0.1;
const GLOW_PIXELS = 0.6, GLOW_LARGEST = 1 / 60, GLOW_CUT = 8, DAY_RIM_HEIGHT = 0.005, DAY_RIM_CUT = 6;
const GLOW_SHELL = 1 + GLOW_CUT * GLOW_LARGEST;

const glsl = (x) => { const s = Number(x).toPrecision(9); return /[.e]/.test(s) ? s : `${s}.0`; };
const glslVec3 = (v) => `vec3(${v.map(glsl).join(', ')})`;

const ATMOSPHERE_GLSL = `
const float SCALE_HEIGHT = ${glsl(SCALE_HEIGHT)};
const float AEROSOL_HEIGHT = ${glsl(AEROSOL_HEIGHT)};
const float OZONE_LOW = ${glsl(OZONE_LOW)};
const float OZONE_HIGH = ${glsl(OZONE_HIGH)};
const float METRE = ${glsl(METRE)};
const float CLOUD_ROUGHNESS = ${glsl(CLOUD_ROUGHNESS)};
const float CLOUD_TINT = ${glsl(CLOUD_TINT)};
const float CAMERA_TOE = ${glsl(CAMERA_TOE)};
const float TOE_SATURATION = ${glsl(TOE_SATURATION)};
const float AIR_NODES = 6.0;
const vec3 RAYLEIGH = ${glslVec3(RAYLEIGH)};
const vec3 AEROSOL = ${glslVec3(AEROSOL)};
const vec3 OZONE = ${glslVec3(OZONE)};
const vec3 BRIGHTNESS = vec3(0.2126, 0.7152, 0.0722);
const float AEROSOL_ALBEDO = 0.9, AEROSOL_FORWARD = 0.65;

float chapman(float x, float mu) { return 1.0 / (0.65 * mu + sqrt(0.1225 * mu * mu + 0.6366 / x)); }

float grazingColumn(float r, float mu, float h, float curve) {
  if (mu >= 0.0) return exp((1.0 - r) / h) * chapman(curve * r / h, mu);
  float rt = r * sqrt(1.0 - mu * mu);
  if (rt < 1.0) return -1.0;
  return 2.0 * exp((1.0 - rt) / h) * chapman(curve * rt / h, 0.0) - exp((1.0 - r) / h) * chapman(curve * r / h, -mu);
}
float slantColumn(float r, float mu, float h) { return grazingColumn(r, mu, h, 1.0); }

float ozonePath(float r, float mu) {
  float p2 = r * r * (1.0 - mu * mu);
  float top = sqrt(max(OZONE_HIGH * OZONE_HIGH - p2, 0.0)), bottom = sqrt(max(OZONE_LOW * OZONE_LOW - p2, 0.0));
  float s = r > OZONE_HIGH ? (mu < 0.0 ? 2.0 * (top - bottom) : 0.0)
    : r < OZONE_LOW ? top - bottom
    : top - r * mu - (mu < 0.0 ? 2.0 * bottom : 0.0);
  return max(s, 0.0) / (OZONE_HIGH - OZONE_LOW);
}

vec3 pathDepth(float r, float mu, float curve) {
  float air = grazingColumn(r, mu, SCALE_HEIGHT, curve);
  if (air < 0.0) return vec3(1.0e4);
  return RAYLEIGH * air + AEROSOL * max(grazingColumn(r, mu, AEROSOL_HEIGHT, curve), 0.0) + OZONE * ozonePath(r, mu);
}
vec3 sunDepth(float r, float mu) { return pathDepth(r, mu, 1.0); }
vec3 beamDepth(float r, float mu) { return pathDepth(r, mu, 1.0); }

vec3 zenithDepth(float r) {
  return RAYLEIGH * exp((1.0 - r) / SCALE_HEIGHT) + AEROSOL * exp((1.0 - r) / AEROSOL_HEIGHT) + OZONE * ozonePath(r, 1.0);
}
vec3 sunColour(float r, float mu) { return exp(zenithDepth(r) - beamDepth(r, mu)); }

float lambertSoft(float c, float sigma) {
  float s = 0.576 * sigma;
  return s > 0.0 ? max(c, 0.0) + s * log(1.0 + exp(-abs(c) / s)) : max(c, 0.0);
}

vec3 skyLight(float r, float mu) {
  float rb = mu < 0.0 ? max(r, inversesqrt(max(1.0 - mu * mu, 1.0e-6))) : r;
  float hb = (rb - 1.0) / SCALE_HEIGHT;
  if (hb > 12.0) return vec3(0.0);
  float hr = (r - 1.0) / SCALE_HEIGHT, ar = (r - 1.0) / AEROSOL_HEIGHT;
  const float NODE_H[4] = float[4](0.2, 0.7, 1.6, 3.5);
  const float NODE_W[4] = float[4](0.4, 0.6, 1.2, 2.6);
  vec3 sum = vec3(0.0);
  for (int k = 0; k < 4; k++) {
    float hk = hb + NODE_H[k], rk = 1.0 + hk * SCALE_HEIGHT;
    vec3 beam = exp(-beamDepth(rk, mu));
    vec3 slab = RAYLEIGH * exp(-hk) * NODE_W[k];
    vec3 below = RAYLEIGH * max(exp(-hr) - exp(-hk), 0.0) + AEROSOL * max(exp(-ar) - exp(-hk * SCALE_HEIGHT / AEROSOL_HEIGHT), 0.0);
    sum += beam * slab * exp(-1.66 * below);
  }
  return 0.5 * sum;
}

vec3 illumination(float r, float mu, float facet, float roughness, float unblocked, float tint) {
  vec3 zenith = zenithDepth(r), overhead = exp(-zenith);
  vec3 colour = exp(zenith - beamDepth(r, mu));
  vec3 deeper = pow(colour, vec3(tint));
  colour = deeper * dot(colour, BRIGHTNESS) / max(dot(deeper, BRIGHTNESS), 1.0e-12);
  vec3 beam = overhead * colour * lambertSoft(facet, roughness) * unblocked;
  return (beam + skyLight(r, mu)) / (overhead + skyLight(r, 1.0));
}

vec3 airAlong(vec3 o, vec3 d, vec3 sun, float nodes, bool back, out vec3 depth) {
  float r0 = length(o), mud = max(dot(o, d) / r0, 0.0), b = r0 * mud;
  float column = exp((1.0 - r0) / SCALE_HEIGHT) * chapman(r0 / SCALE_HEIGHT, mud);
  float aerosol0 = max(slantColumn(r0, mud, AEROSOL_HEIGHT), 0.0), ozone0 = ozonePath(r0, mud);
  vec3 total = RAYLEIGH * column;
  depth = total + AEROSOL * aerosol0 + OZONE * ozone0;
  float cosT = dot(d, sun);
  vec3 light = vec3(0.0), glow = vec3(0.0);
  for (int k = 0; k < 8; k++) {
    if (float(k) >= nodes) break;
    float rk = r0 - SCALE_HEIGHT * log(1.0 - (float(k) + 0.5) / nodes);
    vec3 p = o + (sqrt(max(b * b + rk * rk - r0 * r0, 0.0)) - b) * d;
    float r = length(p);
    vec3 up = p / r;
    float mk = dot(up, d);
    float a = max(slantColumn(r, mk, AEROSOL_HEIGHT), 0.0), oz = ozonePath(r, mk);
    vec3 view = back ? AEROSOL * max(aerosol0 - a, 0.0) + OZONE * max(ozone0 - oz, 0.0) : AEROSOL * a + OZONE * oz;
    vec3 lo = total * (float(k) / nodes), hi = total * ((float(k) + 1.0) / nodes);
    vec3 share = back ? exp(-lo) - exp(-hi) : exp(hi - total) - exp(lo - total);
    vec3 lit = exp(-sunDepth(r, dot(up, sun)) - view) * share;
    light += lit;
    glow += lit * (AEROSOL / AEROSOL_HEIGHT * exp((1.0 - r) / AEROSOL_HEIGHT)) / (RAYLEIGH / SCALE_HEIGHT * exp((1.0 - r) / SCALE_HEIGHT));
  }
  float g = AEROSOL_FORWARD, lobe = 0.25 * (1.0 - g * g) / pow(1.0 + g * g - 2.0 * g * cosT, 1.5);
  return 0.1875 * (1.0 + cosT * cosT) * light + AEROSOL_ALBEDO * lobe * glow;
}

vec3 limbLight(vec3 t, vec3 v, vec3 sun) {
  vec3 nearDepth, farDepth;
  vec3 near = airAlong(t, -v, sun, 4.0, false, nearDepth);
  vec3 far = airAlong(t, v, sun, 4.0, true, farDepth);
  return near + exp(-nearDepth) * far;
}

vec3 bakedAir(float r) { return 0.1875 * (1.0 - exp(-2.0 * RAYLEIGH * exp((1.0 - r) / SCALE_HEIGHT))); }

vec3 viewLoss(float r, float muv) {
  float air = exp((1.0 - r) / SCALE_HEIGHT) * (chapman(r / SCALE_HEIGHT, muv) - chapman(r / SCALE_HEIGHT, 1.0));
  float aerosol = exp((1.0 - r) / AEROSOL_HEIGHT) * (chapman(r / AEROSOL_HEIGHT, muv) - chapman(r / AEROSOL_HEIGHT, 1.0));
  return 0.5 * (1.0 + exp(-RAYLEIGH * air)) * exp(-AEROSOL * aerosol - OZONE * (ozonePath(r, muv) - ozonePath(r, 1.0)));
}

const vec3 DAY_SKY = vec3(0.1, 0.14, 0.2);
const vec3 DAY_AIR = vec3(0.45, 0.65, 1.0);
const vec3 DAY_RIM = vec3(0.1, 0.3, 1.0);
float daylight(float mu) { return smoothstep(${glsl(DAY_START)}, ${glsl(DAY_FULL)}, mu); }
const vec3 SET_ORANGE = vec3(1.0, 0.45, 0.12), SET_PINK = vec3(1.0, 0.35, 0.55), SET_PURPLE = vec3(0.45, 0.2, 0.75);
float limbTail(float mu) { return smoothstep(${glsl(SUNSET_GONE)}, 0.0, mu); }
float limbFade(float mu) { return mix(${glsl(SUNSET_DIM)} * smoothstep(${glsl(SUNSET_GONE)}, ${glsl(DAY_START)}, mu), 1.0, daylight(mu)); }
vec3 limbHue(float mu) {
  float down = max(${glsl(SUNSET_START)} - mu, 0.0);
  vec3 hue = mix(DAY_RIM, SET_ORANGE, smoothstep(0.0, ${glsl(SUNSET_ORANGE)}, down));
  hue = mix(hue, SET_PINK, smoothstep(${glsl(SUNSET_ORANGE)}, ${glsl(SUNSET_PINK)}, down));
  return mix(hue, SET_PURPLE, smoothstep(${glsl(SUNSET_PINK)}, ${glsl(SUNSET_PURPLE)}, down));
}
vec3 dayBeam(float mu) {
  float sunHeight = max(mu, 0.0);
  float low = min(sunHeight, 0.5);
  float airMass = 1.0 / (sunHeight + low * (1.0 - 2.0 * low) * (1.0 - 2.0 * low) + 0.025);
  return exp(-RAYLEIGH * (airMass - 1.0));
}
vec3 srgbToLinear(vec3 c) {
  return mix(c / 12.92, pow((c + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), c));
}
`;

const MODES = {
  space: {
    label: 'Satellite',
    caption: 'Real N = 128 clouds, continents, snow, and sea ice from day 8395',
    climate: (lat, lon) => `climate.html?view=space&projection=sphere&lat=${lat}&lon=${lon}&zoom=250&graticule=off&sun=1&ambient=0.004`,
    particles: null,
    coast: 0,
  },
  wind: {
    label: 'Surface winds',
    caption: 'Surface wind speed and animated airflow across storm tracks and trades',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=wind&level=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&palette=dusk&graticule=off`,
    particles: 'wind',
    coast: 1,
  },
  current: {
    label: 'Ocean currents',
    caption: '58-layer ocean surface currents: Gulf Stream, Kuroshio, and ACC',
    climate: (lat, lon) => `climate.html?view=ocean&overlay=current&depth=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&palette=dusk&graticule=off`,
    particles: 'ocean',
    coast: 0,
  },
  temp: {
    label: 'Temperature',
    caption: 'Global surface temperature with animated surface winds',
    climate: (lat, lon) => `climate.html?view=atmosphere&overlay=temp&level=surface&animate=particles&projection=sphere&lat=${lat}&lon=${lon}&zoom=260&palette=dusk&graticule=off`,
    particles: 'wind',
    coast: 1,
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
      uCoast: { value: 0.0 },
      uCloudShift: { value: 0.0 },
      uAmbient: { value: 0.004 },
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
      uniform float uCoast;
      uniform float uCloudShift;
      uniform float uAmbient;
      varying vec2 vUv;
      varying vec3 vWorldNormal;
      varying vec3 vWorldPos;
      ${ATMOSPHERE_GLSL}
      void main() {
        vec3 mapSrgb = texture2D(uMap, vUv).rgb;
        if (uSpaceMode < 0.5) {
          vec3 col = srgbToLinear(mapSrgb);
          if (uCoast > 0.5) {
            vec2 px = vec2(1.0 / 1024.0, 1.0 / 512.0);
            float c0 = texture2D(uSpec, vUv).r;
            float cx = abs(texture2D(uSpec, vec2(fract(vUv.x + px.x), vUv.y)).r - c0);
            float cy = abs(texture2D(uSpec, vec2(vUv.x, clamp(vUv.y + px.y, 0.0, 1.0))).r - c0);
            float edge = smoothstep(0.18, 0.55, max(cx, cy));
            col = mix(col, vec3(0.75), edge * 0.45);
          }
          gl_FragColor = vec4(col, 1.0);
          #include <colorspace_fragment>
          return;
        }

        vec3 n = normalize(vWorldNormal);
        vec3 toCamera = normalize(cameraPosition - vWorldPos);
        vec3 sun = normalize(uSunDir);
        float mu = dot(n, sun);

        vec2 cloudUv = vec2(fract(vUv.x + uCloudShift), vUv.y);
        float cloud = clamp(texture2D(uClouds, cloudUv).r, 0.0, 1.0);
        float shadowSample = texture2D(uClouds, vec2(fract(vUv.x + uCloudShift - 0.0022), vUv.y)).r;
        float groundUnblocked = 1.0 - 0.35 * shadowSample * (1.0 - cloud);
        float specMask = texture2D(uSpec, vUv).r;

        vec3 surfLin = srgbToLinear(mapSrgb);
        vec3 baseColor = mix(surfLin, vec3(0.95), cloud);

        vec3 halfway = normalize(sun + toCamera);
        float glint = pow(max(0.0, dot(n, halfway)), 90.0) * specMask * (1.0 - cloud) * smoothstep(0.0, 0.025, mu) * groundUnblocked;

        float ground = 1.0;
        float top = 1.0 + 7000.0 * METRE;
        float day = daylight(mu);
        vec3 lit = baseColor * uAmbient;

        if (day < 1.0 && mu > ${glsl(NIGHT_DEEP)}) {
          vec3 light = mix(
            illumination(ground, mu, mu, 0.0, groundUnblocked, 1.0),
            illumination(top, mu, mu, CLOUD_ROUGHNESS, 1.0, CLOUD_TINT),
            cloud
          );
          float visible = mix(ground, top, cloud);
          vec3 airDepth;
          vec3 haze = max(airAlong(visible * n, toCamera, sun, AIR_NODES, false, airDepth) - light * bakedAir(visible), 0.0);
          lit = baseColor * (uAmbient + light * viewLoss(visible, max(dot(n, toCamera), 0.0)))
            + (0.9 * glint * sunColour(ground, mu) + haze);
        }
        if (day > 0.0) {
          vec3 beam = dayBeam(mu);
          float diffuse = mix(max(0.0, mu) * groundUnblocked, max(0.0, mu), cloud);
          float slant = pow(1.0 - max(0.0, dot(n, toCamera)), 2.0);
          vec3 dayLit = baseColor * (uAmbient + diffuse * beam + DAY_SKY) + (0.9 * glint * beam + 0.45 * slant * DAY_AIR);
          lit = mix(lit, dayLit, day);
        }

        vec3 sunlit = max(lit - baseColor * uAmbient, 0.0);
        float luma = dot(sunlit, BRIGHTNESS);
        vec3 toed = mix(sunlit * (luma / (luma + CAMERA_TOE)), sunlit * sunlit / (sunlit + CAMERA_TOE), TOE_SATURATION);
        lit = baseColor * uAmbient + toed;

        gl_FragColor = vec4(lit, 1.0);
        #include <colorspace_fragment>
      }
    `,
  });
}

function createGlowMaterial(sunDir) {
  return new THREE.ShaderMaterial({
    side: THREE.BackSide,
    transparent: true,
    depthWrite: false,
    blending: THREE.AdditiveBlending,
    uniforms: {
      uSunDir: { value: sunDir.clone() },
      uScaleHeight: { value: SCALE_HEIGHT },
      uRimHeight: { value: DAY_RIM_HEIGHT },
    },
    vertexShader: `
      varying vec3 vWorld;
      void main() {
        vWorld = (modelMatrix * vec4(position, 1.0)).xyz;
        gl_Position = projectionMatrix * viewMatrix * vec4(vWorld, 1.0);
      }
    `,
    fragmentShader: `
      uniform vec3 uSunDir;
      uniform float uScaleHeight;
      uniform float uRimHeight;
      varying vec3 vWorld;
      ${ATMOSPHERE_GLSL}
      void main() {
        vec3 ray = normalize(vWorld - cameraPosition);
        vec3 closest = vWorld - dot(vWorld, ray) * ray;
        if (dot(closest - cameraPosition, ray) < 0.0) closest = cameraPosition;
        float b = length(closest);
        float h = max(b - 1.0, 0.0) / uScaleHeight, hRim = max(b - 1.0, 0.0) / uRimHeight;
        if (h > ${glsl(GLOW_CUT)} && hRim > ${glsl(DAY_RIM_CUT)}) discard;
        vec3 sun = normalize(uSunDir);
        float mu = dot(closest / b, sun);
        float twilight = (1.0 - daylight(mu)) * smoothstep(-0.2, 0.6, dot(ray, sun));
        vec3 light = vec3(0.0);
        if (twilight > 0.0 && h < ${glsl(GLOW_CUT)}) {
          vec3 up = closest / b;
          light = limbLight(up * (1.0 + h * SCALE_HEIGHT), ray, sun);
          float far = smoothstep(1.0, 3.0, uScaleHeight / SCALE_HEIGHT);
          if (far > 0.0) {
            vec3 whole = (0.3 * limbLight(up * (1.0 + 0.15 * SCALE_HEIGHT), ray, sun) + 0.5 * limbLight(up * (1.0 + 0.55 * SCALE_HEIGHT), ray, sun)
              + 1.2 * limbLight(up * (1.0 + 1.4 * SCALE_HEIGHT), ray, sun) + 3.0 * limbLight(up * (1.0 + 3.5 * SCALE_HEIGHT), ray, sun)) / ${glsl(GLOW_CUT)};
            light = mix(light, whole * ${glsl(GLOW_CUT / 1.5)} * exp(-h / 1.5) / (1.0 - exp(${glsl(-GLOW_CUT / 1.5)})), far);
          }
          light *= (1.0 - smoothstep(${glsl(GLOW_CUT - 2)}, ${glsl(GLOW_CUT)}, h)) * limbTail(mu) * twilight;
        }
        vec3 rim = 1.2 * max(exp(-hRim) - exp(-${glsl(DAY_RIM_CUT)}), 0.0) / (1.0 - exp(-${glsl(DAY_RIM_CUT)})) * limbFade(mu) * limbHue(mu);
        light += rim * (1.0 - twilight * clamp(dot(light, BRIGHTNESS) / max(dot(rim, BRIGHTNESS), 1.0e-6), 0.0, 1.0));
        gl_FragColor = vec4(light, 1.0);
        #include <colorspace_fragment>
      }
    `,
  });
}

function createStarfield() {
  let seed = 7;
  const rand = () => {
    seed |= 0; seed = (seed + 0x6D2B79F5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  const gaussian = () => Math.sqrt(-2 * Math.log(Math.max(1e-7, 1 - rand()))) * Math.cos(2 * Math.PI * rand());
  const positions = [], colors = [], sizes = [];
  const R = 30;
  const put = (x, y, z, brightness, warmth, size) => {
    positions.push(R * x, R * y, R * z);
    colors.push(brightness * (1 + 0.25 * warmth), brightness * (1 + 0.05 * warmth), brightness * (1 - 0.3 * warmth));
    sizes.push(size);
  };
  for (let n = 0; n < 2400; n++) {
    const z = 2 * rand() - 1, phi = 2 * Math.PI * rand(), r = Math.sqrt(1 - z * z);
    const b = 0.22 + 0.78 * (rand() ** 3);
    put(r * Math.cos(phi), r * Math.sin(phi), z, b, 2 * rand() - 1, 1 + 2.6 * b * b);
  }
  const tilt = 62 * DEG, cosT = Math.cos(tilt), sinT = Math.sin(tilt);
  for (let n = 0; n < 4500; n++) {
    const along = 2 * Math.PI * rand(), off = 0.14 * gaussian();
    const x = Math.cos(off) * Math.cos(along), y = Math.cos(off) * Math.sin(along), z = Math.sin(off);
    put(x, y * cosT - z * sinT, y * sinT + z * cosT, 0.12 + 0.16 * rand(), 0.5 * rand(), 1 + rand());
  }
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('color', new THREE.Float32BufferAttribute(colors, 3));
  geo.setAttribute('size', new THREE.Float32BufferAttribute(sizes, 1));
  const mat = new THREE.ShaderMaterial({
    vertexColors: true,
    transparent: true,
    depthWrite: false,
    blending: THREE.AdditiveBlending,
    uniforms: { uDpr: { value: Math.min(devicePixelRatio || 1, 2) } },
    vertexShader: `
      attribute float size;
      uniform float uDpr;
      varying vec3 vColor;
      void main() {
        vColor = color;
        gl_PointSize = size * uDpr * 0.65;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
      }
    `,
    fragmentShader: `
      varying vec3 vColor;
      void main() {
        float r = 2.0 * length(gl_PointCoord - 0.5);
        float a = smoothstep(1.0, 0.2, r);
        gl_FragColor = vec4(vColor * a, a);
      }
    `,
  });
  const pts = new THREE.Points(geo, mat);
  pts.frustumCulled = false;
  return pts;
}

function createParticles(globeGroup) {
  const lat = new Float32Array(PARTICLE_COUNT);
  const lon = new Float32Array(PARTICLE_COUNT);
  const age = new Float32Array(PARTICLE_COUNT);
  const maxAge = new Float32Array(PARTICLE_COUNT);
  const dying = new Float32Array(PARTICLE_COUNT);
  const positions = new Float32Array(PARTICLE_COUNT * 3);
  const alphas = new Float32Array(PARTICLE_COUNT);

  const BINS_X = 64, BINS_Y = 32;
  const binCounts = new Uint16Array(BINS_X * BINS_Y);

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  geo.setAttribute('aAlpha', new THREE.BufferAttribute(alphas, 1));
  const mat = new THREE.ShaderMaterial({
    transparent: true,
    depthWrite: false,
    depthTest: true,
    uniforms: { uSize: { value: 1.55 * Math.min(devicePixelRatio || 1, 2) } },
    vertexShader: `
      attribute float aAlpha;
      uniform float uSize;
      varying float vAlpha;
      void main() {
        vAlpha = aAlpha;
        gl_PointSize = uSize;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
      }
    `,
    fragmentShader: `
      varying float vAlpha;
      void main() {
        if (vAlpha <= 0.004) discard;
        gl_FragColor = vec4(1.0, 1.0, 1.0, vAlpha * 0.62);
      }
    `,
  });
  const points = new THREE.Points(geo, mat);
  points.visible = false;
  globeGroup.add(points);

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
    let placed = false;
    for (let tries = 0; tries < 14; tries++) {
      const la = Math.asin(Math.random() * 1.98 - 0.99);
      const lo = Math.random() * 2 * Math.PI - Math.PI;
      if (kind === 'ocean' && vecData) {
        sample(la, lo, tmp);
        if (Math.hypot(tmp[0], tmp[1]) < 0.015) continue;
      }
      lat[i] = la; lon[i] = lo;
      placed = true;
      break;
    }
    if (!placed) {
      lat[i] = Math.asin(Math.random() * 1.98 - 0.99);
      lon[i] = Math.random() * 2 * Math.PI - Math.PI;
    }
    maxAge[i] = 4.0 + Math.random() * 4.5;
    age[i] = randomAge ? Math.random() * maxAge[i] : 0;
    dying[i] = 0;
    toSphere(lat[i], lon[i], 1.002, positions, 3 * i);
    alphas[i] = randomAge ? 1 : 0;
  }

  for (let i = 0; i < PARTICLE_COUNT; i++) respawn(i, true);

  const FADE = 0.5;
  return {
    setDpr(dpr) { mat.uniforms.uSize.value = 1.55 * dpr; },
    setData(bytes) {
      vecData = new Int8Array(bytes);
      for (let i = 0; i < PARTICLE_COUNT; i++) respawn(i, true);
      geo.attributes.position.needsUpdate = true;
      geo.attributes.aAlpha.needsUpdate = true;
    },
    setKind(next) {
      const changed = next !== kind;
      kind = next;
      points.visible = Boolean(next);
      if (changed && next) {
        for (let i = 0; i < PARTICLE_COUNT; i++) respawn(i, true);
        geo.attributes.position.needsUpdate = true;
        geo.attributes.aAlpha.needsUpdate = true;
      }
    },
    step(dt) {
      if (!kind || !vecData) return;
      const advect = kind === 'ocean' ? 0.085 : 0.0046;
      const maxPerBin = Math.ceil((PARTICLE_COUNT / (BINS_X * BINS_Y)) * 2.1);
      const R = 1.002;
      binCounts.fill(0);

      for (let i = 0; i < PARTICLE_COUNT; i++) {
        age[i] += dt;
        sample(lat[i], lon[i], tmp);
        const u = tmp[0], v = tmp[1];
        const spd = Math.hypot(u, v);

        if (kind === 'ocean' && spd < 0.01 && dying[i] === 0) dying[i] = age[i];
        if (age[i] >= maxAge[i] - FADE && dying[i] === 0) dying[i] = age[i];

        const clat = Math.max(0.12, Math.cos(lat[i]));
        lat[i] = Math.max(-1.53, Math.min(1.53, lat[i] + v * advect * dt));
        lon[i] = ((lon[i] + (u / clat) * advect * dt + 3 * Math.PI) % (2 * Math.PI)) - Math.PI;

        const bx = Math.min(BINS_X - 1, Math.max(0, Math.floor(((lon[i] + Math.PI) / (2 * Math.PI)) * BINS_X)));
        const by = Math.min(BINS_Y - 1, Math.max(0, Math.floor(((Math.sin(lat[i]) + 1) * 0.5) * BINS_Y)));
        const b = by * BINS_X + bx;
        if (dying[i] === 0) {
          binCounts[b]++;
          if (binCounts[b] > maxPerBin) dying[i] = age[i];
        }

        let fade = Math.min(1, age[i] / FADE);
        if (dying[i] > 0) {
          fade *= Math.max(0, 1 - (age[i] - dying[i]) / FADE);
          if (fade <= 0) {
            respawn(i, false);
            fade = 0;
          }
        }
        toSphere(lat[i], lon[i], R, positions, 3 * i);
        alphas[i] = fade;
      }
      geo.attributes.position.needsUpdate = true;
      geo.attributes.aAlpha.needsUpdate = true;
    },
  };
}

export function mountHeroGlobe(container, { onModeChange } = {}) {
  let renderer;
  try {
    renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false, powerPreference: 'high-performance' });
  } catch {
    return null;
  }

  const dpr = Math.min(devicePixelRatio || 1, 2);
  renderer.setPixelRatio(dpr);
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  renderer.setClearColor(0x000000, 1);
  renderer.domElement.style.cssText = 'display:block;width:100%;height:100%;cursor:grab;';
  container.replaceChildren(renderer.domElement);

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(34, 1, 0.1, 100);
  camera.position.set(0, 0, 4.15);

  const sunDir = new THREE.Vector3(0.32, 0.12, 0.94).normalize();
  const stars = createStarfield();
  scene.add(stars);

  const globeGroup = new THREE.Group();
  scene.add(globeGroup);

  const earthMat = createEarthMaterial(sunDir);
  const earth = new THREE.Mesh(new THREE.SphereGeometry(1, 96, 64), earthMat);
  globeGroup.add(earth);

  const glowMat = createGlowMaterial(sunDir);
  const glowShell = new THREE.Mesh(new THREE.SphereGeometry(GLOW_SHELL, 64, 32), glowMat);
  glowShell.frustumCulled = false;
  glowShell.renderOrder = 1;
  scene.add(glowShell);

  const particles = createParticles(globeGroup);
  particles.setDpr(dpr);

  const loader = new THREE.TextureLoader();
  const textures = {};
  function loadTex(key, url) {
    if (textures[key]) return Promise.resolve(textures[key]);
    return new Promise((resolve) => {
      loader.load(url, (tex) => {
        tex.wrapS = THREE.RepeatWrapping;
        tex.wrapT = THREE.ClampToEdgeWrapping;
        tex.colorSpace = THREE.NoColorSpace;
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
    loadTex('clouds', 'screenshots/hero/clouds.jpg'),
    loadTex('spec', 'screenshots/hero/spec.png'),
  ]).then(([surf, cld, sp]) => {
    earthMat.uniforms.uMap.value = surf;
    earthMat.uniforms.uClouds.value = cld;
    earthMat.uniforms.uSpec.value = sp;
  });

  function setMode(next) {
    if (!MODES[next]) return;
    mode = next;
    const isSpace = mode === 'space';
    earthMat.uniforms.uSpaceMode.value = isSpace ? 1.0 : 0.0;
    earthMat.uniforms.uCoast.value = MODES[mode].coast;
    glowShell.visible = isSpace;
    stars.visible = isSpace;
    renderer.setClearColor(isSpace ? 0x000000 : 0x151515, 1);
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

  let yaw = -1.18;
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

  function updateLimbHeights() {
    const h = Math.max(container.clientHeight || 420, 1);
    const tanHalf = Math.tan(camera.fov * Math.PI / 360);
    const limb = 2 * tanHalf * Math.sqrt(Math.max(camera.position.lengthSq() - 1, 0));
    const pixelFloor = GLOW_PIXELS * limb / h;
    glowMat.uniforms.uScaleHeight.value = Math.min(Math.max(SCALE_HEIGHT, pixelFloor), GLOW_LARGEST);
    glowMat.uniforms.uRimHeight.value = Math.min(Math.max(DAY_RIM_HEIGHT, pixelFloor), GLOW_LARGEST);
  }

  function resize() {
    const w = container.clientWidth || 640, h = container.clientHeight || 420;
    renderer.setSize(w, h, false);
    camera.aspect = w / h;
    camera.position.z = Math.max(4.15, 3.95 / camera.aspect);
    camera.updateProjectionMatrix();
    updateLimbHeights();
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
        yaw += (userInteracted ? 0.045 : 0.065) * dt;
      }
    }

    globeGroup.rotation.set(pitch, yaw, 0, 'XYZ');
    stars.rotation.y = yaw * 0.12;

    if (!reducedMotion && mode === 'space') {
      earthMat.uniforms.uCloudShift.value = (earthMat.uniforms.uCloudShift.value + dt * 0.0018) % 1;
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
