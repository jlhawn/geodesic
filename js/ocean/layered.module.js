import { divergence, gradient, curl, kineticEnergy, laplacianVelocity, cellVector } from '../dynamics/operators.module.js';
import { createIceDrift, coverOf } from './iceDrift.module.js';
import { buildRiverNetwork, RIVER_DEFAULTS, GROUNDWATER_DEFAULTS } from './river.module.js';
import { FREEZING_POINT, iceExchangeOptions, DEFAULT_ICE_EXCHANGE } from '../physics/ice.module.js';
import { SEAWATER, seawaterDensity, thermalExpansion as expansionOf, halineContraction as contractionOf, labelTemperature, salinityForDensity, thermobaricSlope, inSituDensity } from './seawater.module.js';
import { profileAt } from './climatology.module.js';
import { FRICTION_PER_WIND, CALM_WIND, RETREAT_EKMAN, ROTATION_LIMITS, MSTAR_SCHEMES, LANGMUIR_SCHEMES, surfaceBuoyancy, LANGMUIR_ICE, ICE_WAVE_DAMPING, erfc, stokesSurfaceLayer, langmuirFactor, JERLOV, PENETRATION_DEPTH, MARINE_BIOLOGY, transmitted, bioTransmitted, deposited, HYBRID_LAYERS, COMPACT_HYBRID_LAYERS, DEEP_LAYER_MINIMA, H_MIN, MODE_DEPTH, labelBoundaries, columnScratch, targetInterfaces, remapColumn, solveColumn, mixColumn, mixedLayerDepth, spaceInterfaces, layerDensities, INTERIOR_SHEARS, LMD94_VISCOSITY, CONVECTIVE_PES } from './column.module.js';
import { basalMelt, baseFreezing, SHELF_MELT } from './iceShelfMelt.module.js';
import { upwellingTimescale, upwellingWeight } from '../frames.module.js';

/*
 * The ocean on the C-grid: the ALE hybrid vertical coordinate of
 * docs/ocean-hybrid-coordinate.md, HYBRID_LAYERS fixed-depth surface
 * layers over isopycnal classes that hold their minimum thickness where
 * their water is absent, on the real bathymetry, with the density of
 * seawater/seawater.module.js. Each layer is a TRiSK shallow-water layer
 * in the vector-invariant form, carrying thickness, edge velocity, heat
 * h·T and salt h·S; the layers move with the flow through one RK4 step,
 * the free surface sub-stepped, are regridded to the generator's targets
 * and remapped conservatively, and then take the column physics
 * (column.module.js). Every column's thicknesses sum to its depth plus
 * the free surface; land columns are zero.
 *
 * Under sea ice the top layer hands the ice its heat above freezing in one
 * of two ways, `iceExchange` (physics/ice.module.js). 'instant' holds the
 * layer at the freezing point under ice and gives the ice what accumulates
 * above it each step, as `oceanFlux`. 'turbulent' lets the layer keep that
 * heat: writeSurface hands the ice `waterHeat` (J/m², what the layer holds
 * above freezing; the ice's steps draw on it at the bottom and lateral
 * rates and add the leads' gain to it, and readSurface reads it back into the
 * layer) and the conductance ρ c_p c_h u* of McPhee's bottom flux, with u*
 * the friction velocity of the ice–ocean stress, max(u*_min, √C_w |u_ice −
 * u_ocean|), found from the drift's edge velocity and the top layer's by the
 * reconstruction the surface stress uses (the drift's C_w, the stirring
 * u*_min alone where the drift is off). Water below freezing under ice
 * freezes onto the base through `oceanFlux`, which then holds no heat for
 * the ice to melt; waterHeat and the conductance are saved as iceWater and
 * iceConductance, in restartArrays and in a lean save. Between a write and
 * the next read the top layer's Q of an iced cell still holds what the ice
 * has since drawn from waterHeat, so only waterHeat tells the water's heat
 * there, and a save without iceWater rebuilds it from Q. An instant ocean
 * given a save with iceWater books it into the top layer of those cells and
 * keeps it there through its first read, which otherwise reads the freezing
 * point under ice, so its first write hands the ice what the step leaves of
 * it in that layer; a load logs the held heat it cannot book, saved on other
 * layers or where no ice lies over an ocean column.
 *
 * The interior classes of the saved slab oceans, placed where the World Ocean Atlas holds its water
 * in this equation of state: 1019.5–1021.5 for the warm pool, the two
 * lightest at WOA23's tropical surface salinities, 0.25 apart
 * through the thermocline, 0.1 apart for the intermediate water to 1026.6,
 * 0.03 apart from 1026.65 to 1026.98 so that the Southern Ocean's winter
 * water (1026.79), Circumpolar Deep Water (1026.85), North Atlantic Deep
 * Water (1026.89) and Antarctic Bottom Water (1026.93) lie in separate
 * classes, and a few steps for the Arctic's deep and shelf water and the
 * Red Sea's and Mediterranean's. LAYER_SALINITIES label each class; a saved
 * slab ocean is converted onto the hybrid layers on load (convertSlab).
 */
export const LAYER_DENSITIES = [
  1019.5, 1020.0, 1020.5, 1021.0, 1021.5,
  1022.0, 1022.25, 1022.5, 1022.75, 1023.0, 1023.25, 1023.5, 1023.75, 1024.0, 1024.25, 1024.5, 1024.75, 1025.0, 1025.25, 1025.5, 1025.75, 1026.0,
  1026.1, 1026.2, 1026.3, 1026.4, 1026.5, 1026.6,
  1026.65, 1026.68, 1026.71, 1026.74, 1026.77, 1026.8, 1026.83, 1026.86, 1026.89, 1026.92, 1026.95, 1026.98,
  1027.05, 1027.15, 1027.3, 1027.5, 1027.75, 1028.0,
];
export const LAYER_SALINITIES = [
  33.0, 33.5, 34.0, 34.5, 34.85,
  35, 35, 35, 35, 35, 35, 35, 35, 35, 35, 35, 35, 35, 34.98, 34.95, 34.92, 34.9,
  34.89, 34.88, 34.875, 34.87, 34.86, 34.85,
  34.843, 34.839, 34.835, 34.831, 34.826, 34.82, 34.814, 34.809, 34.806, 34.803, 34.8, 34.82,
  34.91, 34.94, 35.05, 39.9, 39.0, 38.65,
];
/*
 * The interior classes of saved oceans that carry no list of their own,
 * told apart by their layer count: the seven of the page's saved runs,
 * the twenty-three of later ones and the forty-four from 1020.5.
 */
export const UNLISTED_LAYER_DENSITIES = [
  [1022.0, 1023.0, 1024.0, 1025.0, 1026.0, 1026.6, 1026.95],
  [1022.0, 1022.25, 1022.5, 1022.75, 1023.0, 1023.25, 1023.5, 1023.75, 1024.0, 1024.25, 1024.5, 1024.75, 1025.0, 1025.25, 1025.5, 1025.75, 1026.0, 1026.2, 1026.4, 1026.6, 1026.75, 1026.85, 1026.95],
  [
    1020.5, 1021.0, 1021.5,
    1022.0, 1022.25, 1022.5, 1022.75, 1023.0, 1023.25, 1023.5, 1023.75, 1024.0, 1024.25, 1024.5, 1024.75, 1025.0, 1025.25, 1025.5, 1025.75, 1026.0,
    1026.1, 1026.2, 1026.3, 1026.4, 1026.5, 1026.6,
    1026.65, 1026.68, 1026.71, 1026.74, 1026.77, 1026.8, 1026.83, 1026.86, 1026.89, 1026.92, 1026.95, 1026.98,
    1027.05, 1027.15, 1027.3, 1027.5, 1027.75, 1028.0,
  ],
];
export const THERMOCLINE_DENSITY = 1024.0;

/*
 * The fields at a depth below the surface, per cell: the layer holding
 * that depth (the first whose base lies below it; interior layers no
 * thicker than `thin`, 0 by default, are passed over), its temperature, its
 * current as a cell vector and as a speed, and the vertical velocity
 * there, upward positive, as the divergence of the transport above the
 * depth with the free surface held: h and u are the L layers'
 * thicknesses and edge velocities, temperature(k, i) the layer
 * temperature. Cells that are land or whose water column ends above the
 * depth are NaN, their current vector zero. The vertical velocity is
 * taken at `upwellingDepth`, the depth itself by default, with the mean of
 * the two cells' thicknesses at each edge (cellUpwelling takes the
 * thicknesses the model moves water with); with `upwellingDepth` null it
 * is left out and `upwelling` is null.
 */
export function depthFields(mesh, L, { h, u, temperature, cellOcean }, depth, { thin = 0, upwellingDepth = depth } = {}) {
  const { nCells: C, nEdges: E, maxEdges, nEdgesOnCell, edgesOnCell, edgeSignOnCell, cellsOnEdge, dcEdge, dvEdge, nEdge, areaCell } = mesh;
  const withUpwelling = upwellingDepth !== null;
  const out = { temperature: new Float32Array(C), current: new Float32Array(3 * C), speed: new Float32Array(C), upwelling: withUpwelling ? new Float32Array(C) : null };
  for (let i = 0; i < C; i++) {
    let layer = -1, top = 0;
    if (cellOcean[i]) for (let k = 0; k < L; k++) { const hk = h[k * C + i]; if (k > 0 && hk <= thin) continue; if (depth < top + hk) { layer = k; break; } top += hk; }
    if (layer < 0) { out.temperature[i] = NaN; out.speed[i] = NaN; if (withUpwelling) out.upwelling[i] = NaN; continue; }
    out.temperature[i] = temperature(layer, i);
    let x = 0, y = 0, z = 0, w = 0;
    for (let m = 0; m < nEdgesOnCell[i]; m++) {
      const e = edgesOnCell[maxEdges * i + m], s = edgeSignOnCell[maxEdges * i + m];
      const f = 0.5 * dcEdge[e] * dvEdge[e] * u[layer * E + e];
      x += f * nEdge[3 * e]; y += f * nEdge[3 * e + 1]; z += f * nEdge[3 * e + 2];
      if (!withUpwelling) continue;
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
      let above = 0, transport = 0;
      for (let k = 0; k < L && above < upwellingDepth; k++) {
        const he = 0.5 * (h[k * C + a] + h[k * C + b]);
        if (k > 0 && he <= thin) continue;
        transport += u[k * E + e] * Math.min(he, upwellingDepth - above);
        above += he;
      }
      w += s * dvEdge[e] * transport;
    }
    out.current[3 * i] = x / areaCell[i]; out.current[3 * i + 1] = y / areaCell[i]; out.current[3 * i + 2] = z / areaCell[i];
    out.speed[i] = Math.hypot(x, y, z) / areaCell[i];
    if (withUpwelling) out.upwelling[i] = w / areaCell[i];
  }
  return out;
}

/*
 * The upward velocity at the base of each layer of cell i with the free
 * surface held, out[k] = Σ_{j ≤ k} Σ_e s·dv·F_j / area over the cell's
 * edges, s being edgeSignOnCell (+1 at an edge's first cell) and F_j the
 * mass flux per unit width the model moves layer j's water with: across an
 * ocean edge, the edge's thickness (the mean of the two cells' at the top
 * layer, the smaller below, each clipped under the edge's sill plus the
 * mean free surface, as edgeColumn does) but no more than the thickness of
 * the cell the water comes from, times the edge's velocity, as
 * tendencyLayers does. h and u are the L layers' thicknesses and edge
 * velocities, eta the free surface and sillEdge the edges' sills.
 */
export function cellUpwelling(mesh, L, { h, u, eta, sillEdge, edgeOcean, edgeThickness = 'upwind' }, i, out) {
  const { nCells: C, nEdges: E, maxEdges, nEdgesOnCell, edgesOnCell, edgeSignOnCell, cellsOnEdge, dvEdge, areaCell } = mesh;
  const upwind = edgeThickness === 'upwind';
  out.fill(0, 0, L);
  for (let m = 0; m < nEdgesOnCell[i]; m++) {
    const e = edgesOnCell[maxEdges * i + m];
    if (!edgeOcean[e]) continue;
    const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], width = edgeSignOnCell[maxEdges * i + m] * dvEdge[e];
    const sill = Math.max(EPS, sillEdge[e] + 0.5 * (eta[a] + eta[b]));
    let above = 0, aboveA = 0, aboveB = 0;
    for (let k = 0; k < L; k++) {
      const ha = h[k * C + a], hb = h[k * C + b], ue = u[k * E + e];
      if (upwind) {
        const hUp = ue > 0 ? ha : hb, aUp = ue > 0 ? aboveA : aboveB;
        aboveA += ha; aboveB += hb;
        out[k] += width * Math.min(Math.max(0, hUp), Math.max(0, sill - aUp)) * ue;
      } else {
        const hk = k === 0 ? 0.5 * (ha + hb) : Math.min(ha, hb);
        const he = Math.min(hk, Math.max(0, sill - above));
        above += hk;
        out[k] += width * Math.min(he, Math.max(0, ue > 0 ? ha : hb)) * ue;
      }
    }
  }
  let flow = 0;
  for (let k = 0; k < L; k++) { flow += out[k]; out[k] = flow / areaCell[i]; }
  return out;
}

// Float32 values, so the host's conversions use the numbers the GPU kernels do.
export const HEAT_REFERENCE = Math.fround(273.15), SALT_REFERENCE = Math.fround(35);
export const heldWaterNote = (cells, joules) => `an instant ocean booked the saved ocean.iceWater, the heat the water holds above freezing under ${cells} iced cells, into the top layer: ${(joules / 1e18).toFixed(4)} EJ against the layer's saved heat`;
export const droppedWaterNote = (cells, joules, where) => `an instant ocean dropped ${(joules / 1e18).toFixed(4)} EJ of the saved ocean.iceWater, held over ${cells} cells ${where}`;
export const EPS = 0.01, THIN = 5, PV_FLOOR = 20, SPEED_LIMIT = 5, RESTORE_TOLERANCE = 0.01;

export { FRICTION_PER_WIND, CALM_WIND, RETREAT_EKMAN, erfc, stokesSurfaceLayer, langmuirFactor, JERLOV, PENETRATION_DEPTH, MARINE_BIOLOGY, transmitted, bioTransmitted, deposited };
/*
 * The ∇⁴ closure coefficient. At closureSpacing and coarser, the
 * grid-scale wave decays in closureHours; on finer meshes the
 * coefficient falls only in proportion to the spacing, so the
 * grid-scale decay time shortens as its cube (1.5 h at N=128). Jets a
 * few cells across over ridges and seamounts outgrow anything weaker at
 * N=128 (docs/c-grid-dynamical-core.md, M18).
 */
export const CLOSURE_SPACING = 120e3;
export function closureCoefficient(spacing, closureHours, closureSpacing = CLOSURE_SPACING) {
  return closureHours > 0 ? Math.pow(spacing / Math.PI, 4) / (closureHours * 3600) * Math.max(1, closureSpacing / spacing) ** 3 : 0;
}

/*
 * The longest step of the dynamics: one radian of the fastest inertial
 * rotation on the mesh. The layers carry the Coriolis force explicitly,
 * and the part of its depth sum that the barotropic solver's f·U⊥ misses
 * (a large part where the depth changes between neighboring edges) is
 * held over the step, so longer steps grow inertial oscillations. The
 * closure's grid-scale damping, about 2Ω on meshes of closureSpacing and
 * coarser, stays inside RK4's stability region at this step.
 */
export function inertialStepLimit(mesh) {
  let f = 0;
  for (let e = 0; e < mesh.nEdges; e++) f = Math.max(f, Math.abs(mesh.fEdge[e]));
  for (let v = 0; v < mesh.nVertices; v++) f = Math.max(f, Math.abs(mesh.fVertex[v]));
  return 1 / f;
}

export const EDDY_WAVE_SPEED = 2, EDDY_BOTTOM_TAPER = 100, EDDY_SLACK = 1e-6;
export const EDDY_STRUCTURES = ['uniform', 'visbeck'];
export const VISBECK = { referenceSlope: 0.002, minScale: 0.15, maxScale: 2.0, slopeCap: 0.01 };
export const ISONEUTRAL_LAYERS = ['fixed', 'all'];
export const RESTRATIFICATION_WAVE_SPEEDS = ['fixed', 'latitude'];
export const RESTRATIFICATION_RESIDUALS = ['column', 'mixed'];
export function deformationRadii(mesh, waveSpeed = EDDY_WAVE_SPEED) {
  const { nEdges: E, latEdge, radius, omega } = mesh;
  const out = new Float64Array(E);
  const byLat = waveSpeed === 'latitude';
  for (let e = 0; e < E; e++) {
    const c = byLat ? 0.7 + 1.3 * Math.cos(latEdge[e]) ** 2 : waveSpeed;
    const f = 2 * omega * Math.sin(latEdge[e]), beta = 2 * omega * Math.cos(latEdge[e]) / radius;
    out[e] = c / Math.sqrt(f * f + 2 * beta * c);
  }
  return out;
}
export function eddyDiffusivities(mesh, kappa, waveSpeed = EDDY_WAVE_SPEED) {
  const { nEdges: E, dcEdge } = mesh;
  const out = new Float64Array(E);
  if (!(kappa > 0)) return out;
  const deformation = deformationRadii(mesh, waveSpeed);
  for (let e = 0; e < E; e++) out[e] = kappa / (1 + (deformation[e] / dcEdge[e]) ** 2);
  return out;
}

/*
 * Under shearDiffusivityResolution { scale s, power p } the shear-scaled
 * diffusivity is scaled edge by edge by MOM6's resolution function (Hallberg
 * 2013, Ocean Modell. 72, 92): 1/(1 + (s R_d/Δ)^p), R_d the deformation
 * radius of deformationRadii and Δ the edge's spacing, so it falls away
 * where the grid resolves the eddies the diffusion stands in for, at the
 * equator the tropical instability waves. true takes s 1 and p 2, the form
 * that scales the eddy diffusivity. Where it falls away it also takes the
 * damping of grid-scale noise that tracerAdvection 'third' relies on, which
 * the guard on shearDiffusivity 0 does not see.
 */
export const SHEAR_RESOLUTION = { scale: 1, power: 2 };
export function shearResolutionOptions(o) {
  if (!o) return null;
  const out = { ...SHEAR_RESOLUTION, ...(o === true ? {} : o) };
  if (!(out.scale > 0) || !(out.power > 0)) throw new Error(`shearDiffusivityResolution takes a positive scale and power, not ${out.scale} and ${out.power}`);
  return out;
}
export function shearResolution(mesh, { scale, power }) {
  const { dcEdge } = mesh;
  return Float64Array.from(deformationRadii(mesh), (radius, e) => 1 / (1 + (scale * radius / dcEdge[e]) ** power));
}

/*
 * Under isoneutralDiffusion the along-layer tracer diffusion of the
 * fixed-depth layers follows the neutral surfaces, on the triads of Griffies
 * et al. (1998, J. Phys. Oceanogr. 28, 805). An edge's flux in a layer
 * keeps the horizontal diffusion and adds, over four triads (each of its
 * two cells' interfaces above and below the layer), the slope times the
 * vertical gradient at that interface, S ∂T/∂z with S = −R_x/R_z from
 * gradients of density linearized at the triad's cell and layer; the same
 * triads' cross terms move tracer across the interfaces in the dynamics,
 * and their κS² term, weighted over the dynamics' four stages 1:2:2:1 as
 * the cross terms are, is added to the interfaces' diffusivity in the
 * column phase's implicit solve. A triad's slope terms, though not its
 * horizontal diffusion, take Danabasoglu and McWilliams's (1995, J. Climate
 * 8, 2967) tanh taper of κ, ½[1 + tanh((slopeCap − |S|)/slopeWidth)],
 * centered on slopeCap rather than their 4e-3. S is each triad's own slope,
 * the interface's tilt along the triad's edge, so past slopeCap an
 * interface's κS² falls but not to zero, kept by the triads of the edges
 * that cross its tilt gently. A triad turns nothing where its interface is
 * unstable or neutral (density rising downward across it by less than
 * NEUTRAL_STRATIFICATION of itself per meter, N² ≈ 1e-8 s⁻², above what
 * float32 resolves across a 3 m layer), where its slope is steeper than
 * slopeCap + 10 slopeWidth (the taper there is 2e-9), or anywhere under a
 * slopeCap of 0. Under boundaryTaper a triad whose interface lies above
 * the base of its cell's boundary layer takes, in place of its own slope,
 * the tapered slope of its cell's triad along the same edge at the first
 * interface at or below that base (the last fixed interface at most), in
 * the layer above that interface, times its depth over the boundary
 * layer's, a NEMO-like mixed-layer slope. A triad needs both layers at its
 * interface thicker than twice minimumLayer, and a triad whose slope comes
 * from a base needs the layer above that base as thick across its edge,
 * the thinner cell's layer cut at the edge's sill; where one is missing,
 * at the surface, a thin layer, a shelf or a sill, its quarter of the flux
 * stays horizontal. The triads below the last fixed layer reach the first
 * isopycnal layer.
 */
export const ISONEUTRAL = { slopeCap: 0.01, slopeWidth: 0.001, boundaryTaper: true }, NEUTRAL_STRATIFICATION = 1e-9;
export function isoneutralOptions(o) {
  if (!o) return null;
  const out = { ...ISONEUTRAL, ...(o === true ? {} : o) };
  if (!(out.slopeCap >= 0 && out.slopeCap < Infinity) || !(out.slopeWidth > 0 && out.slopeWidth < Infinity) || typeof out.boundaryTaper !== 'boolean') throw new Error(`isoneutralDiffusion takes a non-negative slopeCap, a positive slopeWidth and a boolean boundaryTaper, not ${out.slopeCap}, ${out.slopeWidth} and ${out.boundaryTaper}`);
  return out;
}

/*
 * The interior's background diffusivity κ_b by latitude φ, cell by cell.
 * 'uniform' holds κ_b everywhere. 'henyey' is MOM6's HENYEY_IGW_BACKGROUND,
 * OM4's form (Harrison and Hallberg 2008, J. Phys. Oceanogr. 38, 1894,
 * after Henyey, Wright and Flatté 1986): κ = max(κ_eq, κ_b G(φ)/G(30°))
 * with G(φ) = |sin φ| arccosh(n/|sin φ|) and n = N0/2Ω = 20, so κ_b is the
 * value at 30° and the poles take 1.68 κ_b. 'equatorial' is MOM025's
 * (Holmes, Zika and England 2019, J. Phys. Oceanogr. 49, 141): κ_b poleward
 * of 15°, κ_eq within 5°, and between them a raised cosine in latitude
 * where MOM025 ramps linearly.
 */
export const BACKGROUND_LATITUDES = ['uniform', 'henyey', 'equatorial'];
export const HENYEY_RATIO = 20, HENYEY_SINE_FLOOR = 1e-10, EQUATORIAL_BACKGROUND = { inner: 5, outer: 15 };
export function backgroundDiffusivities(mesh, shape, kappa, equatorial) {
  const { nCells: C, latCell } = mesh;
  const out = new Float64Array(C).fill(kappa);
  if (shape === 'henyey') {
    const atThirty = 0.5 * Math.acosh(2 * HENYEY_RATIO);
    for (let i = 0; i < C; i++) {
      const s = Math.max(HENYEY_SINE_FLOOR, Math.abs(Math.sin(latCell[i])));
      out[i] = Math.max(equatorial, kappa * s * Math.acosh(HENYEY_RATIO / s) / atThirty);
    }
  } else if (shape === 'equatorial') {
    const { inner, outer } = EQUATORIAL_BACKGROUND;
    for (let i = 0; i < C; i++) {
      const x = (Math.abs(latCell[i]) * 180 / Math.PI - inner) / (outer - inner);
      if (x < 1) out[i] = equatorial + (kappa - equatorial) * 0.5 * (1 - Math.cos(Math.PI * Math.max(0, x)));
    }
  } else if (shape !== 'uniform') throw new Error(`backgroundLatitude is one of ${BACKGROUND_LATITUDES.join(', ')}, not ${shape}`);
  return out;
}

/*
 * Mixed-layer eddy restratification: the overturning that submesoscale
 * eddies drive across a lateral buoyancy front in the mixed layer,
 * Fox-Kemper, Ferrari & Hallberg (2008, J. Phys. Oceanogr. 38, 1145) with
 * the coarse-grid upscaling of Fox-Kemper et al. (2011, Ocean Modelling
 * 39, 61), in the form of MOM6's mixedlayer_restrat_OM4 (Adcroft et al.
 * 2019, J. Adv. Model. Earth Syst. 11, 3167). Across the edge between
 * cells a and b the volume transport above the depth z is
 *   Ψ(z) = τ · c · min(Δs, Rd)/Lf · (dv/dc) · (b_b − b_a) · H² · μ(−z/H)
 * with b the thickness-weighted mean buoyancy of the mixed layer, H the
 * mean of the two cells' mixed-layer depths, c the coefficient, Lf the
 * front length, Δs = dc the grid spacing, Rd the deformation radius
 * (deformationRadii), μ the vertical structure
 *   μ(s) = max(0, [1 − (2s+1)²][1 + (5/21)(2s+1)²])
 * and the timescale
 *   τ = (1/16) (|f| + 2m) / (f² + m²),   m = κπ² u*² / (|f| H² + 4 H u*)
 * (m the rate at which the wind stress mixes momentum over H). Layer k
 * carries Ψ(top) − Ψ(bottom) from a to b, which sends light water over
 * dense, with the donor's temperature and salinity. H is the boundary
 * depth of the column physics run through a mean that jumps to a deeper
 * depth at once and relaxes to a shallower one over decayDays. A
 * taperLatitude φ_t scales Ψ by |f|/√(f² + f_t²), f_t = 2Ω sin φ_t, which
 * goes to zero at the equator: the change in Fox-Kemper et al.'s (2011)
 * scaling when the front's width follows the mixed layer's deformation
 * radius NH/|f| (Fox-Kemper, Ferrari and Hallberg 2008) where |f| < f_t
 * instead of holding at Lf. MOM6's OM4 form has no taper: its τ tends to
 * H/(2κπ²u*) as f → 0.
 */
export const RESTRATIFICATION = { coefficient: 1, frontLength: 500, decayDays: 30, waveSpeed: 'latitude', residual: 'mixed' };
export const RESTRATIFICATION_VON_KARMAN = 0.41, RESTRATIFICATION_PI_SQUARED = 9.8696, RESTRATIFICATION_USTAR_MIN = 1e-6, RESTRATIFICATION_NEGLECT = 1e-9;
export function restratificationOptions(option) {
  if (!option) return null;
  const o = { ...RESTRATIFICATION, ...(option === true ? {} : option) };
  if (!(o.coefficient > 0) || !(o.frontLength > 0) || !(o.decayDays >= 0)) throw new Error(`mixedLayerRestratification takes a positive coefficient and frontLength and a non-negative decayDays, not ${o.coefficient}, ${o.frontLength} and ${o.decayDays}`);
  if (o.taperLatitude !== undefined && !(o.taperLatitude >= 0 && o.taperLatitude < 90)) throw new Error(`mixedLayerRestratification's taperLatitude is a latitude from 0 to 90 degrees, not ${o.taperLatitude}`);
  if (o.waveSpeed !== undefined && !RESTRATIFICATION_WAVE_SPEEDS.includes(o.waveSpeed)) throw new Error(`mixedLayerRestratification's waveSpeed is one of ${RESTRATIFICATION_WAVE_SPEEDS.join(', ')}, not ${o.waveSpeed}`);
  if (o.residual !== undefined && !RESTRATIFICATION_RESIDUALS.includes(o.residual)) throw new Error(`mixedLayerRestratification's residual is one of ${RESTRATIFICATION_RESIDUALS.join(', ')}, not ${o.residual}`);
  return o;
}
export function restratificationScale(mesh, restrat) {
  const { dcEdge, fEdge, omega } = mesh, taper = restrat.taperLatitude > 0 ? 2 * omega * Math.sin(restrat.taperLatitude * Math.PI / 180) : 0;
  return Float64Array.from(deformationRadii(mesh, restrat.waveSpeed === 'latitude' ? 'latitude' : EDDY_WAVE_SPEED), (radiusE, e) => {
    const scale = restrat.coefficient * Math.min(dcEdge[e], radiusE) / restrat.frontLength;
    return taper > 0 ? scale * Math.abs(fEdge[e]) / Math.hypot(fEdge[e], taper) : scale;
  });
}
export function restratificationShape(s) {
  const x = 2 * s + 1, x2 = x * x;
  return Math.max(0, (1 - x2) * (1 + (5 / 21) * x2));
}
export function restratificationTimescale(absf, ustar, depth) {
  const mixing = RESTRATIFICATION_VON_KARMAN * RESTRATIFICATION_PI_SQUARED * ustar * ustar / (absf * depth * depth + 4 * (depth + RESTRATIFICATION_NEGLECT) * ustar);
  return 0.0625 * (absf + 2 * mixing) / (absf * absf + mixing * mixing);
}
export function eddyDiffusionLimit(mesh) {
  const { nCells: C, maxEdges, nEdgesOnCell, edgesOnCell, dvEdge, dcEdge, areaCell } = mesh;
  let rate = 0;
  for (let i = 0; i < C; i++) {
    let sum = 0;
    for (let m = 0; m < nEdgesOnCell[i]; m++) { const e = edgesOnCell[maxEdges * i + m]; sum += dvEdge[e] / dcEdge[e]; }
    rate = Math.max(rate, sum / areaCell[i]);
  }
  return 0.25 / rate;
}

/*
 * For each edge, the cell beyond each of its two cells along the edge's
 * own direction: beyond cell a, the neighbor of a whose direction from a
 * is most nearly opposite to b's, and beyond b the neighbor of b most
 * nearly continuing from a. With the edge between them these make the
 * four-point line the upwind-biased tracer reconstruction reads; `edge`
 * holds the edge from the cell to its beyond cell, whose length is the
 * upwind spacing.
 */
export function beyondCells(mesh) {
  const { nEdges: E, cellsOnEdge, cellsOnCell, edgesOnCell, nEdgesOnCell, maxEdges, xCell } = mesh;
  const cell = new Int32Array(2 * E).fill(-1), edge = new Int32Array(2 * E).fill(-1);
  const pick = (from, exclude, dx, dy, dz, sign) => {
    let best = -Infinity, cellAt = -1, edgeAt = -1;
    for (let m = 0; m < nEdgesOnCell[from]; m++) {
      const j = cellsOnCell[maxEdges * from + m];
      if (j === exclude || j < 0) continue;
      const jx = xCell[3 * j] - xCell[3 * from], jy = xCell[3 * j + 1] - xCell[3 * from + 1], jz = xCell[3 * j + 2] - xCell[3 * from + 2];
      const score = sign * (jx * dx + jy * dy + jz * dz) / Math.hypot(jx, jy, jz);
      if (score > best) { best = score; cellAt = j; edgeAt = edgesOnCell[maxEdges * from + m]; }
    }
    return [cellAt, edgeAt];
  };
  for (let e = 0; e < E; e++) {
    const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
    const dx = xCell[3 * b] - xCell[3 * a], dy = xCell[3 * b + 1] - xCell[3 * a + 1], dz = xCell[3 * b + 2] - xCell[3 * a + 2];
    [cell[2 * e], edge[2 * e]] = pick(a, b, dx, dy, dz, -1);
    [cell[2 * e + 1], edge[2 * e + 1]] = pick(b, a, dx, dy, dz, 1);
  }
  return { cell, edge };
}

/*
 * The edge value of a tracer carried from the cell `up` to the cell
 * `down`: the upwind cell's value plus half the central difference scaled
 * by Koren's limiter on the ratio of the upwind gradient (over the spacing
 * `dUp` to the cell `uu` beyond the upwind one) to the central gradient
 * (over `dCentral`), which is the third-order upwind-biased (κ = 1/3)
 * scheme where the field is smooth and monotone everywhere. The caller
 * falls back to the upwind value where `uu` is land or either cell beyond
 * the upwind one holds no water in the layer.
 */
export const TRACER_ADVECTIONS = ['upwind', 'third'], EDGE_TRANSPORTS = ['remapped', 'kept'], EDGE_THICKNESSES = ['min', 'upwind'], SHEAR_DIFFUSIVITY = 0.2, HYCOM_DIFFUSION_SPEED = 0.005, SALT_TIMINGS = ['after', 'before'];
export const EDDY_TRACERS = ['donor', 'third', 'centered'];
export function limitedEdgeValue(field, up, down, uu, dUp, dCentral) {
  const phiU = field[up], central = field[down] - phiU;
  if (central === 0) return phiU;
  const r = (phiU - field[uu]) * dCentral / dUp / central;
  return phiU + 0.5 * Math.max(0, Math.min(2 * r, (2 + r) / 3, 2)) * central;
}

/*
 * limitedEdgeValue on the values themselves, `ratio` being dCentral/dUp.
 * Under eddyTracers 'third' or 'centered' an eddy-phase layer flux carries
 * this value or the two cells' mean, moved toward the donor's own in
 * proportion to the share of the donor's allowance the flux takes, so that
 * a layer the flux nearly drains keeps a bounded value; under 'donor' it
 * carries the donor's.
 */
export function limitedFaceValue(phiU, phiD, phiUU, ratio) {
  const central = phiD - phiU;
  if (central === 0) return phiU;
  const r = (phiU - phiUU) * ratio / central;
  return phiU + 0.5 * Math.max(0, Math.min(2 * r, (2 + r) / 3, 2)) * central;
}

/*
 * The open ocean's abyss: the sea cells at least `depth` deep that connect
 * to one another through such cells over the largest area. A deep basin
 * behind a shallower sill, as the Mediterranean behind Gibraltar or the
 * Arctic behind Fram Strait, holds water of its own density below the
 * sill and is left out.
 */
export function abyssalCells(mesh, D, cellOcean, depth) {
  const { nCells: C, maxEdges, nEdgesOnCell, cellsOnCell, areaCell } = mesh;
  const component = new Int32Array(C).fill(-1), areas = [];
  for (let start = 0; start < C; start++) {
    if (!cellOcean[start] || D[start] < depth || component[start] >= 0) continue;
    const label = areas.length, stack = [start];
    component[start] = label;
    let area = 0;
    while (stack.length) {
      const i = stack.pop();
      area += areaCell[i];
      for (let m = 0; m < nEdgesOnCell[i]; m++) {
        const j = cellsOnCell[maxEdges * i + m];
        if (cellOcean[j] && D[j] >= depth && component[j] < 0) { component[j] = label; stack.push(j); }
      }
    }
    areas.push(area);
  }
  const largest = areas.indexOf(Math.max(...areas));
  return Uint8Array.from(component, (label) => (label >= 0 && label === largest ? 1 : 0));
}

/*
 * The interior classes a saved ocean is on: the list it carries, else the
 * one of UNLISTED_LAYER_DENSITIES with its layer count, else null.
 */
export function savedDensities(saved, C) {
  if (saved && saved.densities && saved.densities.length) return Array.from(saved.densities);
  if (saved && saved.h) return UNLISTED_LAYER_DENSITIES.find((list) => saved.h.length === (list.length + 1) * C) ?? null;
  return null;
}
export function sameDensities(a, b) {
  return a.length === b.length && a.every((r, k) => Math.abs(r - b[k]) < 1e-3);
}

/*
 * The sea cell each cell's runoff reaches, following the terrain: water
 * leaves a land cell for the lowest of its neighbours that is lower
 * than it; when none is, for the lowest lower cell two steps away, then
 * three, and so on, so a pit does not hold it; the path ends at the sea.
 * Sea cells are their own outlet; -1 without a geography.
 */
export function runoffOutlets(mesh, geography) {
  const { nCells: C, maxEdges, nEdgesOnCell, cellsOnCell } = mesh;
  const outlet = new Int32Array(C).fill(-1);
  if (!geography) return outlet;
  const land = geography.runoffLand ?? geography.land, elevation = geography.runoffElevation ?? geography.elevation;
  const next = new Int32Array(C).fill(-1);
  const seen = new Int32Array(C).fill(-1);
  let ring = [], following = [];
  for (let i = 0; i < C; i++) {
    if (!land[i]) { next[i] = i; continue; }
    ring = [i]; seen[i] = i;
    while (ring.length && next[i] < 0) {
      following = [];
      let lowest = elevation[i], choice = -1;
      for (const c of ring) {
        for (let m = 0; m < nEdgesOnCell[c]; m++) {
          const j = cellsOnCell[maxEdges * c + m];
          if (seen[j] === i) continue;
          seen[j] = i;
          following.push(j);
          if (elevation[j] < lowest) { lowest = elevation[j]; choice = j; }
        }
      }
      if (choice >= 0) next[i] = choice;
      ring = following;
    }
  }
  for (let i = 0; i < C; i++) {
    let c = i;
    while (land[c] && next[c] >= 0 && next[c] !== c) c = next[c];
    outlet[i] = land[c] ? -1 : c;
  }
  return outlet;
}

/*
 * The model's bathymetry: the cell-mean ETOPO depth of every sea cell,
 * at least `minimumDepth`, and never shallower than `neighbourRatio`
 * times its deepest sea neighbour, so that no shelf break or trench
 * wall drops by more than that ratio across one edge. A cell 110 km
 * across cannot hold a real shelf, and a ten-to-one step in depth
 * between two cells makes the free surface swing wildly at the coast.
 */
export function bathymetryFrom(mesh, geography, { minimumDepth = 50, neighbourRatio = 0.5, flatDepth = 4000 } = {}) {
  const { nCells: C, maxEdges, nEdgesOnCell, cellsOnCell } = mesh;
  const D = new Float64Array(C);
  for (let i = 0; i < C; i++) D[i] = geography ? (geography.land[i] ? 0 : Math.max(minimumDepth, -geography.elevation[i])) : flatDepth;
  if (!geography) return D;
  for (let sweep = 0; sweep < 50; sweep++) {
    let changed = false;
    for (let i = 0; i < C; i++) {
      if (geography.land[i]) continue;
      let deepest = 0;
      for (let m = 0; m < nEdgesOnCell[i]; m++) { const j = cellsOnCell[maxEdges * i + m]; if (!geography.land[j]) deepest = Math.max(deepest, D[j]); }
      const floor = neighbourRatio * deepest;
      if (D[i] < floor) { D[i] = floor; changed = true; }
    }
    if (!changed) break;
  }
  return D;
}

/*
 * The depth each edge's column is clipped to: the shallower cell, and
 * the geography's edge sill where it is shallower still,
 * no shallower than `floor`, so raster land parting two sea cells narrows
 * the edge rather than closing it.
 */
export function edgeSills(mesh, D, edgeOcean, edgeSill, floor) {
  const { nEdges: E, cellsOnEdge } = mesh, out = new Float64Array(E);
  for (let e = 0; e < E; e++) {
    const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
    out[e] = Math.min(D[a], D[b]);
    if (edgeSill && edgeOcean[e]) out[e] = Math.min(out[e], Math.max(floor, edgeSill[e]));
  }
  return out;
}

/*
 * The ocean's cells: wet where the water's geography (`ocean` of a
 * geography with ice-shelf cavities, ./geography.module.js) is sea, and
 * open to the air only where the atmosphere's is; `shelf` marks the
 * cavities between, and `draft` the depth of their shelves' base.
 */
export function oceanCells(C, geography) {
  const water = geography ? geography.ocean ?? geography : null;
  const cellOcean = water ? Uint8Array.from(water.land, (l) => (l ? 0 : 1)) : new Uint8Array(C).fill(1);
  const shelf = geography && geography.cavity ? Uint8Array.from(geography.cavity) : new Uint8Array(C);
  const cellOpen = Uint8Array.from(cellOcean, (wet, i) => (wet && !shelf[i] ? 1 : 0));
  const draft = Float64Array.from(shelf, (s, i) => (s ? geography.iceDraft[i] : 0));
  return { water, cellOcean, shelf, cellOpen, draft };
}

/*
 * A column under a shelf rests between the shelf's draft and the bed: its
 * resting thickness D is the bed's depth less the draft, and an edge
 * passes water from the deeper of its two drafts down to its sill, or
 * through the sill floor where that is less: across a cell the shelf's
 * base slopes, and the water beneath it follows.
 */
export function restingColumns(mesh, bed, draft, edgeOcean, edgeSill, floor) {
  const D = Float64Array.from(bed, (d, i) => d - draft[i]), sillEdge = edgeSills(mesh, bed, edgeOcean, edgeSill, floor);
  for (let e = 0; e < mesh.nEdges; e++) { const top = Math.max(draft[mesh.cellsOnEdge[2 * e]], draft[mesh.cellsOnEdge[2 * e + 1]]); if (top > 0) sillEdge[e] = Math.max(edgeOcean[e] ? floor : 0, sillEdge[e] - top); }
  return { D, sillEdge };
}

/*
 * The weight per unit area (kg/m²) of the water from the surface down to a
 * shelf's draft in the profile sample(z) → [T, S] under the equation of
 * state density(T, S): the shelf's load when it floats in that water.
 */
export const BRINE_PLUME = { fraction: 0.7, exponent: 5, densityExcess: 0.05, maxDepth: 500 };
export function brinePlumeOptions(option) {
  if (!option) return null;
  const o = { ...BRINE_PLUME, ...(option === true ? {} : option) };
  if (!(o.fraction > 0 && o.fraction <= 1) || !(o.exponent >= 0 && o.exponent < Infinity) || !(o.densityExcess > 0 && o.densityExcess < Infinity) || !(o.maxDepth > 0 && o.maxDepth < Infinity)) {
    throw new Error(`brinePlume takes fraction in (0, 1], non-negative exponent, positive densityExcess and maxDepth, not ${o.fraction}, ${o.exponent}, ${o.densityExcess} and ${o.maxDepth}`);
  }
  return o;
}

export function displacedWeight(draft, sample, density = seawaterDensity, n = 64) {
  let sum = 0;
  for (let m = 0; m < n; m++) { const z = (m + 0.5) * draft / n, [t, s] = sample(z); sum += density(t, s, z); }
  return sum * draft / n;
}

export function wettedLayer(h, L, C, i, thinnest = 1e-6) {
  let n = i;
  while (n + C < L * C && !(h[n] > thinnest)) n += C;
  return n;
}

export function layerMeans(saved, layers, C) {
  const whole = (name) => saved[name] && saved[name].length === layers * C;
  const [Q, W, heatReference, saltReference] = whole('Q') && whole('W') ? [saved.Q, saved.W, 0, 0] : whole('Qref') && whole('Wref') ? [saved.Qref, saved.Wref, HEAT_REFERENCE, SALT_REFERENCE] : [];
  const mean = (store, reference, value) => (n) => (store && saved.h[n] > 0 ? (store[n] + reference * saved.h[n]) / saved.h[n] : value[n]);
  return [mean(Q, heatReference, saved.T), mean(W, saltReference, saved.S)];
}

export const ICEBERG_MELT = { fraction: 0.85, coastalFraction: 0.15, latMin: -72, latMax: -54, center: -64, sigma: 4.0, minDepth: 500 };
export function icebergWeights(mesh, cellOpen, D) {
  const C = mesh.nCells, deg = 180 / Math.PI, weights = new Float64Array(C);
  let sum = 0;
  for (let i = 0; i < C; i++) {
    if (!cellOpen[i] || !(D[i] > ICEBERG_MELT.minDepth)) continue;
    const latDeg = mesh.latCell[i] * deg;
    if (!(latDeg > ICEBERG_MELT.latMin && latDeg < ICEBERG_MELT.latMax)) continue;
    const z = (latDeg - ICEBERG_MELT.center) / ICEBERG_MELT.sigma;
    const g = Math.exp(-0.5 * z * z);
    weights[i] = g;
    sum += mesh.areaCell[i] * g;
  }
  if (sum > 0) for (let i = 0; i < C; i++) weights[i] /= sum;
  return { weights, active: sum > 0 };
}

export function createOcean(mesh, {
  minimumDepth = 50, flatDepth = 4000, thermoclineTilt = 0.3,
  salinityProfile = (lat) => 34 + 2 * Math.exp(-(((Math.abs(lat) * 180 / Math.PI - 25) / 20) ** 2)),
  density = 1025, specificHeat = 3985, referenceS = 35, gravity = 9.81,
  vorticityCentring = 0.5, iceStressTransmission = 0.8, iceSalinity = 5, iceDensity = 917, latentHeatFusion = 3.34e5, langmuir = 2, langmuirIce = 'tanh',
  momentumDepth = 50, shearViscosity = 1e-2, interiorShear = 'lmd94', lmd94Viscosity = LMD94_VISCOSITY, backgroundViscosity = 1e-4, bottomDrag = 3e-3, topDrag = 2.5e-3, closureHours = 12, closureSpacing = CLOSURE_SPACING, closureScale = 1, everySteps = 4,
  eddyDiffusivity = 1000, eddyTaperDepth = 200, eddyStructure = 'uniform', penetration = 'IB',
  geography = null, bathymetry = null, edgeSill = undefined, sillFloor = minimumDepth, buffers = null, climatology = null,
  vertical = 'hybrid', generator = 'hybrid', deepLayerMinima = 'default', layerTable = null, regridTime = 0, minimumLayer = H_MIN, modeDepth = MODE_DEPTH, mstar = 1.25, ekmanFactor = 0.5, rotationLimit = 'rh18', mstarScheme = 'rh18', langmuirScheme = 'rescale', nstar = 0.2, backgroundDiffusivity = 1e-5, convectiveDiffusivity = 0.1, convectivePe = 'centered', saltTiming = 'before',
  backgroundLatitude = 'equatorial', equatorialDiffusivity = 1e-6,
  tracerAdvection = 'third', shearDiffusivity = SHEAR_DIFFUSIVITY, shearDiffusivityCap = 4000, shearDiffusivityResolution = false, isoneutralDiffusion = true, isoneutralLayers = 'fixed', lateralDiffusionSpeed = HYCOM_DIFFUSION_SPEED,
  edgeTransport = 'kept', edgeThickness = 'upwind', shelfMelt = true, tidalSpeed = SHELF_MELT.tidalSpeed, shelfHeatTransfer = SHELF_MELT.heatTransfer, shelfSaltTransfer = SHELF_MELT.saltTransfer, shelfMeltLayer = 20,
  iceDrift = false, mixedLayerRestratification = true, eddyTracers = 'donor', iceExchange = DEFAULT_ICE_EXCHANGE,
  brinePlume = false, thermobaric = false, thermobaricStability = false, biology = false, icebergMelt = false, riverRouting = false, riverGroundwater = false,
} = {}) {
  const {
    nCells: C, nEdges: E, nVertices: V, maxEdgesOnEdge, nEdgesOnEdge, edgesOnEdge, weightsOnEdge,
    cellsOnEdge, verticesOnEdge, areaCell, dcEdge, dvEdge, fVertex, fEdge, fCell, radius, latCell,
    maxEdges, nEdgesOnCell, edgesOnCell, edgeSignOnCell, cellsOnCell, nEdge,
  } = mesh;
  if (climatology && typeof climatology.columnAt !== 'function') throw new Error('the ocean climatology must be decoded (loadClimatology in ./climatology.module.js) before the ocean is built');
  if (penetration !== null && !JERLOV[penetration]) throw new Error(`penetration is one of ${Object.keys(JERLOV).join(', ')} or null, not ${penetration}`);
  if (typeof biology !== 'boolean') throw new Error(`biology is true or false, not ${biology}`);
  if (typeof icebergMelt !== 'boolean') throw new Error(`icebergMelt is true or false, not ${icebergMelt}`);
  if (typeof riverRouting !== 'boolean') throw new Error(`riverRouting is true or false, not ${riverRouting}`);
  if (typeof riverGroundwater !== 'boolean') throw new Error(`riverGroundwater is true or false, not ${riverGroundwater}`);
  if (riverGroundwater && !riverRouting) throw new Error('riverGroundwater requires riverRouting: true');
  if (vertical !== 'hybrid') throw new Error(`the ocean's vertical coordinate is 'hybrid'; a saved slab ocean is converted on load, not run (vertical ${vertical})`);
  if (langmuir !== 0 && !(langmuir >= 1)) throw new Error(`langmuir caps a factor of at least 1, so it is 0 or at least 1, not ${langmuir}`);
  if (!ROTATION_LIMITS.includes(rotationLimit)) throw new Error(`rotationLimit is one of ${ROTATION_LIMITS.join(', ')}, not ${rotationLimit}`);
  if (!MSTAR_SCHEMES.includes(mstarScheme)) throw new Error(`mstarScheme is one of ${MSTAR_SCHEMES.join(', ')}, not ${mstarScheme}`);
  if (!LANGMUIR_SCHEMES.includes(langmuirScheme)) throw new Error(`langmuirScheme is one of ${LANGMUIR_SCHEMES.join(', ')}, not ${langmuirScheme}`);
  if (langmuirScheme === 'rescale' && mstarScheme !== 'rh18') throw new Error("langmuirScheme 'rescale' multiplies the m* of mstarScheme 'rh18'");
  if (!LANGMUIR_ICE.includes(langmuirIce)) throw new Error(`langmuirIce is one of ${LANGMUIR_ICE.join(', ')}, not ${langmuirIce}`);
  const advection = tracerAdvection;
  if (!TRACER_ADVECTIONS.includes(advection)) throw new Error(`tracerAdvection is one of ${TRACER_ADVECTIONS.join(', ')}, not ${advection}`);
  if (!EDGE_TRANSPORTS.includes(edgeTransport)) throw new Error(`edgeTransport is one of ${EDGE_TRANSPORTS.join(', ')}, not ${edgeTransport}`);
  if (!EDGE_THICKNESSES.includes(edgeThickness)) throw new Error(`edgeThickness is one of ${EDGE_THICKNESSES.join(', ')}, not ${edgeThickness}`);
  const upwindEdge = edgeThickness === 'upwind';
  if (!EDDY_TRACERS.includes(eddyTracers)) throw new Error(`eddyTracers is one of ${EDDY_TRACERS.join(', ')}, not ${eddyTracers}`);
  if (eddyTracers === 'third' && advection !== 'third') throw new Error("eddyTracers 'third' reads the beyond cells of tracerAdvection 'third'");
  const beyond = advection === 'third' ? beyondCells(mesh) : null;
  const shearDiffusion = shearDiffusivity;
  if (!(shearDiffusion >= 0) || !(shearDiffusivityCap > 0)) throw new Error(`shearDiffusivity is a non-negative coefficient and shearDiffusivityCap a positive diffusivity, not ${shearDiffusion} and ${shearDiffusivityCap}`);
  if (advection === 'third' && !(shearDiffusion > 0)) throw new Error('the limited third-order tracer flux admits grid-scale noise that the shear-scaled diffusion of the surface layers damps, so tracerAdvection third needs shearDiffusivity above zero');
  const shearResolve = shearResolutionOptions(shearDiffusivityResolution), shearScale = shearResolve ? shearResolution(mesh, shearResolve) : null;
  const isoneutral = isoneutralOptions(isoneutralDiffusion);
  if (!INTERIOR_SHEARS.includes(interiorShear)) throw new Error(`interiorShear is one of ${INTERIOR_SHEARS.join(', ')}, not ${interiorShear}`);
  if (!CONVECTIVE_PES.includes(convectivePe)) throw new Error(`convectivePe is one of ${CONVECTIVE_PES.join(', ')}, not ${convectivePe}`);
  if (!SALT_TIMINGS.includes(saltTiming)) throw new Error(`saltTiming is one of ${SALT_TIMINGS.join(', ')}, not ${saltTiming}`);
  if (!DEEP_LAYER_MINIMA.includes(deepLayerMinima)) throw new Error(`deepLayerMinima is one of ${DEEP_LAYER_MINIMA.join(', ')}, not ${deepLayerMinima}`);
  if (!ISONEUTRAL_LAYERS.includes(isoneutralLayers)) throw new Error(`isoneutralLayers is one of ${ISONEUTRAL_LAYERS.join(', ')}, not ${isoneutralLayers}`);
  if (!EDDY_STRUCTURES.includes(eddyStructure)) throw new Error(`eddyStructure is one of ${EDDY_STRUCTURES.join(', ')}, not ${eddyStructure}`);
  if (!(lmd94Viscosity >= 0 && lmd94Viscosity < Infinity)) throw new Error(`lmd94Viscosity is a non-negative viscosity, not ${lmd94Viscosity}`);
  if (!BACKGROUND_LATITUDES.includes(backgroundLatitude)) throw new Error(`backgroundLatitude is one of ${BACKGROUND_LATITUDES.join(', ')}, not ${backgroundLatitude}`);
  if (!(equatorialDiffusivity >= 0)) throw new Error(`equatorialDiffusivity is a non-negative diffusivity, not ${equatorialDiffusivity}`);
  const backgroundKappa = backgroundLatitude === 'uniform' ? null : backgroundDiffusivities(mesh, backgroundLatitude, backgroundDiffusivity, equatorialDiffusivity);
  const lateralSpeed = lateralDiffusionSpeed;
  if (!(lateralSpeed >= 0)) throw new Error(`lateralDiffusionSpeed is a non-negative velocity scale, not ${lateralSpeed}`);
  const table = layerTable ?? (deepLayerMinima === 'compact' ? COMPACT_HYBRID_LAYERS : HYBRID_LAYERS);
  const L = table.K, isoCount = isoneutralLayers === 'all' ? L - 1 : table.fixed, g = gravity, rho0 = density, rhoCp = density * specificHeat;
  const rho = Array.from(table.densities);
  const labels = Array.from(table.densities);
  const labelS = rho.map((r) => { const j = LAYER_DENSITIES.indexOf(r); return j >= 0 ? LAYER_SALINITIES[j] : referenceS; });
  const labelT = rho.map((r, k) => Math.max(FREEZING_POINT, labelTemperature(r, labelS[k])));
  let spacing = 0, minSpacing = Infinity;
  for (let e = 0; e < E; e++) { spacing += dcEdge[e]; minSpacing = Math.min(minSpacing, dcEdge[e]); }
  spacing /= E;
  if (!(closureScale >= 0 && closureScale < Infinity)) throw new Error(`closureScale is a non-negative factor on the ∇⁴ closure, not ${closureScale}`);
  const nu4 = closureCoefficient(spacing, closureHours, closureSpacing) * closureScale;
  const restrat = restratificationOptions(mixedLayerRestratification);
  const plume = brinePlumeOptions(brinePlume);
  const transfer = iceExchangeOptions(iceExchange), turbulent = transfer.turbulent;
  const eddyKappa = eddyDiffusivities(mesh, eddyDiffusivity), eddyLimit = eddyDiffusivity > 0 || restrat ? eddyDiffusionLimit(mesh) : 0, eddyFirst = restrat ? 0 : 1;
  const restratScale = restrat ? restratificationScale(mesh, restrat) : null;
  let eddy = null;

  const { water, cellOcean, shelf, cellOpen, draft } = oceanCells(C, geography);
  const edgeOcean = water ? water.edgeOcean : new Uint8Array(E).fill(1);
  const outlet = runoffOutlets(mesh, geography);
  const riverNet = riverRouting ? buildRiverNetwork(mesh, geography) : null;
  const bed = bathymetry ? Float64Array.from(bathymetry, (d, i) => (cellOcean[i] ? d : 0)) : bathymetryFrom(mesh, water, { minimumDepth, flatDepth });
  const { D, sillEdge } = restingColumns(mesh, bed, draft, edgeOcean, edgeSill === undefined ? (water ? water.edgeSill ?? null : null) : edgeSill, sillFloor);
  const shelfEdge = Float64Array.from({ length: E }, (_, e) => 0.5 * (shelf[mesh.cellsOnEdge[2 * e]] + shelf[mesh.cellsOnEdge[2 * e + 1]])), hasShelves = shelf.some((s) => s);
  const loadDensity = thermobaric ? inSituDensity : seawaterDensity;
  const labelTau = labelT.map((t, k) => thermobaricSlope(t, labelS[k]));
  let deepest = 0;
  for (let i = 0; i < C; i++) deepest = Math.max(deepest, D[i]);
  const substepLimit = 0.35 * minSpacing / Math.sqrt(g * Math.max(deepest, 1));
  const inertialLimit = inertialStepLimit(mesh);

  const adopting = !!(buffers && buffers.h);
  const shared = (name, n) => new Float64Array(buffers && buffers[name] ? buffers[name] : new SharedArrayBuffer(8 * n));
  const h = shared('h', L * C), u = shared('u', L * E), Q = shared('Q', L * C), W = shared('W', L * C);
  const state = [h, u, Q, W];
  const eta = shared('eta', C);
  const T0 = new Float64Array(C), S0 = new Float64Array(C), rhoMl = shared('rhoMl', C), previousT0 = new Float64Array(C), surfaceIn = new Float64Array(C), iceVolume = new Float64Array(C), previousVolume = new Float64Array(C);
  let seaCover = null, seaShortwave = null;
  let seaWater = turbulent ? new Float64Array(C) : null, seaConductance = turbulent ? new Float64Array(C) : null, pendingHeld = null;
  const nutrients = biology ? shared('nutrients', C) : null, chlorophyll = biology ? shared('chlorophyll', C) : null, river = biology ? shared('river', C) : null;
  const riverStorage = riverRouting ? shared('riverStorage', C) : null, riverDischarge = riverRouting ? shared('riverDischarge', C) : null, riverOut = riverRouting ? new Float64Array(C) : null;
  const riverGroundwaterStore = riverGroundwater ? shared('riverGroundwater', C) : null;
  const drift = iceDrift ? createIceDrift(mesh, iceDrift, { cellOpen, edgeOcean, waterDensity: rho0, iceDensity, gravity: g, previousVolume, beyond, limited: limitedEdgeValue }) : null;
  const capacity = shared('capacity', C);
  if (!adopting) capacity.fill(rhoCp * table.depths[1]);
  const transmission = shared('transmission', C), penetrated = shared('penetrated', C), shares = new Float64Array(L);
  const waves = shared('waves', C);
  if (!(buffers && buffers.waves)) waves.fill(1);
  const stress = shared('stress', E), fresh = new Float64Array(C), calved = new Float64Array(C);
  const heatIn = shared('heatIn', C), saltIn = shared('saltIn', C), lightIn = new Float64Array(C);
  const iced = new Uint8Array(C);
  const hEdge = shared('hEdge', L * E), pressure = shared('pressure', L * C), flux = new Float64Array(E), fluxPV = new Float64Array(E), tracerFlux = new Float64Array(E), edgeS = new Float64Array(E);
  const T = new Float64Array(C), S = new Float64Array(C);
  const zeta = new Float64Array(V), qEdge = new Float64Array(E);
  const K = new Float64Array(C), gradPhi = new Float64Array(E), gradEta = shared('gradEta', E);
  const lap = new Float64Array(E), lap2 = new Float64Array(E), divScratch = new Float64Array(C), curlScratch = new Float64Array(V);
  const slow = shared('baroSlow', E), U = shared('baroU', E), depthEdge = shared('baroDepth', E), etaB = shared('baroEta', C), avgU = shared('baroAvgU', E), avgEta = shared('baroAvgEta', C);
  const countBuffer = buffers && buffers.counts ? buffers.counts : new SharedArrayBuffer(16), counts = new Int32Array(countBuffer);
  const stages = [0, 1, 2, 3].map((s) => [shared(`stage${s}h`, L * C), shared(`stage${s}u`, L * E), shared(`stage${s}Q`, L * C), shared(`stage${s}W`, L * C)]);
  const trial = [shared('trialh', L * C), shared('trialu', L * E), shared('trialQ', L * C), shared('trialW', L * C)];
  const params = shared('params', 8);
  if (!adopting) { params[0] = 1 / 3600; params[1] = 3600; }
  const buoyancyLoss = new Float64Array(C);
  let counter = 0, limited = 0, initialised = false, layerRunner = null, columnRunner = null, dried = 0;
  let upwellingMemory = null, upwellingFolds = 0, upwellingTime = NaN, upwellingStale = false;
  const upwellingColumn = new Float64Array(L);
  const restartUpwelling = () => { upwellingFolds = 0; upwellingTime = NaN; upwellingStale = false; };
  const relaxRate = () => params[0];
  const shelfLoad = shared('shelfLoad', C);
  const melted = shared('melted', C), meltBase = shared('meltBase', C), shelfMelted = shared('shelfMelted', C), shelfDraw = shared('shelfDraw', C);
  const meltOn = shelfMelt && shelf.some((s) => s), meltPool = (i) => (fCell[i] < 0 ? 0 : 1), meltConstants = { rho0, rhoCp, latentHeat: latentHeatFusion, heatTransfer: shelfHeatTransfer, saltTransfer: shelfSaltTransfer };
  const bergBelt = icebergMelt ? icebergWeights(mesh, cellOpen, D) : null, bergWeight = bergBelt ? bergBelt.weights : null, bergActive = !!(bergBelt && bergBelt.active);
  const shelfBudget = { discharge: [0, 0], melt: [0, 0], moved: [0, 0], drawn: [0, 0], keep: [1, 1], share: [0, 0] };
  const layerTau = thermobaric ? shared('layerTau', L * C) : null;
  const layerRho = shared('layerRho', L * C), columnAbove = shared('columnAbove', L * C), targetZ = shared('targetZ', (L + 1) * C), viscosity = shared('viscosity', L * C), edgeBottom = shared('edgeBottom', E);
  const mixedDepths = shared('mixedDepths', C), boundaryDepths = shared('boundaryDepths', C);
  const isoKappa = isoneutral ? shared('isoKappa', isoCount * C) : null, isoColumn = isoneutral ? new Float64Array(isoCount) : null;
  const isoScratch = isoneutral ? { kappa: [0, 1, 2].map(() => new Float64Array(E)), depth: new Float64Array(2 * C), triad: new Float64Array(16), top: new Float64Array(2 * C), bottom: new Float64Array(2 * C), k33: new Float64Array(C) } : null;
  const mleDepths = restrat ? shared('mleDepths', C) : null, mleThickness = restrat ? shared('mleThickness', C) : null, mleBuoyancy = restrat ? shared('mleBuoyancy', C) : null, mleUstar = restrat ? shared('mleUstar', C) : null;
  const edgeAbove = shared('edgeAbove', L * E), eddyFlux = shared('eddyFlux', L * E), eddyVolume = shared('eddyVolume', L * C), eddyHeat = shared('eddyHeat', L * C), eddySalt = shared('eddySalt', L * C);
  const pvFloor = Float64Array.from(table.minimum, (m) => Math.min(PV_FLOOR, m)), thinEdge = 2 * minimumLayer, tokenEdge = Float64Array.from(table.minimum, (m) => 2 * Math.min(m, table.spacing ?? m)), pinned = new Uint8Array(E);
  const boundaries = labelBoundaries(rho), cs = columnScratch(L);
  const cols = Object.fromEntries(['h', 'T', 'S', 'rho', 'shear', 'kappa', 'nu', 'hNew', 'amount', 'hOld', 'hEdgeNew', 'uCol', 'nuEdge'].map((name) => [name, new Float64Array(L)]));
  cols.z = new Float64Array(L + 1); cols.w = new Float64Array(L + 1); cols.vector = new Float64Array(3 * L);
  const interfaceWeight = (k, i) => (generator === 'isopycnal' ? 1 : generator === 'zstar' ? 0 : Math.min(1, Math.max(0, (h[at(k - 1, i)] - table.minimum[k - 1]) / modeDepth)));

  const eos = seawaterDensity;
  const at = (k, i) => k * C + i;
  const ae = (k, e) => k * E + e;

  /*
   * The top layer, present everywhere, takes the centred thickness at an
   * edge; a layer below takes the smaller of the two, so it never flows
   * into a cell where it has no water, whether the layer has vanished
   * there or the bottom lies above it; and the column is cut at the
   * edge's sill, the layers below it carrying nothing across.
   */
  function edgeColumn(hIn, e, out, base, stride) {
    const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
    out[base] = 0.5 * (hIn[a] + hIn[b]);
    if (upwindEdge) for (let k = 1; k < L; k++) out[base + k * stride] = 0.5 * (hIn[at(k, a)] + hIn[at(k, b)]);
    else for (let k = 1; k < L; k++) out[base + k * stride] = Math.min(hIn[at(k, a)], hIn[at(k, b)]);
    const sill = Math.max(EPS, sillEdge[e] + 0.5 * (eta[a] + eta[b]));
    let above = 0;
    for (let k = 0; k < L; k++) { const hk = out[base + k * stride]; out[base + k * stride] = Math.min(hk, Math.max(0, sill - above)); above += hk; }
  }
  let flowDepth = 0;
  function edgeFlow(thickness, e) {
    const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
    const sill = Math.max(EPS, sillEdge[e] + 0.5 * (eta[a] + eta[b]));
    let above = 0, transport = 0, depth = 0;
    for (let k = 0; k < L; k++) {
      const hk = k === 0 || upwindEdge ? 0.5 * (thickness(k, a) + thickness(k, b)) : Math.min(thickness(k, a), thickness(k, b)), he = Math.min(hk, Math.max(0, sill - above));
      above += hk; transport += he * u[ae(k, e)]; depth += he;
    }
    flowDepth = depth;
    return transport;
  }
  function keepFlow(thickness, e, before) {
    const after = edgeFlow(thickness, e);
    if (!(flowDepth > EPS)) return;
    const shift = (before - after) / flowDepth;
    for (let k = 0; k < L; k++) u[ae(k, e)] += shift;
  }
  const stateThickness = (k, i) => h[at(k, i)], targetThickness = (k, i) => targetZ[(k + 1) * C + i] - targetZ[k * C + i];
  function freeSurface() {
    for (let i = 0; i < C; i++) {
      let sum = 0;
      for (let k = 0; k < L; k++) sum += h[at(k, i)];
      eta[i] = cellOcean[i] ? sum - D[i] : 0;
    }
  }

  /*
   * The fields every layer's tendency reads: each cell-layer's density,
   * the running sums of ρh and h above it, the free-surface gradient and
   * the edge thicknesses with their running sums down the edge column.
   */
  function mixedDepthsAll() {
    const { h: hCol, rho: rhoCol } = cols;
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) { mixedDepths[i] = 0; continue; }
      for (let k = 0; k < L; k++) { hCol[k] = h[at(k, i)]; rhoCol[k] = layerRho[at(k, i)]; }
      mixedDepths[i] = mixedLayerDepth(hCol, rhoCol, L);
    }
  }
  function layerDensitiesAll(hIn = h, QIn = Q, WIn = W) {
    for (let k = 0; k < L; k++) for (let i = 0; i < C; i++) { const n = at(k, i), hv = hIn[n]; layerRho[n] = hv > 1e-6 ? eos(QIn[n] / hv, WIn[n] / hv) : rho[k]; }
    if (layerTau) for (let k = 0; k < L; k++) for (let i = 0; i < C; i++) { const n = at(k, i), hv = hIn[n]; layerTau[n] = hv > 1e-6 ? thermobaricSlope(QIn[n] / hv, WIn[n] / hv) : labelTau[k]; }
    for (let i = 0; i < C; i++) rhoMl[i] = layerRho[i];
  }
  function prepareCells(from, to, input) {
    const [hIn, , QIn, WIn] = input;
    for (let i = from; i < to; i++) {
      let weighted = shelfLoad[i], total = draft[i];
      for (let k = 0; k < L; k++) {
        const n = at(k, i), hv = hIn[n];
        layerRho[n] = hv > 1e-6 ? eos(QIn[n] / hv, WIn[n] / hv) : rho[k];
        pressure[n] = weighted; columnAbove[n] = total;
        if (layerTau) {
          layerTau[n] = hv > 1e-6 ? thermobaricSlope(QIn[n] / hv, WIn[n] / hv) : labelTau[k];
          weighted += (layerRho[n] + layerTau[n] * (total + 0.5 * hv)) * hv;
        } else weighted += layerRho[n] * hIn[n];
        total += hIn[n];
      }
      rhoMl[i] = layerRho[i];
    }
  }
  function prepareEdges(from, to, input) {
    const [hIn] = input;
    for (let e = from; e < to; e++) {
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
      gradEta[e] = (eta[b] - eta[a]) / dcEdge[e];
      edgeColumn(hIn, e, hEdge, e, E);
      let sum = 0, floor = 0;
      for (let k = 0; k < L; k++) {
        const he = hEdge[ae(k, e)], na = at(k, a), nb = at(k, b);
        edgeAbove[ae(k, e)] = sum;
        sum += he;
        const ra = columnAbove[na] - draft[a], rb = columnAbove[nb] - draft[b];
        if (k === 0 || !(he <= thinEdge || (he <= tokenEdge[k] && !(Math.min(ra + hIn[na], rb + hIn[nb]) > Math.max(ra, rb))))) floor = sum;
      }
      edgeBottom[e] = floor;
    }
  }
  function prepare(input) {
    if (columnRunner) { const useTrial = input === trial ? 1 : 0; columnRunner('prepareCells', useTrial); columnRunner('prepareEdges', useTrial); return; }
    prepareCells(0, C, input);
    prepareEdges(0, E, input);
  }

  function tendency(input, out, stage = 0) {
    if (isoneutral) params[7] = stage;
    prepare(input);
    if (layerRunner) layerRunner(input === trial ? 1 : 0, stages.indexOf(out));
    else tendencyLayers(input, out, 0, L);
  }

  function alongKappa(l, uIn, out) {
    const sheared = shearDiffusion > 0 && l < table.fixed;
    if (sheared) curl(mesh, uIn.subarray(l * E, (l + 1) * E), zeta);
    for (let e = 0; e < E; e++) {
      const dc = dcEdge[e];
      out[e] = lateralSpeed * dc + (sheared ? Math.min(shearDiffusivityCap, shearDiffusion * Math.abs(0.5 * (zeta[verticesOnEdge[2 * e]] + zeta[verticesOnEdge[2 * e + 1]])) * dc * dc) * (shearScale ? shearScale[e] : 1) : 0);
    }
  }
  function isoColumnAt(i) {
    for (let k = 0; k < isoCount; k++) isoColumn[k] = isoKappa[k * C + i];
    return isoColumn;
  }
  /*
   * Layer k's share of isoneutralDiffusion (see ISONEUTRAL): for a fixed
   * layer the triad flux through its edges and the κS² diffusivity of the
   * interface below it, and for every layer to the first isopycnal one the
   * cross-term transport through its top and bottom, each interface's
   * computed alike by the two layers it parts.
   */
  function isoneutralLayer(k, input, dQ, dW) {
    const [hIn, uIn, QIn, WIn] = input, F = isoCount, { slopeCap: cap, slopeWidth: width, boundaryTaper } = isoneutral, thin = 2 * minimumLayer, reach = cap + 10 * width;
    const { kappa: rows, depth, triad: tri, top, bottom, k33 } = isoScratch, oc = k * C;
    const valueT = (l, c) => { const n = l * C + c, hv = hIn[n]; return hv > 1e-6 ? QIn[n] / hv : labelT[l]; };
    const valueS = (l, c) => { const n = l * C + c, hv = hIn[n]; return hv > 1e-6 ? WIn[n] / hv : labelS[l]; };
    for (let i = 0; i < C; i++) { let z = 0; for (let j = 0; j < k; j++) z += hIn[j * C + i]; depth[i] = z; depth[C + i] = z + hIn[oc + i]; }
    for (let l = Math.max(0, k - 1); l <= Math.min(k + 1, F - 1); l++) alongKappa(l, uIn, rows[l - k + 1]);
    let s1 = 0, s2 = 0;
    const slopeAt = (c, l, m, dT, dS, dc) => {
      s1 = 0; s2 = 0;
      const hu = hIn[(m - 1) * C + c], hl = hIn[m * C + c];
      if (!(cap > 0 && hu > thin && hl > thin)) return;
      const Tc = valueT(l, c), Sc = valueS(l, c), alpha = expansionOf(Tc, Sc), beta = contractionOf(Tc, Sc);
      const rx = (beta * dS - alpha * dT) / dc, rz = (beta * (valueS(m - 1, c) - valueS(m, c)) - alpha * (valueT(m - 1, c) - valueT(m, c))) / (0.5 * (hu + hl));
      if (!(-rz > NEUTRAL_STRATIFICATION && -rz * reach > Math.abs(rx))) return;
      const slope = -rx / rz;
      s1 = slope / (1 + Math.exp(2 * (Math.abs(slope) - cap) / width)); s2 = s1 * slope;
    };
    const hDiff = (l, e, a, b) => (upwindEdge && l > 0 ? Math.min(hEdge[l * E + e], Math.min(hIn[l * C + a], hIn[l * C + b])) : hEdge[l * E + e]);
    const triad = (c, a, b, e, l, m, dT, dS, dc, o) => {
      tri[o] = 0; tri[o + 1] = 0; tri[o + 2] = 0; tri[o + 3] = 0;
      if (m < 1 || m >= L) return;
      const hu = hIn[(m - 1) * C + c], hl = hIn[m * C + c];
      if (!(hu > thin && hl > thin)) return;
      const z = depth[(m - k) * C + c], layer = boundaryDepths[c], dz = 0.5 * (hu + hl);
      if (boundaryTaper && layer > z) {
        let base = m, below = z;
        while (base < F && below < layer) below += hIn[base++ * C + c];
        if (hDiff(base - 1, e, a, b) > thin) slopeAt(c, base - 1, base, valueT(base - 1, b) - valueT(base - 1, a), valueS(base - 1, b) - valueS(base - 1, a), dc);
        else { s1 = 0; s2 = 0; }
        const r = z / layer;
        s1 *= r; s2 *= r * r;
      } else slopeAt(c, l, m, dT, dS, dc);
      tri[o] = s1 * (valueT(m - 1, c) - valueT(m, c)) / dz; tri[o + 1] = s1 * (valueS(m - 1, c) - valueS(m, c)) / dz; tri[o + 2] = s1 / dz; tri[o + 3] = s2 / dz;
    };
    const transport = (m, out, kappa33) => {
      out.fill(0);
      if (kappa33) kappa33.fill(0);
      if (m < 1 || m > F) return;
      for (let e = 0; e < E; e++) {
        if (!edgeOcean[e]) continue;
        const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], dc = dcEdge[e], dv = dvEdge[e];
        for (let l = m - 1; l <= m && l < F; l++) {
          const dT = valueT(l, b) - valueT(l, a), dS = valueS(l, b) - valueS(l, a), weight = 0.25 * rows[l - k + 1][e] * dv * hDiff(l, e, a, b);
          for (let side = 0; side < 2; side++) {
            const c = side ? b : a;
            triad(c, a, b, e, l, m, dT, dS, dc, 0);
            out[c] -= weight * tri[2] * dT; out[C + c] -= weight * tri[2] * dS;
            if (kappa33) kappa33[c] += weight * dc * tri[3];
          }
        }
      }
    };
    transport(k, top, null);
    transport(k + 1, bottom, k < F ? k33 : null);
    if (k < F) {
      const kap = rows[1], oe = k * E;
      for (let e = 0; e < E; e++) {
        const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], dc = dcEdge[e];
        const weight = edgeOcean[e] ? kap[e] * hDiff(k, e, a, b) / dc : 0, dT = T[b] - T[a], dS = S[b] - S[a];
        let turnT = 0, turnS = 0;
        if (weight) {
          triad(a, a, b, e, k, k, dT, dS, dc, 0); triad(a, a, b, e, k, k + 1, dT, dS, dc, 4); triad(b, a, b, e, k, k, dT, dS, dc, 8); triad(b, a, b, e, k, k + 1, dT, dS, dc, 12);
          turnT = 0.25 * dc * (((tri[0] + tri[4]) + tri[8]) + tri[12]);
          turnS = 0.25 * dc * (((tri[1] + tri[5]) + tri[9]) + tri[13]);
        }
        tracerFlux[e] = -weight * (dT + turnT); edgeS[e] = -weight * (dS + turnS);
      }
      divergence(mesh, tracerFlux, divScratch);
      for (let i = 0; i < C; i++) dQ[oc + i] -= divScratch[i];
      divergence(mesh, edgeS, divScratch);
      for (let i = 0; i < C; i++) dW[oc + i] -= divScratch[i];
      const stage = params[7], share = stage > 0 ? (stage === 2 || stage === 3 ? 2 : 1) / 6 : 1, kept = stage > 1;
      for (let i = 0; i < C; i++) isoKappa[oc + i] = (kept ? isoKappa[oc + i] : 0) + share * (k33[i] / areaCell[i]);
    }
    for (let i = 0; i < C; i++) { dQ[oc + i] += (bottom[i] - top[i]) / areaCell[i]; dW[oc + i] += (bottom[C + i] - top[C + i]) / areaCell[i]; }
  }

  /*
   * The layers' tendencies, kFrom to kTo, every layer alike, reading the
   * prepared fields and the input state alone so that layers can be
   * computed by any thread in any order; `part` 'tracers' writes only
   * dh, dQ and dW and 'momentum' only du. The flux through an
   * edge is the edge's mean thickness, no more than the donor cell's, times
   * the normal velocity; the potential vorticity's thickness is no less than
   * vorticityCentring times the cells' mean nor than the layer's minimum
   * thickness (PV_FLOOR at most), so the fixed-depth surface layers feel
   * their full Coriolis force; the pressure force is the hydrostatic
   * gradient at fixed depth, −g∇η − (g/ρ₀)Δ[P_k + ρ_k (z − H_k)]/dc with
   * P_k = Σ_{j<k} ρ_j h_j and H_k = Σ_{j<k} h_j the sums above the layer,
   * each cell's layer line taken at the middle z of the depths the layer
   * occupies in both cells, or of the gap between them where it occupies
   * none in common, which is the Montgomery gradient for a class at its
   * label and the layer-mean term ½ h Δρ for a layer at the same depths
   * on both sides. The edge thickness of a layer is the smaller of its
   * two cells', so a layer that has vanished on either side carries next
   * to nothing, and a layer no thicker than twice minimumLayer at an edge,
   * or one that occupies no depth in common between its two cells, each
   * measured down from its column's top, while
   * no thicker than tokenEdge (twice its minimum, at most twice the
   * thermocline spacing: a class held at its floor on one side against
   * water of that class elsewhere in the other column), follows the
   * layer above, relaxing to its velocity here and copied from it after
   * the barotropic shift; the stress is a flux into the top layer; the bottom drag acts on the part
   * of each layer within momentumDepth of the floor, both measured down
   * the edge column's own thicknesses (edgeAbove, edgeBottom); the ∇⁴
   * closure on every layer.
   */
  function tendencyLayers(input, out, kFrom, kTo, part = 'all') {
    const [hIn, uIn, QIn, WIn] = input;
    const [dh, du, dQ, dW] = out;
    const relax = relaxRate(), tracers = part !== 'momentum', momentum = part !== 'tracers';
    for (let k = kFrom; k < kTo; k++) {
      const oc = k * C, oe = k * E;
      for (let e = 0; e < E; e++) {
        const he = hEdge[oe + e], ue = uIn[oe + e];
        fluxPV[e] = edgeOcean[e] ? he * ue : 0;
        if (upwindEdge) {
          if (!edgeOcean[e]) { flux[e] = 0; continue; }
          const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], up = ue > 0 ? a : b;
          const sill = Math.max(EPS, sillEdge[e] + 0.5 * (eta[a] + eta[b]));
          const hUp = Math.max(0, hIn[oc + up]), aUp = columnAbove[oc + up] - draft[up];
          flux[e] = Math.min(hUp, Math.max(0, sill - aUp)) * ue;
        } else {
          flux[e] = edgeOcean[e] ? Math.min(he, Math.max(0, hIn[oc + cellsOnEdge[2 * e + (ue > 0 ? 0 : 1)]])) * ue : 0;
        }
      }
      if (tracers) {
        divergence(mesh, flux, divScratch);
        for (let i = 0; i < C; i++) {
          dh[oc + i] = -divScratch[i];
          const hv = hIn[oc + i];
          if (hv > 1e-6) { T[i] = QIn[oc + i] / hv; S[i] = WIn[oc + i] / hv; } else { T[i] = labelT[k]; S[i] = labelS[k]; }
        }
        if (beyond) {
          for (let e = 0; e < E; e++) {
            const f = flux[e], side = f > 0 ? 0 : 1, up = cellsOnEdge[2 * e + side], down = cellsOnEdge[2 * e + 1 - side], uu = beyond.cell[2 * e + side];
            if (f === 0 || !cellOcean[uu] || hIn[oc + uu] <= 1e-6 || hIn[oc + down] <= 1e-6) { tracerFlux[e] = f * T[up]; edgeS[e] = S[up]; continue; }
            const dUp = dcEdge[beyond.edge[2 * e + side]], dCentral = dcEdge[e];
            tracerFlux[e] = f * limitedEdgeValue(T, up, down, uu, dUp, dCentral);
            edgeS[e] = limitedEdgeValue(S, up, down, uu, dUp, dCentral);
          }
          divergence(mesh, tracerFlux, divScratch);
          for (let i = 0; i < C; i++) dQ[oc + i] = -divScratch[i];
          for (let e = 0; e < E; e++) tracerFlux[e] = flux[e] * edgeS[e];
        } else {
          for (let e = 0; e < E; e++) tracerFlux[e] = flux[e] * T[cellsOnEdge[2 * e + (flux[e] > 0 ? 0 : 1)]];
          divergence(mesh, tracerFlux, divScratch);
          for (let i = 0; i < C; i++) dQ[oc + i] = -divScratch[i];
          for (let e = 0; e < E; e++) tracerFlux[e] = flux[e] * S[cellsOnEdge[2 * e + (flux[e] > 0 ? 0 : 1)]];
        }
        divergence(mesh, tracerFlux, divScratch);
        for (let i = 0; i < C; i++) dW[oc + i] = -divScratch[i];
        if (!(isoneutral && k < isoCount) && ((shearDiffusion > 0 && k < table.fixed) || lateralSpeed > 0)) {
          const sheared = shearDiffusion > 0 && k < table.fixed;
          if (sheared) curl(mesh, uIn.subarray(oe, oe + E), zeta);
          for (let e = 0; e < E; e++) {
            const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], dc = dcEdge[e];
            const kappa = lateralSpeed * dc + (sheared ? Math.min(shearDiffusivityCap, shearDiffusion * Math.abs(0.5 * (zeta[verticesOnEdge[2 * e]] + zeta[verticesOnEdge[2 * e + 1]])) * dc * dc) * (shearScale ? shearScale[e] : 1) : 0);
            const hD = upwindEdge && k > 0 ? Math.min(hEdge[oe + e], Math.min(hIn[oc + a], hIn[oc + b])) : hEdge[oe + e];
            const weight = edgeOcean[e] ? kappa * hD / dc : 0;
            tracerFlux[e] = -weight * (T[b] - T[a]); edgeS[e] = -weight * (S[b] - S[a]);
          }
          divergence(mesh, tracerFlux, divScratch);
          for (let i = 0; i < C; i++) dQ[oc + i] -= divScratch[i];
          divergence(mesh, edgeS, divScratch);
          for (let i = 0; i < C; i++) dW[oc + i] -= divScratch[i];
        }
        if (isoneutral && k <= isoCount) isoneutralLayer(k, input, dQ, dW);
        for (let i = 0; i < C; i++) if (!cellOcean[i]) { dh[oc + i] = 0; dQ[oc + i] = 0; dW[oc + i] = 0; }
      }
      if (!momentum) continue;
      curl(mesh, uIn.subarray(oe, oe + E), zeta);
      for (let e = 0; e < E; e++) {
        const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
        qEdge[e] = 0.5 * (zeta[verticesOnEdge[2 * e]] + fVertex[verticesOnEdge[2 * e]] + zeta[verticesOnEdge[2 * e + 1]] + fVertex[verticesOnEdge[2 * e + 1]]) / Math.max(hEdge[oe + e], vorticityCentring * 0.5 * (hIn[oc + a] + hIn[oc + b]), pvFloor[k]);
      }
      kineticEnergy(mesh, uIn.subarray(oe, oe + E), K);
      gradient(mesh, K, gradPhi);
      for (let e = 0; e < E; e++) {
        let sum = 0;
        for (let s = 0; s < nEdgesOnEdge[e]; s++) {
          const other = edgesOnEdge[maxEdgesOnEdge * e + s];
          sum += weightsOnEdge[maxEdgesOnEdge * e + s] * dvEdge[other] * fluxPV[other] * 0.5 * (qEdge[e] + qEdge[other]);
        }
        const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], na = oc + a, nb = oc + b;
        const Ha = columnAbove[na], Hb = columnAbove[nb], top = Math.max(Ha, Hb), bottom = Math.min(Ha + hIn[na], Hb + hIn[nb]);
        const zR = bottom > top ? 0.5 * (top + bottom) : 0.5 * (Ha + 0.5 * hIn[na] + Hb + 0.5 * hIn[nb]);
        const layerForce = layerTau
          ? pressure[nb] + (layerRho[nb] + 0.5 * layerTau[nb] * (zR + Hb)) * (zR - Hb) - pressure[na] - (layerRho[na] + 0.5 * layerTau[na] * (zR + Ha)) * (zR - Ha)
          : pressure[nb] + layerRho[nb] * (zR - Hb) - pressure[na] - layerRho[na] * (zR - Ha);
        du[oe + e] = sum / dcEdge[e] - gradPhi[e] - g * gradEta[e] - g / rho0 * layerForce / dcEdge[e];
        const he = hEdge[oe + e];
        const ra = Ha - draft[a], rb = Hb - draft[b];
        pinned[e] = he <= thinEdge || (he <= tokenEdge[k] && !(Math.min(ra + hIn[na], rb + hIn[nb]) > Math.max(ra, rb))) ? 1 : 0;
        if (k === 0) du[e] += stress[e] / rho0 / Math.max(he, minimumLayer) - topDrag * shelfEdge[e] * Math.abs(uIn[e]) * uIn[e] / Math.max(he, minimumLayer);
        const layerTop = edgeAbove[oe + e], floor = edgeBottom[e], dragDepth = Math.min(floor, momentumDepth);
        const overlap = Math.min(layerTop + he, floor) - Math.max(layerTop, floor - dragDepth);
        if (overlap > 0 && dragDepth > 0) du[oe + e] -= bottomDrag * Math.abs(uIn[oe + e]) * uIn[oe + e] * (overlap / dragDepth) / Math.max(he, minimumLayer);
      }
      if (nu4 > 0) {
        laplacianVelocity(mesh, uIn.subarray(oe, oe + E), lap, divScratch, curlScratch);
        laplacianVelocity(mesh, lap, lap2, divScratch, curlScratch);
        for (let e = 0; e < E; e++) du[oe + e] -= nu4 * lap2[e];
      }
      if (k > 0) for (let e = 0; e < E; e++) if (pinned[e]) du[oe + e] = (uIn[ae(k - 1, e)] - uIn[oe + e]) * relax;
      for (let e = 0; e < E; e++) if (!edgeOcean[e]) du[oe + e] = 0;
    }
  }

  function combine(target, base, stage, dt) {
    for (let a = 0; a < state.length; a++) {
      const t = target[a], b = base[a], s = stage[a];
      for (let i = 0; i < t.length; i++) t[i] = b[i] + dt * s[i];
    }
  }

  function baroPrep(from, to) {
    const [, du] = stages[0], activeU = bTrial[1];
    for (let e = from; e < to; e++) {
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
      let sumH = 0, transport = 0, active = 0, forcing = 0;
      for (let k = 0; k < L; k++) {
        const he = hEdge[ae(k, e)], uk = u[ae(k, e)], na = at(k, a), nb = at(k, b);
        const ra = columnAbove[na] - draft[a], rb = columnAbove[nb] - draft[b];
        const isPinned = k > 0 && (he <= thinEdge || (he <= tokenEdge[k] && !(Math.min(ra + h[na], rb + h[nb]) > Math.max(ra, rb))));
        sumH += he; transport += he * uk;
        if (isPinned) forcing += he * du[ae(k, e)];
        else { active += he * uk; forcing += he * (du[ae(k, e)] + g * gradEta[e]); }
      }
      U[e] = edgeOcean[e] ? transport : 0;
      activeU[e] = edgeOcean[e] ? active : 0;
      slow[e] = edgeOcean[e] ? forcing : 0;
      depthEdge[e] = sumH;
    }
  }
  function edgeCoriolis(Ue, e) {
    let sum = 0;
    for (let s = 0; s < nEdgesOnEdge[e]; s++) {
      const other = edgesOnEdge[maxEdgesOnEdge * e + s];
      sum += weightsOnEdge[maxEdgesOnEdge * e + s] * dvEdge[other] * Ue[other] * 0.5 * (fEdge[e] + fEdge[other]);
    }
    return sum / dcEdge[e];
  }
  function baroCoriolis(from, to) {
    for (let e = from; e < to; e++) slow[e] -= edgeCoriolis(bTrial[1], e);
  }
  const STAGE_FACTOR = [0.5, 0.5, 1, 0];
  const baroInput = (s) => (s === 0 ? [etaB, U] : s === 2 ? bTrialB : bTrial);
  const baroOutput = (s) => (s === 1 ? bTrialB : bTrial);
  function baroEdges(from, to) {
    const s = params[4], dtb = params[5], weight = params[6], [etaIn, uIn] = baroInput(s), dU = bStages[s][1], out = baroOutput(s)[1];
    for (let e = from; e < to; e++) {
      const d = edgeOcean[e] ? -g * depthEdge[e] * (etaIn[cellsOnEdge[2 * e + 1]] - etaIn[cellsOnEdge[2 * e]]) / dcEdge[e] + edgeCoriolis(uIn, e) + slow[e] : 0;
      dU[e] = d;
      if (s < 3) out[e] = U[e] + STAGE_FACTOR[s] * dtb * d;
      else { U[e] += dtb / 6 * (bStages[0][1][e] + 2 * bStages[1][1][e] + 2 * bStages[2][1][e] + d); avgU[e] += U[e] * weight; }
    }
  }
  function baroCells(from, to) {
    const s = params[4], dtb = params[5], weight = params[6], [, uIn] = baroInput(s), dEta = bStages[s][0], out = baroOutput(s)[0];
    for (let i = from; i < to; i++) {
      let sum = 0;
      for (let m = 0; m < nEdgesOnCell[i]; m++) { const e = edgesOnCell[maxEdges * i + m]; sum += edgeSignOnCell[maxEdges * i + m] * uIn[e] * dvEdge[e]; }
      const d = cellOcean[i] ? -(sum / areaCell[i]) : 0;
      dEta[i] = d;
      if (s < 3) out[i] = etaB[i] + STAGE_FACTOR[s] * dtb * d;
      else { etaB[i] += dtb / 6 * (bStages[0][0][i] + 2 * bStages[1][0][i] + 2 * bStages[2][0][i] + d); avgEta[i] += etaB[i] * weight; }
    }
  }
  function barotropic(dt) {
    const M = Math.max(1, Math.ceil(dt / substepLimit)), dtb = dt / M;
    params[5] = dtb; params[6] = 1 / M;
    const pass = (name, n, fn) => (columnRunner ? columnRunner(name) : fn(0, n));
    pass('baroPrep', E, baroPrep);
    pass('baroCoriolis', E, baroCoriolis);
    etaB.set(eta); avgU.fill(0); avgEta.fill(0);
    for (let m = 0; m < M; m++) for (let stage = 0; stage < 4; stage++) {
      params[4] = stage;
      pass('baroEdges', E, baroEdges);
      pass('baroCells', C, baroCells);
    }
  }
  const bStages = [0, 1, 2, 3].map((s) => [shared(`baroStage${s}Eta`, C), shared(`baroStage${s}U`, E)]);
  const bTrial = [shared('baroTrialEtaA', C), shared('baroTrialUA', E)], bTrialB = [shared('baroTrialEtaB', C), shared('baroTrialUB', E)];
  function dynamics(dt) {
    const [k1, k2, k3, k4] = stages;
    params[0] = Math.min(1 / 3600, 1 / dt);
    params[1] = dt;
    upwellingStale = true;
    freeSurface();
    tendency(state, k1, 1);
    barotropic(dt);
    combine(trial, state, k1, dt / 2);
    tendency(trial, k2, 2);
    combine(trial, state, k2, dt / 2);
    tendency(trial, k3, 3);
    combine(trial, state, k3, dt);
    tendency(trial, k4, 4);
    const w = dt / 6;
    for (let a = 0; a < state.length; a++) {
      const s = state[a], a1 = k1[a], a2 = k2[a], a3 = k3[a], a4 = k4[a];
      for (let i = 0; i < s.length; i++) s[i] += w * (a1[i] + 2 * a2[i] + 2 * a3[i] + a4[i]);
    }
  }
  function rescaleCells(from, to) {
    for (let i = from; i < to; i++) {
      if (!cellOcean[i]) continue;
      let sum = 0;
      for (let k = 0; k < L; k++) { const n = at(k, i); if (!(h[n] > 0)) { if (h[n] < 0) Atomics.add(counts, 0, 1); h[n] = 0; Q[n] = 0; W[n] = 0; } sum += h[n]; }
      const scale = (D[i] + avgEta[i]) / sum;
      for (let k = 0; k < L; k++) { const n = at(k, i); h[n] *= scale; Q[n] *= scale; W[n] *= scale; }
      eta[i] = avgEta[i];
    }
  }
  function rescale() {
    if (columnRunner) columnRunner('rescale'); else rescaleCells(0, C);
    dried = Atomics.load(counts, 0);
  }
  function shiftEdges(from, to) {
    for (let e = from; e < to; e++) {
      edgeColumn(h, e, hEdge, e, E);
      if (!edgeOcean[e]) continue;
      let sumH = 0, transport = 0, clamped = false;
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
      let Ha = h[a], Hb = h[b];
      for (let k = 1; k < L; k++) {
        const ha = h[at(k, a)], hb = h[at(k, b)], he = hEdge[ae(k, e)];
        if (he < 2 * minimumLayer || (he <= tokenEdge[k] && Math.min(Ha + ha, Hb + hb) <= Math.max(Ha, Hb))) u[ae(k, e)] = u[ae(k - 1, e)];
        Ha += ha; Hb += hb;
      }
      for (let k = 0; k < L; k++) { sumH += hEdge[ae(k, e)]; transport += hEdge[ae(k, e)] * u[ae(k, e)]; }
      const shift = (avgU[e] - transport) / Math.max(sumH, EPS);
      for (let k = 0; k < L; k++) { const n = ae(k, e); u[n] += shift; if (Math.abs(u[n]) > SPEED_LIMIT) { u[n] = Math.sign(u[n]) * SPEED_LIMIT; clamped = true; } }
      if (clamped) Atomics.add(counts, 1, 1);
    }
  }
  function shiftVelocities() {
    Atomics.store(counts, 1, 0);
    if (columnRunner) columnRunner('shift'); else shiftEdges(0, E);
    limited = Atomics.load(counts, 1);
  }
  function step(dt) {
    const parts = Math.max(1, Math.ceil(dt / inertialLimit)), part = dt / parts;
    for (let m = 0; m < parts; m++) {
      dynamics(part);
      rescale();
      if (eddyLimit > 0) eddyTransport(part);
      shiftVelocities();
    }
  }
  const phases = { dynamics, rescale, eddy: eddyTransport, shift: shiftVelocities, regrid, column: columnPhysics };

  function eddyEdges(from, to) {
    const dt = params[1];
    if (!eddy) eddy = { flux: new Float64Array(L), share: new Float64Array(L), mle: new Float64Array(L) };
    const { flux: classFlux, share, mle } = eddy, mixedRes = !!restrat && restrat.residual === 'mixed';
    const kappaLimit = eddyLimit / dt, ramp = (x, width) => Math.max(0, Math.min(1, x / width));
    const allowance = (k, i) => (Math.max(0, h[at(k, i)] - EPS) + EDDY_SLACK) * areaCell[i] / (nEdgesOnCell[i] * dt);
    for (let e = from; e < to; e++) {
      for (let k = 0; k < L; k++) eddyFlux[k * E + e] = 0;
      const kappa = Math.min(eddyKappa[e], kappaLimit);
      if (!edgeOcean[e] || !(kappa > 0 || restrat)) continue;
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
      let shared = 0;
      for (let k = 1; k < L; k++) shared += Math.max(0, Math.min(h[at(k, a)], h[at(k, b)]) - EPS);
      const sill = sillEdge[e] + 0.5 * (eta[a] + eta[b]), coefficient = kappa * dvEdge[e] / dcEdge[e];
      let za = h[a], zb = h[b], aboveA = 0, aboveB = 0, sharedAbove = 0, upper = 0;
      let overturning = 0, inverseDepth = 0, depth = 0, shapeAbove = 0, shapeBelow = 0;
      if (restrat) {
        const front = 0.5 * (mleThickness[a] + mleThickness[b]);
        if (front > EPS && !shelf[a] && !shelf[b]) {
          const ustar = Math.max(RESTRATIFICATION_USTAR_MIN, 0.5 * (mleUstar[a] + mleUstar[b]));
          overturning = restratificationTimescale(Math.abs(fEdge[e]), ustar, front) * restratScale[e] * dvEdge[e] / dcEdge[e] * (mleBuoyancy[b] - mleBuoyancy[a]) * front * front;
          inverseDepth = 1 / front;
        }
        depth = 0.5 * (za + zb);
        shapeBelow = restratificationShape(-depth * inverseDepth);
        if (mixedRes) { mle[0] = overturning * (0 - shapeBelow); classFlux[0] = 0; } else classFlux[0] = overturning * (0 - shapeBelow);
        share[0] = 0;
        shapeAbove = shapeBelow;
      }
      for (let k = 1; k < L; k++) {
        const ha = h[at(k, a)], hb = h[at(k, b)], common = Math.max(0, Math.min(ha, hb) - EPS);
        za += ha; zb += hb;
        aboveA += Math.max(0, ha - EPS); aboveB += Math.max(0, hb - EPS); sharedAbove += common;
        let lower = 0;
        if (k < L - 1) {
          const top = ramp(Math.min(za, zb), eddyTaperDepth);
          const bottom = ramp(Math.min(sill - Math.max(za, zb), shared - sharedAbove), EDDY_BOTTOM_TAPER);
          const ceiling = ramp(Math.max(aboveA, aboveB), THIN);
          lower = -coefficient * top * bottom * ceiling * (zb - za);
          lower *= Math.min(interfaceWeight(k + 1, a), interfaceWeight(k + 1, b));
          if (eddyStructure === 'visbeck') {
            const slope = Math.abs(zb - za) / dcEdge[e];
            lower *= Math.min(VISBECK.maxScale, Math.max(VISBECK.minScale, slope / VISBECK.referenceSlope)) * (slope > VISBECK.slopeCap ? VISBECK.slopeCap / slope : 1);
          }
        }
        const weight = ramp(Math.max(ha, hb) - EPS, THIN);
        classFlux[k] = weight * (lower - upper);
        if (restrat) {
          depth += 0.5 * (ha + hb);
          shapeBelow = mixedRes && k === L - 1 ? 0 : restratificationShape(-depth * inverseDepth);
          if (mixedRes) mle[k] = overturning * (shapeAbove - shapeBelow);
          else classFlux[k] += overturning * (shapeAbove - shapeBelow);
          shapeAbove = shapeBelow;
        }
        share[k] = weight * common;
        upper = lower;
      }
      if (mixedRes) {
        let mleScale = 1;
        for (let k = 0; k < L; k++) {
          const mf = mle[k];
          if (mf !== 0) {
            const allowed = allowance(k, mf > 0 ? a : b);
            if (Math.abs(mf) > allowed) mleScale = Math.min(mleScale, allowed / Math.abs(mf));
          }
        }
        for (let k = 0; k < L; k++) classFlux[k] += mleScale * mle[k];
      }
      let residual = 0, carriers = 0;
      for (let round = 0; ; round++) {
        residual = 0; carriers = 0;
        for (let k = eddyFirst; k < L; k++) { residual += classFlux[k]; carriers += share[k]; }
        if (round === 3 || !(carriers > THIN)) break;
        let held = false;
        for (let k = eddyFirst; k < L; k++) {
          const f = classFlux[k] - residual * share[k] / carriers, allowed = allowance(k, f > 0 ? a : b);
          if (Math.abs(f) > allowed) { classFlux[k] = f > 0 ? allowed : -allowed; share[k] = 0; held = true; }
        }
        if (!held) break;
      }
      if (!(carriers > THIN)) continue;
      let scale = 1;
      for (let k = eddyFirst; k < L; k++) {
        const f = classFlux[k] - residual * share[k] / carriers, allowed = allowance(k, f > 0 ? a : b);
        classFlux[k] = f;
        if (Math.abs(f) > allowed) scale = Math.min(scale, allowed / Math.abs(f));
      }
      for (let k = eddyFirst; k < L; k++) eddyFlux[k * E + e] = scale * classFlux[k];
    }
  }
  const carried = new Float64Array(2);
  function eddyEdgeValues(k, e, f, dt) {
    const side = f > 0 ? 0 : 1, up = cellsOnEdge[2 * e + side], down = cellsOnEdge[2 * e + 1 - side], u = at(k, up), d = at(k, down);
    let T = Q[u] / h[u], S = W[u] / h[u];
    if (h[d] > 1e-6) {
      const Td = Q[d] / h[d], Sd = W[d] / h[d];
      let Tl = T, Sl = S;
      if (eddyTracers === 'centered') { Tl = 0.5 * (T + Td); Sl = 0.5 * (S + Sd); } else {
        const uu = beyond.cell[2 * e + side];
        if (uu >= 0 && cellOcean[uu] && h[at(k, uu)] > 1e-6) {
          const ratio = dcEdge[e] / dcEdge[beyond.edge[2 * e + side]], n = at(k, uu);
          Tl = limitedFaceValue(T, Td, Q[n] / h[n], ratio); Sl = limitedFaceValue(S, Sd, W[n] / h[n], ratio);
        }
      }
      const allowance = (Math.max(0, h[u] - EPS) + EDDY_SLACK) * areaCell[up] / (nEdgesOnCell[up] * dt), blend = Math.max(0, 1 - Math.abs(f) / allowance);
      T += blend * (Tl - T); S += blend * (Sl - S);
    }
    carried[0] = T; carried[1] = S;
  }
  function eddyCells(from, to) {
    const dt = params[1];
    for (let i = from; i < to; i++) {
      for (let k = 0; k < L; k++) { const n = at(k, i); eddyVolume[n] = 0; eddyHeat[n] = 0; eddySalt[n] = 0; }
      if (!cellOcean[i]) continue;
      for (let m = 0; m < nEdgesOnCell[i]; m++) {
        const e = edgesOnCell[maxEdges * i + m], a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], sign = i === b ? 1 : -1;
        for (let k = eddyFirst; k < L; k++) {
          const f = eddyFlux[k * E + e];
          if (f === 0) continue;
          const d = at(k, f > 0 ? a : b), n = at(k, i);
          if (eddyTracers === 'donor') { eddyVolume[n] += sign * f; eddyHeat[n] += sign * (f * Q[d] / h[d]); eddySalt[n] += sign * (f * W[d] / h[d]); continue; }
          eddyEdgeValues(k, e, f, dt);
          eddyVolume[n] += sign * f; eddyHeat[n] += sign * (f * carried[0]); eddySalt[n] += sign * (f * carried[1]);
        }
      }
    }
  }
  function eddyApply(from, to) {
    const dt = params[1];
    for (let i = from; i < to; i++) {
      const factor = dt / areaCell[i];
      for (let k = eddyFirst; k < L; k++) { const n = at(k, i); h[n] += factor * eddyVolume[n]; Q[n] += factor * eddyHeat[n]; W[n] += factor * eddySalt[n]; }
    }
  }
  function restratCells(from, to) {
    const dt = params[1], decay = restrat.decayDays * 86400, keep = decay / (dt + decay), buoyancyPerDensity = g / rho0;
    for (let i = from; i < to; i++) {
      if (!cellOcean[i] || shelf[i]) { mleDepths[i] = 0; mleThickness[i] = 0; mleBuoyancy[i] = 0; mleUstar[i] = 0; continue; }
      const present = boundaryDepths[i], depth = Math.max(present, (1 - keep) * present + keep * mleDepths[i]);
      mleDepths[i] = depth;
      let covered = 0, mass = 0;
      for (let k = 0; k < L && covered < depth; k++) {
        const n = at(k, i), hv = h[n], part = Math.min(hv, depth - covered);
        if (part > 0) { mass += part * (hv > 1e-6 ? eos(Q[n] / hv, W[n] / hv) : rho[k]); covered += part; }
      }
      mleThickness[i] = covered;
      mleBuoyancy[i] = -buoyancyPerDensity * mass / (covered + RESTRATIFICATION_NEGLECT);
      mleUstar[i] = Math.sqrt(stressAt(i) / rho0);
    }
  }
  function eddyTransport(dt) {
    params[1] = dt;
    if (columnRunner) { if (restrat) columnRunner('restratCells'); columnRunner('eddyEdges'); columnRunner('eddyCells'); columnRunner('eddyApply'); return; }
    if (restrat) restratCells(0, C);
    eddyEdges(0, E); eddyCells(0, C); eddyApply(0, C);
  }

  /*
   * The ALE step of the hybrid layers (docs/ocean-hybrid-coordinate.md): each
   * sea column's target interfaces from its generator, then the edges'
   * velocities remapped piecewise-linearly onto the mean of their cells'
   * new thicknesses and the cells' heat and salt remapped by the parabolas,
   * which sets the thicknesses; shiftVelocities then restores the
   * barotropic transport. The column physics follow on the new layers:
   * mixColumn on each sea column with the cell's stress and the shear of
   * its reconstructed velocities, publishing the viscosity profile that the
   * edges' implicit solve of their normal velocity averages from its two
   * cells, and the mixed-layer and boundary-layer depths. Each pass runs
   * over a range of cells or edges (regridTargets, regridEdges,
   * regridCells, columnCells, columnEdges; prepareCells and prepareEdges
   * for the tendency's layer densities, pressure sums, free-surface
   * gradient and edge thicknesses; rescaleCells and shiftEdges; eddyEdges,
   * eddyCells and eddyApply, the eddy transport as each edge's class
   * fluxes, each cell's gather of them with its edges' signs, and their
   * application; baroPrep, baroCoriolis, baroEdges and baroCells, the
   * barotropic sub-stepping with each RK4 stage's trial state written to
   * alternating buffers and the stage, sub-step and averaging weight in
   * params[4..6]; the columns are then rescaled to the sub-step mean of
   * the free surface and shifted to the mean transport, which moves the
   * barotropic mode each step by (1 + 1/M)/2 of its change over the M
   * sub-steps (0.52 at M = 21), so it evolves at about half its rate, but
   * is the only filter the split has, the end-of-window state alone
   * running to the speed limit within months) reading the step's relax
   * from params[2] and dt from params[1], so a column runner
   * (setColumnRunner) can hand the ranges
   * to worker threads that adopt the shared arrays; counts holds the dried
   * and clamped tallies.
   */
  function cellColumn(i, hOut, TOut, SOut) {
    for (let k = 0; k < L; k++) {
      const n = at(k, i), hv = h[n];
      hOut[k] = hv;
      if (hv > 1e-9) { TOut[k] = Q[n] / hv; SOut[k] = W[n] / hv; } else if (k > 0) { TOut[k] = TOut[k - 1]; SOut[k] = SOut[k - 1]; } else { TOut[k] = labelT[k]; SOut[k] = labelS[k]; }
    }
  }
  function regridTargets(from, to) {
    const relax = params[2], { h: hCol, T: TCol, S: SCol, rho: rhoCol, z: zCol, w: wCol } = cols;
    for (let i = from; i < to; i++) {
      if (!cellOcean[i]) continue;
      cellColumn(i, hCol, TCol, SCol);
      layerDensities(TCol, SCol, L, rhoCol);
      targetInterfaces(generator, { h: hCol, rho: rhoCol, K: L, depth: D[i], table, boundaries, hMin: minimumLayer, relax, modeDepth }, zCol, wCol, cs);
      for (let k = 0; k <= L; k++) targetZ[k * C + i] = zCol[k];
    }
  }
  function regridEdges(from, to) {
    const { amount, hOld, hEdgeNew, uCol } = cols, kept = edgeTransport === 'kept';
    for (let e = from; e < to; e++) {
      if (!edgeOcean[e]) continue;
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
      for (let k = 0; k < L; k++) {
        hOld[k] = 0.5 * (h[at(k, a)] + h[at(k, b)]);
        hEdgeNew[k] = 0.5 * (targetZ[(k + 1) * C + a] - targetZ[k * C + a] + targetZ[(k + 1) * C + b] - targetZ[k * C + b]);
        uCol[k] = u[ae(k, e)];
      }
      const before = kept ? edgeFlow(stateThickness, e) : 0;
      remapColumn(hOld, uCol, L, hEdgeNew, amount, cs, { order: 2 });
      for (let k = 0; k < L; k++) u[ae(k, e)] = hEdgeNew[k] > 0 ? amount[k] / hEdgeNew[k] : uCol[k];
      if (kept) keepFlow(targetThickness, e, before);
    }
  }
  function regridCells(from, to) {
    const { h: hCol, T: TCol, S: SCol, hNew, amount } = cols;
    for (let i = from; i < to; i++) {
      if (!cellOcean[i]) continue;
      cellColumn(i, hCol, TCol, SCol);
      for (let k = 0; k < L; k++) hNew[k] = targetZ[(k + 1) * C + i] - targetZ[k * C + i];
      remapColumn(hCol, TCol, L, hNew, amount, cs);
      for (let k = 0; k < L; k++) Q[at(k, i)] = amount[k];
      remapColumn(hCol, SCol, L, hNew, amount, cs);
      for (let k = 0; k < L; k++) { W[at(k, i)] = amount[k]; h[at(k, i)] = hNew[k]; }
    }
  }
  function regrid(dt) {
    params[2] = regridTime > 0 && Number.isFinite(dt) ? Math.min(1, dt / regridTime) : 1;
    if (columnRunner) { columnRunner('targets'); columnRunner('uremap'); columnRunner('remap'); return; }
    regridTargets(0, C);
    regridEdges(0, E);
    regridCells(0, C);
  }
  function cellVectorAt(k, i, out, o) {
    let x = 0, y = 0, z = 0;
    for (let m = 0; m < nEdgesOnCell[i]; m++) {
      const e = edgesOnCell[maxEdges * i + m], w = 0.5 * dcEdge[e] * dvEdge[e] * u[ae(k, e)];
      x += w * nEdge[3 * e]; y += w * nEdge[3 * e + 1]; z += w * nEdge[3 * e + 2];
    }
    out[o] = x / areaCell[i]; out[o + 1] = y / areaCell[i]; out[o + 2] = z / areaCell[i];
  }
  function stressAt(i) {
    let x = 0, y = 0, z = 0;
    for (let m = 0; m < nEdgesOnCell[i]; m++) {
      const e = edgesOnCell[maxEdges * i + m], w = 0.5 * dcEdge[e] * dvEdge[e] * stress[e];
      x += w * nEdge[3 * e]; y += w * nEdge[3 * e + 1]; z += w * nEdge[3 * e + 2];
    }
    return Math.hypot(x, y, z) / areaCell[i];
  }
  function columnCells(from, to) {
    const dt = params[1], { h: hCol, T: TCol, S: SCol, rho: rhoCol, shear, kappa, nu, vector } = cols, out = { kappa, nu };
    const options = { rho0, gravity: g, mstar, ekman: ekmanFactor, rotationLimit, mstarScheme, langmuirScheme, nstar, langmuir, shearViscosity, interiorShear, lmd94Viscosity, backgroundViscosity, backgroundDiffusivity, convectiveDiffusivity, convectivePe, thermobaricStability };
    for (let i = from; i < to; i++) {
      if (!cellOcean[i]) { mixedDepths[i] = 0; boundaryDepths[i] = 0; if (biology) { nutrients[i] = 0; chlorophyll[i] = 0; } continue; }
      cellColumn(i, hCol, TCol, SCol);
      for (let k = 0; k < L; k++) cellVectorAt(k, i, vector, 3 * k);
      for (let k = 0; k < L - 1; k++) shear[k] = (vector[3 * k] - vector[3 * k + 3]) ** 2 + (vector[3 * k + 1] - vector[3 * k + 4]) ** 2 + (vector[3 * k + 2] - vector[3 * k + 5]) ** 2;
      options.guess = boundaryDepths[i]; options.langmuir = shelf[i] ? 0 : langmuir; options.waves = waves[i];
      if (backgroundKappa) options.backgroundDiffusivity = backgroundKappa[i];
      const buoyancy = mstarScheme === 'rh18' && !shelf[i] ? surfaceBuoyancy(TCol[0], SCol[0], heatIn[i], saltIn[i], dt, g) : 0;
      let meltHeat = 0, meltSalt = 0;
      if (shelf[i] && meltOn) {
        const speed2 = vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2];
        let Tw = TCol[0], Sw = SCol[0], slab = 0;
        if (shelfMeltLayer > 0) {
          let sumT = 0, sumS = 0;
          for (let k = 0; k < L && slab < shelfMeltLayer; k++) { const part = Math.min(hCol[k], shelfMeltLayer - slab); sumT += part * TCol[k]; sumS += part * SCol[k]; slab += part; }
          Tw = sumT / slab; Sw = sumS / slab;
        }
        const { melt, Tb } = basalMelt(Tw, Sw, baseFreezing(g * shelfLoad[i]), Math.sqrt(topDrag * (speed2 + tidalSpeed * tidalSpeed)), meltConstants);
        const mass = melt * dt, water = mass / SHELF_MELT.freshDensity;
        meltHeat = -(latentHeatFusion * mass / rhoCp + water * (Tw - Tb)); meltSalt = -Sw * water;
        if (shelfMeltLayer > 0) {
          let given = 0;
          for (let k = 0; k < L && given < slab; k++) {
            const part = Math.min(hCol[k], slab - given);
            if (part > 0) { TCol[k] += meltHeat * part / slab / hCol[k]; SCol[k] += meltSalt * part / slab / hCol[k]; }
            given += part;
          }
          meltHeat = 0; meltSalt = 0;
        }
        melted[i] = mass; meltBase[i] = Tb; shelfMelted[i] += mass;
      }
      const result = mixColumn({ h: hCol, T: TCol, S: SCol, shear, K: L, top: draft[i], ustar: shelf[i] ? Math.sqrt(topDrag) * Math.hypot(vector[0], vector[1], vector[2]) : Math.sqrt(stressAt(i) / rho0), f: fCell[i], dt, heat: meltHeat, salt: meltSalt, buoyancy, isoneutral: isoKappa ? isoColumnAt(i) : null, capped: shelf[i] === 1 && !(meltOn && melted[i] < 0), options }, out, cs);
      for (let k = 0; k < L; k++) { const n = at(k, i); Q[n] = hCol[k] * TCol[k]; W[n] = hCol[k] * SCol[k]; viscosity[n] = nu[k]; }
      layerDensities(TCol, SCol, L, rhoCol);
      mixedDepths[i] = mixedLayerDepth(hCol, rhoCol, L);
      boundaryDepths[i] = result.depth;
      if (biology) {
        if (shelf[i]) {
          nutrients[i] = 0;
          chlorophyll[i] = 0;
        } else {
          let zAcc = 0, t100 = TCol[0];
          for (let k = 0; k < L; k++) {
            const hk = hCol[k];
            if (hk > 1e-9) t100 = TCol[k];
            zAcc += hk;
            if (zAcc >= 100) break;
          }
          const swdn = seaShortwave ? Math.max(0, seaShortwave[i]) : 0;
          const conc = iced[i] ? (seaCover && seaCover[i] > 0 ? seaCover[i] : 1) : 0;
          const mld = mixedDepths[i];
          const tSurf = TCol[0];
          const chl = chlorophyll[i];
          const nutr = nutrients[i];
          const fColdSub = Math.min(1, Math.max(0, (291.15 - t100) / 14));
          const fMld = Math.min(1.5, Math.max(0, (mld - 20) / 80));
          let ekDiv = 0, riverNear = 0;
          for (let m = 0; m < nEdgesOnCell[i]; m++) {
            const e = edgesOnCell[maxEdges * i + m];
            if (!edgeOcean[e]) continue;
            riverNear += river[cellsOnCell[maxEdges * i + m]];
            let tauT = 0;
            const ne = nEdgesOnEdge[e];
            for (let s = 0; s < ne; s++) {
              const o = edgesOnEdge[maxEdgesOnEdge * e + s];
              tauT += weightsOnEdge[maxEdgesOnEdge * e + s] * dvEdge[o] * stress[o];
            }
            const fe = fEdge[e];
            const mEk = (1.5e-5 * stress[e] + fe * (tauT / dcEdge[e])) / (rho0 * (fe * fe + 2.25e-10));
            ekDiv += edgeSignOnCell[maxEdges * i + m] * dvEdge[e] * mEk;
          }
          const wEk = Math.max(0, ekDiv / areaCell[i]);
          const nSub = Math.min(1, Math.max(0.15, (299.15 - t100) / 14));
          const rUpw = Math.min(1 / (15 * 86400), wEk * nSub / 80);
          const fShelf = Math.min(1, Math.max(0, (350 - D[i]) / 300));
          const rShelf = fShelf * fShelf / (20 * 86400);
          const qRiver = Math.max(0, river[i] + 0.25 * riverNear) * (86400 / dt);
          const rRiver = (qRiver / (qRiver + 30)) / (6 * 86400);
          const rSupply = fColdSub * (0.25 + 0.75 * fMld) / (20 * 86400) + rUpw + rShelf + rRiver + 0.08 / (180 * 86400);
          const iPar = 0.43 * swdn * Math.max(0, 1 - conc);
          const kPar = 0.04 + 0.054 * Math.pow(Math.max(0.03, chl), 0.67);
          const xMl = Math.max(0.01, kPar * Math.max(10, mld));
          const iMl = iPar * (1 - Math.exp(-xMl)) / xMl;
          const muMax = (0.6 / 86400) * Math.pow(1.066, Math.min(30, Math.max(-2, tSurf - 273.15)));
          const fN = nutr / (nutr + 0.12);
          const fI = 1 - Math.exp(-iMl / 18);
          const growth = muMax * fN * fI;
          const loss = (0.08 + 0.28 * chl) / 86400;
          const chlNew = Math.min(5, Math.max(0.03, (chl + dt * growth * chl) / (1 + dt * loss)));
          const uptake = 0.18 * growth * chl;
          const remin = 0.18 * 0.55 * loss * chl;
          const nNew = Math.min(1, Math.max(0, (nutr + dt * (rSupply + remin)) / (1 + dt * (rSupply + uptake / Math.max(nutr, 0.01)))));
          nutrients[i] = nNew;
          chlorophyll[i] = chlNew;
        }
      }
    }
  }
  function columnEdges(from, to) {
    const dt = params[1], { hOld, uCol, nuEdge } = cols, kept = edgeTransport === 'kept';
    for (let e = from; e < to; e++) {
      if (!edgeOcean[e]) continue;
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
      for (let k = 0; k < L; k++) { hOld[k] = 0.5 * (h[at(k, a)] + h[at(k, b)]); nuEdge[k] = 0.5 * (viscosity[at(k, a)] + viscosity[at(k, b)]); uCol[k] = u[ae(k, e)]; }
      if (!solveColumn(hOld, uCol, L, nuEdge, dt, cs)) continue;
      const before = kept ? edgeFlow(stateThickness, e) : 0;
      for (let k = 0; k < L; k++) u[ae(k, e)] = uCol[k];
      if (kept) keepFlow(stateThickness, e, before);
    }
  }
  function columnPhysics(dt) {
    params[1] = dt;
    if (columnRunner) { columnRunner('column'); columnRunner('usolve'); return; }
    columnCells(0, C);
    columnEdges(0, E);
  }

  function setStress(total, ice, concentration = null) {
    const cover = (i) => (shelf[i] ? 0 : coverOf(ice, concentration, i));
    if (langmuirIce === 'tanh') for (let i = 0; i < C; i++) waves[i] = 1 - Math.tanh(ICE_WAVE_DAMPING * cover(i));
    if (drift) {
      for (let e = 0; e < E; e++) {
        const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1], area = 0.5 * (cover(a) + cover(b));
        stress[e] = edgeOcean[e] ? (drift.valid[e] ? (1 - area) * total[e] + area * drift.iceStress[e] : total[e] * (1 - area * (1 - iceStressTransmission))) * (1 - 0.5 * (shelf[a] + shelf[b])) : 0;
      }
    } else for (let e = 0; e < E; e++) stress[e] = edgeOcean[e] ? total[e] * (1 - 0.5 * (cover(cellsOnEdge[2 * e]) + cover(cellsOnEdge[2 * e + 1])) * (1 - iceStressTransmission)) * (1 - 0.5 * (shelf[cellsOnEdge[2 * e]] + shelf[cellsOnEdge[2 * e + 1]])) : 0;
  }
  function measureIce(ice, concentration, out) {
    for (let i = 0; i < C; i++) out[i] = coverOf(ice, concentration, i) * ice[i];
  }
  function readSurface(surfaceT, ice, concentration = seaCover) {
    for (let i = 0; i < C; i++) {
      if (shelf[i]) { iced[i] = 0; continue; }
      iced[i] = ice[i] > 0 ? 1 : 0;
      const ridge = !turbulent && drift && drift.ridgeHeat && drift.ridgeHeat[i] !== 0 ? drift.ridgeHeat[i] : 0;
      if (ridge !== 0) drift.ridgeHeat[i] = 0;
      const heldTerm = (pendingHeld && pendingHeld[i] !== 0 ? pendingHeld[i] : 0) - ridge;
      T0[i] = (iced[i] ? (turbulent ? FREEZING_POINT + (cellOcean[i] ? seaWater[i] / (rhoCp * h[i]) : 0) : drift && drift.arrived[i] ? drift.waterT[i] : FREEZING_POINT) : surfaceT[i]) + (heldTerm !== 0 ? heldTerm / (rhoCp * h[i]) : 0);
      surfaceIn[i] = T0[i];
      Q[i] = h[i] * T0[i];
      lightIn[i] = penetrated[i];
      if (penetrated[i] !== 0) depositLight(i);
    }
    pendingHeld = null;
    measureIce(ice, concentration, iceVolume);
    surfaceInputs();
  }
  function depositLight(i) {
    const light = penetrated[i];
    penetrated[i] = 0;
    if (!(transmission[i] > 0)) { Q[i] += light / rhoCp; return; }
    let z = h[i], top = biology ? bioTransmitted(z, chlorophyll[i]) : transmitted(z, penetration), given = 0, last = 1;
    for (let k = 1; k < L; k++) { z += h[at(k, i)]; const bottom = biology ? bioTransmitted(z, chlorophyll[i]) : transmitted(z, penetration), part = (top - bottom) / transmission[i]; shares[k] = part; given += part; top = bottom; last = k; }
    shares[last] += 1 - given;
    for (let k = 1; k < L; k++) Q[at(k, i)] += light * shares[k] / rhoCp;
  }
  function transmissionAt(i) {
    return penetration ? (biology ? bioTransmitted(h[i], chlorophyll[i]) : transmitted(h[i], penetration)) : 0;
  }
  function initBiology() {
    if (!biology) return;
    for (let i = 0; i < C; i++) {
      if (!cellOpen[i]) { nutrients[i] = 0; chlorophyll[i] = 0; continue; }
      const n0 = Math.min(0.9, Math.max(0.08, (291.15 - T0[i]) / 20));
      nutrients[i] = n0;
      chlorophyll[i] = 0.06 + 0.35 * n0;
    }
  }
  function publishTransmission() {
    transmission.fill(0);
    if (penetration) for (let i = 0; i < C; i++) if (cellOpen[i]) transmission[i] = transmissionAt(i);
  }
  /*
   * `discharge`, the part of `runoff` that leaves the land as ice, is
   * melted at the next ocean step by the top layer of its outlet.
   */
  function accumulate(evaporation, rain, dt, runoff = null, discharge = null) {
    for (let i = 0; i < C; i++) if (cellOpen[i]) fresh[i] += (evaporation ? evaporation[i] * dt : 0) - (rain ? rain[i] : 0);
    if (riverRouting) {
      if (discharge) for (let j = 0; j < C; j++) if (!cellOpen[j] && discharge[j] > 0 && outlet[j] >= 0) {
        const calv = discharge[j] * areaCell[j] / areaCell[outlet[j]];
        fresh[outlet[j]] -= calv;
        calved[outlet[j]] += calv;
      }
      const { next: rNext, rate: rRate, upStart, upCells } = riverNet;
      const invRho = 1 / RIVER_DEFAULTS.waterDensity;
      for (let j = 0; j < C; j++) {
        if (!cellOpen[j] && rNext[j] >= 0 && rNext[j] !== j) {
          const out = riverStorage[j] * (1 - Math.exp(-rRate[j] * dt));
          riverOut[j] = out;
          if (dt > 0) riverDischarge[j] = out / dt;
        } else {
          riverOut[j] = 0;
          riverDischarge[j] = 0;
        }
      }
      for (let j = 0; j < C; j++) {
        let inflow = 0;
        for (let p = upStart[j]; p < upStart[j + 1]; p++) inflow += riverOut[upCells[p]];
        if (!cellOpen[j] && rNext[j] >= 0 && rNext[j] !== j) {
          const dRun = runoff ? runoff[j] : 0;
          const dShed = discharge ? Math.max(0, discharge[j]) : 0;
          const liquid = Math.max(0, dRun - dShed);
          if (dRun < 0 && outlet[j] >= 0) fresh[outlet[j]] -= dRun * areaCell[j] / areaCell[outlet[j]];
          const vol = liquid * areaCell[j] * invRho;
          if (riverGroundwater) {
            const gw = riverGroundwaterStore[j];
            const ratio = gw / (areaCell[j] * GROUNDWATER_DEFAULTS.refDepthMeters);
            const gwRate = (1 + ratio * ratio) / (GROUNDWATER_DEFAULTS.baseTimeDays * 86400);
            const seep = gw * (1 - Math.exp(-gwRate * dt));
            riverGroundwaterStore[j] = Math.max(0, gw - seep + (1 - GROUNDWATER_DEFAULTS.fastShare) * vol);
            riverStorage[j] = Math.max(0, riverStorage[j] - riverOut[j] + inflow + GROUNDWATER_DEFAULTS.fastShare * vol + seep);
          } else {
            riverStorage[j] = Math.max(0, riverStorage[j] - riverOut[j] + inflow + vol);
          }
        } else if (cellOpen[j] && inflow > 0) {
          const mouthKg = inflow * RIVER_DEFAULTS.waterDensity / areaCell[j];
          fresh[j] -= mouthKg;
          if (biology) river[j] += mouthKg;
        }
      }
      return;
    }
    if (runoff) for (let j = 0; j < C; j++) if (!cellOpen[j] && runoff[j] !== 0 && outlet[j] >= 0) fresh[outlet[j]] -= runoff[j] * areaCell[j] / areaCell[outlet[j]];
    if (discharge) for (let j = 0; j < C; j++) if (!cellOpen[j] && discharge[j] > 0 && outlet[j] >= 0) calved[outlet[j]] += discharge[j] * areaCell[j] / areaCell[outlet[j]];
    if (biology && runoff) for (let j = 0; j < C; j++) if (!cellOpen[j] && outlet[j] >= 0 && cellOpen[outlet[j]]) {
      const liquid = Math.max(0, runoff[j] - (discharge ? Math.max(0, discharge[j]) : 0));
      if (liquid > 0) river[outlet[j]] += liquid * areaCell[j] / areaCell[outlet[j]];
    }
  }
  function meltCalved() {
    for (let i = 0; i < C; i++) {
      if (cellOcean[i] && calved[i] !== 0) Q[i] -= latentHeatFusion * calved[i] / rhoCp;
      calved[i] = 0;
    }
  }
  /*
   * The shelves stay as they are, so what melts from them is ice the
   * sheets discharge: each sheet's calving at its outlets is its discharge
   * less its shelves' melt, and the outlets give up that much of their
   * fresh water and latent heat. Melt beyond the discharge comes out of
   * the sheet's store, kept per cell in shelfDraw; freezing beyond it
   * goes into the store. Antarctica's shelves draw on the southern
   * discharge, the rest on the northern.
   */
  function budgetShelves() {
    const { discharge, melt, moved, drawn, keep, share } = shelfBudget;
    discharge.fill(0); melt.fill(0); keep.fill(1); share.fill(0);
    for (let i = 0; i < C; i++) {
      if (shelf[i]) { if (meltOn) melt[meltPool(i)] += melted[i] * areaCell[i]; }
      else if (cellOpen[i] && calved[i] !== 0) discharge[meltPool(i)] += calved[i] * areaCell[i];
    }
    for (let p = 0; p < 2; p++) {
      moved[p] = discharge[p] > 0 ? Math.min(melt[p], discharge[p]) : 0;
      drawn[p] = melt[p] - moved[p];
      if (discharge[p] > 0) keep[p] = (discharge[p] - moved[p]) / discharge[p];
      if (melt[p] !== 0) share[p] = drawn[p] / melt[p];
    }
    if (bergActive) {
      const bergMass = Math.max(0, ICEBERG_MELT.fraction * keep[0] * discharge[0]);
      for (let i = 0; i < C; i++) {
        if (shelf[i]) {
          if (meltOn) shelfDraw[i] += share[meltPool(i)] * melted[i];
        } else if (cellOpen[i]) {
          if (calved[i] !== 0) {
            const p = meltPool(i);
            const k = p === 0 ? ICEBERG_MELT.coastalFraction * keep[0] : keep[p];
            fresh[i] += (1 - k) * calved[i];
            calved[i] *= k;
          }
          if (bergMass > 0 && bergWeight[i] > 0) {
            const m = bergMass * bergWeight[i];
            fresh[i] -= m;
            calved[i] += m;
          }
        }
      }
    } else {
      for (let i = 0; i < C; i++) {
        if (shelf[i]) shelfDraw[i] += share[meltPool(i)] * melted[i];
        else if (cellOpen[i] && calved[i] !== 0) { const p = meltPool(i); fresh[i] += (1 - keep[p]) * calved[i]; calved[i] *= keep[p]; }
      }
    }
  }
  function surfaceSalt() {
    for (let i = 0; i < C; i++) {
      if (!cellOpen[i]) continue;
      const grown = (iceVolume[i] - previousVolume[i]) * iceDensity / 1000;
      if (plume && grown > 0) {
        const brine = (SALT_REFERENCE - iceSalinity) * grown;
        const dWp = plume.fraction * brine;
        const h0 = h[i];
        if (h0 > 1e-6) {
          const rho0Cell = eos(Q[i] / h0, W[i] / h0), rhoLim = rho0Cell + plume.densityExcess;
          let H = h0, zPrev = 0.5 * h0, hPrev = h0, rhoPrev = rho0Cell, zP = -1;
          for (let k = 1; k < L; k++) {
            const n = at(k, i), hk = h[n];
            if (!(hk > 1e-6)) continue;
            const zC = zPrev + 0.5 * (hPrev + hk), rhoK = eos(Q[n] / hk, W[n] / hk);
            if (zP < 0 && rhoK >= rhoLim) zP = zPrev + ((rhoLim - rhoPrev) / Math.max(rhoK - rhoPrev, 1e-12)) * (zC - zPrev);
            zPrev = zC; hPrev = hk; rhoPrev = rhoK; H += hk;
          }
          if (zP < 0) zP = H;
          zP = Math.min(H, Math.max(h0, Math.min(zP, plume.maxDepth)));
          const power = plume.exponent + 1;
          let zK = 0, fPrev = 0, added = 0, lastK = 0;
          for (let k = 0; k < L; k++) {
            const n = at(k, i), hk = h[n];
            if (!(hk > 1e-6)) continue;
            if (zK >= zP) break;
            const zNext = zK + hk;
            const fNext = zNext >= zP ? 1 : (zNext / zP) ** power;
            const share = dWp * (fNext - fPrev);
            W[n] += share;
            added += share;
            lastK = k;
            fPrev = fNext;
            zK = zNext;
          }
          W[at(lastK, i)] += dWp - added;
        } else {
          W[i] += dWp;
        }
        W[i] += SALT_REFERENCE * fresh[i] / 1000 + (1 - plume.fraction) * brine;
        W[i] = Math.max(0, W[i]);
      } else {
        W[i] += SALT_REFERENCE * fresh[i] / 1000;
        W[i] += (SALT_REFERENCE - iceSalinity) * grown;
        W[i] = Math.max(0, W[i]);
      }
      fresh[i] = 0;
      previousVolume[i] = iceVolume[i];
    }
  }
  function shelfAndCalving() {
    if (meltOn || bergActive) budgetShelves();
    for (let i = 0; i < C; i++) {
      if (!cellOpen[i] || fresh[i] === 0) continue;
      W[i] = Math.max(0, W[i] + SALT_REFERENCE * fresh[i] / 1000);
      fresh[i] = 0;
    }
    meltCalved();
  }
  function salt() {
    if (meltOn || bergActive) budgetShelves();
    surfaceSalt();
  }
  function surfaceInputs() {
    if (mstarScheme !== 'rh18') return;
    for (let i = 0; i < C; i++) {
      if (!cellOpen[i]) { heatIn[i] = 0; saltIn[i] = 0; continue; }
      const grown = (iceVolume[i] - previousVolume[i]) * iceDensity / 1000;
      heatIn[i] = h[i] * (surfaceIn[i] - previousT0[i]) + lightIn[i] / rhoCp;
      saltIn[i] = SALT_REFERENCE * fresh[i] / 1000 + (plume && grown > 0 ? (1 - plume.fraction) * (SALT_REFERENCE - iceSalinity) * grown : (SALT_REFERENCE - iceSalinity) * grown);
    }
  }
  function iceConductance() {
    const drag = drift ? Math.sqrt(drift.options.waterDrag) : 0;
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i] || shelf[i]) { seaConductance[i] = 0; continue; }
      let speed = 0;
      if (drift) {
        let x = 0, y = 0, z = 0;
        for (let m = 0; m < nEdgesOnCell[i]; m++) {
          const e = edgesOnCell[maxEdges * i + m], w = 0.5 * dcEdge[e] * dvEdge[e] * (drift.velocity[e] - u[ae(0, e)]);
          x += w * nEdge[3 * e]; y += w * nEdge[3 * e + 1]; z += w * nEdge[3 * e + 2];
        }
        speed = Math.hypot(x, y, z) / areaCell[i];
      }
      seaConductance[i] = rhoCp * transfer.heatTransfer * Math.max(transfer.frictionMinimum, drag * speed);
    }
  }
  function holdWater() {
    for (let i = 0; i < C; i++) seaWater[i] = cellOcean[i] && !shelf[i] && iced[i] ? Math.max(0, rhoCp * (Q[i] - h[i] * FREEZING_POINT)) : 0;
    iceConductance();
  }
  function bookHeldWater(held, ice) {
    let cells = 0, joules = 0, dropped = 0, lost = 0;
    pendingHeld = new Float64Array(C);
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i] || shelf[i] || !(ice[i] > 0)) { if (held[i] !== 0) { dropped++; lost += mesh.areaCell[i] * held[i]; } continue; }
      const booked = h[i] * FREEZING_POINT + held[i] / rhoCp;
      joules += mesh.areaCell[i] * rhoCp * (booked - Q[i]); Q[i] = booked; T0[i] = previousT0[i] = booked / h[i]; pendingHeld[i] = held[i]; cells++;
    }
    if (cells) console.warn(heldWaterNote(cells, joules));
    if (dropped) console.warn(droppedWaterNote(dropped, lost, 'without ice over an ocean column'));
  }
  function writeSurface(surfaceT, oceanFlux, dt) {
    if (turbulent) iceConductance();
    for (let i = 0; i < C; i++) {
      if (biology) river[i] = 0;
      if (!cellOcean[i]) { oceanFlux[i] = 0; continue; }
      if (shelf[i]) { oceanFlux[i] = 0; S0[i] = W[i] / h[i]; T0[i] = Q[i] / h[i]; previousT0[i] = T0[i]; continue; }
      capacity[i] = rhoCp * Math.max(h[i], 1);
      if (penetration) transmission[i] = transmissionAt(i);
      S0[i] = W[i] / h[i];
      if (iced[i] && turbulent) {
        const above = rhoCp * (Q[i] - h[i] * FREEZING_POINT);
        if (above < 0) { oceanFlux[i] = above / dt; Q[i] = h[i] * FREEZING_POINT; T0[i] = FREEZING_POINT; seaWater[i] = 0; }
        else { oceanFlux[i] = 0; T0[i] = Q[i] / h[i]; seaWater[i] = above; }
      } else if (iced[i]) {
        oceanFlux[i] = rhoCp * (Q[i] - h[i] * FREEZING_POINT) / dt;
        Q[i] = h[i] * FREEZING_POINT;
        T0[i] = FREEZING_POINT;
      } else {
        T0[i] = Q[i] / h[i];
        surfaceT[i] = T0[i];
        oceanFlux[i] = 0;
        if (turbulent) seaWater[i] = 0;
      }
      previousT0[i] = T0[i];
    }
  }

  function advance(surfaceT, ice, oceanFlux, totalStress, dt, concentration = seaCover, time = null) {
    seaFlux = oceanFlux;
    if (++counter % everySteps !== 0) return false;
    if (!initialised) initialize(surfaceT, ice, { concentration });
    const dtOcean = everySteps * dt;
    if (drift) {
      totalStress = typeof totalStress === 'function' ? totalStress() : totalStress;
      drift.advance({ surfaceT, ice, concentration, stress: totalStress, waterU: u, eta, dt: dtOcean });
    }
    readSurface(surfaceT, ice, concentration);
    setStress(typeof totalStress === 'function' ? totalStress() : totalStress, ice, concentration);
    step(dtOcean);
    regrid(dtOcean);
    if (saltTiming === 'before') { surfaceSalt(); columnPhysics(dtOcean); shelfAndCalving(); }
    else { columnPhysics(dtOcean); salt(); meltCalved(); }
    writeSurface(surfaceT, oceanFlux, dtOcean);
    return true;
  }

  /*
   * The start from rest: every sea column on the depth table clipped to
   * its floor (the z grid of a column held at its minima), with the
   * atlas's layer means of temperature and salinity where the atlas
   * (`climatology`, decoded by ./climatology.module.js) covers the cell,
   * the nearest covered column's where it does not, under a shelf the
   * nearest open column's at the same depth (its bottom water below its
   * floor, no colder than the in-situ freezing point), and without an atlas
   * the analytic profile T = T_d + (T₀ − T_d) e^(−z/λ), T_d 2 °C, λ 400 m
   * stretched by the thermocline tilt, the salinity from salinityProfile
   * to 34.7 the same way; the steric free surface; then one regrid, so
   * the first state is already on the generator's targets. `initialize`
   * writes the top layer's temperature into surfaceT over open sea and
   * returns how many sea cells took the atlas and how many did not.
   */
  function initialize(surfaceT, ice, { climatology: atlas = climatology, concentration = seaCover } = {}) {
    const filled = build(surfaceT, ice, atlas, concentration);
    if (!filled) return null;
    let covered = 0, other = 0;
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) continue;
      if (filled[i]) covered++; else other++;
      if (filled[i] && !iced[i]) surfaceT[i] = T0[i];
    }
    return { atlas: covered, analytic: other };
  }
  function hybridGrid(i, zCol) {
    const H = D[i] + eta[i];
    for (let k = 1; k < L; k++) zCol[k] = Math.min(table.depths[k], H);
    spaceInterfaces(zCol, L, H, minimumLayer);
    return H;
  }
  function build(surfaceT, ice, atlas, concentration = seaCover) {
    restartUpwelling();
    pendingHeld = null;
    u.fill(0); eta.fill(0); fresh.fill(0); calved.fill(0); buoyancyLoss.fill(0);
    if (biology) river.fill(0);
    if (riverRouting) { riverStorage.fill(0); riverDischarge.fill(0); }
    if (riverGroundwater) riverGroundwaterStore.fill(0);
    if (restrat) mleDepths.fill(0);
    if (drift) drift.reset();
    measureIce(ice, concentration, previousVolume);
    const filled = new Uint8Array(C), { z: zCol } = cols, zs = [], ts = [], ss = [];
    const integral = (v, a, b) => {
      let sum = 0;
      for (let j = 1; j < zs.length; j++) {
        const lo = Math.max(a, zs[j - 1]), hi = Math.min(b, zs[j]);
        if (hi <= lo) continue;
        sum += (v[j - 1] + (v[j] - v[j - 1]) / (zs[j] - zs[j - 1]) * (0.5 * (lo + hi) - zs[j - 1])) * (hi - lo);
      }
      return sum;
    };
    const pending = [];
    for (let i = 0; i < C; i++) {
      iced[i] = ice[i] > 0 || shelf[i] ? 1 : 0;
      if (!cellOcean[i]) { for (let k = 0; k < L; k++) { h[at(k, i)] = 0; Q[at(k, i)] = 0; W[at(k, i)] = 0; } T0[i] = iced[i] ? FREEZING_POINT : surfaceT[i]; S0[i] = referenceS; continue; }
      hybridGrid(i, zCol);
      const lid = draft[i], bed = lid + D[i];
      let column = atlas && !shelf[i] ? atlas.columnAt(latCell[i], mesh.lonCell[i]) : null;
      if (column) {
        const reached = column.depths.length;
        if (atlas.columnReaching && atlas.depths && reached < atlas.depths.length && atlas.depths[reached] <= bed) {
          const deep = atlas.columnReaching(latCell[i], mesh.lonCell[i], bed);
          if (deep && deep.depths.length > reached) {
            const Td = Float64Array.from(deep.T), Sd = Float64Array.from(deep.S);
            Td.set(column.T); Sd.set(column.S);
            column = { depths: deep.depths, T: Td, S: Sd };
          }
        }
        filled[i] = 1;
        zs.length = ts.length = ss.length = 0;
        for (let j = 0; j < column.depths.length && column.depths[j] < bed; j++) { zs.push(column.depths[j]); ts.push(column.T[j]); ss.push(column.S[j]); }
        const [tb, sb] = profileAt(column, bed);
        zs.push(bed); ts.push(tb); ss.push(sb);
        for (let k = 0; k < L; k++) { const n = at(k, i), hk = zCol[k + 1] - zCol[k]; h[n] = hk; Q[n] = integral(ts, lid + zCol[k], lid + zCol[k + 1]); W[n] = integral(ss, lid + zCol[k], lid + zCol[k + 1]); }
        if (lid > 0) shelfLoad[i] = displacedWeight(lid, (z) => profileAt(column, z), loadDensity);
      } else if (atlas) {
        pending.push(i);
        for (let k = 0; k < L; k++) h[at(k, i)] = zCol[k + 1] - zCol[k];
      } else {
        const lat = latCell[i], s0 = salinityProfile(lat), t0 = iced[i] ? FREEZING_POINT : surfaceT[i], scale = 400 * (1 - thermoclineTilt + 2 * thermoclineTilt * Math.cos(lat) ** 2);
        const tDeep = 275.15, sDeep = 34.7, decay = (a, b) => scale * (Math.exp(-a / scale) - Math.exp(-b / scale)) / (b - a);
        if (lid > 0) shelfLoad[i] = displacedWeight(lid, (z) => [tDeep + (t0 - tDeep) * Math.exp(-z / scale), sDeep + (s0 - sDeep) * Math.exp(-z / scale)], loadDensity);
        for (let k = 0; k < L; k++) {
          const n = at(k, i), hk = zCol[k + 1] - zCol[k], f = decay(lid + zCol[k], lid + zCol[k + 1]);
          h[n] = hk; Q[n] = hk * (tDeep + (t0 - tDeep) * f); W[n] = hk * (sDeep + (s0 - sDeep) * f);
        }
      }
    }
    for (const i of pending) {
      let source = -1, ring = [i];
      const seen = new Set(ring);
      for (let r = 0; r < 40 && source < 0 && ring.length; r++) {
        const next = [];
        for (const j of ring) for (let m = 0; m < nEdgesOnCell[j]; m++) {
          const c = cellsOnCell[maxEdges * j + m];
          if (seen.has(c)) continue;
          seen.add(c);
          if (filled[c]) { source = c; break; }
          if (cellOcean[c]) next.push(c);
        }
        ring = next;
      }
      const sourceAt = (y) => {
        let top = draft[source], j = 0, last = at(0, source);
        while (j < L - 1 && top + h[at(j, source)] < y) { if (h[at(j, source)] > 1e-9) last = at(j, source); top += h[at(j, source)]; j++; }
        return shelf[i] && !(h[at(j, source)] > 1e-9) ? last : at(j, source);
      };
      if (draft[i] > 0) shelfLoad[i] = displacedWeight(draft[i], (y) => { const m = source >= 0 ? sourceAt(y) : -1; return m >= 0 && h[m] > 1e-9 ? [Q[m] / h[m], W[m] / h[m]] : [FREEZING_POINT, referenceS]; }, loadDensity);
      let z = draft[i];
      for (let k = 0; k < L; k++) {
        const n = at(k, i), hk = h[n], center = z + 0.5 * hk;
        z += hk;
        let t = iced[i] ? FREEZING_POINT : surfaceT[i], s = referenceS;
        if (source >= 0) {
          const m = sourceAt(center);
          if (h[m] > 1e-9) { t = Q[m] / h[m]; s = W[m] / h[m]; }
        }
        if (shelf[i]) t = Math.max(t, SHELF_MELT.liquidusSlope * s + baseFreezing(g * (shelfLoad[i] + rho0 * (center - draft[i]))));
        Q[n] = hk * t; W[n] = hk * s;
      }
    }
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) continue;
      T0[i] = shelf[i] ? Q[i] / h[i] : iced[i] ? FREEZING_POINT : Math.max(FREEZING_POINT, Q[i] / h[i]);
      if (!shelf[i]) Q[i] = h[i] * T0[i];
      S0[i] = W[i] / h[i];
      previousT0[i] = T0[i];
      capacity[i] = rhoCp * Math.max(h[i], 1);
    }
    layerDensitiesAll();
    mixedDepthsAll();
    stericSurface();
    regrid(Infinity);
    initBiology();
    publishTransmission();
    penetrated.fill(0);
    counter = 0;
    initialised = true;
    if (turbulent) holdWater();
    return atlas ? filled : null;
  }
  /*
   * The free surface that levels the pressure at `referenceDepth` in every
   * column of the open ocean's abyss (abyssalCells), so the deep ocean
   * starts without a barotropic pressure gradient; every other column takes
   * the free surface of the water around it, found by relaxation from the
   * abyss's mean, as a shelf's sea level follows the ocean beside it and a
   * basin behind a sill follows the ocean outside. The ocean-mean height is
   * zero, and the height goes into the deepest layer that holds water.
   */
  function stericSurface(referenceDepth = 3500) {
    const deep = abyssalCells(mesh, D, cellOcean, referenceDepth);
    let deepArea = 0, deepMean = 0;
    for (let i = 0; i < C; i++) {
      eta[i] = 0;
      if (!deep[i]) continue;
      let budget = referenceDepth, anomaly = 0;
      for (let k = 0; k < L && budget > 0; k++) {
        const part = Math.min(h[at(k, i)], budget), z = referenceDepth - budget;
        anomaly += (layerTau ? layerRho[at(k, i)] - rho0 + layerTau[at(k, i)] * (z + 0.5 * part) : layerRho[at(k, i)] - rho0) * part;
        budget -= part;
      }
      eta[i] = -anomaly / rho0;
      deepArea += areaCell[i]; deepMean += areaCell[i] * eta[i];
    }
    if (deepArea > 0) for (let i = 0; i < C; i++) if (deep[i]) eta[i] -= deepMean / deepArea;
    const next = new Float64Array(C);
    for (let sweep = 0; sweep < 2000; sweep++) {
      let moved = 0;
      for (let i = 0; i < C; i++) {
        if (!cellOcean[i] || deep[i]) { next[i] = eta[i]; continue; }
        let sum = 0, weight = 0;
        for (let m = 0; m < nEdgesOnCell[i]; m++) {
          const j = cellsOnCell[maxEdges * i + m];
          if (!cellOcean[j]) continue;
          sum += eta[j]; weight++;
        }
        next[i] = weight ? sum / weight : eta[i];
        moved = Math.max(moved, Math.abs(next[i] - eta[i]));
      }
      eta.set(next);
      if (moved < 1e-7) break;
    }
    let area = 0, mean = 0;
    for (let i = 0; i < C; i++) if (cellOcean[i]) { area += areaCell[i]; mean += areaCell[i] * eta[i]; }
    mean = area > 0 ? mean / area : 0;
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) { eta[i] = 0; continue; }
      eta[i] -= mean;
      let deepest = 0;
      for (let k = L - 1; k >= 1; k--) if (h[at(k, i)] > THIN - eta[i]) { deepest = k; break; }
      const n = at(deepest, i), t = Q[n] / h[n], sal = W[n] / h[n];
      h[n] += eta[i]; Q[n] = h[n] * t; W[n] = h[n] * sal;
    }
  }

  const RESTART = ['previousT0', 'previousIceVolume', 'fresh', 'buoyancy', 'flux', 'capacity'];
  function restartable(saved) {
    if (![saved.Qref ?? saved.Q ?? saved.T, saved.Wref ?? saved.W ?? saved.S].every((store) => store && store.length === L * C) || !RESTART.every((name) => saved[name] && saved[name].length === C)) return false;
    for (let i = 0; i < C; i++) {
      let sum = 0;
      for (let k = 0; k < L; k++) sum += saved.h[at(k, i)];
      if (cellOcean[i] ? !(Math.abs(sum - D[i] - saved.eta[i]) < 1) : sum !== 0) return false;
    }
    return true;
  }
  /*
   * A saved ocean on these labels loads as it is, its columns
   * stretched to this bathymetry's depth; a saved slab ocean is converted
   * (convertSlab): each column's temperature and salinity remapped by the
   * parabolas from its mixed layer and classes onto the depth table at its
   * floor, each edge's velocity piecewise-linearly onto the mean of its
   * cells' new thicknesses, then one regrid to the generator's targets.
   */
  function convertSlab(saved, classes) {
    const Ls = classes.length + 1;
    if (saved.h.length !== Ls * C) throw new Error(`a slab state on ${classes.length} classes holds ${Ls * C} thicknesses, not ${saved.h.length}`);
    const scratch = columnScratch(Math.max(Ls, L)), hs = new Float64Array(Ls), qs = new Float64Array(Ls), { z: zCol, hNew, amount } = cols, [meanT, meanS] = layerMeans(saved, Ls, C);
    eta.set(saved.eta);
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) { for (let k = 0; k < L; k++) { h[at(k, i)] = 0; Q[at(k, i)] = 0; W[at(k, i)] = 0; } continue; }
      const H = hybridGrid(i, zCol);
      let sum = 0;
      for (let j = 0; j < Ls; j++) { hs[j] = Math.max(0, saved.h[j * C + i]); sum += hs[j]; }
      if (!(sum > 0)) { for (let k = 0; k < L; k++) { const n = at(k, i), hk = zCol[k + 1] - zCol[k]; h[n] = hk; Q[n] = hk * surfaceTAt(i); W[n] = hk * referenceS; } continue; }
      for (let j = 0; j < Ls; j++) hs[j] *= H / sum;
      for (let k = 0; k < L; k++) hNew[k] = zCol[k + 1] - zCol[k];
      for (let j = 0; j < Ls; j++) qs[j] = meanT(j * C + i);
      remapColumn(hs, qs, Ls, hNew, amount, scratch, { layers: L });
      for (let k = 0; k < L; k++) Q[at(k, i)] = amount[k];
      for (let j = 0; j < Ls; j++) qs[j] = meanS(j * C + i);
      remapColumn(hs, qs, Ls, hNew, amount, scratch, { layers: L });
      for (let k = 0; k < L; k++) { W[at(k, i)] = amount[k]; h[at(k, i)] = hNew[k]; }
    }
    const us = new Float64Array(Ls), hEdgeNew = cols.hEdgeNew;
    for (let e = 0; e < E; e++) {
      if (!edgeOcean[e]) { for (let k = 0; k < L; k++) u[ae(k, e)] = 0; continue; }
      const a = cellsOnEdge[2 * e], b = cellsOnEdge[2 * e + 1];
      for (let j = 0; j < Ls; j++) { hs[j] = 0.5 * (Math.max(0, saved.h[j * C + a]) + Math.max(0, saved.h[j * C + b])); us[j] = saved.u[j * E + e]; }
      for (let k = 0; k < L; k++) hEdgeNew[k] = 0.5 * (h[at(k, a)] + h[at(k, b)]);
      remapColumn(hs, us, Ls, hEdgeNew, amount, scratch, { order: 2, layers: L });
      for (let k = 0; k < L; k++) u[ae(k, e)] = hEdgeNew[k] > 0 ? amount[k] / hEdgeNew[k] : 0;
    }
  }
  let surfaceTAt = () => 288;
  function load(saved, surfaceT, ice, concentration = seaCover, phase = 0) {
    restartUpwelling();
    pendingHeld = null;
    if (!saved || !saved.h) { build(surfaceT, ice, climatology, concentration); return; }
    surfaceTAt = (i) => (ice[i] > 0 ? FREEZING_POINT : surfaceT[i]);
    const classes = savedDensities(saved, C), own = classes && sameDensities(classes, labels) && saved.h.length === L * C;
    if (own) {
      h.set(saved.h); u.set(saved.u); eta.set(saved.eta);
      for (let n = 0; n < L * C; n++) { Q[n] = Math.max(EPS, h[n]) * saved.T[n]; W[n] = Math.max(EPS, h[n]) * saved.S[n]; }
      if (saved.Q && saved.Q.length === L * C && saved.W && saved.W.length === L * C) { Q.set(saved.Q); W.set(saved.W); }
      else if (saved.Qref && saved.Qref.length === L * C && saved.Wref && saved.Wref.length === L * C) for (let n = 0; n < L * C; n++) { Q[n] = saved.Qref[n] + HEAT_REFERENCE * h[n]; W[n] = saved.Wref[n] + SALT_REFERENCE * h[n]; }
    } else convertSlab(saved, classes);
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) { for (let k = 0; k < L; k++) { h[at(k, i)] = 0; Q[at(k, i)] = 0; W[at(k, i)] = 0; } eta[i] = 0; continue; }
      let sum = 0;
      for (let k = 0; k < L; k++) sum += h[at(k, i)];
      const H = D[i] + eta[i];
      if (!(sum > 0)) { hybridGrid(i, cols.z); for (let k = 0; k < L; k++) { const n = at(k, i), hk = cols.z[k + 1] - cols.z[k]; h[n] = hk; Q[n] = hk * surfaceTAt(i); W[n] = hk * referenceS; } continue; }
      if (Math.abs(sum - H) > 1e-9) { const scale = H / sum; for (let k = 0; k < L; k++) { const n = at(k, i); h[n] *= scale; Q[n] *= scale; W[n] *= scale; } }
    }
    for (let k = 0; k < L; k++) for (let e = 0; e < E; e++) if (!edgeOcean[e]) u[ae(k, e)] = 0;
    if (hasShelves) for (let i = 0; i < C; i++) { const n = wettedLayer(h, L, C, i); shelfLoad[i] = !shelf[i] ? 0 : saved.shelfLoad && saved.shelfLoad.length === C ? saved.shelfLoad[i] : draft[i] * seawaterDensity(Q[n] / h[n], W[n] / h[n]); }
    if (hasShelves && !!thermobaric !== !!(saved.shelfLoadThermobaric && saved.shelfLoad && saved.shelfLoad.length === C)) for (let i = 0; i < C; i++) if (shelf[i]) { const n = wettedLayer(h, L, C, i); shelfLoad[i] += (thermobaric ? 0.5 : -0.5) * thermobaricSlope(Q[n] / h[n], W[n] / h[n]) * draft[i] * draft[i]; }
    for (const [name, field] of [['shelfMelted', shelfMelted], ['shelfDraw', shelfDraw]]) field.set(saved[name] && saved[name].length === C ? saved[name] : new Float64Array(C));
    if (!own) regrid(Infinity);
    measureIce(ice, concentration, previousVolume);
    for (let i = 0; i < C; i++) { iced[i] = ice[i] > 0 ? 1 : 0; T0[i] = cellOcean[i] ? Q[i] / h[i] : surfaceTAt(i); S0[i] = cellOcean[i] ? W[i] / h[i] : referenceS; previousT0[i] = T0[i]; capacity[i] = rhoCp * Math.max(h[i], 1); }
    fresh.fill(0); calved.fill(0); buoyancyLoss.fill(0); penetrated.fill(0);
    if (biology) river.fill(0);
    if (riverRouting) { riverStorage.fill(0); riverDischarge.fill(0); }
    if (riverGroundwater) riverGroundwaterStore.fill(0);
    if (drift) drift.reset();
    layerDensitiesAll();
    mixedDepthsAll();
    if (biology) {
      if (saved.nutrients && saved.nutrients.length === C && saved.chlorophyll && saved.chlorophyll.length === C) {
        nutrients.set(saved.nutrients);
        chlorophyll.set(saved.chlorophyll);
      } else initBiology();
    }
    if (riverRouting) {
      if (saved.riverStorage && saved.riverStorage.length === C) riverStorage.set(saved.riverStorage); else riverStorage.fill(0);
      if (saved.riverDischarge && saved.riverDischarge.length === C) riverDischarge.set(saved.riverDischarge); else riverDischarge.fill(0);
      if (riverGroundwater) {
        if (saved.riverGroundwater && saved.riverGroundwater.length === C) riverGroundwaterStore.set(saved.riverGroundwater); else riverGroundwaterStore.fill(0);
      }
    }
    publishTransmission();
    if (restartable(saved)) {
      previousT0.set(saved.previousT0); previousVolume.set(saved.previousIceVolume); fresh.set(saved.fresh); capacity.set(saved.capacity);
      if (saved.penetrated && saved.penetrated.length === C) penetrated.set(saved.penetrated);
      if (saved.calved && saved.calved.length === C) calved.set(saved.calved);
      if (saved.boundaryDepths && saved.boundaryDepths.length === C) boundaryDepths.set(saved.boundaryDepths);
      if (drift && saved.iceVelocity) drift.reset(saved.iceVelocity, saved.iceSigma);
      if (seaFlux) seaFlux.set(saved.flux);
    }
    if (restrat) {
      mleDepths.set(boundaryDepths);
      if (saved.mleDepths && saved.mleDepths.length === C && restartable(saved)) mleDepths.set(saved.mleDepths);
    }
    if (turbulent) {
      holdWater();
      if (own) {
        if (saved.iceWater && saved.iceWater.length === C) seaWater.set(saved.iceWater);
        if (saved.iceConductance && saved.iceConductance.length === C) seaConductance.set(saved.iceConductance);
      }
    } else {
      if (saved.iceWater && saved.iceWater.length === C && own) bookHeldWater(saved.iceWater, ice);
      else if (saved.iceWater && saved.iceWater.length === C) {
        let cells = 0, joules = 0;
        for (let i = 0; i < C; i++) if (saved.iceWater[i] !== 0) { cells++; joules += mesh.areaCell[i] * saved.iceWater[i]; }
        if (cells) console.warn(droppedWaterNote(cells, joules, 'saved on other layers'));
      }
    }
    counter = phase;
    initialised = true;
  }
  let seaFlux = null;
  function restartArrays() {
    const copy = (values) => Float64Array.from(values);
    return {
      Q: copy(Q), W: copy(W), previousT0: copy(previousT0), previousIceVolume: copy(previousVolume), fresh: copy(fresh), calved: copy(calved), buoyancy: copy(buoyancyLoss), capacity: copy(capacity), penetrated: copy(penetrated), boundaryDepths: copy(boundaryDepths),
      ...(penetration ? { transmission: copy(transmission) } : {}),
      ...(drift ? { iceVelocity: copy(drift.velocity), iceSigma: copy(drift.sigma) } : {}),
      ...(restrat ? { mleDepths: copy(mleDepths) } : {}),
      flux: seaFlux ? copy(seaFlux) : new Float64Array(C),
      ...(turbulent ? { iceWater: copy(seaWater), iceConductance: copy(seaConductance) } : {}),
      ...(biology ? { nutrients: copy(nutrients), chlorophyll: copy(chlorophyll) } : {}),
      ...(riverRouting ? { riverStorage: copy(riverStorage), riverDischarge: copy(riverDischarge), ...(riverGroundwater ? { riverGroundwater: copy(riverGroundwaterStore) } : {}) } : {}),
    };
  }

  function serialize({ restart = false } = {}) {
    const Tall = new Array(L * C), Sall = new Array(L * C);
    for (let n = 0; n < L * C; n++) { const hh = Math.max(EPS, h[n]); Tall[n] = Q[n] / hh; Sall[n] = W[n] / hh; }
    const fields = { h: Array.from(h), u: Array.from(u), T: Tall, S: Sall, eta: Array.from(eta), densities: Array.from(labels), vertical, generator, ...(hasShelves ? { shelfLoad: Array.from(shelfLoad), ...(thermobaric ? { shelfLoadThermobaric: true } : {}), shelfMelted: Array.from(shelfMelted), shelfDraw: Array.from(shelfDraw) } : {}), ...(biology ? { nutrients: Array.from(nutrients), chlorophyll: Array.from(chlorophyll) } : {}), ...(riverRouting ? { riverStorage: Array.from(riverStorage), riverDischarge: Array.from(riverDischarge), ...(riverGroundwater ? { riverGroundwater: Array.from(riverGroundwaterStore) } : {}) } : {}) };
    return restart ? { ...fields, ...restartArrays() } : { ...fields, ...(turbulent ? { iceWater: Float64Array.from(seaWater), iceConductance: Float64Array.from(seaConductance) } : {}) };
  }

  const thermoclineDepth = new Float64Array(C), surfaceSalinity = new Float64Array(C), sst = T0, sss = S0;
  function thermocline(i) {
    let z = 0, previous = -Infinity, center = 0;
    for (let k = 0; k < L; k++) {
      const n = at(k, i), hv = h[n], rk = Math.max(previous, layerRho[n]), c = z + 0.5 * hv;
      if (rk >= THERMOCLINE_DENSITY) return k === 0 ? 0 : center + (THERMOCLINE_DENSITY - previous) / Math.max(rk - previous, 1e-12) * (c - center);
      previous = rk; center = c; z += hv;
    }
    return z;
  }
  /*
   * The upwelling memory holds the running mean of the upward velocity at
   * the base of each layer of each cell (cellUpwelling, from the model's own
   * mass fluxes). foldUpwelling(time) folds the state as it stands into it,
   * M ← M + α·(W − M) with α = upwellingWeight(Δt, folds, timescale at the
   * depth of the layer's base), Δt the time since the last fold; it folds
   * only when the ocean has stepped since the last fold, and the memory
   * restarts, the next fold replacing it, when time goes back and when the
   * ocean initializes or loads. `fields` reads the vertical velocity at
   * `upwellingDepth` from the memory, linear in depth between its values at
   * the top (zero at the surface) and the base of the layer that holds the
   * depth, and folds first when nothing has been folded; where the column
   * ends above `upwellingDepth` it is the value at the floor, and NaN where
   * no layer holds `depth`.
   */
  function foldUpwelling(time = NaN) {
    if (time < upwellingTime) upwellingFolds = 0;
    if (upwellingFolds > 0 && !upwellingStale) return;
    const dt = upwellingFolds > 0 && Number.isFinite(upwellingTime) ? time - upwellingTime : 0;
    upwellingMemory ??= new Float64Array(L * C);
    const state = { h, u, eta, sillEdge, edgeOcean, edgeThickness }, restarting = upwellingFolds === 0;
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) continue;
      cellUpwelling(mesh, L, state, i, upwellingColumn);
      let base = 0;
      for (let k = 0; k < L; k++) {
        const n = at(k, i);
        base += h[n];
        upwellingMemory[n] = restarting ? upwellingColumn[k] : upwellingMemory[n] + upwellingWeight(dt, upwellingFolds, upwellingTimescale(base)) * (upwellingColumn[k] - upwellingMemory[n]);
      }
    }
    upwellingFolds++; upwellingTime = time; upwellingStale = false;
  }
  function upwellingAt(depth, upwellingDepth) {
    if (upwellingFolds === 0) foldUpwelling();
    const out = new Float32Array(C);
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) { out[i] = NaN; continue; }
      let top = 0, previous = 0, held = false, found = false, value = 0;
      for (let k = 0; k < L; k++) {
        const n = at(k, i), hk = h[n];
        held ||= depth < top + hk;
        if (!found && upwellingDepth < top + hk) { value = previous + (upwellingDepth - top) / hk * (upwellingMemory[n] - previous); found = true; }
        top += hk; previous = upwellingMemory[n];
      }
      out[i] = !held ? NaN : found ? value : previous;
    }
    return out;
  }
  function fields(depth = 0, upwellingDepth = depth) {
    layerDensitiesAll();
    for (let i = 0; i < C; i++) { thermoclineDepth[i] = cellOcean[i] ? thermocline(i) : NaN; const n = wettedLayer(h, L, C, i, 0); surfaceSalinity[i] = h[n] > 0 ? W[n] / h[n] : NaN; }
    const layerT = (k, i) => (k === 0 ? T0[i] : Q[at(k, i)] / h[at(k, i)]);
    return { h1: mixedDepths, T1: T0, S1: S0, surfaceSalinity, u1: u.subarray(0, E), eta, thermoclineDepth, ...(biology ? { chlorophyll, nutrients } : {}), ...(riverRouting ? { riverDischarge, ...(riverGroundwater ? { riverGroundwater: riverGroundwaterStore } : {}) } : {}), ...depthFields(mesh, L, { h, u, temperature: layerT, cellOcean }, depth, { thin: 0, upwellingDepth: null }), upwelling: upwellingAt(depth, upwellingDepth) };
  }

  function diagnostics() {
    layerDensitiesAll();
    let area = 0, depth = 0, heat = 0, thermo = 0, salinity = 0, surfaceArea = 0, ssh = 0, speed = 0, transport = 0, interiorT = 0, interiorH = 0;
    for (let i = 0; i < C; i++) {
      if (!cellOcean[i]) continue;
      const a = areaCell[i], top = wettedLayer(h, L, C, i, 0);
      area += a; depth += a * mixedDepths[i]; ssh = Math.max(ssh, Math.abs(eta[i]));
      if (h[top] > 0) { surfaceArea += a; salinity += a * (W[top] / h[top]); }
      thermo += a * thermocline(i);
      for (let k = 0; k < L; k++) heat += a * rhoCp * Q[at(k, i)];
      for (let k = 1; k < L; k++) { interiorT += Q[at(k, i)] * a; interiorH += h[at(k, i)] * a; }
    }
    for (let e = 0; e < E; e++) {
      speed = Math.max(speed, Math.abs(u[e]));
      let t = 0;
      for (let k = 0; k < L; k++) t += hEdge[ae(k, e)] * u[ae(k, e)];
      transport = Math.max(transport, Math.abs(t) * dvEdge[e]);
    }
    return { oceanUpperDepth: depth / area, oceanHeat: heat / area, oceanInteriorT: interiorH > 0 ? interiorT / interiorH : 0, oceanSpeed: speed, oceanThermoclineDepth: thermo / area, oceanSalinity: salinity / surfaceArea, oceanSSH: ssh, oceanTransport: transport / 1e6, oceanLimited: limited, oceanDried: dried, ...(drift ? drift.diagnostics() : {}) };
  }

  if (!adopting) build(new Float64Array(C).fill(288), new Float64Array(C), null);
  initialised = false;
  const sharedBuffers = { h: h.buffer, u: u.buffer, Q: Q.buffer, W: W.buffer, eta: eta.buffer, rhoMl: rhoMl.buffer, capacity: capacity.buffer, transmission: transmission.buffer, penetrated: penetrated.buffer, stress: stress.buffer, waves: waves.buffer, hEdge: hEdge.buffer, pressure: pressure.buffer, gradEta: gradEta.buffer, params: params.buffer, trialh: trial[0].buffer, trialu: trial[1].buffer, trialQ: trial[2].buffer, trialW: trial[3].buffer };
  Object.assign(sharedBuffers, { baroSlow: slow.buffer, baroU: U.buffer, baroDepth: depthEdge.buffer, baroEta: etaB.buffer, baroAvgU: avgU.buffer, baroAvgEta: avgEta.buffer, baroTrialEtaA: bTrial[0].buffer, baroTrialUA: bTrial[1].buffer, baroTrialEtaB: bTrialB[0].buffer, baroTrialUB: bTrialB[1].buffer, counts: countBuffer });
  bStages.forEach((stage, s) => { sharedBuffers[`baroStage${s}Eta`] = stage[0].buffer; sharedBuffers[`baroStage${s}U`] = stage[1].buffer; });
  Object.assign(sharedBuffers, { layerRho: layerRho.buffer, columnAbove: columnAbove.buffer, targetZ: targetZ.buffer, viscosity: viscosity.buffer, edgeBottom: edgeBottom.buffer, edgeAbove: edgeAbove.buffer, mixedDepths: mixedDepths.buffer, boundaryDepths: boundaryDepths.buffer, ...(isoKappa ? { isoKappa: isoKappa.buffer } : {}), heatIn: heatIn.buffer, saltIn: saltIn.buffer, shelfLoad: shelfLoad.buffer, eddyFlux: eddyFlux.buffer, eddyVolume: eddyVolume.buffer, eddyHeat: eddyHeat.buffer, eddySalt: eddySalt.buffer, ...(layerTau ? { layerTau: layerTau.buffer } : {}), ...(restrat ? { mleDepths: mleDepths.buffer, mleThickness: mleThickness.buffer, mleBuoyancy: mleBuoyancy.buffer, mleUstar: mleUstar.buffer } : {}), ...(biology ? { nutrients: nutrients.buffer, chlorophyll: chlorophyll.buffer, river: river.buffer } : {}), ...(riverRouting ? { riverStorage: riverStorage.buffer, riverDischarge: riverDischarge.buffer, ...(riverGroundwater ? { riverGroundwater: riverGroundwaterStore.buffer } : {}) } : {}) });
  stages.forEach((stage, s) => { sharedBuffers[`stage${s}h`] = stage[0].buffer; sharedBuffers[`stage${s}u`] = stage[1].buffer; sharedBuffers[`stage${s}Q`] = stage[2].buffer; sharedBuffers[`stage${s}W`] = stage[3].buffer; });
  return { state, trial, stages, layers: L, everySteps, h, u, Q, W, eta, D, sillEdge, hEdge, T0, S0, capacity, transmission, penetrated, lightIn, penetration, stress, fresh, calved, heatIn, saltIn, avgU, tendency, prepare, tendencyLayers, setLayerRunner(fn) { layerRunner = fn; }, setColumnRunner(fn) { columnRunner = fn; }, useSeaIce(concentration, seaIce = null) {
    seaCover = concentration; seaFlux = seaIce ? seaIce.oceanFlux : null;
    if (seaIce && !!seaIce.turbulent !== turbulent) throw new Error(`the ocean's iceExchange is ${transfer.mode} and the sea ice's is ${seaIce.iceExchange.mode}`);
    if (turbulent && seaIce) { seaWater = seaIce.waterHeat; seaConductance = seaIce.conductance; }
    if (drift) drift.attach(seaIce);
  }, useShortwave(sw) { seaShortwave = sw; }, biology, nutrients, chlorophyll, river, riverRouting, riverNetwork: riverNet, riverStorage, riverDischarge, riverGroundwater: riverGroundwaterStore, icebergMelt, bergWeight, shelfAndCalving, iceDrift: drift, advance, accumulate, meltCalved, melted, meltBase, shelfMelted, shelfDraw, shelfBudget, initialize, load, serialize, restartArrays, diagnostics, fields, foldUpwelling, setStress, readSurface, salt, writeSurface, phases, eddyTransport, rhoCp, edgeOcean, cellOcean, densities: rho, shared: sharedBuffers, vertical, generator, table, mixedDepths, boundaryDepths, isoKappa, viscosity, layerRho, regrid, columnPhysics, regridTargets, regridEdges, regridCells, columnCells, columnEdges, prepareCells, prepareEdges, rescaleCells, shiftEdges, eddyEdges, eddyCells, eddyApply, restratCells: restrat ? restratCells : undefined, restratification: restrat, restratScale, mleDepths, mleThickness, mleBuoyancy, mleUstar, baroPrep, baroCoriolis, baroEdges, baroCells, iceExchange: transfer, iceConductance, holdWater };
}
