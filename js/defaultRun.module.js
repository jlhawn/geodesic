/*
 * The saved runs the page starts from when its address names none, by
 * resolution. A chosen or given resolution starts from defaultRunFor(N),
 * regridded when no run is saved at that resolution.
 */
export const DEFAULT_RUNS = { 192: 'runs/twelve192_day0020.parts.json', 128: 'runs/w4128_day18615.parts.json', 64: 'runs/w464_day3285.parts.json' };
export const SEASONAL_RUNS = {};
export const DEFAULT_RUN = DEFAULT_RUNS[128];

export async function loadRunCatalog(fallbackDefaults = DEFAULT_RUNS, fallbackSeasonal = SEASONAL_RUNS) {
  try {
    const response = await fetch('runs/catalog.json', { cache: 'no-cache' });
    if (response.ok) {
      const data = await response.json();
      const defaults = data?.defaults && typeof data.defaults === 'object' ? { ...fallbackDefaults, ...data.defaults } : fallbackDefaults;
      const seasonal = data?.seasonal && typeof data.seasonal === 'object' ? data.seasonal : fallbackSeasonal;
      return { defaults, seasonal };
    }
  } catch {}
  return { defaults: fallbackDefaults, seasonal: fallbackSeasonal };
}

/*
 * The saved run for a resolution: the one at the lowest resolution that is
 * at least N, so a coarser model regrids a finer state down without
 * fetching more than it needs, and above the highest the highest.
 */
export function defaultRunFor(N, runs = DEFAULT_RUNS) {
  const resolutions = Object.keys(runs).map(Number).sort((a, b) => a - b);
  return runs[resolutions.find((n) => n >= N) ?? resolutions[resolutions.length - 1]];
}
