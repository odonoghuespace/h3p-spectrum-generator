// H3+ emission model: a JavaScript port of the forward model in h3ppy
// (Henrik Melin, https://github.com/henrikmelin/h3ppy, GPL-3.0), extended with an
// optional second line list.
//   h3ppy list: Neale, Miller & Tennyson (1996) subset; Q(T) from Miller et al. (2013).
//   MiZATeP list: Mizus et al. (2017), Bowesman et al. (2023), via ExoMol; Q(T) from its .pf file.
// Total emission: Miller et al. (2013).
(function () {
  'use strict';
  const k = 1.380649e-23, c = 299792458.0, h = 6.62607015e-34;
  const hc100 = h * c * 100.0;

  // Partition function polynomials, Miller et al. (2013), valid 100-10000 K.
  const Q_RANGES = [
    [100, 1800, [-1.11391, 0.0581076, 0.000302967, -2.83724e-7, 2.31119e-10, -7.15895e-14, 1.00150e-17]],
    [1800, 5000, [-22125.5, 51.1539, -0.0472256, 2.26131e-5, -5.85307e-9, 7.90879e-13, -4.28349e-17]],
    [5000, 10000, [-654293.0, 617.630, -0.237058, 4.74466e-5, -5.20566e-9, 3.05824e-13, -7.45152e-18]],
  ];
  // ln of the total emission per molecule (W sr^-1), Miller et al. (2013), valid 30-5000 K.
  const E_RANGES = [
    [30, 300, [-81.9599, 0.886768, -0.0264611, 0.000462693, -4.70108e-6, 2.84979e-8, -1.03090e-10, 2.13794e-13, -2.26029e-16, 8.66357e-20]],
    [300, 800, [-92.2048, 0.298920, -0.000962580, 1.82712e-6, -2.04420e-9, 1.24970e-12, -3.22212e-16]],
    [800, 1800, [-62.7016, 0.0526104, -7.22431e-5, 5.93118e-8, -2.83755e-11, 7.35415e-15, -8.01994e-19]],
    [1800, 5000, [-55.7672, 0.0162530, -7.68583e-6, 1.98412e-9, -2.68044e-13, 1.47026e-17]],
  ];
  function poly(coeffs, x) {
    let sum = 0;
    for (let i = coeffs.length - 1; i >= 0; i--) sum = sum * x + coeffs[i];
    return sum;
  }
  function pick(ranges, T) {
    const range = ranges.find(([lo, hi]) => T >= lo && T < hi);
    return range ? range[2] : null;
  }
  function millerQ(T) {
    const coeffs = pick(Q_RANGES, T);
    return coeffs ? poly(coeffs, T) : NaN;
  }
  function totalEmission(T, N) {
    const coeffs = pick(E_RANGES, T);
    return coeffs ? Math.exp(poly(coeffs, T)) * N : NaN;
  }

  // ---- line lists ----
  const lists = {};
  function addList(name, raw, Q, extra = {}) {
    const n = raw.nu.length;
    const wavelength = Float64Array.from(raw.nu, nu => 1e4 / nu);
    // Total upper-state degeneracy g_ns (2J+1): given directly, or as the h3ppy spin weight.
    const gtot = raw.gtot ? raw.gtot : Float64Array.from(raw.g, (g, i) => g * (2 * raw.J[i] + 1));
    lists[name] = { name, raw, n, wavelength, gtot, Q, cacheT: NaN, cache: null,
      range: [wavelength[0], wavelength[n - 1]], ...extra };
  }
  addList('h3ppy', window.H3P_LINES, millerQ, { total: totalEmission });
  function decode(b64, Type) {
    const bytes = Uint8Array.from(atob(b64), ch => ch.charCodeAt(0));
    return new Type(bytes.buffer, 0, bytes.length / Type.BYTES_PER_ELEMENT);
  }
  function addMizatep(packed) {
    const raw = {
      nu: decode(packed.nu, Float64Array), Eu: decode(packed.Eu, Float32Array), A: decode(packed.A, Float32Array),
      gtot: decode(packed.gtot, Uint8Array), J: decode(packed.J, Uint8Array), Jl: decode(packed.Jl, Uint8Array),
      band: decode(packed.band, Uint16Array), bands: packed.bands,
    };
    const pfT = packed.pfStep;
    const table = arr => T => {
      const x = T / pfT - 1, i = Math.floor(x);
      if (i < 0 || i + 1 >= arr.length) return NaN;
      return arr[i] + (arr[i + 1] - arr[i]) * (x - i);
    };
    const Q = table(packed.pf), cooling = table(packed.cf);
    // Weak-line background: emitted power per molecule in log-spaced bins on a temperature grid.
    const edges = decode(packed.bg.edges, Float64Array), nbin = packed.bg.nbin;
    const logP = decode(packed.bg.log10P, Float32Array), grid = packed.bg.T;
    const centre = new Float64Array(nbin), width = new Float64Array(nbin);
    for (let j = 0; j < nbin; j++) { centre[j] = (edges[j] + edges[j + 1]) / 2; width[j] = edges[j + 1] - edges[j]; }
    let cacheT = NaN, cache = null;
    // Interpolate log10 P linearly in 1/T (Boltzmann-like) between grid temperatures.
    function power(T) {
      if (T === cacheT) return cache;
      let i = 0;
      while (i < grid.length - 2 && grid[i + 1] < T) i++;
      const f = Math.min(1, Math.max(0, (1 / T - 1 / grid[i]) / (1 / grid[i + 1] - 1 / grid[i])));
      const out = new Float64Array(nbin);
      for (let j = 0; j < nbin; j++) {
        const a = logP[i * nbin + j], b = logP[(i + 1) * nbin + j];
        out[j] = a < -90 || b < -90 ? 0 : Math.pow(10, a + (b - a) * f);
      }
      cacheT = T; cache = out;
      return out;
    }
    addList('mizatep', raw, Q, { background: { centre, width, nbin, power }, relCut: packed.relCut,
      total: (T, N) => cooling(T) * N });
  }
  if (window.H3P_LINES_MIZATEP) addMizatep(window.H3P_LINES_MIZATEP);

  // Emitted power per molecule in each line (W sr^-1), as h3ppy's calculate_line_intensities.
  function lineIntensities(T, name = 'h3ppy') {
    const L = lists[name];
    if (L.cacheT === T) return L.cache;
    const Q = L.Q(T), { nu, Eu, A } = L.raw, out = new Float64Array(L.n);
    for (let i = 0; i < L.n; i++) {
      out[i] = L.gtot[i] * hc100 * nu[i] * Math.exp(-Eu[i] * hc100 / (k * T)) * A[i] / (Q * 4 * Math.PI);
    }
    L.cacheT = T; L.cache = out;
    return out;
  }

  // h3ppy converts resolving power R to one Gaussian sigma for the window:
  // sigma = mean(wavelength) / R / sqrt(2 pi).
  function sigmaFromR(meanWavelength, R) {
    return meanWavelength / R / Math.sqrt(2 * Math.PI);
  }

  // Spectral radiance (W m^-2 sr^-1 um^-1) on a uniform grid start + i*step.
  // Lines are summed out to +/-6 sigma, which differs from a full sum by < 1e-7.
  function spectrum({ T, N, sigma, start, step, n, list = 'h3ppy' }) {
    const L = lists[list], out = new Float64Array(n);
    const I = lineIntensities(T, list);
    const norm = 1 / (sigma * Math.sqrt(2 * Math.PI));
    const reach = 6 * sigma, end = start + step * (n - 1);
    const w = L.wavelength;
    for (let j = lowerBound(w, start - reach); j < L.n && w[j] <= end + reach; j++) {
      const amp = I[j] * N * norm;
      const i0 = Math.max(0, Math.ceil((w[j] - reach - start) / step));
      const i1 = Math.min(n - 1, Math.floor((w[j] + reach - start) / step));
      for (let i = i0; i <= i1; i++) {
        const d = start + i * step - w[j];
        out[i] += amp * Math.exp(-d * d / (2 * sigma * sigma));
      }
    }
    if (L.background) addBackground(L.background, T, N, sigma, (wave, value, reach) => {
      const i0 = Math.max(0, Math.ceil((wave - reach - start) / step));
      const i1 = Math.min(n - 1, Math.floor((wave + reach - start) / step));
      for (let i = i0; i <= i1; i++) out[i] += value(start + i * step);
    }, start, end);
    return out;
  }
  // Each background bin is spread as a Gaussian whose width combines the instrument sigma
  // with the bin's own width (boxcar variance width^2 / 12).
  function addBackground(bg, T, N, sigma, emit, lo, hi) {
    const P = bg.power(T);
    for (let j = 0; j < bg.nbin; j++) {
      if (!P[j]) continue;
      const s = Math.sqrt(sigma * sigma + bg.width[j] * bg.width[j] / 12), reach = 6 * s, w = bg.centre[j];
      if (w + reach < lo || w - reach > hi) continue;
      const amp = P[j] * N / (s * Math.sqrt(2 * Math.PI));
      emit(w, x => { const d = x - w; return amp * Math.exp(-d * d / (2 * s * s)); }, reach);
    }
  }
  function backgroundIn(list, T, lo, hi) {
    const bg = lists[list].background;
    if (!bg) return 0;
    const P = bg.power(T);
    let sum = 0;
    for (let j = 0; j < bg.nbin; j++) if (bg.centre[j] >= lo && bg.centre[j] <= hi) sum += P[j];
    return sum;
  }
  function lowerBound(arr, x) {
    let lo = 0, hi = arr.length;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (arr[mid] < x) lo = mid + 1; else hi = mid; }
    return lo;
  }

  // Same, on an arbitrary wavelength array, with no truncation (used to check against h3ppy).
  function spectrumAt({ T, N, sigma, wave, list = 'h3ppy' }) {
    const L = lists[list], out = new Float64Array(wave.length);
    const I = lineIntensities(T, list);
    const norm = 1 / (sigma * Math.sqrt(2 * Math.PI));
    for (let i = 0; i < wave.length; i++) {
      let sum = 0;
      for (let j = 0; j < L.n; j++) {
        const d = wave[i] - L.wavelength[j];
        sum += I[j] * norm * Math.exp(-d * d / (2 * sigma * sigma));
      }
      out[i] = sum * N;
    }
    return out;
  }

  // Radiance at one wavelength using only lines within 6 sigma (fast, for hover readouts).
  function radianceAt({ T, N, sigma, wave, list = 'h3ppy' }) {
    const L = lists[list], I = lineIntensities(T, list);
    const norm = 1 / (sigma * Math.sqrt(2 * Math.PI));
    let sum = 0;
    for (let j = lowerBound(L.wavelength, wave - 6 * sigma); j < L.n && L.wavelength[j] <= wave + 6 * sigma; j++) {
      const d = wave - L.wavelength[j];
      sum += I[j] * norm * Math.exp(-d * d / (2 * sigma * sigma));
    }
    let bgSum = 0;
    if (L.background) addBackground(L.background, T, N, sigma, (w, value) => { bgSum += value(wave); }, wave, wave);
    return sum * N + bgSum;
  }

  function nearestLine(wave, list = 'h3ppy') {
    const w = lists[list].wavelength;
    const j = lowerBound(w, wave);
    if (j === 0) return 0;
    if (j >= w.length) return w.length - 1;
    return wave - w[j - 1] < w[j] - wave ? j - 1 : j;
  }

  // Planck spectral radiance, W m^-2 sr^-1 um^-1.
  function planck(waveUm, T) {
    const lam = waveUm * 1e-6;
    return 2 * h * c * c / Math.pow(lam, 5) / Math.expm1(h * c / (lam * k * T)) * 1e-6;
  }

  window.H3P = {
    lists, addMizatep, millerQ, totalEmission, lineIntensities, sigmaFromR, spectrum, spectrumAt,
    radianceAt, nearestLine, planck, lowerBound, backgroundIn,
    // kept for the h3ppy comparison checks
    get wavelength() { return lists.h3ppy.wavelength; }, get count() { return lists.h3ppy.n; },
    partition: millerQ,
  };
})();
