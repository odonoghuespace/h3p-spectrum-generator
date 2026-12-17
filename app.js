(function () {
  'use strict';
  const $ = id => document.getElementById(id);
  const CURRENT = '#23b39b';
  // Validated for a dark surface (lightness, chroma, colour-blind separation).
  const PIN_COLORS = ['#d98432', '#d863a0', '#4299dc'];
  const MAX_SAMPLES = 4e6;
  const BB_COLOR = '#9aa6b2';
  const LIST_NAMES = { h3ppy: 'h3ppy (Neale et al. 1996)', mizatep: 'MiZATeP (ExoMol)' };
  // Window covered by each list (MiZATeP's weak-line background spans the full 0.5-10 um).
  const listRange = name => name === 'mizatep' ? [0.5, 10] : [1.27, 6.71];

  const state = {
    T: 800, N: 1e16, R: 2500, wMin: 3.0, wMax: 4.2,
    view: [3.0, 4.2], logY: false, pins: [], list: 'h3ppy', bb: 'off',
  };

  // ---------- formatting ----------
  const SUP = { '-': '⁻', '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹' };
  const sup = n => String(n).replace(/[-0-9]/g, ch => SUP[ch]);
  function sci(v, digits = 3) {
    if (!Number.isFinite(v)) return '–';
    if (v === 0) return '0';
    const p = Math.floor(Math.log10(Math.abs(v)));
    if (p >= -2 && p <= 3) return v.toPrecision(digits);
    const m = v / 10 ** p;
    return m.toPrecision(digits) + '×10' + sup(p);
  }
  const groupR = r => Math.round(r).toLocaleString('en-GB');
  const RAD = 'W m⁻² sr⁻¹ µm⁻¹';

  // ---------- model helpers ----------
  const sigmaFor = R => H3P.sigmaFromR((state.wMin + state.wMax) / 2, R);
  function sample(curve, lo, hi, minPerSigma, maxPoints) {
    const sigma = sigmaFor(curve.R);
    let step = sigma / minPerSigma;
    if (maxPoints) step = Math.min(step, (hi - lo) / maxPoints);
    let n = Math.floor((hi - lo) / step) + 1;
    if (n > MAX_SAMPLES) { n = MAX_SAMPLES; step = (hi - lo) / (n - 1); }
    return { start: lo, step, n, y: H3P.spectrum({ T: curve.T, N: curve.N, sigma, start: lo, step, n, list: curve.list }) };
  }
  function radianceAt(curve, wave) {
    return H3P.radianceAt({ T: curve.T, N: curve.N, sigma: sigmaFor(curve.R), wave, list: curve.list });
  }
  const current = () => ({ T: state.T, N: state.N, R: state.R, list: state.list, color: CURRENT, label: 'Current' });
  const describe = c => `${Math.round(c.T)} K · ${sci(c.N, 2)} m⁻² · R ${groupR(c.R)}` + (c.list === 'mizatep' ? ' · MiZATeP' : '');

  // ---------- controls ----------
  function syncInputs() {
    $('tRange').value = state.T; $('tNum').value = state.T; $('tOut').textContent = Math.round(state.T) + ' K';
    $('nRange').value = Math.log10(state.N); $('nOut').textContent = sci(state.N, 3) + ' m⁻²';
    if (document.activeElement !== $('nNum')) $('nNum').value = state.N.toExponential(2).replace('e+', 'e');
    $('rRange').value = Math.log10(state.R); $('rNum').value = Math.round(state.R); $('rOut').textContent = groupR(state.R);
    if (document.activeElement !== $('wMin')) $('wMin').value = +state.wMin.toFixed(4);
    if (document.activeElement !== $('wMax')) $('wMax').value = +state.wMax.toFixed(4);
    for (const b of $('rPresets').children) b.classList.toggle('on', Number(b.dataset.r) === Math.round(state.R));
    for (const b of $('wPresets').children) {
      const [a, z] = b.dataset.w === 'all' ? listRange(state.list) : b.dataset.w.split(',').map(Number);
      b.classList.toggle('on', Math.abs(a - state.wMin) < 1e-9 && Math.abs(z - state.wMax) < 1e-9);
    }
    const sigma = sigmaFor(state.R), mid = (state.wMin + state.wMax) / 2;
    $('widthNote').textContent = `σ = ${sigma.toPrecision(3)} µm, FWHM ≈ ${(2.3548 * sigma).toPrecision(3)} µm at ${mid.toFixed(2)} µm ` +
      '(h3ppy: σ = λ̄ / (R√2π), λ̄ = window centre)';
    $('linScale').setAttribute('aria-pressed', String(!state.logY));
    $('logScale').setAttribute('aria-pressed', String(state.logY));
    $('listH3ppy').setAttribute('aria-pressed', String(state.list === 'h3ppy'));
    $('listMizatep').setAttribute('aria-pressed', String(state.list === 'mizatep'));
    $('bbMode').value = state.bb;
    const [cLo, cHi] = listRange(state.list), note = $('listNote');
    const outside = state.wMin < cLo - 1e-3 || state.wMax > cHi + 1e-3;
    note.classList.toggle('warn', outside && state.list === 'h3ppy');
    note.innerHTML = state.list === 'h3ppy'
      ? (outside ? `The h3ppy list stops at ${cLo.toFixed(2)}–${cHi.toFixed(2)} µm. <button type="button" id="toMizatep">Use MiZATeP</button>`
        : 'h3ppy line list (Neale, Miller &amp; Tennyson 1996 subset); matches h3ppy exactly.')
      : `MiZATeP (ExoMol), 0.5–10 µm: the ${H3P.lists.mizatep ? H3P.lists.mizatep.n.toLocaleString('en-GB') : '…'} strongest lines individually, plus every weaker line summed into a smooth background (R = 2000). Q(T) and total emission from ExoMol. Energies are from J = 0; h3ppy's are 64.12 cm⁻¹ lower, which makes its lines brighter by e^(92.25/T).`;
    $('toMizatep')?.addEventListener('click', () => setList('mizatep'));
    $('clearPins').disabled = !state.pins.length;
    $('pin').disabled = state.pins.length >= PIN_COLORS.length;
  }
  function updateReadouts() {
    // h3ppy: Miller et al. (2013) total emission; MiZATeP: the ExoMol cooling function.
    const total = H3P.lists[state.list].total(state.T, state.N);
    $('eOut').parentElement.title = state.list === 'mizatep' ? 'ExoMol MiZATeP cooling function' : 'Miller et al. (2013) fit';
    $('eOut').textContent = Number.isFinite(total) ? sci(total) + ' W m⁻² sr⁻¹' : 'outside fit range';
    const L = H3P.lists[state.list], I = H3P.lineIntensities(state.T, state.list);
    let inWindow = 0;
    for (let j = H3P.lowerBound(L.wavelength, state.wMin); j < L.n && L.wavelength[j] <= state.wMax; j++) inWindow += I[j] * state.N;
    inWindow += H3P.backgroundIn(state.list, state.T, state.wMin, state.wMax) * state.N;
    $('wOut').textContent = sci(inWindow) + ' W m⁻² sr⁻¹';
    const s = sample(current(), state.wMin, state.wMax, 4);
    let best = 0;
    for (let i = 1; i < s.n; i++) if (s.y[i] > s.y[best]) best = i;
    $('pOut').textContent = s.y[best] > 0
      ? `${sci(s.y[best])} at ${(s.start + best * s.step).toFixed(4)} µm` : '–';
  }
  function update(resetView) {
    if (resetView) state.view = [state.wMin, state.wMax];
    syncInputs();
    updateReadouts();
    draw();
  }

  const clampT = t => Math.min(4990, Math.max(100, t));
  $('tRange').addEventListener('input', e => { state.T = clampT(Number(e.target.value)); update(); });
  $('tNum').addEventListener('change', e => { const t = Number(e.target.value); if (Number.isFinite(t)) state.T = clampT(t); update(); });
  $('nRange').addEventListener('input', e => { state.N = 10 ** Number(e.target.value); update(); });
  $('nNum').addEventListener('change', e => {
    const text = e.target.value.trim().replace(/\s*[x×]\s*10\^?/i, 'e').replace(/\^/, '');
    const n = Number(text);
    if (Number.isFinite(n) && n > 0) state.N = Math.min(1e22, Math.max(1e8, n));
    $('nNum').blur(); update();
  });
  const roundR = r => r >= 10000 ? Math.round(r / 100) * 100 : r >= 1000 ? Math.round(r / 10) * 10 : Math.round(r);
  $('rRange').addEventListener('input', e => { state.R = roundR(10 ** Number(e.target.value)); update(); });
  $('rNum').addEventListener('change', e => { const r = Number(e.target.value); if (r > 0) state.R = Math.min(2e5, Math.max(10, r)); update(); });
  $('rPresets').addEventListener('click', e => { const r = e.target.dataset?.r; if (r) { state.R = Number(r); update(); } });
  function setWindow(lo, hi) {
    lo = Math.max(0.5, Math.min(10, lo)); hi = Math.max(0.5, Math.min(10, hi));
    if (hi - lo < 0.002) return update();
    state.wMin = lo; state.wMax = hi; update(true);
  }
  for (const id of ['wMin', 'wMax']) {
    $(id).addEventListener('change', () => {
      const a = Number($('wMin').value), b = Number($('wMax').value);
      if (Number.isFinite(a) && Number.isFinite(b)) setWindow(Math.min(a, b), Math.max(a, b)); else update();
    });
  }
  $('wPresets').addEventListener('click', e => {
    const w = e.target.dataset?.w;
    if (w === '0.5,1.3' && state.list === 'h3ppy') return setList('mizatep', [0.5, 1.3]);
    if (w) setWindow(...(w === 'all' ? listRange(state.list) : w.split(',').map(Number)));
  });
  // The MiZATeP list (~2 MB) loads only when first chosen.
  let loading = null;
  function setList(name, windowAfter) {
    const apply = () => {
      state.list = name;
      if (windowAfter) setWindow(...windowAfter); else update();
    };
    if (name === 'h3ppy' || H3P.lists.mizatep) return apply();
    if (loading) return;
    $('listNote').textContent = 'Loading MiZATeP line list…';
    loading = document.createElement('script');
    loading.src = 'h3p-lines-mizatep.js?v=2';
    loading.onload = () => { H3P.addMizatep(window.H3P_LINES_MIZATEP); apply(); };
    loading.onerror = () => { loading = null; $('listNote').textContent = 'Could not load the MiZATeP line list.'; };
    document.head.appendChild(loading);
  }
  $('listH3ppy').addEventListener('click', () => setList('h3ppy'));
  $('listMizatep').addEventListener('click', () => setList('mizatep'));
  $('bbMode').addEventListener('change', e => { state.bb = e.target.value; update(); });
  $('linScale').addEventListener('click', () => { state.logY = false; update(); });
  $('logScale').addEventListener('click', () => { state.logY = true; update(); });
  $('pin').addEventListener('click', () => {
    if (state.pins.length >= PIN_COLORS.length) return;
    const used = new Set(state.pins.map(p => p.color));
    state.pins.push({ T: state.T, N: state.N, R: state.R, list: state.list, color: PIN_COLORS.find(c => !used.has(c)) });
    update();
  });
  $('clearPins').addEventListener('click', () => { state.pins = []; update(); });

  // ---------- plot ----------
  const canvas = $('plot'), tip = $('tip');
  const M = { left: 70, right: 18, top: 40, bottom: 44 };
  let frame = null, drag = null, hoverX = null;

  function niceTicks(lo, hi, target) {
    const span = hi - lo, raw = span / target, mag = 10 ** Math.floor(Math.log10(raw));
    const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => span / s <= target) || 10 * mag;
    const ticks = [];
    for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) ticks.push(+v.toPrecision(12));
    return { ticks, step };
  }
  function decimals(step) { return Math.max(0, -Math.floor(Math.log10(step) + 1e-9)); }

  function render(ctx, W, H, opts = {}) {
    const [lo, hi] = state.view;
    const curves = [...state.pins.map(p => ({ ...p })), current()];
    const bbOn = state.bb !== 'off';
    M.top = 18 + 17 * (curves.length + (bbOn ? 1 : 0));  // room for the legend above the plot
    const pw = W - M.left - M.right, ph = H - M.top - M.bottom;
    ctx.fillStyle = '#0b1016'; ctx.fillRect(0, 0, W, H);
    const series = curves.map(c => sample(c, lo, hi, 4, pw * 4));
    let ymax = 0;
    for (const s of series) for (let i = 0; i < s.n; i++) if (s.y[i] > ymax) ymax = s.y[i];
    const h3max = ymax;
    // Blackbody at the current temperature: true radiance, or scaled to the H3+ peak.
    let bb = null;
    if (bbOn) {
      const n = Math.max(2, Math.round(pw * 2)), step = (hi - lo) / (n - 1), y = new Float64Array(n);
      let bmax = 0;
      for (let i = 0; i < n; i++) { y[i] = H3P.planck(lo + i * step, state.T); if (y[i] > bmax) bmax = y[i]; }
      const scale = state.bb === 'scaled' && ymax > 0 && bmax > 0 ? ymax / bmax : 1;
      for (let i = 0; i < n; i++) y[i] *= scale;
      bb = { start: lo, step, n, y, scale };
      if (state.bb === 'true') ymax = Math.max(ymax, bmax);
    }
    if (!(ymax > 0)) ymax = 1;
    // Log floor follows the H3+ curves, so a true-scale blackbody can't push them off the axis.
    const ylo = state.logY ? (h3max > 0 ? h3max : ymax) * 1e-5 : 0, yhi = state.logY ? ymax * 2.5 : ymax * 1.08;
    const X = w => M.left + (w - lo) / (hi - lo) * pw;
    const Y = state.logY
      ? v => M.top + ph - (Math.log10(Math.max(v, ylo)) - Math.log10(ylo)) / (Math.log10(yhi) - Math.log10(ylo)) * ph
      : v => M.top + ph - (v - ylo) / (yhi - ylo) * ph;

    // grid and axes
    ctx.font = '12px system-ui, sans-serif';
    ctx.strokeStyle = '#1b2532'; ctx.lineWidth = 1; ctx.fillStyle = '#8b98a8';
    const xt = niceTicks(lo, hi, Math.max(3, Math.floor(pw / 90)));
    ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    for (const t of xt.ticks) {
      const x = Math.round(X(t)) + .5;
      ctx.beginPath(); ctx.moveTo(x, M.top); ctx.lineTo(x, M.top + ph); ctx.stroke();
      ctx.fillText(t.toFixed(decimals(xt.step)), x, M.top + ph + 7);
    }
    ctx.fillText('Wavelength (µm)', M.left + pw / 2, M.top + ph + 25);
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    let yLabel = 'Radiance (' + RAD + ')';
    if (state.logY) {
      for (let p = Math.ceil(Math.log10(ylo)); p <= Math.floor(Math.log10(yhi)); p++) {
        const y = Math.round(Y(10 ** p)) + .5;
        ctx.beginPath(); ctx.moveTo(M.left, y); ctx.lineTo(M.left + pw, y); ctx.stroke();
        ctx.fillText('10' + sup(p), M.left - 8, y);
      }
    } else {
      const p = Math.floor(Math.log10(yhi));
      const scale = 10 ** p;
      const yt = niceTicks(0, yhi / scale, Math.max(3, Math.floor(ph / 60)));
      for (const t of yt.ticks) {
        const y = Math.round(Y(t * scale)) + .5;
        ctx.beginPath(); ctx.moveTo(M.left, y); ctx.lineTo(M.left + pw, y); ctx.stroke();
        ctx.fillText(t.toFixed(decimals(yt.step)), M.left - 8, y);
      }
      if (p !== 0) yLabel = 'Radiance (10' + sup(p) + ' ' + RAD + ')';
    }
    ctx.save(); ctx.translate(16, M.top + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(yLabel, 0, 0); ctx.restore();
    ctx.strokeStyle = '#3a4a5e'; ctx.strokeRect(M.left + .5, M.top + .5, pw, ph);

    // curves: min/max per pixel column when dense, else a plain polyline
    ctx.save();
    ctx.beginPath(); ctx.rect(M.left, M.top, pw, ph); ctx.clip();
    ctx.lineJoin = 'round';
    if (bb) {
      ctx.strokeStyle = BB_COLOR; ctx.lineWidth = 1.5; ctx.setLineDash([6, 4]);
      ctx.beginPath();
      for (let i = 0; i < bb.n; i++) { const x = X(bb.start + i * bb.step), y = Y(bb.y[i]); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }
      ctx.stroke(); ctx.setLineDash([]);
    }
    series.forEach((s, k) => {
      const c = curves[k];
      ctx.strokeStyle = c.color; ctx.lineWidth = c.label ? 1.75 : 1.4;
      ctx.beginPath();
      const perPx = s.n / pw;
      if (perPx <= 2) {
        for (let i = 0; i < s.n; i++) {
          const x = X(s.start + i * s.step), y = Y(s.y[i]);
          i ? ctx.lineTo(x, y) : ctx.moveTo(x, y);
        }
      } else {
        let col = -1, mn = 0, mx = 0, first = true;
        const flush = () => {
          const x = M.left + col + .5;
          if (first) { ctx.moveTo(x, Y(mx)); first = false; } else ctx.lineTo(x, Y(mx));
          ctx.lineTo(x, Y(mn));
        };
        for (let i = 0; i < s.n; i++) {
          const c2 = Math.floor((s.start + i * s.step - lo) / (hi - lo) * pw);
          const v = s.y[i];
          if (c2 !== col) { if (col >= 0) flush(); col = c2; mn = mx = v; }
          else { if (v < mn) mn = v; if (v > mx) mx = v; }
        }
        if (col >= 0) flush();
      }
      ctx.stroke();
    });
    ctx.restore();

    // legend, top right inside the plot
    ctx.font = '12px system-ui, sans-serif'; ctx.textBaseline = 'middle'; ctx.textAlign = 'left';
    const entries = curves.slice().reverse().map(c => ({ c, text: (c.label ? 'Current: ' : '') + describe(c) }));
    if (bb) entries.push({ c: { color: BB_COLOR, dashed: true }, text: `Blackbody ${Math.round(state.T)} K` + (bb.scale !== 1 ? ` ×${sci(bb.scale, 2)}` : '') });
    let ly = 12;
    for (const { c, text } of entries) {
      const tw = ctx.measureText(text).width;
      const x0 = W - M.right - tw - 26;
      ctx.strokeStyle = c.color; ctx.lineWidth = 2; ctx.setLineDash(c.dashed ? [4, 3] : []);
      ctx.beginPath(); ctx.moveTo(x0, ly); ctx.lineTo(x0 + 16, ly); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = '#cfd8e3'; ctx.fillText(text, x0 + 22, ly);
      ly += 17;
    }

    if (opts.credit) {
      ctx.fillStyle = '#6f7e8f'; ctx.font = '11px system-ui, sans-serif'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
      ctx.fillText(state.list === 'mizatep'
        ? 'H3+ model: h3ppy port; MiZATeP line list (Mizus et al. 2017; Bowesman et al. 2023, ExoMol)'
        : 'H3+ model: h3ppy port; line list Neale, Miller & Tennyson (1996); Q(T) Miller et al. (2013)', 10, H - 4);
    }
    return { X, Y, lo, hi, pw, ph, curves, bb };
  }

  function draw() {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = canvas.clientWidth, H = canvas.clientHeight;
    if (!W || !H) return;
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    frame = render(ctx, W, H);
    if (drag && drag.moved) {
      const a = Math.min(drag.x0, drag.x1), b = Math.max(drag.x0, drag.x1);
      ctx.fillStyle = 'rgba(35,179,155,.14)'; ctx.fillRect(a, M.top, b - a, frame.ph);
      ctx.strokeStyle = 'rgba(35,179,155,.7)'; ctx.strokeRect(a + .5, M.top + .5, b - a, frame.ph);
    }
    if (hoverX !== null && !drag) drawHover(ctx);
  }

  function drawHover(ctx) {
    const { lo, hi, pw, ph, Y, curves, bb } = frame;
    const x = Math.min(M.left + pw, Math.max(M.left, hoverX));
    const wave = lo + (x - M.left) / pw * (hi - lo);
    ctx.strokeStyle = 'rgba(230,237,243,.35)'; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(Math.round(x) + .5, M.top); ctx.lineTo(Math.round(x) + .5, M.top + ph); ctx.stroke();
    const rows = curves.slice().reverse().map(c => {
      const v = radianceAt(c, wave);
      ctx.fillStyle = c.color; ctx.beginPath(); ctx.arc(x, Y(v), 3.5, 0, 2 * Math.PI); ctx.fill();
      return `<div><span class="sw" style="background:${c.color}"></span>${sci(v)} ${RAD}</div>`;
    });
    if (bb) {
      const v = H3P.planck(wave, state.T) * bb.scale;
      rows.push(`<div><span class="sw" style="background:${BB_COLOR}"></span>${sci(v)} ${RAD} (blackbody${bb.scale !== 1 ? ', scaled' : ''})</div>`);
    }
    // nearest catalogue line within 3 sigma
    const sigma = sigmaFor(state.R), list = H3P.lists[state.list];
    // strongest line within 3 sigma of the cursor at the current temperature
    const raw = list.raw, I = H3P.lineIntensities(state.T, state.list);
    let near = -1;
    for (let j = H3P.lowerBound(list.wavelength, wave - 3 * sigma); j < list.n && list.wavelength[j] <= wave + 3 * sigma; j++) {
      if (near < 0 || I[j] > I[near]) near = j;
    }
    let lineText = '';
    if (near >= 0) {
      const label = raw.bands ? raw.bands[raw.band[near]] : '';
      const band = !raw.bands ? '' : label.includes('?') ? ' · band unassigned' : ' · ' + label;
      const J = raw.Jl ? `J ${raw.J[near]}→${raw.Jl[near]}` : `J′ ${raw.J[near]}`;
      lineText = `<div style="color:#8b98a8">Line ${list.wavelength[near].toFixed(5)} µm${band} · ${J} · E′ ${raw.Eu[near].toFixed(1)} cm⁻¹</div>`;
    }
    tip.innerHTML = `<div><b>${wave.toFixed(5)} µm</b></div>${rows.join('')}${lineText}`;
    tip.hidden = false;
    const box = canvas.getBoundingClientRect(), host = canvas.parentElement.getBoundingClientRect();
    const left = box.left - host.left + x + 14;
    tip.style.left = (left + tip.offsetWidth > host.width - 8 ? left - tip.offsetWidth - 28 : left) + 'px';
    tip.style.top = (box.top - host.top + M.top + 8) + 'px';
  }

  function waveAt(px) {
    const { lo, hi, pw } = frame;
    return lo + (Math.min(M.left + pw, Math.max(M.left, px)) - M.left) / pw * (hi - lo);
  }
  canvas.addEventListener('pointerdown', e => {
    if (e.button !== 0) return;
    canvas.setPointerCapture(e.pointerId);
    drag = { x0: e.offsetX, x1: e.offsetX, moved: false };
  });
  canvas.addEventListener('pointermove', e => {
    hoverX = e.offsetX;
    if (drag) { drag.x1 = e.offsetX; drag.moved = Math.abs(drag.x1 - drag.x0) > 4; tip.hidden = true; }
    draw();
  });
  canvas.addEventListener('pointerup', () => {
    if (drag && drag.moved) {
      const a = waveAt(Math.min(drag.x0, drag.x1)), b = waveAt(Math.max(drag.x0, drag.x1));
      if (b - a > 1e-6) state.view = [a, b];
    }
    drag = null; draw();
  });
  canvas.addEventListener('pointerleave', () => { if (!drag) { hoverX = null; tip.hidden = true; draw(); } });
  canvas.addEventListener('dblclick', () => { state.view = [state.wMin, state.wMax]; draw(); });
  canvas.addEventListener('wheel', e => {
    e.preventDefault();
    const [lo, hi] = state.view, at = waveAt(e.offsetX);
    const f = Math.pow(1.0015, e.deltaY * (e.deltaMode === 1 ? 33 : 1));
    let a = at - (at - lo) * f, b = at + (hi - at) * f;
    a = Math.max(state.wMin, a); b = Math.min(state.wMax, b);
    if (b - a > 1e-6) state.view = [a, b];
    draw();
  }, { passive: false });
  new ResizeObserver(() => draw()).observe(canvas);

  // ---------- downloads ----------
  function save(name, href) {
    const a = document.createElement('a');
    a.download = name; a.href = href; a.click();
  }
  const stem = () => `h3p_${Math.round(state.T)}K_N${state.N.toExponential(1).replace('+', '')}_R${Math.round(state.R)}`;
  $('csv').addEventListener('click', () => {
    const [lo, hi] = state.view;
    const curves = [current(), ...state.pins];
    const base = sample(curves[0], lo, hi, 3);
    const n = Math.min(base.n, 1e6), step = (hi - lo) / Math.max(1, n - 1);
    const cols = curves.map(c => H3P.spectrum({ T: c.T, N: c.N, sigma: sigmaFor(c.R), start: lo, step, n, list: c.list }));
    const lines = [
      '# H3+ model spectra (LTE, optically thin). Port of h3ppy (H. Melin, https://github.com/henrikmelin/h3ppy).',
      '# h3ppy line list: Neale, Miller & Tennyson (1996) ApJ 464, 516, with Q(T) from Miller et al. (2013) J. Phys. Chem. A 117, 9770.',
      '# MiZATeP line list: Mizus et al. (2017) MNRAS 468, 1717; Bowesman et al. (2023) MNRAS 519, 6333; via ExoMol, with the ExoMol Q(T).',
      '# Radiance in W m-2 sr-1 um-1. Line width sigma = mean(window) / (R sqrt(2 pi)), window ' + state.wMin + '-' + state.wMax + ' um.',
      ...curves.map((c, k) => `# column ${k + 2}: T = ${c.T} K, N = ${c.N.toExponential(4)} m-2, R = ${c.R}, sigma = ${sigmaFor(c.R).toExponential(4)} um, list = ${LIST_NAMES[c.list]}`),
    ];
    const header = ['wavelength_um', ...curves.map((c, k) => k ? `radiance_pinned_${k}` : 'radiance')];
    if (state.bb !== 'off') {
      lines.push(`# column ${curves.length + 2}: blackbody at ${state.T} K, true radiance (not scaled)`);
      header.push('blackbody');
    }
    lines.push(header.join(','));
    for (let i = 0; i < n; i++) {
      const wave = lo + i * step;
      let row = wave.toFixed(7) + ',' + cols.map(y => y[i].toExponential(5)).join(',');
      if (state.bb !== 'off') row += ',' + H3P.planck(wave, state.T).toExponential(5);
      lines.push(row);
    }
    const url = URL.createObjectURL(new Blob([lines.join('\n') + '\n'], { type: 'text/csv' }));
    save(stem() + '.csv', url);
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  });
  $('png').addEventListener('click', () => {
    const out = document.createElement('canvas');
    out.width = 1600; out.height = 900;
    const ctx = out.getContext('2d');
    ctx.scale(1.25, 1.25);
    render(ctx, 1280, 720, { credit: true });
    save(stem() + '.png', out.toDataURL('image/png'));
  });

  // ---------- EPS: a small Canvas 2D stand-in that writes PostScript ----------
  // Light print colours; curve colours are kept.
  const PRINT = { '#0b1016': '#ffffff', '#1b2532': '#e1e5ea', '#8b98a8': '#333333', '#cfd8e3': '#111111',
    '#3a4a5e': '#555555', '#6f7e8f': '#555555', [BB_COLOR]: '#6b7785' };
  const SUPCH = '⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺';
  const SUPTO = '0123456789-+';
  const ASCII = { '–': '-', '—': '-', '′': "'", '→': '->', '−': '-' };
  const measurer = document.createElement('canvas').getContext('2d');
  function textRuns(text, size) {
    const runs = [];
    for (const ch of text) {
      const k = SUPCH.indexOf(ch);
      const sup = k >= 0, c = sup ? SUPTO[k] : (ASCII[ch] || (ch.charCodeAt(0) < 256 ? ch : '?'));
      const last = runs[runs.length - 1];
      if (last && last.sup === sup) last.s += c; else runs.push({ sup, s: c });
    }
    for (const r of runs) {
      r.size = r.sup ? size * 0.7 : size;
      r.rise = r.sup ? size * 0.38 : 0;
      measurer.font = r.size + 'px Arial, Helvetica, sans-serif';
      r.w = measurer.measureText(r.s).width;
    }
    return runs;
  }
  const psStr = t => '(' + [...t].map(ch => {
    const c = ch.charCodeAt(0);
    if (ch === '(' || ch === ')' || ch === '\\') return '\\' + ch;
    return c > 126 ? '\\' + c.toString(8).padStart(3, '0') : ch;
  }).join('') + ')';
  function psColor(css) {
    css = PRINT[css.toLowerCase()] || css;
    let r = 0, g = 0, b = 0;
    const m = css.match(/^#([0-9a-f]{6})$/i), q = css.match(/rgba?\(([^)]+)\)/);
    if (m) { const v = parseInt(m[1], 16); r = v >> 16; g = (v >> 8) & 255; b = v & 255; }
    else if (q) [r, g, b] = q[1].split(',').map(Number);
    return [r, g, b].map(v => (v / 255).toFixed(3)).join(' ') + ' setrgbcolor';
  }
  function epsContext(W, H) {
    const out = [], f = v => +v.toFixed(2);
    let st = { fillStyle: '#000000', strokeStyle: '#000000', lineWidth: 1, font: '12px sans-serif',
      textAlign: 'start', textBaseline: 'alphabetic', lineJoin: 'miter', dash: [] };
    const stack = [];
    const fontSize = () => parseFloat(st.font) || 12;
    const pen = () => `${psColor(st.strokeStyle)} ${f(st.lineWidth)} setlinewidth ${st.lineJoin === 'round' ? 1 : 0} setlinejoin [${st.dash.join(' ')}] 0 setdash`;
    const ctx = {
      save() { stack.push({ ...st, dash: st.dash.slice() }); out.push('gsave'); },
      restore() { if (stack.length) st = stack.pop(); out.push('grestore'); },
      translate(x, y) { out.push(`${f(x)} ${f(y)} translate`); },
      rotate(a) { out.push(`${f(a * 180 / Math.PI)} rotate`); },
      scale(x, y) { out.push(`${x} ${y} scale`); },
      setLineDash(d) { st.dash = d.slice(); },
      beginPath() { out.push('newpath'); },
      moveTo(x, y) { out.push(`${f(x)} ${f(y)} m`); },
      lineTo(x, y) { out.push(`${f(x)} ${f(y)} l`); },
      rect(x, y, w, h) { out.push(`${f(x)} ${f(y)} ${f(w)} ${f(h)} re`); },
      arc(x, y, r, a0, a1) { out.push(`${f(x)} ${f(y)} ${f(r)} ${f(a0 * 180 / Math.PI)} ${f(a1 * 180 / Math.PI)} arc`); },
      closePath() { out.push('closepath'); },
      stroke() { out.push(`gsave ${pen()} stroke grestore`); },
      fill() { out.push(`gsave ${psColor(st.fillStyle)} fill grestore`); },
      clip() { out.push('clip'); },
      fillRect(x, y, w, h) { out.push(`${psColor(st.fillStyle)} ${f(x)} ${f(y)} ${f(w)} ${f(h)} rectfill`); },
      strokeRect(x, y, w, h) { out.push(`gsave ${pen()} ${f(x)} ${f(y)} ${f(w)} ${f(h)} rectstroke grestore`); },
      measureText(t) { return { width: textRuns(t, fontSize()).reduce((a, r) => a + r.w, 0) }; },
      fillText(t, x, y) {
        const size = fontSize(), runs = textRuns(t, size), w = runs.reduce((a, r) => a + r.w, 0);
        const dx = st.textAlign === 'center' ? -w / 2 : st.textAlign === 'right' || st.textAlign === 'end' ? -w : 0;
        const dy = { top: 0.78, middle: 0.35, bottom: -0.21, alphabetic: 0 }[st.textBaseline] * size;
        out.push(`gsave ${psColor(st.fillStyle)} ${f(x + dx)} ${f(y + dy)} translate 1 -1 scale 0 0 moveto`);
        for (const r of runs) out.push(`/HelvL ${f(r.size)} selectfont 0 ${f(r.rise)} rmoveto ${psStr(r.s)} show 0 ${f(-r.rise)} rmoveto`);
        out.push('grestore');
      },
      document(title) {
        return ['%!PS-Adobe-3.0 EPSF-3.0', `%%BoundingBox: 0 0 ${W} ${H}`, `%%Title: ${title}`,
          '%%Creator: H3+ Spectrum Generator (odonoghuespace.github.io/h3p-spectrum-generator)', '%%LanguageLevel: 2',
          '%%Pages: 1', '%%EndComments', '%%BeginProlog',
          '/Helvetica findfont dup length dict begin { 1 index /FID ne { def } { pop pop } ifelse } forall',
          '/Encoding ISOLatin1Encoding def currentdict end /HelvL exch definefont pop',
          '/m { moveto } bind def /l { lineto } bind def',
          '/re { 4 2 roll moveto 1 index 0 rlineto 0 exch rlineto neg 0 rlineto closepath } bind def',
          '%%EndProlog', '%%Page: 1 1', 'gsave', `0 ${H} translate 1 -1 scale`, ...out, 'grestore', 'showpage', '%%EOF', ''].join('\n');
      },
    };
    for (const k of ['fillStyle', 'strokeStyle', 'lineWidth', 'font', 'textAlign', 'textBaseline', 'lineJoin']) {
      Object.defineProperty(ctx, k, { get: () => st[k], set: v => { st[k] = v; } });
    }
    return ctx;
  }
  $('eps').addEventListener('click', () => {
    const W = 960, H = 540, ctx = epsContext(W, H);
    render(ctx, W, H, { credit: true });
    const url = URL.createObjectURL(new Blob([ctx.document(stem())], { type: 'application/postscript' }));
    save(stem() + '.eps', url);
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  });

  update(true);
})();
