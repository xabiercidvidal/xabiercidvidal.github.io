/* Shared engine for the applets: page, controls, plots, scenes, random numbers and kinematics.
   Each applet lives in its own file and calls Applets.register({...}). See README.md. */
(function () {
  'use strict';
  const A = window.Applets = { list: [], lang: 'en' };
  const C = A.C = { ink: '#22303a', muted: '#5a6872', rule: '#d5dbdf', grid: '#e6eaec', paper: '#ffffff', dark: '#16324a',
    stone: '#edf0f1', sand: '#efe5d1', signal: '#b23c17', bkg: '#2a93c4', photon: '#d69a1c', sector: '#5f3a98', excl: '#dfd3bb', muon: '#2a93c4',
    sectorNavy: '#a98be0', signalNavy: '#ec7248' /* lighter tints for drawings on navy */ };
  const NS = 'http://www.w3.org/2000/svg';

  /* ---------- text ---------- */
  A.t = o => o == null ? '' : typeof o === 'string' ? o : (o[A.lang] ?? o.en);
  const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  /* light markup used in every label: x_{sub} and x^{sup} */
  const parts = s => String(s).split(/([_^]\{[^}]*\})/).filter(Boolean).map(p => /^[_^]\{/.test(p) ? [p[0], p.slice(2, -1)] : ['', p]);
  A.html = s => parts(A.t(s)).map(([k, v]) => k === '_' ? `<sub>${esc(v)}</sub>` : k === '^' ? `<sup>${esc(v)}</sup>` : esc(v)).join('');
  const tspans = s => { let back = 0, out = ''; for (const [k, v] of parts(A.t(s))) { const dy = k === '_' ? 4 : k === '^' ? -5 : 0; out += `<tspan dy="${dy - back}"${k ? ' font-size="0.74em"' : ''}>${esc(v)}</tspan>`; back = dy; } return out; };
  A.num = (v, d = 2) => { const s = Number(v).toLocaleString(A.lang === 'gl' ? 'es-ES' : 'en-GB', { minimumFractionDigits: 0, maximumFractionDigits: d }); return s.replace(/^-/, '−'); };
  /* 3 significant figures; powers of ten written as 1.2×10^{-7} */
  A.sig = (v, n = 2) => {
    if (!isFinite(v)) return '∞'; if (v === 0) return '0';
    const a = Math.abs(v), e = Math.floor(Math.log10(a) + 1e-9);
    if (e >= -2 && e < 5) return A.num(+v.toPrecision(Math.max(n, e >= 3 ? 2 : n)), Math.max(0, n - 1 - e));
    const m = v / 10 ** e; return `${A.num(+m.toPrecision(n), n - 1)}×10^{${String(e).replace('-', '−')}}`;
  };
  /* value with a readable unit: A.si(seconds,'s') -> '3.2 ps' */
  A.si = (v, u, n = 2) => { if (!isFinite(v)) return '∞'; if (v === 0) return '0 ' + u; const P = ['f', 'p', 'n', 'µ', 'm', '', 'k', 'M']; let k = Math.floor(Math.log10(Math.abs(v)) / 3) + 5; if (k < 0 || k > 7) return A.sig(v, n) + ' ' + u; let m = +(v / 10 ** ((k - 5) * 3)).toPrecision(n); if (Math.abs(m) >= 1000 && k < 7) { m /= 1000; k++; } return A.num(m, 2) + ' ' + P[k] + u; };

  /* ---------- numbers ---------- */
  A.rng = seed => { let a = (seed * 2654435761) >>> 0; return () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; };
  A.gauss = r => { let u; do u = r(); while (u === 0); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * r()); };
  A.expo = r => -Math.log(1 - r());
  A.poisson = (mu, r) => { if (mu <= 0) return 0; if (mu > 50) return Math.max(0, Math.round(mu + Math.sqrt(mu) * A.gauss(r))); const L = Math.exp(-mu); let k = 0, p = 1; do { k++; p *= r(); } while (p > L); return k - 1; };
  A.normPdf = (x, m, s) => Math.exp(-0.5 * ((x - m) / s) ** 2) / (s * Math.sqrt(2 * Math.PI));
  A.erf = x => { const t = 1 / (1 + 0.3275911 * Math.abs(x)); const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x); return x < 0 ? -y : y; };
  A.clamp = (x, a, b) => Math.min(b, Math.max(a, x));
  A.lin = (a, b, n) => Array.from({ length: n + 1 }, (_, i) => a + (b - a) * i / n);
  A.geo = (a, b, n) => A.lin(Math.log(a), Math.log(b), n).map(Math.exp);
  /* interpolate a table [[x,y],...]; opt {logx,logy}; flat outside */
  A.interp = (tab, x, { logx = false, logy = false } = {}) => { const X = v => logx ? Math.log(v) : v, Y = v => logy ? Math.log(v) : v; if (x <= tab[0][0]) return tab[0][1]; const n = tab.length; if (x >= tab[n - 1][0]) return tab[n - 1][1]; let i = 1; while (tab[i][0] < x) i++; const f = (X(x) - X(tab[i - 1][0])) / (X(tab[i][0]) - X(tab[i - 1][0])); const y = Y(tab[i - 1][1]) * (1 - f) + Y(tab[i][1]) * f; return logy ? Math.exp(y) : y; };
  /* four-vectors are [E,px,py,pz], in GeV */
  A.v4 = {
    add: (...v) => v.reduce((s, a) => s.map((x, i) => x + a[i]), [0, 0, 0, 0]),
    mass: a => Math.sqrt(Math.max(0, a[0] ** 2 - a[1] ** 2 - a[2] ** 2 - a[3] ** 2)),
    p: a => Math.hypot(a[1], a[2], a[3]), pt: a => Math.hypot(a[1], a[2]),
    eta: a => Math.asinh(a[3] / Math.max(1e-12, Math.hypot(a[1], a[2]))), phi: a => Math.atan2(a[2], a[1]),
    boost: (a, P) => { const M = A.v4.mass(P); if (!(M > 0)) return a.slice(); const g = P[0] / M, b = [P[1] / M, P[2] / M, P[3] / M]; const bp = b[0] * a[1] + b[1] * a[2] + b[2] * a[3]; const k = bp / (g + 1) + a[0]; return [g * a[0] + bp, a[1] + b[0] * k, a[2] + b[1] * k, a[3] + b[2] * k]; },
    /* isotropic decay of P into masses m1,m2 (lab frame out) */
    decay: (P, m1, m2, r) => { const M = A.v4.mass(P); const q = Math.sqrt(Math.max(0, (M * M - (m1 + m2) ** 2) * (M * M - (m1 - m2) ** 2))) / (2 * M || 1); const c = 2 * r() - 1, s = Math.sqrt(1 - c * c), f = 2 * Math.PI * r(); const u = [q * s * Math.cos(f), q * s * Math.sin(f), q * c]; return [A.v4.boost([Math.hypot(q, m1), ...u], P), A.v4.boost([Math.hypot(q, m2), ...u.map(x => -x)], P)]; }
  };

  /* ---------- drawing ---------- */
  const el = (tag, at = {}, inner) => { const e = document.createElementNS(NS, tag); for (const k in at) if (at[k] != null) e.setAttribute(k, at[k]); if (inner != null) e.innerHTML = inner; return e; };
  const logTicks = (a, b) => { const lo = Math.ceil(Math.log10(a) - 1e-9), hi = Math.floor(Math.log10(b) + 1e-9), n = hi - lo + 1, st = Math.max(1, Math.ceil(n / 7)); const out = []; for (let e = lo; e <= hi; e += st) out.push(10 ** e); if (out.length < 3) { for (let e = lo - 1; e <= hi; e++) for (const k of [2, 5]) { const v = k * 10 ** e; if (v >= a && v <= b) out.push(v); } } return out.sort((x, y) => x - y); };
  const linTicks = (a, b, n) => { const s = (b - a) / n, p = 10 ** Math.floor(Math.log10(s)), k = [1, 2, 2.5, 5, 10].find(k => k * p >= s) * p; const out = []; for (let v = Math.ceil(a / k - 1e-9) * k; v <= b + 1e-9 * k; v += k) out.push(Math.abs(v) < k * 1e-9 ? 0 : v); return out; };
  const tickText = (v, log) => { if (v === 0) return '0'; const e = Math.log10(Math.abs(v)); if (log && Math.abs(e - Math.round(e)) < 1e-6 && (e > 3.5 || e < -2.5)) return `10^{${String(Math.round(e)).replace('-', '−')}}`; if (Math.abs(v) >= 1e5 || Math.abs(v) < 1e-3) return A.sig(v, 2); return A.num(v, 4); };

  /* A.plot(host, {x:{min,max,log,label,ticks},y:{...},height,pad}) -> plotting surface in data units */
  A.plot = (host, o) => {
    const W = Math.max(280, Math.round(host.clientWidth || 600)), H = o.height || (W < 480 ? 280 : 340);
    const pad = Object.assign({ l: 62, r: 14, t: 12, b: 50 }, o.pad);
    const svg = el('svg', { viewBox: `0 0 ${W} ${H}`, height: H, role: 'img', 'aria-label': (A.t(o.label) || '').replace(/[_^{}]/g, '') });
    host.replaceChildren(svg);
    const S = (ax, a, b) => { const f = ax.log ? Math.log10 : v => v, lo = f(ax.min), hi = f(ax.max); const g = v => a + (f(ax.log ? Math.max(v, 1e-300) : v) - lo) / (hi - lo) * (b - a); g.inv = p => { const q = lo + (p - a) / (b - a) * (hi - lo); return ax.log ? 10 ** q : q; }; return g; };
    const x = S(o.x, pad.l, W - pad.r), y = S(o.y, H - pad.b, pad.t);
    const id = 'c' + Math.random().toString(36).slice(2, 9);
    svg.append(el('defs', {}, `<clipPath id="${id}"><rect x="${pad.l}" y="${pad.t}" width="${W - pad.l - pad.r}" height="${H - pad.t - pad.b}"/></clipPath>`));
    const grid = el('g'), body = el('g', { 'clip-path': `url(#${id})` }), top = el('g'); svg.append(grid, body, top);
    const xt = o.x.ticks || (o.x.log ? logTicks(o.x.min, o.x.max) : linTicks(o.x.min, o.x.max, W < 480 ? 4 : 6)), yt = o.y.ticks || (o.y.log ? logTicks(o.y.min, o.y.max) : linTicks(o.y.min, o.y.max, 5));
    for (const v of yt) { grid.append(el('line', { x1: pad.l, x2: W - pad.r, y1: y(v), y2: y(v), stroke: C.grid })); if (o.y.labels !== false) grid.append(el('text', { x: pad.l - 8, y: y(v) + 4.5, 'text-anchor': 'end' }, tspans(tickText(v, o.y.log)))); }
    for (const v of xt) { grid.append(el('line', { x1: x(v), x2: x(v), y1: H - pad.b, y2: H - pad.b + 5, stroke: '#9aa5ad' })); grid.append(el('text', { x: x(v), y: H - pad.b + 20, 'text-anchor': 'middle' }, tspans(tickText(v, o.x.log)))); }
    grid.append(el('line', { x1: pad.l, x2: W - pad.r, y1: H - pad.b, y2: H - pad.b, stroke: '#9aa5ad' }));
    if (o.x.label) grid.append(el('text', { x: W - pad.r, y: H - 8, 'text-anchor': 'end', class: 'axis-title' }, tspans(o.x.label)));
    if (o.y.label) grid.append(el('text', { transform: `translate(15 ${pad.t}) rotate(-90)`, 'text-anchor': 'end', class: 'axis-title' }, tspans(o.y.label)));
    const cy = v => A.clamp(y(v), -9999, 9999), ln = pts => pts.filter(p => isFinite(p[1]) && !(o.y.log && p[1] <= 0) && !(o.x.log && p[0] <= 0)).map((p, i) => (i ? 'L' : 'M') + x(p[0]).toFixed(1) + ' ' + cy(p[1]).toFixed(1)).join('');
    const floor = o.y.log ? o.y.min : Math.max(0, o.y.min);
    const P = {
      svg, x, y, W, H, pad, body, top,
      /* line through [[x,y],...] */
      line: (pts, color = C.ink, { width = 2, dash, opacity } = {}) => { body.append(el('path', { d: ln(pts), fill: 'none', stroke: color, 'stroke-width': width, 'stroke-dasharray': dash, opacity, 'stroke-linejoin': 'round' })); return P; },
      /* filled area between pts and a base value (default: axis floor) or a second curve */
      area: (pts, color, { opacity = 1, base = floor } = {}) => { const lo = Array.isArray(base) ? base.slice() : [[pts[pts.length - 1][0], base], [pts[0][0], base]]; if (Array.isArray(base)) lo.reverse(); body.append(el('path', { d: ln(pts) + ln(lo).replace(/^M/, 'L') + 'Z', fill: color, opacity })); return P; },
      /* closed region from [[x,y],...] */
      region: (pts, color, { opacity = 1, stroke } = {}) => { body.append(el('path', { d: ln(pts) + 'Z', fill: color, opacity, stroke })); return P; },
      /* histogram: edges (n+1), counts (n); optional stacked base counts */
      hist: (edges, counts, color, { opacity = 1, base } = {}) => { let d = ''; counts.forEach((c, i) => { const b = base ? base[i] : 0; const y0 = y(Math.max(floor, b)), y1 = y(Math.max(floor, b + c)); if (y0 - y1 > 0.05) d += `M${x(edges[i]).toFixed(1)} ${y0.toFixed(1)}V${y1.toFixed(1)}H${x(edges[i + 1]).toFixed(1)}V${y0.toFixed(1)}Z`; }); body.append(el('path', { d, fill: color, opacity, 'shape-rendering': 'crispEdges' })); return P; },
      /* data points with Poisson errors */
      points: (pts, { color = C.ink, r = 2.6, errors = true } = {}) => { let d = ''; const g = el('g', { fill: color, stroke: color }); for (const [px, n] of pts) { if (o.y.log && n <= 0) continue; const e = Math.sqrt(Math.max(n, 0)); if (errors) d += `M${x(px).toFixed(1)} ${cy(n + (n > 0 ? e : 0)).toFixed(1)}V${cy(o.y.log ? Math.max(n - e, floor) : n - e).toFixed(1)}`; g.append(el('circle', { cx: x(px), cy: cy(n), r, stroke: 'none' })); } g.prepend(el('path', { d, 'stroke-width': 1.2, fill: 'none' })); body.append(g); return P; },
      vline: (v, { color = C.muted, dash = '4 4', width = 1.5, text, side = 'right', dy = 0 } = {}) => { body.append(el('line', { x1: x(v), x2: x(v), y1: pad.t, y2: H - pad.b, stroke: color, 'stroke-width': width, 'stroke-dasharray': dash })); if (text) P.text(v, null, text, { anchor: side === 'right' ? 'start' : 'end', dx: side === 'right' ? 6 : -6, py: pad.t + 14 + dy }); return P; },
      hline: (v, { color = C.muted, dash = '4 4', width = 1.5, text } = {}) => { body.append(el('line', { x1: pad.l, x2: W - pad.r, y1: y(v), y2: y(v), stroke: color, 'stroke-width': width, 'stroke-dasharray': dash })); if (text) P.text(o.x.max, v, text, { anchor: 'end', dx: -4, dy: -6 }); return P; },
      vband: (a, b, color = C.stone, { opacity = 1, text } = {}) => { const xa = A.clamp(x(a), pad.l, W - pad.r), xb = A.clamp(x(b), pad.l, W - pad.r); body.append(el('rect', { x: xa, y: pad.t, width: Math.max(0, xb - xa), height: H - pad.t - pad.b, fill: color, opacity })); if (text) P.text((o.x.log ? Math.sqrt(a * b) : (a + b) / 2), null, text, { anchor: 'middle', py: pad.t + 14 }); return P; },
      /* text at data coordinates; labels get a white halo so lines never cross them */
      text: (vx, vy, s, { anchor = 'start', dx = 0, dy = 0, py, color = C.ink, size, weight } = {}) => { top.append(el('text', { x: x(vx) + dx, y: py ?? (y(vy) + dy), 'text-anchor': anchor, class: 'note', style: `fill:${color};paint-order:stroke;stroke:#fff;stroke-width:4px;stroke-linejoin:round;${size ? `font-size:${size}px;` : ''}${weight ? `font-weight:${weight}` : ''}` }, tspans(s))); return P; },
      /* the "you are here" marker */
      marker: (vx, vy, { color = C.signal, r = 7 } = {}) => { const g = el('g', {}); g.append(el('circle', { cx: x(vx), cy: y(vy), r: r + 2, fill: '#fff' }), el('circle', { cx: x(vx), cy: y(vy), r, fill: color })); top.append(g); return P; },
      stamp: s => { top.append(el('text', { x: W - pad.r - 4, y: pad.t + 14, 'text-anchor': 'end', class: 'stamp', style: 'paint-order:stroke;stroke:#fff;stroke-width:4px' }, tspans(s))); return P; },
      /* click or drag on the plot: fn(xValue, yValue) */
      onPick: fn => { host.classList.add('pick'); let on = false; const go = e => { const b = svg.getBoundingClientRect(), k = W / b.width; const px = (e.clientX - b.left) * k, py = (e.clientY - b.top) * k; if (!on && (px < pad.l || px > W - pad.r || py < pad.t || py > H - pad.b)) return false; fn(x.inv(A.clamp(px, pad.l, W - pad.r)), y.inv(A.clamp(py, pad.t, H - pad.b))); return true; }; svg.addEventListener('pointerdown', e => { if (go(e)) { on = true; e.preventDefault(); const mv = ev => go(ev), up = () => { on = false; removeEventListener('pointermove', mv); removeEventListener('pointerup', up); }; addEventListener('pointermove', mv); addEventListener('pointerup', up); } }); return P; },
      /* hover readout: fn(xValue, yValue) -> array of text lines (or null) */
      hover: fn => { const tip = document.createElement('div'); tip.className = 'tip'; tip.hidden = true; host.append(tip); const cur = el('line', { y1: pad.t, y2: H - pad.b, stroke: C.muted, 'stroke-width': 1, opacity: 0 }); top.prepend(cur); svg.addEventListener('pointermove', e => { const b = svg.getBoundingClientRect(), k = W / b.width, px = (e.clientX - b.left) * k, py = (e.clientY - b.top) * k; const ok = px >= pad.l && px <= W - pad.r && py >= pad.t && py <= H - pad.b; const L = ok ? fn(x.inv(px), y.inv(py)) : null; tip.hidden = !L; cur.setAttribute('opacity', L ? 0.6 : 0); if (L) { cur.setAttribute('x1', px); cur.setAttribute('x2', px); tip.innerHTML = L.map(A.html).join('<br>'); const w = tip.offsetWidth / 2 + 4; tip.style.left = A.clamp(px / k, w, b.width - w) + 'px'; tip.style.top = Math.max(tip.offsetHeight, py / k - 14) + 'px'; } }); svg.addEventListener('pointerleave', () => { tip.hidden = true; cur.setAttribute('opacity', 0); }); return P; }
    };
    return P;
  };

  /* A.scene(host,{w,h}) -> free drawing surface (event displays) in its own units, scaled to the column */
  A.scene = (host, { w = 900, h = 340, label, bg = C.dark } = {}) => {
    const svg = el('svg', { viewBox: `0 0 ${w} ${h}`, role: 'img', 'aria-label': (A.t(label) || '').replace(/[_^{}]/g, '') });
    host.replaceChildren(svg); if (bg) svg.append(el('rect', { width: w, height: h, fill: bg }));
    const k = w / Math.max(280, host.clientWidth || w); /* keeps text and strokes legible when the scene shrinks */
    const S = { svg, w, h, k,
      add: (tag, at, inner) => { const e = el(tag, at, inner); svg.append(e); return S; },
      line: (x1, y1, x2, y2, color, { width = 2, dash, opacity } = {}) => S.add('line', { x1, y1, x2, y2, stroke: color, 'stroke-width': width * k, 'stroke-dasharray': dash, opacity, 'stroke-linecap': 'round' }),
      path: (d, { fill = 'none', stroke, width = 2, dash, opacity } = {}) => S.add('path', { d, fill, stroke, 'stroke-width': width * k, 'stroke-dasharray': dash, opacity, 'stroke-linecap': 'round', 'stroke-linejoin': 'round' }),
      dot: (cx, cy, r, color, { stroke, opacity } = {}) => S.add('circle', { cx, cy, r: r * k, fill: color, stroke, 'stroke-width': stroke ? 2 * k : null, opacity }),
      rect: (x, y, width, height, color, { opacity, stroke } = {}) => S.add('rect', { x, y, width, height, fill: color, opacity, stroke }),
      text: (x, y, s, { color = '#dbe5ec', anchor = 'start', size = 14, weight } = {}) => S.add('text', { x, y, 'text-anchor': anchor, style: `fill:${color};font-size:${size * k}px;${weight ? 'font-weight:' + weight : ''}` }, tspans(s)) };
    return S;
  };

  /* ---------- interactive event display ---------- */
  /* colours for drawings on navy; same meaning as in the plots */
  A.NAVY = { signal: '#ec7248', sector: '#a98be0', photon: '#e3ab35', muon: '#6cc3ea', hadron: '#9fb4c3', track: '#4f8fb5', hit: '#ffffff', flash: '#ffd23f', det: '#7f9bb0', calo: '#a08a5c', soft: '#c3d0da' };
  A.LIGHT = 29.9792458; /* cm/ns */
  const T2 = (en, gl) => A.t({ en, gl });
  /* A.view3d(host, {key, Z, R, center, focus, zoom, zoomMax, tMax, dur, yaw, pitch, label, draw(g,t), onTime})
     An animated 3D picture: play, scrub, rotate (drag or arrow keys), zoom towards `focus`, preset views. Lengths in cm, time in ns, beam along z.
     Z and R are the half length and half height that fill the picture at zoom 1. A new `key` restarts the animation. */
  A.view3d = (host, o) => {
    let v = host._view;
    if (!v) {
      v = host._view = { key: null, t: 0, playing: false, raf: 0, zoom: 1 };
      host.innerHTML = `<canvas role="img" tabindex="0"></canvas><div class="v3bar"><button type="button" class="btn" data-b="play"></button><input type="range" min="0" max="1000" step="1" value="0"><output></output></div><div class="v3bar v3views"><span class="seg"><button type="button" data-v="3d"></button><button type="button" data-v="side"></button><button type="button" data-v="beam"></button></span><span class="seg v3zoom"><button type="button" data-z="-1">−</button><output></output><button type="button" data-z="1">+</button></span></div>`;
      host.classList.add('v3'); v.cv = host.querySelector('canvas'); v.play = host.querySelector('[data-b=play]'); v.time = host.querySelector('input'); [v.out, v.zout] = host.querySelectorAll('output'); v.views = host.querySelectorAll('[data-v]'); v.zb = host.querySelectorAll('[data-z]');
      v.play.onclick = () => { if (!v.playing && v.t >= v.o.tMax) v.t = 0; v.playing = !v.playing; v.frame(); if (v.playing) v.run(); };
      v.time.oninput = e => { v.playing = false; v.t = e.target.value / 1000 * v.o.tMax; v.frame(); };
      v.views.forEach(b => b.onclick = () => { [v.yaw, v.pitch] = b.dataset.v === '3d' ? [v.o.yaw ?? -.5, v.o.pitch ?? .28] : b.dataset.v === 'side' ? [0, 0] : [Math.PI / 2, 0]; v.frame(); });
      v.zb.forEach(b => b.onclick = () => { v.zoom = A.clamp(v.zoom * (b.dataset.z > 0 ? 2 : .5), 1, v.o.zoomMax || 8); v.frame(); });
      v.cv.onpointerdown = e => { v.cv.setPointerCapture(e.pointerId); let x = e.clientX, y = e.clientY; v.cv.style.cursor = 'grabbing'; v.cv.onpointermove = f => { v.yaw += (f.clientX - x) * .006; v.pitch = A.clamp(v.pitch + (f.clientY - y) * .006, -1.5, 1.5); x = f.clientX; y = f.clientY; v.frame(); }; v.cv.onpointerup = v.cv.onpointercancel = () => { v.cv.onpointermove = null; v.cv.style.cursor = ''; }; };
      v.cv.onkeydown = e => { const d = { ArrowLeft: [-.1, 0], ArrowRight: [.1, 0], ArrowUp: [0, -.1], ArrowDown: [0, .1] }[e.key]; if (d) { v.yaw += d[0]; v.pitch = A.clamp(v.pitch + d[1], -1.5, 1.5); } else if (e.key === '+' || e.key === '-') v.zoom = A.clamp(v.zoom * (e.key === '+' ? 2 : .5), 1, v.o.zoomMax || 8); else return; e.preventDefault(); v.frame(); };
      v.run = () => { cancelAnimationFrame(v.raf); v.last = performance.now(); v.raf = requestAnimationFrame(v.tick); };
      v.tick = now => { if (!v.playing || !v.cv.isConnected) return; const p = v.o.pace ? v.o.pace(v.t) : 1; v.t += Math.min(now - v.last, 100) / 1000 / (v.o.dur || 6) * v.o.tMax * p; v.last = now; if (v.t >= v.o.tMax) { v.t = v.o.tMax; v.playing = false; } v.frame(); if (v.playing) v.raf = requestAnimationFrame(v.tick); };
      v.frame = () => {
        const o = v.o, cv = v.cv; if (!cv.clientWidth) return; const dpr = Math.min(devicePixelRatio || 1, 2), W = cv.width = Math.round(cv.clientWidth * dpr), H = cv.height = Math.round(cv.clientHeight * dpr), c = cv.getContext('2d'), u = Math.max(W / 900, .8 * dpr);
        const s = Math.min(W / (2.1 * o.Z), H / (2.2 * o.R)) * v.zoom, cy = Math.cos(v.yaw), sy = Math.sin(v.yaw), cp = Math.cos(v.pitch), sp = Math.sin(v.pitch), c0 = o.center || [0, 0, 0], f0 = o.focus || c0, w = 1 - 1 / v.zoom, m = [0, 1, 2].map(i => c0[i] + (f0[i] - c0[i]) * w);
        const P = p => { const x = p[0] - m[0], y = p[1] - m[1], z = p[2] - m[2], a = z * cy + x * sy, d = x * cy - z * sy, k = 1 + A.clamp((d * cp - y * sp) * v.zoom / (9 * o.Z), -.35, .5); return [W / 2 + s * a * k, H / 2 - s * (y * cp + d * sp) * k]; };
        const g = { W, H, dpr, ctx: c, zoom: v.zoom, small: W / dpr < 560, project: P, N: A.NAVY,
          line: (pts, color, { width = 1.6, alpha = 1, dash } = {}) => { if (pts.length < 2) return g; c.beginPath(); pts.forEach((p, i) => { const q = P(p); i ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1]); }); c.strokeStyle = color; c.lineWidth = width * u; c.globalAlpha = alpha; c.setLineDash(dash ? dash.map(x => x * u) : []); c.stroke(); c.setLineDash([]); return g; },
          dot: (p, r, color, alpha = 1) => { const q = P(p); c.beginPath(); c.arc(q[0], q[1], r * u, 0, 7); c.fillStyle = color; c.globalAlpha = alpha; c.fill(); return g; },
          poly: (pts, color, alpha = .2) => { c.beginPath(); pts.forEach((p, i) => { const q = P(p); i ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1]); }); c.closePath(); c.fillStyle = color; c.globalAlpha = alpha; c.fill(); return g; },
          ring: (r, z, color, o2 = {}) => g.line(Array.from({ length: 49 }, (_, i) => [r * Math.cos(i * .1309), r * Math.sin(i * .1309), z]), color, { width: 1, alpha: .5, ...o2 }),
          tube: (r, z0, z1, color, o2 = {}) => { g.ring(r, z0, color, o2); g.ring(r, z1, color, o2); for (const a of [0, 1.571, 3.142, 4.712]) g.line([[r * Math.cos(a), r * Math.sin(a), z0], [r * Math.cos(a), r * Math.sin(a), z1]], color, { width: 1, alpha: (o2.alpha || .5) * .7 }); return g; },
          /* rectangle across the beam at z, half sizes hx, hy */
          rect: (z, hx, hy, color, { alpha = .5, fill = 0 } = {}) => { const q = [[-hx, -hy, z], [hx, -hy, z], [hx, hy, z], [-hx, hy, z]]; if (fill) g.poly(q, color, fill); return g.line([...q, q[0]], color, { width: 1, alpha }); },
          /* the part of a path already travelled at time t by something that starts at t0 with speed v (cm/ns); returns {done, at} */
          track: (pts, t, color, { t0 = 0, v: vel = A.LIGHT, ...o2 } = {}) => { let left = (t - t0) * vel; if (left <= 0) return { done: false, at: pts[0], started: false }; const seen = [pts[0]]; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], L = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]); if (left >= L) { seen.push(b); left -= L; } else { const k = left / L; seen.push([0, 1, 2].map(j => a[j] + k * (b[j] - a[j]))); g.line(seen, color, o2); return { done: false, at: seen[seen.length - 1], started: true }; } } g.line(seen, color, o2); return { done: true, at: pts[pts.length - 1], started: true }; },
          /* text that stays inside the picture */
          label: (p, txt, { dy = -8, dx = 0, color = A.NAVY.soft, size = 13.5, align = 'center', weight = 400 } = {}) => { const q = P(p); if (q[0] < -40 * dpr || q[0] > W + 40 * dpr || q[1] < -30 * dpr || q[1] > H + 30 * dpr) return g; const str = A.t(txt); c.font = `${weight} ${size * dpr}px Jost, "Segoe UI", Arial, sans-serif`; const tw = c.measureText(str).width, x = A.clamp(q[0] + dx * dpr - (align === 'center' ? tw / 2 : align === 'right' ? tw : 0), 6 * dpr, W - tw - 6 * dpr), y = A.clamp(q[1] + dy * dpr, 16 * dpr, H - 8 * dpr); c.globalAlpha = .85; c.strokeStyle = C.dark; c.lineWidth = 4 * dpr; c.lineJoin = 'round'; c.strokeText(str, x, y); c.globalAlpha = 1; c.fillStyle = color; c.fillText(str, x, y); return g; } };
        c.lineJoin = c.lineCap = 'round'; o.draw(g, v.t); c.globalAlpha = 1;
        /* length bar */
        const px = 90 * dpr / s, e = 10 ** Math.floor(Math.log10(px)), L = [5, 2, 1].find(k => k * e <= px) * e, bw = L * s, name = L >= 100 ? A.num(L / 100) + ' m' : L >= 1 ? A.num(L) + ' cm' : L >= .1 ? A.num(L * 10) + ' mm' : A.num(L * 1e4) + ' µm'; c.strokeStyle = c.fillStyle = A.NAVY.soft; c.lineWidth = 1.5 * dpr; c.beginPath(); c.moveTo(14 * dpr, H - 14 * dpr); c.lineTo(14 * dpr + bw, H - 14 * dpr); c.stroke(); c.font = `${12.5 * dpr}px Jost, "Segoe UI", Arial, sans-serif`; c.fillText(name, 14 * dpr, H - 20 * dpr);
        v.out.textContent = A.num(v.t, o.tMax < 5 ? 2 : 1) + ' ns'; v.time.value = v.t / o.tMax * 1000; v.time.style.setProperty('--fill', v.t / o.tMax * 100 + '%'); v.play.textContent = v.playing ? T2('Pause', 'Pausa') : T2('Play', 'Reproducir'); v.zout.textContent = '×' + A.num(v.zoom); v.zb[0].disabled = v.zoom <= 1; v.zb[1].disabled = v.zoom >= (o.zoomMax || 8);
        if (o.onTime) o.onTime(v.t);
      };
    }
    v.o = o; if (v.yaw == null) { v.yaw = o.yaw ?? -.5; v.pitch = o.pitch ?? .28; }
    if (o.zoom && v.zset !== o.zoom) { v.zset = o.zoom; v.zoom = A.clamp(o.zoom, 1, o.zoomMax || 8); }
    if (v.key !== o.key) { v.key = o.key; const calm = matchMedia('(prefers-reduced-motion: reduce)').matches; v.playing = !calm; v.t = calm ? o.tMax : 0; }
    v.t = Math.min(v.t, o.tMax); v.zoom = Math.min(v.zoom, o.zoomMax || 8);
    v.cv.setAttribute('aria-label', (A.t(o.label) || '').replace(/[_^{}]/g, '') + '. ' + T2('Drag or use the arrow keys to rotate, + and − to zoom.', 'Arrastra ou usa as frechas para xirar, + e − para o zoom.')); v.time.setAttribute('aria-label', T2('Time', 'Tempo'));
    v.views[0].textContent = '3D'; v.views[1].textContent = T2('From the side', 'De lado'); v.views[2].textContent = T2('Along the beam', 'Ao longo do feixe'); v.zb[0].setAttribute('aria-label', T2('Zoom out', 'Afastar')); v.zb[1].setAttribute('aria-label', T2('Zoom in', 'Achegar'));
    v.frame(); if (v.playing) v.run(); return v;
  };

  /* schematic detectors, in cm, rounded public dimensions. LHCb: collision at z = 0, detector towards +z */
  A.detector = {
    lhcbZ: { velo: [-30, 75], ut: 245, magnet: [300, 780], bend: 530, tracker: [790, 860, 930], ecal: 1250, hcal: 1340, muon: [1530, 1650, 1770, 1890] },
    lhcb(g, { labels = true, muon = true } = {}) {
      const D = A.detector.lhcbZ, n = A.NAVY, zEnd = muon ? 1950 : 1420;
      g.line([[0, 0, -60], [0, 0, zEnd]], n.det, { width: 1, alpha: .8 });
      for (let i = 0; i < 26; i++) { const z = -30 + 4.2 * i; if (g.zoom >= 4 || i % 5 === 0) for (const sx of [1, -1]) g.line([[sx * .5, 4, z], [sx * 4, 4, z], [sx * 4, -4, z], [sx * .5, -4, z]], n.det, { width: 1, alpha: .45 }); }
      g.rect(D.ut, 70, 60, n.det);
      const a = [[-130, 90], [130, 90], [130, -90], [-130, -90]], b = [[-240, 170], [240, 170], [240, -170], [-240, -170]];
      g.rect(D.magnet[0], 130, 90, n.det, { alpha: .35 }); g.rect(D.magnet[1], 240, 170, n.det, { alpha: .35 }); a.forEach((p, i) => g.line([[p[0], p[1], D.magnet[0]], [b[i][0], b[i][1], D.magnet[1]]], n.det, { width: 1, alpha: .35 }));
      for (const z of D.tracker) g.rect(z, 300, 240, n.det, { alpha: .45 });
      g.rect(D.ecal, 390, 315, n.calo, { alpha: .8, fill: .1 }); g.rect(D.hcal, 420, 340, n.calo, { alpha: .5, fill: .05 });
      if (muon) for (const z of D.muon) g.rect(z, 480 + (z - 1530) * .3, 400 + (z - 1530) * .25, n.det, { alpha: .4 });
      if (labels && g.zoom < 3) { g.label([0, 170, 540], { en: 'magnet', gl: 'imán' }); if (!g.small) { g.label([0, 240, 860], { en: 'trackers', gl: 'trazas' }); g.label([0, 60, 200], { en: 'VELO', gl: 'VELO' }); } g.label([0, 315, D.ecal], { en: 'calorimeters', gl: 'calorímetros' }); if (muon) g.label([0, 440, 1720], { en: 'muon stations', gl: 'estacións de muóns' }); }
    },
    /* path of a charged particle in LHCb: straight, one sideways kick of 1.2 GeV in the magnet, straight again. p = [px,py,pz] GeV, from = [x,y,z] cm */
    lhcbPath(p, q, from = [0, 0, 0], zEnd = 1890) {
      const zb = A.detector.lhcbZ.bend, go = (a, d, z) => [a[0] + d[0] * (z - a[2]), a[1] + d[1] * (z - a[2]), z], d1 = [p[0] / p[2], p[1] / p[2]];
      if (!(p[2] > 0)) return [from, [from[0] + p[0], from[1] + p[1], from[2] + p[2]].map((v, i) => from[i] + (v - from[i]) * 60 / Math.hypot(...p))];
      if (!q || from[2] >= zb) return [from, go(from, d1, zEnd)]; const m = go(from, d1, zb), d2 = [(p[0] + 1.2 * q) / p[2], d1[1]]; return [from, m, go(m, d2, zEnd)];
    },
    /* a generic cylindrical detector around the beam */
    barrel(g, { labels = true } = {}) {
      const n = A.NAVY; g.line([[0, 0, -420], [0, 0, 420]], n.det, { width: 1, alpha: .8 });
      for (const r of [30, 70, 110]) g.tube(r, -r * 2.2, r * 2.2, n.det, { alpha: .38 }); g.tube(140, -290, 290, n.calo, { alpha: .6 }); g.tube(190, -300, 300, n.calo, { alpha: .45 }); g.tube(290, -300, 300, n.calo, { alpha: .45 });
      if (labels && !g.small) { g.label([0, 110, 0], { en: 'tracker', gl: 'detector de trazas' }); g.label([0, 165, 0], 'ECAL', { dy: 4 }); g.label([0, 240, 0], 'HCAL', { dy: 4 }); }
    }
  };

  /* ---------- page ---------- */
  const $ = (h) => { const t = document.createElement('template'); t.innerHTML = h.trim(); return t.content.firstChild; };
  let cur = null, state = {}, seed = 1, raf = 0;
  A.register = d => { A.list.push(d); };
  const both = o => typeof o === 'string' ? A.html(o) : ['en', 'gl'].map(l => { const k = A.lang; A.lang = l; const s = A.html(o); A.lang = k; return `<span class="${l}">${s}</span>`; }).join('');
  const defaults = d => Object.fromEntries((d.params || []).map(p => [p.id, p.value]));
  const toPos = (p, v) => p.log ? Math.log(v / p.min) / Math.log(p.max / p.min) * 1000 : (v - p.min) / (p.max - p.min) * 1000;
  const toVal = (p, s) => { let v = p.log ? p.min * (p.max / p.min) ** (s / 1000) : p.min + (p.max - p.min) * s / 1000; if (p.step) v = Math.round(v / p.step) * p.step; else if (p.log) v = +v.toPrecision(3); return A.clamp(v, p.min, p.max); };
  const show = (p, v) => p.fmt ? p.fmt(v, state) : (A.sig(v, p.digits || 3) + (p.unit ? ' ' + p.unit : ''));
  const link = () => { const q = cur.params.filter(p => state[p.id] !== p.value).map(p => p.id + '=' + (typeof state[p.id] === 'number' ? +state[p.id].toPrecision(4) : state[p.id])).join('&'); try { history.replaceState(null, '', '#' + cur.id + (q ? '?' + q : '')); } catch (e) { /* embedded preview */ } };
  A.set = (o) => { for (const k in o) { const p = cur.params.find(p => p.id === k); if (!p) continue; state[k] = p.type ? o[k] : A.clamp(o[k], p.min, p.max); } if (cur.constrain) cur.constrain(state); draw(); };
  A.redraw = () => draw();

  function buildControls(d) {
    const box = $(`<section class="controls" aria-label="Controls"></section>`);
    if (d.presets) { const pr = $(`<div class="presets"><span class="lab">${both({ en: 'Try', gl: 'Proba' })}</span><div class="seg"></div></div>`); for (const q of d.presets) { const b = $(`<button type="button">${both(q.label)}</button>`); b.onclick = () => A.set(Object.assign(defaults(d), q.set)); pr.lastChild.append(b); } box.append(pr); }
    for (const p of d.params) {
      const fid = 'p-' + d.id + '-' + p.id, hint = p.hint ? `<p class="hint">${both(p.hint)}</p>` : ''; let c;
      if (p.type === 'choice') { c = $(`<div class="ctl" role="group" aria-label="${esc(A.t(p.label)).replace(/[_^{}]/g, '')}"><span class="lab">${both(p.label)}</span><div class="seg"></div>${hint}</div>`); for (const q of p.options) { const b = $(`<button type="button" data-v="${esc(q.value)}">${both(q.label)}</button>`); b.onclick = () => A.set({ [p.id]: q.value }); c.querySelector('.seg').append(b); } }
      else if (p.type === 'check') { c = $(`<div class="ctl"><label class="check"><input type="checkbox" id="${fid}"><span>${both(p.label)}</span></label>${hint}</div>`); c.querySelector('input').onchange = e => A.set({ [p.id]: e.target.checked }); }
      else { c = $(`<div class="ctl"><div class="row"><label for="${fid}">${both(p.label)}</label><output for="${fid}"></output></div><input type="range" id="${fid}" min="0" max="1000" step="1">${hint}</div>`); c.querySelector('input').oninput = e => A.set({ [p.id]: toVal(p, +e.target.value) }); }
      c.dataset.p = p.id; box.append(c);
    }
    const acts = $(`<div class="acts"></div>`);
    if (d.toy !== false) { const b = $(`<button type="button" class="btn">${both(d.toyLabel || { en: 'New simulated data', gl: 'Novos datos simulados' })}</button>`); b.onclick = () => { seed++; draw(); }; acts.append(b); }
    const r = $(`<button type="button" class="btn">${both({ en: 'Reset', gl: 'Reiniciar' })}</button>`); r.onclick = () => A.set(defaults(d)); acts.append(r); box.append(acts);
    return box;
  }
  function open(id) {
    const [name, q] = id.split('?'); const d = A.list.find(a => a.id === name) || A.list[0]; if (!d) return; cur = d; state = defaults(d);
    for (const [k, v] of new URLSearchParams(q || '')) { const p = d.params.find(p => p.id === k); if (!p) continue; if (p.type === 'choice') { const o = p.options.find(o => String(o.value) === v); if (o) state[k] = o.value; } else if (p.type === 'check') state[k] = v === 'true'; else if (isFinite(+v)) state[k] = A.clamp(+v, p.min, p.max); }
    if (d.constrain) d.constrain(state);
    document.querySelectorAll('#tabs a').forEach(a => a.getAttribute('href') === '#' + d.id ? a.setAttribute('aria-current', 'page') : a.removeAttribute('aria-current'));
    const app = document.getElementById('app'); app.replaceChildren();
    const sec = $(`<section class="applet"><div class="wrap"><div class="intro"><h2>${both(d.title)}</h2><p>${both(d.blurb)}</p>${d.work ? `<p class="work"><b>${both({ en: 'My work on this:', gl: 'O meu traballo nisto:' })}</b> ${both(d.work)}</p>` : ''}</div><div class="stage"><div class="lead-area"></div><div class="rest-area"></div></div></div></section>`);
    const lead = sec.querySelector('.lead-area'), rest = sec.querySelector('.rest-area'); lead.after(buildControls(d));
    d.panels.forEach((p, i) => { const f = $(`<section class="panel ${p.span === 'half' ? '' : 'full'}" data-i="${i}"><h3>${both(p.title)}</h3>${p.caption ? `<p class="cap">${both(p.caption)}</p>` : ''}<ul class="key"></ul><div class="canvas"></div></section>`); (i ? rest : lead).append(f); });
    lead.append($('<dl class="readouts" aria-live="polite"></dl>')); app.append(sec);
    const refs = (d.refs || []).map(r => `<li><a href="${esc(r.url)}">${both(r.text)}</a></li>`).join('');
    app.append($(`<section class="about"><div class="wrap cols"><div><h3>${both({ en: 'How it works', gl: 'Como funciona' })}</h3><div class="prose en">${d.physics.en}</div><div class="prose gl">${d.physics.gl}</div></div><div><h3>${both({ en: 'What is simplified', gl: 'Que está simplificado' })}</h3><p class="caveat">${both(d.caveat)}</p><h3 style="margin-top:24px">${both({ en: 'Read more', gl: 'Para saber máis' })}</h3><ul>${refs}</ul></div></div></section>`));
    draw();
  }
  function paint() {
    raf = 0; const d = cur, app = document.getElementById('app'); if (!d) return;
    for (const p of d.params) { const c = app.querySelector(`.ctl[data-p="${p.id}"]`); if (!c) continue; const off = p.when && !p.when(state); c.hidden = !!off; const v = state[p.id]; if (p.type === 'choice') c.querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.v === String(v))); else if (p.type === 'check') c.querySelector('input').checked = v; else { const i = c.querySelector('input'), pos = toPos(p, v); if (document.activeElement !== i || Math.abs(+i.value - pos) > 2) i.value = pos; i.style.setProperty('--fill', pos / 10 + '%'); c.querySelector('output').innerHTML = A.html(show(p, v)); i.setAttribute('aria-valuetext', show(p, v).replace(/[_^{}]/g, '')); } }
    const m = d.compute(state, { seed, rng: k => A.rng(seed * 1000 + (k || 0)) });
    const box = app.querySelector('.readouts'); box.innerHTML = (d.readouts(state, m) || []).map(r => `<div class="${r.hot ? 'hot' : ''}"><dt>${A.html(r.label)}</dt><dd>${A.html(r.value)}${r.note ? `<small>${A.html(r.note)}</small>` : ''}</dd></div>`).join('');
    d.panels.forEach((p, i) => { const s = app.querySelector(`.panel[data-i="${i}"]`), host = s.querySelector('.canvas'); const key = typeof p.key === 'function' ? p.key(state, m) : p.key; s.querySelector('.key').innerHTML = (key || []).map(k => `<li><i class="${k.type || ''}" style="--c:${k.color}"></i><span>${A.html(k.label)}</span></li>`).join(''); s.hidden = !!(p.when && !p.when(state, m)); if (!s.hidden) p.draw(host, state, m); });
    link();
  }
  function draw() { if (!raf) raf = requestAnimationFrame(paint); }
  function setLang(l) { A.lang = l; const h = document.documentElement; h.dataset.lang = l; h.lang = l; document.querySelectorAll('.lang button').forEach(b => b.setAttribute('aria-pressed', b.dataset.set === l)); try { localStorage.setItem('xcv-lang', l); } catch (e) { /* storage off */ } if (cur) draw(); }
  A.start = () => {
    let l = new URLSearchParams(location.search).get('lang'); // ?lang= in the address, then the saved choice, then the browser
    if (l !== 'en' && l !== 'gl') { l = null; try { l = localStorage.getItem('xcv-lang'); } catch (e) { /* storage off */ } }
    if (l !== 'en' && l !== 'gl') l = (navigator.language || '').toLowerCase().startsWith('gl') ? 'gl' : 'en';
    document.querySelectorAll('.lang button').forEach(b => b.onclick = () => setLang(b.dataset.set));
    document.getElementById('tabs').innerHTML = A.list.map(d => `<a href="#${d.id}"><b>${both(d.tab || d.title)}</b><span class="x">${both(d.tag)}</span></a>`).join('');
    setLang(l); open(decodeURIComponent(location.hash.slice(1)));
    addEventListener('hashchange', () => { open(decodeURIComponent(location.hash.slice(1))); });
    let w = innerWidth; addEventListener('resize', () => { if (innerWidth !== w) { w = innerWidth; draw(); } });
    if (document.fonts) document.fonts.ready.then(draw);
  };
})();
