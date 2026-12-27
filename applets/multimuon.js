/* B mesons to four or six muons through hidden scalars a1, a2, at LHCb.
   Limits: LHCb, arXiv:2608.17855, Table 1. Everything else is a toy simulation described in `physics`. */
(function () {
  'use strict';
  const A = window.Applets, C = A.C, N = A.NAVY, V = A.v4, LIGHT = A.LIGHT; /* cm/ns */

  /* ---------- constants (GeV, metres, picoseconds) ---------- */
  const MMU = 0.10566, MK = 0.4937, CPS = 2.99792458e-4; /* c in m/ps */
  const MODES = { Bs: { m: 5.3669, tau: 1.52, name: 'B^{0}_{s}', K: false }, B0: { m: 5.2797, tau: 1.52, name: 'B^{0}', K: false }, Bu: { m: 5.2793, tau: 1.64, name: 'B^{+}', K: true } };
  const ZV = 0.6, RV = 0.03, ZT = 2.3;                    /* toy regions: vertex detector, first tracking station */
  const ETA = [2, 5], PMIN = 3, PT0 = 2.75, RES = 0.005;  /* toy acceptance, B pT scale, dimuon mass resolution */
  const VETO = [['φ', 1.0195, 0.07], ['J/ψ', 3.0969, 0.1], ['ψ(2S)', 3.6861, 0.1]];
  const LO = 0.1, HI = 1000, GRID = A.geo(LO, HI, 44);
  const CLS = { 4: ['LL', 'LD'], 6: ['LLL', 'LLD', 'LDD'] };

  /* Table 1: [lifetime in ps, observed, expected] at 95% CL; `direct` = no intermediate scalars (tau = 0) */
  const LIM = {
    4: { direct: { Bs: [1.95e-9, 0.98e-9], B0: [0.49e-9, 0.63e-9], Bu: [1.33e-9, 0.68e-9] }, pts: [
      { m1: 0.25, m2: 0.40, Bs: [[1, 1.36e-8, 1.42e-8], [10, 3.58e-9, 4.83e-9], [100, 7.00e-9, 8.84e-9], [1000, 3.43e-8, 4.40e-8]], B0: [[1, 6.73e-9, 3.00e-9], [10, 2.28e-9, 1.33e-9], [100, 3.18e-9, 2.38e-9], [1000, 1.59e-8, 1.19e-8]], Bu: [[1, 3.27e-8, 2.44e-8], [10, 4.29e-8, 3.46e-8], [100, 12.8e-8, 9.38e-8], [1000, 5.63e-7, 5.40e-7]] },
      { m1: 2.00, m2: 2.75, Bs: [[1, 2.04e-9, 2.23e-9], [10, 1.35e-9, 1.49e-9], [100, 2.97e-9, 4.22e-9], [1000, 2.23e-8, 2.96e-8]], B0: [[1, 0.71e-9, 0.53e-9], [10, 0.73e-9, 0.42e-9], [100, 2.30e-9, 1.13e-9], [1000, 16.6e-9, 7.75e-9]], Bu: [[1, 2.70e-9, 2.50e-9], [10, 1.59e-9, 1.50e-9], [100, 6.29e-9, 5.21e-9], [1000, 5.52e-8, 4.43e-8]] }] },
    6: { direct: { Bs: [6.65e-9, 7.85e-9], B0: [3.56e-9, 1.86e-9], Bu: [16.9e-9, 8.44e-9] }, pts: [
      { m1: 0.50, m2: 1.50, Bs: [[1, 3.55e-9, 4.43e-9], [10, 4.26e-9, 5.18e-9], [100, 0.97e-7, 1.30e-7]], B0: [[1, 1.36e-9, 1.00e-9], [10, 1.71e-9, 1.59e-9], [100, 3.58e-8, 3.17e-8]], Bu: [[1, 2.83e-9, 3.20e-9], [10, 2.70e-9, 3.16e-9], [100, 4.98e-8, 5.17e-8]] },
      { m1: 1.25, m2: 3.50, Bs: [[1, 2.61e-9, 3.13e-9], [10, 5.58e-9, 9.11e-9], [100, 2.33e-7, 2.88e-7]], B0: [[1, 0.96e-9, 0.78e-9], [10, 1.45e-9, 1.44e-9], [100, 8.48e-8, 8.04e-8]], Bu: [[1, 4.08e-9, 4.75e-9], [10, 5.01e-9, 5.52e-9], [100, 2.21e-7, 2.42e-7]] }] }
  };

  /* monotone piecewise-cubic (PCHIP, as in the paper) through a table, in log-log */
  const pchip = tab => {
    const X = tab.map(p => Math.log(p[0])), Y = tab.map(p => Math.log(p[1])), n = X.length;
    const h = X.slice(1).map((x, i) => x - X[i]), d = h.map((q, i) => (Y[i + 1] - Y[i]) / q), s = new Array(n);
    for (let i = 1; i < n - 1; i++) { const a = 2 * h[i] + h[i - 1], b = h[i] + 2 * h[i - 1]; s[i] = d[i - 1] * d[i] <= 0 ? 0 : (a + b) / (a / d[i - 1] + b / d[i]); }
    const end = (h0, h1, d0, d1) => { let e = ((2 * h0 + h1) * d0 - h0 * d1) / (h0 + h1); if (e * d0 <= 0) e = 0; else if (d0 * d1 <= 0 && Math.abs(e) > 3 * Math.abs(d0)) e = 3 * d0; return e; };
    s[0] = end(h[0], h[1], d[0], d[1]); s[n - 1] = end(h[n - 2], h[n - 3], d[n - 2], d[n - 3]);
    return t => { const x = Math.log(t); if (x < X[0] - 1e-9 || x > X[n - 1] + 1e-9) return NaN; let i = 0; while (i < n - 2 && x > X[i + 1]) i++; const u = (x - X[i]) / h[i], v = 1 - u; return Math.exp(Y[i] * (1 + 2 * u) * v * v + s[i] * h[i] * u * v * v + Y[i + 1] * u * u * (3 - 2 * u) - s[i + 1] * h[i] * u * u * v); };
  };

  /* ---------- toy simulation ---------- */
  const mom = (M, a, b) => Math.sqrt(Math.max(0, (M * M - (a + b) ** 2) * (M * M - (a - b) ** 2))) / (2 * M);
  /* one decay chain. Every random number except the a1 lifetime is drawn here; u = decay time / mean lifetime */
  function decayChain(mode, n, m1, m2, r) {
    const B = MODES[mode], pt = -PT0 * Math.log((1 - r()) * (1 - r())), y = 2 + 2.5 * r(), f = 2 * Math.PI * r(), mt = Math.hypot(B.m, pt);
    const pB = [mt * Math.cosh(y), pt * Math.cos(f), pt * Math.sin(f), mt * Math.sinh(y)], tB = A.expo(r);
    let pair = pB, K = null;
    if (B.K) { /* three-body phase space: dN/dm12 proportional to |p_a||p_K| */
      const lo = m1 + m2, hi = B.m - MK; let m12, top = B.wm || 0;
      if (B.key !== m1 + '|' + m2) { top = 0; for (let i = 1; i < 60; i++) { const m = lo + (hi - lo) * i / 60; top = Math.max(top, mom(m, m1, m2) * mom(B.m, m, MK)); } B.wm = top; B.key = m1 + '|' + m2; }
      do m12 = lo + (hi - lo) * r(); while (r() * top * 1.02 > mom(m12, m1, m2) * mom(B.m, m12, MK));
      [pair, K] = V.decay(pB, m12, MK, r);
    }
    const [a1, a2] = V.decay(pair, m1, m2, r);
    const as = n === 4 ? [a1] : [a1, ...V.decay(a2, m1, m1, r)];
    const s = as.map(p => ({ p, u: A.expo(r), mu: V.decay(p, MMU, MMU, r) }));
    const prompt = n === 4 ? V.decay(a2, MMU, MMU, r) : null;
    const k = tB * B.tau * CPS / B.m;
    const ok = [...s.flatMap(q => q.mu), ...(prompt || [])].every(p => { const e = V.eta(p); return e > ETA[0] && e < ETA[1] && V.p(p) > PMIN; });
    return { pB, K, a2, s, prompt, tB, v: [pB[1] * k, pB[2] * k, pB[3] * k], ok };
  }
  /* where a scalar leaves the vertex region and where it passes the tracking station, as k = c t / m (t: proper time):
     position = v + p * k, so the probability to survive up to k is exp(-k m / (c tau)) */
  function exits(v, p) {
    const kz = z => Math.max(0, (z - v[2]) / Math.max(1e-9, p[3]));
    const a = p[1] ** 2 + p[2] ** 2, b = v[0] * p[1] + v[1] * p[2], c = v[0] ** 2 + v[1] ** 2 - RV * RV;
    const kr = c >= 0 ? 0 : (-b + Math.sqrt(b * b - a * c)) / Math.max(a, 1e-12);
    const kL = Math.min(kz(ZV), kr); return [kL, Math.max(kL, kz(ZT))];
  }
  /* exact category probabilities at lifetime tau, averaged over the simulated kinematics (no lifetime noise) */
  function fractions(sample, n, m1, tau) {
    const out = n === 4 ? [0, 0, 0] : [0, 0, 0, 0], w = m1 / (CPS * tau);
    for (const e of sample) {
      const L = [], D = []; for (const [kL, kD] of e) { const a = Math.exp(-kL * w), b = Math.exp(-kD * w); L.push(1 - a); D.push(a - b); }
      let c; if (n === 4) c = [L[0], D[0]];
      else c = [L[0] * L[1] * L[2], L[0] * L[1] * D[2] + L[0] * D[1] * L[2] + D[0] * L[1] * L[2], L[0] * D[1] * D[2] + D[0] * L[1] * D[2] + D[0] * D[1] * L[2]];
      let s = 0; c.forEach((x, i) => { out[i] += x; s += x; }); out[c.length] += 1 - s;
    }
    return out.map(x => x / Math.max(1, sample.length));
  }

  const NB = 110, EDGES = A.lin(0, 5.5, NB);
  let memo = {}, evMemo = {};
  /* kinematics depend only on the masses and the B meson, so they are kept while the other sliders move */
  function kinematics(mode, n, m1, m2) {
    const key = [mode, n, m1.toFixed(3), m2.toFixed(3)].join(); if (memo.key === key) return memo;
    const r = A.rng(4242), g = A.rng(77), sample = [], N = 3000, right = new Array(NB).fill(0), second = new Array(NB).fill(0), wrong = new Array(NB).fill(0);
    let bg = 0, na = 0; const fill = (h, a, b) => { const m = V.mass(V.add(a, b)) * (1 + RES * A.gauss(g)), i = Math.floor(m / 5.5 * NB); if (i >= 0 && i < NB) h[i]++; };
    for (let i = 0; i < N; i++) {
      const e = decayChain(mode, n, m1, m2, r); if (!e.ok) continue;
      sample.push(e.s.map(q => exits(e.v, q.p))); for (const q of e.s) { bg += V.p(q.p) / m1; na++; }
      const prs = [...e.s.map(q => q.mu), ...(e.prompt ? [e.prompt] : [])];
      prs.forEach((a, j) => prs.forEach((b, k) => fill(j !== k ? wrong : j < e.s.length ? right : second, a[0], b[1])));
    }
    const nrm = 1000 / Math.max(1, sample.length); [right, second, wrong].forEach(h => h.forEach((x, i) => { h[i] = x * nrm; }));
    const curves = GRID.map(t => fractions(sample, n, m1, t));
    return (memo = { key, sample, acc: sample.length / N, bg: bg / Math.max(1, na), right, second, wrong, curves });
  }
  /* turn the whole decay about the beam so that the B meson flies upwards, a little to one side (the physics has no preferred angle) */
  function upright(e, tilt) {
    const f = Math.PI / 2 + tilt - V.phi(e.pB), c = Math.cos(f), s = Math.sin(f), turn = p => p && [p[0], p[1] * c - p[2] * s, p[1] * s + p[2] * c, p[3]];
    return { ...e, pB: turn(e.pB), K: turn(e.K), a2: turn(e.a2), prompt: e.prompt && e.prompt.map(turn), v: turn([0, ...e.v]).slice(1), s: e.s.map(q => ({ p: turn(q.p), u: q.u, mu: q.mu.map(turn) })) };
  }
  const end3 = (p, q) => { const w = A.detector.lhcbPath(p.slice(1), q, [0, 0, 0], 1890); return w[w.length - 1]; };
  const inStations = e => [...e.s.map(q => q.mu), ...(e.prompt ? [e.prompt] : [])].every(m => m.every((p, i) => { const x = end3(p, i ? -1 : 1); return Math.abs(x[0]) < 540 && Math.abs(x[1]) < 450; }));
  /* the decay that is drawn: all muons in the acceptance and decay times neither tiny nor huge, so that it can be read.
     Its random numbers do not depend on the lifetime: moving the slider stretches the same decay. */
  function pickEvent(mode, n, m1, m2, seed) {
    const key = [mode, n, m1.toFixed(3), m2.toFixed(3), seed].join(); if (evMemo.key === key) return evMemo.e;
    let best = null, bs = Infinity;
    for (let i = 0; i < 500 && bs > 0; i++) {
      const r = A.rng(1e5 * seed + i), e = upright(decayChain(mode, n, m1, m2, r), .7 * (r() - .5)), us = e.s.map(q => q.u).sort((a, b) => a - b), zB = e.v[2];
      const out = (x, a, b) => Math.max(0, Math.log(a / x), Math.log(x / b));
      let s = (e.ok ? 0 : 50) + out(zB, 0.008, 0.02) + out(us[0], 0.35, 9) + out(us[us.length - 1], 0.1, n === 4 ? 0.6 : 2) + out(V.pt(e.pB), 2.5, 14);
      if (e.ok && !inStations(e)) s += 5;
      if (n === 6) { const f = e.s.map(q => q.u * q.p[3]).sort((a, b) => a - b); s += out(f[1] / f[0], 1.3, 9) + out(f[2] / f[1], 1.3, 5); }
      if (s < bs) { bs = s; best = e; }
    }
    evMemo = { key, e: best }; return best;
  }
  function nearest(n, m1, m2) { const d = p => Math.hypot(Math.log(m1 / p.m1), Math.log(m2 / p.m2)); const P = LIM[n].pts; return d(P[0]) <= d(P[1]) ? P[0] : P[1]; }

  function compute(st, { seed }) {
    const n = +st.n, { mode, m1, m2, tau, br } = st, K = kinematics(mode, n, m1, m2), e = pickEvent(mode, n, m1, m2, seed);
    const now = fractions(K.sample, n, m1, tau);
    /* the decay drawn, in cm and ns: every flight at its own speed */
    const cm = v => v.map(x => 100 * x), beta = p => V.p(p) / p[0], vB = cm(e.v), lenB = Math.hypot(...e.v), tB = 100 * lenB / (LIGHT * beta(e.pB));
    const al = e.s.map(q => { const k = q.u * tau * CPS / m1, v = cm(e.v.map((x, i) => x + q.p[i + 1] * k)), [kL, kD] = exits(e.v, q.p), len = V.p(q.p) * k, sp = LIGHT * beta(q.p); return { v, len, sp, t: tB + 100 * len / sp, cls: k < kL ? 'L' : k < kD ? 'D' : 'X', mu: q.mu }; });
    const nd = al.filter(a => a.cls === 'D').length, nx = al.filter(a => a.cls === 'X').length;
    const cls = nx || nd === 3 ? null : (n === 4 ? 'L' : '') + 'L'.repeat(al.length - nd) + 'D'.repeat(nd);
    const ev = { key: [mode, n, m1.toFixed(3), m2.toFixed(3), tau.toPrecision(4), seed].join('|'), n, mode, seed, vB, tB, lenB, spB: LIGHT * beta(e.pB), al, K: e.K, prompt: e.prompt, cls, nx, nd };
    const pt = nearest(n, m1, m2), T = pt[mode], tMax = T[T.length - 1][0], obs = pchip(T.map(q => [q[0], q[1]])), exp = pchip(T.map(q => [q[0], q[2]]));
    const same = Math.abs(m1 - pt.m1) < 0.006 && Math.abs(m2 - pt.m2) < 0.006;
    const veto = n === 4 ? VETO.find(v => Math.abs(m2 - v[1]) < v[2]) : null;
    return { n, now, acc: K.acc, nAcc: K.sample.length, meanL: K.bg * CPS * tau, K, ev, pt, T, tMax, obs, exp, lim: obs(tau), limE: exp(tau), same, veto, direct: LIM[n].direct[mode] };
  }

  /* ---------- text helpers ---------- */
  const f2 = v => { const s = v.toFixed(2); return A.lang === 'gl' ? s.replace('.', ',') : s; };
  const len = m => m < 1e-3 ? A.sig(m * 1e6, 2) + ' µm' : m < 0.01 ? A.sig(m * 1e3, 2) + ' mm' : m < 1 ? A.sig(m * 100, 2) + ' cm' : m < 1000 ? A.sig(m, 2) + ' m' : A.sig(m / 1000, 2) + ' km';
  const pct = x => x > 0.9995 ? '100%' : x < 5e-5 ? '<' + A.num(0.01, 2) + '%' : A.sig(100 * x, x >= 0.1 ? 3 : 2) + '%';
  const ps = t => A.si(t * 1e-12, 's', 3);
  const point = p => `(${f2(p.m1)}${A.lang === 'gl' ? '; ' : ', '}${f2(p.m2)}) GeV`;
  const BCOL = '#c0924f', KCOL = '#93a3ae';
  const FILL = [0.95, 0.6, 0.3];

  /* ---------- lead panel: the decay in 3D, from millimetres to the muon stations ---------- */
  const ZW = 1000, RW = 470, LEFT = 0.9, Z_END = 1890;            /* half length and height of the whole picture, cm */
  const PLANES = [A.detector.lhcbZ.ut, ...A.detector.lhcbZ.tracker, ...A.detector.lhcbZ.muon], VELOZ = Array.from({ length: 26 }, (_, i) => -30 + 4.2 * i);
  /* the story, in seconds of animation: LHCb at the collision; dive to the vertex; the decays; the camera backs away; the flight across LHCb; a pause; back to the vertices */
  const PH = [0.5, 1.7, 4, 3, 3, 0.6, 1.8, 0.6].reduce((a, x) => [...a, a[a.length - 1] + x], [0]), T_END = 65, S_END = PH[8];
  const ease = x => { x = A.clamp(x, 0, 1); return x * x * (3 - 2 * x); };
  let geo = null;
  /* everything about one decay that does not depend on time */
  function layout(ev) {
    if (geo && geo.key === ev.key) return geo;
    const path = (p, q, from, zEnd) => A.detector.lhcbPath(p.slice(1), q, from, zEnd), zB = ev.vB[2], muons = [];
    const add = (mu, from, t0) => mu.forEach((p, i) => { if (from[2] < Z_END - 20) muons.push({ pts: path(p, i ? -1 : 1, from, Z_END), t0, v: LIGHT * V.p(p) / p[0], p }); });
    if (ev.prompt) add(ev.prompt, ev.vB, ev.tB); ev.al.forEach(a => add(a.mu, a.v, a.t));
    for (const m of muons) { m.hits = []; for (const z of [...VELOZ, ...PLANES]) { if (z <= m.pts[0][2]) continue; let L = 0; for (let i = 1; i < m.pts.length; i++) { const a = m.pts[i - 1], b = m.pts[i], d = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]); if (z <= b[2]) { const f = (z - a[2]) / (b[2] - a[2]), h = [a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]), z], r = Math.max(Math.abs(h[0]), Math.abs(h[1])); if (z > 80 || Math.abs(h[0]) > 0.5 && r < 4) m.hits.push([h, m.t0 + (L + f * d) / m.v]); break; } L += d; } } }
    /* first view: the B decay and the scalars that decay close to it; last view: every decay inside the detector */
    const inside = ev.al.map(a => a.v[2]).filter(z => z < Z_END - 20), near = inside.filter(z => z < 14 * zB);
    const half = z => A.clamp(z / (1 + LEFT), 1e-3, ZW), h0 = half(Math.max(1.9 * zB, ...near.map(z => 1.35 * z))), h1 = Math.min(ZW, Math.max(h0, ...inside.map(z => half(1.35 * z))));
    /* across the beam the first view is stretched by a whole number, so that the lines separate */
    const zr = (1 + LEFT) * h0, off = [Math.hypot(ev.vB[0], ev.vB[1]), ...ev.al.filter(a => a.v[2] < zr).map(a => Math.hypot(a.v[0], a.v[1])), ...muons.filter(m => m.pts[0][2] < zr).map(m => 0.6 * Math.hypot(...[0, 1].map(i => m.pts[0][i] + m.p[i + 1] / m.p[3] * (zr - m.pts[0][2]))))];
    const K = A.clamp(Math.round(0.42 * h0 / Math.max(...off)), 1, 12);
    const r = A.rng(9000 + ev.seed), soft = Array.from({ length: 32 }, (_, i) => { const back = i % 8 === 7, eta = 1.9 + 3 * r(), pt = 0.25 + 0.6 * A.expo(r), f = 2 * Math.PI * r(), p = [0, pt * Math.cos(f), pt * Math.sin(f), pt * Math.sinh(eta)]; if (back) return { pts: [[0, 0, 0], [-p[1] / p[3] * 34, -p[2] / p[3] * 34, -34]] }; return { pts: path(p, r() < 0.5 ? 1 : -1, [0, 0, 0], p[3] > 8 ? A.detector.lhcbZ.hcal : A.detector.lhcbZ.magnet[0]) }; });
    const kaon = ev.K && { pts: path(ev.K, 1, ev.vB, A.detector.lhcbZ.hcal), t0: ev.tB, v: LIGHT * V.p(ev.K) / ev.K[0] };
    /* vertices for the camera, each with a half width that shows it alone */
    const pts = [[0, 0, 0], ev.vB, ...ev.al.map(a => a.v)], vert = pts.map((v, i) => ({ v, h: A.clamp(0.4 * Math.min(...pts.filter((_, j) => j !== i).map(q => Math.hypot(q[0] - v[0], q[1] - v[1], q[2] - v[2]))), 2e-3, 60) })).slice(1).filter(q => q.v[2] < Z_END - 20);
    const slope = [ev.vB[0] / zB, ev.vB[1] / zB];
    return geo = { key: ev.key, muons, soft, kaon, h0, h1, K, vert, slope, tA: Math.min(8, 0.82 * zr / LIGHT) };
  }
  /* animation second -> time in the laboratory, ns */
  function labTime(G, s) {
    if (s < PH[2]) return 0;
    if (s < PH[3]) return G.tA * (s - PH[2]) / (PH[3] - PH[2]);
    if (s < PH[4]) { const x = (s - PH[3]) / (PH[4] - PH[3]); return G.tA * (10 / G.tA) ** (0.45 * x + 0.55 * x * x); }
    return s < PH[5] ? 10 + (T_END - 10) * (s - PH[4]) / (PH[5] - PH[4]) : T_END;
  }
  /* half width of the picture along the beam while the camera follows the particles */
  const blend = (a, b, s, i) => a * (b / a) ** ease((s - PH[i]) / (PH[i + 1] - PH[i]));
  const followHalf = (G, s) => s < PH[2] ? blend(ZW, G.h0, s, 1) : s < PH[3] ? G.h0 : s < PH[6] ? blend(G.h0, ZW, s, 3) : blend(ZW, G.h1, s, 6);
  const stretch = (G, h) => { const top = Math.min(ZW, Math.max(200, 20 * G.h0)); return G.K ** A.clamp(Math.log(top / h) / Math.log(top / G.h0), 0, 1); };
  /* middle of the picture for a half width h: the collision stays at the left; the B direction is centred when zoomed in */
  const along = (G, h) => { const z = LEFT * h, k = stretch(G, h) * A.clamp(Math.log(ZW / h) / Math.log(ZW / G.h0), 0, 1) * 0.75; return [G.slope[0] * z * k, G.slope[1] * z * k, z]; };

  const CAMS = [['follow', { en: 'Follow the particles', gl: 'Seguir as partículas' }], ['whole', { en: 'Whole LHCb', gl: 'LHCb enteiro' }], ['all', { en: 'All vertices', gl: 'Todos os vértices' }], ['next', { en: 'Next vertex', gl: 'Vértice seguinte' }]];
  function drawEvent(host, st, m) {
    const ev = m.ev, G = layout(ev), B = { Bs: 'B⁰ₛ', B0: 'B⁰', Bu: 'B⁺' }[ev.mode];
    /* camera state lives with the canvas. mode 'free' = the visitor used the zoom buttons */
    const cam = host._cam && host._cam.key === ev.key ? host._cam : (host._cam = { key: ev.key, mode: 'follow', z: null, i: -1, slot: {}, base: null, F: null });
    const farVertex = () => G.vert[G.vert.length > 1 ? G.vert.reduce((b, q, i) => i && q.v[2] <= 2 * G.h1 && (b < 1 || q.v[2] > G.vert[b].v[2]) ? i : b, 0) : 0].v;
    const middle = h => { if (cam.mode === 'follow' || cam.mode === 'whole' || !cam.F || h >= cam.base.h) return along(G, h); const k = stretch(G, h), F = [cam.F[0] * k, cam.F[1] * k, cam.F[2]], w = (h / cam.base.h) ** 1.5; return F.map((f, i) => f + (cam.base.M[i] - f) * w); };
    const half = s => cam.mode === 'follow' ? followHalf(G, s) : cam.mode === 'whole' ? ZW : cam.mode === 'all' ? G.h1 : cam.mode === 'next' ? G.vert[cam.i].h : null;
    const aim = F => { cam.F = F; cam.base = { h: G.h1, M: along(G, G.h1) }; };
    const c0 = along(G, ZW);
    const o = { key: ev.key, Z: ZW, R: RW, center: c0, zoomMax: 5e5, tMax: S_END, dur: S_END, yaw: -0.42, pitch: 0.24,
      /* the shared engine moves the middle of the picture by (1 - 1/zoom) of the way to `focus`; this returns the focus that puts it where we want */
      get focus() { const z = host._view ? host._view.zoom : 1, w = 1 - 1 / z; if (w < 1e-6) return c0; return middle(ZW / z).map((x, i) => c0[i] + (x - c0[i]) / w); },
      label: { en: 'Animated decay of a B meson into muons through hidden scalars in LHCb', gl: 'Animación da desintegración dun mesón B en muóns a través de escalares ocultos no LHCb' },
      draw(g, s) { paintEvent(g, labTime(G, s), ev, G, B, cam, middle(ZW / g.zoom), host._view.yaw); },
      onTime(s) {
        const v = host._view;
        if (cam.z == null) cam.z = v.zoom; else if (Math.abs(v.zoom / cam.z - 1) > 1e-9 && cam.mode !== 'free') { const h = ZW / cam.z, M = middle(h); if (cam.mode !== 'next') cam.F = farVertex(); cam.base = { h, M }; cam.mode = 'free'; cam.z = v.zoom; v.frame(); return; }
        const h = half(s); if (h) { const z = ZW / h, jump = Math.abs(v.zoom / z - 1); v.zoom = cam.z = z; if (jump > 1e-9 && (!v.playing || jump > 0.2)) { v.frame(); return; } }
        cam.z = v.zoom;
        const t = labTime(G, s); v.out.textContent = (t < 1 ? A.num(t, 2) : A.num(t, t < 10 ? 1 : 0)) + ' ns'; v.zout.textContent = '×' + A.num(+v.zoom.toPrecision(2), 0);
        if (host._cams) host._cams.forEach(b => { b.setAttribute('aria-pressed', b.dataset.cam === cam.mode); b.textContent = A.t(CAMS.find(q => q[0] === b.dataset.cam)[1]); });
      } };
    if (!host._cams && host._view == null) host._bar = null;
    A.view3d(host, o);
    if (!host._bar) {
      const bar = host._bar = document.createElement('div'); bar.className = 'v3bar v3views'; bar.innerHTML = `<span class="seg" style="flex-wrap:wrap" role="group">${CAMS.map(q => `<button type="button" data-cam="${q[0]}"></button>`).join('')}</span>`; host.append(bar); host._cams = [...bar.querySelectorAll('button')];
    }
    host._bar.firstChild.setAttribute('aria-label', A.t({ en: 'Camera', gl: 'Cámara' }));
    host._cams.forEach(b => { b.onclick = () => { const v = host._view, k = b.dataset.cam; cam.mode = k; if (k === 'next') { cam.i = (cam.i + 1) % G.vert.length; aim(G.vert[cam.i].v); } if (k === 'all') cam.F = null; if (k === 'follow' && v.t >= S_END) { v.t = 0; v.playing = true; } cam.z = v.zoom; v.frame(); if (v.playing) v.run(); }; });
    host._view.frame();
  }

  /* one frame. Points are in cm; X() applies the stretch across the beam */
  function paintEvent(g, t, ev, G, B, cam, M, yaw) {
    const h = ZW / g.zoom, k = stretch(G, h), X = p => [p[0] * k, p[1] * k, p[2]], za = M[2] - 3 * h, zb = M[2] + 4.3 * h, /* inside this window the perspective of the engine is smooth */ dpr = g.dpr, segs = [], placed = [];
    /* the part of a path inside the picture, in short steps: the perspective is not exactly linear, and very long lines cost time */
    const cut = pts => { const out = []; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], dz = b[2] - a[2]; let f0 = 0, f1 = 1; if (Math.abs(dz) > 1e-12) { const u = (za - a[2]) / dz, w = (zb - a[2]) / dz; f0 = Math.max(0, Math.min(u, w)); f1 = Math.min(1, Math.max(u, w)); } else if (a[2] < za || a[2] > zb) continue; if (f0 >= f1) continue; const n = Math.abs(dz) * (f1 - f0) > 0.1 * h ? 14 : 2; for (let j = 0; j <= n; j++) { const f = f0 + (f1 - f0) * j / n; out.push(X([0, 1, 2].map(q => a[q] + f * (b[q] - a[q])))); } } return out; };
    const line = (pts, color, w) => { const q = cut(pts); if (q.length > 1) g.line(q, color, w); return q; };
    const gone = (pts, t0, v) => { let left = (t - t0) * v; if (left <= 0) return null; const out = [pts[0]]; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], d = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]); if (left < d) { out.push(a.map((x, j) => x + left / d * (b[j] - x))); return out; } out.push(b); left -= d; } return out; };
    const fly = (pts, t0, v, color, w, head) => { const q = gone(pts, t0, v); if (!q) return; const d = line(q, color, w); if (head) { const p = d.map(g.project); for (let i = 1; i < p.length; i++) segs.push([...p[i - 1], ...p[i]]); const e = q[q.length - 1]; if (e !== pts[pts.length - 1] && e[2] > za && e[2] < zb) g.dot(X(e), head, color); } };
    const dot = (p, r, color, a) => { if (p[2] > za && p[2] < zb) g.dot(X(p), r, color, a); };
    /* the shared detector, seen through the same stretch and window */
    A.detector.lhcb({ zoom: g.zoom, small: g.small, line: (p, c, w) => { line(p, c, w); }, rect: (z, x, y, c, w) => { if (z > za && z < zb) g.rect(z, x * k, y * k, c, w); }, label: (p, s, w) => { g.label(X(p), s, w); const q = g.project(X(p)), tw = g.ctx.measureText(A.t(s)).width; placed.push([q[0] - tw / 2, q[1] - 24 * dpr, q[0] + tw / 2, q[1] - 2 * dpr]); } });
    for (const q of G.soft) fly(q.pts, 0, LIGHT, N.track, { width: 1, alpha: 0.42 });
    if (G.kaon) { fly(G.kaon.pts, G.kaon.t0, G.kaon.v, KCOL, { width: 2 }, 2.6); const e = G.kaon.pts[G.kaon.pts.length - 1]; if ((t - G.kaon.t0) * G.kaon.v > e[2] - ev.vB[2] + 10) { dot(e, 12, KCOL, 0.3); dot(e, 6, KCOL, 0.9); } }
    for (const q of G.muons) fly(q.pts, q.t0, q.v, N.muon, { width: 2.2 }, 3.2);
    for (const q of G.muons) for (const [p, th] of q.hits) if (th <= t) dot(p, p[2] > 80 ? 2.6 : 2.4, N.hit, p[2] > 80 || h < 60 ? 0.95 : 0);
    for (const a of ev.al) { const c = a.v[2] > Z_END ? a.v.map((x, i) => ev.vB[i] + (x - ev.vB[i]) * (Z_END - ev.vB[2]) / (a.v[2] - ev.vB[2])) : a.v; fly([ev.vB, c], ev.tB, a.sp, N.sector, { width: 2.6, dash: [8, 6] }, 4); }
    fly([[0, 0, 0], ev.vB], 0, ev.spB, BCOL, { width: 4 }, 5);
    const tf = G.tA * 0.35; if (t < tf) dot([0, 0, 0], 6 + 16 * (1 - t / tf), N.flash, 0.85 * (1 - 0.6 * t / tf)); dot([0, 0, 0], 4.2, '#ffffff');
    const mark = (p, color, t0) => { if (t < t0) return false; const u = (t - t0) / (0.3 * G.tA); if (u < 1) dot(p, 6 + 12 * (1 - u), N.flash, 0.7 * (1 - u)); dot(p, 6, '#ffffff'); dot(p, 4.4, color); return true; };
    const doneB = mark(ev.vB, BCOL, ev.tB), doneA = ev.al.map(a => a.v[2] < Z_END - 20 && mark(a.v, N.sector, a.t));

    /* labels: each keeps the freest place around its point, and stays there while it is good */
    const fs = 13.5 * dpr, c = g.ctx; c.font = `400 ${fs}px Jost, "Segoe UI", Arial, sans-serif`;
    const tag = (id, p, txt) => {
      if (p[2] < za || p[2] > zb) return; const [ax, ay] = g.project(X(p)); if (ax < 0 || ax > g.W || ay < 0 || ay > g.H) return;
      const s = A.t(txt); c.font = `400 ${fs}px Jost, "Segoe UI", Arial, sans-serif`; const tw = c.measureText(s).width + 4 * dpr, th = fs * 1.25; let best = null, bc = Infinity, i = 0;
      for (const r of [12, 24, 38, 56, 80, 108]) for (const [ux, uy] of [[0.5, -1], [0.5, 1], [-0.5, -1], [-0.5, 1], [1, 0], [-1, 0], [0, -1], [0, 1]]) {
        const x = ax + ux * r * dpr + (ux > 0.2 ? 0 : ux < -0.2 ? -tw : -tw / 2), y = ay + uy * r * dpr - th / 2 - (uy < 0 ? th / 4 : 0), b = [x, y, x + tw, y + th], me = i++;
        if (b[0] < 6 * dpr || b[2] > g.W - 6 * dpr || b[1] < 6 * dpr || b[3] > g.H - 44 * dpr) continue;
        let q = r * 0.09 - (cam.slot[id] === me ? 7 : 0); if (q >= bc) continue;
        for (const w of placed) { const ox = Math.min(b[2], w[2]) - Math.max(b[0], w[0]) + 4 * dpr, oy = Math.min(b[3], w[3]) - Math.max(b[1], w[1]) + 2 * dpr; if (ox > 0 && oy > 0) q += 60 + ox / dpr; }
        for (const w of segs) { if (Math.max(w[0], w[2]) < b[0] || Math.min(w[0], w[2]) > b[2] || Math.max(w[1], w[3]) < b[1] || Math.min(w[1], w[3]) > b[3]) continue; let hit = 0; for (let j = 0; j <= 12; j++) { const px = w[0] + (w[2] - w[0]) * j / 12, py = w[1] + (w[3] - w[1]) * j / 12; if (px > b[0] && px < b[2] && py > b[1] && py < b[3]) hit++; } q += Math.min(hit, 4); }
        if (q < bc) { bc = q; best = { b, me, r }; }
      }
      if (!best) return; cam.slot[id] = best.me; const { b, r } = best; placed.push(b);
      if (r > 30) { c.globalAlpha = 0.55; c.strokeStyle = N.soft; c.lineWidth = dpr; c.beginPath(); c.moveTo(ax, ay); c.lineTo(A.clamp(ax, b[0], b[2]), ay < b[1] ? b[1] : ay > b[3] ? b[3] : (b[1] + b[3]) / 2); c.stroke(); c.globalAlpha = 1; }
      labels.push([p, s, (b[0] - ax) / dpr + 2, (b[1] + th * 0.8 - ay) / dpr]);
    };
    const labels = [];
    placed.push([0, g.H - 40 * dpr, 130 * dpr, g.H]);
    ev.al.map((a, i) => [a, i]).sort((a, b) => b[0].len - a[0].len).forEach(([a, i]) => { if (doneA[i] && a.v[2] > 0.05 * h) tag('a' + i, a.v, `a₁ → µ⁺µ⁻, ${len(a.len)}`); });
    if (doneB && ev.vB[2] > 0.02 * h) { tag('B', ev.vB, `${B}, ${len(ev.lenB)}`); if (!g.small || h < 0.75 * G.h1 || G.vert.length < 3) tag('a2', ev.vB, ev.n === 4 ? { en: 'a₂ → µ⁺µ⁻ at once', gl: 'a₂ → µ⁺µ⁻ no acto' } : { en: 'a₂ → a₁a₁ at once', gl: 'a₂ → a₁a₁ no acto' }); }
    tag('pv', [0, 0, 0], { en: 'Collision', gl: 'Colisión' });
    if (!g.small && h > 1 && h < 14 && Math.abs(Math.cos(yaw)) > 0.4) { const z = VELOZ.find(z => z > M[2] + 0.1 * h), y = M[1] / k - 0.3 * h / k; if (z < M[2] + 0.95 * h) tag('velo', [0.5, y, z], { en: 'VELO sensors', gl: 'sensores do VELO' }); }
    /* scalars that decay outside the picture: how far they still go */
    const out = h > 400 ? ev.al.filter(a => a.v[2] >= Z_END - 20) : [];
    if (out.length) { const top = out.reduce((a, b) => b.v[1] / b.v[2] > a.v[1] / a.v[2] ? b : a), f = (0.8 * Z_END - ev.vB[2]) / (top.v[2] - ev.vB[2]), L = out.map(a => a.len).sort((a, b) => a - b).map(len).join(', '); if ((t - ev.tB) * top.sp > f * 100 * top.len) tag('out', ev.vB.map((x, j) => x + f * (top.v[j] - x)), out.length === 1 ? { en: `a₁ leaves LHCb: ${L}`, gl: `a₁ sae do LHCb: ${L}` } : { en: `${out.length} a₁ leave LHCb: ${L}`, gl: `${out.length} a₁ saen do LHCb: ${L}` }); }
    else ev.al.forEach((a, i) => { const ze = M[2] + 0.6 * h; if (a.v[2] < Math.min(M[2] + 1.05 * h, Z_END - 20)) return; const f = (ze - ev.vB[2]) / (a.v[2] - ev.vB[2]); if (f <= 0 || (t - ev.tB) * a.sp < f * 100 * a.len) return; tag('far' + i, ev.vB.map((x, j) => x + f * (a.v[j] - x)), g.small ? `a₁: ${len(a.len)}` : { en: `a₁ decays after ${len(a.len)}`, gl: `a₁ desintégrase tras ${len(a.len)}` }); });
    labels.forEach(([p, s, dx, dy]) => g.label(X(p), s, { dx, dy, align: 'left', color: '#eef3f6' }));
    if (k > 1.05) { const s = A.t({ en: 'stretched ×', gl: 'estirado ×' }) + A.num(k, k < 9.95 && Math.abs(k - Math.round(k)) > 0.05 ? 1 : 0) + A.t({ en: ' across the beam', gl: ' a través do feixe' }); c.font = `400 ${12.5 * dpr}px Jost, "Segoe UI", Arial, sans-serif`; c.globalAlpha = 1; c.fillStyle = N.soft; c.textAlign = 'right'; c.fillText(s, g.W - 14 * dpr, g.H - 14 * dpr); c.textAlign = 'left'; }
  }

  /* ---------- registration ---------- */
  Applets.register({
    id: 'multimuon',
    tab: { en: 'B decays to many muons', gl: 'Mesóns B a moitos muóns' },
    tag: { en: 'LHCb · 4 or 6 muons', gl: 'LHCb · 4 ou 6 muóns' },
    title: { en: 'B mesons that end up as four or six muons', gl: 'Mesóns B que rematan en catro ou seis muóns' },
    blurb: {
      en: 'If light hidden scalars exist, a B meson could turn into two of them, and each could end in pairs of muons. The first one may fly for millimetres or metres before it decays. LHCb looked for exactly this.',
      gl: 'Se existen escalares ocultos e lixeiros, un mesón B podería converterse en dous deles, e cada un remataría en pares de muóns. O primeiro pode voar milímetros ou metros antes de desintegrarse. LHCb buscou precisamente isto.'
    },
    toyLabel: { en: 'Another decay', gl: 'Outra desintegración' },
    presets: [
      { label: { en: 'Four muons', gl: 'Catro muóns' }, set: {} },
      { label: { en: 'Light and long-lived', gl: 'Lixeiro e de vida longa' }, set: { m1: 0.25, m2: 0.40, tau: 100, br: 5e-9 } },
      { label: { en: 'Six muons', gl: 'Seis muóns' }, set: { n: '6', m1: 0.5, m2: 1.5, tau: 10, br: 1e-8 } },
      { label: { en: 'Six muons and a kaon', gl: 'Seis muóns e un kaón' }, set: { n: '6', mode: 'Bu', m1: 1.25, m2: 3.5, tau: 100, br: 1e-7 } }
    ],
    params: [
      { id: 'n', type: 'choice', label: { en: 'Final state', gl: 'Estado final' }, value: '4', options: [{ value: '4', label: { en: '4 muons', gl: '4 muóns' } }, { value: '6', label: { en: '6 muons', gl: '6 muóns' } }] },
      { id: 'mode', type: 'choice', label: { en: 'Decaying meson', gl: 'Mesón que se desintegra' }, value: 'Bs', options: [{ value: 'Bs', label: 'B^{0}_{s}' }, { value: 'B0', label: 'B^{0}' }, { value: 'Bu', label: 'B^{+} → K^{+}' }] },
      { id: 'm1', label: { en: 'Mass of a_{1}', gl: 'Masa de a_{1}' }, unit: 'GeV', min: 0.22, max: 2.65, value: 2, log: true, step: 0.01, fmt: v => f2(v) + ' GeV' },
      { id: 'm2', label: { en: 'Mass of a_{2}', gl: 'Masa de a_{2}' }, unit: 'GeV', min: 0.23, max: 5.14, value: 2.75, log: true, step: 0.01, fmt: v => f2(v) + ' GeV',
        hint: { en: 'Below twice the mass of a_{1} for four muons, above it for six. Together they must weigh less than the B meson. The sliders stop at those limits.', gl: 'Por debaixo do dobre da masa de a_{1} para catro muóns, por riba para seis. Xuntos teñen que pesar menos ca o mesón B. Os controis paran neses límites.' } },
      { id: 'tau', label: { en: 'Lifetime of a_{1}', gl: 'Vida media de a_{1}' }, min: LO, max: HI, value: 10, log: true, fmt: ps },
      { id: 'br', label: { en: 'Branching fraction', gl: 'Fracción de desintegración' }, min: 1e-10, max: 1e-6, value: 1e-8, log: true, fmt: v => A.sig(v, 2),
        hint: { en: 'Share of these B mesons that decay this way, muons included.', gl: 'Parte destes mesóns B que se desintegra así, contando xa os muóns.' } }
    ],
    constrain(s) {
      const B = MODES[s.mode], top = B.m - (B.K ? MK : 0) - 0.02, r = x => Math.round(x * 100) / 100, dn = x => Math.floor(x * 100 + 1e-6) / 100;
      s.m1 = Math.max(0.22, r(s.m1));
      if (s.n === '4') { s.m1 = Math.min(s.m1, dn((top - 0.01) / 2)); s.m2 = r(A.clamp(s.m2, s.m1 + 0.01, Math.min(2 * s.m1 - 0.01, dn(top - s.m1)))); }
      else { s.m1 = Math.min(s.m1, dn((top - 0.01) / 3)); s.m2 = r(A.clamp(s.m2, 2 * s.m1 + 0.01, dn(top - s.m1))); }
    },
    compute,
    readouts(st, m) {
      const seen = 1 - m.now[m.now.length - 1], ev = m.ev, has = isFinite(m.lim) && !m.veto, out = st.br > m.lim;
      const cl = ev.cls ? { en: ev.nd ? `${ev.nd === 1 ? 'one pair' : 'two pairs'} seen only after the VELO` : 'every pair starts inside the VELO', gl: ev.nd ? `${ev.nd === 1 ? 'un par visto' : 'dous pares vistos'} só despois do VELO` : 'todos os pares nacen dentro do VELO' }
        : ev.nx ? { en: 'an a_{1} decays too far away', gl: 'un a_{1} desintégrase demasiado lonxe' } : { en: 'no pair starts inside the VELO', gl: 'ningún par nace dentro do VELO' };
      const verdict = m.veto ? { v: { en: 'Not tested', gl: 'Sen comprobar' }, n: { en: `the search removes prompt pairs near the ${m.veto[0]} mass`, gl: `a busca descarta os pares inmediatos preto da masa do ${m.veto[0]}` } }
        : !has ? { v: { en: 'No limit here', gl: 'Aquí non hai límite' }, n: { en: `published for 1 to ${m.tMax} ps`, gl: `publicado de 1 a ${m.tMax} ps` } }
          : { v: out ? { en: 'Excluded', gl: 'Excluído' } : { en: 'Still allowed', gl: 'Aínda permitido' }, n: m.same ? { en: '95% CL, at these published masses', gl: 'ao 95% CL, con estas masas publicadas' } : { en: `95% CL, but only for masses ${point(m.pt)}, the nearest published`, gl: `ao 95% CL, pero só para as masas ${point(m.pt)}, as publicadas máis próximas` } };
      return [
        { label: { en: 'Mean flight of a_{1}', gl: 'Voo medio de a_{1}' }, value: len(m.meanL), note: { en: 'in the laboratory', gl: 'no laboratorio' } },
        { label: { en: 'The decay in the picture', gl: 'A desintegración do debuxo' }, value: ev.cls || { en: 'Lost', gl: 'Perdida' }, note: cl },
        { label: { en: 'Decays with all pairs seen', gl: 'Con todos os pares visibles' }, value: pct(seen), note: { en: 'if all muons fly into LHCb', gl: 'se todos os muóns van cara ao LHCb' } },
        { label: { en: 'Branching fraction over limit', gl: 'Fracción fronte ao límite' }, value: has ? A.sig(st.br / m.lim, 2) + ' ×' : { en: 'no limit', gl: 'sen límite' }, note: has ? { en: `limit ${A.sig(m.lim, 2)}, expected ${A.sig(m.limE, 2)}`, gl: `límite ${A.sig(m.lim, 2)}, esperado ${A.sig(m.limE, 2)}` } : m.veto ? { en: 'mass removed from the search', gl: 'masa retirada da busca' } : { en: 'none published for this lifetime', gl: 'ningún publicado para esta vida media' } },
        { label: { en: 'LHCb verdict', gl: 'Veredicto de LHCb' }, value: verdict.v, note: verdict.n, hot: true }
      ];
    },
    work: { en: 'I took part in this LHCb analysis, and coauthored a 2022 study of how LHCb could look for these decays.', gl: 'participei nesta análise de LHCb, e son coautor dun estudo de 2022 sobre como podería buscar LHCb estas desintegracións.' },
    panels: [
      { title: { en: 'One decay in LHCb', gl: 'Unha desintegración no LHCb' },
        caption: { en: 'From the first millimetres to the muon stations, 19 m away, and back to the points where the muon pairs were born. The number next to each decay is how far that particle flew. Drag to rotate; “Next vertex” takes you to each decay in turn.', gl: 'Dos primeiros milímetros ata as estacións de muóns, a 19 m, e de volta aos puntos onde naceron os pares de muóns. O número xunto a cada desintegración é a distancia que voou esa partícula. Arrastra para xirar; «Vértice seguinte» lévate a cada desintegración, unha a unha.' },
        key: st => [{ color: BCOL, type: 'line', label: { en: 'B meson', gl: 'Mesón B' } }, { color: N.sector, type: 'dash', label: { en: 'Hidden scalar, leaves no trace', gl: 'Escalar oculto, non deixa rastro' } }, { color: N.muon, type: 'line', label: { en: 'Muons', gl: 'Muóns' } }, ...(st.mode === 'Bu' ? [{ color: KCOL, type: 'line', label: { en: 'Kaon', gl: 'Kaón' } }] : []), { color: N.track, type: 'line', label: { en: 'Other particles', gl: 'Outras partículas' } }],
        draw: drawEvent },
      { title: { en: 'What LHCb has ruled out', gl: 'O que LHCb xa descartou' }, span: 'full',
        caption: { en: 'Limits exist only for a few pairs of masses; the curve belongs to the published pair nearest to yours. Click to move the point.', gl: 'Só hai límites para uns poucos pares de masas; a curva corresponde ao par publicado máis próximo ao teu. Preme para mover o punto.' },
        key: (st, m) => [{ color: C.ink, type: 'line', label: { en: 'Observed limit, 95% CL', gl: 'Límite observado, 95% CL' } }, { color: C.ink, type: 'dash', label: { en: 'Expected limit', gl: 'Límite esperado' } }, { color: C.excl, label: { en: 'Excluded by LHCb', gl: 'Excluído por LHCb' } }, { color: C.muted, type: 'dot', label: { en: 'Observed limit without scalars (lifetime 0)', gl: 'Límite observado sen escalares (vida media 0)' } }, { color: C.signal, type: 'dot', label: { en: 'Your point', gl: 'O teu punto' } }, ...(st.mode === 'Bs' && m.n === 4 ? [{ color: C.bkg, type: 'dash', label: { en: 'Standard Model, without scalars', gl: 'Modelo Estándar, sen escalares' } }] : [])],
        draw(host, st, m) {
          const P = A.plot(host, { x: { min: LO, max: HI, log: true, ticks: [0.1, 1, 10, 100, 1000], label: { en: 'Lifetime of a_{1} (ps)', gl: 'Vida media de a_{1} (ps)' } }, y: { min: 3e-11, max: 2e-6, log: true, ticks: [1e-10, 1e-9, 1e-8, 1e-7, 1e-6], label: { en: 'Branching fraction', gl: 'Fracción de desintegración' } }, pad: { r: 22 }, height: host.clientWidth < 480 ? 320 : 360, label: { en: 'Limit on the branching fraction against the lifetime', gl: 'Límite da fracción de desintegración fronte á vida media' } });
          const T = A.geo(1, m.tMax, 80), ob = T.map(t => [t, m.obs(A.clamp(t, 1, m.tMax))]), small = P.W < 480;
          const none = { en: 'no limit', gl: 'sen límite' };
          P.vband(LO, 1, C.stone); if (m.tMax < HI) P.vband(m.tMax, HI, C.stone);
          P.area(ob, C.excl, { base: 2e-6 });
          if (st.mode === 'Bs' && m.n === 4) { P.hline(0.95e-10, { color: C.bkg, dash: '7 5', width: 2 }); }
          P.line(T.map(t => [t, m.exp(A.clamp(t, 1, m.tMax))]), C.ink, { width: 1.8, dash: '7 5' }).line(ob, C.ink, { width: 2.6 });
          P.points(m.T.map(q => [q[0], q[1]]), { errors: false, r: 4 }).points([[0.125, m.direct[0]]], { errors: false, r: 5, color: C.muted });
          const mid = Math.sqrt(m.tMax);
          P.text(mid, 2e-6, { en: 'Excluded', gl: 'Excluído' }, { anchor: 'middle', dy: small ? 20 : 24, size: small ? 14 : 16, weight: 500 });
          P.text(mid, 2e-6, (small ? '' : A.t({ en: 'for masses ', gl: 'para as masas ' })) + `(a_{1}, a_{2}) = ${point(m.pt)}`, { anchor: 'middle', dy: small ? 38 : 44 });
          P.text(0.316, 2e-6, none, { anchor: 'middle', dy: small ? 20 : 24, color: C.muted }); if (m.tMax < HI) P.text(316, 2e-6, none, { anchor: 'middle', dy: small ? 20 : 24, color: C.muted });
          P.marker(st.tau, st.br);
          P.onPick((x, y) => A.set({ tau: x, br: y }));
          P.hover((x) => { const o = m.obs(x), e = m.exp(x); return x < 0.16 ? [{ en: 'Without scalars:', gl: 'Sen escalares:' }, A.t({ en: 'observed ', gl: 'observado ' }) + A.sig(m.direct[0], 3), A.t({ en: 'expected ', gl: 'esperado ' }) + A.sig(m.direct[1], 3)] : isFinite(o) ? [ps(+x.toPrecision(2)), A.t({ en: 'observed ', gl: 'observado ' }) + A.sig(o, 2), A.t({ en: 'expected ', gl: 'esperado ' }) + A.sig(e, 2)] : [ps(+x.toPrecision(2)), { en: 'no published limit', gl: 'sen límite publicado' }]; });
        } },
      { title: { en: 'Where the muon pairs appear', gl: 'Onde aparecen os pares de muóns' }, span: 'half',
        caption: { en: 'Each letter is a pair of muons: L if it starts inside the VELO, D if it starts after it but before the first tracking station. The longer the lifetime, the more decays are lost.', gl: 'Cada letra é un par de muóns: L se nace dentro do VELO, D se nace despois pero antes da primeira estación de trazas. Canto máis longa é a vida media, máis desintegracións se perden.' },
        key: (st, m) => [...CLS[m.n].map((c, i) => ({ color: `color-mix(in srgb, ${C.sector} ${FILL[i] * 100}%, #fff)`, label: c })), { color: '#cdd5da', label: { en: 'Lost', gl: 'Perdidas' } }],
        draw(host, st, m) {
          const P = A.plot(host, { x: { min: LO, max: HI, log: true, ticks: [0.1, 1, 10, 100, 1000], label: { en: 'Lifetime of a_{1} (ps)', gl: 'Vida media de a_{1} (ps)' } }, y: { min: 0, max: 100, label: { en: 'Share of decays (%)', gl: 'Parte das desintegracións (%)' } }, pad: { r: 22 }, height: 320, label: { en: 'Share of simulated decays in each category against the lifetime', gl: 'Parte das desintegracións simuladas en cada categoría fronte á vida media' } });
          let base = GRID.map(t => [t, 0]); P.vband(LO, HI, '#cdd5da');
          CLS[m.n].forEach((c, i) => { const up = GRID.map((t, j) => [t, base[j][1] + 100 * m.K.curves[j][i]]); P.area(up, '#ffffff', { base }).area(up, C.sector, { base, opacity: FILL[i] }); base = up; });
          P.vline(st.tau, { color: C.signal, dash: null, width: 2 }).stamp({ en: 'Simulated', gl: 'Simulado' });
          P.hover(x => { const f = fractions(m.K.sample, m.n, st.m1, x); return [ps(+x.toPrecision(2)), ...CLS[m.n].map((c, i) => `${c}: ${pct(f[i])}`), A.t({ en: 'lost: ', gl: 'perdidas: ' }) + pct(f[f.length - 1])]; });
        } },
      { title: { en: 'Which two muons belong together?', gl: 'Que dous muóns van xuntos?' }, span: 'half',
        caption: { en: 'Mass of every pair of opposite charge. The right pairs pile up at the mass of their parent; the wrong ones spread out. Grey bands: known resonances that the search avoids in prompt pairs.', gl: 'Masa de todos os pares de carga oposta. Os pares correctos amoréanse na masa da súa partícula nai; os equivocados espállanse. Bandas grises: resonancias coñecidas que a busca evita nos pares inmediatos.' },
        key: (st, m) => [{ color: C.signal, label: { en: 'Pairs from a_{1}', gl: 'Pares de a_{1}' } }, ...(m.n === 4 ? [{ color: C.sector, label: { en: 'Pairs from a_{2}', gl: 'Pares de a_{2}' } }] : []), { color: '#9fcbe2', label: { en: 'Wrong pairs', gl: 'Pares equivocados' } }],
        draw(host, st, m) {
          const P = A.plot(host, { x: { min: 0, max: 5.5, ticks: [0, 1, 2, 3, 4, 5], label: { en: 'Mass of the muon pair (GeV)', gl: 'Masa do par de muóns (GeV)' } }, y: { min: 1, max: 2e4, log: true, ticks: [1, 10, 100, 1000], label: { en: 'Pairs per 1000 decays', gl: 'Pares por 1000 desintegracións' } }, height: 320, label: { en: 'Mass of all muon pairs of opposite charge', gl: 'Masa de todos os pares de muóns de carga oposta' } });
          for (const [nm, c, d] of VETO) P.vband(c - d, c + d, '#dfe4e7').text(c, 1, nm, { anchor: nm === 'J/ψ' ? 'end' : nm === 'φ' ? 'middle' : 'start', dx: nm === 'J/ψ' ? 6 : nm === 'φ' ? 0 : -6, py: P.pad.t + 34, color: C.muted });
          P.hist(EDGES, m.K.wrong, '#9fcbe2').hist(EDGES, m.K.right, C.signal); if (m.n === 4) P.hist(EDGES, m.K.second, C.sector);
          P.stamp({ en: 'Simulated', gl: 'Simulado' });
          const near = m.n === 4 && st.m2 - st.m1 < 0.55, hgt = h => Math.max(...h);
          P.text(st.m1, hgt(m.K.right), 'a_{1}', { anchor: near && st.m1 > 0.3 ? 'end' : 'middle', dy: -7, weight: 500 }); if (m.n === 4) P.text(st.m2, hgt(m.K.second), 'a_{2}', { anchor: near ? 'start' : 'middle', dx: near ? 2 : 0, dy: -7, weight: 500 });
          P.hover(x => { const i = Math.min(NB - 1, Math.floor(x / 5.5 * NB)); return [`${f2(EDGES[i])}–${f2(EDGES[i + 1])} GeV`, A.t({ en: 'from a_{1}: ', gl: 'de a_{1}: ' }) + A.sig(m.K.right[i], 2), ...(m.n === 4 ? [A.t({ en: 'from a_{2}: ', gl: 'de a_{2}: ' }) + A.sig(m.K.second[i], 2)] : []), A.t({ en: 'wrong: ', gl: 'equivocados: ' }) + A.sig(m.K.wrong[i], 2)]; });
        } }
    ],
    physics: {
      en: `<p>Some models add a new strong force, for example those where the Higgs boson is a composite particle. They can contain light scalars, here called a<sub>1</sub> and a<sub>2</sub>, which a B meson could produce in pairs:</p>
<p class="eq">B<sup>0</sup><sub>(s)</sub> → a<sub>1</sub> a<sub>2</sub> &nbsp; or &nbsp; B<sup>+</sup> → K<sup>+</sup> a<sub>1</sub> a<sub>2</sub></p>
<p>The masses decide the rest. If m(a<sub>2</sub>) &lt; 2 m(a<sub>1</sub>), both scalars go to µ<sup>+</sup>µ<sup>−</sup> and there are four muons. If m(a<sub>2</sub>) &gt; 2 m(a<sub>1</sub>), then a<sub>2</sub> → a<sub>1</sub>a<sub>1</sub> and there are six. The a<sub>2</sub> decays at once; the a<sub>1</sub> may live long. Its mean flight in the detector is</p>
<p class="eq">L = (p/m) c τ</p>
<p>so a light a<sub>1</sub> flies much further than a heavy one of the same lifetime. A decay inside a region that ends at a distance d along the path has probability 1 − e<sup>−d/L</sup>.</p>
<p>Two effects shape the limits. At short lifetimes the pair is hard to tell from muons born at the B vertex; the search asks displaced pairs to have lived more than 0.2 ps. At long lifetimes the a<sub>1</sub> leaves the detector. For B<sup>+</sup> → K<sup>+</sup>4µ with masses (2.00, 2.75) GeV, the published LL efficiency falls from about 9 × 10<sup>−4</sup> at 1 ps to about 3 × 10<sup>−5</sup> at 1000 ps.</p>
<p>In the Standard Model B<sup>0</sup><sub>s</sub> → 4µ happens only about once in 10<sup>10</sup> decays (0.9 to 1.0 × 10<sup>−10</sup>, without resonances). A clear signal would therefore mean new physics. LHCb analysed 5.4 fb<sup>−1</sup> of collisions at 13 TeV and found no significant signal. For six muons it also asked the three pair masses to agree, within 50 MeV when the differences are combined.</p>`,
      gl: `<p>Algúns modelos engaden unha nova forza forte, por exemplo aqueles nos que o bosón de Higgs é unha partícula composta. Poden conter escalares lixeiros, que aquí chamamos a<sub>1</sub> e a<sub>2</sub>, e un mesón B podería producilos por parellas:</p>
<p class="eq">B<sup>0</sup><sub>(s)</sub> → a<sub>1</sub> a<sub>2</sub> &nbsp; ou &nbsp; B<sup>+</sup> → K<sup>+</sup> a<sub>1</sub> a<sub>2</sub></p>
<p>As masas deciden o resto. Se m(a<sub>2</sub>) &lt; 2 m(a<sub>1</sub>), os dous escalares van a µ<sup>+</sup>µ<sup>−</sup> e hai catro muóns. Se m(a<sub>2</sub>) &gt; 2 m(a<sub>1</sub>), entón a<sub>2</sub> → a<sub>1</sub>a<sub>1</sub> e hai seis. O a<sub>2</sub> desintégrase no acto; o a<sub>1</sub> pode vivir moito. O seu voo medio no detector é</p>
<p class="eq">L = (p/m) c τ</p>
<p>e por iso un a<sub>1</sub> lixeiro voa moito máis lonxe ca un pesado coa mesma vida media. A probabilidade de que se desintegre dentro dunha rexión que remata a unha distancia d ao longo do percorrido é 1 − e<sup>−d/L</sup>.</p>
<p>Dous efectos dan forma aos límites. Con vidas medias curtas, o par é difícil de distinguir de muóns nados no vértice do B; a busca pídelles aos pares desprazados que vivisen máis de 0,2 ps. Con vidas medias longas, o a<sub>1</sub> sae do detector. Para B<sup>+</sup> → K<sup>+</sup>4µ con masas (2,00; 2,75) GeV, a eficiencia LL publicada baixa desde uns 9 × 10<sup>−4</sup> a 1 ps ata uns 3 × 10<sup>−5</sup> a 1000 ps.</p>
<p>No Modelo Estándar, B<sup>0</sup><sub>s</sub> → 4µ só ocorre arredor dunha vez en 10<sup>10</sup> desintegracións (de 0,9 a 1,0 × 10<sup>−10</sup>, sen resonancias). Un sinal claro significaría, xa que logo, nova física. LHCb analizou 5,4 fb<sup>−1</sup> de colisións a 13 TeV e non atopou ningún sinal significativo. Para seis muóns pediu ademais que as masas dos tres pares coincidisen, cunha marxe de 50 MeV ao combinar as diferenzas.</p>`
    },
    caveat: {
      en: 'This is a simplified model, not an official LHCb result. Only the limits are published numbers: they are taken from Table 1 of the paper and joined with a smooth curve. The simulation is a toy: B mesons with rapidity 2 to 4.5 and a mean transverse momentum of 5.5 GeV, decays that follow phase space, muons with 2 < η < 5 and more than 3 GeV of momentum. A pair counts as L if it starts within 0.6 m of the collision along the beam and 3 cm of the beam line, and as D if it starts before 2.3 m. The mass resolution is assumed to be 0.5%. Trigger, reconstruction and selection are left out, so the shares are not LHCb efficiencies, and D decays look easier here than they are. The efficiencies quoted in the text were read off the published figure. The decay in the picture is chosen to be easy to read. Its times and distances are computed, but the close views are stretched across the beam by the factor written on them, the magnet is a single sideways kick, the detector is a sketch and the other particles are random.',
      gl: 'Este é un modelo simplificado, non un resultado oficial de LHCb. Só os límites son números publicados: están tomados da táboa 1 do artigo e unidos cunha curva suave. A simulación é sinxela: mesóns B con rapidez de 2 a 4,5 e un momento transversal medio de 5,5 GeV, desintegracións segundo o espazo de fases e muóns con 2 < η < 5 e máis de 3 GeV de momento. Un par conta como L se nace a menos de 0,6 m da colisión ao longo do feixe e a menos de 3 cm do seu eixe, e como D se nace antes dos 2,3 m. Suponse unha resolución en masa do 0,5%. Non se inclúen o sistema de disparo (trigger), a reconstrución nin a selección, así que estas fraccións non son eficiencias de LHCb, e os casos D parecen aquí máis doados do que son. As eficiencias citadas no texto léronse da figura publicada. A desintegración do debuxo escóllese para que se lea ben. Os seus tempos e distancias están calculados, pero as vistas próximas estíranse a través do feixe polo factor que levan escrito, o imán é un único empurrón lateral, o detector é un esquema e as outras partículas son aleatorias.'
    },
    refs: [{ text: { en: 'LHCb, Search for B meson decays to multimuon final states, arXiv:2608.17855', gl: 'LHCb, Search for B meson decays to multimuon final states (en inglés), arXiv:2608.17855' }, url: 'https://arxiv.org/abs/2608.17855' },
      { text: { en: 'Cid Vidal, Mombächer, Ramos, Rodríguez Fernández, Following the muon track of hierarchical sectors at LHCb, JHEP 11 (2022) 027, arXiv:2206.01759', gl: 'Cid Vidal, Mombächer, Ramos, Rodríguez Fernández, Following the muon track of hierarchical sectors at LHCb, JHEP 11 (2022) 027, arXiv:2206.01759' }, url: 'https://arxiv.org/abs/2206.01759' }]
  });
})();
