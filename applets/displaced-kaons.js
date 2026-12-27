/* Higgs boson to two long-lived scalars, each to K+K-, at LHCb. Built on arXiv:1910.05225 (a sensitivity study). */
(function () {
  'use strict';
  const A = window.Applets, C = A.C, V = A.v4, T = (en, gl) => ({ en, gl });

  /* ---------- constants (GeV, mm) and numbers read from the paper ---------- */
  const MH = 125, MK = 0.493677, SQRTS = 14000, RES = 0.007, HALF = 0.025;    /* mass resolution and half window */
  const M0 = 1.05, M1 = 1.98, L0 = 15, BR0 = 19;                             /* fb-1 and % used in the tables and in figure 2 */
  const BANDS = { near: [6, 10], far: [14, 25] }, ZMAX = 400;                /* accepted decay radius and z, mm */
  const VETO = [[0.99, 1.05, 'φ'], [1.85, 1.88, 'D⁰']];
  /* figure 1, isolated kaons: background in pb/GeV */
  const SHAPE = {
    near: [[1.05, 21], [1.1, 25], [1.2, 28.5], [1.3, 27], [1.4, 19], [1.5, 15], [1.6, 20], [1.7, 24.5], [1.8, 14], [1.85, 7], [1.9, 4.5], [1.98, 4]],
    far: [[1.05, 0.44], [1.15, 0.43], [1.25, 0.38], [1.35, 0.32], [1.45, 0.21], [1.5, 0.2], [1.6, 0.215], [1.67, 0.26], [1.75, 0.2], [1.8, 0.12], [1.85, 0.06], [1.9, 0.045], [1.98, 0.03]] };
  /* table 1, events in 15 fb-1 between 1 and 2 GeV: [isolated, not isolated]; the last two are upper limits */
  const TABLE = { near1: [2.62e5, 7.85e6], far1: [3.43e3, 2.01e5], near2: [0.67, 16.8], far2: [1e-6, 1e-4] };
  /* toy efficiency -> figure 2 (peak at 1.2 GeV: 200, 230, 9 and 6.5 fb for a 19% branching ratio) */
  const SIGH = 62e3, IPCUT = 0.05, FIG2 = { near1: 200, far1: 230, near2: 9, far2: 6.5 };
  const NORM = { near1: 0.504, far1: 0.419, near2: 1.16, far2: 0.338 };
  /* figures 3 and 4, one S: [c tau in mm, branching ratio in %] on the edge of the 95% CL reach */
  const PUBLISHED = {
    15: m => [[0.03, 19], [0.045, 7.5], [0.06, 2.5], [50 * (m < 1.3 ? 0.6 : 1), 2.5], [150, 7.5], [A.interp([[1.1, 150], [1.9, 1000]], m, { logy: true }), 19], ...(m > 1.83 ? [[0.5, 0.1], [5, 0.1]] : [])],
    300: () => [[0.03, 19], [0.06, 2.5], [0.08, 0.5], [0.1, 0.1], [0.3, 0.02], [0.7, 0.02], [5, 0.1], [20, 0.5], [100, 2.5], [300, 7.5], [1000, 19]] };

  /* ---------- toy simulation of the signal ---------- */
  const NGEN = 30000; let base = null, kin = null, reachMemo = {}, evMemo = null;
  /* Higgs bosons and the directions of their two scalars; the scalar mass hardly matters here (1-2 GeV against 125) */
  function generate() {
    if (base) return base; base = [];
    const r = A.rng(5), x0 = MH / SQRTS, ymax = -Math.log(x0), lum = y => ((1 - x0 * Math.exp(y)) * (1 - x0 * Math.exp(-y))) ** 8, top = lum(0);
    for (let n = 0; n < NGEN; n++) {
      let y; do y = ymax * (2 * r() - 1); while (r() * top > lum(y));
      if (y < -1) continue;                                                   /* cannot send a scalar above 10 GeV of pT into LHCb */
      const pt = -10 * Math.log((1 - r()) * (1 - r())), h = 2 * Math.PI * r(), mt = Math.sqrt(MH * MH + pt * pt), E = mt * Math.cosh(y), hx = pt * Math.cos(h), hy = pt * Math.sin(h), hz = mt * Math.sinh(y);
      const c = 2 * r() - 1, n = Math.sqrt(1 - c * c), f = 2 * Math.PI * r(), q = MH / 2, a = q * n * Math.cos(f), b = q * n * Math.sin(f), z = q * c, dot = (hx * a + hy * b + hz * z) / MH, k = dot / (E / MH + 1);
      const S = [1, -1].map(g => { const w = (g * k + q) / MH, x = g * a + hx * w, v = g * b + hy * w, u = g * z + hz * w, t = Math.sqrt(x * x + v * v); return { p: [x, v, u], pt: t, P: Math.sqrt(t * t + u * u), eta: Math.asinh(u / t), c: 2 * r() - 1, f: 2 * Math.PI * r() }; });
      if (S[0].pt > 10 && S[0].eta > 1.9 && S[0].eta < 5.1 || S[1].pt > 10 && S[1].eta > 1.9 && S[1].eta < 5.1) base.push(S);
    }
    return base;
  }
  /* the two kaons of a scalar of mass m, as [E,px,py,pz] */
  function kaons(s, m) {
    const q = Math.sqrt(Math.max(0, m * m / 4 - MK * MK)), sn = Math.sqrt(1 - s.c * s.c), u = [q * sn * Math.cos(s.f), q * sn * Math.sin(s.f), q * s.c], P = [Math.hypot(s.P, m), ...s.p];
    return [1, -1].map(g => V.boost([m / 2, g * u[0], g * u[1], g * u[2]], P));
  }
  const SH2 = Math.sinh(2), SH5 = Math.sinh(5);
  /* Positions are written as v = p k, with p the momentum of the scalar and k = c t / m in mm/GeV: k follows an exponential law of mean c tau / m.
     For each scalar: does it pass the cuts on momenta and angles, and the impact parameter of its kaons per unit of k */
  function kinematics(m) {
    if (kin && kin.m === m) return kin;
    const ev = generate(), n = ev.length, ok = new Uint8Array(2 * n), ip = new Float64Array(2 * n), good = [];
    const q = Math.sqrt(Math.max(0, m * m / 4 - MK * MK));
    for (let i = 0; i < n; i++) for (let j = 0; j < 2; j++) {
      const s = ev[i][j]; if (s.pt < 10 || s.eta < 1.9 || s.eta > 5.1) continue;
      /* same boost as in kaons(), written out for speed */
      const [x, y, z] = s.p, sn = q * Math.sqrt(1 - s.c * s.c), a = sn * Math.cos(s.f), b = sn * Math.sin(s.f), c = q * s.c, E = Math.sqrt(s.P * s.P + m * m), d = (x * a + y * b + z * c) / m, k = d / (E / m + 1); let u = Infinity;
      for (let g = 1; g > -2; g -= 2) {
        const w = g * k / m + 0.5, kx = g * a + x * w, ky = g * b + y * w, kz = g * c + z * w, t2 = kx * kx + ky * ky, t = Math.sqrt(t2); if (t < 0.5 || kz < SH2 * t || kz > SH5 * t) { u = 0; break; }
        const l = y * kz - z * ky, o = z * kx - x * kz, e = x * ky - y * kx; u = Math.min(u, Math.sqrt((l * l + o * o + e * e) / (t2 + kz * kz)));
      }
      if (u > 0) { ok[2 * i + j] = 1; ip[2 * i + j] = u; good.push(s.pt); }
    }
    return kin = { m, ev, ok, ip, good, meanPt: good.reduce((a, x) => a + x, 0) / Math.max(1, good.length) };
  }
  const range = (s, ip, band, cut) => [Math.max(band[0] / s.pt, cut / ip), Math.min(band[1] / s.pt, ZMAX / s.p[2])];
  const ranges = (K, name) => { const id = 'r_' + name; if (K[id]) return K[id]; const out = []; K.ev.forEach((S, i) => { const w = S.map((s, j) => { if (!K.ok[2 * i + j]) return null; const k = range(s, K.ip[2 * i + j], BANDS[name], IPCUT); return k[1] > k[0] ? k : null; }); if (w[0] || w[1]) out.push(w); }); return K[id] = out; };
  /* scalars (first) and pairs of scalars (second) that pass, per Higgs boson that decays to SS */
  function efficiency(K, name, ctau) {
    const w = K.m / ctau, P = k => k ? Math.exp(-k[0] * w) - Math.exp(-k[1] * w) : 0; let one = 0, two = 0;
    for (const [a, b] of ranges(K, name)) { const x = P(a), y = P(b); one += x + y; two += x * y; }
    return [one / NGEN, two / NGEN];
  }
  /* cross section times efficiency in fb, for the branching ratio of figure 2 */
  const visible = (K, name, ctau) => efficiency(K, name, ctau).map((e, i) => e * SIGH * BR0 / 100 * NORM[name + (i + 1)]);

  /* ---------- counting ---------- */
  const integral = (tab, a, b) => { let s = 0; const n = 24; for (let i = 0; i < n; i++) s += A.interp(tab, a + (b - a) * (i + 0.5) / n) * (b - a) / n; return s; };
  const TOTAL = { near: integral(SHAPE.near, M0, 1.85) + integral(SHAPE.near, 1.88, M1), far: integral(SHAPE.far, M0, 1.85) + integral(SHAPE.far, 1.88, M1) };
  /* pieces of [a,b] outside the vetoed windows and inside the studied range */
  const allowed = (a, b) => [[M0, 1.85], [1.88, 2]].map(([c, d]) => [Math.max(a, c), Math.min(b, d)]).filter(([c, d]) => d > c);
  const gaussIn = (a, b, m) => 0.5 * (A.erf((b - m) / RES / Math.SQRT2) - A.erf((a - m) / RES / Math.SQRT2));
  const cat = st => st.band + st.many;
  const background = (st, a, b, lumi) => allowed(a, b).reduce((s, [c, d]) => s + integral(SHAPE[st.band], c, d), 0) / TOTAL[st.band] * TABLE[cat(st)][st.iso ? 0 : 1] * lumi / L0;
  const HIDDEN = 0.3;                                                         /* with less of the peak than this outside the skipped window, no number is given */
  const kept = m => allowed(m - HALF, m + HALF).reduce((s, [c, d]) => s + gaussIn(c, d, m), 0);
  const need = (B, z) => (z * z + Math.sqrt(z ** 4 + 4 * z * z * B)) / 2;     /* signal events for S/sqrt(S+B) = z */
  const CT = A.geo(0.01, 1000, 40);
  function reach(st, K) {
    const key = [st.mass, st.band, st.many, st.iso].join(); if (reachMemo.key === key) return reachMemo.v;
    const f = kept(st.mass), i = st.many - 1, vis = CT.map(c => visible(K, st.band, c)[i]);
    const line = L => { const n = need(background(st, st.mass - HALF, st.mass + HALF, L), 2); return CT.map((c, j) => [c, Math.min(1e6, BR0 * n / Math.max(1e-30, vis[j] * L * f))]); };
    return (reachMemo = { key, v: f < HIDDEN ? null : { 15: line(15), 300: line(300) } }).v;
  }

  /* ---------- the event that is drawn: one that passes the selection ---------- */
  const PHI = 1.08;                                                           /* azimuth given to the selected scalar */
  function pickEvent(st, K, seed) {
    const key = [seed, st.mass, st.ctau, st.many, st.band].join('|'); if (evMemo && evMemo.key === key) return evMemo;
    const r = A.rng(7919 * seed + 3), pick = r(), us = [0.25 + 0.6 * r(), 0.25 + 0.6 * r()], other = A.expo(r), both = st.many === '2', band = BANDS[st.band]; let best = 99, list = [];
    K.ev.forEach((S, i) => {
      const o = [0, 1].map(j => K.ok[2 * i + j]); if (both ? !(o[0] && o[1]) : o[0] + o[1] !== 1) return;
      const a = o[0] ? 0 : 1, sel = both ? [0, 1] : [a], w = c => sel.map(j => range(S[j], K.ip[2 * i + j], band, c)); let cut = 0.1, k = w(cut); if (k.some(x => x[1] <= x[0])) { cut = IPCUT; k = w(cut); if (k.some(x => x[1] <= x[0])) return; }
      /* prefer events that are easy to read: published cut on the impact parameter, not too forward, the second scalar clearly outside, kaons opening in the plane of the picture */
      const s = S[a], q = kaons(s, st.mass)[0], n = [-s.p[1] / s.pt, s.p[0] / s.pt], side = Math.abs(q[1] * n[0] + q[2] * n[1]), all = Math.sqrt(Math.max(0, V.p(q) ** 2 - ((q[1] * s.p[0] + q[2] * s.p[1] + q[3] * s.p[2]) / s.P) ** 2));
      const score = (cut < 0.1 ? 4 : 0) + sel.filter(j => S[j].eta > 3.4).length + (!both && (S[1 - a].eta > 1.7 || S[1 - a].eta < 0.4) ? 1 : 0) + (side > 0.5 * all ? 1 : 0);
      if (score < best) { best = score; list = []; } if (score === best) list.push([i, a, k]);
    });
    if (!list.length) return evMemo = { key, S: [] };
    const [i, a, k] = list[Math.floor(pick * list.length)], w = K.m / st.ctau, src = K.ev[i], turn = PHI - Math.atan2(src[a].p[1], src[a].p[0]), c = Math.cos(turn), s = Math.sin(turn), rot = p => [p[0] * c - p[1] * s, p[0] * s + p[1] * c, p[2]];
    /* decay point: exponential law, restricted to the accepted range for the scalars that are selected */
    const inside = ([x, y], u) => { const z = Math.exp(-Math.min(700, (y - x) * w)); return x - Math.log(1 - u * (1 - z)) / w; };
    const S = [a, 1 - a].map((j, n) => {
      const sel = both || n === 0, q = src[j], kk = sel ? inside(k[both ? j : 0], us[n]) : other / w, p = rot(q.p), v = p.map(x => x * kk / 10), L = Math.hypot(...v), sp = A.LIGHT * q.P / Math.hypot(q.P, K.m), ks = kaons(q, K.m).map((e, g) => ({ q: g ? -1 : 1, E: V.p(e), p: rot(e.slice(1)), v: A.LIGHT * V.p(e) / e[0] }));
      const dot = ks[0].p.reduce((x, y, m) => x + y * ks[1].p[m], 0) / ks[0].E / ks[1].E;
      return { sel, p, P: q.P, pt: q.pt, eta: q.eta, dir: p.map(x => x / q.P), v, L, rho: q.pt * kk, sp, t: L / sp, ks, open: Math.acos(Math.min(1, dot)), ip: sel ? K.ip[2 * i + j] * kk : 0 };
    });
    return evMemo = { key, seed, S };
  }

  function compute(st, { rng, seed }) {
    const m = st.mass, L = +st.lumi, K = kinematics(m), i = st.many - 1, vis = visible(K, st.band, st.ctau)[i] * st.br / BR0, f = kept(m), r = rng(1);
    const S = vis * L * f, B = background(st, m - HALF, m + HALF, L), z = S > 0 ? S / Math.sqrt(S + B) : 0;
    const bins = []; for (let j = 0; j < 100; j++) { const a = 1 + j / 100, b = a + 0.01, sig = vis * L * allowed(a, b).reduce((s, [c, d]) => s + gaussIn(c, d, m), 0), bkg = background(st, a, b, L); bins.push({ a, b, c: a + 0.005, sig, bkg, n: A.poisson(sig + bkg, r) }); }
    /* decay radius of the scalars whose kaons are inside LHCb, before the cut on the impact parameter */
    const w = m / st.ctau, edges = A.lin(0, 30, 60), some = K.good.filter((_, j) => j % 3 === 0), surv = x => { let s = 0; for (const pt of some) s += Math.exp(-x * w / pt); return s / some.length; };
    const at = edges.map(surv), radius = at.slice(1).map((x, j) => at[j] - x), part = { early: 1 - surv(6), near: surv(6) - surv(10), wall: surv(10) - surv(14), far: surv(14) - surv(25), late: surv(25) };
    return { S, B, z, f, bins, edges, radius, part, eff: vis / (SIGH * st.br / 100), mean: K.meanPt * st.ctau / m, reach: reach(st, K), ev: pickEvent(st, K, seed) };
  }

  /* ---------- text helpers ---------- */
  const mm = x => x >= 1e6 ? A.sig(x / 1e6, 2) + ' km' : x >= 1000 ? A.sig(x / 1000, 2) + ' m' : x >= 100 ? A.sig(x / 10, 2) + ' cm' : x >= 0.1 ? A.sig(x, 2) + ' mm' : A.sig(x * 1000, 2) + ' µm';
  const pct = x => x <= 0 || x < 1e-5 ? '< ' + A.num(0.001, 3) + '%' : x > 0.995 ? '> 99%' : A.sig(100 * x, 2) + '%';
  const count = x => x < 0.01 ? '< ' + A.num(0.01) : x < 10 ? A.sig(x, 2) : A.sig(x, 3);
  const brText = v => A.sig(v, 2) + '%';

  /* ---------- lead panel: the event ---------- */
  const N = A.NAVY, LILAC = '#d9ccf5', ZW = 1000, RW = 470, Z_CAL = 1340, T_END = 50, LEFT = 0.8;
  /* the story in seconds: a pause; the decays near the collision; the camera backs away while the kaons cross LHCb; a pause; back to the vertex */
  const PH = [0.3, 4.4, 3, 0.8, 1.6, 0.4].reduce((a, x) => [...a, a[a.length - 1] + x], [0]), S_END = PH[6];
  const ease = x => { x = A.clamp(x, 0, 1); return x * x * (3 - 2 * x); };
  let geo = null;
  function layout(ev) {
    if (geo && geo.key === ev.key) return geo;
    const paths = ev.S.map(s => s.ks.map(k => { const u = k.p.map(x => x / k.E), far = Z_CAL - s.v[2], fits = k.p[2] > 0 && far > 0 && Math.abs(u[0] / u[2]) < 0.3 && Math.abs(u[1] / u[2]) < 0.25; return fits ? A.detector.lhcbPath(k.p, k.q, s.v, Z_CAL) : [s.v, s.v.map((x, i) => x + 300 * u[i])]; }));
    const sel = ev.S.filter(s => s.sel), zv = Math.max(...sel.map(s => s.v[2])), rv = Math.max(...sel.map(s => s.rho / 10)), h = Math.max(1.05 * zv, 3.2 * rv, 6), r = A.rng(9000 + ev.seed);
    const soft = Array.from({ length: 32 }, (_, i) => { const back = i % 7 === 6, eta = 1.9 + 3 * r(), pt = 0.25 + 0.6 * A.expo(r), f = 2 * Math.PI * r(), p = [pt * Math.cos(f), pt * Math.sin(f), pt * Math.sinh(eta)]; return back ? [[0, 0, 0], p.map(x => -x / p[2] * 34)] : A.detector.lhcbPath(p, r() < 0.5 ? 1 : -1, [0, 0, 0], p[2] > 8 ? Z_CAL : 300); });
    /* close-up: the first scalar, drawn along its own flight; sideways distances are stretched so that the two kaons separate */
    const a = ev.S[0], stretch = +(0.55 / a.open).toPrecision(1), hp = 9;
    return geo = { key: ev.key, paths, soft, h, tA: 1.95 * h / A.LIGHT, stretch, hp, pairM: a.v.map((x, i) => x + a.dir[i] * 0.55 * hp) };
  }
  const labTime = (G, s) => s < PH[1] ? 0 : s < PH[2] ? G.tA * (s - PH[1]) / (PH[2] - PH[1]) : s < PH[3] ? G.tA * (T_END / G.tA) ** ((s - PH[2]) / (PH[3] - PH[2])) : T_END;
  const blend = (a, b, s, i) => a * (b / a) ** ease((s - PH[i]) / (PH[i + 1] - PH[i]));
  const follow = (G, s) => s < PH[2] ? G.h : s < PH[4] ? blend(G.h, ZW, s, 2) : blend(ZW, G.h, s, 4);
  const along = h => [0, 0, LEFT * h];

  const CAMS = [['follow', T('Follow the kaons', 'Seguir os kaóns')], ['vertex', T('Vertex region', 'Rexión do vértice')], ['pair', T('Kaon pair, stretched', 'Par de kaóns, estirado')], ['whole', T('Whole LHCb', 'LHCb enteiro')]];
  function drawEvent(host, st, m) {
    const ev = m.ev; if (!ev.S.length) return; const G = layout(ev);
    if (!host._cam) { host.innerHTML = `<div></div><div class="v3bar v3views"><span class="seg" style="flex-wrap:wrap" role="group">${CAMS.map(c => `<button type="button" data-cam="${c[0]}"></button>`).join('')}</span></div>`; host._cam = { box: host.firstChild, b: [...host.querySelectorAll('[data-cam]')] }; }
    const cam = host._cam, box = cam.box; if (cam.key !== ev.key) Object.assign(cam, { key: ev.key, mode: 'follow', z: null, F: null, pair: false });
    const V3 = () => box._view, half = s => ({ follow: follow(G, s), vertex: G.h, pair: G.hp, whole: ZW })[cam.mode];
    /* middle of the picture for a half width h. In 'free' mode (the zoom buttons) the picture closes in on the decay vertex */
    const middle = h => { if (cam.pair) return G.pairM; if (cam.mode !== 'free' || h >= G.h) return along(h); const w = (h / G.h) ** 1.4, M = along(G.h); return ev.S[0].v.map((x, i) => x + (M[i] - x) * w); };
    const c0 = along(ZW);
    A.view3d(box, { key: ev.key, Z: ZW, R: RW, center: c0, zoomMax: 8000, tMax: S_END, dur: S_END, yaw: -0.36, pitch: 0.2,
      /* the engine puts the middle at c0 + (focus - c0)(1 - 1/zoom): return the focus that gives the middle wanted */
      get focus() { const z = V3() ? V3().zoom : 1, w = 1 - 1 / z; return w < 1e-6 ? c0 : middle(ZW / z).map((x, i) => c0[i] + (x - c0[i]) / w); },
      label: T('Animated decay of a Higgs boson to two long-lived scalars, each to two kaons, in LHCb', 'Animación da desintegración dun bosón de Higgs en dous escalares de vida longa, cada un en dous kaóns, en LHCb'),
      draw(g, s) { const h = ZW / g.zoom; (cam.pair ? paintPair : paintEvent)(g, labTime(G, s), ev, G, h, middle(h), st); },
      onTime(s) {
        const v = V3(); if (cam.z != null && cam.mode !== 'free' && Math.abs(v.zoom / cam.z - 1) > 1e-9) cam.mode = 'free';
        const h = half(s); if (h) { const z = ZW / h, jump = Math.abs(v.zoom / z - 1); v.zoom = cam.z = z; if (jump > 1e-9 && (!v.playing || jump > 0.2)) { v.frame(); return; } } else if (cam.z !== v.zoom) { cam.z = v.zoom; v.frame(); return; }
        const t = labTime(G, s); v.out.textContent = A.num(t, t < 10 ? 2 : 0) + ' ns'; v.zout.textContent = '×' + A.num(+v.zoom.toPrecision(2), 0);
        cam.b.forEach((b, i) => { b.setAttribute('aria-pressed', b.dataset.cam === cam.mode); b.textContent = A.t(CAMS[i][1]); });
      } });
    cam.b.forEach(b => { b.onclick = () => { const v = V3(); cam.mode = b.dataset.cam; cam.pair = cam.mode === 'pair'; if (cam.mode === 'follow' && v.t >= S_END) { v.t = 0; v.playing = true; } cam.z = v.zoom; v.frame(); if (v.playing) v.run(); }; });
  }
  /* what both views share: a path cut to a window around the picture, in short steps (the perspective of the engine is only smooth there) */
  const cutter = (za, zb, h) => pts => { const out = []; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], dz = b[2] - a[2]; let f0 = 0, f1 = 1; if (Math.abs(dz) > 1e-9) { const u = (za - a[2]) / dz, w = (zb - a[2]) / dz; f0 = Math.max(0, Math.min(u, w)); f1 = Math.min(1, Math.max(u, w)); } else if (a[2] < za || a[2] > zb) continue; if (f0 >= f1) continue; const n = Math.abs(dz) * (f1 - f0) > 0.1 * h ? 12 : 2; for (let j = 0; j <= n; j++) { const f = f0 + (f1 - f0) * j / n; out.push([0, 1, 2].map(q => a[q] + f * (b[q] - a[q]))); } } return out; };
  const gone = (pts, d) => { if (d <= 0) return null; const out = [pts[0]]; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], L = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]); if (d < L) { out.push(a.map((x, j) => x + d / L * (b[j] - x))); return out; } out.push(b); d -= L; } return out; };

  function paintEvent(g, t, ev, G, h, M, st) {
    const za = M[2] - 3 * h, zb = M[2] + 4 * h, cut = cutter(za, zb, h), O = [0, 0, 0], near = h < 70, seen = z => z > za && z < zb;
    const line = (p, c, w) => { const q = cut(p); if (q.length > 1) g.line(q, c, w); }, dot = (p, r, c, a) => { if (seen(p[2])) g.dot(p, r, c, a); };
    A.detector.lhcb({ zoom: g.zoom, small: g.small, line, rect: (z, x, y, c, w) => { if (seen(z)) g.rect(z, x, y, c, w); }, label: (p, s, w) => { if (A.t(s) !== 'VELO' && !(g.small && p[2] > 1000)) g.label(p, s, w); } }, { muon: true });
    /* the accepted bands of decay radius, in the plane of the selected scalar and on the opposite side */
    if (near) for (const [name, [a, b]] of Object.entries(BANDS)) {
      const on = name === st.band, u = [Math.cos(PHI), Math.sin(PHI)], z1 = Math.min(ZMAX / 10, zb);
      for (const s of [1, -1]) g.poly([[a, 0], [b, 0], [b, z1], [a, z1]].map(([x, z]) => [s * u[0] * x / 10, s * u[1] * x / 10, z]), on ? N.photon : N.det, on ? 0.2 : 0.12);
      for (const x of [a, b]) for (const z of [0, z1]) g.ring(x / 10, z, on ? N.photon : N.det, { alpha: on ? 0.55 : 0.35 });
    }
    for (const p of G.soft) { const q = gone(p, t * A.LIGHT); if (q) line(q, N.track, { width: 1, alpha: 0.4 }); }
    dot(O, near ? 4.5 : 3.5, N.flash);
    ev.S.forEach((s, i) => {
      const q = gone([O, s.v], t * s.sp); if (q) { line(q, N.sector, { width: 2.4, dash: [7, 6], alpha: s.sel ? 1 : 0.75 }); if (t < s.t) dot(q[1], 4, N.sector); }
      if (t < s.t) return;
      s.ks.forEach((k, j) => { const w = gone(G.paths[i][j], (t - s.t) * k.v); if (!w) return; line(w, N.signal, { width: 2.2, alpha: s.sel ? 1 : 0.5 }); const e = w[w.length - 1]; if (s.sel && e !== G.paths[i][j][G.paths[i][j].length - 1]) dot(e, 3.2, N.signal);
        if (s.sel) for (const [a, b] of [G.paths[i][j]]) for (let n = 0; n < 26; n++) { const z = -30 + 4.2 * n, f = (z - a[2]) / (b[2] - a[2]); if (z <= a[2] || z > e[2]) continue; const x = a[0] + f * (b[0] - a[0]), y = a[1] + f * (b[1] - a[1]); if (Math.abs(x) > 0.5 && Math.abs(x) < 4 && Math.abs(y) < 4) dot([x, y, z], near ? 2 : 1.2, N.hit); } });
      if (near) dot(s.v, 5, s.sel ? '#ffffff' : N.signal, s.sel ? 1 : 0.6);
    });
    /* labels */
    if (near) {
      if (h > 3) g.label(O, T('collision: h → SS', 'colisión: h → SS'), { dy: -16, dx: -14, align: 'right' });
      if (h > 4 && h < 40) { const u = [Math.cos(PHI), Math.sin(PHI)], z = Math.min(M[2] + 0.55 * h, ZMAX / 10 - 1); for (const [a, b] of Object.values(BANDS)) g.label([-u[0] * (a + b) / 20, -u[1] * (a + b) / 20, z], g.small ? `${a}–${b} mm` : T(`${a} to ${b} mm from the beam`, `de ${a} a ${b} mm do feixe`), { dy: 4, size: 12.5, color: '#f1dba6', align: 'left' }); }
      ev.S.forEach((s, i) => {
        const up = s.v[1] >= 0;
        if (t < s.t) { if (t > 0.05 * G.tA) g.label(s.v.map(x => x * t / s.t), 'S', { dy: up ? -12 : 22, color: LILAC, size: 15 }); return; }
        if (s.sel) g.label(s.v, g.small ? `S → K⁺K⁻, ${mm(s.rho)}` : T(`S → K⁺K⁻, ${mm(s.rho)} from the beam`, `S → K⁺K⁻, a ${mm(s.rho)} do feixe`), { dy: up ? -16 : 28, dx: g.small ? 0 : -10, align: g.small ? 'center' : 'right', color: '#fff', size: 14.5 });
        else if (!g.small || t > G.tA * 0.9) g.label(s.dir.map(x => x * 2.4 * h / 10 / Math.hypot(s.dir[0], s.dir[1])), s.eta < 1.9 || s.eta > 5 ? T('the other S misses LHCb', 'o outro S non entra en LHCb') : s.v[2] > 100 ? T('the other S decays too far', 'o outro S desintégrase lonxe de máis') : T('the other S is not selected', 'o outro S non pasa a selección'), { dy: up ? -12 : 4, dx: up ? -8 : 16, align: up ? 'right' : 'left', color: LILAC });
      });
    } else if (h > 500 && t > 20) ev.S.forEach((s, i) => { if (!s.sel) return; const e = G.paths[i][0][G.paths[i][0].length - 1]; g.label(e, `K⁺K⁻ ${A.sig(s.P, 2)} GeV`, { dy: s.v[1] > 0 ? -14 : 26, color: '#fff', size: 14.5 }); });
  }
  /* close-up of the selected scalar: along its flight in true scale, sideways stretched */
  function paintPair(g, t, ev, G, h) {
    const s = ev.S[0], K = G.stretch, X = p => { const d = p.map((x, i) => x - s.v[i]), a = d.reduce((x, y, i) => x + y * s.dir[i], 0); return p.map((x, i) => s.v[i] + s.dir[i] * a + K * (d[i] - s.dir[i] * a)); };
    const at = z => s.v.map((x, i) => x + s.dir[i] * (z - s.v[2]) / s.dir[2]), far = 4 * h;
    const first = []; for (let n = 0; n < 26; n++) { const z = -30 + 4.2 * n, p = at(z); if (Math.abs(z - s.v[2]) > far) continue; const w = 0.36 * G.hp; g.line([[p[0], p[1] - w, z], [p[0], p[1] + w, z]], N.det, { width: 1, alpha: 0.55 }); if (z > s.v[2] + 0.4) first.push(z); }
    const a0 = Math.max(0, 1 - far / s.L), q = gone([[0, 0, 0], s.v], t * s.sp); if (q) { const e = q[1], b = s.v.map(x => x * a0); if (e[2] > b[2]) g.line([b, e], N.sector, { width: 2.6, dash: [7, 6] }); if (t < s.t) g.dot(e, 4.5, N.sector); }
    if (t < s.t) { g.label(s.v, T('decay point', 'punto de desintegración'), { dy: -14 }); g.dot(s.v, 3, N.det, 0.8); }
    else {
      s.ks.forEach((k, j) => { const e = G.paths[0][j], d = Math.min(far, (t - s.t) * k.v), u = k.p.map(x => x / k.E), end = s.v.map((x, i) => x + d * u[i]); g.line([X(s.v), X(end)], N.signal, { width: 2.6 }); for (const z of first) { const f = (z - s.v[2]) / u[2]; if (f < d) g.dot(X(s.v.map((x, i) => x + f * u[i])), 3, N.hit); }
        const lp = X(s.v.map((x, i) => x + Math.min(d, 0.95 * h) * u[i])), up = X(s.v.map((x, i) => x + s.ks[1 - j].p[i] / s.ks[1 - j].E * h))[1] < X(s.v.map((x, i) => x + h * u[i]))[1]; if (d > 0.3 * h) g.label(lp, `${j ? 'K⁻' : 'K⁺'} ${A.sig(k.E, 2)} GeV`, { dy: up ? -16 : 28, color: '#fff', size: 14.5 }); });
      g.dot(s.v, 5, '#ffffff'); g.label(s.v, T('S decays', 'S desintégrase'), { dy: -18, dx: -8, align: 'right', color: LILAC });
      const z = first[Math.min(1, first.length - 1)]; if (z && !g.small && (t - s.t) * A.LIGHT > (z - s.v[2]) * 1.02) { const p = at(z); g.label([p[0], p[1] - 0.36 * G.hp, z], T(`${mm((z - s.v[2]) / s.dir[2] * s.open * 10)} apart here`, `separados ${mm((z - s.v[2]) / s.dir[2] * s.open * 10)} aquí`), { dy: 20 }); }
    }
    g.ctx.setTransform(1, 0, 0, 1, 0, 0); const c = g.ctx, d = g.dpr; c.globalAlpha = 1; c.fillStyle = N.soft; c.font = `${13.5 * d}px Jost, "Segoe UI", Arial, sans-serif`; c.fillText(A.t(T(`Sideways distances ×${A.num(K, 0)}. True angle between the kaons: ${A.sig(s.open * 180 / Math.PI, 2)}°`, `Distancias laterais ×${A.num(K, 0)}. Ángulo real entre os kaóns: ${A.sig(s.open * 180 / Math.PI, 2)}°`)), 14 * d, 24 * d, g.W - 28 * d);
  }

  /* ---------- decay radius ---------- */
  function drawRadius(host, st, m) {
    const max = Math.max(...m.radius, 1e-9) * 200, y = m.radius.map(x => x * 200), b = BANDS[st.band];     /* % per mm (bins of 0.5 mm) */
    const P = A.plot(host, { x: { min: 0, max: 30, ticks: [0, 6, 10, 14, 20, 25, 30], label: T('Decay radius (mm)', 'Radio de desintegración (mm)') }, y: { min: 0, max: max * 1.22, label: T('Decays per mm (%)', 'Desintegracións por mm (%)') }, height: 330, pad: { l: max < 0.03 ? 76 : 62 }, label: T('Distribution of the distance from the beam where S decays', 'Distribución da distancia ao feixe á que se desintegra S') });
    P.vband(10, 14, C.sand);
    const part = (lo, hi) => y.map((v, i) => m.edges[i] >= lo - 1e-9 && m.edges[i] < hi - 1e-9 ? v : 0), in1 = part(...BANDS.near), in2 = part(...BANDS.far);
    P.hist(m.edges, y.map((v, i) => in1[i] || in2[i] ? 0 : v), C.sector, { opacity: 0.22 }).hist(m.edges, st.band === 'near' ? in2 : in1, C.sector, { opacity: 0.5 }).hist(m.edges, st.band === 'near' ? in1 : in2, C.sector, { opacity: 0.95 });
    for (const v of [6, 10, 14, 25]) P.vline(v, { width: 1 });
    P.text(8, null, pct(m.part.near), { anchor: 'middle', py: P.pad.t + 16, weight: st.band === 'near' ? 600 : null }).text(19.5, null, pct(m.part.far), { anchor: 'middle', py: P.pad.t + 16, weight: st.band === 'far' ? 600 : null }).text(12, null, T('material', 'material'), { anchor: 'middle', py: P.pad.t + 34, size: 13 });
    P.hover(x => { const i = Math.min(59, Math.floor(x * 2)); return [`${A.num(m.edges[i], 1)}–${A.num(m.edges[i + 1], 1)} mm`, `${A.t(T('Decays here', 'Desintegracións aquí'))}: ${pct(m.radius[i])}`, x >= b[0] && x < b[1] ? A.t(T('Inside the band you chose', 'Dentro da banda escollida')) : x >= 10 && x < 14 ? A.t(T('Detector material: not used', 'Material do detector: non se usa')) : '']; });
  }

  /* ---------- mass spectrum ---------- */
  function drawMass(host, st, m) {
    const edges = A.lin(1, 2, 100), top = Math.max(...m.bins.map(b => Math.max(b.sig + b.bkg, b.n + Math.sqrt(b.n))), 1), [u, ut] = top < 1e4 ? [1, ''] : top < 1e7 ? [1e3, '10^{3} '] : [1e6, '10^{6} '];
    const what = st.many === '1' ? T(`${ut ? ut + 'p' : 'P'}airs / 10 MeV`, `${ut ? ut + 'p' : 'P'}ares / 10 MeV`) : T('Events with two S / 10 MeV', 'Sucesos con dous S / 10 MeV');
    const P = A.plot(host, { x: { min: 1, max: 2, ticks: [1, 1.2, 1.4, 1.6, 1.8, 2], label: T('K⁺K⁻ mass (GeV)', 'Masa invariante K⁺K⁻ (GeV)') }, y: { min: 0, max: top * 1.22 / u, label: what }, height: 330, label: T('Simulated spectrum of the kaon pair mass', 'Espectro simulado da masa do par de kaóns') });
    for (const [a, b] of VETO) P.vband(Math.max(1, a), b, C.stone);
    P.hist(edges, m.bins.map(b => b.bkg / u), C.bkg, { opacity: 0.32 }).hist(edges, m.bins.map(b => b.sig / u), C.signal, { base: m.bins.map(b => b.bkg / u), opacity: 0.8 });
    P.points(m.bins.filter(b => b.n > 0).map(b => [b.c, b.n / u]), { errors: false, r: 2.2 });
    let d = ''; for (const b of m.bins) if (b.n > 0) { const e = Math.sqrt(b.n); d += `M${P.x(b.c).toFixed(1)} ${P.y((b.n - e) / u).toFixed(1)}V${P.y((b.n + e) / u).toFixed(1)}`; } const e = document.createElementNS('http://www.w3.org/2000/svg', 'path'); e.setAttribute('d', d); e.setAttribute('stroke', C.ink); P.body.append(e);
    for (const [a, b, n] of VETO) P.text((Math.max(1, a) + b) / 2, null, n, { anchor: 'middle', py: P.pad.t + 34, size: 13 });
    P.stamp(T('Simulated', 'Simulado')).hover(x => { const b = m.bins[Math.min(99, Math.floor((x - 1) * 100))]; if (!allowed(b.a + 1e-6, b.b - 1e-6).length) return [`${A.num(b.c, 3)} GeV`, A.t(T('Skipped: known particles peak here', 'Excluído: aquí hai picos de partículas coñecidas'))]; return [`${A.num(b.c, 3)} GeV`, `${A.t(T('Data', 'Datos'))}: ${A.num(b.n, 0)}`, `${A.t(T('Expected background', 'Fondo esperado'))}: ${count(b.bkg)}`, `${A.t(T('Expected signal', 'Sinal esperado'))}: ${count(b.sig)}`]; });
  }

  /* ---------- reach ---------- */
  function drawPlane(host, st, m) {
    const w = host.clientWidth < 480, P = A.plot(host, { x: { min: 0.01, max: 1000, log: true, label: T('Mean decay length cτ (mm)', 'Lonxitude media de desintegración cτ (mm)') }, y: { min: 0.008, max: 40, log: true, ticks: [0.01, 0.1, 1, 10], label: T('Higgs bosons that decay to SS (%)', 'Bosóns de Higgs que van a SS (%)') }, height: w ? 400 : 440, pad: { r: 24 }, label: T('Reach in lifetime and branching ratio', 'Alcance en vida media e fracción de desintegración') });
    P.region([[0.01, 19], [1000, 19], [1000, 40], [0.01, 40]], C.excl);
    if (m.reach) {
      const L = m.reach[st.lumi]; P.area(L, C.signal, { base: 40, opacity: 0.1 });
      P.line(m.reach[15], C.ink, { width: st.lumi === '15' ? 2.6 : 1.6, dash: '7 4' }).line(m.reach[300], C.ink, { width: st.lumi === '300' ? 2.6 : 1.6 });
    } else P.text(3, 0.05, T('This mass is skipped (D⁰)', 'Esta masa exclúese (D⁰)'), { anchor: 'middle' });
    if (st.many === '1' && st.iso) for (const k of [15, 300]) for (const [x, y] of PUBLISHED[k](st.mass)) { const c = document.createElementNS('http://www.w3.org/2000/svg', 'circle'); for (const [n, v] of Object.entries({ cx: P.x(x), cy: P.y(y), r: 4, fill: k === 300 ? C.ink : '#fff', stroke: C.ink, 'stroke-width': 1.6 })) c.setAttribute(n, v); P.top.append(c); }
    P.hline(2.5, { color: C.muted }).text(0.0115, 2.5, w ? T('2.5%', '2,5%') : T('2.5%: HL-LHC projection, invisible decays', '2,5%: proxección do HL-LHC, desintegracións invisibles'), { dy: 17, size: 13 });
    P.text(w ? 3 : 0.0115, 19, w ? T('> 19%: excluded', '> 19%: excluído') : T('above 19%: excluded by searches for invisible Higgs decays', 'máis do 19%: excluído polas procuras de desintegracións invisibles do Higgs'), { anchor: w ? 'middle' : 'start', dy: -7, size: 13 });
    P.marker(st.ctau, st.br).onPick((x, y) => A.set({ ctau: +x.toPrecision(3), br: +y.toPrecision(3) }));
    P.hover((x, y) => { const o = [`cτ = ${mm(x)}`, `${A.t(T('Higgs bosons to SS', 'Bosóns de Higgs a SS'))}: ${A.sig(y, 2)}%`]; if (m.reach) for (const k of [15, 300]) { const v = A.interp(m.reach[k], x, { logx: true, logy: true }); o.push(`${k} fb^{−1}: ${v > 100 ? A.t(T('out of reach', 'fóra do alcance')) : A.t(T('needs ', 'fai falta ')) + A.sig(v, 2) + '%'}`); } return o; });
  }

  const verdict = (st, m) => m.f < HIDDEN ? T('hidden by the D⁰ veto', 'oculto polo veto do D⁰') : m.B < 0.1 && m.S >= 3 ? T('almost no background: a few events would stand out', 'case sen fondo: uns poucos sucesos xa destacarían') : m.z >= 5 ? T('a clear signal (5 or more)', 'un sinal claro (5 ou máis)') : m.z >= 3 ? T('a strong hint', 'un indicio forte') : m.z >= 2 ? T('enough to exclude it, not to discover it', 'abondo para excluílo, non para descubrilo') : m.S < 3 ? T('too few signal events', 'moi poucos sucesos de sinal') : T('lost in the background', 'perdido no fondo');

  A.register({
    id: 'displaced-kaons',
    tab: T('Long-lived scalars', 'Escalares de vida longa'), tag: T('LHCb · displaced kaon pairs', 'LHCb · pares de kaóns desprazados'),
    title: T('Long-lived particles that decay to two kaons', 'Partículas de vida longa que se desintegran en dous kaóns'),
    blurb: T('Suppose the Higgs boson sometimes decays to two light particles that fly a few millimetres before they decay. The usual search looks for messy sprays of many hadrons. But a particle of 1 to 2 GeV can end as just two kaons, and LHCb can identify them, find the point where they were born and measure their mass.',
      'Supón que o bosón de Higgs se desintegra ás veces en dúas partículas lixeiras que voan uns milímetros antes de desintegrarse. A procura habitual busca chorros con moitos hadróns. Pero unha partícula de 1 a 2 GeV pode acabar en só dous kaóns, e LHCb sabe identificalos, atopar o punto onde naceron e medir a súa masa.'),
    work: { en: 'I was first author of the 2020 study that proposed this search at LHCb.', gl: 'fun o primeiro autor do estudo de 2020 que propuxo esta procura en LHCb.' },
    presets: [
      { label: T('A clear peak', 'Un pico claro'), set: {} },
      { label: T('Two at once', 'Dous á vez'), set: { many: '2', br: 2.5 } },
      { label: T('Closer to the beam', 'Máis preto do feixe'), set: { band: 'near' } },
      { label: T('Rare, 300 fb^{−1}', 'Raro, 300 fb^{−1}'), set: { br: 0.05, lumi: '300', mass: 1.9 } },
      { label: T('Flies too far', 'Voa de máis'), set: { ctau: 300, br: 5 } }],
    params: [
      { id: 'mass', label: T('Mass of S', 'Masa do S'), unit: 'GeV', min: M0, max: M1, value: 1.5, step: 0.01, fmt: v => A.num(v, 2) + ' GeV' },
      { id: 'ctau', label: T('Mean decay length cτ', 'Vida media, cτ'), min: 0.01, max: 1000, value: 1, log: true, fmt: mm, hint: T('Mean lifetime times the speed of light. In the detector S flies much farther, because it moves very fast.', 'Vida media multiplicada pola velocidade da luz. No detector o S voa moito máis lonxe, porque vai moi rápido.') },
      { id: 'br', label: T('Higgs bosons that decay to SS', 'Bosóns de Higgs que van a SS'), min: 0.01, max: 19, value: 1, log: true, fmt: brText },
      { id: 'many', type: 'choice', label: T('Ask for', 'Pedir'), value: '1', options: [{ value: '1', label: T('one S', 'un S') }, { value: '2', label: T('both S', 'os dous S') }] },
      { id: 'band', type: 'choice', label: T('Decay radius', 'Radio de desintegración'), value: 'far', options: [{ value: 'near', label: '6–10 mm' }, { value: 'far', label: '14–25 mm' }] },
      { id: 'lumi', type: 'choice', label: T('Integrated luminosity', 'Luminosidade integrada'), value: '15', options: [{ value: '15', label: '15 fb^{−1}' }, { value: '300', label: '300 fb^{−1}' }] },
      { id: 'iso', type: 'check', label: T('Ask for isolated kaons', 'Pedir kaóns illados'), value: true, hint: T('No other displaced tracks close by. Most of the background has them. The signal is assumed not to change.', 'Sen outras trazas desprazadas preto. A maior parte do fondo tenas. Suponse que o sinal non cambia.') }],
    compute,
    readouts(st, m) {
      const gone = m.f < HIDDEN;
      return [
        { label: T('Mean distance from the beam', 'Distancia media ao feixe'), value: mm(m.mean), note: T('where S decays, if its kaons enter LHCb', 'onde se desintegra o S, se os seus kaóns entran en LHCb') },
        { label: T('Decay in the chosen band', 'Desintegracións na banda escollida'), value: pct(m.part[st.band]), note: T(`${BANDS[st.band].join(' to ')} mm from the beam`, `de ${BANDS[st.band].join(' a ')} mm do feixe`) },
        { label: T('Expected signal', 'Sinal esperado'), value: gone ? '–' : count(m.S), note: T(`${pct(m.eff)} of the h → SS decays pass all cuts`, `${pct(m.eff)} das desintegracións h → SS pasa todos os cortes`) },
        { label: T('Expected background', 'Fondo esperado'), value: gone ? '–' : count(m.B), note: T('within ±25 MeV of the peak', 'a ±25 MeV do pico') },
        { label: T('Significance', 'Significancia'), value: gone ? '–' : count(m.z), note: verdict(st, m), hot: true }];
    },
    panels: [
      { title: T('Two kaons from a point away from the collision', 'Dous kaóns dun punto afastado da colisión'), span: 'full',
        caption: T('A simulated event that passes the selection, with its true angles, distances and times. Each S moves so fast that its two kaons leave almost on top of each other. The buttons below take you to the vertex, or open the pair by stretching it sideways.', 'Un suceso simulado que pasa a selección, cos ángulos, as distancias e os tempos reais. Cada S vai tan rápido que os seus dous kaóns saen case superpostos. Os botóns de abaixo lévante ao vértice, ou abren o par estirándoo de lado.'),
        key: [{ color: N.sector, type: 'dash', label: T('Long-lived particle S (invisible)', 'Partícula de vida longa S (invisible)') }, { color: N.signal, type: 'line', label: T('Kaons', 'Kaóns') }, { color: N.track, type: 'line', label: T('Other particles', 'Outras partículas') }, { color: N.photon, label: T('Chosen decay radius', 'Radio de desintegración escollido') }],
        draw: drawEvent },
      { title: T('Where S decays', 'Onde se desintegra o S'), span: 'half',
        caption: T('Distance from the beam. Close to it, decays of ordinary B and D mesons dominate. Between 10 and 14 mm there is detector material, where collisions imitate a decay.', 'Distancia ao feixe. Preto del dominan as desintegracións de mesóns B e D ordinarios. Entre 10 e 14 mm hai material do detector, onde os choques imitan unha desintegración.'),
        key: (st, m) => [{ color: C.sector, label: T('Chosen band', 'Banda escollida') }, { color: '#ad9ccb', label: T('The other band', 'A outra banda') }, { color: C.sand, label: T('Material', 'Material') }, { color: '#ffffff;border:1px solid #c3ccd1', label: T(`Beyond 25 mm: ${pct(m.part.late)}`, `Máis alá de 25 mm: ${pct(m.part.late)}`) }],
        draw: drawRadius },
      { title: T('The mass of the kaon pair', 'A masa do par de kaóns'), span: 'half',
        caption: T('LHCb would measure this mass to about 7 MeV, so S makes a narrow peak. Random pairs give a broad background.', 'LHCb mediría esta masa cunha precisión duns 7 MeV, así que o S dá un pico estreito. Os pares ao chou dan un fondo ancho.'),
        key: [{ color: C.ink, type: 'dot', label: T('Simulated data', 'Datos simulados') }, { color: '#bfdeec', label: T('Background', 'Fondo') }, { color: C.signal, label: T('Signal', 'Sinal') }, { color: C.stone, label: T('Skipped', 'Excluído') }],
        draw: drawMass },
      { title: T('What could be seen: lifetime against branching ratio', 'Que se podería ver: vida media fronte a fracción de desintegración'), span: 'full',
        caption: T('Click or drag to move the point. Above a curve, the significance is larger than 2 for the mass, number of S and radius you chose. If S decays too early it is lost among ordinary particles; if it lives too long it leaves before it decays.', 'Preme ou arrastra para mover o punto. Por riba dunha curva, a significancia é maior ca 2 para a masa, o número de S e o radio escollidos. Se o S se desintegra moi cedo, pérdese entre partículas ordinarias; se vive moito, marcha antes de desintegrarse.'),
        key: st => [{ color: C.ink, type: 'dash', label: T('This model, 15 fb^{−1}', 'Este modelo, 15 fb^{−1}') }, { color: C.ink, type: 'line', label: T('This model, 300 fb^{−1}', 'Este modelo, 300 fb^{−1}') }, ...(st.many === '1' && st.iso ? [{ color: C.ink, type: 'dot', label: T('Published reach for one S, read off the figures (hollow: 15 fb^{−1}; solid: 300)', 'Alcance publicado para un S, lido das figuras (ocos: 15 fb^{−1}; cheos: 300)') }] : []), { color: C.excl, label: T('Excluded when the study was written', 'Excluído cando se escribiu o estudo') }, { color: C.signal, type: 'dot', label: T('Your point', 'O teu punto') }],
        draw: drawPlane }],
    physics: {
      en: `<p><b>What it is.</b> S is a hypothetical light particle with no charge. The Higgs boson makes two of them at once. S lives long enough to travel before it decays, and at 1 to 2 GeV it is so light that it can end as exactly two hadrons, for example K<sup>+</sup>K<sup>−</sup>.</p>
<p><b>Why it might exist.</b> Many theories add particles that barely feel the known forces. The Higgs boson is a natural bridge to them, and a feeble coupling means a long life.</p>
<p><b>How far it flies.</b> The mean distance from the beam depends on the transverse momentum p<sub>T</sub> and the mass m of S:</p>
<p class="eq">⟨ρ⟩ = (p<sub>T</sub>/m) cτ</p>
<p>S takes half of the Higgs energy, so p<sub>T</sub>/m is large, typically 30. The two kaons are very close together: their angle is roughly</p>
<p class="eq">θ ≈ 2√(m² − 4m<sub>K</sub>²)/p</p>
<p><b>How to find it.</b> The study asks for two identified kaons with 2 &lt; η &lt; 5 and p<sub>T</sub> above 500 MeV. They must miss the collision point, while S itself points back to it with p<sub>T</sub> above 10 GeV. The decay must happen 6 to 10 or 14 to 25 mm from the beam. Isolation removes most of the background, which comes mainly from b quarks. Masses near the φ and the D<sup>0</sup> are skipped.</p>
<p>Asking for both S, with equal masses and a combined mass above 100 GeV, leaves almost no background, but most Higgs bosons send only one S into LHCb.</p>
<p><b>What is computed.</b> The browser simulates Higgs bosons and their decays, applies the cuts on angles, momenta and distances, and counts how many pass for each lifetime. The number of signal events is</p>
<p class="eq">N<sub>sig</sub> = σ(h) × BR(h→SS) × efficiency × luminosity</p>
<p>with σ(h) = 62 pb at 14 TeV. The background, and the overall scale of the efficiency, come from the paper. The significance is, as in the paper,</p>
<p class="eq">N<sub>sig</sub>/√(N<sub>sig</sub> + N<sub>bkg</sub>)</p>
<p>counted within ±25 MeV of the peak. A value of 2 is about enough to exclude the signal, and 5 to claim a discovery.</p>
<p>All S are assumed to decay to K<sup>+</sup>K<sup>−</sup>. In the models discussed in the paper about a third do. The signal then drops by that factor for one S, and by its square for both.</p>`,
      gl: `<p><b>Que é.</b> O S é unha partícula lixeira hipotética, sen carga. O bosón de Higgs produciría dúas á vez. O S vive o suficiente para percorrer certa distancia antes de desintegrarse e, con 1 a 2 GeV, é tan lixeiro que pode acabar en exactamente dous hadróns, por exemplo K<sup>+</sup>K<sup>−</sup>.</p>
<p><b>Por que podería existir.</b> Moitas teorías engaden partículas que apenas senten as forzas coñecidas. O bosón de Higgs é unha ponte natural cara a elas, e un acoplamento feble significa unha vida longa.</p>
<p><b>Ata onde voa.</b> A distancia media ao feixe depende do momento transversal p<sub>T</sub> e da masa m do S:</p>
<p class="eq">⟨ρ⟩ = (p<sub>T</sub>/m) cτ</p>
<p>O S leva a metade da enerxía do Higgs, así que p<sub>T</sub>/m é grande, tipicamente 30. Os dous kaóns van moi xuntos: o ángulo entre eles é, aproximadamente,</p>
<p class="eq">θ ≈ 2√(m² − 4m<sub>K</sub>²)/p</p>
<p><b>Como atopalo.</b> O estudo pide dous kaóns identificados con 2 &lt; η &lt; 5 e p<sub>T</sub> superior a 500 MeV. Non poden apuntar ao punto de colisión, pero o S si, e cun p<sub>T</sub> superior a 10 GeV. A desintegración ten que ocorrer a entre 6 e 10 ou entre 14 e 25 mm do feixe. O illamento elimina a maior parte do fondo, que vén sobre todo de quarks b. As masas próximas ao φ e ao D<sup>0</sup> exclúense.</p>
<p>Se se piden os dous S, con masas iguais e unha masa conxunta superior a 100 GeV, case non queda fondo, pero a maioría dos bosóns de Higgs só envían un S cara a LHCb.</p>
<p><b>Que se calcula.</b> O navegador simula bosóns de Higgs e as súas desintegracións, aplica os cortes en ángulos, momentos e distancias, e conta cantos pasan para cada vida media. O número de sucesos de sinal é</p>
<p class="eq">N<sub>sig</sub> = σ(h) × BR(h→SS) × eficiencia × luminosidade</p>
<p>con σ(h) = 62 pb a 14 TeV. O fondo e a escala global da eficiencia veñen do artigo. A significancia é, coma no artigo,</p>
<p class="eq">N<sub>sig</sub>/√(N<sub>sig</sub> + N<sub>bkg</sub>)</p>
<p>e cóntase a ±25 MeV do pico. Con 2 abonda, máis ou menos, para excluír o sinal; para anunciar un descubrimento fan falta 5.</p>
<p>Suponse que todos os S se desintegran en K<sup>+</sup>K<sup>−</sup>. Nos modelos que trata o artigo faino arredor dun terzo. O sinal redúcese entón nese factor para un S, e no seu cadrado para os dous.</p>` },
    caveat: T('This is a simplified model of a sensitivity study, not an official LHCb result, and no data are shown. The background and the published reach were read off the figures and table of the paper by eye. The simulation gives the shape of the signal in lifetime and mass; its size is scaled by a factor between 0.3 and 1.2, one for each choice of radius and number of S, to match the peak published for a mass of 1.2 GeV. The study asks each kaon to miss the collision by 0.1 mm. The model uses 0.05 mm, because with 0.1 it loses nearly all the events with both S at 6 to 10 mm, which the published figure keeps. The Higgs momentum follows simple curves, not a full simulation. For both S at 14 to 25 mm the paper only gives upper limits on the background, and those are used. Detection, kaon identification and trigger are taken as perfect, and the K_{S} and Λ vetoes are not applied. In the event display the magnet is a single sideways kick, and the event is chosen because it passes the selection: most do not.',
      'Isto é un modelo simplificado dun estudo de sensibilidade, non un resultado oficial de LHCb, e non se mostran datos reais. O fondo e o alcance publicado están lidos a ollo das figuras e da táboa do artigo. A simulación dá a forma do sinal segundo a vida media e a masa; o seu tamaño axústase cun factor entre 0,3 e 1,2, un para cada radio e número de S, para que coincida co máximo publicado para unha masa de 1,2 GeV. O estudo pide que cada kaón pase a máis de 0,1 mm da colisión. O modelo usa 0,05 mm, porque con 0,1 perde case todos os sucesos cos dous S entre 6 e 10 mm, que a figura publicada si conserva. O momento do Higgs segue curvas sinxelas, non unha simulación completa. Para os dous S entre 14 e 25 mm o artigo só dá límites superiores do fondo, e son os que se usan. A detección, a identificación de kaóns e o trigger tómanse como perfectos, e non se aplican os vetos do K_{S} e do Λ. No suceso animado o imán é un único empuxón lateral, e o suceso escóllese porque pasa a selección: a maioría non a pasa.'),
    refs: [{ text: T('X. Cid Vidal, Y. Tsai, J. Zurita, Exclusive displaced hadronic signatures in the LHC forward region, JHEP 01 (2020) 115', 'X. Cid Vidal, Y. Tsai, J. Zurita, Exclusive displaced hadronic signatures in the LHC forward region, JHEP 01 (2020) 115'), url: 'https://arxiv.org/abs/1910.05225' }]
  });
  /* for numerical tests in node only */
  if (typeof module !== 'undefined') module.exports = { compute, kinematics, efficiency, visible, background, PUBLISHED, FIG2, NORM, TOTAL, SIGH, reach, IPCUT };
})();
