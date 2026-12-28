/* A light axion-like particle (ALP) made with a top quark pair, decaying in flight to an electron and a positron.
   Efficiencies, limits and background: Alimena et al., arXiv:2610.38932 (generator-level study). Everything else is a toy simulation described in `physics`. */
(function () {
  'use strict';
  const A = window.Applets, C = A.C, N = A.NAVY, V = A.v4, LIGHT = A.LIGHT; /* cm/ns */
  const T = (en, gl) => ({ en, gl });

  /* ---------- published numbers ---------- */
  const MASS = [0.017, 0.1, 0.2, 0.3, 0.5, 1, 2, 5, 7, 10], CTAU = [0.1, 1, 10, 100, 1000]; /* GeV, mm */
  /* total signal efficiency in %, Table 3 (rows: mass, columns: c tau) */
  const EFF = [[14.738, 3.137, 0.337, 0.038, 0.013], [20.642, 11.517, 2.037, 0.210, 0.027], [20.977, 15.849, 3.701, 0.411, 0.046], [20.966, 17.835, 5.208, 1.053, 0.067], [20.759, 19.665, 7.605, 1.027, 0.345],
    [19.455, 20.146, 11.164, 1.845, 0.525], [16.471, 18.067, 13.017, 7.896, 0.311], [13.961, 17.253, 16.340, 10.871, 0.731], [12.747, 17.405, 16.657, 12.277, 1.019], [11.175, 17.146, 17.053, 13.325, 1.344]];
  /* expected 95% CL limit on sigma x B in pb at 500 fb-1, read off Figure 9 */
  const LIM = [[1.8e-3, 7.5e-3, 7.0e-2, 0.60, 1.75], [2.0e-3, 2.2e-3, 1.15e-2, 0.11, 0.85], [2.65e-3, 1.72e-3, 6.3e-3, 0.058, 0.50], [3.3e-3, 1.65e-3, 4.5e-3, 0.0225, 0.33], [5.0e-3, 1.70e-3, 3.2e-3, 0.023, 0.068],
    [1.3e-2, 2.05e-3, 2.25e-3, 0.0125, 0.044], [3.8e-2, 2.9e-3, 2.1e-3, 3.3e-3, 0.077], [1.3e-2, 5.2e-3, 2.0e-3, 2.7e-3, 0.031], [1.07e-2, 7.5e-3, 2.35e-3, 2.6e-3, 0.023], [1.0e-2, 1.25e-2, 2.5e-3, 2.6e-3, 0.017]];
  const WEAKER = { 500: 1, 150: 1.85 };
  /* top pair background after the selection, events per mm at 500 fb-1, read off Figure 7: [from, to, events/mm] */
  const BKG = [[0.5, 2, 9000], [2, 10, 5500], [10, 24, 1200], [24, 31, 300], [31, 70, 62], [70, 110, 13], [110, 800, 3.2]];
  const VETO = [['J/ψ', 3.05, 3.13], ['ψ(2S)', 3.50, 3.86]], vetoAt = m => VETO.find(v => m > v[1] && m < v[2]);
  const TWO_MU = 0.2113, ME = 0.000511, LMIN = 0.5, LMAX = 800, CRYSTAL = 0.0174, LX = MASS.map(Math.log), LY = CTAU.map(Math.log);
  /* logarithm of a table, linear in (log m, log c tau) */
  const table = tab => { const L = tab.map(r => r.map(Math.log)); return (m, c) => { const x = A.clamp(Math.log(m), LX[0], LX[9]), y = A.clamp(Math.log(c), LY[0], LY[4]); let i = 0, j = 0; while (i < 8 && LX[i + 1] < x) i++; while (j < 3 && LY[j + 1] < y) j++; const u = (x - LX[i]) / (LX[i + 1] - LX[i]), v = (y - LY[j]) / (LY[j + 1] - LY[j]); return Math.exp((1 - u) * ((1 - v) * L[i][j] + v * L[i][j + 1]) + u * ((1 - v) * L[i + 1][j] + v * L[i + 1][j + 1])); }; };
  const effAt = table(EFF), limAt = table(LIM);

  /* ---------- toy simulation of the ALP ---------- */
  const PT0 = 40, PTMIN = 20; /* dN/dpT ~ pT exp(-pT/40 GeV) above 20 GeV */
  const drawPt = r => { let p; do p = -PT0 * Math.log((1 - r()) * (1 - r())); while (p < PTMIN); return p; };
  const DR = A.geo(5e-5, 5, 60), LXY = A.geo(LMIN, LMAX, 48);
  let memo = {};
  /* angles and momenta depend on the mass only, so they are kept while the other sliders move */
  function toy(m, seed) {
    const key = m + '|' + seed; if (memo.key === key) return memo;
    const r = A.rng(seed * 1000 + 7), pts = [], dr = [], h = new Array(60).fill(0), cut = m < 1 ? 1 : 8;
    for (let i = 0; i < 3000; i++) {
      const pt = drawPt(r), y = 1.2 * A.gauss(r), f = 2 * Math.PI * r(), mt = Math.hypot(m, pt), [a, b] = V.decay([mt * Math.cosh(y), pt * Math.cos(f), pt * Math.sin(f), mt * Math.sinh(y)], ME, ME, r);
      if (Math.abs(V.eta(a)) > 2.5 || Math.abs(V.eta(b)) > 2.5 || V.pt(a) < cut || V.pt(b) < cut) continue;
      const d = Math.hypot(V.eta(a) - V.eta(b), Math.atan2(a[1] * b[2] - a[2] * b[1], a[1] * b[1] + a[2] * b[2])), k = Math.floor(Math.log(d / DR[0]) / Math.log(DR[60] / DR[0]) * 60);
      pts.push(pt); dr.push(d); if (k >= 0 && k < 60) h[k]++;
    }
    const n = Math.max(1, pts.length); dr.sort((a, b) => a - b);
    return memo = { key, pts, mean: pts.reduce((a, b) => a + b, 0) / n, h: h.map(x => 100 * x / n), med: dr[n >> 1] || 0 };
  }
  /* share of the decays between two distances from the beam line (mm), exact exponential law for every simulated momentum */
  function flights(pts, m, ctau) {
    const n = Math.min(1200, pts.length), S = new Array(LXY.length).fill(0); /* survival at every edge */
    for (let i = 0; i < n; i++) { const w = -m / (pts[i] * ctau); for (let j = 0; j < LXY.length; j++) S[j] += Math.exp(LXY[j] * w); }
    const tot = (S[0] - S[S.length - 1]) || 1; return { shape: LXY.slice(1).map((x, j) => (S[j] - S[j + 1]) / tot), inside: tot / Math.max(1, n) };
  }

  /* ---------- the event in the picture ---------- */
  const RCAL = 129, ZCAL = 290, ROUT = 295, RHO = 100 / (0.299792458 * 3.8); /* cm; radius of curvature = RHO x pT / GeV */
  const unit = p => { const l = Math.hypot(...p); return p.map(x => x / l); };
  /* helix of a charge q in a field of 3.8 T along +z, up to radius R or |z| = ZCAL */
  function helix(p, q, from = [0, 0, 0], R = RCAL, n = 26) {
    const pt = Math.hypot(p[0], p[1]), rho = RHO * pt, f0 = Math.atan2(p[1], p[0]), tz = p[2] / pt;
    const at = s => { const w = q * s / rho; if (Math.abs(w) < 1e-7) return [from[0] + s * Math.cos(f0), from[1] + s * Math.sin(f0), from[2] + s * tz]; return [from[0] + rho / q * (Math.sin(f0) - Math.sin(f0 - w)), from[1] + rho / q * (Math.cos(f0 - w) - Math.cos(f0)), from[2] + s * tz]; };
    const out = s => { const x = at(s); return Math.hypot(x[0], x[1]) > R || Math.abs(x[2]) > ZCAL; };
    const top = Math.min(1.5 * Math.PI * rho, 3 * R); let hi = 0, lo = 0; while (hi < top && !out(hi)) { lo = hi; hi += R / 40; } const hit = hi < top;
    if (hit) for (let i = 0; i < 30; i++) { const c = (lo + hi) / 2; out(c) ? hi = c : lo = c; } else lo = top;
    return { pts: Array.from({ length: n + 1 }, (_, i) => at(lo * (i / n) ** 1.6)), hit };
  }
  const turn = (p, f) => { const c = Math.cos(f), s = Math.sin(f); return [p[0], p[1] * c - p[2] * s, p[1] * s + p[2] * c, p[3]]; };
  const gap = (a, b) => Math.hypot(V.eta(a) - V.eta(b), Math.atan2(a[1] * b[2] - a[2] * b[1], a[1] * b[1] + a[2] * b[2]));
  let tops = {}, evMemo = {};
  /* the top quarks and the ALP direction: independent of the sliders. Picked so that every object is central, energetic and apart from the rest */
  function topEvent(seed) {
    if (tops.seed === seed) return tops;
    const r = A.rng(seed * 7919 + 11), M = 172, MW = 80.4, MB = 4.8, over = (x, a) => Math.max(0, x - a), under = (x, a) => Math.max(0, a - x); let best = null, bs = Infinity;
    for (let i = 0; i < 4000 && bs > 0; i++) {
      const pt = drawPt(r), eta = 0.25 + 0.55 * r(), f = 2 * Math.PI * r(), a = [pt * Math.cosh(eta), pt * Math.cos(f), pt * Math.sin(f), pt * Math.sinh(eta)];
      let s = under(pt, 50) / 20 + over(pt, 110) / 20; if (s >= bs) continue;
      const x = 80 * A.gauss(r), y = 80 * A.gauss(r), top = (px, py, y) => { const mt = Math.hypot(M, px, py); return [mt * Math.cosh(y), px, py, mt * Math.sinh(y)]; };
      const [b1, w1] = V.decay(top(x, y, 0.6 * A.gauss(r)), MB, MW, r), [b2, w2] = V.decay(top(-x - a[1], -y - a[2], 0.6 * A.gauss(r)), MB, MW, r), [mu, nu] = V.decay(w1, 0.10566, 0, r), [j1, j2] = V.decay(w2, 0.3, 0.3, r), all = [b1, b2, j1, j2, mu, nu];
      for (const p of all) s += 2 * over(Math.abs(V.eta(p)), 1.25) + under(V.pt(p), 30) / 15; if (s >= bs) continue;
      for (let k = 0; k < 6; k++) { s += 2 * under(gap(all[k], a), 0.8); for (let l = 0; l < k; l++) s += 2 * under(gap(all[k], all[l]), 0.7); }
      if (s < bs) { bs = s; best = { a, b1, b2, j1, j2, mu, nu }; }
    }
    const R = A.rng(seed * 104729 + 5), rot = (62 + 18 * R()) * Math.PI / 180 - V.phi(best.a), e = {}; for (const k in best) e[k] = turn(best[k], rot);
    /* what is left in the tracker: charged particles with a small momentum across the jet axis */
    const jets = [['b', e.b1], ['b', e.b2], ['j', e.j1], ['j', e.j2]].map(([k, p]) => {
      const w = Array.from({ length: 9 }, () => A.expo(R)), sum = w.reduce((x, y) => x + y, 0), u = unit(p.slice(1)), n1 = unit([-u[1], u[0], 0]), n2 = [u[1] * n1[2] - u[2] * n1[1], u[2] * n1[0] - u[0] * n1[2], u[0] * n1[1] - u[1] * n1[0]];
      const trk = w.map(x => { const q = 0.65 * V.p(p) * x / sum, g1 = 0.35 * A.gauss(R), g2 = 0.35 * A.gauss(R); return [0, 1, 2].map(i => q * u[i] + g1 * n1[i] + g2 * n2[i]); }).filter(q => Math.hypot(q[0], q[1]) > 0.5).map(q => helix(q, R() < 0.5 ? 1 : -1).pts);
      return { k, u, trk, eta: V.eta(p), phi: V.phi(p), pt: V.pt(p) };
    });
    const soft = Array.from({ length: 32 }, () => { const pt = 0.35 + 0.55 * A.expo(R), f = 2 * Math.PI * R(), eta = 4.6 * R() - 2.3; return helix([pt * Math.cos(f), pt * Math.sin(f), pt * Math.sinh(eta)], R() < 0.5 ? 1 : -1).pts; });
    const nu = unit(e.nu.slice(1)), sT = Math.hypot(nu[0], nu[1]);
    return tops = { seed, a: e.a, jets, soft, mu: helix(e.mu.slice(1), R() < 0.5 ? 1 : -1, [0, 0, 0], ROUT).pts, nu: [[0, 0, 0], nu.map(x => x * Math.min(ROUT / sT, 300 / Math.abs(nu[2])))],
      u: 0.25 + 0.4 * R(), cos: 0.7 * R() - 0.35, az: 1.1 * R() - 0.55 };
  }
  /* the same event for the chosen mass and lifetime. u = decay time / mean lifetime does not change with the sliders, so they stretch the same flight */
  function event(m, ctau, seed) {
    const key = [m, ctau, seed].join('|'); if (evMemo.key === key) return evMemo;
    const E = topEvent(seed), p3 = E.a.slice(1), P = [Math.hypot(m, ...p3), ...p3], pt = V.pt(P), k = E.u * ctau / 10 / m, vtx = p3.map(x => x * k), lxy = pt * k, L = Math.hypot(...vtx), v = LIGHT * V.p(P) / P[0], t0 = L / v;
    const n = unit(p3), f = unit([-p3[1], p3[0], 0]), th = [f[1] * n[2] - f[2] * n[1], f[2] * n[0] - f[0] * n[2], f[0] * n[1] - f[1] * n[0]], q = Math.sqrt(m * m / 4 - ME * ME), sn = Math.sqrt(1 - E.cos ** 2);
    const rest = n.map((x, i) => q * (E.cos * x + sn * (Math.sin(E.az) * th[i] - Math.cos(E.az) * f[i]))), pair = [1, -1].map(s => ({ q: s, p: V.boost([m / 2, ...rest.map(x => s * x)], P) }));
    const seen = lxy < RCAL - 1; let sep = null, spot = null;
    if (seen) { for (const e of pair) { const h = helix(e.p.slice(1), e.q, vtx, RCAL, 30); e.pts = h.pts; e.end = h.pts[30]; e.v = LIGHT * V.p(e.p) / e.p[0]; e.t = t0 + e.pts.reduce((s, x, i) => i ? s + Math.hypot(...x.map((c, j) => c - e.pts[i - 1][j])) : 0, 0) / e.v; } const [a, b] = pair.map(e => e.end); sep = Math.hypot(...a.map((x, i) => x - b[i])); spot = a.map((x, i) => (x + b[i]) / 2); }
    const out = n.map(x => x * ROUT / Math.hypot(n[0], n[1]));
    return evMemo = { key, E, P, pt, vtx, lxy, L, v, t0, pair, seen, sep, spot, out, dr: gap(pair[0].p, pair[1].p), cls: 10 * lxy < LMIN ? 'near' : 10 * lxy <= LMAX ? 'ok' : seen ? 'late' : 'far' };
  }

  function compute(st, { seed }) {
    const { mass: m, ctau, xs } = st, lumi = +st.lumi, k = toy(m, 1), f = flights(k.pts, m, ctau), eff = effAt(m, ctau), lim = limAt(m, ctau) * WEAKER[lumi], S = xs * lumi * 1000 * eff / 100;
    return { k, f, eff, lim, S, lumi, scale: lumi / 500, B: BKG.reduce((s, b) => s + (b[1] - b[0]) * b[2], 0) * lumi / 500, veto: vetoAt(m), meanL: k.mean / m * ctau, ev: event(m, ctau, seed) };
  }

  /* ---------- text helpers ---------- */
  const len = cm => { const m = cm / 100; return m < 1 ? (m < 1e-3 ? A.sig(m * 1e6, 2) + '\u00a0µm' : m < 0.01 ? A.sig(m * 1e3, 2) + '\u00a0mm' : A.sig(m * 100, 2) + '\u00a0cm') : m < 1000 ? A.sig(m, 2) + '\u00a0m' : A.sig(m / 1000, 2) + '\u00a0km'; };
  const ct = v => v < 1 ? A.sig(v, 3) + ' mm' : A.si(v / 1000, 'm', 3), gev = v => A.sig(v, 3) + ' GeV', pb = v => A.sig(v, 2) + ' pb', cnt = v => v >= 1000 ? A.num(+v.toPrecision(2), 0) : A.sig(v, 2);

  /* ---------- lead panel ---------- */
  const ZV = 300, RV = 312, HALF = 315, TEND = 14.5, BCOL = '#c99a5b', PH = [0.3, 5.6, 6.1, 8, 9.6], S_END = PH[4];
  const YAW = -0.5, PITCH = 0.26;
  const ease = x => { x = A.clamp(x, 0, 1); return x * x * (3 - 2 * x); };
  const labTime = s => TEND * A.clamp((s - PH[0]) / (PH[1] - PH[0]), 0, 1) ** 1.4;
  const O = [0, 0, 0], MODES = [['follow', T('Follow the ALP', 'Seguir a ALP')], ['whole', T('Whole detector', 'Detector enteiro')], ['vertex', T('Decay point', 'Punto da desintegración')], ['calo', T('At the calorimeter', 'No calorímetro')]];
  function drawEvent(host, st, m) {
    const ev = m.ev, cam = host._cam && host._cam.key === ev.key ? host._cam : (host._cam = { key: ev.key, mode: 'follow', z: null, slot: {} });
    /* where each view looks: zoom z0, middle M0 and the point P that stays in place when zooming in further */
    const zv = ev.seen ? Math.max(1, HALF / (0.85 * ev.L)) : 1, zc = ev.seen ? HALF / Math.max(11, 1.3 * ev.sep) : 1;
    const AIM = { vertex: { z0: zv, M0: ev.seen ? ev.vtx.map(x => 0.8 * x) : O, P: ev.seen ? ev.vtx : O }, calo: { z0: zc, M0: ev.spot || O, P: ev.spot || O } };
    const middle = z => { const a = AIM[cam.aim || 'vertex']; if (z >= a.z0) return a.P.map((p, i) => p + (a.M0[i] - p) * a.z0 / z); const w = (1 - z ** -1.5) / (1 - a.z0 ** -1.5); return a.M0.map(x => x * w); };
    const want = s => cam.mode === 'follow' ? zv ** ease((s - PH[2]) / (PH[3] - PH[2])) : cam.mode === 'whole' ? 1 : cam.mode === 'vertex' ? zv : cam.mode === 'calo' ? zc : null;
    const o = { key: ev.key, Z: host.clientWidth < 560 ? 365 : ZV, R: RV, center: O, zoomMax: 2e5, tMax: S_END, dur: S_END, yaw: YAW, pitch: PITCH,
      /* the engine moves the middle of the picture by (1 - 1/zoom) of the way to `focus`; this gives the focus that puts it where we want */
      get focus() { const z = host._view ? host._view.zoom : 1, w = 1 - 1 / z; return w < 1e-9 ? O : middle(z).map(x => x / w); },
      label: T('Animated event: a top quark pair and an ALP that decays to an electron and a positron in a cylindrical detector', 'Animación dun suceso: un par de quarks top e unha ALP que se desintegra nun electrón e un positrón nun detector cilíndrico'),
      draw(g, s) { paint(g, labTime(s), ev, cam, middle(g.zoom)); },
      onTime(s) {
        const v = host._view;
        if (cam.z != null && cam.mode !== 'free' && Math.abs(v.zoom / cam.z - 1) > 1e-9) { cam.mode = 'free'; cam.z = v.zoom; } /* the visitor used the zoom buttons */
        const z = want(s); if (z && Math.abs(v.zoom / z - 1) > 1e-9) { v.zoom = cam.z = z; v.frame(); return; } cam.z = v.zoom;
        const t = labTime(s); v.out.textContent = A.num(t, 1) + ' ns'; v.zout.textContent = '×' + A.num(+v.zoom.toPrecision(2), 0);
        if (host._cams) host._cams.forEach(b => b.setAttribute('aria-pressed', b.dataset.cam === cam.mode));
      } };
    A.view3d(host, o);
    if (!host._bar) {
      const bar = host._bar = document.createElement('div'); bar.className = 'v3bar v3views'; bar.innerHTML = `<span class="seg" style="flex-wrap:wrap" role="group">${MODES.map(q => `<button type="button" data-cam="${q[0]}"></button>`).join('')}</span>`; host.append(bar); host._cams = [...bar.querySelectorAll('button')];
      const p = host._note = document.createElement('p'); p.style.cssText = 'margin-top:12px;min-height:3.2em'; host.append(p);
    }
    host._bar.firstChild.setAttribute('aria-label', A.t(T('Camera', 'Cámara')));
    host._cams.forEach((b, i) => { b.textContent = A.t(MODES[i][1]); b.hidden = i > 1 && !ev.seen; b.onclick = () => { const v = host._view, k = b.dataset.cam; cam.aim = k === 'calo' ? 'calo' : 'vertex'; cam.mode = k; cam.z = null; [v.yaw, v.pitch] = [YAW, PITCH];
      if (k === 'follow') { v.t = 0; v.playing = true; } else if (i > 1) { v.t = S_END; v.playing = false; }
      if (k === 'calo') { const f = Math.atan2(ev.spot[1], ev.spot[0]), back = Math.cos(f) < 0; v.yaw = (back ? Math.PI : 0) + 0.3; v.pitch = -(back ? Math.PI - f : f) + 0.35; } /* look at the surface from outside */
      v.frame(); if (v.playing) v.run(); }; });
    host._view.frame(); host._note.innerHTML = A.html(story(ev));
  }
  function story(ev) {
    const d = len(ev.lxy);
    if (ev.cls === 'near') return T(`This ALP decays ${d} from the beam line. The study only counts pairs born at least 0.5 mm away, because the collision itself makes many electrons.`, `Esta ALP desintégrase a ${d} da liña do feixe. O estudo só conta pares nados a 0,5 mm ou máis, porque a propia colisión produce moitos electróns.`);
    if (ev.cls === 'ok') return T(`This ALP decays ${d} from the beam line, and the two electrons reach the calorimeter ${len(ev.sep)} apart. The angle between them at birth is ${A.sig(ev.dr, 2)}; the magnetic field then bends them in opposite directions.`, `Esta ALP desintégrase a ${d} da liña do feixe, e os dous electróns chegan ao calorímetro separados ${len(ev.sep)}. O ángulo entre eles ao naceren é ${A.sig(ev.dr, 2)}; despois, o campo magnético cúrvaos en sentidos opostos.`);
    if (ev.cls === 'late') return T(`This ALP decays ${d} from the beam line, beyond the 0.8 m that the study accepts. Little of the tracker is left to follow the two electrons.`, `Esta ALP desintégrase a ${d} da liña do feixe, máis alá dos 0,8 m que acepta o estudo. Queda pouco detector de trazas para seguir os dous electróns.`);
    return T(`This ALP would decay ${d} from the beam line, beyond the tracker. The electron pair is lost, although the top quarks are seen as clearly as before.`, `Esta ALP desintegraríase a ${d} da liña do feixe, fóra do detector de trazas. O par de electróns pérdese, aínda que os quarks top se ven igual de ben.`);
  }

  /* one frame, at laboratory time t (ns). Points in cm */
  function paint(g, t, ev, cam, M) {
    const E = ev.E, c = g.ctx, dpr = g.dpr, h = ZV / g.zoom, lim = 3 * h, placed = [], wide = g.zoom < 2.2, fade = A.clamp(2.2 - g.zoom, 0, 1);
    /* keep the pieces of a path near the picture: far away the perspective of the engine is cut off, and long lines cost time */
    const cut = pts => { const out = []; let now = null; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], d = [0, 1, 2].map(j => b[j] - a[j]), w = [0, 1, 2].map(j => a[j] - M[j]), A2 = d[0] ** 2 + d[1] ** 2 + d[2] ** 2; if (!A2) continue; const B2 = d[0] * w[0] + d[1] * w[1] + d[2] * w[2], D = B2 * B2 - A2 * (w[0] ** 2 + w[1] ** 2 + w[2] ** 2 - lim * lim); if (D <= 0) { now = null; continue; } const q = Math.sqrt(D), f0 = Math.max(0, (-B2 - q) / A2), f1 = Math.min(1, (-B2 + q) / A2); if (f0 >= f1) { now = null; continue; } const n = Math.sqrt(A2) * (f1 - f0) > 0.3 * h ? 8 : 1, at = f => [0, 1, 2].map(j => a[j] + f * d[j]); if (!now || f0 > 0) out.push(now = [at(f0)]); for (let j = 1; j <= n; j++) now.push(at(f0 + (f1 - f0) * j / n)); if (f1 < 1) now = null; } return out; };
    const line = (pts, color, w) => { for (const q of cut(pts)) g.line(q, color, w); };
    const near = p => Math.hypot(p[0] - M[0], p[1] - M[1], p[2] - M[2]) < lim, dot = (p, r, color, a) => { if (near(p)) g.dot(p, r, color, a); };
    const fly = (pts, t0, v, color, w, head) => { let left = (t - t0) * v; if (left <= 0) return; const out = [pts[0]]; let end = true; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], d = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]); if (left < d) { out.push(a.map((x, j) => x + left / d * (b[j] - x))); end = false; break; } out.push(b); left -= d; } line(out, color, w); if (head && !end) dot(out[out.length - 1], head, color); };
    const ring = (r, z, color, w = {}) => line(Array.from({ length: 49 }, (_, i) => [r * Math.cos(i * 0.1309), r * Math.sin(i * 0.1309), z]), color, { width: 1, alpha: 0.5, ...w });
    const tube = (r, z0, z1, color, w = {}) => { ring(r, z0, color, w); ring(r, z1, color, w); for (const a of [0, 1.571, 3.142, 4.712]) line([[r * Math.cos(a), r * Math.sin(a), z0], [r * Math.cos(a), r * Math.sin(a), z1]], color, { width: 1, alpha: (w.alpha || 0.5) * 0.7 }); };
    A.detector.barrel({ zoom: g.zoom, small: g.small, line, ring, tube, label() {} }, { labels: false });
    for (const p of E.soft) fly(p, 0, LIGHT, N.track, { width: 1, alpha: 0.38 });
    /* jets: a faint cone, charged particles, and energy left outside the tracker */
    for (const j of E.jets) {
      const color = j.k === 'b' ? BCOL : N.hadron, tj = RCAL * Math.cosh(j.eta) / LIGHT;
      if (fade > 0) { const r = Math.min(1, t / tj), rim = Array.from({ length: 15 }, (_, i) => { const a = i / 14 * 2 * Math.PI, ph = j.phi + 0.2 * Math.cos(a), et = j.eta + 0.2 * Math.sin(a); return [RCAL * r * Math.cos(ph), RCAL * r * Math.sin(ph), RCAL * r * Math.sinh(et)]; }); if (r > 0.02) for (let i = 0; i < 14; i++) g.poly([O, rim[i], rim[i + 1]], color, 0.07 * fade); }
      for (const p of j.trk) fly(p, 0, LIGHT, color, { width: 1.4, alpha: 0.9 }, 1.8);
      const up = ease((t - 1.1 * tj) / 1.2) * 13 * Math.sqrt(j.pt / 1.5); if (up > 1 && fade > 0) for (const [a, b] of [[0.09, 0], [0, 0.09]]) g.poly([[142, -1], [142, 1], [142 + up, 1], [142 + up, -1]].map(([r, s]) => [r * Math.cos(j.phi + s * a), r * Math.sin(j.phi + s * a), r * Math.sinh(j.eta + s * b)]), color, 0.6 * fade);
    }
    fly(E.mu, 0, LIGHT, N.muon, { width: 2.4 }, 3.2);
    fly(E.nu, 0, LIGHT, N.hadron, { width: 1.8, dash: [4, 6], alpha: 0.9 });
    /* the ALP and its electrons */
    const grid = ev.seen && g.zoom > 5 && near(ev.spot) ? crystals(g, t, ev) : null;
    fly([O, ev.lxy > ROUT ? ev.out : ev.vtx], 0, ev.v, N.signal, { width: 2.8, dash: [8, 6] }, 4);
    if (ev.seen) for (const e of ev.pair) {
      fly(e.pts, ev.t0, e.v, N.signal, { width: 2.8 }, 3.4);
      if (t > e.t) { const u = unit([e.end[0], e.end[1], 0]), r = RCAL + 22 * ease((t - e.t) / 0.6); line([e.end, [u[0] * r, u[1] * r, e.end[2] * r / RCAL]], N.signal, { width: 4, alpha: 0.75 }); }
    }
    if (t < 1) dot(O, 6 + 14 * (1 - t), N.flash, 0.8 * (1 - 0.6 * t)); dot(O, 3.8, '#ffffff');
    const born = t >= ev.t0 && ev.lxy < ROUT; if (born) { const a = (t - ev.t0) / 0.8; if (a < 1) dot(ev.vtx, 5 + 12 * (1 - a), N.flash, 0.7 * (1 - a)); dot(ev.vtx, 5.4, '#ffffff'); dot(ev.vtx, 3.9, N.signal); }

    /* labels: each takes the first free place around its point and keeps it while it stays free */
    const font = `400 ${13.5 * dpr}px Jost, "Segoe UI", Arial, sans-serif`, th = 17 * dpr; placed.push([0, g.H - 40 * dpr, 130 * dpr, g.H]);
    const tag = (id, p, txt, color = '#eef3f6') => {
      if (!near(p)) return; const [ax, ay] = g.project(p); if (ax < 0 || ax > g.W || ay < 0 || ay > g.H) return;
      const s = A.t(txt); c.font = font; const tw = c.measureText(s).width; let best = null, bc = Infinity, i = 0;
      for (const r of [11, 24, 40, 60]) for (const [ux, uy] of [[0, -1], [0, 1], [1, 0], [-1, 0], [0.6, -0.8], [-0.6, -0.8], [0.6, 0.8], [-0.6, 0.8]]) {
        const x = ax + ux * r * dpr - (ux > 0.1 ? 0 : ux < -0.1 ? tw : tw / 2), y = ay + uy * r * dpr - (uy < -0.1 ? th : uy > 0.1 ? 0 : th / 2), b = [x, y, x + tw, y + th], me = i++;
        if (x < 6 * dpr || b[2] > g.W - 6 * dpr || y < 4 * dpr || b[3] > g.H - 6 * dpr) continue; let q = r * 0.3 + me % 8 * 0.4 - (cam.slot[id] === me ? 8 : 0);
        for (const w of placed) { const ox = Math.min(b[2], w[2]) - Math.max(x, w[0]) + 6 * dpr, oy = Math.min(b[3], w[3]) - Math.max(y, w[1]) + 2 * dpr; if (ox > 0 && oy > 0) q += 60 + ox / dpr; }
        if (q < bc) { bc = q; best = { b, me }; }
      }
      if (!best || bc > 55 && id[0] === '-') return; cam.slot[id] = best.me; placed.push(best.b); g.label(p, s, { dx: (best.b[0] - ax) / dpr, dy: (best.b[1] + th * 0.78 - ay) / dpr, align: 'left', color });
    };
    const d = len(ev.lxy), polar = (r, q) => [r * Math.cos(q.phi), r * Math.sin(q.phi), r * Math.sinh(q.eta)];
    if (!wide && near(O)) { const [x, y] = g.project(O); placed.push([x - 6 * dpr, y - 6 * dpr, x + 6 * dpr, y + 6 * dpr]); }
    if (ev.lxy > ROUT) { if (t > 0.8 * Math.hypot(...ev.out) / LIGHT) tag('alp', ev.out.map(x => 0.8 * x), g.small ? `ALP → ${d}` : T(`ALP: decays ${d} away`, `ALP: desintégrase a ${d}`)); else if (t > 1) tag('alp', ev.out.map(x => 0.3 * x), 'ALP'); }
    else if (born) tag('alp', wide && ev.seen ? (t > ev.pair[0].t ? ev.spot.map(x => 1.17 * x) : ev.pair[0].pts[0].map((x, i) => x + (ev.spot[i] - x) * A.clamp((t - ev.t0) / (ev.pair[0].t - ev.t0), 0, 1))) : ev.vtx, g.small ? `ALP → e⁺e⁻, ${d}` : T(`ALP → e⁺e⁻, ${d} from the beam`, `ALP → e⁺e⁻, a ${d} do feixe`));
    else if (t > 0.25) tag('alp', ev.vtx.map(x => x * 0.6 * Math.min(1, t / ev.t0)), 'ALP');
    if (ev.seen && t > ev.pair[0].t && (g.zoom > 5 && near(ev.spot) || ev.sep > 0.12 * h)) for (const e of ev.pair) tag('e' + e.q, e.end, e.q > 0 ? 'e⁺' : 'e⁻');
    if (wide) {
      if (t > 7) { E.jets.forEach((j, i) => tag('j' + i, polar(142 + 9 * Math.sqrt(j.pt / 1.5), j), j.k === 'b' ? T('b jet', 'jet b') : 'jet')); }
      if (t > 8) { tag('mu', E.mu[E.mu.length - 1].map(x => 0.93 * x), T('lepton (µ)', 'leptón (µ)')); tag('nu', E.nu[1].map(x => 0.93 * x), g.small ? 'ν' : T('neutrino, not seen', 'neutrino, non se ve')); }
      if (!g.small) { tag('-t', [0, -110, 0], T('tracker', 'detector de trazas'), N.soft); tag('-e', [0, -140, -290], 'ECAL', N.soft); tag('-h', [0, -290, -300], 'HCAL', N.soft); }
      if (t < 1.2) tag('pv', O, T('Collision', 'Colisión'));
    } else tag('pv', O, g.small ? T('Collision', 'Colisión') : T('Collision: the top quarks decay here', 'Colisión: os quarks top desintégranse aquí'));
    if (grid && h < 60) tag('-c', grid, g.small ? T('squares: 2.2 cm', 'cadros: 2,2 cm') : T('each square: one crystal, 2.2 cm', 'cada cadro: un cristal, 2,2 cm'), N.soft);
  }
  /* the inner face of the calorimeter around the pair, in cells of 0.0174 x 0.0174 */
  function crystals(g, t, ev) {
    const phi = p => Math.atan2(p[1], p[0]), eta = p => Math.asinh(p[2] / RCAL), cell = e => [Math.floor(phi(e.end) / CRYSTAL), Math.floor(eta(e.end) / CRYSTAL)], q = ev.pair.map(cell), at = (f, e) => [RCAL * Math.cos(f * CRYSTAL), RCAL * Math.sin(f * CRYSTAL), RCAL * Math.sinh(e * CRYSTAL)];
    const box = i => { const a = Math.min(q[0][i], q[1][i]) - 3, b = Math.max(q[0][i], q[1][i]) + 4; return b - a > 40 ? null : [a, b]; }, F = box(0), H = box(1); if (!F || !H) return;
    for (let f = F[0]; f <= F[1]; f++) g.line([at(f, H[0]), at(f, H[1])], N.calo, { width: 1, alpha: 0.6 });
    for (let e = H[0]; e <= H[1]; e++) g.line(Array.from({ length: 7 }, (_, i) => at(F[0] + (F[1] - F[0]) * i / 6, e)), N.calo, { width: 1, alpha: 0.6 });
    ev.pair.forEach((e, i) => { if (t > e.t) { const [f, n] = q[i]; g.poly([at(f, n), at(f + 1, n), at(f + 1, n + 1), at(f, n + 1)], N.signal, 0.45); } });
    const low = [[F[0], H[0]], [F[0], H[1]], [F[1], H[0]], [F[1], H[1]]].map(q => at(...q)); return low.reduce((a, b) => g.project(b)[1] > g.project(a)[1] ? b : a);
  }

  /* ---------- plots ---------- */
  function drawAngle(host, st, m) {
    const top = Math.max(...m.k.h) * 1.42, typ = 2 * st.mass / m.k.mean, near = Math.abs(Math.log(typ / CRYSTAL)) < 2.6;
    const P = A.plot(host, { height: 320, x: { min: 5e-5, max: 5, log: true, ticks: [1e-4, 1e-3, 1e-2, 0.1, 1], label: T('Angle between the electrons ΔR', 'Ángulo entre os electróns ΔR') }, y: { min: 0, max: top, label: T('Simulated pairs (%)', 'Pares simulados (%)') }, label: T('Angle between the two electrons in the toy simulation', 'Ángulo entre os dous electróns na simulación') });
    P.hist(DR, m.k.h, C.signal, { opacity: 0.8 });
    P.vline(CRYSTAL, { color: C.ink, dash: '5 4', text: T('one crystal', 'un cristal'), side: typ > CRYSTAL ? 'left' : 'right', dy: 20 });
    P.vline(typ, { color: C.signal, dash: null, width: 2, text: '2m_{a}/⟨p_{T}⟩', side: typ > CRYSTAL ? 'right' : typ < 3e-4 ? 'right' : 'left', dy: near ? 42 : 20 });
    P.stamp(T('Simulated', 'Simulado')).hover(x => { const i = Math.floor(Math.log(x / DR[0]) / Math.log(DR[60] / DR[0]) * 60); return i < 0 || i > 59 ? null : [`ΔR = ${A.sig(x, 2)}`, `${A.num(m.k.h[i], 1)}% ${A.t(T('of the pairs', 'dos pares'))}`]; });
  }
  function drawFlight(host, st, m) {
    const sig = m.f.shape.map((x, i) => x * m.S / (LXY[i + 1] - LXY[i])), Y0 = 1e-3;
    const P = A.plot(host, { height: 320, x: { min: LMIN, max: 2000, log: true, ticks: [1, 10, 100, 1000], label: T('Distance from the beam line l_{xy} (mm)', 'Distancia á liña do feixe l_{xy} (mm)') }, y: { min: Y0, max: 1e5, log: true, ticks: [1e-2, 1, 100, 1e4], label: T('Events per mm', 'Sucesos por mm') }, label: T('Signal and background against the distance from the beam line', 'Sinal e fondo fronte á distancia á liña do feixe') });
    P.vband(LMAX, 2000, C.stone).vline(LMAX, { color: C.muted, dash: '4 4' }); // the study stops at 0.8 m
    P.hist([...BKG.map(b => b[0]), LMAX], BKG.map(b => b[2] * m.scale), C.bkg, { opacity: 0.45 }).hist(LXY, sig, C.signal, { opacity: 0.8 });
    const seenS = Math.max(...sig) > Y0; if (!seenS) P.text(20, 0.01, T('signal too small to show', 'sinal demasiado pequeno'), { anchor: 'middle' });
    P.text(0.62, 9000 * m.scale, T('b and c hadrons', 'hadróns b e c'), { dy: -9 }).text(760, 3.2 * m.scale, P.W < 330 ? T('strange', 'estraños') : T('strange hadrons', 'hadróns estraños'), { anchor: 'end', dy: -28 });
    P.text(LMAX, null, T('Simulated signal', 'Sinal simulado'), { anchor: 'end', dx: -6, py: P.pad.t + 14, color: C.muted, size: 13 }).hover(x => { if (x > LMAX) return [`${A.sig(x, 2)} mm`, A.t(T('outside the search', 'fóra da procura'))]; const b = BKG.find(b => x >= b[0] && x < b[1]) || BKG[6], i = A.clamp(LXY.findIndex(e => e > x) - 1, 0, sig.length - 1); return [`${A.sig(x, 2)} mm`, `${A.t(T('signal', 'sinal'))}: ${A.sig(sig[i], 2)} / mm`, `${A.t(T('background', 'fondo'))}: ${A.sig(b[2] * m.scale, 2)} / mm`]; });
  }
  /* limit on a fine grid, once: contours and reachable region */
  const GX = [...new Set([...A.geo(MASS[0], MASS[9], 90), ...MASS])].sort((a, b) => a - b), GY = A.geo(CTAU[0], CTAU[4], 80), GRID = GX.map(x => GY.map(y => Math.log(limAt(x, y))));
  /* corners and crossings of a level inside one cell of the grid, going round it: [[x, y, isCrossing], ...] (limit below the level) */
  const cell = (i, j, L) => { const q = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]], out = []; q.forEach((a, k) => { const b = q[(k + 1) % 4], u = GRID[a[0]][a[1]] - L, v = GRID[b[0]][b[1]] - L; if (u <= 0) out.push([GX[a[0]], GY[a[1]], false]); if (u <= 0 !== v <= 0) { const f = u / (u - v), g = (x, y) => Math.exp(Math.log(x) + f * Math.log(y / x)); out.push([g(GX[a[0]], GX[b[0]]), g(GY[a[1]], GY[b[1]]), true]); } }); return out; };
  const cells = (level, fn) => { const L = Math.log(level); for (let i = 0; i < GX.length - 1; i++) for (let j = 0; j < GY.length - 1; j++) { const c = cell(i, j, L); if (c.length) fn(c, i, j); } };
  const put = (P, d, at) => { const e = document.createElementNS('http://www.w3.org/2000/svg', 'path'); e.setAttribute('d', d); for (const k in at) e.setAttribute(k, at[k]); P.body.append(e); };
  function drawMap(host, st, m) {
    const small = host.clientWidth < 480, k = WEAKER[m.lumi];
    const P = A.plot(host, { height: small ? 380 : 430, pad: { r: 20 }, x: { min: MASS[0], max: MASS[9], log: true, ticks: small ? [0.02, 0.1, 0.5, 2, 10] : [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10], label: T('ALP mass m_{a} (GeV)', 'Masa da ALP m_{a} (GeV)') }, y: { min: 0.1, max: 1000, log: true, ticks: [0.1, 1, 10, 100, 1000], label: T('Decay length cτ (mm)', 'Lonxitude de desintegración cτ (mm)') }, label: T('Expected reach against ALP mass and decay length', 'Alcance esperado segundo a masa e a lonxitude de desintegración da ALP') });
    const at = q => P.x(q[0]).toFixed(1) + ' ' + P.y(q[1]).toFixed(1); let d = ''; cells(st.xs / k, c => { d += 'M' + c.map(at).join('L') + 'Z'; }); put(P, d, { fill: C.signal, 'fill-opacity': 0.24, stroke: 'none' });
    for (const [n, a, b] of VETO) P.vband(a, b, '#c9d1d6');
    for (const lv of [2e-3, 5e-3, 1e-2, 0.1]) {
      let d = '', best = null; cells(lv / k, c => { const e = c.filter(q => q[2]); for (let i = 0; i + 1 < e.length; i += 2) d += `M${at(e[i])}L${at(e[i + 1])}`; if (e.length) { const w = Math.abs(Math.log(e[0][0] / 0.62)) - 0.02 * Math.log(e[0][1]); if (e[0][1] < 850 && e[0][1] > 0.7 && (!best || w < best.w)) best = { w, p: e[0] }; } });
      put(P, d, { fill: 'none', stroke: C.ink, 'stroke-width': 1.5, 'stroke-opacity': 0.75, 'stroke-linecap': 'round' });
      if (best) P.text(best.p[0], best.p[1], A.num(lv, 3) + ' pb', { anchor: 'middle', dy: 4.5, size: 13 });
    }
    P.vline(TWO_MU, { color: C.bkg, dash: '6 4', width: 2, text: '2m_{µ}', side: 'left' });
    VETO.forEach(([n, a, b], i) => P.text(i ? b : a, null, n, { anchor: i ? 'start' : 'end', dx: i ? 4 : -4, py: P.H - P.pad.b - 10, size: 13 }));
    P.marker(st.mass, st.ctau).onPick((x, y) => A.set({ mass: +x.toPrecision(3), ctau: +y.toPrecision(3) }));
    P.hover((x, y) => [`${gev(x)}, cτ = ${ct(+y.toPrecision(2))}`, vetoAt(x) ? A.t(T('mass removed: ', 'masa excluída do estudo: ')) + vetoAt(x)[0] : `${A.t(T('expected limit', 'límite esperado'))}: ${pb(limAt(x, y) * k)}`, `${A.t(T('efficiency', 'eficiencia'))}: ${A.sig(effAt(x, y), 2)}%`]);
  }

  /* ---------- registration ---------- */
  A.register({
    id: 'top-alp',
    tab: T('ALPs with top quarks', 'ALPs con quarks top'),
    tag: T('LHC · an electron pair far away', 'LHC · dous electróns lonxe da colisión'),
    title: T('A light particle hiding behind two top quarks', 'Unha partícula lixeira agochada tras dous quarks top'),
    blurb: T('An axion-like particle (ALP) that prefers heavy quarks would often be made together with top quarks. The top quarks make the collision easy to recognise. The ALP flies away unseen and turns into an electron and a positron, almost parallel, at some distance from the collision.', 'Unha partícula de tipo axión (ALP) que prefira os quarks pesados nacería a miúdo xunto a quarks top. Os quarks top fan que a colisión sexa doada de recoñecer. A ALP afástase sen ser vista e convértese nun electrón e un positrón, case paralelos, a certa distancia da colisión.'),
    work: { en: 'I am a coauthor of the 2026 study this applet is based on.', gl: 'son coautor do estudo de 2026 no que se basea este applet.' },
    toyLabel: T('Another event', 'Outro suceso'),
    presets: [
      { label: T('Below two muons', 'Por debaixo de dous muóns'), set: {} },
      { label: T('One GeV, one centimetre', 'Un GeV, un centímetro'), set: { mass: 1, ctau: 10 } },
      { label: T('Heavy and slow', 'Pesada e lenta'), set: { mass: 10, ctau: 10 } },
      { label: T('Too long-lived', 'Vive demasiado'), set: { mass: 0.05, ctau: 1000 } }
    ],
    params: [
      { id: 'mass', label: T('ALP mass m_{a}', 'Masa da ALP m_{a}'), min: 0.017, max: 10, value: 0.1, log: true, fmt: gev, hint: T('Below 0.211 GeV it is too light to give two muons.', 'Por debaixo de 0,211 GeV é demasiado lixeira para dar dous muóns.') },
      { id: 'ctau', label: T('Decay length cτ', 'Vida media, cτ'), min: 0.1, max: 1000, value: 0.2, log: true, fmt: ct, hint: T('Mean lifetime times the speed of light. The real flight is much longer, because the ALP is fast.', 'Vida media pola velocidade da luz. O voo real é moito máis longo, porque a ALP vai moi rápido.') },
      { id: 'xs', label: T('Production rate σ×B', 'Taxa de produción σ×B'), min: 1e-3, max: 0.1, value: 0.03, log: true, fmt: pb, hint: T('Cross section for a top pair with an ALP, times the share of ALPs that give e^{+}e^{−}.', 'Sección eficaz para un par de tops cunha ALP, pola fracción de ALPs que dan e^{+}e^{−}.') },
      { id: 'lumi', type: 'choice', label: T('Amount of data', 'Cantidade de datos'), value: '500', options: [{ value: '150', label: '150 fb^{−1}' }, { value: '500', label: '500 fb^{−1}' }] }
    ],
    compute,
    readouts(st, m) {
      const out = st.xs > m.lim, x = m.k.med / CRYSTAL;
      return [
        { label: T('Average flight', 'Voo medio'), value: len(m.meanL / 10), note: T('away from the beam, toy simulation', 'na dirección transversal ao feixe, na simulación') },
        { label: T('Angle between electrons', 'Ángulo entre electróns'), value: 'ΔR = ' + A.sig(m.k.med, 2), note: x < 1 ? T(`half of the pairs below this, ${A.sig(x, 1)} of a crystal`, `a metade dos pares está por debaixo, ${A.sig(x, 1)} dun cristal`) : T(`half of the pairs below this, ${A.sig(x, 2)} crystals`, `a metade dos pares está por debaixo, ${A.sig(x, 2)} cristais`) },
        { label: T('Expected signal', 'Sinal esperado'), value: cnt(m.S) + A.t(T(' events', ' sucesos')), note: T(`efficiency ${A.sig(m.eff, 2)}%, over ${cnt(m.B)} background events`, `eficiencia do ${A.sig(m.eff, 2)}%, sobre ${cnt(m.B)} sucesos de fondo`) },
        { label: T('Expected limit', 'Límite esperado'), value: m.veto ? '–' : pb(m.lim), note: m.veto ? T(`the ${m.veto[0]} region is removed`, `a rexión do ${m.veto[0]} queda fóra`) : T('on σ×B, 95% CL', 'para σ×B, ao 95% CL') },
        { label: T('Would the study exclude it?', 'Quedaría excluída?'), hot: true, value: m.veto ? T('Not tested', 'Sen comprobar') : out ? T('Yes', 'Si') : T('No', 'Non'), note: m.veto ? T('known particles dominate at this mass', 'a esta masa dominan partículas coñecidas') : out ? T(`the rate is ${A.sig(st.xs / m.lim, 2)} times the limit`, `a taxa é ${A.sig(st.xs / m.lim, 2)} veces o límite`) : T(`it would need ${A.sig(m.lim / st.xs, 2)} times the rate`, `faría falta unha taxa ${A.sig(m.lim / st.xs, 2)} veces maior`) }
      ];
    },
    panels: [
      { title: T('Two top quarks and an ALP', 'Dous quarks top e unha ALP'),
        caption: T('Both top quarks decay at once, in this event into two b jets, two more jets, a lepton and a neutrino. The ALP keeps flying. The camera ends at the point where it decays; the buttons take you to other views.', 'Os dous quarks top desintégranse no acto e dan, neste suceso, dous jets b, outros dous jets, un leptón e un neutrino. A ALP segue voando. A cámara remata no punto onde se desintegra; os botóns lévante a outras vistas.'),
        key: [{ color: N.signal, type: 'dash', label: T('ALP, leaves no trace', 'ALP, non deixa rastro') }, { color: N.signal, type: 'line', label: T('Electron and positron', 'Electrón e positrón') }, { color: BCOL, type: 'line', label: T('b jets', 'Jets b') }, { color: N.hadron, type: 'line', label: T('Jets from the W', 'Jets do W') }, { color: N.muon, type: 'line', label: T('Lepton', 'Leptón') }, { color: N.hadron, type: 'dash', label: 'Neutrino' }, { color: N.track, type: 'line', label: T('Other particles', 'Outras partículas') }],
        draw: drawEvent },
      { title: T('Almost parallel electrons', 'Electróns case paralelos'), span: 'half',
        caption: T('A light and energetic ALP gives a very narrow pair. The dashed line is the width of one crystal of the CMS calorimeter, 0.0174.', 'Unha ALP lixeira e con moita enerxía dá un par moi pechado. A liña descontinua é o ancho dun cristal do calorímetro de CMS, 0,0174.'), draw: drawAngle },
      { title: T('Far from the beam there is little background', 'Lonxe do feixe hai pouco fondo'), span: 'half',
        caption: T('Known particles in top quark events also give electron pairs, but most of them are born close to the collision. The study looks up to 0.8 m; an ALP that flies farther is lost.', 'As partículas coñecidas dos sucesos con quarks top tamén dan pares de electróns, pero a maioría nacen preto da colisión. O estudo mira ata 0,8 m; unha ALP que voe máis lonxe pérdese.'),
        key: [{ color: C.signal, label: T('ALP signal', 'Sinal da ALP') }, { color: '#a1cfe3', label: T('Top pair background, from the paper', 'Fondo de pares de tops, do artigo') }, { color: C.stone, label: T('Outside the search', 'Fóra da procura') }], draw: drawFlight },
      { title: T('What the study could reach', 'Ata onde podería chegar o estudo'),
        caption: T('Each line joins the points with the same expected limit on σ×B. Left of the dashed line the ALP cannot decay to two muons, so it has to be sought with electrons. Click to move the point.', 'Cada liña une os puntos co mesmo límite esperado para σ×B. Á esquerda da liña descontinua a ALP non se pode desintegrar en dous muóns, e hai que buscala con electróns. Preme para mover o punto.'),
        key: [{ color: '#edcfc6', label: T('Within reach for your σ×B', 'Ao alcance co teu σ×B') }, { color: C.ink, type: 'line', label: T('Expected limit, 95% CL', 'Límite esperado, 95% CL') }, { color: '#c9d1d6', label: T('Masses removed', 'Masas excluídas do estudo') }, { color: C.bkg, type: 'dash', label: T('Twice the muon mass', 'Dobre da masa do muón') }, { color: C.signal, type: 'dot', label: T('Your point', 'O teu punto') }], draw: drawMap }
    ],
    physics: {
      en: `<p><b>What it is.</b> Axion-like particles, or ALPs, are hypothetical light and neutral particles. They appear in theories where a symmetry of nature is broken at a very high energy. If the ALP talks mostly to heavy quarks, the natural place to make it is next to a pair of top quarks:</p>
<p class="eq">pp → t t̄ a, &nbsp; a → e<sup>+</sup>e<sup>−</sup></p>
<p class="eq">σ(tt̄a) ≈ (0.119 − 0.00067 m<sub>a</sub>/GeV) pb × (c<sub>tt</sub> × 1 TeV/f<sub>a</sub>)<sup>2</sup></p>
<p>Here c<sub>tt</sub>/f<sub>a</sub> is the strength of the coupling to the top quark. For comparison, ordinary top pairs have a cross section of 888 pb at 13 TeV.</p>
<p><b>How it would look.</b> The top quarks leave jets and leptons that are easy to select, whatever the ALP does. The ALP crosses part of the detector unseen. Its mean distance from the beam line when it decays, and the smallest angle between its two electrons, are</p>
<p class="eq">L<sub>xy</sub> = (p<sub>T</sub>/m<sub>a</sub>) cτ, &nbsp; ΔR ≈ 2 m<sub>a</sub>/p<sub>T</sub></p>
<p>So a light ALP flies far and gives a narrow pair. The number of signal events is</p>
<p class="eq">S = σ × B × luminosity × efficiency</p>
<p>The efficiency falls when the ALP decays outside the region that is used, between 0.5 mm and 0.8 m from the beam line. Close to the beam, decays of hadrons with b and c quarks are the main background. Beyond about 11 cm what is left comes mostly from strange hadrons, through π<sup>0</sup> → e<sup>+</sup>e<sup>−</sup>γ.</p>
<p><b>Why electrons.</b> An ALP lighter than two muons, 0.211 GeV, cannot decay to them. If it couples only to top quarks at high energy, e<sup>+</sup>e<sup>−</sup> is then its main decay, except near the π<sup>0</sup> mass, where two photons win. Its lifetime also becomes long without any fine adjustment. Above that threshold muons take over and electrons become rare.</p>`,
      gl: `<p><b>Que é.</b> As partículas de tipo axión, ou ALPs, son partículas hipotéticas, lixeiras e neutras. Aparecen en teorías nas que unha simetría da natureza rompe a unha enerxía moi alta. Se a ALP se acopla sobre todo aos quarks pesados, o lugar natural para producila é a carón dun par de quarks top:</p>
<p class="eq">pp → t t̄ a, &nbsp; a → e<sup>+</sup>e<sup>−</sup></p>
<p class="eq">σ(tt̄a) ≈ (0,119 − 0,00067 m<sub>a</sub>/GeV) pb × (c<sub>tt</sub> × 1 TeV/f<sub>a</sub>)<sup>2</sup></p>
<p>Aquí c<sub>tt</sub>/f<sub>a</sub> é a intensidade do acoplamento ao quark top. Para comparar, os pares de tops ordinarios teñen unha sección eficaz de 888 pb a 13 TeV.</p>
<p><b>Como se vería.</b> Os quarks top deixan jets e leptóns doados de seleccionar, faga o que faga a ALP. Esta atravesa parte do detector sen ser vista. A súa distancia media á liña do feixe cando se desintegra, e o ángulo mínimo entre os dous electróns, son</p>
<p class="eq">L<sub>xy</sub> = (p<sub>T</sub>/m<sub>a</sub>) cτ, &nbsp; ΔR ≈ 2 m<sub>a</sub>/p<sub>T</sub></p>
<p>Por iso unha ALP lixeira voa lonxe e dá un par moi pechado. O número de sucesos de sinal é</p>
<p class="eq">S = σ × B × luminosidade × eficiencia</p>
<p>A eficiencia baixa cando a ALP se desintegra fóra da rexión que se usa, entre 0,5 mm e 0,8 m da liña do feixe. Preto do feixe, o fondo principal son as desintegracións de hadróns con quarks b e c. Máis alá duns 11 cm, o que queda vén sobre todo de hadróns estraños, a través de π<sup>0</sup> → e<sup>+</sup>e<sup>−</sup>γ.</p>
<p><b>Por que electróns.</b> Unha ALP máis lixeira ca dous muóns, 0,211 GeV, non se pode desintegrar neles. Se só se acopla aos quarks top a alta enerxía, a súa desintegración principal é entón e<sup>+</sup>e<sup>−</sup>, agás preto da masa do π<sup>0</sup>, onde gañan os dous fotóns. A súa vida media tamén se fai longa sen ningún axuste fino. Por riba dese limiar mandan os muóns, e os electróns pasan a ser raros.</p>`
    },
    caveat: T(
      'This is a simplified model, not a result of CMS or of any other collaboration. The efficiencies come from Table 3 of the paper. The limits and the background were read off its published figures, so they are approximate, and values between the published points are interpolated. The paper is itself an idealised study without detector simulation: it takes every top pair event as selected, assumes no loss from telling two almost parallel electrons apart, and leaves out background from the instrument and from detector material. If only a tenth of the pairs were reconstructed, the limits would be about ten times weaker. Angles, flights and the event are a toy made in your browser: ALPs with a transverse momentum above 20 GeV that follows p_{T} exp(−p_{T}/40 GeV), a shape chosen here so that the losses with lifetime resemble the published table. The event is picked to be easy to read, with decays earlier than average. The jets, the other particles and the detector are a sketch, and the short flight of the b hadrons is not drawn. The paper neglects the magnetic field; the picture includes one of 3.8 T.',
      'Este é un modelo simplificado, non un resultado de CMS nin de ningunha outra colaboración. As eficiencias son as da táboa 3 do artigo. Os límites e o fondo léronse nas figuras publicadas, polo que son aproximados, e entre os puntos publicados interpólase. O propio artigo é un estudo idealizado, sen simulación do detector: dá por seleccionados todos os sucesos con pares de tops, non conta perdas por distinguir dous electróns case paralelos e deixa fóra o fondo do instrumento e do material do detector. Se só se reconstruíse un de cada dez pares, os límites serían unhas dez veces máis débiles. Os ángulos, os voos e o suceso son unha simulación sinxela feita no teu navegador: ALPs cun momento transversal de máis de 20 GeV que segue p_{T} exp(−p_{T}/40 GeV), unha forma escollida aquí para que as perdas coa vida media se parezan ás da táboa publicada. O suceso escóllese para que se lea ben, con desintegracións máis temperás ca a media. Os jets, as outras partículas e o detector son un esquema, e o curto voo dos hadróns b non se debuxa. O artigo non ten en conta o campo magnético; o debuxo inclúe un de 3,8 T.'),
    refs: [
      { text: 'Alimena, Blekman, Cazzaniga, Cid Vidal, Niedziela, Rygaard, Soto Rey, Hunting for long-lived ALPs in top events via displaced dielectron pairs at the LHC, arXiv:2610.38932', url: 'https://arxiv.org/abs/2610.38932' },
      { text: 'Rygaard, Niedziela, Schäfer, Bruggisser, Alimena, Westhoff, Blekman, Top secrets: long-lived ALPs in top production, JHEP 10 (2023) 138, arXiv:2306.08686', url: 'https://arxiv.org/abs/2306.08686' }
    ]
  });
  /* for the numerical checks in node */
  if (typeof module !== 'undefined' && module.exports) module.exports = { compute, toy, flights, effAt, limAt, event, topEvent, MASS, CTAU, EFF, LIM, GX, GY, GRID, BKG };
})();
