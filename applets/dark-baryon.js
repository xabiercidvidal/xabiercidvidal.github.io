/* Dark baryons at LHCb: the missing mass of a Lambda_b decay, solved with the Sigma_b that made it.
   Method: S. Stone and L. Zhang, arXiv:1402.4205. Context: arXiv:2106.12870. Everything drawn comes from the toy simulation below. */
(function () {
  'use strict';
  const A = window.Applets, C = A.C, N = A.NAVY, V = A.v4, LIGHT = A.LIGHT, T = (en, gl) => ({ en, gl });

  /* ---------- constants: GeV, cm, ns ---------- */
  const ML = 5.6196, MPI = 0.13957, MK = 0.49368, MD = 1.86966, CTL = 1.47e-3 * LIGHT, CTD = 0.031;  /* c tau of the Lambda_b and of the D, cm */
  const RESO = { S: { name: 'Σ_{b}', plain: 'Σb', st: [[5.8106, 0.0050], [5.8156, 0.0053]] }, Sx: { name: 'Σ_{b}*', plain: 'Σb*', st: [[5.8303, 0.0094], [5.8347, 0.0104]] } };  /* [mass, width] for charge +, - */
  const MODES = {
    Kpi: { m: [MK, MPI], n: ['K⁺', 'π⁻'], q: [1, -1] }, pipi: { m: [MPI, MPI], n: ['π⁺', 'π⁻'], q: [1, -1] },
    DK: { m: [MD, MK], n: ['D⁻', 'K⁺'], q: [-1, 1], D: true }, Dpi: { m: [MD, MPI], n: ['D⁻', 'π⁺'], q: [-1, 1], D: true } };
  const PSI = [0.94, 4.43], limit = mode => ML - MODES[mode].m[0] - MODES[mode].m[1];
  const NEV = 2000, NBG = 700, PT0 = 2.75, FLY = 0.3, PMIN = 2, ETA = [2, 5], RES = 0.005;                       /* toy choices, listed in the caveat */
  const PV = [0.0013, 0.0070], SV = [0.0020, 0.0200];                                               /* vertex errors: across, along the beam, cm */

  /* ---------- the method ---------- */
  const mom = (M, a, b) => Math.sqrt(Math.max(0, (M * M - (a + b) ** 2) * (M * M - (a - b) ** 2))) / (2 * M);
  const along = (u, p) => u[0] * p[1] + u[1] * p[2] + u[2] * p[3];
  /* Lambda_b momentum from its direction u, the pion four-momentum and the mass of the resonance: a p^2 + b p + c = 0 */
  function solve(u, pi, mS) {
    const pl = along(u, pi), E2 = pi[0] ** 2, D2 = mS * mS - MPI * MPI - ML * ML, a = 4 * (E2 - pl * pl), b = -4 * pl * D2, c = 4 * E2 * ML * ML - D2 * D2, d = b * b - 4 * a * c;
    if (!(d >= 0)) return null; const s = Math.sqrt(d), hi = (-b + s) / (2 * a), lo = (-b - s) / (2 * a); return lo > 0 ? [lo, hi] : null;
  }
  const smallest = (u, pi) => Math.sqrt(ML * ML + MPI * MPI + 2 * ML * Math.sqrt(pi[0] ** 2 - along(u, pi) ** 2));
  const pairMass = (u, pi, p) => Math.sqrt(ML * ML + MPI * MPI + 2 * (Math.hypot(p, ML) * pi[0] - p * along(u, pi)));
  const miss2 = (u, vis, p) => (Math.hypot(p, ML) - vis[0]) ** 2 - (p * u[0] - vis[1]) ** 2 - (p * u[1] - vis[2]) ** 2 - (p * u[2] - vis[3]) ** 2;
  const root = m2 => m2 > 0 ? Math.sqrt(m2) : NaN;

  /* ---------- toy simulation ---------- */
  /* three-body phase space: table to draw the mass of the visible pair with one random number */
  function pairTable(mode, mpsi) { const [a, b] = MODES[mode].m, lo = a + b, hi = ML - mpsi, n = 80, c = [0]; for (let i = 0; i < n; i++) { const m = lo + (hi - lo) * (i + 0.5) / n; c.push(c[i] + mom(ML, m, mpsi) * mom(m, a, b)); } return x => { x *= c[n]; let i = 0, j = n; while (j - i > 1) { const k = (i + j) >> 1; c[k] <= x ? i = k : j = k; } return lo + (hi - lo) * (i + (x - c[i]) / (c[j] - c[i] || 1)) / n; }; }
  const inEta = p => { const e = V.eta(p); return e > ETA[0] && e < ETA[1]; };
  const smear = (p, m, g) => { const s = 1 + RES * g, x = p[1] * s, y = p[2] * s, z = p[3] * s; return [Math.sqrt(m * m + x * x + y * y + z * z), x, y, z]; };
  function decay(i, seed, st, pick) {
    const r = A.rng(seed * 1e5 + i), R = RESO[st.res].st, q = r() < 0.5 ? 0 : 1, [M0, G] = R[q], [m1, m2] = MODES[st.mode].m;
    const at = m => Math.atan(2 * (m - M0) / G) / Math.PI, a0 = at(ML + MPI + 0.001), a1 = at(M0 + 0.06), M = M0 + G / 2 * Math.tan(Math.PI * (a0 + (a1 - a0) * r()));
    const pt = -PT0 * Math.log((1 - r()) * (1 - r())), y = 2 + 2.5 * (1 - Math.sqrt(1 - 0.84 * r())) / 0.6 /* density falls linearly to 40% at 4.5 */, f = 2 * Math.PI * r(), mt = Math.hypot(M, pt);
    const [L, pi] = V.decay([mt * Math.cosh(y), pt * Math.cos(f), pt * Math.sin(f), mt * Math.sinh(y)], ML, MPI, r), k = A.expo(r) * CTL / ML, v = [L[1] * k, L[2] * k, L[3] * k];
    if (Math.hypot(...v) < FLY || !inEta(pi) || V.p(pi) < PMIN) return null;
    const [vis, psi] = V.decay(L, pick(r()), st.mpsi, r), h = V.decay(vis, m1, m2, r);
    if (!h.every(p => inEta(p) && V.p(p) > PMIN)) return null;
    const g = Array.from({ length: 9 }, () => A.gauss(r)), seen = V.add(smear(h[0], m1, g[0]), smear(h[1], m2, g[1]));
    const e = [0, 1, 2].map(j => { const s = j === 2 ? 1 : 0; return SV[s] * g[3 + j] + PV[s] * g[6 + j]; });
    return { i, q, M0, G, M, L, pi, psi, h, v, e, p: V.p(L), piM: smear(pi, MPI, g[2]), vis: seen };
  }
  const direction = (ev, blur) => { const d = ev.v.map((x, j) => x + blur * ev.e[j]), n = Math.hypot(...d); return d.map(x => x / n); };
  function reconstruct(ev, blur) {
    const u = direction(ev, blur), s = solve(u, ev.piM, ev.M0); if (!s) return { u, s: null };
    return { u, s, mm: s.map(p => root(miss2(u, ev.vis, p))), ok: Math.abs(s[0] - ev.p) <= Math.abs(s[1] - ev.p) ? 0 : 1 };
  }
  let memo = {};
  function sample(st, seed) {
    const key = [st.mpsi.toFixed(4), st.mode, st.res, seed].join('|'); if (memo.key === key) return memo;
    const pick = pairTable(st.mode, st.mpsi), evs = []; let sum = 0;
    for (let i = 1; evs.length < NEV && i < 20000; i++) { const e = decay(i, seed, st, pick); if (e) { evs.push(e); sum += e.p; } }
    return memo = { key, evs, mean: sum / evs.length, shown: choose(evs.slice(0, 1200), st, seed) };
  }
  /* background: ordinary decays in which other particles are lost (their total mass is spread evenly), with a pion from elsewhere in the collision */
  let bmemo = {};
  function background(st, seed) {
    const key = [st.mode, st.res, seed].join('|'); if (bmemo.key === key) return bmemo.evs;
    const top = limit(st.mode), kinds = A.lin(0.3, top - 0.1, 23).map(m => ({ mode: st.mode, res: st.res, mpsi: m, pick: pairTable(st.mode, m) })), evs = [];
    for (let i = 1; evs.length < NBG && i < 12000; i++) { const e = decay(5e4 + i, seed, kinds[i % kinds.length], kinds[i % kinds.length].pick); if (e) evs.push(e); }
    bmemo = { key, evs }; return evs;
  }
  function strayPion(ev, u, seed) {
    const r = A.rng(seed * 3e5 + ev.i), eta = Math.asinh(u[2] / Math.hypot(u[0], u[1])), phi = Math.atan2(u[1], u[0]);
    for (let k = 0; k < 15; k++) { const pt = 0.45 * A.expo(r), e = eta + 2 * (r() - 0.5), f = phi + 2 * (r() - 0.5), pz = pt * Math.sinh(e); if (pt * Math.cosh(e) < PMIN) continue; const s = solve(u, [Math.sqrt(pt * pt + pz * pz + MPI * MPI), pt * Math.cos(f), pt * Math.sin(f), pz], ev.M0); if (s) return s; }
    return null;
  }
  /* the decay that is drawn: one that can be read, with two well separated answers and typical vertex errors */
  function choose(evs, st, seed) {
    let best = null, bs = Infinity; const out = (x, a, b) => x > 0 ? Math.max(0, Math.log(a / x), Math.log(x / b)) : 9, ang = (a, b) => Math.acos(Math.min(1, (a[1] * b[1] + a[2] * b[2] + a[3] * b[3]) / V.p(a) / V.p(b)));
    /* slope of a momentum as seen in the first view, once the decay is turned as in `dress`; how well the lines separate there */
    const apart = ev => { const f = Math.PI / 2 + 0.35 - V.phi(ev.L), c = Math.cos(f), s = Math.sin(f), look = p => (0.98 * (p[1] * s + p[2] * c) + 0.19 * (p[1] * c - p[2] * s)) / p[3], q = [ev.L, ev.pi, ev.psi, ...ev.h].map(look), o = q.slice().sort((a, b) => a - b), gap = Math.min(...[1, 2, 3, 4].map(i => o[i] - o[i - 1]).concat(Math.abs(q[2] - q[0]))); return gap / (o[4] - o[0]); };
    for (const ev of evs) {
      const c = reconstruct(ev, 1), z = reconstruct(ev, 0); if (!c.s || !z.s) continue; const good = c.mm[c.ok], bad = c.mm[1 - c.ok];
      const s = 2 * out(ev.v[2], 0.7, 1.6) + 4 * out(c.s[1] / c.s[0], 1.7, 3.5) + 4 * out(z.s[1] / z.s[0], 1.7, 3.5) + 8 * Math.max(0, Math.abs((z.mm[z.ok] || 0) - st.mpsi) - 0.04) + 25 * Math.abs(Math.log(c.s[c.ok] / ev.p)) + 8 * Math.max(0, Math.abs((good || 0) - st.mpsi) - 0.04) + (bad > 0 ? 3 * Math.max(0, 0.6 - Math.abs(bad - good)) : 3)
        + 2 * out(ang(ev.pi, ev.L), 0.035, 0.2) + 2 * out(ang(ev.h[0], ev.h[1]), 0.06, 0.25) + 70 * Math.max(0, 0.13 - apart(ev)) + 2 * out(V.p(ev.pi), 2.5, 40) + 2 * out(Math.min(V.p(ev.h[0]), V.p(ev.h[1])), 4, 400) + 2 * out(V.eta(ev.L), 2.3, 4);
      if (s < bs) { bs = s; best = ev; }
    }
    return best && dress(best, st, seed);
  }
  /* turned about the beam so that the Lambda_b flies upwards (no angle is special), with the D decay added */
  function dress(ev, st, seed) {
    const f = Math.PI / 2 + 0.35 - V.phi(ev.L), c = Math.cos(f), s = Math.sin(f), turn = p => [p[0], p[1] * c - p[2] * s, p[1] * s + p[2] * c, p[3]], mode = MODES[st.mode], beta = p => LIGHT * V.p(p) / p[0];
    const v = turn([0, ...ev.v]).slice(1), h = ev.h.map(turn), t = Math.hypot(...v) / beta(ev.L), pq = ev.q ? -1 : 1; let vD = null, tD = 0, kids = [];
    if (mode.D) {
      const r = A.rng(seed * 77 + ev.i), fits = p => { const a = V.eta(p); return a > 2 && a < 5 && p[3] > 1.5; }; let l = 0.5 + 0.9 * r(); const k = l * CTD / MD; vD = v.map((x, j) => x + h[0][j + 1] * k); tD = t + V.p(h[0]) * k / beta(h[0]);
      for (let n = 0; n < 60; n++) { let m; const lo = 2 * MPI, hi = MD - MK, top = 0.45; do m = lo + (hi - lo) * r(); while (r() * top > mom(MD, m, MK) * mom(m, MPI, MPI) * 1.6); const [pp, K] = V.decay(h[0], m, MK, r), P = V.decay(pp, MPI, MPI, r); kids = [[K, 1, 'K⁺'], [P[0], -1, 'π⁻'], [P[1], -1, 'π⁻']]; if (kids.every(q => fits(q[0]))) break; }
    }
    const tracks = [{ p: turn(ev.pi), q: pq, name: ev.q ? 'π⁻' : 'π⁺', from: [0, 0, 0], t0: 0, slow: true }];
    h.forEach((p, i) => { if (mode.D && !i) kids.forEach(k => tracks.push({ p: k[0], q: k[1], name: k[2], from: vD, t0: tD })); else tracks.push({ p, q: mode.q[i], name: mode.n[i], from: v, t0: t }); });
    return { ev, v, t, len: Math.hypot(...v), sp: beta(ev.L), psi: turn(ev.psi), spPsi: beta(ev.psi), D: vD && { v: vD, t: tD, sp: beta(h[0]) }, tracks, key: [seed, st.mpsi.toFixed(3), st.mode, st.res].join('|'), seed, reso: RESO[st.res].plain + (ev.q ? '⁻' : '⁺') };
  }

  const BIN = 0.05;
  function compute(st, { seed }) {
    const S = sample(st, seed), top = limit(st.mode), nb = Math.ceil((top + 0.05) / BIN), zero = () => new Array(nb).fill(0), edges = A.lin(0, nb * BIN, nb);
    const right = zero(), wrong = zero(), other = zero(), guess = zero(), fill = (h, m, w = 1) => { const i = Math.floor(m / BIN); if (i >= 0 && i < nb) h[i] += w; };
    const use = st.sol === 'low' ? [0] : st.sol === 'high' ? [1] : [0, 1], goods = []; let none = 0, low = 0, badVoid = 0, solved = 0, goodVoid = 0; const bg = [];
    for (const ev of S.evs) {
      const c = reconstruct(ev, st.blur); fill(guess, root(miss2(c.u, ev.vis, S.mean)));
      if (!c.s) { none++; continue; } solved++; if (!c.ok) low++; if (!(c.mm[1 - c.ok] > 0)) badVoid++; if (c.mm[c.ok] > 0) goods.push(c.mm[c.ok]); else goodVoid++;
      if (st.sol === 'right') fill(right, c.mm[c.ok]); else for (const j of use) fill(j === c.ok ? right : wrong, c.mm[j]);
    }
    if (st.bkg > 0) for (const ev of background(st, seed)) { const u = direction(ev, st.blur), s = strayPion(ev, u, seed); if (s) bg.push(s.map(q => root(miss2(u, ev.vis, q)))); }
    if (bg.length) { const w = st.bkg * solved / bg.length; for (const m of bg) for (const j of st.sol === 'right' ? [0, 1] : use) fill(other, m[j], st.sol === 'right' ? w / 2 : w); }
    goods.sort((a, b) => a - b); const at = f => goods[Math.min(goods.length - 1, Math.floor(f * goods.length))];
    const D = S.shown, c = reconstruct(D.ev, st.blur);
    return { edges, nb, right, wrong, other, guess, top, n: S.evs.length, mean: S.mean, none: none / S.evs.length, low: low / solved, badVoid: badVoid / solved, goodVoid: goodVoid / solved, mid: at(0.5), half: (at(0.84) - at(0.16)) / 2, ev: D, c, mmin: smallest(c.u, D.ev.piM) };
  }

  /* ---------- text helpers ---------- */
  const pct = x => A.num(100 * x, 0) + '%', gev = v => A.num(v, v < 10 ? 1 : 0), fix = (v, d) => { const s = v.toFixed(d); return A.lang === 'gl' ? s.replace('.', ',') : s; }, m2t = v => v > 0 ? fix(v, 2) : '–';
  const sname = m => `Σ_{b}${m.ev.reso.includes('*') ? '*' : ''}^{${m.ev.ev.q ? '−' : '+'}}`;
  const len = cm => cm < 1 ? A.num(cm * 10, 1) + ' mm' : A.num(cm, 1) + ' cm';
  const LCOL = '#c0924f', PCOL = '#5cc9a7', PIL = '#b9ecdb', PSIL = '#d9ccf5', WRONG = '#e2ab98', OTHER = '#a9d3e8';

  /* ---------- lead panel: the decay in 3D, from millimetres to the whole of LHCb ---------- */
  const ZW = 1000, RW = 470, LEFT = 0.85, Z_END = 1890, T_END = 63;
  /* seconds of animation: LHCb; dive; the decay; a pause; back away; the flight through LHCb; a pause; back to the decay; a pause */
  const PH = [0.6, 1.5, 4.5, 1.6, 2.8, 2.4, 0.9, 1.8, 0.5].reduce((a, x) => [...a, a[a.length - 1] + x], [0]), S_END = PH[9];
  const VELOZ = Array.from({ length: 26 }, (_, i) => -30 + 4.2 * i), PLANES = [A.detector.lhcbZ.ut, ...A.detector.lhcbZ.tracker];
  const ease = x => { x = A.clamp(x, 0, 1); return x * x * (3 - 2 * x); };
  let geo = null;
  function layout(D) {
    if (geo && geo.key === D.key) return geo;
    const Z = A.detector.lhcbZ, tr = D.tracks.map(k => {
      const path = A.detector.lhcbPath(k.p.slice(1), k.q, k.from, Z.hcal), v = LIGHT * V.p(k.p) / k.p[0], hits = [];
      for (const z of [...VELOZ, ...PLANES]) { if (z <= k.from[2]) continue; let L = 0; for (let i = 1; i < path.length; i++) { const a = path[i - 1], b = path[i], d = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]); if (z <= b[2]) { const f = (z - a[2]) / (b[2] - a[2]), h = [a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]), z], r = Math.hypot(h[0], h[1]); if (z > 80 || r > 0.5 && r < 4) hits.push([h, k.t0 + (L + f * d) / v]); break; } L += d; } }
      return { ...k, path, v, hits };
    });
    const h0 = Math.max(0.92 * D.v[2], D.D ? 0.7 * D.D.v[2] : 0), slope = [D.v[0] / D.v[2], D.v[1] / D.v[2]], zr = (1.0 + LEFT) * h0;
    /* close to the decay the picture is stretched across the beam by a whole number, so that the lines separate */
    const off = [...tr.map(k => [k.from, k.p]), [D.v, D.psi]].map(([o, p]) => Math.hypot(...[0, 1].map(i => o[i] + p[i + 1] / p[3] * (zr - o[2]) - slope[i] * zr))).sort((a, b) => a - b);
    const K = A.clamp(Math.round(0.55 * h0 / off[off.length - 1]), 1, 10);
    const r = A.rng(9000 + D.seed), soft = Array.from({ length: 30 }, (_, i) => { const back = i % 8 === 7, eta = 1.9 + 3 * r(), pt = 0.25 + 0.6 * A.expo(r), f = 2 * Math.PI * r(), p = [pt * Math.cos(f), pt * Math.sin(f), pt * Math.sinh(eta)]; return back ? [[0, 0, 0], [-p[0] / p[2] * 34, -p[1] / p[2] * 34, -34]] : A.detector.lhcbPath(p, r() < 0.5 ? 1 : -1, [0, 0, 0], p[2] > 8 ? Z.hcal : Z.magnet[0]); });
    const psiEnd = D.v.map((x, i) => x + D.psi[i + 1] / D.psi[3] * (Z_END - D.v[2]));
    return geo = { key: D.key, tr, soft, h0, K, slope, psiEnd, tA: zr * 1.15 / LIGHT };
  }
  const labTime = (G, s) => s < PH[2] ? 0 : s < PH[3] ? G.tA * (s - PH[2]) / (PH[3] - PH[2]) : s < PH[4] ? G.tA : s < PH[5] ? blend(G.tA, 25, s, 4) : s < PH[6] ? 25 + (T_END - 25) * (s - PH[5]) / (PH[6] - PH[5]) : T_END;
  const blend = (a, b, s, i) => a * (b / a) ** ease((s - PH[i]) / (PH[i + 1] - PH[i]));
  const followHalf = (G, s) => s < PH[2] ? blend(ZW, G.h0, s, 1) : s < PH[4] ? G.h0 : s < PH[7] ? blend(G.h0, ZW, s, 4) : blend(ZW, G.h0, s, 7);
  const stretch = (G, h) => G.K ** A.clamp(Math.log(100 / h) / Math.log(100 / G.h0), 0, 1);
  /* middle of the picture for a half width h. Closer than the usual view, the picture closes in on the decay vertex */
  function middle(G, D, h) {
    const near = A.clamp(Math.log(ZW / h) / Math.log(ZW / G.h0), 0, 1), k = stretch(G, h), at = z => [G.slope[0] * z * k * near, G.slope[1] * z * k * near, z];
    if (h >= G.h0) return at(LEFT * h); const w = (h / G.h0) ** 1.5, z = D.v[2] + (LEFT * G.h0 - D.v[2]) * w; return at(z);
  }
  const CAMS = [['follow', T('Follow the decay', 'Seguir a desintegración')], ['near', T('Decay vertex', 'Vértice da desintegración')], ['whole', T('Whole LHCb', 'LHCb enteiro')]];
  function drawEvent(host, st, m) {
    const D = m.ev, G = layout(D), cam = host._cam && host._cam.key === D.key ? host._cam : (host._cam = { key: D.key, mode: 'follow', z: null, slot: {} });
    const half = s => cam.mode === 'follow' ? followHalf(G, s) : cam.mode === 'near' ? G.h0 : cam.mode === 'whole' ? ZW : null, c0 = middle(G, D, ZW);
    if (!host._box) { host.innerHTML = `<div></div><div class="v3bar v3views"><span class="seg" style="flex-wrap:wrap" role="group">${CAMS.map(q => `<button type="button" data-cam="${q[0]}"></button>`).join('')}</span></div>`; host._box = host.firstChild; host._cams = [...host.querySelectorAll('[data-cam]')]; }
    const box = host._box;
    const o = { key: D.key, Z: ZW, R: RW, center: c0, zoomMax: 65536, tMax: S_END, dur: S_END, yaw: -0.32, pitch: 0.2,
      /* the shared engine moves the middle by (1 - 1/zoom) of the way to `focus`: this is the focus that lands where we want */
      get focus() { const z = box._view ? box._view.zoom : 1, w = 1 - 1 / z; return w < 1e-6 ? c0 : middle(G, D, ZW / z).map((x, i) => c0[i] + (x - c0[i]) / w); },
      label: T('Animated decay of a Σb into a slow pion and a Λb, which decays to visible hadrons and an invisible dark baryon, in LHCb', 'Animación da desintegración dun Σb nun pión lento e un Λb, que se desintegra en hadróns visibles e un barión escuro invisible, en LHCb'),
      draw(g, s) { paint(g, labTime(G, s), D, G, cam, middle(G, D, ZW / g.zoom), box._view.yaw); },
      onTime(s) {
        const v = box._view;
        if (cam.z != null && cam.mode !== 'free' && Math.abs(v.zoom / cam.z - 1) > 1e-9) { cam.mode = 'free'; cam.z = v.zoom; }
        const h = half(s); if (h) { const z = ZW / h, jump = Math.abs(v.zoom / z - 1); v.zoom = cam.z = z; if (jump > 1e-9 && (!v.playing || jump > 0.2)) { v.frame(); return; } }
        cam.z = v.zoom; const t = labTime(G, s); v.out.textContent = (t < 1 ? A.num(t, 3) : A.num(t, t < 10 ? 1 : 0)) + ' ns'; v.zout.textContent = '×' + A.num(+v.zoom.toPrecision(2), 0);
        host._cams.forEach((b, i) => { b.setAttribute('aria-pressed', b.dataset.cam === cam.mode); b.textContent = A.t(CAMS[i][1]); });
      } };
    host._cams.forEach(b => { b.onclick = () => { const v = box._view; cam.mode = b.dataset.cam; cam.z = v.zoom; if (cam.mode === 'follow' && v.t >= S_END) { v.t = 0; v.playing = true; } if (cam.mode === 'near' && labTime(G, v.t) < G.tA) { v.t = PH[3]; v.playing = false; } v.frame(); if (v.playing) v.run(); }; });
    host.querySelector('[role=group]').setAttribute('aria-label', A.t(T('Camera', 'Cámara')));
    A.view3d(box, o);
  }

  /* one frame; points in cm, X() applies the stretch across the beam */
  function paint(g, t, D, G, cam, M, yaw) {
    const h = ZW / g.zoom, k = stretch(G, h), X = p => [p[0] * k, p[1] * k, p[2]], za = M[2] - 3 * h, zb = M[2] + 4.3 * h, dpr = g.dpr, segs = [], placed = [], c = g.ctx;
    /* the part of a path inside the picture, in short steps, because the perspective of the engine is not linear far outside it */
    const cut = pts => { const out = []; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], dz = b[2] - a[2]; let f0 = 0, f1 = 1; if (Math.abs(dz) > 1e-12) { const u = (za - a[2]) / dz, w = (zb - a[2]) / dz; f0 = Math.max(0, Math.min(u, w)); f1 = Math.min(1, Math.max(u, w)); } else if (a[2] < za || a[2] > zb) continue; if (f0 >= f1) continue; const n = Math.abs(dz) * (f1 - f0) > 0.1 * h ? 9 : 2; for (let j = 0; j <= n; j++) { const f = f0 + (f1 - f0) * j / n; out.push(X([0, 1, 2].map(q => a[q] + f * (b[q] - a[q])))); } } return out; };
    const line = (pts, color, w) => { const q = cut(pts); if (q.length > 1) g.line(q, color, w); return q; };
    const gone = (pts, t0, v) => { let left = (t - t0) * v; if (left <= 0) return null; const out = [pts[0]]; for (let i = 1; i < pts.length; i++) { const a = pts[i - 1], b = pts[i], d = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]); if (left < d) { out.push(a.map((x, j) => x + left / d * (b[j] - x))); return out; } out.push(b); left -= d; } return out; };
    const inside = p => p[2] > za && p[2] < zb, dot = (p, r, color, a) => { if (inside(p)) g.dot(X(p), r, color, a); };
    const fly = (pts, t0, v, color, w, head) => { const q = gone(pts, t0, v); if (!q) return null; const d = line(q, color, w); if (head) { const s = d.map(g.project); for (let i = 1; i < s.length; i++) segs.push([...s[i - 1], ...s[i]]); const e = q[q.length - 1]; if (e !== pts[pts.length - 1]) dot(e, head, color); } return q; };
    A.detector.lhcb({ zoom: g.zoom, small: g.small, line: (p, col, w) => { line(p, col, w); }, rect: (z, x, y, col, w) => { if (z > za && z < zb) g.rect(z, x * k, y * k, col, w); }, label: (p, s, w) => { g.label(X(p), s, w); const q = g.project(X(p)), tw = c.measureText(A.t(s)).width; placed.push([q[0] - tw / 2, q[1] - 24 * dpr, q[0] + tw / 2, q[1] - 2 * dpr]); } }, { muon: true });
    for (const p of G.soft) fly(p, 0, LIGHT, N.track, { width: 1, alpha: 0.4 });
    const sofar = G.tr.map(q => fly(q.path, q.t0, q.v, q.slow ? PCOL : N.hadron, { width: q.slow ? 2.8 : 2.2 }, 3.2));
    if (h > 4) for (const q of G.tr) for (const [p, th] of q.hits) if (th <= t && (p[2] > 80 || h < 120)) dot(p, 2.5, N.hit, 0.95);
    for (const q of G.tr) if (h > 200 && t > 47) dot(q.path[q.path.length - 1], 6, q.slow ? PCOL : N.hadron, 0.55);
    const ghost = fly([D.v, G.psiEnd], D.t, D.spPsi, N.sector, { width: 2.8, dash: [8, 6] }, 4);
    if (D.D) fly([D.v, D.D.v], D.t, D.D.sp, '#e6d3b3', { width: 3 }, 4);
    fly([[0, 0, 0], D.v], 0, D.sp, LCOL, { width: 4 }, 5);
    const tf = G.tA * 0.35; if (t < tf) dot([0, 0, 0], 6 + 14 * (1 - t / tf), N.flash, 0.85 * (1 - 0.6 * t / tf)); dot([0, 0, 0], 4.2, '#ffffff');
    const mark = (p, color, t0) => { if (t < t0) return; const u = (t - t0) / (0.25 * G.tA); if (u < 1) dot(p, 6 + 12 * (1 - u), N.flash, 0.7 * (1 - u)); if (h < 60) { dot(p, 6, '#ffffff'); dot(p, 4.4, color); } };
    mark(D.v, LCOL, D.t); if (D.D) mark(D.D.v, '#e6d3b3', D.D.t);

    /* labels: each takes the freest place around its point and keeps it while it is good */
    const fs = 13.5 * dpr, labels = [], font = () => { c.font = `400 ${fs}px Jost, "Segoe UI", Arial, sans-serif`; };
    const crosses = (ax, ay, bx, by, w) => { const d = (x1, y1, x2, y2, x, y) => (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1); return d(ax, ay, bx, by, w[0], w[1]) * d(ax, ay, bx, by, w[2], w[3]) < 0 && d(w[0], w[1], w[2], w[3], ax, ay) * d(w[0], w[1], w[2], w[3], bx, by) < 0; };
    const tag = (id, p, txt, color = '#ffffff') => {
      if (!inside(p)) return; const [ax, ay] = g.project(X(p)); if (ax < 0 || ax > g.W || ay < 0 || ay > g.H) return; const s = A.t(txt); font();
      const tw = c.measureText(s).width + 4 * dpr, th = fs * 1.25; let best = null, bc = Infinity, i = 0;
      for (const r of [12, 24, 38, 56, 80, 108]) for (const [ux, uy] of [[0.5, -1], [0.5, 1], [-0.5, -1], [-0.5, 1], [1, 0], [-1, 0], [0, -1], [0, 1]]) {
        const x = ax + ux * r * dpr + (ux > 0.2 ? 0 : ux < -0.2 ? -tw : -tw / 2), y = ay + uy * r * dpr - th / 2 - (uy < 0 ? th / 4 : 0), b = [x, y, x + tw, y + th], me = i++;
        if (b[0] < 6 * dpr || b[2] > g.W - 6 * dpr || b[1] < 6 * dpr || b[3] > g.H - 44 * dpr) continue;
        let q = r * 0.09 - (cam.slot[id] === me ? 4 : 0); if (q >= bc) continue;
        for (const w of placed) { const ox = Math.min(b[2], w[2]) - Math.max(b[0], w[0]) + 4 * dpr, oy = Math.min(b[3], w[3]) - Math.max(b[1], w[1]) + 2 * dpr; if (ox > 0 && oy > 0) q += 60 + ox / dpr; }
        /* not on the far side of another line; the first steps leave the line of the label itself */
        const mx = (b[0] + b[2]) / 2, my = (b[1] + b[3]) / 2, sx = ax + (mx - ax) * 0.15, sy = ay + (my - ay) * 0.15;
        for (const w of segs) if (crosses(sx, sy, mx, my, w)) { q += 6; if (q >= bc) break; }
        if (q >= bc) continue;
        for (const w of segs) { if (Math.max(w[0], w[2]) < b[0] || Math.min(w[0], w[2]) > b[2] || Math.max(w[1], w[3]) < b[1] || Math.min(w[1], w[3]) > b[3]) continue; let hit = 0; for (let j = 0; j <= 12; j++) { const px = w[0] + (w[2] - w[0]) * j / 12, py = w[1] + (w[3] - w[1]) * j / 12; if (px > b[0] && px < b[2] && py > b[1] && py < b[3]) hit++; } q += 1.6 * Math.min(hit, 9); }
        if (q < bc) { bc = q; best = { b, me, r }; }
      }
      if (!best || bc > 55) return; cam.slot[id] = best.me; const { b, r } = best; placed.push(b);
      if (r > 30) { c.globalAlpha = 0.55; c.strokeStyle = N.soft; c.lineWidth = dpr; c.beginPath(); c.moveTo(ax, ay); c.lineTo(A.clamp(ax, b[0], b[2]), ay < b[1] ? b[1] : ay > b[3] ? b[3] : (b[1] + b[3]) / 2); c.stroke(); c.globalAlpha = 1; }
      labels.push([p, s, color, (b[0] - ax) / dpr + 2, (b[1] + th * 0.8 - ay) / dpr]);
    };
    placed.push([0, g.H - 40 * dpr, 130 * dpr, g.H]);
    const spot = (pts, z) => { if (!pts) return null; let i = 1; const e = pts[pts.length - 1]; if (z > e[2]) return null; while (pts[i][2] < z) i++; const a = pts[i - 1], b = pts[i], f = (z - a[2]) / (b[2] - a[2]); return a.map((x, j) => x + f * (b[j] - x)); };
    const close = h < 6 * G.h0, S = g.small;
    if (close) {
      if (t < D.t) { const e = D.v.map(x => x * t / D.t); if (t > 0.15 * D.t) tag('L', e, 'Λb⁰'); }
      else { tag('L', D.v.map(x => x * 0.55), S ? `Λb⁰: ${len(D.len)}` : T(`Λb⁰ flies ${len(D.len)}: direction known, momentum unknown`, `O Λb⁰ voa ${len(D.len)}: dirección coñecida, momento descoñecido`)); const p = spot(ghost, M[2] + 0.62 * h); if (p) tag('psi', p, S ? T('ψ, unseen', 'ψ, invisible') : T('dark baryon ψ, unseen', 'barión escuro ψ, invisible'), PSIL); }
      if (D.D && t > D.D.t) tag('D', D.v.map((x, j) => x + 0.6 * (D.D.v[j] - x)), 'D⁻');
      G.tr.forEach((q, i) => { const p = spot(sofar[i], M[2] + (q.slow ? 0.28 : i % 2 ? 0.8 : 0.68) * h); if (p) tag('t' + i, p, q.slow ? T(`slow ${q.name}, ${gev(V.p(q.p))} GeV`, `${q.name} lento, ${gev(V.p(q.p))} GeV`) : q.name, q.slow ? PIL : undefined); });
      if (h > 0.4 * G.h0) tag('pv', [0, 0, 0], S ? T('collision', 'colisión') : T(`collision: ${D.reso} → Λb⁰ ${D.tracks[0].name} at once`, `colisión: ${D.reso} → Λb⁰ ${D.tracks[0].name} no acto`));
    } else if (h > 300) {
      const p = spot(ghost, 1450); if (p) tag('far', p, S ? T('ψ leaves unseen', 'ψ sae sen ser visto') : T('dark baryon ψ: leaves without a trace', 'barión escuro ψ: sae sen deixar sinal'), PSIL);
      G.tr.forEach((q, i) => { const e = q.path[q.path.length - 1]; if (t > 47) tag('t' + i, e, q.slow ? T(`slow ${q.name}`, `${q.name} lento`) : S ? q.name : `${q.name}, ${gev(V.p(q.p))} GeV`, q.slow ? PIL : undefined); });
      if (t === 0) tag('pv', [0, 0, 0], T('collision', 'colisión'));
    }
    for (const [p, s, color, dx, dy] of labels) g.label(X(p), s, { dx, dy, align: 'left', color });
    const kr = Math.round(k); if (k > 1.5) { const s = A.t(Math.abs(Math.cos(yaw)) < 0.3 ? T(`stretched ×${kr}: divide the bar by ${kr}`, `estirado ×${kr}: divide a barra entre ${kr}`) : T(`stretched ×${kr} across the beam`, `estirado ×${kr} en perpendicular ao feixe`)); font(); g.label(M, s, { color: N.soft, size: 12.5, align: 'right', dx: (g.W - g.project(M)[0]) / dpr - 8, dy: (g.H - g.project(M)[1]) / dpr - 14 }); }
  }

  /* ---------- the two answers of the decay above ---------- */
  const lowest = m => { const e = m.ev.ev.piM, l = along(m.c.u, e); return ML * l / Math.sqrt(e[0] ** 2 - l * l); };   /* momentum where the curve is lowest */
  const xmax = m => { const t = Math.max(1.35 * m.ev.ev.p, m.c.s ? 1.35 * m.c.s[1] : 1.5 * lowest(m)); return m.c.s && m.c.s[1] > 6 * m.ev.ev.p ? 6 * m.ev.ev.p : t; };
  const answerColor = (m, i) => i === m.c.ok ? C.signal : WRONG;
  function dots(P, m, y) { if (m.c.s) m.c.s.forEach((p, i) => { if (y[i] > 0 && p < P.x.inv(P.W - P.pad.r)) P.marker(p, y[i], { color: answerColor(m, i), r: 6 }); }); }
  const trueLine = (P, m) => P.vline(m.ev.ev.p, { color: C.muted, width: 1.4 }).text(m.ev.ev.p, null, T('true', 'real'), { dx: 6, py: P.pad.t + 14, color: C.muted });
  function drawMass(host, st, m) {
    const ev = m.ev.ev, x1 = xmax(m), lo = Math.min(5.76, m.mmin - 0.005), hi = Math.max(ev.M0, m.mmin) + Math.max(0.03, 0.9 * Math.abs(ev.M0 - m.mmin));
    const P = A.plot(host, { x: { min: 0, max: x1, label: T('Assumed Λ_{b} momentum (GeV)', 'Momento suposto do Λ_{b} (GeV)') }, y: { min: lo, max: hi, label: T('Λ_{b}π mass (GeV)', 'Masa Λ_{b}π (GeV)') }, height: 320, pad: { l: 66 }, label: T('Mass of the Λb and the slow pion against the assumed momentum of the Λb', 'Masa do Λb e o pión lento fronte ao momento suposto do Λb') });
    P.region([[0, ev.M0 - ev.G / 2], [x1, ev.M0 - ev.G / 2], [x1, ev.M0 + ev.G / 2], [0, ev.M0 + ev.G / 2]], C.sand); P.hline(ev.M0, { color: C.ink, dash: null, width: 1.6 });
    P.line(A.lin(0, x1, 240).map(p => [p, pairMass(m.c.u, ev.piM, p)]), C.bkg, { width: 2.6 }); trueLine(P, m);
    const lft = !m.c.s || P.x(m.c.s[0]) - P.pad.l > P.W - P.pad.r - P.x(m.c.s[1]); P.text(lft ? 0 : x1, ev.M0, T(`${sname(m)} mass`, `masa do ${sname(m)}`), { anchor: lft ? 'start' : 'end', dx: lft ? 6 : -6, dy: 23 });
    P.text(Math.min(lowest(m), 0.8 * x1), m.mmin, 'm_{min}', { anchor: 'middle', dy: m.c.s ? 20 : -12 });
    if (!m.c.s) P.text(x1 / 2, null, T('No crossing: no solution', 'Non se cortan: sen solución'), { anchor: 'middle', py: P.H - P.pad.b - 14, weight: 500 });
    dots(P, m, [ev.M0, ev.M0]);
    P.hover(p => [T(`if p = ${gev(p)} GeV`, `se p = ${gev(p)} GeV`), T(`mass: ${fix(pairMass(m.c.u, ev.piM, p), 3)} GeV`, `masa: ${fix(pairMass(m.c.u, ev.piM, p), 3)} GeV`)]);
  }
  function drawMiss(host, st, m) {
    const ev = m.ev.ev, x1 = xmax(m), f = p => root(miss2(m.c.u, ev.vis, p));
    const P = A.plot(host, { x: { min: 0, max: x1, label: T('Assumed Λ_{b} momentum (GeV)', 'Momento suposto do Λ_{b} (GeV)') }, y: { min: 0, max: Math.ceil(m.top * 2 + 0.4) / 2, label: T('Missing mass (GeV)', 'Masa que falta (GeV)') }, height: 320, pad: { l: 66 }, label: T('Missing mass against the assumed momentum of the Λb', 'Masa que falta fronte ao momento suposto do Λb') });
    P.hline(st.mpsi, { color: C.sector, dash: '7 5', width: 1.8 }); P.line(A.lin(0, x1, 900).map(p => [p, f(p)]), C.bkg, { width: 2.6 }); trueLine(P, m); P.text(0, st.mpsi, 'm_{ψ}', { dx: 8, dy: st.mpsi < 0.6 ? -7 : 18 });
    dots(P, m, m.c.mm || []);
    P.hover(p => [T(`if p = ${gev(p)} GeV`, `se p = ${gev(p)} GeV`), f(p) > 0 ? T(`missing mass: ${fix(f(p), 2)} GeV`, `masa que falta: ${fix(f(p), 2)} GeV`) : T('impossible: negative mass squared', 'imposible: masa ao cadrado negativa')]);
  }

  /* ---------- many decays ---------- */
  function drawPeak(host, st, m) {
    const tot = m.right.map((x, i) => x + m.wrong[i] + m.other[i]), y1 = 1.14 * Math.max(...tot, ...m.guess), note = document.createElement('p'), box = document.createElement('div');
    note.className = 'cap'; note.style.cssText = 'color:var(--ink);max-width:none;margin:0 0 8px';
    note.innerHTML = A.html(T(`In this simulation the smaller answer is the right one in ${pct(m.low)} of the decays that have a solution. In ${pct(m.badVoid)} of them the wrong answer gives away its error, because the square of the missing mass comes out negative.${m.goodVoid > 0.02 ? ` With a light ψ or large errors this also happens to the right one: here, in ${pct(m.goodVoid)}.` : ''}`,
      `Nesta simulación, a resposta menor é a correcta no ${pct(m.low)} das desintegracións que teñen solución. No ${pct(m.badVoid)} delas a resposta equivocada delátase soa, porque o cadrado da masa que falta sae negativo.${m.goodVoid > 0.02 ? ` Cun ψ lixeiro ou con erros grandes tamén lle pasa á correcta: aquí, no ${pct(m.goodVoid)}.` : ''}`));
    box.style.position = 'relative'; host.replaceChildren(note, box);
    const P = A.plot(box, { x: { min: 0, max: m.nb * BIN, label: T('Missing mass (GeV)', 'Masa que falta (GeV)') }, y: { min: 0, max: y1, label: T(`Answers per ${A.num(BIN)} GeV`, `Respostas por ${A.num(BIN)} GeV`) }, height: box.clientWidth < 480 ? 320 : 380, label: T('Missing mass in many simulated decays', 'Masa que falta en moitas desintegracións simuladas') });
    P.vband(m.top, m.nb * BIN + 0.2, C.stone);
    P.hist(m.edges, m.other, OTHER).hist(m.edges, m.wrong, WRONG, { base: m.other }).hist(m.edges, m.right, C.signal, { base: m.other.map((x, i) => x + m.wrong[i]) });
    P.line(m.guess.flatMap((n, i) => [[m.edges[i], n], [m.edges[i + 1], n]]), C.ink, { width: 1.8, dash: '6 4' });
    const left = st.mpsi > 0.5 * m.nb * BIN; P.vline(st.mpsi, { color: C.sector, dash: '7 5', width: 1.8 }).text(st.mpsi, null, 'm_{ψ}', { anchor: left ? 'end' : 'start', dx: left ? -7 : 7, py: P.pad.t + (left ? 14 : 32) });
    if (!left) P.stamp(T('Simulated', 'Simulado')); else P.text(0, null, T('Simulated', 'Simulado'), { dx: 8, py: P.pad.t + 14, color: '#7a868f', size: 13 });
    P.hover(x => { const i = Math.min(m.nb - 1, Math.floor(x / BIN)); return [`${fix(m.edges[i], 2)}–${fix(m.edges[i + 1], 2)} GeV`, A.t(T('right answers: ', 'respostas correctas: ')) + m.right[i], ...(st.sol === 'right' ? [] : [A.t(T('wrong answers: ', 'respostas equivocadas: ')) + m.wrong[i]]), ...(st.bkg > 0 ? [A.t(T('background: ', 'fondo: ')) + A.num(m.other[i], 0)] : []), A.t(T('without the resonance: ', 'sen a resonancia: ')) + m.guess[i]]; });
  }

  const same = s => T(s, s);
  A.register({
    id: 'dark-baryon',
    tab: T('Dark baryons', 'Barións escuros'), tag: T('LHCb · the mass of the unseen', 'LHCb · a masa do que non se ve'),
    title: T('Weighing an invisible baryon at LHCb', 'Como pesar un barión invisible en LHCb'),
    blurb: T('Some theories of dark matter say that particles with a b quark sometimes decay to a dark baryon, which crosses the detector unseen. How do you weigh something you cannot see? If the decaying particle, a Λ_{b}, comes from a heavier one, the Σ_{b}, the slow pion born with it gives the missing clue.',
      'Algunhas teorías da materia escura din que as partículas cun quark b se desintegran ás veces nun barión escuro, que atravesa o detector sen ser visto. Como se pesa algo que non se ve? Se a partícula que se desintegra, un Λ_{b}, vén doutra máis pesada, o Σ_{b}, o pión lento que nace con ela dá a pista que falta.'),
    work: { en: 'I was corresponding author of a 2021 study of how LHCb could look for these decays, and co-supervised a 2024 PhD thesis that searched for them with this method.', gl: 'fun autor de correspondencia dun estudo de 2021 sobre como podería buscar LHCb estas desintegracións, e codirixín unha tese de 2024 que as buscou con este método.' },
    presets: [
      { label: T('Realistic', 'Realista'), set: {} },
      { label: T('Perfect vertices', 'Vértices perfectos'), set: { blur: 0, bkg: 0 } },
      { label: T('Heavy dark baryon', 'Barión escuro pesado'), set: { mpsi: 4.3 } },
      { label: T('Light dark baryon', 'Barión escuro lixeiro'), set: { mpsi: 1.2 } },
      { label: T('With a D meson', 'Cun mesón D'), set: { mode: 'DK', mpsi: 2.6 } }],
    params: [
      { id: 'mpsi', label: T('Dark baryon mass m_{ψ}', 'Masa do barión escuro m_{ψ}'), unit: 'GeV', min: PSI[0], max: PSI[1], value: 3, step: 0.01, digits: 3 },
      { id: 'mode', type: 'choice', label: T('Λ_{b} decay', 'Desintegración do Λ_{b}'), value: 'Kpi', options: [{ value: 'Kpi', label: same('ψ K^{+}π^{−}') }, { value: 'pipi', label: same('ψ π^{+}π^{−}') }, { value: 'DK', label: same('ψ D^{−}K^{+}') }, { value: 'Dpi', label: same('ψ D^{−}π^{+}') }], hint: T('Visible particles that come with the dark baryon. With a D meson there is less energy left, so ψ has to be lighter.', 'Partículas visibles que acompañan o barión escuro. Cun mesón D queda menos enerxía, e o ψ ten que ser máis lixeiro.') },
      { id: 'res', type: 'choice', label: T('Parent resonance', 'Resonancia nai'), value: 'S', options: [{ value: 'S', label: same('Σ_{b}^{±}') }, { value: 'Sx', label: same('Σ_{b}*^{±}') }] },
      { id: 'blur', label: T('Error of the vertices', 'Erro dos vértices'), min: 0, max: 3, value: 1, step: 0.05, fmt: v => v === 0 ? A.t(T('perfect', 'perfectos')) : '×' + A.num(v, 2), hint: T('×1 is typical of LHCb: about 0.02 mm across the beam and 0.2 mm along it.', '×1 é o valor típico de LHCb: uns 0,02 mm en perpendicular ao feixe e 0,2 mm ao longo del.') },
      { id: 'sol', type: 'choice', label: T('Answer used', 'Resposta usada'), value: 'both', options: [{ value: 'both', label: T('Both', 'As dúas') }, { value: 'low', label: T('Smaller', 'A menor') }, { value: 'high', label: T('Larger', 'A maior') }, { value: 'right', label: T('Right one', 'A correcta') }], hint: T('Only a simulation knows which one is right.', 'Só unha simulación sabe cal é a correcta.') },
      { id: 'bkg', label: T('Background', 'Fondo'), min: 0, max: 3, value: 0.5, step: 0.1, fmt: v => A.num(v, 1) + A.t(T(' per decay', ' por desintegración')), hint: T('Ordinary decays that lose other particles, with a pion from elsewhere in the collision. Schematic.', 'Desintegracións ordinarias que perden outras partículas, cun pión doutra parte da colisión. Esquemático.') }],
    constrain(s) { s.mpsi = Math.min(s.mpsi, Math.floor((limit(s.mode) - 0.02) * 100) / 100); },
    compute,
    readouts(st, m) {
      const c = m.c, no = T('no solution', 'sen solución'), and = A.t(T(' and ', ' e '));
      return [
        { label: T('Λ_{b} momentum: two answers', 'Momento do Λ_{b}: dúas respostas'), value: c.s ? c.s.map(gev).join(and) + ' GeV' : no, note: T(`in this decay; true value ${gev(m.ev.ev.p)} GeV`, `nesta desintegración; valor real, ${gev(m.ev.ev.p)} GeV`) },
        { label: T('Missing mass from each', 'Masa que falta con cada unha'), value: c.s ? c.mm.map(m2t).join(and) + ' GeV' : no, note: c.s && c.mm.some(x => !(x > 0)) ? T(`m_{ψ} is ${A.num(st.mpsi, 2)} GeV; a dash means impossible`, `m_{ψ} é ${A.num(st.mpsi, 2)} GeV; un guión indica un valor imposible`) : T(`m_{ψ} is ${A.num(st.mpsi, 2)} GeV`, `m_{ψ} é ${A.num(st.mpsi, 2)} GeV`), hot: true },
        { label: T('Smallest Λ_{b}π mass, m_{min}', 'Menor masa Λ_{b}π, m_{min}'), value: fix(m.mmin, 3) + ' GeV', note: T(`${sname(m)}: ${fix(m.ev.ev.M0, 3)} GeV`, `${sname(m)}: ${fix(m.ev.ev.M0, 3)} GeV`) },
        { label: T('Decays with no solution', 'Desintegracións sen solución'), value: pct(m.none), note: T(`of ${A.num(m.n, 0)} simulated`, `de ${A.num(m.n, 0)} simuladas`) },
        { label: T('Width of the peak', 'Anchura do pico'), value: '±' + A.num(m.half, 2) + ' GeV', note: T(`holds 68% of the right answers; middle at ${A.num(m.mid, 2)} GeV`, `contén o 68% das respostas correctas; centro en ${A.num(m.mid, 2)} GeV`) }];
    },
    panels: [
      { title: T('What the detector sees, and what it does not', 'O que ve o detector e o que non'), span: 'full',
        caption: T('One simulated decay with its true distances and times. The Σ_{b} breaks up where it is born, into a slow pion and a Λ_{b}. The Λ_{b} flies a few millimetres and decays. Drag to rotate; the buttons change the camera.', 'Unha desintegración simulada, coas súas distancias e tempos reais. O Σ_{b} desfaise onde nace, nun pión lento e un Λ_{b}. O Λ_{b} voa uns milímetros e desintégrase. Arrastra para xirar; os botóns cambian a cámara.'),
        key: [{ color: LCOL, type: 'line', label: 'Λ_{b}' }, { color: PCOL, type: 'line', label: T('Slow pion', 'Pión lento') }, { color: N.hadron, type: 'line', label: T('Visible hadrons', 'Hadróns visibles') }, { color: C.sectorNavy, type: 'dash', label: T('Dark baryon ψ', 'Barión escuro ψ') }, { color: N.track, type: 'line', label: T('Other particles', 'Outras partículas') }],
        draw: drawEvent },
      { title: T('One equation, two answers', 'Unha ecuación, dúas respostas'), span: 'half',
        caption: T('For the decay above: the mass of the Λ_{b} and the pion together, for each momentum the Λ_{b} could have. It has to equal the Σ_{b} mass, and the curve gets there twice.', 'Para a desintegración de arriba: a masa conxunta do Λ_{b} e o pión, para cada momento que podería ter o Λ_{b}. Ten que ser a masa do Σ_{b}, e a curva chega a ela dúas veces.'),
        key: [{ color: C.signal, type: 'dot', label: T('Right answer', 'Resposta correcta') }, { color: WRONG, type: 'dot', label: T('Wrong answer', 'Resposta equivocada') }, { color: C.sand, label: T('Natural width of the Σ_{b}', 'Anchura natural do Σ_{b}') }], draw: drawMass },
      { title: T('Two answers, two missing masses', 'Dúas respostas, dúas masas'), span: 'half',
        caption: T('For the same decay: subtract the visible hadrons from the Λ_{b}, and what is left is ψ. Each momentum gives a different mass; the right one lands near m_{ψ}.', 'Para a mesma desintegración: réstanselle ao Λ_{b} os hadróns visibles, e o que queda é o ψ. Cada momento dá unha masa distinta; o correcto cae preto de m_{ψ}.'),
        key: [{ color: C.signal, type: 'dot', label: T('Right answer', 'Resposta correcta') }, { color: WRONG, type: 'dot', label: T('Wrong answer', 'Resposta equivocada') }, { color: C.sector, type: 'dash', label: T('Mass of ψ', 'Masa do ψ') }], draw: drawMiss },
      { title: T('Many decays: a peak at the mass of the dark baryon', 'Moitas desintegracións: un pico na masa do barión escuro'), span: 'full',
        caption: T('The right answers pile up at m_{ψ}; the wrong ones and the background spread out. The dashed line shows the same decays without the help of the resonance: every Λ_{b} is given the average momentum, and the peak becomes much lower and wider. Grey: above the largest mass the decay allows.', 'As respostas correctas amoréanse en m_{ψ}; as equivocadas e o fondo espállanse. A liña descontinua mostra as mesmas desintegracións sen a axuda da resonancia: a todos os Λ_{b} se lles pon o momento medio, e o pico queda moito máis baixo e ancho. En gris: por riba da maior masa que permite a desintegración.'),
        key: st => [{ color: C.signal, label: T('Right answers', 'Respostas correctas') }, ...(st.sol === 'right' ? [] : [{ color: WRONG, label: T('Wrong answers', 'Respostas equivocadas') }]), ...(st.bkg > 0 ? [{ color: OTHER, label: T('Background', 'Fondo') }] : []), { color: C.ink, type: 'dash', label: T('Without the resonance', 'Sen a resonancia') }], draw: drawPeak }],
    physics: {
      en: `<p><b>What it is.</b> In the idea known as B-mesogenesis, particles with a b quark sometimes decay to ordinary hadrons and a dark baryon ψ. The same decays would explain the dark matter and why there is more matter than antimatter. The mass of ψ has to lie between about 0.94 and 4.43 GeV.</p>
<p><b>What is missing.</b> LHCb measures where the Λ<sub>b</sub> is born and where it decays, and so its direction. It does not measure its momentum p, because ψ takes part of it away.</p>
<p><b>How the pion helps.</b> Some Λ<sub>b</sub> come from Σ<sub>b</sub><sup>±</sup> → Λ<sub>b</sub>π<sup>±</sup>. The pion is measured and the Σ<sub>b</sub> mass is known, so the masses must match:</p>
<p class="eq">(E<sub>π</sub> + E<sub>Λ</sub>)² − (<b>p</b><sub>π</sub> + <b>p</b><sub>Λ</sub>)² = m<sub>Σ</sub>²</p>
<p>With θ the angle between the two and Δ² = m<sub>Σ</sub>² − m<sub>π</sub>² − m<sub>Λ</sub>², this is a quadratic equation for p:</p>
<p class="eq">4(E<sub>π</sub>² − p<sub>π</sub>² cos²θ) p² − 4p<sub>π</sub>Δ² cosθ p + 4E<sub>π</sub>²m<sub>Λ</sub>² − Δ⁴ = 0</p>
<p>It has two solutions. Seen from the Λ<sub>b</sub>, the pion left either forwards (smaller p) or backwards (larger p), and both give the same mass. Each solution gives a missing mass:</p>
<p class="eq">m<sub>miss</sub>² = (P<sub>Λ</sub> − P<sub>visible</sub>)²</p>
<p><b>When there is no solution.</b> For a given pion and direction, the Λ<sub>b</sub>π mass cannot be smaller than</p>
<p class="eq">m<sub>min</sub>² = m<sub>Λ</sub>² + m<sub>π</sub>² + 2m<sub>Λ</sub> √(E<sub>π</sub>² − p<sub>π</sub>² cos²θ)</p>
<p>If m<sub>min</sub> comes out above m<sub>Σ</sub>, the curve never reaches the line. The errors of the vertices do this, and so does the natural width of the Σ<sub>b</sub>, which remains even with a perfect detector.</p>
<p><b>Why it is worth it.</b> According to the 2021 study, about a third of the Λ<sub>b</sub> come from a Σ<sub>b</sub> or Σ<sub>b</sub>*, and after the selection there is about one with this tag for every ten without it. In exchange, the signal becomes a peak. The study finds that the upgraded LHCb could reach decays as rare as one in 100,000, or rarer, over the whole mass range.</p>`,
      gl: `<p><b>Que é.</b> Na idea coñecida como B-mesoxénese, as partículas cun quark b desintégranse ás veces en hadróns ordinarios e un barión escuro ψ. As mesmas desintegracións explicarían a materia escura e por que hai máis materia ca antimateria. A masa do ψ ten que estar entre uns 0,94 e 4,43 GeV.</p>
<p><b>O que falta.</b> LHCb mide onde nace o Λ<sub>b</sub> e onde se desintegra, e polo tanto a súa dirección. Non mide o seu momento p, porque o ψ leva unha parte.</p>
<p><b>Como axuda o pión.</b> Algúns Λ<sub>b</sub> veñen de Σ<sub>b</sub><sup>±</sup> → Λ<sub>b</sub>π<sup>±</sup>. O pión mídese e a masa do Σ<sub>b</sub> coñécese, así que as masas teñen que cadrar:</p>
<p class="eq">(E<sub>π</sub> + E<sub>Λ</sub>)² − (<b>p</b><sub>π</sub> + <b>p</b><sub>Λ</sub>)² = m<sub>Σ</sub>²</p>
<p>Se θ é o ángulo entre os dous e Δ² = m<sub>Σ</sub>² − m<sub>π</sub>² − m<sub>Λ</sub>², isto é unha ecuación de segundo grao para p:</p>
<p class="eq">4(E<sub>π</sub>² − p<sub>π</sub>² cos²θ) p² − 4p<sub>π</sub>Δ² cosθ p + 4E<sub>π</sub>²m<sub>Λ</sub>² − Δ⁴ = 0</p>
<p>Ten dúas solucións. Visto desde o Λ<sub>b</sub>, o pión saíu cara a adiante (p menor) ou cara a atrás (p maior), e os dous casos dan a mesma masa. Cada solución dá unha masa que falta:</p>
<p class="eq">m<sub>falta</sub>² = (P<sub>Λ</sub> − P<sub>visible</sub>)²</p>
<p><b>Cando non hai solución.</b> Para un pión e unha dirección dados, a masa Λ<sub>b</sub>π non pode ser menor ca</p>
<p class="eq">m<sub>min</sub>² = m<sub>Λ</sub>² + m<sub>π</sub>² + 2m<sub>Λ</sub> √(E<sub>π</sub>² − p<sub>π</sub>² cos²θ)</p>
<p>Se m<sub>min</sub> sae por riba de m<sub>Σ</sub>, a curva nunca chega á liña. Isto pasa polos erros dos vértices e tamén pola anchura natural do Σ<sub>b</sub>, que non desaparece nin cun detector perfecto.</p>
<p><b>Por que paga a pena.</b> Segundo o estudo de 2021, arredor dun terzo dos Λ<sub>b</sub> veñen dun Σ<sub>b</sub> ou dun Σ<sub>b</sub>*, e tras a selección queda máis ou menos un con esta etiqueta por cada dez sen ela. A cambio, o sinal convértese nun pico. O estudo conclúe que o LHCb mellorado podería chegar a desintegracións tan raras como unha de cada 100&nbsp;000, ou máis raras aínda, en todo o rango de masas.</p>` },
    caveat: T('This is a simplified model, not an official LHCb result. Everything in the pictures is computed in your browser from a toy simulation; only the numbers in the last paragraph of the explanation and the mass range of ψ come from the 2021 paper. The Σ_{b} have rapidity 2 to 4.5, fewer at high values, and a mean transverse momentum of 5.5 GeV. The Λ_{b} decays follow phase space. The visible tracks must have 2 < η < 5 and more than 2 GeV, and the Λ_{b} must fly at least 3 mm. Momenta are measured to 0.5%, and the vertex errors are typical values, not a detector simulation. Track directions are taken as exact. The D meson counts as one measured particle. There is no trigger or particle identification. The background is schematic: the total mass of its lost particles is spread evenly, and you choose its amount. The decay in the picture is chosen to be easy to read. The close view is stretched across the beam by the factor written on it, the magnet is a single sideways kick, and the other particles are random.',
      'Este é un modelo simplificado, non un resultado oficial de LHCb. Todo o que hai nas figuras calcúlase no teu navegador cunha simulación sinxela; só os números do último parágrafo da explicación e o rango de masas do ψ veñen do artigo de 2021. Os Σ_{b} teñen rapidez de 2 a 4,5, con menos nos valores altos, e un momento transversal medio de 5,5 GeV. As desintegracións do Λ_{b} seguen o espazo de fases. As trazas visibles deben ter 2 < η < 5 e máis de 2 GeV, e o Λ_{b} ten que voar polo menos 3 mm. Os momentos mídense cun erro do 0,5%, e os erros dos vértices son valores típicos, non unha simulación do detector. As direccións das trazas tómanse como exactas. O mesón D conta como unha soa partícula medida. Non hai trigger nin identificación de partículas. O fondo é esquemático: a masa total das partículas que perde repártese por igual, e a cantidade escóllela ti. A desintegración do debuxo está escollida para que se lea ben. A vista próxima está estirada en perpendicular ao feixe polo factor que leva escrito, o imán é un único empurrón lateral e as outras partículas son aleatorias.'),
    refs: [
      { text: 'A. Brea Rodríguez et al., Prospects on searches for baryonic dark matter produced in b-hadron decays at LHCb, Eur. Phys. J. C 81 (2021) 964', url: 'https://arxiv.org/abs/2106.12870' },
      { text: 'S. López Soliño, New approaches to the direct search of BSM physics with Codex-b and LHCb experiments, PhD thesis, USC (2024)', url: 'https://hdl.handle.net/10347/38874' },
      { text: 'S. Stone, L. Zhang, Method of studying Λ_{b}^{0} decays with one missing particle, Adv. High Energy Phys. 2014 (2014) 931257', url: 'https://arxiv.org/abs/1402.4205' },
      { text: 'G. Alonso-Álvarez, G. Elor, M. Escudero, Collider signals of baryogenesis and dark matter from B mesons: a roadmap to discovery, Phys. Rev. D 104 (2021) 035028', url: 'https://arxiv.org/abs/2101.02706' }]
  });
  /* for numerical tests in node only */
  if (typeof module !== 'undefined') module.exports = { solve, smallest, pairMass, miss2, sample, reconstruct, compute, limit, MODES, RESO, ML, MPI };
})();
