/* Axion-like particles to two photons at LHCb.
   Calibrated to arXiv:2507.14390 (figures 1 and 2, read by eye) with the ALP model of arXiv:1810.09452. */
(function () {
  'use strict';
  const A = window.Applets, C = A.C;
  const M0 = 4.9, M1 = 19.4, L0 = 2.1, N0 = 10, E0 = 80 / 3, F0 = 0.05, F1 = 20, ALPHA = 1 / 137.036;
  const RES = 0.02, FINE = 0.025, NF = Math.round((M1 - M0) / FINE), GROUP = 10, NB = NF / GROUP;

  /* ---------- published figures, read by eye ---------- */
  /* figure 1 left: candidates per 0.04 GeV in 2.1 fb-1 */
  const DENS = [[4.9, 3100], [5.25, 3600], [5.5, 4000], [6, 4350], [6.4, 4450], [6.75, 4250], [7, 4000], [7.5, 3450], [8, 2800], [8.75, 1650], [9.5, 850], [10, 500], [11, 200], [12, 90], [13, 45], [14, 22], [15, 12], [17.5, 5], [19.4, 3]];
  /* figure 1 right: expected 95% limit on sigma x B, pb */
  const LIM = [[4.9, 700], [5.1, 550], [5.5, 400], [6.25, 340], [7.5, 300], [8.75, 280], [10, 220], [11.25, 130], [12.5, 90], [13.75, 60], [15, 40], [17.5, 35], [18.75, 50], [19.4, 150]];
  /* figure 2: excluded f_a (TeV) below this value, c1=c2=c3=10 */
  const FLIM = [[4.9, .28], [5.5, .33], [6.5, .40], [7.5, .38], [8.5, .42], [10, .48], [11.5, .60], [12.5, .70], [14, .85], [15, 1.0], [16.5, 1.1], [18, 1.05], [19.4, .5]];
  const ATLAS = [[10, 8], [19.4, 13]];
  /* efficiency x acceptance, 1e-4: smooth curve through 2 sqrt(B) / (limit x 2.1 fb-1) from the tables above */
  const EPS = [[4.9, 3.4], [5.5, 5.1], [6, 6.3], [6.75, 7.3], [7.5, 7.4], [8.25, 6.8], [9, 5.8], [10, 5.0], [11, 4.65], [12.5, 4.5], [14, 4.6], [15, 4.6], [16.5, 4.1], [17.5, 3.7], [18.2, 3.0], [19.4, 1.25]];
  /* smooth monotone (PCHIP) interpolation in log y */
  const pchip = tab => {
    const x = tab.map(p => p[0]), y = tab.map(p => Math.log(p[1])), n = x.length, h = [], d = [], s = new Array(n).fill(0);
    for (let i = 0; i < n - 1; i++) { h[i] = x[i + 1] - x[i]; d[i] = (y[i + 1] - y[i]) / h[i]; }
    for (let i = 1; i < n - 1; i++) if (d[i - 1] * d[i] > 0) { const a = 2 * h[i] + h[i - 1], b = h[i] + 2 * h[i - 1]; s[i] = (a + b) / (a / d[i - 1] + b / d[i]); }
    s[0] = d[0]; s[n - 1] = d[n - 2];
    return v => { v = A.clamp(v, x[0], x[n - 1]); let i = 0; while (i < n - 2 && v > x[i + 1]) i++; const t = (v - x[i]) / h[i], u = 1 - t; return Math.exp(u * u * (1 + 2 * t) * y[i] + t * t * (3 - 2 * t) * y[i + 1] + h[i] * t * u * (u * s[i] - t * s[i + 1])); };
  };
  const dens = pchip(DENS), eps = m => epsRaw(m) * 1e-4, epsRaw = pchip(EPS), limit = pchip(LIM);
  /* sigma x B at f = 1 TeV for the benchmark: straight line in log-log through limit x f_lim^2, pb */
  const sigRef = m => 45.4 * (m / 10) ** -0.175;

  /* ---------- theory ---------- */
  /* two-loop alpha_s, 5 flavours, alpha_s(91.19 GeV) = 0.118, integrated once on a grid in ln m */
  const nf = 5, b0 = (33 - 2 * nf) / (12 * Math.PI), b1 = (153 - 19 * nf) / (24 * Math.PI ** 2);
  const asTab = (() => { const f = a => -2 * (b0 * a * a + b1 * a ** 3), lo = Math.log(4), hi = Math.log(91.19), n = 300, h = (lo - hi) / n; let a = 0.118; const T = [[91.19, a]]; for (let i = 1; i <= n; i++) { const k1 = f(a), k2 = f(a + h * k1 / 2), k3 = f(a + h * k2 / 2), k4 = f(a + h * k3); a += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6; T.push([Math.exp(hi + i * h), a]); } return T.reverse(); })();
  const alphaS = m => A.interp(asTab, m, { logx: true });
  const EA = 97 / 4 - 7 * nf / 6, B0 = 11 / 4 - nf / 6, B1 = 51 / 8 - 19 * nf / 24;
  const Kgg = m => { const x = alphaS(m) / Math.PI; return 1 + x * EA + x * x * EA * (0.75 * EA + B1 / B0); };
  /* widths in GeV, f in TeV */
  const gamGG = (m, f, N) => Kgg(m) * alphaS(m) ** 2 * N * N * m ** 3 / (8 * Math.PI ** 3 * (f * 1000) ** 2);
  const gamAA = (m, f, E) => ALPHA ** 2 * E * E * m ** 3 / (64 * Math.PI ** 3 * (f * 1000) ** 2);
  const brAA = (m, N, E) => { const g = gamGG(m, 1, N), a = gamAA(m, 1, E); return a / (a + g); };
  const sigB = (m, f, N, E) => sigRef(m) * (N / N0) ** 2 / (f * f) * brAA(m, N, E) / brAA(m, N0, E0);

  /* ---------- counting in a window of two resolutions around the mass, inside the search range ---------- */
  const cdf = z => 0.5 * (1 + A.erf(z / Math.SQRT2));
  const inWin = (m, s) => { const a = Math.max(M0, m - 2 * s), b = Math.min(M1, m + 2 * s); let q = 0; const n = 40; for (let i = 0; i < n; i++) q += dens(a + (b - a) * (i + 0.5) / n); return { b: q / n * (b - a) / 0.04 / L0, s: cdf((b - m) / s) - cdf((a - m) / s) }; };
  const GRID = A.lin(M0, M1, 87).map(m => ({ m, w: inWin(m, RES * m), e: eps(m), sr: sigRef(m) }));
  /* f_a (TeV) at which S = 2 sqrt(B) */
  const reachAt = (g, N, E, L) => Math.sqrt(sigB(g.m, 1, N, E) * g.e * g.w.s * L * 1000 / (2 * Math.sqrt(g.w.b * L)));

  function compute(st, { rng }) {
    const { mass: m, f, E, N, lumi: L } = st;
    const gg = gamGG(m, f, N), aa = gamAA(m, f, E), width = gg + aa, br = aa / width;
    const sig = Math.hypot(RES * m, width / 2.355), sb = sigB(m, f, N, E), nSig = sb * L * 1000 * eps(m);
    const w = inWin(m, sig), S = nSig * w.s, B = w.b * L;
    /* one fine-binned toy data set, shared by the spectrum and the zoom */
    const fb = new Array(NF), fs = new Array(NF), fd = new Array(NF); let lo = cdf((M0 - m) / sig);
    for (let i = 0; i < NF; i++) { const hi = cdf((M0 + (i + 1) * FINE - m) / sig); fs[i] = nSig * Math.max(0, hi - lo); lo = hi; fb[i] = DB[i] * L; fd[i] = A.poisson(fb[i] + fs[i], rng(100 + i)); }
    const pack = (i0, n, k) => { const e = [], b = [], s = [], d = []; for (let j = 0; j < n; j++) { e.push(M0 + (i0 + j * k) * FINE); let x = 0, y = 0, z = 0; for (let q = i0 + j * k; q < i0 + (j + 1) * k; q++) { x += fb[q]; y += fs[q]; z += fd[q]; } b.push(x); s.push(y); d.push(z); } e.push(M0 + (i0 + n * k) * FINE); return { e, b, s, d, w: k * FINE }; };
    const all = pack(0, NB, GROUP);
    const k = Math.max(1, Math.round(0.5 * sig / FINE)), c = Math.round((m - M0) / FINE), i0 = Math.max(0, c - Math.round(12.5 * k)), i1 = Math.min(NF, c + Math.round(12.5 * k));
    const zoom = pack(i0, Math.floor((i1 - i0) / k), k);
    return { br, brg: gg / width, g: ALPHA * E / (Math.PI * f * 1000), width, sig, sb, S, B, sn: S / Math.sqrt(B), all, zoom, nSig,
      reach: GRID.map(g => [g.m, reachAt(g, N, E, L)]), event: event(m, st.pt, rng) };
  }
  const DB = Array.from({ length: NF }, (_, i) => dens(M0 + (i + 0.5) * FINE) * FINE / 0.04 / L0);

  /* one decay with both photons inside the calorimeter (clear of the beam hole) and passing the selection */
  function event(m, pt, rng) {
    let best = null;
    for (let k = 0; k < 400; k++) {
      const r = rng(5000 + k), y = 2.4 + 1.0 * r(), mt = Math.hypot(m, pt), up = r() < 0.5 ? 1 : -1, tilt = 0.5 * (r() - 0.5);
      const P = [mt * Math.cosh(y), pt * Math.sin(tilt), up * pt * Math.cos(tilt), mt * Math.sinh(y)];
      const ph = A.v4.decay(P, 0, 0, r).map(v => ({ v, e: v[0], pt: A.v4.pt(v), eta: A.v4.eta(v), sx: v[1] / v[3], sy: v[2] / v[3] }));
      const ok = ph.every(g => g.v[3] > 0 && g.eta > 2 && g.eta < 5 && g.pt > 3 && g.e > 6 && Math.abs(g.sy) < 0.24 && Math.abs(g.sx) < 0.29 && Math.max(Math.abs(g.sx), Math.abs(g.sy)) > 0.042);
      if (!ok) continue;
      const a = ph[0].v, b = ph[1].v, ang = Math.acos(A.clamp((a[1] * b[1] + a[2] * b[2] + a[3] * b[3]) / (a[0] * b[0]), -1, 1));
      const bal = Math.min(ph[0].e, ph[1].e) / Math.max(ph[0].e, ph[1].e), flat = Math.max(...ph.map(g => Math.abs(g.v[1]) / g.pt)), gap = Math.abs(ph[0].sy - ph[1].sy);
      const ev = { P, m, ph: ph.sort((p, q) => q.sy - p.sy), ang, y };
      if (flat < 0.6 && gap > 0.06 && bal > 0.25) { best = ev; break; }
      best = best || ev;
    }
    if (!best) return null;
    best.key = best.ph.map(g => g.v.map(x => x.toFixed(3)).join()).join(';');
    best.ph.forEach(g => { g.hit = [ECAL * g.sx, ECAL * g.sy, ECAL]; g.t = Math.hypot(...g.hit) / A.LIGHT; });
    best.cells = cells(best.ph); best.tracks = tracks(rng);
    return best;
  }
  /* energy shared among calorimeter cells of 12 cm, falling exponentially with the distance to the photon; cells below 0.3 GeV stay dark */
  const ECAL = A.detector.lhcbZ.ecal, CELL = 12, HCELL = CELL / 2;
  function cells(ph) {
    const L = [];
    ph.forEach(g => {
      const i0 = Math.floor(g.hit[0] / CELL), j0 = Math.floor(g.hit[1] / CELL), c = []; let sum = 0;
      for (let i = i0 - 5; i <= i0 + 5; i++) for (let j = j0 - 5; j <= j0 + 5; j++) { const x = (i + 0.5) * CELL, y = (j + 0.5) * CELL, w = Math.exp(-Math.hypot(x - g.hit[0], y - g.hit[1]) / 9); sum += w; if (Math.abs(x) < 390 && Math.abs(y) < 315 && !(Math.abs(x) < 30 && Math.abs(y) < 30)) c.push({ x, y, w, t: g.t }); }
      for (const q of c) { q.e = q.w / sum * g.e; if (q.e > 0.3) L.push(q); }
    });
    return L;
  }
  /* other charged particles of the same collision: pions in the acceptance, bent sideways between 3 and 7.6 m */
  function tracks(rng) {
    const r = rng(9000), T = [], H = A.detector.lhcbZ.hcal;
    for (let i = 0; i < 400 && T.length < 30; i++) {
      const eta = 2 + 2.7 * r(), pt = 0.3 + 0.7 * A.expo(r), f = 2 * Math.PI * r(), q = r() < 0.5 ? 1 : -1, p = [pt * Math.cos(f), pt * Math.sin(f), pt * Math.sinh(eta)], P = Math.hypot(...p);
      if (P < 4 || Math.abs(p[1] / p[2]) > 0.23 || Math.abs(p[0] / p[2]) > 0.27) continue;
      const [a, b, c] = A.detector.lhcbPath(p, q, [0, 0, 0], H), at = (u, v, z) => u.map((x, k) => x + (v[k] - x) * (z - u[2]) / (v[2] - u[2])), s = at(a, b, 300), e = at(b, c, 760);
      /* a parabola through the field instead of a sharp corner: same directions before and after */
      const pts = [a, ...A.lin(0, 1, 10).map(u => [0, 1, 2].map(k => (1 - u) ** 2 * s[k] + 2 * u * (1 - u) * b[k] + u * u * e[k])), c];
      if (Math.abs(c[0]) > 400) continue;
      const v = A.LIGHT * P / Math.hypot(P, 0.1396), hits = [A.detector.lhcbZ.ut, ...A.detector.lhcbZ.tracker].map(z => z < 300 ? at(a, b, z) : at(b, c, z)).map(h => ({ h, t: Math.hypot(...h) / v }));
      T.push({ pts, v, hits });
    }
    return T;
  }

  /* ---------- text helpers ---------- */
  const gev = (v, n = 3) => A.sig(v, n) + ' GeV';
  const lumiTxt = L => A.sig(L, 2) + ' fb^{−1}';
  const cnt = v => v < 0.05 ? (v === 0 ? '0' : '< ' + A.num(0.1, 1)) : v < 10 ? A.num(v, 1) : v < 1e5 ? A.num(+v.toPrecision(3), 0) : A.sig(v, 2);
  const oneIn = v => v > 0.5 ? '' : v > 0 ? A.t({ en: 'about 1 decay in ', gl: 'arredor de 1 de cada ' }) + A.num(+(1 / v).toPrecision(2), 0) : A.t({ en: 'never', gl: 'nunca' });
  const SIM = { en: 'Simulated', gl: 'Simulado' };

  /* ---------- drawing ---------- */
  function box(host, title) { const d = document.createElement('div'), p = document.createElement('p'), c = document.createElement('div'); p.className = 'cap'; p.style.color = C.ink; p.innerHTML = A.html(title); c.className = 'canvas'; c.style.marginTop = '4px'; d.append(p, c); host.append(d); return c; }

  function drawLead(host, st, md) {
    const W = host.clientWidth || 600, two = W >= 640;
    host.replaceChildren(); host.style.display = 'grid'; host.style.gap = two ? '0 18px' : '14px'; host.style.gridTemplateColumns = two ? 'minmax(0,1.3fr) minmax(0,1fr)' : 'minmax(0,1fr)';
    const h1 = box(host, { en: 'The whole mass spectrum', gl: 'Todo o espectro de masas' }), h2 = box(host, { en: 'Zoom on the peak, background subtracted', gl: 'Ampliación do pico, co fondo restado' });
    const a = md.all, log = st.scale === 'log', top = Math.max(...a.b.map((b, i) => Math.max(b + a.s[i], a.d[i])));
    const H = two ? 370 : 290;
    const p = A.plot(h1, { height: H, pad: { l: 70 }, label: { en: 'Simulated diphoton mass spectrum', gl: 'Espectro simulado da masa dos dous fotóns' },
      x: { min: M0, max: M1, ticks: [5, 7.5, 10, 12.5, 15, 17.5], label: { en: 'Mass of the two photons, m_{γγ} (GeV)', gl: 'Masa dos dous fotóns, m_{γγ} (GeV)' } },
      y: { min: log ? Math.max(0.4, Math.min(...a.b) * 0.35) : 0, max: log ? top * 6 : top * 1.2, log, label: { en: 'Candidates per 0.25 GeV', gl: 'Candidatos por cada 0,25 GeV' } } });
    const z = md.zoom;
    p.vband(z.e[0], z.e[z.e.length - 1], C.stone);
    p.hist(a.e, a.b, C.bkg, { opacity: 0.45 }).hist(a.e, a.s, C.signal, { base: a.b, opacity: 0.9 });
    p.points(a.d.map((d, i) => [(a.e[i] + a.e[i + 1]) / 2, d]), { r: 2.1 }).stamp(SIM);
    p.text(A.clamp(st.mass, 6.3, 18.1), null, { en: 'zoom', gl: 'ampliación' }, { anchor: 'middle', py: p.pad.t + 34, color: C.muted });
    p.hover(x => { const i = A.clamp(Math.floor((x - M0) / a.w), 0, NB - 1); return [`${A.num(a.e[i], 2)}–${A.num(a.e[i + 1], 2)} GeV`, A.t({ en: 'data: ', gl: 'datos: ' }) + cnt(a.d[i]), A.t({ en: 'background: ', gl: 'fondo: ' }) + cnt(a.b[i]), A.t({ en: 'ALP signal: ', gl: 'sinal da ALP: ' }) + cnt(a.s[i])]; });
    p.onPick(x => A.set({ mass: +x.toFixed(1) }));

    const n = z.b.length, mid = i => (z.e[i] + z.e[i + 1]) / 2, dif = z.d.map((d, i) => d - z.b[i]), sd = z.b.map(Math.sqrt), er = z.d.map(d => Math.sqrt(Math.max(d, 1)));
    const up = Math.max(...dif.map((d, i) => d + er[i]), ...z.s.map((s, i) => s + 1.5 * sd[i]), 2.6 * Math.max(...sd)), dn = Math.min(...dif.map((d, i) => d - er[i]), -2.2 * Math.max(...sd));
    const q = A.plot(h2, { height: two ? H : 270, pad: { l: 70 }, label: { en: 'Candidates minus background around the ALP mass', gl: 'Candidatos menos fondo arredor da masa da ALP' },
      x: { min: z.e[0], max: z.e[n], label: 'm_{γγ} (GeV)' },
      y: { min: dn * 1.05, max: up * 1.16, label: A.t({ en: 'Excess per ', gl: 'Exceso por cada ' }) + A.num(z.w * 1000, 0) + ' MeV' } });
    q.area(z.b.map((_, i) => [i === 0 ? z.e[0] : i === n - 1 ? z.e[n] : mid(i), sd[i]]), C.bkg, { opacity: 0.28, base: z.b.map((_, i) => [i === 0 ? z.e[0] : i === n - 1 ? z.e[n] : mid(i), -sd[i]]) });
    q.hline(0, { dash: null, width: 1 });
    const smooth = A.lin(z.e[0], z.e[n], 120).map(x => [x, md.nSig * z.w * A.normPdf(x, st.mass, md.sig)]);
    q.area(smooth, C.signal, { opacity: 0.22, base: 0 }).line(smooth, C.signal, { width: 2.5 });
    /* points with the error of the full count, not of the difference */
    let d = ''; const NS = 'http://www.w3.org/2000/svg'; const g = document.createElementNS(NS, 'g');
    dif.forEach((v, i) => { const x = q.x(mid(i)).toFixed(1); d += `M${x} ${q.y(v + er[i]).toFixed(1)}V${q.y(v - er[i]).toFixed(1)}`; });
    g.innerHTML = `<path d="${d}" stroke="${C.ink}" stroke-width="1.2" fill="none"/>` + dif.map((v, i) => `<circle cx="${q.x(mid(i)).toFixed(1)}" cy="${q.y(v).toFixed(1)}" r="2.8" fill="${C.ink}"/>`).join('');
    q.body.append(g); q.stamp(SIM);
    q.hover(x => { const i = A.clamp(Math.floor((x - z.e[0]) / z.w), 0, n - 1); return [`${A.num(z.e[i], 3)}–${A.num(z.e[i + 1], 3)} GeV`, A.t({ en: 'data: ', gl: 'datos: ' }) + cnt(z.d[i]), A.t({ en: 'background: ', gl: 'fondo: ' }) + cnt(z.b[i]) + ' ± ' + cnt(sd[i]), A.t({ en: 'ALP signal: ', gl: 'sinal da ALP: ' }) + cnt(z.s[i])]; });
  }

  /* the zoom target lies a little beyond the cluster, so that the cluster is in the middle at the largest zoom */
  const TMAX = 52, MID = [0, 20, 690];
  function drawEvent(host, st, md) {
    const ev = md.event; if (!ev) return;
    const D = A.detector.lhcbZ, main = ev.ph[0].e > ev.ph[1].e ? ev.ph[0] : ev.ph[1], tHit = Math.max(ev.ph[0].t, ev.ph[1].t);
    const deg = ev.ang * 180 / Math.PI, unit = ev.ph.map(g => g.v.slice(1).map(x => x / g.e));
    /* arc of the opening angle, 5 m from the collision */
    const arc = A.lin(0, 1, 16).map(u => [0, 1, 2].map(k => 500 * (Math.sin((1 - u) * ev.ang) * unit[0][k] + Math.sin(u * ev.ang) * unit[1][k]) / Math.sin(ev.ang)));
    A.view3d(host, { key: ev.key, Z: 760, R: 390, center: MID, focus: MID.map((c, i) => c + (main.hit[i] + (i === 2 ? 40 : 0) - c) * 8 / 7), zoomMax: 8, tMax: TMAX, dur: 7, yaw: -0.44, pitch: 0.2,
      label: { en: 'Animated LHCb collision in which an ALP turns into two photons', gl: 'Animación dunha colisión en LHCb na que unha ALP se converte en dous fotóns' },
      draw(g, t) {
        const N = g.N, view = host._view || { yaw: -0.44, pitch: 0.2 }, cy = Math.cos(view.yaw), sy = Math.sin(view.yaw), cp = Math.cos(view.pitch), sp = Math.sin(view.pitch), eye = [cy * cp, -sp, -sy * cp];
        const along = Math.abs(eye[2]) > 0.93, wideView = g.zoom < 3;
        A.detector.lhcb(g, { muon: false, labels: false });
        if (wideView && !along) {
          g.label([0, -170, 620], { en: 'magnet', gl: 'imán' }, { dy: 18 }); g.label([0, -240, 850], { en: 'trackers', gl: g.small ? 'trazas' : 'detectores de trazas' }, { dy: 18 });
          if (!g.small) g.label([0, -60, 180], { en: 'trackers', gl: 'detectores de trazas' }, { dy: 18 });
        }
        if (g.zoom < 2) g.label([0, -315, ECAL], 'ECAL', { dy: ev.ph[1].hit[1] < (g.small ? -90 : -170) && t > ev.ph[1].t ? 34 : 18 });
        /* the other particles: hits where they cross a tracker, stop in the hadronic calorimeter */
        for (const q of ev.tracks) { g.track(q.pts, t, N.track, { v: q.v, width: 1.1, alpha: 0.6 }); for (const h of q.hits) if (h.t <= t) g.dot(h.h, 1.5, N.hit, 0.6); }
        if (t < 4) g.dot([0, 0, 0], 4 + 13 * (1 - t / 4), N.flash, 0.9);
        for (const [i, p] of ev.ph.entries()) { const s = g.track([[0, 0, 0], p.hit], t, N.photon, { width: 2.6, dash: [8, 6] }); if (s.started && !s.done) { g.dot(s.at, 4.2, N.photon); g.label(s.at, 'γ', { color: '#fff', size: 15, dy: i ? 20 : -10 }); } }
        g.dot([0, 0, 0], 4.2, N.signal);
        /* calorimeter towers, far ones first; height grows with the square root of the cell energy */
        const face = (q, col) => { g.poly(q, col, 1); g.line([...q, q[0]], '#5f440b', { width: 0.6, alpha: 0.8 }); };
        const lit = ev.cells.filter(c => t > c.t).sort((a, b) => (a.x - b.x) * eye[0] + (a.y - b.y) * eye[1]);
        for (const c of lit) {
          const h = 42 * Math.sqrt(c.e) * A.clamp((t - c.t) / 3, 0.02, 1), z1 = ECAL + h, a = HCELL * 0.94, x0 = c.x - a, x1 = c.x + a, y0 = c.y - a, y1 = c.y + a, z = eye[2] > 0 ? z1 : ECAL, sx = eye[0] > 0 ? x1 : x0, s2 = eye[1] > 0 ? y1 : y0;
          face([[sx, y0, ECAL], [sx, y1, ECAL], [sx, y1, z1], [sx, y0, z1]], '#b98419'); face([[x0, s2, ECAL], [x1, s2, ECAL], [x1, s2, z1], [x0, s2, z1]], '#d2992a');
          face([[x0, y0, z], [x1, y0, z], [x1, y1, z], [x0, y1, z]], along ? mix(Math.sqrt(c.e / 12)) : '#f0c25a');
        }
        /* names last, so that they stay readable */
        if (wideView && !along) g.label([0, 0, 0], t < 6 ? { en: 'collision', gl: 'colisión' } : 'a → γγ', { color: '#fff', dy: -16, weight: 500, align: g.small ? 'left' : 'center', dx: g.small ? -8 : 0 });
        ev.ph.forEach((p, i) => { if (t > p.t + 1) g.label([p.hit[0], p.hit[1] + (i ? -46 : 46), ECAL], 'γ, ' + A.num(p.e, 0) + ' GeV', { color: '#fff', size: 14.5, weight: 500, dy: i ? 20 : -8 }); });
        if (t > tHit + 3 && g.zoom < 4) {
          if (!along) { g.line(arc, '#ffffff', { width: 1.3, alpha: 0.85 }); g.label(arc[8], A.num(deg, 1) + '°', { color: '#fff', size: 14.5, weight: 500, align: 'right', dx: -12, dy: 5 }); }
          /* fixed line at the top: the mass from what the calorimeter measured */
          const c = g.ctx, k = g.dpr, z = g.small ? 12 : 14.5, txt = `${A.t({ en: 'Mass', gl: 'Masa' })} = √[2 × ${A.num(ev.ph[0].e, 0)} × ${A.num(ev.ph[1].e, 0)} × (1 − cos ${A.num(deg, 1)}°)] ≈ ${A.num(ev.m, 1)} GeV`;
          c.font = `500 ${z * k}px Jost, "Segoe UI", Arial, sans-serif`; c.globalAlpha = 0.85; c.strokeStyle = C.dark; c.lineWidth = 4 * k; c.strokeText(txt, 14 * k, 24 * k); c.globalAlpha = 1; c.fillStyle = '#fff'; c.fillText(txt, 14 * k, 24 * k);
        }
      } });
  }
  /* cell colour seen from the front: from dim to bright gold */
  const mix = u => { const a = [110, 84, 32], b = [250, 206, 100]; u = A.clamp(u, 0, 1); return `rgb(${a.map((x, i) => Math.round(x + (b[i] - x) * u)).join()})`; };

  function drawPlane(host, st, md) {
    const p = A.plot(host, { height: 380, label: { en: 'ALP mass against decay constant', gl: 'Masa da ALP fronte á constante de desintegración' },
      x: { min: M0, max: M1, ticks: [5, 7.5, 10, 12.5, 15, 17.5], label: { en: 'ALP mass m_{a} (GeV)', gl: 'Masa da ALP m_{a} (GeV)' } },
      y: { min: F0, max: F1, log: true, ticks: [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20], label: { en: 'Decay constant f_{a} (TeV)', gl: 'Constante de desintegración f_{a} (TeV)' } } });
    p.region([[10, F0], ...ATLAS, [M1, F0]], C.stone).line([[10, F0], ...ATLAS], C.muted, { width: 1.5, dash: '6 4' });
    p.region([[M0, F0], ...FLIM, [M1, F0]], C.excl, { opacity: 0.95 });
    p.line(FLIM, '#a98f58', { width: 1.5 });
    p.line(md.reach, C.signal, { width: 2.5 });
    /* keep the two area names clear of the reach line and of the marker */
    const free = (m, dm, ys) => ys.find(y => Math.abs(Math.log(A.interp(md.reach, m) / y)) > 0.45 && !(Math.abs(st.mass - m) < dm && Math.abs(Math.log(st.f / y)) < 0.35)) || ys[0];
    p.text(14.7, free(14.7, 3.5, [6.2, 3, 1.8]), { en: 'ATLAS: excluded', gl: 'ATLAS: excluído' }, { anchor: 'middle' });
    p.text(8.1, free(8.1, 3.5, [0.1, 0.19, 0.065]), { en: 'LHCb: excluded', gl: 'LHCb: excluído' }, { anchor: 'middle' });
    const ry = A.interp(md.reach, 7.2);
    if (ry > F0 * 1.05 && ry < F1) p.text(5.1, A.clamp(Math.max(A.interp(md.reach, 5.2), ry, A.interp(md.reach, 9)), F0, F1 * 0.8), A.t({ en: 'reach, ', gl: 'alcance, ' }) + lumiTxt(st.lumi), { dy: -9 });
    p.marker(st.mass, st.f);
    p.hover((m, f) => { const r = A.interp(md.reach, m); return [`m_{a} = ${gev(m)}, f_{a} = ${A.sig(f, 2)} TeV`, A.t({ en: 'this toy sees f_{a} up to ', gl: 'este modelo ve f_{a} ata ' }) + A.sig(r, 2) + ' TeV', A.t({ en: 'LHCb 2018 excluded f_{a} up to ', gl: 'LHCb 2018 excluíu f_{a} ata ' }) + A.sig(A.interp(FLIM, m), 2) + ' TeV']; });
    p.onPick((m, f) => A.set({ mass: +m.toFixed(1), f: +f.toPrecision(3) }));
  }

  function drawBR(host, st, md) {
    const p = A.plot(host, { height: 380, label: { en: 'Branching fractions against photon coupling', gl: 'Fraccións de desintegración fronte ao acoplamento aos fotóns' },
      x: { min: 0, max: 60, ticks: [0, 15, 30, 45, 60], label: { en: 'Photon coupling E', gl: 'Acoplamento aos fotóns E' } },
      y: { min: 1e-7, max: 3, log: true, ticks: [1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1], label: { en: 'Fraction of the decays', gl: 'Fracción das desintegracións' } } });
    const X = A.lin(0, 60, 150).map((e, i) => i ? e : 0.05), ph = X.map(e => [e, brAA(st.mass, st.N, e)]), gl = ph.map(([e, b]) => [e, 1 - b]);
    p.line(gl, C.muted, { width: 2.5 }).line(ph, C.photon, { width: 3 });
    p.text(59, brAA(st.mass, st.N, 60) < .2 ? 0.45 : 0.004, { en: 'two gluons', gl: 'dous gluóns' }, { anchor: 'end', ...(brAA(st.mass, st.N, 60) < .2 ? {} : { dy: -1000 }) });
    const at = Math.max(md.br, 1.3e-7), low = st.E < 33;
    p.marker(st.E, at);
    if (md.br < .9) p.text(st.E, at, md.br > 0 ? A.t({ en: 'photons: 1 in ', gl: 'fotóns: 1 de cada ' }) + A.num(+(1 / md.br).toPrecision(2), 0) : { en: 'no photons', gl: 'sen fotóns' }, { anchor: low ? 'start' : 'end', dx: low ? 8 : -4, dy: md.br > 1e-6 ? (low ? 26 : 38) : -12 });
    p.hover(e => { const b = brAA(st.mass, st.N, Math.max(0, e)); return ['E = ' + A.num(e, 1), A.t({ en: 'photons: ', gl: 'fotóns: ' }) + A.sig(b * 100, 2) + ' %', A.t({ en: 'gluons: ', gl: 'gluóns: ' }) + A.num((1 - b) * 100, 3) + ' %']; });
    p.onPick(e => A.set({ E: Math.round(e * 10) / 10 }));
  }

  A.register({
    id: 'alp-diphoton',
    tab: { en: 'Axion-like particles', gl: 'Partículas tipo axión' },
    tag: { en: 'LHCb · diphoton peak', gl: 'LHCb · pico en difotóns' },
    title: { en: 'Axion-like particles in two photons', gl: 'Partículas tipo axión en dous fotóns' },
    blurb: {
      en: 'An axion-like particle (ALP) is a light, neutral particle predicted by many theories beyond the Standard Model. If the LHC makes one, it can turn into two photons, and their combined mass always points back to the mass of the ALP. Choose the particle and see whether its peak stands out from the background in LHCb.',
      gl: 'Unha partícula tipo axión (ALP, polas súas siglas en inglés) é unha partícula lixeira e neutra que predín moitas teorías máis alá do Modelo Estándar. Se o LHC produce unha, pode converterse en dous fotóns, e a masa que suman os dous sempre sinala a masa da ALP. Escolle a partícula e mira se o seu pico sobresae do fondo en LHCb.' },
    presets: [
      { label: { en: 'A clear peak', gl: 'Un pico claro' }, set: {} },
      { label: { en: 'Edge of the 2018 data', gl: 'No límite dos datos de 2018' }, set: { mass: 7.5, f: 0.38 } },
      { label: { en: 'Photons nearly off', gl: 'Case sen fotóns' }, set: { E: 3 } },
      { label: { en: 'With 300 fb^{−1}', gl: 'Con 300 fb^{−1}' }, set: { mass: 8, f: 0.9, lumi: 300 } }
    ],
    params: [
      { id: 'mass', label: { en: 'ALP mass m_{a}', gl: 'Masa da ALP m_{a}' }, unit: 'GeV', min: M0, max: M1, value: 15, step: 0.1 },
      { id: 'f', label: { en: 'Decay constant f_{a}', gl: 'Constante de desintegración f_{a}' }, unit: 'TeV', min: F0, max: F1, value: 0.3, log: true, hint: { en: 'The larger it is, the more weakly the ALP interacts', gl: 'Canto maior é, máis debilmente interactúa a ALP' } },
      { id: 'E', label: { en: 'Photon coupling E', gl: 'Acoplamento aos fotóns E' }, min: 0, max: 60, value: 26.7, step: 0.1, fmt: v => A.num(v, 1) },
      { id: 'N', label: { en: 'Gluon coupling N', gl: 'Acoplamento aos gluóns N' }, min: 1, max: 30, value: 10, step: 0.5, fmt: v => A.num(v, 1), hint: { en: 'Gluons make the ALP, and compete with the photons in its decay', gl: 'Os gluóns producen a ALP e compiten cos fotóns na desintegración' } },
      { id: 'lumi', label: { en: 'Integrated luminosity', gl: 'Luminosidade integrada' }, min: 0.1, max: 300, value: L0, log: true, fmt: lumiTxt, hint: { en: 'The amount of data. LHCb used 2.1 fb^{−1} from 2018', gl: 'A cantidade de datos. LHCb usou 2,1 fb^{−1} de 2018' } },
      { id: 'pt', label: { en: 'ALP transverse momentum p_{T}', gl: 'Momento transversal da ALP p_{T}' }, unit: 'GeV', min: 6, max: 30, value: 10, step: 0.5, hint: { en: 'Only for the event display', gl: 'Só para a animación da colisión' } },
      { id: 'scale', type: 'choice', label: { en: 'Vertical axis of the spectrum', gl: 'Eixe vertical do espectro' }, value: 'log', options: [{ value: 'log', label: { en: 'Logarithmic', gl: 'Logarítmico' } }, { value: 'lin', label: { en: 'Linear', gl: 'Lineal' } }] }
    ],
    compute,
    readouts(st, m) {
      return [
        { label: { en: 'Signal over √background', gl: 'Sinal entre √fondo' }, value: A.sig(m.sn, 2), hot: true, note: m.sn < 2 ? { en: 'lost in the background', gl: 'perdido no fondo' } : m.sn < 5 ? { en: 'a hint, not a discovery', gl: 'un indicio, non un descubrimento' } : { en: 'a clear peak', gl: 'un pico claro' } },
        { label: { en: 'Signal events', gl: 'Sucesos de sinal' }, value: cnt(m.S), note: { en: 'within ±2 resolutions', gl: 'a ±2 resolucións da masa' } },
        { label: { en: 'Background under the peak', gl: 'Fondo baixo o pico' }, value: cnt(m.B), note: { en: 'in the same window', gl: 'na mesma ventá' } },
        { label: { en: 'Decays to photons B(a→γγ)', gl: 'Desintegracións a fotóns B(a→γγ)' }, value: A.sig(m.br, 2), note: oneIn(m.br) + (m.g > 0 ? `; g_{aγγ} = ${A.sig(m.g, 2)} GeV^{−1}` : '') },
        { label: { en: 'Cross-section σ×B', gl: 'Sección eficaz σ×B' }, value: A.sig(m.sb, 2) + ' pb', note: A.t({ en: 'expected 2018 limit: about ', gl: 'límite esperado en 2018: uns ' }) + A.sig(limit(st.mass), 2) + ' pb' }
      ];
    },
    work: { en: 'I took part in the 2025 LHCb search, coauthored the 2019 study that estimated what LHCb could reach, and was corresponding author of a method to pick out photon pairs in real time.', gl: 'participei na procura de LHCb de 2025, son coautor do estudo de 2019 que estimou ata onde podería chegar LHCb, e fun autor de correspondencia dun método para seleccionar pares de fotóns en tempo real.' },
    panels: [
      { title: { en: 'A small peak on a large background', gl: 'Un pico pequeno sobre un fondo grande' }, span: 'full',
        caption: { en: 'Most photon pairs are random combinations, and their mass can take any value. The ALP adds pairs at a single mass, spread by the 2% resolution of the detector. Click on the spectrum to move the ALP.', gl: 'A maioría das parellas de fotóns son combinacións ao chou, e a súa masa pode tomar calquera valor. A ALP engade parellas cunha única masa, espalladas pola resolución do 2 % do detector. Preme no espectro para mover a ALP.' },
        key: [{ color: C.ink, type: 'dot', label: { en: 'Simulated data', gl: 'Datos simulados' } }, { color: '#9fcde4', label: { en: 'Background (band in the zoom: its statistical spread)', gl: 'Fondo (banda na ampliación: a súa dispersión estatística)' } }, { color: C.signal, label: { en: 'ALP signal', gl: 'Sinal da ALP' } }], draw: drawLead },
      { title: { en: 'What the detector sees', gl: 'O que ve o detector' }, span: 'full',
        caption: { en: 'Photons have no electric charge, so they cross the trackers without leaving a hit and fly straight through the magnet. They stop in the electromagnetic calorimeter (ECAL), 12.5 m away. More energy lights up more cells, and taller ones. The two energies and the angle are enough to compute the mass. Both photons must have p_{T} > 3 GeV and p > 6 GeV, and the ALP p_{T} > 6 GeV. Drag to rotate; the zoom goes to the more energetic photon.', gl: 'Os fotóns non teñen carga eléctrica, así que cruzan os detectores de trazas sen deixar ningún impacto e atravesan o imán en liña recta. Detéñense no calorímetro electromagnético (ECAL), a 12,5 m. Canta máis enerxía levan, máis celas acenden, e máis altas. Coas dúas enerxías e o ángulo abonda para calcular a masa. Os dous fotóns deben ter p_{T} > 3 GeV e p > 6 GeV, e a ALP p_{T} > 6 GeV. Arrastra para xirar; o zoom vai cara ao fotón con máis enerxía.' },
        key: [{ color: C.photon, type: 'dash', label: { en: 'Photon (no hits)', gl: 'Fotón (sen impactos)' } }, { color: A.NAVY.track, type: 'line', label: { en: 'Charged particles from the same collision, bent by the magnet', gl: 'Partículas cargadas da mesma colisión, curvadas polo imán' } }, { color: '#f0c25a', label: { en: 'Energy in the calorimeter', gl: 'Enerxía no calorímetro' } }], draw: drawEvent },
      { title: { en: 'Where the ALP could hide', gl: 'Onde podería agocharse a ALP' }, span: 'half',
        caption: { en: 'Click to move the ALP. The two shaded areas are published exclusions for N = 10 and E = 26.7. The line is the reach of this toy for your couplings and luminosity. The starting point is already excluded: it is there to show what a peak looks like.', gl: 'Preme para mover a ALP. As dúas zonas sombreadas son exclusións publicadas para N = 10 e E = 26,7. A liña é o alcance deste modelo cos teus acoplamentos e a túa luminosidade. O punto de partida xa está excluído: serve para amosar que aspecto tería un pico.' },
        key: [{ color: C.excl, label: { en: 'LHCb, 2018 data', gl: 'LHCb, datos de 2018' } }, { color: C.muted, type: 'dash', label: { en: 'ATLAS, above 10 GeV', gl: 'ATLAS, por riba de 10 GeV' } }, { color: C.signal, type: 'line', label: { en: 'Reach of this toy', gl: 'Alcance deste modelo' } }], draw: drawPlane },
      { title: { en: 'Photons are rare, but clean', gl: 'Os fotóns son raros, pero limpos' }, span: 'half',
        caption: { en: 'Almost every ALP turns into two gluons, which become jets of hadrons and are easily lost among ordinary jets. A few give two photons. Click to change the photon coupling.', gl: 'Case todas as ALP se converten en dous gluóns, que dan chorros de hadróns fáciles de confundir cos chorros ordinarios. Unhas poucas dan dous fotóns. Preme para cambiar o acoplamento aos fotóns.' },
        key: [{ color: C.photon, type: 'line', label: { en: 'Two photons', gl: 'Dous fotóns' } }, { color: C.muted, type: 'line', label: { en: 'Two gluons', gl: 'Dous gluóns' } }], draw: drawBR }
    ],
    physics: {
      en: `<p>The ALP, written <i>a</i>, couples to pairs of gluons and photons with a strength that falls as 1/<i>f<sub>a</sub></i>. The numbers <i>N</i> and <i>E</i> set how much it likes gluons and photons. They come from its couplings to the three forces of the Standard Model: <i>N</i> = <i>c</i><sub>3</sub> and <i>E</i> = <i>c</i><sub>2</sub> + 5<i>c</i><sub>1</sub>/3. The usual benchmark, <i>c</i><sub>1</sub> = <i>c</i><sub>2</sub> = <i>c</i><sub>3</sub> = 10, gives <i>N</i> = 10 and <i>E</i> = 26.7.</p>
<p class="eq">Γ(a→γγ) = α<sup>2</sup> E<sup>2</sup> m<sub>a</sub><sup>3</sup> / (64 π<sup>3</sup> f<sub>a</sub><sup>2</sup>), &nbsp; g<sub>aγγ</sub> = α E / (π f<sub>a</sub>)</p>
<p class="eq">Γ(a→gg) = K α<sub>s</sub><sup>2</sup> N<sup>2</sup> m<sub>a</sub><sup>3</sup> / (8 π<sup>3</sup> f<sub>a</sub><sup>2</sup>)</p>
<p class="eq">K = 1 + E<sub>A</sub> α<sub>s</sub>/π + E<sub>A</sub> (3E<sub>A</sub>/4 + β<sub>1</sub>/β<sub>0</sub>) (α<sub>s</sub>/π)<sup>2</sup></p>
<p>For five quark flavours, E<sub>A</sub> = 97/4 − 35/6, β<sub>0</sub> = 11/4 − 5/6 and β<sub>1</sub> = 51/8 − 95/24. The strong coupling α<sub>s</sub> runs at two loops from 0.118 at the Z mass. The fraction of photon decays is B = Γ(γγ) / [Γ(γγ) + Γ(gg)]. It does not depend on <i>f<sub>a</sub></i>.</p>
<p>Gluons also make the ALP, so its production grows as <i>N</i><sup>2</sup>:</p>
<p class="eq">σ×B = σB<sub>ref</sub>(m<sub>a</sub>) × (N/10)<sup>2</sup> × (1 TeV/f<sub>a</sub>)<sup>2</sup> × B(N,E) / B(10, 26.7)</p>
<p>Try moving <i>N</i> alone. The number of photon pairs hardly changes, because more ALPs are made but a smaller fraction gives photons. The reference σB<sub>ref</sub> = 45 pb × (m<sub>a</sub>/10 GeV)<sup>−0.175</sup> is a smooth fit to the two published LHCb results: the limit on σ×B times the square of the excluded <i>f<sub>a</sub></i>.</p>
<p>The signal has the 2% mass resolution of LHCb, with the natural width added in quadrature (it matters only at very small <i>f<sub>a</sub></i>). <i>S</i> and <i>B</i> are counted within ±2 resolutions, and the reach is the <i>f<sub>a</sub></i> where <i>S</i> = 2√<i>B</i>. The background grows with luminosity, so the reach in <i>f<sub>a</sub></i> improves only as its fourth root. The 2019 study in the list below already looked at this channel with 80 pb<sup>−1</sup> of public LHCb data near the B<sub>s</sub> mass.</p>`,
      gl: `<p>A ALP, que se escribe <i>a</i>, acóplase a parellas de gluóns e de fotóns cunha intensidade que diminúe como 1/<i>f<sub>a</sub></i>. Os números <i>N</i> e <i>E</i> fixan canto se acopla aos gluóns e aos fotóns. Veñen dos seus acoplamentos ás tres forzas do Modelo Estándar: <i>N</i> = <i>c</i><sub>3</sub> e <i>E</i> = <i>c</i><sub>2</sub> + 5<i>c</i><sub>1</sub>/3. O caso de referencia habitual, <i>c</i><sub>1</sub> = <i>c</i><sub>2</sub> = <i>c</i><sub>3</sub> = 10, dá <i>N</i> = 10 e <i>E</i> = 26,7.</p>
<p class="eq">Γ(a→γγ) = α<sup>2</sup> E<sup>2</sup> m<sub>a</sub><sup>3</sup> / (64 π<sup>3</sup> f<sub>a</sub><sup>2</sup>), &nbsp; g<sub>aγγ</sub> = α E / (π f<sub>a</sub>)</p>
<p class="eq">Γ(a→gg) = K α<sub>s</sub><sup>2</sup> N<sup>2</sup> m<sub>a</sub><sup>3</sup> / (8 π<sup>3</sup> f<sub>a</sub><sup>2</sup>)</p>
<p class="eq">K = 1 + E<sub>A</sub> α<sub>s</sub>/π + E<sub>A</sub> (3E<sub>A</sub>/4 + β<sub>1</sub>/β<sub>0</sub>) (α<sub>s</sub>/π)<sup>2</sup></p>
<p>Para cinco sabores de quarks, E<sub>A</sub> = 97/4 − 35/6, β<sub>0</sub> = 11/4 − 5/6 e β<sub>1</sub> = 51/8 − 95/24. O acoplamento forte α<sub>s</sub> evoluciona a dous lazos desde 0,118 na masa do Z. A fracción de desintegracións a fotóns é B = Γ(γγ) / [Γ(γγ) + Γ(gg)]. Non depende de <i>f<sub>a</sub></i>.</p>
<p>Os gluóns tamén producen a ALP, así que a produción medra como <i>N</i><sup>2</sup>:</p>
<p class="eq">σ×B = σB<sub>ref</sub>(m<sub>a</sub>) × (N/10)<sup>2</sup> × (1 TeV/f<sub>a</sub>)<sup>2</sup> × B(N,E) / B(10, 26,7)</p>
<p>Proba a mover só <i>N</i>. O número de parellas de fotóns case non cambia, porque se producen máis ALP pero dá fotóns unha fracción menor. A referencia σB<sub>ref</sub> = 45 pb × (m<sub>a</sub>/10 GeV)<sup>−0,175</sup> é un axuste suave aos dous resultados publicados por LHCb: o límite en σ×B multiplicado polo cadrado da <i>f<sub>a</sub></i> excluída.</p>
<p>O sinal ten a resolución en masa do 2 % de LHCb, coa anchura natural sumada en cuadratura (só importa cando <i>f<sub>a</sub></i> é moi pequena). <i>S</i> e <i>B</i> cóntanse a ±2 resolucións da masa, e o alcance é a <i>f<sub>a</sub></i> na que <i>S</i> = 2√<i>B</i>. O fondo medra coa luminosidade, así que o alcance en <i>f<sub>a</sub></i> só mellora coa súa raíz cuarta. O estudo de 2019 da lista de abaixo xa explorou esta canle con 80 pb<sup>−1</sup> de datos públicos de LHCb preto da masa do B<sub>s</sub>.</p>`
    },
    caveat: {
      en: 'This is a simplified model for teaching, not an official LHCb result. The background shape, the limits and the excluded areas were read off the published figures, so they are approximate, and the upper edge of the ATLAS area is only a rough outline. The efficiency times acceptance, between about 1 and 7 in 10,000, is an effective number chosen to reproduce the published sensitivity. The reach counts events and ignores systematic uncertainties, which would matter a great deal at high luminosity, where the signal is a tiny fraction of the background. It also assumes that the detector and the collision energy stay as in 2018. The event display is schematic: the detector has rounded sizes, all the calorimeter cells are drawn 12 cm wide, and the sharing of energy among them is illustrative. The magnet bends charged particles sideways, so their paths look straight from the side.',
      gl: 'Este é un modelo simplificado para a docencia, non un resultado oficial de LHCb. A forma do fondo, os límites e as zonas excluídas léronse nas figuras publicadas, polo que son aproximados, e o bordo superior da zona de ATLAS é só un contorno orientativo. A eficiencia pola aceptancia, entre 1 e 7 de cada 10.000 aproximadamente, é un número efectivo escollido para reproducir a sensibilidade publicada. O alcance só conta sucesos e ignora as incertezas sistemáticas, que importarían moito a alta luminosidade, onde o sinal é unha fracción minúscula do fondo. Tamén supón que o detector e a enerxía das colisións seguen como en 2018. A animación da colisión é esquemática: o detector ten medidas redondeadas, todas as celas do calorímetro debúxanse de 12 cm de ancho e o reparto da enerxía entre elas é ilustrativo. O imán curva as partículas cargadas cara aos lados, así que de lado as súas traxectorias parecen rectas.' },
    refs: [
      { text: { en: 'Benson, Casais Vidal, Cid Vidal, Puig Navarro, Real-time discrimination of photon pairs using machine learning at the LHC, SciPost Phys. 7 (2019) 062, arXiv:1906.09058', gl: 'Benson, Casais Vidal, Cid Vidal, Puig Navarro, Real-time discrimination of photon pairs using machine learning at the LHC, SciPost Phys. 7 (2019) 062, arXiv:1906.09058' }, url: 'https://arxiv.org/abs/1906.09058' },
      { text: { en: 'LHCb, Search for resonances decaying to photon pairs with masses between 4.9 and 19.4 GeV, arXiv:2507.14390', gl: 'LHCb, Search for resonances decaying to photon pairs with masses between 4.9 and 19.4 GeV, arXiv:2507.14390' }, url: 'https://arxiv.org/abs/2507.14390' },
      { text: { en: 'Cid Vidal, Mariotti, Redigolo, Sala, Tobioka, New axion searches at flavor factories, JHEP 01 (2019) 113, arXiv:1810.09452', gl: 'Cid Vidal, Mariotti, Redigolo, Sala, Tobioka, New axion searches at flavor factories, JHEP 01 (2019) 113, arXiv:1810.09452' }, url: 'https://arxiv.org/abs/1810.09452' }
    ]
  });
})();
