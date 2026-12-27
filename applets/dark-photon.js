/* Dark photons to two muons at LHCb. Toy model built on arXiv:1910.06926 and arXiv:1603.08926. */
(function () {
  'use strict';
  const A = Applets, C = A.C, T = (en, gl) => ({ en, gl });

  /* ---------- constants (GeV, s, m) ---------- */
  const ALPHA = 1 / 137, HBAR = 6.582e-25, CLIGHT = 2.998e8, RUN2 = 5.5;
  const M_E = 0.000511, M_MU = 0.10566, M_TAU = 1.777, M_PI = 0.13957;
  const T_PROMPT = 0.2e-12, R_MATERIAL = 6e-3;        /* s ; m */
  const EVENT = 26;                                   /* random stream of the event display */
  const IN2SIG = 0.9545;                              /* part of a Gaussian peak within 2 sigma */

  /* masses skipped by the search */
  const VETO = [
    { a: 0.52, b: 0.57, n: 'η' }, { a: 0.74, b: 0.83, n: 'ρ/ω' }, { a: 0.96, b: 1.15, n: 'φ' },
    { a: 2.7, b: 3.3, n: 'J/ψ' }, { a: 3.6, b: 3.9, n: 'ψ(2S)' }, { a: 8.8, b: 10.6, n: 'Υ' }];
  const ALLOWED = [[0.22, 0.52], [0.57, 0.74], [0.83, 0.96], [1.15, 2.7], [3.3, 3.6], [3.9, 8.8], [10.6, 70]];
  const vetoAt = m => VETO.find(v => m > v.a && m < v.b);

  /* candidates per bin of half a resolution in 5.5 fb-1: [mass, total, prompt dimuons], read off Fig. 1 of 1910.06926 */
  const FIG1 = [[0.22, 1e5, 7e4], [0.25, 3.5e5, 3.1e5], [0.3, 5.5e5, 4.7e5], [0.4, 5.3e5, 3.8e5], [0.5, 4.8e5, 2.5e5], [0.6, 6e5, 3e5], [0.74, 1e6, 5e5], [0.9, 6e5, 1.2e5],
    [1.15, 3.6e4, 1.6e4], [1.6, 3.2e4, 1e4], [2.5, 5.5e4, 2e4], [3.5, 6e4, 1.2e4], [5, 3.8e4, 8e3], [7, 2e4, 8e3], [8.5, 1.35e4, 8e3], [11, 7e3, 4.5e3], [15, 3.6e3, 3.1e3],
    [20, 1.9e3, 1.7e3], [30, 800, 780], [40, 500, 500], [60, 360, 360], [70, 450, 450]];
  const LOGLOG = { logx: true, logy: true };
  /* smooth curve through a table in log-log: cubic with limited slopes, so it never overshoots the points */
  const smooth = tab => {
    const X = tab.map(p => Math.log(p[0])), Y = tab.map(p => Math.log(p[1])), n = X.length, d = X.slice(1).map((x, i) => (Y[i + 1] - Y[i]) / (x - X[i]));
    const g = X.map((_, i) => i === 0 ? d[0] : i === n - 1 ? d[n - 2] : d[i - 1] * d[i] <= 0 ? 0 : 2 * d[i - 1] * d[i] / (d[i - 1] + d[i]));
    return m => { const x = A.clamp(Math.log(m), X[0], X[n - 1]); let i = 0; while (i < n - 2 && X[i + 1] < x) i++; const h = X[i + 1] - X[i], t = (x - X[i]) / h, u = 1 - t; return Math.exp(u * u * (1 + 2 * t) * Y[i] + t * t * (3 - 2 * t) * Y[i + 1] + h * t * u * (u * g[i] - t * g[i + 1])); };
  };
  const TOTAL = smooth(FIG1.map(r => [r[0], r[1]])), PROMPT = smooth(FIG1.map(r => [r[0], r[2]]));
  /* typical middle of the published 90% CL prompt limit, read off Fig. 2 of 1910.06926 */
  const LIMIT = [[0.25, 5e-8], [0.35, 5e-8], [0.45, 1e-7], [0.65, 3e-7], [0.9, 7e-7], [1.4, 1e-6], [2.2, 1.5e-6], [4, 3e-6], [6, 3e-6], [8, 2.5e-6], [12, 1.5e-6], [20, 2e-6], [35, 4e-6], [60, 1e-5]];
  /* rough outline of the published long-lived exclusions, Fig. 4 of 1910.06926: [m1, m2, eps2 low, eps2 high] */
  const ISLANDS = [[0.22, 0.27, 1.5e-10, 4e-9], [0.295, 0.315, 2e-10, 3e-9]];
  const SIGMA = [[0.22, 0.0006], [0.3, 0.001], [1, 0.004], [70, 0.28]];

  /* ---------- physics ---------- */
  const phase = (m, l) => m <= 2 * l ? 0 : (1 + 2 * (l / m) ** 2) * Math.sqrt(1 - 4 * (l / m) ** 2);
  const bw = (m, M, G, peak) => peak * (M * G) ** 2 / ((m * m - M * M) ** 2 + (M * G) ** 2);
  const ramp = (m, a, b) => A.clamp((m - a) / (b - a), 0, 1);
  const beta = m => Math.sqrt(1 - (2 * M_PI / m) ** 2);
  const ratioR = m => m <= 2 * M_PI ? 0
    : bw(m, 0.775, 0.149, 8.6) * Math.min(1, (beta(m) / beta(0.775)) ** 3) + (m > 0.42 ? bw(m, 0.783, 0.0087, 10) : 0) + (m > 0.99 ? bw(m, 1.019, 0.00425, 48) : 0)
      + 2.2 * ramp(m, 1, 1.5) + 1.4 * ramp(m, 3.73, 4) + 0.3 * ramp(m, 10.5, 10.7);
  const channels = m => phase(m, M_E) + phase(m, M_MU) + phase(m, M_TAU) + ratioR(m);
  const widthPerEps2 = m => ALPHA / 3 * m * channels(m);          /* Gamma / eps^2, GeV */
  const sigma = m => A.interp(SIGMA, m, LOGLOG);
  /* below 0.22 GeV the counts are carried down to 2 m_mu with the muon phase space */
  const perBin = (tab, m) => m <= 2 * M_MU ? 0 : tab(m) * (m < 0.22 ? phase(m, M_MU) / phase(0.22, M_MU) : 1);
  const density = (tab, m) => m <= 2 * M_MU ? 0 : perBin(tab, m) / (sigma(m) / 2);
  const signalPerEps2 = m => Math.PI / 8 * m * m / (sigma(m) * widthPerEps2(m));  /* (S / B_photon) / eps^2 */
  const promptPart = tau => 1 - Math.exp(-T_PROMPT / tau);
  /* the calculation at one point of the plane, all counts within 2 sigma of the peak */
  function point(m, eps2, lumi) {
    const s = sigma(m), k = lumi / RUN2, gamma = eps2 * widthPerEps2(m), tau = HBAR / gamma, f = promptPart(tau);
    let B = 0, Bph = 0; for (let i = -4; i < 4; i++) { const c = m + (i + 0.5) * s / 2; B += density(TOTAL, c) * s / 2 * k; Bph += density(PROMPT, c) * s / 2 * k; }
    const Sall = signalPerEps2(m) * eps2 * Bph;
    return { s, gamma, tau, f, B, Sall, S: Sall * f * IN2SIG, z: Sall * f * IN2SIG / Math.sqrt(B) };
  }
  /* eps^2 where the prompt signal reaches 2 sqrt(B) */
  function reach(m, lumi) {
    const p = point(m, 1e-6, lumi), a = p.Sall * IN2SIG / 1e-6, t1 = p.tau * 1e-6, need = 2 * Math.sqrt(p.B);
    let lo = Math.log(1e-13), hi = Math.log(1); for (let i = 0; i < 40; i++) { const q = (lo + hi) / 2, e = Math.exp(q); (a * e * promptPart(t1 / e) < need) ? lo = q : hi = q; }
    return Math.exp(hi);
  }
  const reachCache = {};
  const reachCurves = lumi => reachCache.lumi === lumi ? reachCache.v : (reachCache.lumi = lumi, reachCache.v = ALLOWED.map(([a, b]) => A.geo(a, b, Math.ceil(8 + 40 * Math.log(b / a))).map(m => [m, reach(m, lumi)])));
  const limitAt = m => m < 0.25 || m > 60 || vetoAt(m) ? null : A.interp(LIMIT, m, LOGLOG);
  const inIsland = (m, e) => ISLANDS.some(([a, b, c, d]) => (Math.log(m * m / (a * b)) / Math.log(b / a)) ** 2 + (Math.log(e * e / (c * d)) / Math.log(d / c)) ** 2 < 1);

  /* one A' -> mu mu event seen by the detector. cm, ns, GeV; beam along z. The A' has the chosen pT and a rapidity between 2.5 and 4; the first decay
     with both muons inside LHCb is kept. Its proper decay time follows the exponential law. */
  const inside = (path, p) => { if (Math.hypot(...p) < 3) return false; const T3 = posAt(path, 930), M4 = posAt(path, 1880); return Math.abs(T3[0]) < 290 && Math.abs(T3[1]) < 230 && Math.hypot(T3[0], T3[1]) > 12 && Math.abs(M4[0]) < 540 && Math.abs(M4[1]) < 440; };
  const posAt = (path, z) => { let i = 1; while (i < path.length - 1 && path[i][2] < z) i++; const a = path[i - 1], b = path[i], f = (z - a[2]) / (b[2] - a[2]); return [a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]), z]; };
  const timeAt = (path, z, t0, v) => { let d = 0; for (let i = 1; i < path.length; i++) { const a = path[i - 1], b = path[i], e = b[2] < z ? b : posAt(path, z); d += Math.hypot(e[0] - a[0], e[1] - a[1], e[2] - a[2]); if (b[2] >= z) break; } return t0 + d / v; };
  function simulate(st, tau, r, seed) {
    const D = A.detector, c = A.LIGHT, proper = A.expo(r) * tau * 1e9, mT = Math.hypot(st.mass, st.pt); let ev;
    for (let i = 0; i < 400; i++) {
      const y = 2.5 + 1.5 * r(), phi = Math.PI / 2 + 1.4 * (r() - 0.5), P = [mT * Math.cosh(y), st.pt * Math.cos(phi), st.pt * Math.sin(phi), mT * Math.sinh(y)];
      const k = c * proper / st.mass, vtx = [P[1] * k, P[2] * k, P[3] * k], away = vtx[2] > 1800;
      const mus = A.v4.decay(P, M_MU, M_MU, r).map((q, j) => { const p3 = q.slice(1), path = away ? null : D.lhcbPath(p3, j ? -1 : 1, vtx, 1890); return { q: j ? -1 : 1, p: Math.hypot(...p3), v: c * Math.hypot(...p3) / q[0], dir: p3.map(x => x / Math.hypot(...p3)), path, ok: away || inside(path, p3) }; });
      ev = { P, vtx, away, mus, v: c * Math.hypot(...P.slice(1)) / P[0], t: proper * P[0] / st.mass, L: Math.hypot(...vtx), LT: st.pt * k }; if (mus[0].ok && mus[1].ok) break;
    }
    const Z = D.lhcbZ, velo = Array.from({ length: 26 }, (_, i) => -30 + 4.2 * i);
    if (!ev.away) for (const u of ev.mus) u.hits = [...velo, Z.ut, ...Z.tracker, ...Z.muon].filter(z => z > ev.vtx[2]).map(z => ({ p: posAt(u.path, z), velo: z < 80, t: timeAt(u.path, z, ev.t, u.v) })).filter(h => !h.velo || (Math.hypot(h.p[0], h.p[1]) > 0.8 && Math.hypot(h.p[0], h.p[1]) < 4));
    ev.short = ev.L < 1e-3; ev.displaced = ev.L > 0.05 && ev.vtx[2] < 150;
    ev.key = [seed, st.mass, st.pt, ev.short ? 'prompt' : st.eps2].join('|');
    return ev;
  }
  /* other particles of the same collision, for context: soft hadrons over the LHCb acceptance and a few backwards */
  function others(r) {
    const out = []; while (out.length < 34) { const back = out.length > 28, pt = 0.25 + 0.6 * A.expo(r), eta = (back ? -1 : 1) * (2 + 2.8 * r()), f = 2 * Math.PI * r(), p = [pt * Math.cos(f), pt * Math.sin(f), pt * Math.sinh(eta)], q = r() < 0.5 ? 1 : -1; if (!back && p[2] < 3.5) continue; out.push({ path: A.detector.lhcbPath(p, q, [0, 0, 0], r() < 0.3 ? 1250 : 1340) }); }
    return out;
  }

  function compute(st, { rng, seed }) {
    const m = st.mass, p = point(m, st.eps2, st.lumi), k = st.lumi / RUN2, half = p.s / 2, r = rng(1);
    const bins = []; for (let i = -25; i < 25; i++) {
      const a = m + i * half, b = a + half, c = (a + b) / 2, off = VETO.find(v => b > v.a && a < v.b);
      const bkg = density(TOTAL, c) * half * k, sig = p.Sall * p.f * 0.5 * (A.erf((b - m) / p.s / Math.SQRT2) - A.erf((a - m) / p.s / Math.SQRT2));
      bins.push({ a, b, c, off, bkg, sig, n: A.poisson(bkg + sig, r) });
    }
    const boost = st.pt / m, L = boost * CLIGHT * p.tau, Lprompt = boost * CLIGHT * T_PROMPT, Lmat = Math.max(R_MATERIAL, Lprompt);
    return { ...p, m, bins, veto: vetoAt(m), L, Lprompt, Lmat, beyond: Math.exp(-Lmat / L), curves: reachCurves(st.lumi), limit: limitAt(m), ev: simulate(st, p.tau, rng(EVENT), seed), others: others(rng(3)) };
  }

  /* ---------- small drawing helpers ---------- */
  const NS = 'http://www.w3.org/2000/svg';
  const split = (host, n) => { host.replaceChildren(); return Array.from({ length: n }, () => { const d = document.createElement('div'); d.style.position = 'relative'; host.append(d); return d; }); };
  /* data points with given errors (the counts may be rescaled or background-subtracted) */
  const dataPoints = (P, pts) => { const e = document.createElementNS(NS, 'path'); e.setAttribute('d', pts.map(([x, y, s]) => `M${P.x(x).toFixed(1)} ${P.y(y - s).toFixed(1)}V${P.y(y + s).toFixed(1)}`).join('')); e.setAttribute('stroke', C.ink); e.setAttribute('stroke-width', 1.2); P.body.append(e); P.points(pts.map(q => [q[0], q[1]]), { errors: false }); };
  const unit = v => v < 1e4 ? [1, ''] : v < 1e7 ? [1e3, '10^{3} '] : [1e6, '10^{6} '];
  const mev = v => A.sig(v * 1000, 2) + ' MeV';
  const pct = f => f > 0.995 ? '> 99%' : f < 0.005 ? '< 1%' : A.num(100 * f, 0) + '%';
  const count = v => v < 0.01 ? '< ' + A.num(0.01) : v < 10 ? A.sig(v, 2) : A.sig(v, 3);

  /* ---------- lead panel ---------- */
  function status(st, m) {
    if (m.veto) return T(`This mass falls in the ${m.veto.n} region. Known particles that decay to two muons, or to something that looks like two muons, swamp the spectrum there, so the search skips it. The plot shows the whole mass range instead.`,
      `Esta masa cae na rexión do ${m.veto.n}. Alí dominan partículas coñecidas que se desintegran en dous muóns, ou en algo que se lles parece, e a busca sáltaa. No seu lugar, a gráfica mostra todo o rango de masas.`);
    if (m.f < 0.5) return T(`${m.f < 0.005 ? 'Less than 1%' : 'Only ' + pct(m.f)} of the decays happen within 0.2 ps, and this spectrum only counts those. A dark photon like this one has to be looked for through its displaced decays.` + (inIsland(st.mass, st.eps2) ? ' LHCb did so, and excluded a small region around here.' : ''),
      `${m.f < 0.005 ? 'Menos do 1%' : 'Só o ' + pct(m.f)} das desintegracións ocorre antes de 0,2 ps, e este espectro só inclúe esas. Un fotón escuro coma este hai que buscalo polas súas desintegracións desprazadas.` + (inIsland(st.mass, st.eps2) ? ' LHCb fíxoo, e excluíu unha pequena rexión arredor deste punto.' : ''));
    const out = m.limit && st.eps2 > m.limit;
    if (m.z >= 5) return !m.limit ? T('A narrow peak stands out above the background.', 'Destaca un pico estreito por riba do fondo.') : out ? T('A narrow peak stands out. LHCb saw no such peak in its Run 2 data, so this dark photon is already ruled out.', 'Destaca un pico estreito. LHCb non viu ningún pico así nos datos do Run 2, polo que este fotón escuro xa está descartado.')
      : T('A narrow peak stands out. The published Run 2 limit does not rule this point out.', 'Destaca un pico estreito. O límite publicado do Run 2 non descarta este punto.');
    if (m.z >= 1.5) return T('A hint at best: fluctuations of the background can look like this. Press “New simulated data” a few times and see how the picture changes.', 'Como moito, un indicio: as flutuacións do fondo poden ter este aspecto. Preme «Novos datos simulados» unhas cantas veces e mira como cambia a imaxe.');
    return T('The signal is there, but it is lost in the statistical fluctuations of the background. More data or a stronger mixing would bring it out.', 'O sinal está aí, pero pérdese nas flutuacións estatísticas do fondo. Con máis datos ou cunha mestura máis forte sairía á luz.');
  }
  function drawLead(host, st, m) {
    const note = document.createElement('p'); note.className = 'cap'; note.style.cssText = 'color:var(--ink);max-width:none;min-height:2.9em;margin:0 0 6px'; note.innerHTML = A.html(status(st, m));
    const narrow = host.clientWidth < 480;
    if (m.veto) { const [h] = split(host, 1); host.prepend(note); drawFull(h, st, m, narrow ? 384 : 464); return; }
    const [h1, h2] = split(host, 2); host.prepend(note);
    const live = m.bins.filter(b => !b.off), edges = m.bins.map(b => b.a).concat(m.bins[49].b), x0 = edges[0], x1 = edges[50];
    const top = Math.max(...live.map(b => Math.max(b.n + Math.sqrt(b.n), b.bkg + b.sig))), low = Math.min(...live.map(b => Math.min(b.n - Math.sqrt(b.n), b.bkg)));
    let y1 = top + 0.22 * (top - Math.max(low, 0)), y0 = low - 0.12 * (top - low); if (y0 < 0.3 * top) { y0 = 0; y1 = top * 1.18; }
    const [u, ut] = unit(y1), on = f => m.bins.map(b => b.off ? 0 : f(b) / u), pad = { l: 66 };
    const X = { min: x0, max: x1 }, find = v => m.bins.find(b => v >= b.a && v < b.b);
    const tip = v => { const b = find(v); if (!b) return null; const r = [`${A.num(b.c, b.c < 2 ? 4 : b.c < 10 ? 3 : 2)} GeV`]; return b.off ? r.concat(A.t(T('Skipped by the search: ', 'Fóra da busca: ')) + b.off.n) : r.concat(`${A.t(T('Data', 'Datos'))}: ${A.num(b.n, 0)}`, `${A.t(T('Expected background', 'Fondo esperado'))}: ${A.num(b.bkg, 0)}`, `${A.t(T('Expected signal', 'Sinal esperado'))}: ${count(b.sig)}`); };
    const frame = P => { for (const v of VETO) if (v.b > x0 && v.a < x1) P.vband(v.a, v.b, C.stone); return P; };
    const over = P => { for (const v of VETO) if (v.b > x0 && v.a < x1) P.text((Math.max(v.a, x0) + Math.min(v.b, x1)) / 2, null, T(`${v.n}: skipped`, `${v.n}: excluído`), { anchor: 'middle', py: P.H - P.pad.b - 10 }); return P; };

    const P = A.plot(h1, { x: X, y: { min: y0 / u, max: y1 / u, label: T(`${ut ? ut + 'c' : 'C'}andidates / ${mev(m.s / 2)}`, `${ut ? ut + 'c' : 'C'}andidatos / ${mev(m.s / 2)}`) }, height: narrow ? 236 : 292, pad: { ...pad, b: 28 }, label: T('Simulated dimuon mass spectrum around the dark photon mass', 'Espectro simulado de masa de dous muóns arredor da masa do fotón escuro') });
    frame(P).hist(edges, on(b => b.bkg), C.bkg, { opacity: 0.32 }).hist(edges, on(b => b.sig), C.signal, { base: on(b => b.bkg), opacity: 0.8 });
    dataPoints(P, live.filter(b => b.bkg + b.sig > 0).map(b => [b.c, b.n / u, Math.sqrt(b.n) / u]));
    P.vline(m.m, { color: C.signal, text: 'm_{A′}', width: 1.2 });
    if (2 * M_MU > x0) P.vline(2 * M_MU, { text: '2m_{µ}', side: 'left', width: 1.2 });
    over(P).stamp(T('Simulated', 'Simulado')).hover(tip);

    const res = live.map(b => [b.c, b.n - b.bkg, Math.sqrt(b.n)]), hi = Math.max(...res.map(q => q[1] + q[2]), ...live.map(b => b.sig), 1) * 1.12, lo = Math.min(...res.map(q => q[1] - q[2]), -1) * 1.12, [w, wt] = unit(Math.max(hi, -lo));
    const Q = A.plot(h2, { x: { ...X, label: T('Dimuon mass (GeV)', 'Masa invariante dos dous muóns (GeV)') }, y: { min: lo / w, max: hi / w, label: wt ? `${wt}` : '' }, height: narrow ? 176 : 184, pad: { ...pad, t: 8 }, label: T('Data minus expected background', 'Datos menos fondo esperado') });
    frame(Q).hist(edges, m.bins.map(b => b.off ? 0 : b.sig / w), C.signal, { opacity: 0.8 }).hline(0, { dash: null, width: 1 });
    dataPoints(Q, res.map(q => [q[0], q[1] / w, q[2] / w]));
    for (const s of [-2, 2]) Q.vline(m.m + s * m.s, { width: 1 });
    Q.text(x0, null, T('Data − background', 'Datos − fondo'), { dx: 8, py: 24 }).text(m.m + 2 * m.s, null, narrow ? '±2σ' : T('window ±2σ', 'xanela ±2σ'), { dx: 6, py: 24 }).hover(tip);
  }
  /* whole spectrum, for masses the search skips */
  function drawFull(host, st, m, height) {
    const k = st.lumi / RUN2;
    const P = A.plot(host, { x: { min: 0.2, max: 70, log: true, ticks: [0.2, 0.5, 1, 2, 5, 10, 20, 50], label: T('Dimuon mass (GeV)', 'Masa invariante dos dous muóns (GeV)') }, y: { min: 100 * k, max: 6e6 * k, log: true, label: T('Candidates / half a resolution', 'Candidatos / media resolución') }, height, pad: { l: 66 }, label: T('Dimuon spectrum over the whole mass range', 'Espectro de dous muóns en todo o rango de masas') });
    vetoBands(P);
    for (const [a, b] of ALLOWED) { const g = A.geo(a, b, 30); P.area(g.map(x => [x, perBin(TOTAL, x) * k]), C.bkg, { opacity: 0.32 }).area(g.map(x => [x, perBin(PROMPT, x) * k]), C.bkg, { opacity: 0.55 }); }
    P.vline(m.m, { color: C.signal, width: 2 }).text(m.m, null, 'm_{A′}', { anchor: m.m > 8 ? 'end' : 'start', dx: m.m > 8 ? -6 : 6, py: P.H - P.pad.b - 12 });
    vetoNames(P);
    P.hover(x => { const v = vetoAt(x); return x < 0.215 ? null : [`${A.sig(x, 3)} GeV`].concat(v ? A.t(T('Skipped by the search: ', 'Fóra da busca: ')) + v.n : [`${A.t(T('All candidates', 'Todos os candidatos'))}: ${A.sig(perBin(TOTAL, x) * k, 2)}`, `${A.t(T('Prompt muon pairs', 'Pares de muóns inmediatos'))}: ${A.sig(perBin(PROMPT, x) * k, 2)}`]); });
  }
  const vetoBands = P => { for (const v of VETO) P.vband(v.a, v.b, C.stone); };
  const vetoNames = P => { const w = P.W < 560, row = w ? [0, 1, 0, 0, 1, 0] : [0, 0, 0, 0, 1, 0]; VETO.forEach((v, i) => P.text(Math.sqrt(v.a * v.b), null, v.n, { anchor: 'middle', py: P.pad.t + 15 + 17 * row[i], size: 13 })); };

  /* ---------- parameter plane ---------- */
  function drawPlane(host, st, m) {
    const P = A.plot(host, { x: { min: 0.2, max: 70, log: true, ticks: [0.2, 0.5, 1, 2, 5, 10, 20, 50], label: T('Dark photon mass (GeV)', 'Masa do fotón escuro (GeV)') }, y: { min: 1e-12, max: 1e-4, log: true, ticks: A.lin(-12, -4, 8).map(e => 10 ** e), label: T('Kinetic mixing ε^{2}', 'Mestura cinética ε^{2}') }, height: host.clientWidth < 480 ? 420 : 470, label: T('Dark photon mass against kinetic mixing', 'Masa do fotón escuro fronte á mestura cinética') });
    vetoBands(P);
    for (const c of m.curves) { P.area(c, C.excl, { base: 1e-4 }); P.line(c, C.muted, { width: 1.4 }); }
    const ell = ([a, b, c, d]) => A.lin(0, 2 * Math.PI, 40).map(t => [Math.sqrt(a * b) * (b / a) ** (Math.cos(t) / 2), Math.sqrt(c * d) * (d / c) ** (Math.sin(t) / 2)]);
    for (const i of ISLANDS) P.region(ell(i), C.excl, { stroke: C.ink });
    const g = A.geo(0.2125, 70, 260);
    const col = P.W < 480 ? 5.8 : 1.72;
    for (const [t, at] of [[1e-14, col], [1e-13, col], [1e-12, col], [1e-11, 1.72], [1e-10, 0.42]]) { const e = x => HBAR / (t * widthPerEps2(x)); P.line(g.map(x => [x, e(x)]), C.sector, { width: 1.2, dash: '2 4', opacity: 0.9 }); P.text(at, e(at), A.num(t * 1e12, 2) + ' ps', { anchor: 'middle', dy: -7, size: 13 }); }
    for (const [a, b] of ALLOWED) { const lo = Math.max(a, 0.25), hi = Math.min(b, 60); P.line(A.geo(lo, hi, 24).map(x => [x, A.interp(LIMIT, x, LOGLOG)]), C.ink, { width: 2.2, dash: '7 4' }); }
    P.text(0.213, 6.5e-11, P.W < 480 ? T('displaced', 'desprazados') : T('displaced search', 'busca de desprazados'), { size: 13 });
    if (P.W > 480) P.text(1.76, 1.6e-5, 'S > 2√B', { anchor: 'middle' });
    vetoNames(P);
    P.marker(st.mass, st.eps2).onPick((x, y) => A.set({ mass: +x.toPrecision(4), eps2: +y.toPrecision(3) }));
    P.hover((x, y) => { if (x < 2 * M_MU) return null; const q = point(x, y, st.lumi), v = vetoAt(x); return [`m = ${A.sig(x, 3)} GeV, ε^{2} = ${A.sig(y, 2)}`, `${A.t(T('Lifetime', 'Vida media'))}: ${A.si(q.tau, 's')}`, v ? A.t(T('Skipped by the search: ', 'Fóra da busca: ')) + v.n : `S/√B: ${count(q.z)}`]; });
  }

  /* ---------- event display ---------- */
  const ZHALF = 990, MID = [0, 0, 950];
  function drawEvent(host, st, m) {
    const ev = m.ev, N = A.NAVY, tMax = 68, dur = 7, dt = ev.t;
    if (!host._cam) {
      host.innerHTML = '<div></div><div class="v3bar" style="margin-top:8px"><span class="seg" style="margin:0"><button type="button"></button><button type="button"></button><button type="button"></button></span></div>';
      host._cam = { box: host.firstChild, b: host.querySelectorAll('.seg button'), follow: false };
    }
    const cam = host._cam, [bFollow, bAll, bVertex] = cam.b, { vtx } = ev;
    /* half width (cm) of the vertex view: the flight fills it, and the 6 mm radius fits when the flight is of that order or cannot be seen at all */
    const hw = ev.short || ev.LT > 0.05 ? Math.max(1.5, 0.75 * ev.L) : 0.75 * ev.L, zv = ev.away || hw > 300 ? 1 : 2 ** Math.floor(Math.log2(ZHALF / hw)), mid = vtx.map(x => ev.away ? 0 : x / 2);
    const t1 = 1.4 * dt, follow = ev.displaced, zoomAt = t => A.clamp(zv * t1 / Math.max(t, t1), 1, zv);
    let v = null;
    const steer = t => { if (!v || !cam.follow) return; if (cam.last != null && Math.abs(v.zoom / cam.last - 1) > 1e-6) { cam.follow = false; return; } cam.last = v.zoom = zoomAt(t); };
    const opts = {
      key: ev.key, Z: ZHALF, R: 505, center: MID, tMax, dur, yaw: 0.42, pitch: 0.2, zoomMax: Math.max(1024, 2 * zv),
      /* the zoom goes to the middle of the flight, quickly enough to have it in view at every step */
      get focus() { const z = v ? v.zoom : 1, w = 1 - 1 / z; return w < 1e-9 ? mid : MID.map((c, i) => c + (mid[i] + (c - mid[i]) * z ** -1.5 - c) / w); },
      /* displaced decays: slow motion during the flight, then time and field of view grow together */
      pace: t => { const p = !cam.follow ? 1 : Math.min(1.3, (t < t1 ? t1 / 2.4 : t / 0.75) * dur / tMax); steer(t); return p; },
      label: T('Animated dark photon decay to two muons in the LHCb detector', 'Animación da desintegración dun fotón escuro en dous muóns no detector LHCb'),
      draw(g, t) { drawFrame(g, t, ev, m, N); },
      onTime() { const z = v ? v.zoom : 1; bFollow.setAttribute('aria-pressed', cam.follow); bAll.setAttribute('aria-pressed', !cam.follow && z === 1); bVertex.setAttribute('aria-pressed', !cam.follow && z === zv && zv > 1); }
    };
    const fresh = cam.key !== ev.key; cam.key = ev.key; if (fresh) cam.last = null;
    v = A.view3d(cam.box, opts);
    if (fresh) { const was = cam.follow; cam.follow = follow && v.playing; if (cam.follow) steer(0); else if (was || v.zoom > opts.zoomMax) v.zoom = 1; }
    const go = z => { cam.follow = false; v.zoom = z; v.frame(); };
    bFollow.textContent = A.t(T('Follow the A′', 'Seguir o A′')); bAll.textContent = A.t(T('Whole detector', 'Detector enteiro')); bVertex.textContent = ev.short ? A.t(T('Collision point', 'Punto de colisión')) : A.t(T('Decay vertex', 'Vértice'));
    bFollow.hidden = !follow; bVertex.hidden = zv === 1;
    bFollow.onclick = () => { cam.follow = true; cam.last = null; v.t = 0; v.playing = true; steer(0); v.frame(); v.run(); };
    bAll.onclick = () => go(1); bVertex.onclick = () => go(zv);
    if (!cam.scrub) { cam.scrub = true; v.time.addEventListener('input', () => cam.onScrub()); } cam.onScrub = () => { if (cam.follow) { cam.last = null; steer(v.t); v.frame(); } };
    v.frame();
  }
  function drawFrame(g, t, ev, m, N) {
    const { vtx } = ev, O = [0, 0, 0], near = g.zoom >= 24, along = (p, d, s) => p.map((x, i) => x + d[i] * s), reach = ZHALF / g.zoom;
    A.detector.lhcb(g);
    if (near) { const z1 = Math.max(6, vtx[2] + 3); g.tube(R_MATERIAL * 100, -2, z1, N.calo, { alpha: 0.75 }); for (let z = -1; z < z1; z++) g.ring(R_MATERIAL * 100, z, N.calo, { alpha: 0.28 }); }
    for (const o of m.others) g.track(o.path, t, N.track, { alpha: 0.45, width: 1 });
    if (t < 1.2 && !near) g.dot(O, 5 + 13 * (1 - t / 1.2), N.flash, 0.85); else g.dot(O, near ? 4.5 : 2.6, N.flash);
    /* the A' is invisible: dashed, until it decays */
    const out = ev.away ? along(O, vtx.map(x => x / ev.L), 2050) : vtx, a = g.track([O, out], t, N.sector, { v: ev.v, width: 2.4, dash: [7, 6] });
    if (a.started && !a.done) g.dot(a.at, 4, N.sector);
    if (!ev.away && t >= ev.t) {
      for (const u of ev.mus) {
        const k = g.track(u.path, t, N.muon, { t0: ev.t, v: u.v, width: 2.6 }); if (!k.done && k.started) g.dot(k.at, 3.4, N.muon);
        for (const h of u.hits) if (h.t <= t && (g.zoom >= 4 || !h.velo)) g.dot(h.p, h.velo ? 2.2 : 2.8, N.hit);
      }
      if (!ev.short && (near || ev.L > 20)) g.dot(vtx, 4.5, N.signal);
    }
    /* labels */
    const len = x => A.si(x / 100, 'm'), name = u => u.q > 0 ? 'µ⁺' : 'µ⁻';
    if (near) {
      if (reach < 6) g.label([0, -R_MATERIAL * 100, Math.max(0.4, vtx[2] * 0.6)], T('material starts at 6 mm', 'o material comeza a 6 mm'), { dy: 20 });
      g.label(O, T('collision', 'colisión'), { dy: 22 });
      if (ev.short) { if (t >= ev.t) g.label(O, g.small ? `A′: ${len(ev.L)}` : T(`A′ decays after ${len(ev.L)}, too short to see`, `A′ desintégrase tras ${len(ev.L)}, imposible de ver`), { dy: -16, dx: -4, align: 'right', color: '#d9ccf5' }); }
      else if (t < ev.t) g.label(a.at, 'A′', { dy: -12, color: '#d9ccf5', size: 15 }); else g.label(vtx, g.small ? `A′: ${len(ev.LT)}` : T(`A′ decays ${len(ev.LT)} from the beam`, `A′ desintégrase a ${len(ev.LT)} do feixe`), { dy: -16, dx: -8, align: g.small ? 'center' : 'right', color: '#d9ccf5' });
      if (t >= ev.t) { const [p, q] = ev.mus.map(u => along(vtx, u.dir, reach * (ev.short ? 0.6 : 0.45))), [P, Q] = [g.project(p), g.project(q)], one = Math.hypot(P[0] - Q[0], P[1] - Q[1]) < 34 * g.dpr; const V = g.project(vtx); if ((t - ev.t) * 30 > reach * 0.4 && Math.hypot(P[0] - V[0], P[1] - V[1]) > (g.small ? 45 : 80) * g.dpr) { if (one) g.label(P[1] < Q[1] ? p : q, 'µ⁺ µ⁻', { dy: -12, color: '#fff', size: 15 }); else ev.mus.forEach((u, i) => g.label([p, q][i], name(u), { dy: (i ? Q[1] > P[1] : P[1] > Q[1]) ? 22 : -10, color: '#fff', size: 15 })); } }
    } else if (g.zoom < 8) {
      const far = g.project([0, 0, 1890]), here = g.project(O), endOn = Math.hypot(far[0] - here[0], far[1] - here[1]) < 150 * g.dpr * g.zoom;
      const x = T(`A′ decays ${len(ev.L)} away`, `A′ desintégrase a ${len(ev.L)}`);
      if (!endOn && t < ev.t && !(ev.away && t > 40)) g.label(a.at, 'A′', { dy: 26, color: '#fff' });
      if (!endOn && t >= ev.t) g.label(ev.L < 60 ? O : vtx, 'A′ → µ⁺µ⁻', { dy: 26, color: '#fff' });
      if (ev.away && t > 40) g.label(along(O, vtx.map(x => x / ev.L), 1500), x, { dy: 26, color: '#fff' });
      if (!ev.away) for (const [i, u] of ev.mus.entries()) if (t >= u.hits[u.hits.length - 1].t) { const e = u.path[u.path.length - 1], f = ev.mus[1 - i].path[u.path.length - 1], low = g.project(e)[1] > g.project(f)[1]; g.label(e, `${name(u)} ${A.sig(u.p, 2)} GeV`, { dy: low ? 24 : -12, color: '#fff', size: 14.5 }); }
    } else { g.label(O, T('collision', 'colisión'), { dy: 22 }); if (!ev.short && t >= ev.t && ev.L > 0.09 * reach) g.label(vtx, T('decay vertex', 'vértice'), { dy: -12 }); }
  }

  /* ---------- flight distance ---------- */
  const PARTS = [T('Looks prompt', 'Parece inmediata'), T('Displaced, in vacuum', 'Desprazada, no baleiro'), T('In material or beyond', 'No material ou máis alá')];
  function drawFlight(host, st, m) {
    const lo = m.L > 3e-4 ? 1e-5 : m.L > 3e-8 ? 1e-9 : m.L > 3e-12 ? 1e-13 : 1e-16, hi = m.L > 1.5 ? 1e3 : 10, f = x => Math.LN10 * x / m.L * Math.exp(-x / m.L);
    const P = A.plot(host, { x: { min: lo, max: hi, log: true, label: T('Transverse flight distance (m)', 'Distancia de voo transversal (m)') }, y: { min: 0, max: 1.05, ticks: [0, 0.25, 0.5, 0.75, 1], label: T('Decays per factor of 10', 'Desintegracións por factor 10') }, height: 320, pad: { r: 22 }, label: T('Distribution of the transverse flight distance', 'Distribución da distancia de voo transversal') });
    P.vband(lo, m.Lprompt, C.stone).vband(m.Lmat, hi, C.sand);
    const g = A.geo(lo, hi, 300).map(x => [x, f(x)]); P.area(g, C.sector, { opacity: 0.25 }).line(g, C.sector, { width: 2.4 });
    P.vline(m.Lprompt, { side: 'left', text: `${A.num(0.2)} ps` });
    if (m.L > lo && m.L < hi) { const px = P.x(m.L), right = px < P.W * 0.6 && !(P.x(R_MATERIAL) > px && P.x(R_MATERIAL) - px < 100); P.vline(m.L, { color: C.sector, dash: null, width: 1.2 }).text(m.L, 0.93, T(`mean ${A.si(m.L, 'm')}`, `media ${A.si(m.L, 'm')}`), { anchor: right ? 'start' : 'end', dx: right ? 6 : -6 }); }
    if (m.ev.LT > 100 * lo && m.ev.LT < 100 * hi) P.marker(m.ev.LT / 100, f(m.ev.LT / 100), { color: C.sector, r: 5 });
    P.vline(R_MATERIAL).text(R_MATERIAL, null, '6 mm', { dx: 6, py: P.pad.t + 14 });
    P.hover(x => [A.si(x, 'm'), `${A.t(T('Decayed before', 'Xa desintegrados'))}: ${pct(1 - Math.exp(-x / m.L))}`, `${A.t(T('Decay time', 'Tempo de desintegración'))}: ${A.si(x / (st.pt / m.m * CLIGHT), 's')}`]);
  }

  /* ---------- the applet ---------- */
  A.register({
    id: 'dark-photon',
    tab: T('Dark photons', 'Fotóns escuros'), tag: T('LHCb · narrow dimuon peak', 'LHCb · pico estreito en dimuóns'),
    title: T('Dark photons to two muons at LHCb', 'Fotóns escuros a dous muóns en LHCb'),
    blurb: T('Dark matter could have its own version of light. If the dark photon mixes a little with the ordinary one, LHC collisions produce it, and it can decay to a pair of muons. It would show up as a narrow peak in the mass of the pair or, if the mixing is tiny, as two muons born away from the collision.',
      'A materia escura podería ter a súa propia versión da luz. Se o fotón escuro se mestura un pouco co ordinario, as colisións do LHC prodúceno, e pode desintegrarse nun par de muóns. Veriámolo como un pico estreito na masa do par ou, se a mestura é minúscula, como dous muóns que nacen lonxe da colisión.'),
    presets: [
      { label: T('A clear peak', 'Un pico claro'), set: { mass: 20, eps2: 1.3e-5 } },
      { label: T('Edge of Run 2', 'No límite do Run 2'), set: { mass: 5, eps2: 3e-6 } },
      { label: T('With 300 fb^{−1}', 'Con 300 fb^{−1}'), set: { mass: 20, eps2: 1.5e-6, lumi: 300 } },
      { label: T('Long-lived', 'Vida longa'), set: { mass: 0.25, eps2: 1e-9 } },
      { label: T('Under the J/ψ', 'Baixo o J/ψ'), set: { mass: 3.1, eps2: 1e-5 } }],
    params: [
      { id: 'mass', label: T('Dark photon mass', 'Masa do fotón escuro'), unit: 'GeV', min: 0.215, max: 70, value: 20, log: true, digits: 3 },
      { id: 'eps2', label: T('Kinetic mixing ε^{2}', 'Mestura cinética ε^{2}'), min: 1e-12, max: 1e-4, value: 1.3e-5, log: true, digits: 2, hint: T('Strength of the coupling to ordinary matter, relative to the photon. The smaller it is, the fewer dark photons are made and the longer they live.', 'Intensidade do acoplamento á materia ordinaria, relativa á do fotón. Canto menor é, menos fotóns escuros se producen e máis tempo viven.') },
      { id: 'lumi', label: T('Integrated luminosity', 'Luminosidade integrada'), unit: 'fb^{−1}', min: 1, max: 300, value: RUN2, log: true, digits: 3, hint: T('Amount of data. The Run 2 search used 5.5; LHCb aims at 300 in the long run.', 'Cantidade de datos. A busca do Run 2 usou 5,5; LHCb aspira a chegar a 300 a longo prazo.') },
      { id: 'pt', label: T('A′ transverse momentum', 'Momento transversal do A′'), unit: 'GeV', min: 1, max: 30, value: 5, log: true, digits: 2, hint: T('Only affects the flight distance and the event display.', 'Só afecta á distancia de voo e ao suceso animado.') }],
    compute,
    readouts(st, m) {
      const skip = m.veto && T('not searched', 'non se busca');
      return [
        { label: T('Lifetime', 'Vida media'), value: A.si(m.tau, 's'), note: T(`natural width ${A.si(m.gamma * 1e9, 'eV')}; the detector resolves ${mev(m.s)}`, `anchura natural ${A.si(m.gamma * 1e9, 'eV')}; o detector resolve ${mev(m.s)}`) },
        { label: T('Mean transverse flight', 'Voo transversal medio'), value: A.si(m.L, 'm'), note: T(`for p_{T} = ${A.sig(st.pt, 2)} GeV`, `para p_{T} = ${A.sig(st.pt, 2)} GeV`) },
        { label: T('Prompt signal S', 'Sinal inmediato S'), value: skip ? '–' : count(m.S), note: skip || T(`within ±2σ; ${pct(m.f)} of all decays look prompt`, `en ±2σ; ${pct(m.f)} das desintegracións parecen inmediatas`) },
        { label: T('Background B', 'Fondo B'), value: skip ? '–' : A.sig(m.B, 3), note: skip || T('candidates within ±2σ', 'candidatos en ±2σ') },
        { label: 'S/√B', value: skip ? '–' : count(m.z), note: skip || T('prompt search only', 'só a busca inmediata'), hot: true }];
    },
    work: { en: 'I was one of the contact authors of the LHCb search with the full Run 2 data.', gl: 'fun un dos autores de contacto da procura de LHCb con todos os datos do Run 2.' },
    panels: [
      { title: T('What the search sees: the mass of the muon pair', 'O que ve a busca: a masa do par de muóns'), span: 'full',
        caption: T('Zoom around the dark photon mass, in bins of half the mass resolution. The vertical axis of the upper plot does not always start at zero, so check its numbers. The lower plot subtracts the expected background.', 'Ampliación arredor da masa do fotón escuro, en intervalos de media resolución en masa. O eixo vertical da gráfica de arriba non sempre empeza en cero: fíxate nos números. A de abaixo resta o fondo esperado.'),
        key: (st, m) => m.veto ? [{ color: '#7fbfdc', label: T('Prompt muon pairs', 'Pares de muóns inmediatos') }, { color: '#bfdeec', label: T('Misidentified hadrons and heavy-quark decays', 'Hadróns mal identificados e quarks pesados') }, { color: C.stone, label: T('Skipped regions', 'Rexións excluídas da busca') }]
          : [{ color: C.ink, type: 'dot', label: T('Simulated data', 'Datos simulados') }, { color: '#bfdeec', label: T('Expected background', 'Fondo esperado') }, { color: C.signal, label: T('Dark photon signal', 'Sinal do fotón escuro') }],
        draw: drawLead },
      { title: T('Where to look: mass against mixing', 'Onde buscar: masa fronte a mestura'), span: 'full',
        caption: T('Click or drag to move the point. A strong mixing gives a visible prompt peak (top). A tiny mixing gives few dark photons, but at low mass they live long enough to leave the collision point (bottom left).', 'Preme ou arrastra para mover o punto. Unha mestura forte dá un pico inmediato visible (arriba). Unha mestura minúscula dá poucos fotóns escuros, pero a masas baixas viven o suficiente para afastarse do punto de colisión (abaixo á esquerda).'),
        key: st => [{ color: C.excl, label: T(`Toy reach, S > 2√B with ${A.sig(st.lumi, 3)} fb^{−1}`, `Alcance simplificado, S > 2√B con ${A.sig(st.lumi, 3)} fb^{−1}`) }, { color: C.ink, type: 'dash', label: T('Published Run 2 limit (typical)', 'Límite publicado do Run 2 (típico)') }, { color: C.sector, type: 'dash', label: T('Constant lifetime', 'Vida media constante') }, { color: C.stone, label: T('Skipped regions', 'Rexións excluídas da busca') }, { color: C.signal, type: 'dot', label: T('Your point', 'O teu punto') }],
        draw: drawPlane },
      { title: T('What happens in the detector', 'Que pasa no detector'), span: 'full',
        caption: T('One simulated decay, with true angles, distances and times. Play it, drag to rotate it, and go to the vertex with the buttons below. The muons of a light dark photon leave almost on top of each other, until the magnet bends them apart.', 'Unha desintegración simulada, cos ángulos, as distancias e os tempos reais. Reprodúcea, arrastra para xirala e achégate ao vértice cos botóns de abaixo. Os muóns dun fotón escuro lixeiro saen case superpostos, ata que o imán os separa.'),
        key: [{ color: C.sectorNavy, type: 'dash', label: T('Dark photon A′ (invisible)', 'Fotón escuro A′ (invisible)') }, { color: A.NAVY.muon, type: 'line', label: T('Muons', 'Muóns') }, { color: A.NAVY.track, type: 'line', label: T('Other particles', 'Outras partículas') }],
        draw: drawEvent },
      { title: T('How far it flies', 'Ata onde voa'), span: 'full',
        caption: T('Every decay is different: the distances follow an exponential law. Too short, and it looks prompt; too long, and it reaches the detector material, where other processes can fake a displaced vertex.', 'Cada desintegración é distinta: as distancias seguen unha lei exponencial. Se o voo é curto de máis, a desintegración parece inmediata; se é longo de máis, chega ao material do detector, onde outros procesos poden imitar un vértice desprazado.'),
        key: (st, m) => [m.f, Math.max(0, 1 - m.f - m.beyond), m.beyond].map((f, i) => ({ color: [C.stone, '#ffffff;border:1px solid #c3ccd1', C.sand][i], label: `${A.t(PARTS[i])}: ${pct(f)}` })).concat({ color: C.sector, type: 'dot', label: T('The event above', 'O suceso de arriba') }),
        draw: drawFlight }],
    physics: {
      en: `<p>A dark photon A′ couples to electric charge like the ordinary photon, but weakened by a factor ε. It decays to any charged pair light enough. Its rate to a lepton pair, and its lifetime, follow from its mass m and ε² alone:</p>
<p class="eq">Γ(A′→ℓℓ) = (ε²α/3) m (1 + 2m<sub>ℓ</sub>²/m²) √(1 − 4m<sub>ℓ</sub>²/m²), &nbsp; τ = ħ/Γ<sub>tot</sub></p>
<p>The rate to hadrons is (ε²α/3) m R(m), where R is the measured ratio of e<sup>+</sup>e<sup>−</sup>→hadrons to e<sup>+</sup>e<sup>−</sup>→µ<sup>+</sup>µ<sup>−</sup>. Here R is a rough curve: ρ, ω and φ peaks plus steps. No invisible decays are included, and α = 1/137.</p>
<p>Whatever makes an off-shell photon γ* also makes an A′. The prompt muon pairs in the data therefore predict the signal, with no need for a production model. In a window of ±2σ around m, with σ the mass resolution:</p>
<p class="eq">S/B<sub>γ*</sub> = ε⁴ (π/8) m²/(Γ<sub>tot</sub> σ) ≈ (3π/8) (m/σ) ε²/[α (N<sub>ℓ</sub> + R)]</p>
<p>N<sub>ℓ</sub> counts the leptons light enough. The applet takes B<sub>γ*</sub> (prompt muon pairs) and B (all candidates) from the LHCb spectrum, and scales both with luminosity. It keeps the 95% of the peak that falls inside the window and the fraction 1 − e<sup>−0.2 ps/τ</sup> of decays that look prompt. The toy reach is where S = 2√B.</p>
<p>The mean transverse flight distance is L<sub>T</sub> = (p<sub>T</sub>/m) cτ. Displaced decays have very little background as long as they happen in vacuum, before the first material of the vertex detector (VELO), about 6 mm from the beam.</p>
<p>The event display gives the A′ the chosen p<sub>T</sub> and a rapidity between 2.5 and 4, draws its decay time from the exponential law and lets it decay evenly in all directions in its own rest frame. It shows the first try in which both muons cross the detector. The magnet is a single sideways kick of 1.2 GeV.</p>`,
      gl: `<p>Un fotón escuro A′ acóplase á carga eléctrica coma o fotón ordinario, pero debilitado por un factor ε. Desintégrase en calquera par cargado abondo lixeiro. O ritmo co que produce un par de leptóns e a súa vida media dependen só da masa m e de ε²:</p>
<p class="eq">Γ(A′→ℓℓ) = (ε²α/3) m (1 + 2m<sub>ℓ</sub>²/m²) √(1 − 4m<sub>ℓ</sub>²/m²), &nbsp; τ = ħ/Γ<sub>tot</sub></p>
<p>O ritmo a hadróns é (ε²α/3) m R(m), onde R é o cociente medido entre e<sup>+</sup>e<sup>−</sup>→hadróns e e<sup>+</sup>e<sup>−</sup>→µ<sup>+</sup>µ<sup>−</sup>. Aquí R é unha curva aproximada: os picos do ρ, do ω e do φ, máis uns chanzos. Non se inclúen desintegracións invisibles, e α = 1/137.</p>
<p>Todo o que produce un fotón virtual γ* produce tamén un A′. Por iso os pares de muóns inmediatos dos propios datos predín o sinal, sen necesidade dun modelo de produción. Nunha xanela de ±2σ arredor de m, con σ a resolución en masa:</p>
<p class="eq">S/B<sub>γ*</sub> = ε⁴ (π/8) m²/(Γ<sub>tot</sub> σ) ≈ (3π/8) (m/σ) ε²/[α (N<sub>ℓ</sub> + R)]</p>
<p>N<sub>ℓ</sub> conta os leptóns abondo lixeiros. O modelo toma B<sub>γ*</sub> (pares de muóns inmediatos) e B (todos os candidatos) do espectro de LHCb, e escala os dous coa luminosidade. Queda co 95% do pico que cae dentro da xanela e coa fracción 1 − e<sup>−0,2 ps/τ</sup> de desintegracións que parecen inmediatas. O alcance simplificado é a liña onde S = 2√B.</p>
<p>A distancia media de voo transversal é L<sub>T</sub> = (p<sub>T</sub>/m) cτ. As desintegracións desprazadas teñen moi pouco fondo mentres ocorran no baleiro, antes do primeiro material do detector de vértices (VELO), a uns 6 mm do feixe.</p>
<p>No suceso animado, o A′ ten o p<sub>T</sub> escollido e unha rapidez entre 2,5 e 4. O seu tempo de desintegración sae da lei exponencial, e no seu sistema en repouso desintégrase por igual en todas as direccións. Móstrase o primeiro intento no que os dous muóns atravesan o detector. O imán é un único empuxón lateral de 1,2 GeV.</p>` },
    caveat: T('This is a simplified model, not an official LHCb result. The numbers of candidates, the published limit and the displaced regions were read off the published figures by eye, so expect sizeable errors. The mass resolution is a smooth guess: 0.4% of the mass above 1 GeV and better below, chosen so that the toy reach agrees with the published limit within a factor of two. The projections to other luminosities keep the Run 2 detector, trigger and selection. Mixing with the Z boson is ignored, and it matters near the top of the mass range. The efficiency of the displaced search is not modelled, so no significance is given for it.',
      'Isto é un modelo simplificado, non un resultado oficial de LHCb. O número de candidatos, o límite publicado e as rexións de desprazados están lidos a ollo das figuras publicadas, así que hai que contar con erros apreciables. A resolución en masa é unha estimación suave: 0,4% da masa por riba de 1 GeV e mellor por debaixo, escollida para que o alcance simplificado concorde co límite publicado nun factor dous. As proxeccións a outras luminosidades manteñen o detector, o trigger e a selección do Run 2. Ignórase a mestura co bosón Z, que importa preto do extremo superior do rango de masas. A eficiencia da busca de desprazados non está modelada, polo que non se dá ningunha significancia para ela.'),
    refs: [
      { text: T('LHCb, Search for A′→µ^{+}µ^{−} decays, Phys. Rev. Lett. 124 (2020) 041801', 'LHCb, Search for A′→µ^{+}µ^{−} decays, Phys. Rev. Lett. 124 (2020) 041801'), url: 'https://arxiv.org/abs/1910.06926' },
      { text: T('P. Ilten, Y. Soreq, J. Thaler, M. Williams, W. Xue, Proposed inclusive dark photon search at LHCb, Phys. Rev. Lett. 116 (2016) 251803', 'P. Ilten, Y. Soreq, J. Thaler, M. Williams, W. Xue, Proposed inclusive dark photon search at LHCb, Phys. Rev. Lett. 116 (2016) 251803'), url: 'https://arxiv.org/abs/1603.08926' }]
  });
  /* for numerical tests in node only */
  if (typeof module !== 'undefined') module.exports = { simulate, point, reach, LIMIT, ratioR, vetoAt };
})();
