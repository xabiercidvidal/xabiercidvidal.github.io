/* Quirks: a pair of heavy particles tied by an unbreakable string, crossing a simplified detector.
   The physics is in quirk-core.js; this file is the interface. */
(function () {
  'use strict';
  const A = window.Applets, C = A.C, Q = window.Quirk;
  /* a "signature" is a kind of event: jetPT = push from a recoiling jet (GeV), slow = made almost at rest, R/Z = half size of the view (cm) */
  const MODES = { flat: { jetPT: 250, R: 135, Z: 230, lam: 398 }, alone: { jetPT: 0, R: 135, Z: 230, lam: 794 }, late: { slow: true, R: 290, Z: 520, lam: 631 } };
  const N = A.NAVY, STRING = '#f3b49f', KEY = { endcap: '#e67fb8', barrel: N.photon, tracker: N.hit, muon: N.muon }; // subdetector -> colour
  const T = (en, gl) => A.t({ en, gl });
  const len = c => c >= 100 ? A.num(c / 100, 1) + ' m' : c >= 1 ? A.num(c, c < 10 ? 1 : 0) + ' cm' : c >= 0.1 ? A.num(c * 10, 0) + ' mm' : c >= 1e-4 ? A.num(c * 1e4, 0) + ' µm' : T('less than 1 µm', 'menos de 1 µm');
  const lamText = v => v < 995 ? A.num(v, 0) + ' eV' : A.num(v / 1000, 1) + ' keV';
  const place = r => ({ calorimeter: T('calorimeter', 'calorímetro'), tracker: T('tracker', 'detector de trazas'), muon: T('muon system', 'sistema de muóns'), coil: T('magnet coil', 'bobina do imán'), gap: T('detector', 'detector') }[r] || T('detector', 'detector'));

  /* ---------- one event ---------- */
  function build(key, mode, mass, lambda, seed) {
    const m = MODES[mode], ev = Q.simulate({ mass, lambda, ...Q.sample({ mass, jetPT: m.jetPT, slow: m.slow }, Q.rng(seed)) });
    const tShow = m.slow ? ev.tEnd + (ev.end === 'annihilated' ? 14 : 0) : Math.min(ev.tTracker + 1, ev.tEnd);
    const R = Q.rng(seed + 99), tracks = [];
    for (let c = 0; c * 25 < tShow; c++) for (let i = 0; i < (c ? 14 : 26); i++) { const eta = 4 * R() - 2, ph = 6.283 * R(), pt = 0.6 - 1.5 * Math.log(R() + 1e-3), q = R() < .5 ? 1 : -1; tracks.push({ t0: 25 * c, eta, ph, k: q * 0.0114 / pt }); }
    const b = burst(ev, R);
    const sep = ev.path.map(p => [p[0], Math.hypot(p[1] - p[4], p[2] - p[5], p[3] - p[6])]);
    return { key, mode, mass, lambda, ev, tShow, tracks, burst: b.hits, jets: b.jets, sep, late: !!m.slow, sig: m.slow && ev.end !== 'annihilated' ? 'moving' : ev.signature.key };
  }
  /* the annihilation, schematic: two back-to-back sprays from the stopping point, at the speed of light */
  function burst(ev, R) {
    const hits = [], jets = []; if (ev.end !== 'annihilated') return { hits, jets };
    const n = () => Math.sqrt(-2 * Math.log(R() + 1e-9)) * Math.cos(6.283 * R()), c = 2 * R() - 1, p = 6.283 * R(), s = Math.sqrt(1 - c * c), ax = [s * Math.cos(p), s * Math.sin(p), c];
    for (const sg of [1, -1]) {
      jets.push(ax.map(a => a * sg));
      for (let i = 0; i < 22; i++) {
        const u = ax.map(a => sg * a + .13 * n()), l = Math.hypot(...u), muon = i === 0; let left = 25 - 45 * Math.log(R() + 1e-3), depth = 0;
        for (let q = 2; q < 900 && left > 0; q += 4) {
          const x = u.map((a, k) => ev.where[k] + a / l * q), reg = Q.region(Math.hypot(x[0], x[1]), Math.abs(x[2])), name = reg && reg[0]; if (!reg) continue;
          if (name === 'calorimeter') { if (!muon) { depth += 4; left -= 4; } for (let k = 0; k < (muon ? .3 : 2.2); k++) if (R() < .7) { const w = muon ? .5 : 1.5 + .12 * depth; hits.push([x[0] + w * n(), x[1] + w * n(), x[2] + w * n(), q / Q.C, Math.abs(x[2]) > 316 ? 'endcap' : 'barrel']); } }
          else if (name === 'tracker' ? R() < .3 : name === 'muon' && muon && R() < .12) hits.push([...x, q / Q.C, name]);
        }
      }
    }
    return { hits, jets };
  }

  /* heavy settings take up to half a second: keep the last event while a slider moves, then compute */
  let last = null, timer = 0;
  function event(s, seed) {
    const key = [s.mode, s.mass, s.lambda, seed].join('|');
    if (last && last.key === key) return last;
    if (!last || last.mode !== s.mode) { clearTimeout(timer); return last = build(key, s.mode, s.mass, s.lambda, seed + 3); }
    clearTimeout(timer); const { mode, mass, lambda } = s; timer = setTimeout(() => { last = build(key, mode, mass, lambda, seed + 3); A.redraw(); }, 90);
    return last;
  }

  function verdict(m) {
    const e = m.ev, jet = MODES[m.mode].jetPT;
    const rare = m.late ? T(' Pairs this slow are rare: this one was picked because it can stop.', ' Os pares tan lentos son raros: este escolleuse porque pode parar.') : '';
    switch (m.sig) {
      case 'plane': return T(`Both quirks cross the tracker. They swing up to ${len(e.maxSep)} apart, yet their ${e.hits.length} hits lie in a single plane to about ${len(e.plane.rms)}. Two unrelated particles would rarely do that.`, `Os dous quirks atravesan o detector de trazas. Chegan a separarse ${len(e.maxSep)}, pero os seus ${e.hits.length} impactos están nun mesmo plano, cunha marxe duns ${len(e.plane.rms)}. Dúas partículas sen relación raramente farían iso.`);
      case 'single': return T(`The string is so strong that the quirks stay within ${len(e.maxSep)} of each other. The pair looks like one heavy, straight track.`, `A corda é tan forte que os quirks nunca se afastan máis de ${len(e.maxSep)}. O par parece unha soa traza recta e pesada.`);
      case 'missed': return T('The pair leaves too few hits to be recognised: most of its path runs close to the beam pipe.', 'O par deixa moi poucos impactos para recoñecelo: case todo o percorrido vai preto do tubo do feixe.') + (jet ? T(' It happens even with a recoiling jet. Try a new event.', ' Pasa mesmo cando hai un jet que o empurra. Proba outro suceso.') : T(' A jet recoiling against the pair would push it into the detector.', ' Un jet en sentido contrario empuxaría o par cara ao detector.'));
      case 'moving': return T('This pair has not stopped inside the detector within 400 ns. Try a stronger string or a lighter quirk.', 'Este par non parou dentro do detector en 400 ns. Proba cunha corda máis forte ou cun quirk máis lixeiro.') + rare;
      default: return (e.signature.key === 'late' ? T(`The pair slows down, stops in the ${place(e.region)} and annihilates ${A.num(e.tEnd, 0)} ns after it was made, ${A.num(e.signature.offset, 1)} ns away from the nearest proton collision.`, `O par vai freando, para no ${place(e.region).replace(/^bobina/, 'interior da bobina')} e aniquílase ${A.num(e.tEnd, 0)} ns despois de nacer, a ${A.num(e.signature.offset, 1)} ns da colisión de protóns máis próxima.`) : '') + rare;
    }
  }
  /* ---------- event display ---------- */
  const EV = { cur: null };
  function lead(host, s, m) {
    const v = MODES[m.mode], ev = m.ev, late = m.late; host.dataset.verdict = m.sig;
    A.view3d(host, { key: m.key, Z: v.Z, R: v.R * 1.07, center: [0, 0, 0], focus: ev.end === 'annihilated' ? ev.where : [0, 0, 0], zoomMax: 16, tMax: m.tShow, dur: late ? 10 : 7, pace: t => late && t >= ev.tEnd ? .3 : 1, yaw: -.5, pitch: .28,
      label: { en: 'Animated quirk pair crossing a simplified CMS detector', gl: 'Animación dun par de quirks que atravesa un detector CMS simplificado' }, onTime: t => EV.cur && EV.cur(t),
      draw(g, t) {
        g.line([[0, 0, -v.Z], [0, 0, v.Z]], N.det, { width: 1, alpha: .8 });
        for (const [r, z] of [[10.9, 27], [49.8, 65], [108, 110]]) g.tube(r, -z, z, N.det, { alpha: .6 });
        if (late) { g.tube(129, -300, 300, N.calo, { alpha: .55 }); g.tube(290, -300, 300, N.calo, { alpha: .55 }); for (const q of [1, -1]) for (const z of [317, 390, 470, 555]) { g.ring(30, q * z, N.calo, { alpha: .55 }); g.ring(250, q * z, N.calo, { alpha: .55 }); } }
        for (const k of m.tracks) { const age = t - k.t0; if (age < 0) continue; const a = late ? Math.max(0, .8 - age / 18) : .5; if (a <= 0) continue; // helices in 3.8 T, at the speed of light
          const smax = Math.min(age * Q.C / Math.cosh(k.eta), 108, 1.8 / Math.abs(k.k)), pts = []; for (let i = 0; i <= 12; i++) { const d = smax * i / 12, z = d * Math.sinh(k.eta); if (Math.abs(z) > 270) break; const h = k.k * d; pts.push([Math.sin(h) / k.k * Math.cos(k.ph) - (1 - Math.cos(h)) / k.k * Math.sin(k.ph), Math.sin(h) / k.k * Math.sin(k.ph) + (1 - Math.cos(h)) / k.k * Math.cos(k.ph), z]); } g.line(pts, N.track, { width: 1, alpha: a }); }
        const since = t % 25; if (since < 2 && t < m.tShow) g.dot([0, 0, 0], 4 + 7 * (1 - since / 2), N.flash, .9);
        const done = late ? 0 : A.clamp((t / m.tShow - .93) / .06, 0, 1);
        if (done && ev.plane && m.sig === 'plane') { const p = ev.plane, q = ev.hits.map(h => { const d = [h.x - p.centre[0], h.y - p.centre[1], h.z - p.centre[2]]; return [p.u, p.v].map(w => w[0] * d[0] + w[1] * d[1] + w[2] * d[2]); }), mm = i => [Math.min(...q.map(a => a[i])) - 8, Math.max(...q.map(a => a[i])) + 8], a0 = mm(0), b0 = mm(1);
          g.poly([[0, 0], [1, 0], [1, 1], [0, 1]].map(([i, j]) => [0, 1, 2].map(k => p.centre[k] + a0[i] * p.u[k] + b0[j] * p.v[k])), '#efe5d1', .24 * done); }
        let n = ev.path.findIndex(p => p[0] > t); if (n < 0) n = ev.path.length; const seen = ev.path.slice(0, n);
        for (let i = 0; i < 24; i++) { const p = ev.path.find(p => p[0] >= m.tShow * i / 24); if (p && p[0] <= t) g.line([p.slice(1, 4), p.slice(4)], STRING, { width: .8, alpha: .45 }); }
        if (seen.length > 1) for (const o of [1, 4]) g.line(seen.map(p => [p[o], p[o + 1], p[o + 2]]), N.signal, { width: 2.4 });
        const h = seen[seen.length - 1], dead = ev.end === 'annihilated' && t >= ev.tEnd;
        if (h && !dead) { g.line([h.slice(1, 4), h.slice(4)], STRING, { width: 1.4 }); g.dot(h.slice(1, 4), 4.2, N.signal); g.dot(h.slice(4), 4.2, N.signal); }
        for (const q of ev.hits) if (q.t <= t) g.dot([q.x, q.y, q.z], late ? 1.8 : 3, N.hit, .95);
        if (dead) { const w = ev.where, a = t - ev.tEnd; if (a < 3) g.dot(w, 10 + 14 * a / 3, N.flash, .5);
          for (const j of m.jets) { const l = Math.min(a * Q.C, 150); g.line([w, w.map((x, k) => x + l * j[k])], N.soft, { width: 2, alpha: .9 }); }
          for (const b of m.burst) if (b[3] < a) g.dot(b, b[4] === 'tracker' ? 1.3 : 1.7, KEY[b[4]], .8); }
        if (g.zoom < 3) { g.label([0, 108, 0], { en: 'tracker', gl: 'detector de trazas' }); if (late && !g.small) g.label([0, 290, 0], { en: 'calorimeters', gl: 'calorímetros' }); g.label([0, 0, v.Z * .97], { en: 'beam', gl: 'feixe' }); }
      } });
    let p = host.querySelector('.qtext'); if (!p) { p = document.createElement('p'); p.className = 'qtext'; p.style.cssText = 'margin-top:12px;min-height:3.2em'; host.append(p); } p.textContent = verdict(m);
  }

  /* ---------- plots ---------- */
  function sepPlot(host, s, m) {
    const pts = m.sep.filter(p => p[0] <= m.tShow), n = pts.length, k = Math.max(1, Math.floor(n / 1500)), top = Math.max(...pts.map(p => p[1])), cm = top >= 1, f = cm ? 1 : 10;
    const p = A.plot(host, { x: { min: 0, max: m.tShow, label: { en: 'Time since the collision (ns)', gl: 'Tempo desde a colisión (ns)' } }, y: { min: 0, max: top * f * 1.12 || 1, label: cm ? { en: 'Separation (cm)', gl: 'Separación (cm)' } : { en: 'Separation (mm)', gl: 'Separación (mm)' } }, label: { en: 'Distance between the two quirks against time', gl: 'Distancia entre os dous quirks fronte ao tempo' } });
    if (m.late) { for (let t = 25; t < m.tShow; t += 25) p.vline(t, { color: C.muon, dash: '2 4', width: 1.2 }); if (m.ev.end === 'annihilated') p.vline(m.ev.tEnd, { color: C.signal, dash: null, width: 2, text: { en: 'annihilation', gl: 'aniquilación' }, side: 'left' }); }
    /* keep the extremes of every slice so that fast swings are not lost */
    const show = []; for (let i = 0; i < n; i += k) { let a = pts[i], b = pts[i]; for (let j = i; j < Math.min(n, i + k); j++) { if (pts[j][1] < a[1]) a = pts[j]; if (pts[j][1] > b[1]) b = pts[j]; } (a[0] < b[0] ? [a, b] : [b, a]).forEach(q => show.push([q[0], q[1] * f])); }
    let turns = 0; for (let i = 1; i < n - 1; i++) if (pts[i][1] < pts[i - 1][1] && pts[i][1] <= pts[i + 1][1]) turns++;
    if (turns > host.clientWidth / 12) {   // too many swings to draw one by one: show how wide they are
      const B = 60, env = []; for (let i = 0; i <= B; i++) { const a = m.tShow * (i - 1) / B, b = m.tShow * (i + 1) / B; let y = 0; for (const q of pts) if (q[0] >= a && q[0] <= b && q[1] > y) y = q[1]; if (m.ev.end !== 'annihilated' || m.tShow * i / B <= m.ev.tEnd) env.push([m.tShow * i / B, y * f]); }
      if (m.ev.end === 'annihilated') env.push([m.ev.tEnd, 0]);
      p.area(env, C.signal, { opacity: .22 }).line(env, C.signal, { width: 1.8 }).text(m.tShow * .04, top * f * .5, { en: `more than ${A.num(Math.floor(turns / 10) * 10, 0)} swings`, gl: `máis de ${A.num(Math.floor(turns / 10) * 10, 0)} vaivéns` });
    } else p.line(show, C.signal, { width: 1.8 });
    p.hover(t => { const q = pts.reduce((a, b) => Math.abs(b[0] - t) < Math.abs(a[0] - t) ? b : a); return [`${A.num(q[0], 1)} ns`, `${T('separation', 'separación')}: ${len(q[1])}`]; });
    const cur = document.createElementNS('http://www.w3.org/2000/svg', 'line'); for (const [a, b] of [['y1', p.pad.t], ['y2', p.H - p.pad.b], ['stroke', C.ink], ['stroke-width', 1.4]]) cur.setAttribute(a, b); p.top.append(cur);
    EV.cur = t => { if (!cur.isConnected) return; const x = p.x(A.clamp(t, 0, m.tShow)); cur.setAttribute('x1', x); cur.setAttribute('x2', x); }; const L = host.closest('.stage').querySelector('.v3'); EV.cur(L && L._view ? L._view.t : 0);
  }
  function edgePlot(host, s, m) {
    const h = m.ev.hits, pl = m.ev.plane; if (!pl) { A.plot(host, { x: { min: -100, max: 100, label: { en: 'Along the plane (cm)', gl: 'Ao longo do plano (cm)' } }, y: { min: -2, max: 2, label: { en: 'Off the plane (mm)', gl: 'Fóra do plano (mm)' } } }).text(0, 0, { en: 'Too few hits to define a plane', gl: 'Hai poucos impactos para definir un plano' }, { anchor: 'middle' }); return; }
    const d = h.map(q => { const v = [q.x - pl.centre[0], q.y - pl.centre[1], q.z - pl.centre[2]], dt = w => v[0] * w[0] + v[1] * w[1] + v[2] * w[2]; return [dt(pl.u), dt(pl.normal) * 10, q.q]; });
    const X = Math.max(...d.map(q => Math.abs(q[0]))) * 1.08, Y = Math.max(1, Math.max(...d.map(q => Math.abs(q[1]))) * 1.25);
    const p = A.plot(host, { x: { min: -X, max: X, label: { en: 'Along the plane (cm)', gl: 'Ao longo do plano (cm)' } }, y: { min: -Y, max: Y, label: { en: 'Off the plane (mm)', gl: 'Fóra do plano (mm)' } }, label: { en: 'Hits seen edge-on to the plane', gl: 'Impactos vistos de canto' } });
    p.area([[-X, pl.rms * 10], [X, pl.rms * 10]], C.excl, { base: [[-X, -pl.rms * 10], [X, -pl.rms * 10]] });
    p.points(d.filter(q => !q[2]), { color: C.signal, errors: false, r: 3.4 }).points(d.filter(q => q[2]), { color: C.bkg, errors: false, r: 3.4 });
    p.hover((x, y) => { const q = d.reduce((a, b) => Math.abs(b[0] - x) < Math.abs(a[0] - x) ? b : a); return [`${A.num(q[1] * 1000, 0)} µm ${T('off the plane', 'fóra do plano')}`]; });
  }
  function energyPlot(host, s, m) {
    const M2 = 2 * m.mass, F = Q.stringForce(m.lambda), Lmax = 2 * m.mass * (m.ev.params.x - 1) / F, R = M2 / F * 1.15, big = R >= 100, f = big ? .01 : R < 1 ? 10 : 1, u = big ? 'm' : R < 1 ? 'mm' : 'cm', K0 = Lmax * F;
    const p = A.plot(host, { height: 300, x: { min: 0, max: R * f, label: { en: `Distance between the quirks (${u})`, gl: `Distancia entre os quirks (${u})` } }, y: { min: 0, max: M2 * 1.15, label: { en: 'Energy (GeV)', gl: 'Enerxía (GeV)' } }, label: { en: 'Energy stored in the string against its length', gl: 'Enerxía gardada na corda segundo a súa lonxitude' } });
    const sm = host.clientWidth < 480, right = Lmax > R * .6, low = K0 < M2 * .12;
    p.vband(Lmax * f, R * f, C.stone).line([[0, 0], [R * f, R * F]], C.sector, { width: 2.6 });
    p.hline(M2, { color: C.ink }).text(R * f * .02, M2, sm ? { en: 'needed to break the string', gl: 'necesaria para romper a corda' } : { en: 'needed to make a new pair and break the string', gl: 'necesaria para crear outro par e romper a corda' }, { dy: -7 });
    p.hline(K0, { color: C.signal }).text(R * f * .98, K0, sm ? { en: 'available', gl: 'dispoñible' } : { en: 'available: the motion of the pair', gl: 'dispoñible: o movemento do par' }, { anchor: 'end', dy: -7 });
    p.marker(Lmax * f, K0).text(Lmax * f, K0, sm ? { en: 'turning point', gl: 'volta aquí' } : { en: 'the quirks turn back here', gl: 'os quirks dan volta aquí' }, { dx: right ? -12 : low ? 26 : 12, dy: low ? -12 : 20, anchor: right ? 'end' : 'start' });
    p.hover(x => [`${len(x / f)}`, `${A.num(x / f * F, 0)} GeV`]);
  }
  /* length of the string: about 10 cm x (m / 1 TeV) x (1 keV / Lambda)^2 */
  const strLen = (mass, lam) => 10 * mass / 1000 * (1000 / lam) ** 2, lamOf = (mass, L) => 1000 * Math.sqrt(10 * mass / 1000 / L);
  function planePlot(host, s) {
    const p = A.plot(host, { height: host.clientWidth < 480 ? 290 : 330, pad: { r: 24, l: 70 }, x: { min: 200, max: 2000, label: { en: 'Quirk mass (GeV)', gl: 'Masa do quirk (GeV)' } }, y: { min: 100, max: 2000, log: true, ticks: [100, 200, 500, 1000, 2000], label: { en: 'String scale Λ (eV)', gl: 'Escala da corda Λ (eV)' } }, label: { en: 'Length of the string against mass and string scale', gl: 'Lonxitude da corda segundo a masa e a escala da corda' } });
    for (const [L, t] of [[1000, '10 m'], [100, '1 m'], [10, '10 cm']]) { p.line(A.lin(200, 2000, 60).map(m => [m, lamOf(m, L)]).filter(q => q[1] >= 100 && q[1] <= 2000), C.sector, { width: 1.8, dash: '6 4' }); const mx = [1750, 1500, 1250].find(m => lamOf(m, L) > 112 && lamOf(m, L) < 1750); if (mx) p.text(mx, lamOf(mx, L) * 1.08, t, { anchor: 'middle' }); }
    p.marker(s.mass, s.lambda).onPick((x, y) => A.set({ mass: Math.round(x / 50) * 50, lambda: +y.toPrecision(3) })).hover((x, y) => [`${A.num(x, 0)} GeV, ${lamText(y)}`, `${T('string', 'corda')}: ~ ${len(strLen(x, y))}`]);
  }

  let lastMode = null, lastLam = null;
  A.register({
    id: 'quirks', tab: { en: 'Quirks', gl: 'Quirks' }, tag: { en: 'CMS · a pair on a string', gl: 'CMS · un par cunha corda' },
    title: { en: 'Quirks: two particles tied by a string', gl: 'Quirks: dúas partículas unidas por unha corda' },
    blurb: { en: 'Quirks would be heavy particles made in pairs and tied by the string of a new force. Unlike the string between ordinary quarks, this one never breaks. The pair swings back and forth as it flies, and leaves traces that no known particle would leave.', gl: 'Os quirks serían partículas pesadas que nacen por parellas, unidas pola corda dunha forza nova. A diferenza da corda entre quarks ordinarios, esta nunca rompe. O par vai e vén mentres voa, e deixa sinais que ningunha partícula coñecida deixaría.' },
    params: [
      { id: 'mode', type: 'choice', label: { en: 'Signature', gl: 'Sinatura' }, value: 'flat', options: [{ value: 'flat', label: { en: 'Flat double track', gl: 'Traza dobre e plana' } }, { value: 'alone', label: { en: 'No recoiling jet', gl: 'Sen jet que o empurre' } }, { value: 'late', label: { en: 'Late annihilation', gl: 'Aniquilación tardía' } }], hint: { en: 'How the pair is made: pushed by a jet, on its own, or almost at rest.', gl: 'Como nace o par: empuxado por un jet, só ou case en repouso.' } },
      { id: 'mass', label: { en: 'Quirk mass', gl: 'Masa do quirk' }, unit: 'GeV', min: 200, max: 2000, step: 50, value: 1000, digits: 4, fmt: v => A.num(v, 0) + ' GeV', hint: { en: 'A heavier pair is slower and swings wider.', gl: 'Un par máis pesado vai máis lento e sepárase máis.' } },
      { id: 'lambda', label: { en: 'String scale Λ', gl: 'Escala da corda Λ' }, min: 100, max: 2000, log: true, value: 398, fmt: lamText, hint: { en: 'The pull of the string grows as Λ^{2}.', gl: 'A tensión da corda medra como Λ^{2}.' } }
    ],
    toyLabel: { en: 'New event', gl: 'Outro suceso' },
    constrain(s) { if (lastMode && s.mode !== lastMode && s.lambda === lastLam) s.lambda = MODES[s.mode].lam; lastMode = s.mode; lastLam = s.lambda; },
    compute: (s, { seed }) => event(s, seed),
    readouts(s, m) {
      const e = m.ev, F = Q.stringForce(m.lambda), out = [
        { label: { en: 'Pull of the string', gl: 'Tensión da corda' }, value: A.sig(F, 2) + ' GeV/cm', note: { en: `about ${A.sig(F * 1.602176634e-8, 2)} newtons`, gl: `uns ${A.sig(F * 1.602176634e-8, 2)} newtons` } },
        { label: { en: 'Largest separation', gl: 'Separación máxima' }, value: len(e.maxSep), note: { en: 'between the two quirks', gl: 'entre os dous quirks' } },
        { label: { en: 'Hits in the tracker', gl: 'Impactos no detector de trazas' }, value: A.num(e.hits.length, 0), note: e.plane ? { en: `in one plane to ${len(e.plane.rms)}`, gl: `nun plano, con marxe de ${len(e.plane.rms)}` } : null }];
      if (m.late && m.sig === 'late') out.push({ label: { en: 'Annihilation', gl: 'Aniquilación' }, value: A.num(e.tEnd, 0) + ' ns', note: { en: `${A.num(e.signature.offset, 1)} ns from the nearest collision`, gl: `a ${A.num(e.signature.offset, 1)} ns da colisión máis próxima` } });
      const name = { plane: { en: 'Flat double track', gl: 'Traza dobre e plana' }, single: { en: 'One heavy track', gl: 'Unha soa traza pesada' }, missed: { en: 'Missed', gl: 'Pasa desapercibido' }, late: { en: 'Late annihilation', gl: 'Aniquilación tardía' }, moving: { en: 'Not stopped', gl: 'Non parou' } }[m.sig];
      out.push({ label: { en: 'What it looks like', gl: 'A que se parece' }, value: name, hot: true }); return out;
    },
    work: { en: 'I was corresponding author of a study of how LHCb could find quirks with its vertex detector, the VELO. It looks for hits that lie back to back and in one plane. Here you can see what such a pair would do in CMS.', gl: 'fun autor de correspondencia dun estudo de como LHCb podería atopar quirks co seu detector de vértices, o VELO. Busca impactos opostos e nun mesmo plano. Aquí podes ver que faría un par así en CMS.' },
    panels: [
      { title: { en: 'The pair crossing CMS', gl: 'O par atravesando CMS' }, caption: { en: 'The motion is computed in your browser. Play it, move in time, drag to rotate and zoom in.', gl: 'O movemento calcúlase no teu navegador. Reprodúceo, móvete no tempo, arrastra para xirar e achégate co zoom.' },
        key: (s, m) => [{ color: N.signal, label: 'quirks', type: 'line' }, { color: STRING, label: { en: 'string', gl: 'corda' }, type: 'line' }, { color: C.ink, label: { en: 'tracker hits (white in the picture)', gl: 'impactos no detector de trazas (brancos na imaxe)' }, type: 'dot' }, { color: N.track, label: { en: 'other particles', gl: 'outras partículas' }, type: 'line' }].concat(m.late ? [{ color: KEY.endcap, label: { en: 'endcap calorimeter', gl: 'calorímetro das tapas' }, type: 'dot' }, { color: KEY.barrel, label: { en: 'barrel calorimeter', gl: 'calorímetro central' }, type: 'dot' }, { color: KEY.muon, label: { en: 'muon system', gl: 'sistema de muóns' }, type: 'dot' }] : []), draw: lead },
      { title: { en: 'Swinging on the string', gl: 'Vaivén na corda' }, span: 'half', caption: { en: 'The string pulls the quirks back together. The black line follows the animation; in slow events the dotted lines are the proton collisions, every 25 ns.', gl: 'A corda volve xuntar os quirks. A liña negra segue a animación; nos sucesos lentos, as liñas de puntos son as colisións de protóns, cada 25 ns.' }, draw: sepPlot },
      { title: { en: 'All the hits in one plane', gl: 'Todos os impactos nun plano' }, span: 'half', caption: { en: 'The same hits seen edge-on: centimetres across, millimetres up. The band is the typical thickness.', gl: 'Os mesmos impactos vistos de canto: centímetros en horizontal, milímetros en vertical. A banda é o grosor típico.' }, key: [{ color: C.signal, label: 'quirk', type: 'dot' }, { color: C.bkg, label: 'antiquirk', type: 'dot' }], draw: edgePlot },
      { title: { en: 'Why the string does not break', gl: 'Por que non rompe a corda' }, caption: { en: 'The energy in the string grows with its length. It would break if it could turn that energy into a new pair of quirks, but the motion of the pair is hardly ever enough. Even then, making particles this heavy is extremely unlikely.', gl: 'A enerxía da corda medra coa súa lonxitude. Rompería se puidese converter esa enerxía noutro par de quirks, pero o movemento do par case nunca chega. E aínda así, crear partículas tan pesadas é extremadamente improbable.' }, key: [{ color: C.sector, type: 'line', label: { en: 'energy in the string', gl: 'enerxía na corda' } }, { color: C.stone, label: { en: 'out of reach', gl: 'fóra de alcance' } }], draw: energyPlot },
      { title: { en: 'The scale of the new force sets the picture', gl: 'A escala da nova forza decide o aspecto' }, caption: { en: 'The dashed lines give the typical length of the string. Click to choose mass and scale.', gl: 'As liñas descontinuas dan a lonxitude típica da corda. Preme para escoller masa e escala.' }, key: [{ color: C.sector, label: { en: 'length of the string', gl: 'lonxitude da corda' }, type: 'dash' }, { color: C.signal, label: { en: 'your point', gl: 'o teu punto' }, type: 'dot' }], draw: planePlot }
    ],
    physics: {
      en: '<p><b>What a quirk is.</b> Quirks are hypothetical heavy particles that feel two forces: one we know, such as electromagnetism, and a new confining force, similar to the strong force between quarks. They are made in pairs, and a string of the new force ties them together.</p><p>The string between two ordinary quarks breaks almost at once, because its energy creates light quarks. The new force has no light particles, so its string has nothing to break into. The pair stays tied.</p><p><b>How they move.</b> The string pulls with a constant force, set only by the scale Λ of the new force:</p><p class="eq">F = Λ<sup>2</sup>/(ħc)</p><p>The quirks fly apart until their energy of motion is all in the string, then fall back. The typical length of the string is</p><p class="eq">ℓ ≈ 10 cm × (m / 1 TeV) × (1 keV / Λ)<sup>2</sup></p><p>A lower Λ means a longer string. With a very low Λ the string is bigger than the detector and the two quirks cross it on their own; with a very high Λ it is microscopic and the pair annihilates where it was made. In between, the detector can see the swing.</p><p>The two quirks start from one point and pull along the line that joins them, so their paths stay almost in one plane. The magnetic field bends ordinary charged particles into helices, but here the string pulls much harder.</p><p>A very slow pair can lose all its energy in the detector material and stop. The two quirks then meet and annihilate, late and far from the collision.</p><p><b>Why they might exist.</b> Quantum corrections would make the Higgs boson very heavy unless something cancels them, for instance a partner of the top quark. Partners that feel the strong force have been searched for at the LHC without success. In the theories known as neutral naturalness, the partners carry the charge of a hidden force instead, and they can behave as quirks. Two examples are folded supersymmetry and the vector-like twin Higgs. These theories suggest a mass not far from the electroweak scale, but leave Λ open.</p>',
      gl: '<p><b>Que é un quirk.</b> Os quirks son partículas pesadas hipotéticas que senten dúas forzas: unha das coñecidas, como o electromagnetismo, e unha nova forza que confina, parecida á forza forte entre quarks. Nacen por parellas, e unha corda da nova forza mantenas unidas.</p><p>A corda entre dous quarks ordinarios rompe case no acto, porque a súa enerxía crea quarks lixeiros. A nova forza non ten partículas lixeiras, así que a súa corda non ten en que romper. O par segue unido.</p><p><b>Como se moven.</b> A corda tira cunha forza constante, que só depende da escala Λ da nova forza:</p><p class="eq">F = Λ<sup>2</sup>/(ħc)</p><p>Os quirks afástanse ata que toda a súa enerxía de movemento está na corda, e logo volven. A lonxitude típica da corda é</p><p class="eq">ℓ ≈ 10 cm × (m / 1 TeV) × (1 keV / Λ)<sup>2</sup></p><p>Canto menor é Λ, máis longa é a corda. Cunha Λ moi baixa, a corda é maior ca o detector e cada quirk atravésao pola súa conta; cunha Λ moi alta é microscópica e o par aniquílase onde naceu. Entre os dous extremos, o detector pode ver o vaivén.</p><p>Os dous quirks parten dun mesmo punto e tiran un do outro na liña que os une, así que as súas traxectorias quedan case nun plano. O campo magnético curva en hélices as partículas cargadas ordinarias, pero aquí a corda tira moito máis forte.</p><p>Un par moi lento pode perder toda a súa enerxía no material do detector e parar. Entón os dous quirks atópanse e aniquílanse, tarde e lonxe da colisión.</p><p><b>Por que poderían existir.</b> As correccións cuánticas farían moi pesado o bosón de Higgs se nada as cancelase, por exemplo un compañeiro do quark top. Os compañeiros que senten a forza forte buscáronse no LHC sen éxito. Nas teorías coñecidas como naturalidade neutra, os compañeiros levan a carga dunha forza oculta, e poden comportarse como quirks. Dous exemplos son a supersimetría pregada (<i>folded supersymmetry</i>) e o Higgs xemelgo vectorial (<i>vector-like twin Higgs</i>). Estas teorías suxiren unha masa non moi afastada da escala electrofeble, pero deixan Λ libre.</p>'
    },
    caveat: { en: 'Simplified model, not CMS data or a CMS result. The motion of the pair, its tracker hits, the plane, and where and when a slow pair stops are computed in your browser. The detector (rounded dimensions, averaged material), the other tracks, the later collisions and the burst are drawn schematically. The annihilation comes as soon as the pair has used up its energy. A real pair can take much longer to stop, up to tens of microseconds after the collision (Evans and Luty, below). The slow events are hand-picked and rare, and the applet does not tell how often anything happens.', gl: 'Modelo simplificado, non datos de CMS nin un resultado de CMS. O movemento do par, os seus impactos, o plano, e onde e cando para un par lento calcúlanse no teu navegador. O detector (dimensións arredondadas, material promediado), as outras trazas, as colisións posteriores e a explosión final son un debuxo esquemático. A aniquilación chega en canto o par esgota a súa enerxía. Un par real pode tardar moito máis en parar, ata decenas de microsegundos despois da colisión (Evans e Luty, abaixo). Os sucesos lentos están escollidos a man e son raros, e o applet non di con que frecuencia pasa nada disto.' },
    refs: [
      { text: 'X. Cid Vidal, M. Fernández Gómez, M. Low, A. Novo Cal, Y. Tsai, C. Vázquez Sierra, Searching for quirks at LHCb, JHEP 06 (2026) 037', url: 'https://arxiv.org/abs/2601.09023' },
      { text: 'J. Kang, M. A. Luty, Macroscopic strings and "quirks" at colliders, JHEP 11 (2009) 065', url: 'https://arxiv.org/abs/0805.4642' },
      { text: 'S. Knapen, H. K. Lou, M. Papucci, J. Setford, Tracking down quirks at the Large Hadron Collider, Phys. Rev. D 96 (2017) 115015', url: 'https://arxiv.org/abs/1708.02243' },
      { text: 'J. A. Evans, M. A. Luty, Stopping quirks at the LHC, JHEP 06 (2019) 090', url: 'https://arxiv.org/abs/1811.08903' },
      { text: 'G. Burdman et al., The quirky collider signals of folded supersymmetry, Phys. Rev. D 78 (2008) 075028', url: 'https://arxiv.org/abs/0805.4667' },
      { text: 'N. Craig, S. Knapen, P. Longhi, M. Strassler, The vector-like twin Higgs, JHEP 07 (2016) 002', url: 'https://arxiv.org/abs/1601.07181' }]
  });
})();
