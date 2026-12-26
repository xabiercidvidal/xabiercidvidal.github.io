/* Semi-visible jets with photons. Toy of the published phenomenology paper arXiv:2407.08276. */
(function () {
  'use strict';
  const A = Applets, C = A.C, TAU = 2 * Math.PI, RAD = Math.PI / 180;
  /* event display, in cm: solenoid field (T), radii where photons stop, where the calorimeters end, and the azimuth of the jets */
  const FIELD = 3, RECAL = 165, RHCAL = 290, ZCAL = 300, TILT = 52 * RAD, ARRIVED = 12, TMAX = 15;
  const CUT = 0.9, NEV = 2500, NBIN = 25, MBIN = 40;

  /* sigma x BR in pb against M_Z' in GeV, read by eye off Figure 5 of the paper (r_inv = BR_gamma = 0.3, 138 fb-1) */
  const FIG5 = {
    theory: [[1500, 2.0], [2000, 0.45], [2500, 0.13], [3000, 0.042], [3500, 0.014], [4000, 4.5e-3], [4500, 1.6e-3], [5000, 5.5e-4]],
    tagger: [[1500, 0.07], [2000, 1.0e-3], [3000, 1.9e-4], [4000, 1.2e-4], [5000, 8e-5]],
    noId: [[1500, 12], [2000, 0.9], [3000, 0.075], [4000, 0.03], [5000, 0.009]],
    withId: [[1500, 170], [2000, 10], [3000, 2.5], [4000, 0.9], [5000, 0.5]]
  };
  const fig = (k, gev) => A.interp(FIG5[k], gev, { logy: true });

  /* ---------- toy generator ---------- */
  /* photon share of an ordinary quark jet: Beta(2,6), mean 1/4; survival (1-x)^7 + 7x(1-x)^6 */
  const over = x => (1 - x) ** 7 + 7 * x * (1 - x) ** 6;
  const SHARE = (() => { const n = 2048, t = new Float64Array(n + 1); for (let i = 0; i <= n; i++) { let a = 0, b = 1; for (let k = 0; k < 40; k++) { const c = (a + b) / 2; if (1 - over(c) < i / n) a = c; else b = c; } t[i] = (a + b) / 2; } return t; })();
  const share = u => { const s = u * 2048, i = s | 0; return SHARE[i] + (SHARE[i + 1] - SHARE[i]) * (s - i); };
  const meanN = (E, m) => 1 + 2 * Math.log(E / m);
  const count = (E, m, u) => { const mu = meanN(E, m) - 2; let p = Math.exp(-mu), s = p, k = 0; while (u > s && k < 40) { k++; p *= mu / k; s += p; } return 2 + k; };
  const dphi = (a, b) => { let d = Math.abs(a - b) % TAU; return d > Math.PI ? TAU - d : d; };
  const MAXN = 48, Z = [0, 1].map(() => new Float64Array(MAXN)), KX = [0, 1].map(() => new Float64Array(MAXN)), KY = [0, 1].map(() => new Float64Array(MAXN)), N = [0, 0];
  const J = [0, 1].map(() => new Float64Array(5)), FULL = [0, 1].map(() => new Float64Array(4)); /* E,px,py,pz,(photon energy) */
  const out = {};

  /* transverse mass of two jets and the missing momentum */
  const mt = (a, b, mx, my) => { const E = a[0] + b[0], x = a[1] + b[1], y = a[2] + b[2], z = a[3] + b[3]; const et = Math.sqrt(Math.max(0, E * E - z * z)), met = Math.hypot(mx, my); return Math.sqrt(Math.max(0, (et + met) ** 2 - (x + mx) ** 2 - (y + my) ** 2)); };
  const good = (a, b) => { const pa = Math.hypot(a[1], a[2]), pb = Math.hypot(b[1], b[2]); if (pa < 200 || pb < 200) return false; const ea = Math.asinh(a[3] / pa), eb = Math.asinh(b[3] / pb); return Math.abs(ea) < 2.4 && Math.abs(eb) < 2.4 && Math.abs(ea - eb) < 1.5; };

  /* one collision. r: stream for the event, rj: one stream per dark quark. Every dark meson uses the same
     quantity of random numbers whatever its fate, so the picture changes smoothly with the sliders. */
  function event(MZ, m, rinv, br, r, rj, rec) {
    const M = MZ * (1 + 0.02 * Math.tan(Math.PI * 0.9 * (r() - 0.5))), E = M / 2;
    const a = 2 * (2 * r() - 1), t = Math.cbrt(a + Math.sqrt(a * a + 1)); let c = t - 1 / t; if (rec) c *= 0.4;
    const s = Math.sqrt(Math.max(0, 1 - c * c)), f = rec ? TILT + (r() < 0.5 ? 0 : Math.PI) + (r() - 0.5) * 0.4 : TAU * r(), cf = Math.cos(f), sf = Math.sin(f);
    const isr = 80 * A.expo(r), fi = TAU * r() + (rec ? TILT : 0), ymax = 0.9 * Math.log(13000 / M), y = A.clamp((rec ? 0.2 : 0.5) * A.gauss(r), -ymax, ymax);
    const un = [r(), r()], sm = [1 + 0.05 * A.gauss(r), 1 + 0.05 * A.gauss(r), 1 + 0.1 * A.gauss(r)];
    /* energy sharing and transverse kicks */
    for (let j = 0; j < 2; j++) {
      const n = N[j] = Math.min(MAXN, count(E, m, un[j])), R = rj[j], z = Z[j], kx = KX[j], ky = KY[j]; let sz = 0, sx = 0, sy = 0;
      for (let i = 0; i < n; i++) { sz += z[i] = A.expo(R) + 1e-9; const k = m * Math.sqrt(-2 * Math.log(1 - R())), q = TAU * R(); sx += kx[i] = k * Math.cos(q); sy += ky[i] = k * Math.sin(q); if (rec) rec.u[j].push([R(), R(), R(), R(), R(), R()]); }
      for (let i = 0; i < n; i++) { z[i] /= sz; kx[i] -= z[i] * sx; ky[i] -= z[i] * sy; }
    }
    /* scale the longitudinal momenta so that the energies add up to M */
    let L = E; for (let it = 0; it < 6; it++) { let g = -M, d = 0; for (let j = 0; j < 2; j++) for (let i = 0; i < N[j]; i++) { const p = L * Z[j][i], e = Math.sqrt(p * p + KX[j][i] ** 2 + KY[j][i] ** 2 + m * m); g += e; d += p * Z[j][i] / e; } if (d < 1e-6) break; const nx = Math.max(L * 0.2, L - g / d); if (Math.abs(nx - L) < 1e-3 * L) { L = nx; break; } L = nx; }
    /* the Z' moves: rapidity y and recoil isr */
    const mT = Math.hypot(M, isr), P0 = mT * Math.cosh(y), PX = isr * Math.cos(fi), PY = isr * Math.sin(fi), PZ = mT * Math.sinh(y), G = P0 / M;
    let vx = 0, vy = 0, einv = 0, etot = 0;
    for (let j = 0; j < 2; j++) {
      const sg = j ? -1 : 1, nx = sg * s * cf, ny = sg * s * sf, nz = sg * c, ux = c * cf, uy = c * sf, uz = -s, wx = -sf, wy = cf;
      const q0 = (E * P0 + E * (nx * PX + ny * PY + nz * PZ)) / M, qk = (q0 + E) / (P0 + M), ax = E * nx + PX * qk, ay = E * ny + PY * qk, az = E * nz + PZ * qk;
      const aeta = Math.asinh(az / Math.hypot(ax, ay)), aphi = Math.atan2(ay, ax), jet = J[j], ful = FULL[j], R = rj[j]; jet.fill(0); ful.fill(0);
      const inCone = (px, py, pz) => { const de = Math.asinh(pz / Math.max(1e-9, Math.hypot(px, py))) - aeta, dp = dphi(Math.atan2(py, px), aphi); return de * de + dp * dp < 0.64; };
      for (let i = 0; i < N[j]; i++) {
        const pl = L * Z[j][i], kx = KX[j][i], ky = KY[j][i], x0 = pl * nx + kx * ux + ky * wx, y0 = pl * ny + kx * uy + ky * wy, z0 = pl * nz + kx * uz, e0 = Math.sqrt(x0 * x0 + y0 * y0 + z0 * z0 + m * m);
        const e = (e0 * P0 + x0 * PX + y0 * PY + z0 * PZ) / M, k = (e + e0) / (P0 + M), px = x0 + PX * k, py = y0 + PY * k, pz = z0 + PZ * k;
        const u = rec ? rec.u[j][i] : null, inv = (u ? u[0] : R()) < rinv, gam = (u ? u[1] : R()) < br, ct = 2 * (u ? u[2] : R()) - 1, ph = TAU * (u ? u[3] : R()), f1 = share(u ? u[4] : R()), f2 = share(u ? u[5] : R());
        etot += e; if (inCone(px, py, pz)) { ful[0] += e; ful[1] += px; ful[2] += py; ful[3] += pz; }
        if (inv) { einv += e; if (rec) rec.list.push({ k: 'inv', j, px, py, pz, e }); continue; }
        /* two-body decay to massless particles: photons, or light quarks that become ordinary hadrons */
        const h = m / 2, st = Math.sqrt(1 - ct * ct), a1 = h * st * Math.cos(ph), a2 = h * st * Math.sin(ph), a3 = h * ct, ea = (h * e + a1 * px + a2 * py + a3 * pz) / m, kk = (ea + h) / (e + m);
        for (let d = 0; d < 2; d++) {
          const qx = d ? px - a1 - px * kk : a1 + px * kk, qy = d ? py - a2 - py * kk : a2 + py * kk, qz = d ? pz - a3 - pz * kk : a3 + pz * kk, qe = d ? e - ea : ea, em = gam ? 1 : d ? f2 : f1;
          if (inCone(qx, qy, qz)) { jet[0] += qe; jet[1] += qx; jet[2] += qy; jet[3] += qz; jet[4] += em * qe; } else { vx += qx; vy += qy; }
          if (rec) rec.list.push({ k: gam ? 'gam' : 'q', j, px: qx, py: qy, pz: qz, e: qe, em });
        }
      }
    }
    if (rec) rec.list.push({ k: 'q', j: 2, px: -PX, py: -PY, pz: 0, e: isr, em: 0.25 });
    out.nem = J.map(q => q[0] > 0 ? q[4] / q[0] : NaN);
    for (let j = 0; j < 2; j++) for (let i = 0; i < 4; i++) J[j][i] *= sm[j];
    const mx = -(J[0][1] + J[1][1] + vx - PX * sm[2]), my = -(J[0][2] + J[1][2] + vy - PY * sm[2]);
    out.met = Math.hypot(mx, my); out.mphi = Math.atan2(my, mx); out.ok = good(J[0], J[1]); out.mt = mt(J[0], J[1], mx, my);
    out.axis = J.map(q => [Math.atan2(q[2], q[1]), Math.asinh(q[3] / Math.max(1e-9, Math.hypot(q[1], q[2])))]); out.pt = J.map(q => Math.hypot(q[1], q[2])); out.dphi = Math.min(...J.map(q => q[0] > 0 ? dphi(Math.atan2(q[2], q[1]), out.mphi) : Math.PI)); out.finv = einv / etot;
    for (let j = 0; j < 2; j++) for (let i = 0; i < 4; i++) FULL[j][i] *= sm[j];
    out.okFull = good(FULL[0], FULL[1]); /* same collision if every dark meson were seen */
    if (out.okFull) out.mtFull = mt(FULL[0], FULL[1], -(FULL[0][1] + FULL[1][1] - PX * sm[2]), -(FULL[0][2] + FULL[1][2] - PY * sm[2]));
    return out;
  }

  /* path of a particle from the collision until it stops: a helix if charged (radius pT/0.3B), a straight line if not.
     It ends at transverse radius rmax or at the end of the calorimeters. Returns points in cm. */
  function path(pt, phi, eta, q, rmax) {
    const slope = Math.sinh(eta); if (!q) { const r = Math.min(rmax, ZCAL / Math.max(1e-9, Math.abs(slope))); return [[0, 0, 0], [r * Math.cos(phi), r * Math.sin(phi), r * slope]]; }
    const rho = pt / (0.3 * FIELD) * 100, pts = [[0, 0, 0]], ds = Math.min(rmax / 24, rho * 0.12);
    for (let i = 1; i < 160; i++) { const u = i * ds, a = q * u / (2 * rho), c = 2 * rho * Math.sin(u / (2 * rho)), z = u * slope; pts.push([c * Math.cos(phi + a), c * Math.sin(phi + a), z]); if (Math.abs(c) >= rmax || Math.abs(z) >= ZCAL || u > 600) break; }
    return pts;
  }
  const length = p => { let L = 0; for (let i = 1; i < p.length; i++) L += Math.hypot(p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1], p[i][2] - p[i - 1][2]); return L; };

  /* the collision in the picture. Its own random streams keep it the same while the other sliders move */
  function display(s, MZ, rng, seed) {
    const rec = { list: [], u: [[], []] }, e = event(MZ, s.mdark, s.rinv, s.brg, rng(69), [rng(70), rng(71)], rec), w = rng(72), parts = [], cells = new Map();
    const put = (pt, phi, eta, kind, pts) => { /* energy deposit: one of the towers of 5 degrees by 0.1 in eta outside the detector */
      const end = pts[pts.length - 1], t = length(pts) / A.LIGHT, b = Math.floor((((Math.atan2(end[1], end[0]) % TAU) + TAU) % TAU) / TAU * 72) % 72, h = Math.floor(Math.asinh(end[2] / Math.hypot(end[0], end[1])) * 10), id = b + ':' + h;
      if (Math.abs(Math.sinh((h + 0.5) / 10)) * RHCAL > ZCAL + 30) return; if (!cells.has(id)) cells.set(id, { b, h, gam: [], had: [] }); cells.get(id)[kind].push([t, pt]); };
    const add = (k, pt, phi, eta, q, rmax) => { const pts = path(pt, phi, eta, q, rmax); parts.push({ k, pts, pt }); put(pt, phi, eta, k === 'had' ? 'had' : 'gam', pts); };
    for (const q of rec.list) {
      const pt = Math.hypot(q.px, q.py), phi = Math.atan2(q.py, q.px), eta = q.j === 2 ? 0.6 * A.gauss(w) : Math.asinh(q.pz / Math.max(1e-9, pt));
      if (q.k === 'inv') { const f = Math.min(430 / pt, 620 / Math.max(1e-9, Math.abs(q.pz))); parts.push({ k: 'inv', pt, pts: [[0, 0, 0], [q.px * f, q.py * f, q.pz * f]], v: A.LIGHT * Math.hypot(pt, q.pz) / q.e }); continue; }
      if (q.k === 'gam') { add('gam', pt, phi, eta, 0, RECAL); continue; }
      /* ordinary quarks: a few hadrons and the photons from neutral pions, with a small spread */
      const n = 1 + Math.min(3, Math.floor(pt / 25)), z = Array.from({ length: n }, () => A.expo(w) + 0.15), t = z.reduce((a, b) => a + b, 0), spread = p => A.clamp(A.gauss(w) * 0.6 / Math.max(p, 1), -0.12, 0.12);
      for (const x of z) { const p = pt * (1 - q.em) * x / t, f = phi + spread(p), h = eta + spread(p), c = w() < 0.5 ? -1 : 1, stop = 205 + 65 * w(); if (p > 1) add('had', p, f, h, c, stop); }
      const p = pt * q.em, f = phi + spread(p), h = eta + spread(p); if (p > 1) add('soft', p, f, h, 0, RECAL);
    }
    /* faint context: soft charged particles of the same collision */
    const o = rng(73), soft = Array.from({ length: 30 }, () => { const pt = 0.35 + 0.7 * A.expo(o), phi = TAU * o(), eta = 4 * o() - 2; return path(pt, phi, eta, o() < 0.5 ? -1 : 1, 145); });
    const towers = [...cells.values()], big = Math.max(s.mass * 60, ...towers.map(c => c.gam.concat(c.had).reduce((a, x) => a + x[1], 0)));
    const lead = e.pt[0] >= e.pt[1] ? 0 : 1, f = e.axis[lead];
    return { key: [s.mass, s.rinv, s.brg, s.mdark, seed].map(v => +v.toFixed(4)).join('|'), parts, soft, towers, big, lead, axis: e.axis.map((a, j) => e.pt[j] > 1 ? a : null), focus: e.pt[lead] > 1 ? [RECAL * Math.cos(f[0]), RECAL * Math.sin(f[0]), A.clamp(RECAL * Math.sinh(f[1]), -250, 250)] : [0, 0, 0], met: e.met, mphi: e.mphi, pt: e.pt.slice(), nem: e.nem.slice(), dphi: e.dphi, finv: e.finv, mt: e.mt };
  }

  function compute(s, { rng, seed }) {
    const MZ = s.mass * 1000, r = rng(1), rr = [r, r];
    const nemf = new Array(NBIN).fill(0), top = 1.3 * MZ, all = new Array(MBIN).fill(0), pass = new Array(MBIN).fill(0), full = new Array(MBIN).fill(0), mts = [];
    let nok = 0, npass = 0, nfull = 0, njet = 0, snem = 0, bad = 0, cuts = 0, cutsId = 0, sinv = 0;
    for (let k = 0; k < NEV; k++) {
      const e = event(MZ, s.mdark, s.rinv, s.brg, r, rr); sinv += e.finv;
      if (e.okFull) { nfull++; const b = Math.floor(e.mtFull / top * MBIN); if (b < MBIN) full[b]++; }
      if (!e.ok) continue; nok++; mts.push(e.mt);
      const id = e.nem[0] < CUT && e.nem[1] < CUT, b = Math.floor(e.mt / top * MBIN); if (id) npass++; if (b < MBIN) { all[b]++; if (id) pass[b]++; }
      for (const q of e.nem) { njet++; snem += q; if (q >= CUT) bad++; nemf[Math.min(NBIN - 1, Math.floor(q * NBIN))]++; }
      if (e.mt > 1500 && e.met / e.mt > 0.15 && e.dphi < 0.8) { cuts++; if (id) cutsId++; }
    }
    mts.sort((a, b) => a - b);
    return {
      nok, nfull, npass: nok ? npass / nok : NaN, nem: njet ? snem / njet : NaN, bad: njet ? bad / njet : NaN, inv: sinv / NEV, mtMed: mts.length ? mts[mts.length >> 1] : NaN,
      nemf: nemf.map(x => njet ? x / njet : 0), top, all: all.map(x => x / (nok || 1)), pass: pass.map(x => x / (nok || 1)), full: full.map(x => x / (nfull || 1)), eff: cuts / NEV, effId: cutsId / NEV,
ev: display(s, MZ, rng, seed)
    };
  }

  /* ---------- drawing ---------- */
  const pct = (v, d = 0) => isFinite(v) ? A.num(100 * v, d) + '%' : '–';
  const gev = v => v >= 1000 ? A.num(v / 1000, 2) + ' TeV' : A.num(Math.round(v / 10) * 10, 0) + ' GeV';

  /* one energy tower: a small box pointing outwards between radii r0 and r1 */
  function box(g, c, r0, r1, col) {
    const K = g.zoom > 2 ? 0.45 : 1; /* see through them when looking inside */
    const a = (c.b + 0.08) * 5 * RAD, z = (c.b + 0.92) * 5 * RAD, u = Math.sinh((c.h + 0.06) / 10), v = Math.sinh((c.h + 0.94) / 10), at = (r, f, t) => [r * Math.cos(f), r * Math.sin(f), RHCAL * t + (r - RHCAL) * t];
    const p = [r0, r1].map(r => [at(r, a, u), at(r, z, u), at(r, z, v), at(r, a, v)]);
    for (let i = 0; i < 4; i++) { const k = (i + 1) % 4; g.poly([p[0][i], p[0][k], p[1][k], p[1][i]], col, (i % 2 ? 0.6 : 0.75) * K); } g.poly(p[1], col, 0.95 * K);
  }
  const ease = x => { x = A.clamp(x, 0, 1); return x * x * (3 - 2 * x); };

  function drawEvent(host, s, m) {
    const ev = m.ev;
    A.view3d(host, { key: ev.key, Z: 400, R: 375, center: [0, 0, 0], focus: ev.focus, zoomMax: 8, tMax: TMAX, dur: 8, yaw: -0.62, pitch: 0.24,
      label: { en: 'Animated collision with two dark jets in a generic cylindrical detector', gl: 'Animación dunha colisión con dous jets escuros nun detector cilíndrico xenérico' },
      draw(g, t) {
        const N = g.N, LEN = 110;
        A.detector.barrel(g, { labels: false });
        for (const p of ev.soft) g.track(p, t, N.track, { width: 1, alpha: 0.4 });
        for (const c of ev.towers) {
          const grow = l => l.reduce((a, x) => a + x[1] * ease((t - x[0]) / 1.4), 0) / ev.big * LEN, a = grow(c.gam), b = grow(c.had), r0 = RHCAL + 6;
          if (a > 0.4) box(g, c, r0, r0 + a, N.photon); if (b > 0.4) box(g, c, r0 + a, r0 + a + b, N.hadron);
        }
        for (const p of ev.parts) if (p.k === 'had') { const q = g.track(p.pts, t, N.hadron, { width: 1.3, alpha: 0.9 }); if (q.done) g.dot(q.at, 2.2, N.hadron); }
        for (const p of ev.parts) if (p.k === 'soft' || p.k === 'gam') { const d = p.k === 'gam', q = g.track(p.pts, t, N.photon, { width: d ? 2.1 : 1, alpha: d ? 1 : 0.7 }); if (q.done) g.dot(q.at, d ? 3.4 : 2, N.photon); }
        for (const p of ev.parts) if (p.k === 'inv') g.track(p.pts, t, N.sector, { width: 1.9, dash: [7, 6], v: p.v });
        if (t < 1) g.dot([0, 0, 0], 4 + 13 * (1 - t), N.flash, 0.9); else g.dot([0, 0, 0], 2.6, N.hit);
        /* missing momentum: in the plane across the beam, length proportional to its size */
        const full = Math.min(340, 700 * ev.met / (s.mass * 500)), L = full * ease((t - ARRIVED) / 1.6), dir = [Math.cos(ev.mphi), Math.sin(ev.mphi)], end = r => [r * dir[0], r * dir[1], 0];
        if (L > 6) {
          const c = g.ctx, a = g.project([0, 0, 0]), b = g.project(end(L)), d = Math.hypot(b[0] - a[0], b[1] - a[1]), u = Math.max(g.W / 900, 0.8 * g.dpr), h = Math.min(15 * u, d * 0.8), x = d ? [(b[0] - a[0]) / d, (b[1] - a[1]) / d] : [1, 0], q = [b[0] - x[0] * h, b[1] - x[1] * h];
          for (const [col, wd] of [[C.dark, 7.5], [N.signal, 4.2]]) { c.globalAlpha = 1; c.strokeStyle = c.fillStyle = col; c.lineWidth = wd * u; c.beginPath(); c.moveTo(a[0], a[1]); c.lineTo(q[0], q[1]); c.stroke(); }
          c.beginPath(); c.moveTo(b[0], b[1]); c.lineTo(q[0] - x[1] * h * 0.5, q[1] + x[0] * h * 0.5); c.lineTo(q[0] + x[1] * h * 0.5, q[1] - x[0] * h * 0.5); c.closePath(); c.fill();
        }
        /* names of the layers, on the near end of the cylinders, where no other name is in the way */
        const taken = [], layers = () => { if (g.zoom < 3) for (const [R, z, n] of [[84, -242, { en: 'tracker', gl: 'trazas' }], [165, -290, 'ECAL'], [240, -300, 'HCAL']]) { const p = [R * Math.cos(2.1), R * Math.sin(2.1), z], q = g.project(p); if (!taken.some(b => q[0] + 26 * g.dpr > b[0] && q[0] - 26 * g.dpr < b[1] && q[1] + 10 * g.dpr > b[2] && q[1] - 10 * g.dpr < b[3])) g.label(p, n, { dy: 4, size: 12.5 }); } };
        if (t < ARRIVED) return layers();
        /* names: each jet beside its towers, on the right if it fits, the missing momentum on the side of the arrow away from the jet */
        const scr = (f, h, R) => g.project([R * Math.cos(f), R * Math.sin(f), A.clamp(R * Math.sinh(h), -330, 330)]), px = g.dpr, tip = end(full * 0.8), q0 = g.project(tip); let side = q0[0] >= g.project([0, 0, 0])[0] ? 1 : -1, near = 9, yJet = null;
        const wide = (q) => { g.ctx.font = `${q[1]} ${13.5 * px}px Jost, "Segoe UI", Arial, sans-serif`; return g.ctx.measureText(A.t(q[0])).width; };
        for (const j of [0, 1]) {
          const a = ev.axis[j]; if (!a) continue; const c = scr(a[0], a[1], 345); if (c[0] < 0 || c[0] > g.W || c[1] < 0 || c[1] > g.H) continue; let edge = c[0], left = c[0];
          for (const w of ev.towers) { const f = (w.b + 0.5) * 5 * RAD, e = w.gam.concat(w.had).reduce((n, x) => n + x[1], 0); if (dphi(f, a[0]) > 0.45 || Math.abs((w.h + 0.5) / 10 - a[1]) > 0.5 || e < 0.05 * ev.big) continue; for (const h of [0, 1]) for (const R of [RHCAL + 6, RHCAL + 6 + e / ev.big * LEN]) { const x = scr(f, (w.h + h) / 10, R)[0]; edge = Math.max(edge, x); left = Math.min(left, x); } }
          const rows = [[`Jet ${j === ev.lead ? 1 : 2}: ${gev(ev.pt[j])}`, 500, '#ffffff'], [A.t({ en: 'photon share ', gl: 'parte en fotóns ' }) + pct(ev.nem[j]), 400, N.soft]], bad = ev.nem[j] >= CUT;
          if (s.id) rows.push([bad ? { en: 'rejected', gl: 'rexeitado' } : { en: 'accepted', gl: 'aceptado' }, bad ? 600 : 400, bad ? '#ffffff' : N.soft]);
          const p = [345 * Math.cos(a[0]), 345 * Math.sin(a[0]), A.clamp(345 * Math.sinh(a[1]), -330, 330)], W = Math.max(...rows.map(wide)), gap = 14 * px, lh = 18 * px;
          const toLeft = edge + gap + W > g.W - gap / 2 && left - gap - W > gap / 2, x = toLeft ? left - gap : Math.min(edge + gap, g.W - gap / 2 - W), y = A.clamp(c[1] + (p[1] > 0 ? -lh : lh * (2 - rows.length)), lh, g.H - lh * rows.length);
          taken.push([toLeft ? x - W : x, toLeft ? x : x + W, y - 13 * px, y + lh * (rows.length - 1) + 4 * px]);
          rows.forEach((q, i) => g.label(p, q[0], { weight: q[1], color: q[2], align: toLeft ? 'right' : 'left', dx: (x - c[0]) / px, dy: (y + i * lh - c[1]) / px }));
          const d = dphi(a[0], ev.mphi); if (d < near) { near = d; const u = scr(a[0], a[1], full * 0.8); side = q0[0] >= u[0] ? 1 : -1; yJet = y + lh * (rows.length - 1) / 2; }
        }
        const dy = yJet != null && Math.abs(q0[1] - yJet) < 44 * px ? (q0[1] >= yJet ? 48 : -48) + (yJet - q0[1]) / px : 4;
        const words = A.t({ en: 'missing momentum ', gl: 'momento que falta ' }) + gev(ev.met), wm = wide([words, 500]), xm = A.clamp(side > 0 ? q0[0] + 14 * px : q0[0] - 14 * px - wm, 6 * px, g.W - wm - 6 * px), ym = q0[1] + dy * px;
        taken.push([xm, xm + wm, ym - 13 * px, ym + 4 * px]); layers();
        g.label(tip, words, { weight: 500, color: '#ffffff', align: side > 0 ? 'left' : 'right', dx: 14 * side, dy });
      } });
  }

  const stampLeft = P => { P.stamp({ en: 'Simulated', gl: 'Simulado' }); const t = P.top.lastChild; t.setAttribute('x', P.pad.l + 8); t.setAttribute('text-anchor', 'start'); };

  function drawNemf(host, s, m) {
    const edges = A.lin(0, 1, NBIN), qcd = A.lin(0, NBIN - 1, NBIN - 1).map(i => over(i / NBIN) - over((i + 1) / NBIN));
    const P = A.plot(host, { x: { min: 0, max: 1, ticks: [0, 0.2, 0.4, 0.6, 0.8, 1], label: { en: 'Photon share of the jet energy (NEMF)', gl: 'Parte da enerxía do jet en fotóns (NEMF)' } }, y: { min: 1e-3, max: 3, log: true, ticks: [0.001, 0.01, 0.1, 1], label: { en: 'Share of jets per bin', gl: 'Fracción de jets por intervalo' } }, height: 330, label: { en: 'Photon energy fraction of the jets', gl: 'Fracción da enerxía dos jets en fotóns' } });
    P.vband(CUT, 1, C.excl); P.hist(edges, qcd, C.bkg, { opacity: 0.5 });
    if (m.nok) { P.hist(edges, m.nemf, C.signal, { opacity: 0.55 }); const st = []; m.nemf.forEach((v, i) => { const y = Math.max(v, 5e-4); st.push([edges[i], y], [edges[i + 1], y]); }); P.line(st, C.signal, { width: 1.8 }); }
    P.vline(CUT, { color: C.ink }); P.text(CUT, null, { en: 'rejected', gl: 'rexeitado' }, { anchor: 'end', dx: -7, py: P.pad.t + 16 }); P.text(CUT, null, { en: 'above 0.9', gl: 'por riba de 0,9' }, { anchor: 'end', dx: -7, py: P.pad.t + 33 });
    stampLeft(P);
    P.hover(x => { const i = A.clamp(Math.floor(x * NBIN), 0, NBIN - 1); return [`NEMF ${A.num(edges[i], 2)} – ${A.num(edges[i + 1], 2)}`, A.t({ en: 'dark jets: ', gl: 'jets escuros: ' }) + pct(m.nemf[i], 1), A.t({ en: 'ordinary jets: ', gl: 'jets ordinarios: ' }) + (qcd[i] < 5e-4 ? '< ' + pct(0.0005, 2) : pct(qcd[i], 1))]; });
  }

  function drawMt(host, s, m) {
    const edges = A.lin(0, m.top / 1000, MBIN), step = c => c.flatMap((v, i) => [[edges[i], v], [edges[i + 1], v]]), ymax = 1.25 * Math.max(0.05, ...m.all, ...m.full);
    const P = A.plot(host, { x: { min: 0, max: m.top / 1000, label: { en: 'Transverse mass M_{T} (TeV)', gl: 'Masa transversal M_{T} (TeV)' } }, y: { min: 0, max: ymax, label: { en: 'Share of events per bin', gl: 'Fracción de sucesos por intervalo' } }, height: 330, label: { en: 'Transverse mass of the two jets and the missing momentum', gl: 'Masa transversal dos dous jets e do momento que falta' } });
    P.hist(edges, m.all, C.signal, { opacity: s.id ? 0.25 : 0.75 }); if (s.id) P.hist(edges, m.pass, C.signal, { opacity: 0.85 });
    P.line(step(m.full), C.sector, { width: 1.8, dash: '5 4' });
    P.vline(s.mass, { color: C.ink, text: 'M_{Z′}', side: 'right' });
    if (m.nok < 25) { P.text(0, ymax * 0.6, { en: 'Hardly any event', gl: 'Case ningún suceso' }, { dx: 12 }); P.text(0, ymax * 0.6, { en: 'keeps two visible jets', gl: 'conserva dous jets visibles' }, { dx: 12, dy: 18 }); }
    stampLeft(P);
    P.hover(x => { const i = A.clamp(Math.floor(x / (m.top / 1000) * MBIN), 0, MBIN - 1); const L = [`M_{T} ${A.num(edges[i], 2)} – ${A.num(edges[i + 1], 2)} TeV`, A.t({ en: 'dark jets: ', gl: 'jets escuros: ' }) + pct(m.all[i], 1)]; if (s.id) L.push(A.t({ en: 'after the jet ID: ', gl: 'despois da identificación: ' }) + pct(m.pass[i], 1)); L.push(A.t({ en: 'if nothing escaped: ', gl: 'se nada escapase: ' }) + pct(m.full[i], 1)); return L; });
  }

  function drawReach(host, s) {
    const nar = (host.clientWidth || 900) < 480, xs = A.lin(1.5, 5, 70), cur = k => xs.map(x => [x, fig(k, x * 1000)]);
    const P = A.plot(host, { x: { min: 1.5, max: 5, ticks: [1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5].filter(v => !nar || v % 1 === 0), label: { en: 'Mass of the Z′ (TeV)', gl: 'Masa do Z′ (TeV)' } }, y: { min: 1e-5, max: 1e3, log: true, ticks: [1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1, 10, 100], label: { en: 'σ × BR (pb)', gl: 'σ × BR (pb)' } }, height: nar ? 380 : 400, label: { en: 'Cross section and expected limits against the Z prime mass', gl: 'Sección eficaz e límites esperados fronte á masa do Z prima' } });
    P.line(cur('withId'), C.muted, { width: s.id ? 3.5 : 2, dash: '3 5' }); P.line(cur('noId'), C.muted, { width: s.id ? 2 : 3.5, dash: '10 5' }); P.line(cur('tagger'), C.ink, { width: 2.6, dash: '10 5' }); P.line(cur('theory'), C.signal, { width: 3 });
    /* labels at the right end, clear of the curve over their whole width */
    const lab = (k, t, below) => { const n = A.t(t).length * 7.2, x1 = P.W - P.pad.r - 6; let y = below ? 0 : 1e4; for (let px = x1 - n; px <= x1; px += 6) { const v = P.y(fig(k, 1000 * P.x.inv(Math.max(px, P.pad.l)))); y = below ? Math.max(y, v) : Math.min(y, v); } P.text(5, null, t, { anchor: 'end', dx: -6, py: y + (below ? 18 : -9) }); };
    lab('withId', nar ? { en: 'search with the jet ID', gl: 'busca con identificación' } : { en: 'jet search, with the jet ID', gl: 'busca con jets, con identificación' });
    lab('noId', nar ? { en: 'search without it', gl: 'busca sen ela' } : { en: 'jet search, without the jet ID', gl: 'busca con jets, sen identificación' });
    lab('tagger', nar ? { en: 'photon-aware tagger', gl: 'co etiquetador de jets' } : { en: 'search with the photon-aware jet tagger', gl: 'busca co etiquetador de jets con fotóns' }, true);
    P.text(2.5, fig('theory', 2500), { en: 'theory', gl: 'teoría' }, { anchor: 'end', dx: -4, dy: 24, weight: 500 });
    const y = fig('theory', s.mass * 1000), l = fig('tagger', s.mass * 1000);
    P.body.append((() => { const e = document.createElementNS('http://www.w3.org/2000/svg', 'line'); const a = { x1: P.x(s.mass), x2: P.x(s.mass), y1: P.y(y), y2: P.y(l), stroke: C.signal, 'stroke-width': 1.5, 'stroke-dasharray': '2 3' }; for (const k in a) e.setAttribute(k, a[k]); return e; })());
    P.marker(s.mass, y);
    P.onPick(x => A.set({ mass: Math.round(x * 20) / 20 }));
    P.hover(x => { const g = x * 1000, f = k => A.sig(fig(k, g), 1) + ' pb'; return [`M_{Z′} ${A.num(x, 2)} TeV`, A.t({ en: 'theory: ', gl: 'teoría: ' }) + f('theory'), A.t({ en: 'with the jet ID: ', gl: 'con identificación: ' }) + f('withId'), A.t({ en: 'without the jet ID: ', gl: 'sen identificación: ' }) + f('noId'), A.t({ en: 'tagger: ', gl: 'etiquetador: ' }) + f('tagger')]; });
  }

  Applets.register({
    id: 'svj-photon',
    tab: { en: 'Semi-visible jets', gl: 'Jets semivisibles' }, tag: { en: 'LHC · dark jets with photons', gl: 'LHC · jets escuros con fotóns' },
    title: { en: 'Semi-visible jets full of photons', gl: 'Jets semivisibles cheos de fotóns' },
    blurb: {
      en: 'If dark matter belongs to a hidden sector with its own strong force, a heavy Z′ could decay to dark quarks and make jets that are only partly visible. When some of the dark particles turn into photons, the jet looks so odd that the usual quality checks can throw it away.',
      gl: 'Se a materia escura pertence a un sector oculto coa súa propia forza forte, un Z′ pesado podería desintegrarse en quarks escuros e producir jets que só se ven en parte. Cando algunhas das partículas escuras se converten en fotóns, o jet é tan raro que os controis de calidade habituais poden descartalo.'
    },
    presets: [
      { label: { en: 'Photon-rich benchmark', gl: 'Referencia con fotóns' }, set: {} },
      { label: { en: 'All photons', gl: 'Todo fotóns' }, set: { brg: 1, id: true } },
      { label: { en: 'Classic semi-visible', gl: 'Semivisible clásico' }, set: { brg: 0 } },
      { label: { en: 'Ordinary dijet', gl: 'Dous jets ordinarios' }, set: { rinv: 0, brg: 0 } }
    ],
    params: [
      { id: 'mass', label: { en: 'Mass of the Z′', gl: 'Masa do Z′' }, unit: 'TeV', min: 1.5, max: 5, value: 3, step: 0.05 },
      { id: 'rinv', label: { en: 'Invisible fraction r_{inv}', gl: 'Fracción invisible r_{inv}' }, min: 0, max: 1, value: 0.3, step: 0.05, fmt: v => A.num(v, 2), hint: { en: 'Share of dark mesons that are stable and escape.', gl: 'Parte dos mesóns escuros que son estables e escapan.' } },
      { id: 'brg', label: { en: 'Decays to photons BR_{γ}', gl: 'Desintegracións a fotóns BR_{γ}' }, min: 0, max: 1, value: 0.3, step: 0.05, fmt: v => A.num(v, 2), hint: { en: 'How often the unstable ones give two photons instead of quarks.', gl: 'Con que frecuencia os inestables dan dous fotóns en lugar de quarks.' } },
      { id: 'mdark', label: { en: 'Dark meson mass', gl: 'Masa do mesón escuro' }, unit: 'GeV', min: 5, max: 50, value: 20, step: 1, hint: { en: 'Lighter mesons: more of them, in narrower jets.', gl: 'Mesóns máis lixeiros: hai máis, e en jets máis estreitos.' } },
      { id: 'id', type: 'check', label: { en: 'Apply the standard jet identification (NEMF < 0.9)', gl: 'Aplicar a identificación estándar de jets (NEMF < 0,9)' }, value: false }
    ],
    toyLabel: { en: 'Another collision', gl: 'Outra colisión' },
    compute,
    readouts(s, m) {
      const e = m.ev, none = { en: 'too few events with two jets', gl: 'moi poucos sucesos con dous jets' }, few = m.nok < 25;
      return [
        { label: { en: 'Missing momentum, this collision', gl: 'Momento que falta, nesta colisión' }, value: gev(e.met), note: e.pt[0] + e.pt[1] > 100 ? A.t({ en: 'angle to the nearest jet: ', gl: 'ángulo co jet máis próximo: ' }) + A.num(e.dphi * 180 / Math.PI, 0) + '°' : null },
        { label: { en: 'Dark energy carried away', gl: 'Enerxía escura que escapa' }, value: pct(e.finv), note: A.t({ en: 'this collision; average ', gl: 'nesta colisión; media: ' }) + pct(m.inv) },
        { label: { en: 'Photon share of the jets', gl: 'Parte dos jets en fotóns' }, value: few ? '–' : pct(m.nem), note: few ? none : { en: 'average; 25% in ordinary jets', gl: 'media; 25% en jets ordinarios' } },
        { label: { en: 'Events that pass the jet ID', gl: 'Sucesos que pasan a identificación' }, value: few ? '–' : pct(m.npass), hot: true, note: few ? none : s.brg >= 0.299 && s.brg <= 0.701 && Math.abs(s.rinv - 0.3) < 0.01 && Math.abs(s.mass - 3) < 0.01 && Math.abs(s.mdark - 20) < 0.1 ? /* the paper quotes efficiencies for these values only */ { en: 'in this toy; almost none in the paper’s simulation', gl: 'neste modelo; case ningún na simulación do artigo' } : { en: 'in this toy: both jets below 0.9', gl: 'neste modelo: os dous jets por baixo de 0,9' } },
        { label: { en: 'Typical transverse mass', gl: 'Masa transversal típica' }, value: few ? '–' : A.num(m.mtMed / 1000, 2) + ' TeV', note: few ? none : A.t({ en: 'median; the Z′ is at ', gl: 'mediana; o Z′ está en ' }) + A.num(s.mass, 2) + ' TeV' }
      ];
    },
    panels: [
      {
        title: { en: 'One collision in a cylindrical detector', gl: 'Unha colisión nun detector cilíndrico' },
        caption: { en: 'A simulated collision. Two dark quarks fly apart and each becomes a spray of dark mesons. Photons stop in the electromagnetic calorimeter (ECAL), charged hadrons bend in the magnetic field and stop in the hadron calorimeter (HCAL), and invisible mesons cross everything. The towers outside show the energy measured in each direction. Look along the beam to see that the missing momentum points at a jet.', gl: 'Unha colisión simulada. Dous quarks escuros saen en sentidos opostos e cada un convértese nun chorro de mesóns escuros. Os fotóns paran no calorímetro electromagnético (ECAL), os hadróns cargados cúrvanse no campo magnético e paran no hadrónico (HCAL), e os mesóns invisibles atravésano todo. As torres de fóra amosan a enerxía medida en cada dirección. Mira ao longo do feixe para ver que o momento que falta apunta cara a un jet.' },
        key: [{ color: A.NAVY.photon, type: 'line', label: { en: 'photons', gl: 'fotóns' } }, { color: A.NAVY.hadron, type: 'line', label: { en: 'ordinary hadrons', gl: 'hadróns ordinarios' } }, { color: C.sectorNavy, type: 'dash', label: { en: 'invisible dark mesons', gl: 'mesóns escuros invisibles' } }, { color: C.signalNavy, type: 'line', label: { en: 'missing momentum', gl: 'momento que falta' } }],
        draw: drawEvent
      },
      {
        title: { en: 'How much of each jet is photons?', gl: 'Que parte de cada jet son fotóns?' }, span: 'half',
        caption: { en: 'Jets made almost only of photons are usually detector noise or a lone photon, so the standard identification rejects them. In the detector simulation of the paper the dark jets pile up near 1 already at BR_{γ} = 0.3; in this toy they get there only as BR_{γ} grows.', gl: 'Os jets feitos case só de fotóns adoitan ser ruído do detector ou un fotón solto, por iso a identificación estándar rexéitaos. Na simulación do detector do artigo, os jets escuros xa se amorean preto de 1 con BR_{γ} = 0,3; neste modelo só chegan alí cando BR_{γ} medra.' },
        key: [{ color: C.signal, label: { en: 'dark jets', gl: 'jets escuros' } }, { color: '#94c9e1', label: { en: 'ordinary jets', gl: 'jets ordinarios' } }],
        draw: drawNemf
      },
      {
        title: { en: 'Can we still see the Z′?', gl: 'Aínda se ve o Z′?' }, span: 'half',
        caption: { en: 'What escapes widens the peak and drags it down. The transverse mass still ends near the mass of the Z′.', gl: 'O que escapa alarga o pico e lévao cara a masas menores. Aínda así, a masa transversal remata preto da masa do Z′.' },
        key: s => [{ color: s.id ? '#eccec5' : '#c56d51', label: { en: 'dark jets', gl: 'jets escuros' } }, ...(s.id ? [{ color: '#be593a', label: { en: 'after the jet ID', gl: 'despois da identificación' } }] : []), { color: C.sector, type: 'dash', label: { en: 'if nothing escaped', gl: 'se nada escapase' } }],
        draw: drawMt
      },
      {
        title: { en: 'What the paper expects a search could reach', gl: 'Ata onde podería chegar unha busca, segundo o artigo' },
        caption: { en: 'Expected 95% limits for 138 fb^{-1}, for r_{inv} = 0.3 and BR_{γ} = 0.3 only: this figure does not follow those two sliders. A search is sensitive where its dashed line falls below the theory. Click to change the mass.', gl: 'Límites esperados ao 95% para 138 fb^{-1}, só para r_{inv} = 0,3 e BR_{γ} = 0,3: esta figura non segue eses dous controis. Unha busca é sensible onde a súa liña descontinua queda por baixo da teoría. Preme para cambiar a masa.' },
        draw: drawReach
      }
    ],
    physics: {
      en: `<p>The idea: protons collide and make a heavy Z′, which decays to a pair of dark quarks. They feel a strong force of their own, so they shower and form dark mesons, as ordinary quarks form pions. A fraction of these mesons is stable and invisible. The rest decay to ordinary quarks or to two photons.</p>
<p class="eq">r<sub>inv</sub> = ⟨N<sub>stable</sub> / (N<sub>stable</sub> + N<sub>unstable</sub>)⟩</p>
<p>The invisible part flies along with the jet, so the missing momentum points at a jet. In most searches that looks like a badly measured jet. Photon searches do not help either: they ask for isolated photons, and these sit inside a jet.</p>
<p>The jet identification uses the photon share of the visible jet energy, called NEMF (neutral electromagnetic energy fraction), and rejects jets above 0.9:</p>
<p class="eq">NEMF = E<sub>photons</sub> / E<sub>visible</sub></p>
<p>The search looks for the Z′ in the transverse mass of the two jets and the missing momentum:</p>
<p class="eq">M<sub>T</sub>² = (E<sub>T,jj</sub> + p<sub>T</sub><sup>miss</sup>)² − |<b>p</b><sub>T,jj</sub> + <b>p</b><sub>T</sub><sup>miss</sup>|², &nbsp; E<sub>T,jj</sub>² = m<sub>jj</sub>² + p<sub>T,jj</sub>²</p>
<p>In the paper, for a 3 TeV Z′ with r<sub>inv</sub> = BR<sub>γ</sub> = 0.3, the selection keeps 14% of the signal without the NEMF requirement and about 0.4% with it. A neural network trained to recognise these jets keeps about 95% of them and rejects 99.6% of the background jets.</p>
<p>In the simulation on this page, each dark quark of energy E = M<sub>Z′</sub>/2 gives on average 1 + 2 ln(E/m) dark mesons of mass m, which share the energy at random with transverse kicks of about m. Each one is invisible with probability r<sub>inv</sub>; if not, it gives two photons with probability BR<sub>γ</sub>, and two quarks otherwise. An ordinary quark puts 25% of its energy into photons on average, with fluctuations. Jets have radius 0.8 and 5% energy resolution. The histograms use events with two jets with p<sub>T</sub> above 200 GeV, |η| below 2.4 and separated by less than 1.5 in η. The Z′ has a width of 4%, decays with a 1 + cos²θ distribution and recoils with 80 GeV on average.</p>
<p>In the animation everything starts at the collision and moves at its own speed: light covers 30 cm per nanosecond. A charged particle bends with radius R = p<sub>T</sub> / (0.3 B), with R in metres, p<sub>T</sub> in GeV and a field B = 3 T. The thin blue tracks are soft particles of the same collision.</p>`,
      gl: `<p>A idea: os protóns chocan e producen un Z′ pesado, que se desintegra nun par de quarks escuros. Estes senten unha forza forte propia, así que irradian e forman mesóns escuros, como os quarks ordinarios forman pións. Unha fracción destes mesóns é estable e invisible. O resto desintégrase en quarks ordinarios ou en dous fotóns.</p>
<p class="eq">r<sub>inv</sub> = ⟨N<sub>estables</sub> / (N<sub>estables</sub> + N<sub>inestables</sub>)⟩</p>
<p>A parte invisible voa xunto co jet, polo que o momento que falta apunta cara a un jet. Na maioría das buscas iso parece un jet mal medido. As buscas de fotóns tampouco axudan: piden fotóns illados, e estes están dentro dun jet.</p>
<p>A identificación de jets usa a parte da enerxía visible do jet que levan os fotóns, chamada NEMF (fracción de enerxía electromagnética neutra), e rexeita os jets por riba de 0,9:</p>
<p class="eq">NEMF = E<sub>fotóns</sub> / E<sub>visible</sub></p>
<p>O Z′ búscase na masa transversal dos dous jets e do momento que falta:</p>
<p class="eq">M<sub>T</sub>² = (E<sub>T,jj</sub> + p<sub>T</sub><sup>falta</sup>)² − |<b>p</b><sub>T,jj</sub> + <b>p</b><sub>T</sub><sup>falta</sup>|², &nbsp; E<sub>T,jj</sub>² = m<sub>jj</sub>² + p<sub>T,jj</sub>²</p>
<p>No artigo, para un Z′ de 3 TeV con r<sub>inv</sub> = BR<sub>γ</sub> = 0,3, a selección conserva o 14% do sinal sen o requisito en NEMF e arredor do 0,4% con el. Unha rede neuronal adestrada para recoñecer estes jets conserva preto do 95% deles e rexeita o 99,6% dos jets de fondo.</p>
<p>Na simulación desta páxina, cada quark escuro de enerxía E = M<sub>Z′</sub>/2 dá de media 1 + 2 ln(E/m) mesóns escuros de masa m, que reparten a enerxía ao chou con impulsos transversais de arredor de m. Cada un é invisible con probabilidade r<sub>inv</sub>; se non, dá dous fotóns con probabilidade BR<sub>γ</sub>, e dous quarks no resto dos casos. Un quark ordinario pon de media o 25% da súa enerxía en fotóns, con flutuacións. Os jets teñen radio 0,8 e unha resolución en enerxía do 5%. Os histogramas usan sucesos con dous jets con p<sub>T</sub> superior a 200 GeV, |η| inferior a 2,4 e separados menos de 1,5 en η. O Z′ ten unha anchura do 4%, desintégrase cunha distribución 1 + cos²θ e recúa con 80 GeV de media.</p>
<p>Na animación todo comeza na colisión e avanza á súa velocidade: a luz percorre 30 cm por nanosegundo. Unha partícula cargada cúrvase con raio R = p<sub>T</sub> / (0,3 B), con R en metros, p<sub>T</sub> en GeV e un campo B = 3 T. As trazas azuis finas son partículas de baixa enerxía da mesma colisión.</p>`
    },
    caveat: {
      en: 'This is a simplified teaching model, not an official result of any collaboration, and it does not reproduce the efficiencies of the paper. With the benchmark settings (BR_{γ} = 0.3) the toy loses only a few percent of the events to the jet identification, while the detector simulation of the paper loses almost all of them. There is no detailed shower, no heavier dark mesons, no pile-up and no background in the mass plot. The curves of the last figure were read off the published figure by eye: they are expected sensitivities, not measurements. In the picture the jets are central, only a few hadrons per quark are drawn, the detector is a generic cylinder with round dimensions, and the first collision was picked because it is clear.',
      gl: 'Este é un modelo simplificado para ensinar, non un resultado oficial de ningunha colaboración, e non reproduce as eficiencias do artigo. Cos valores de referencia (BR_{γ} = 0,3) o modelo perde só uns poucos sucesos de cada cen pola identificación de jets, mentres que a simulación do detector do artigo os perde case todos. Non hai unha simulación detallada da cascada, nin mesóns escuros máis pesados, nin colisións superpostas, nin fondo na gráfica da masa. As curvas da última figura léronse a ollo na figura publicada: son sensibilidades esperadas, non medidas. Na animación os jets son centrais, só se pintan uns poucos hadróns por quark, o detector é un cilindro xenérico con medidas redondas e a primeira colisión escolleuse porque é clara.'
    },
    refs: [{ text: { en: 'C. Cazzaniga, A. Russo, E. Sitti, A. de Cosa, “Phenomenology of photons-enriched semi-visible jets”, arXiv:2407.08276', gl: 'C. Cazzaniga, A. Russo, E. Sitti, A. de Cosa, “Phenomenology of photons-enriched semi-visible jets”, arXiv:2407.08276' }, url: 'https://arxiv.org/abs/2407.08276' }]
  });
})();
