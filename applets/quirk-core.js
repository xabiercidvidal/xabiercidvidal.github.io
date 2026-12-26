/* quirk-core.js: motion of a quirk-antiquirk pair joined by a string, in a simplified CMS detector.
   No dependencies. Works in the browser (window.Quirk) and in Node. Units: cm, ns, GeV; Lambda in eV; beam = z.
   API:  Quirk.sample({mass, jetPT, slow}, rng) -> kinematics     Quirk.simulate({mass, lambda, ...kinematics}) -> event */
(function (root) {
  "use strict";
  const C = 29.9792458, HBARC = 1.973269804e-14 /* GeV cm */, ME = 0.51099895e-3;

  /* ---- detector: rounded public dimensions of the present CMS detector, simplified to cylinders and discs ---- */
  const DET = {
    B: 3.8, coilR: 300, coilZ: 640, bunchNs: 25,
    trackerR: 112, trackerZ: 280,
    barrel: [[2.9, 27], [6.8, 27], [10.9, 27], [16, 27], [25.5, 65], [33.9, 65], [41.8, 65], [49.8, 65],
             [60.8, 110], [69.2, 110], [78, 110], [86.8, 110], [96.5, 110], [108, 110]],           // [radius, half length]
    discs: [[32, 4.5, 16], [40, 4.5, 16], [50, 4.5, 16], [78, 23, 50], [90, 23, 50], [103, 23, 50],
            ...[131, 145, 159, 173, 187, 204, 223, 244, 266].map(z => [z, 23, 110])],               // [|z|, rmin, rmax]
    /* material: [name, rmin, rmax, zmin, zmax, average density g/cm3]; first match wins */
    material: [["tracker", 0, 115, 0, 290, 0.17], ["calorimeter", 129, 290, 0, 300, 7.5], ["calorimeter", 30, 290, 317, 555, 7.5],
               ["coil", 300, 380, 0, 640, 3.0], ["muon", 400, 740, 0, 660, 5.0], ["muon", 30, 700, 570, 1000, 5.0]],
    endR: 740, endZ: 1000
  };
  function region(r, z) {
    z = Math.abs(z);
    for (let i = 0; i < DET.material.length; i++) { const m = DET.material[i]; if (r >= m[1] && r < m[2] && z >= m[3] && z < m[4]) return m; }
    return null;
  }

  const stringForce = lambda => lambda * lambda * 1e-18 / HBARC;                                    // GeV/cm

  /* mean ionisation loss per g/cm2 of a heavy unit-charge particle (Bethe; Z/A = 0.45, I = 300 eV; flat below beta = 0.05) */
  function dEdx(beta) {
    const b = Math.max(beta, 0.05), b2 = Math.min(b * b, 0.999999), bg2 = b2 / (1 - b2);
    return 0.307075e-3 * 0.45 / b2 * Math.max(Math.log(2 * ME * bg2 / 300e-9) - b2, 0);
  }

  /* ---- equation of motion: straight string at equal lab time, Lorentz force, ionisation. y = [x1 p1 x2 p2] ---- */
  function deriv(y, m, F, eps, out, matter) {
    const dx = y[6] - y[0], dy = y[7] - y[1], dz = y[8] - y[2], L = Math.sqrt(dx * dx + dy * dy + dz * dz + eps * eps);
    for (let k = 0; k < 2; k++) {
      const o = 6 * k, s = k ? -1 : 1, px = y[o + 3], py = y[o + 4], pz = y[o + 5], E = Math.sqrt(m * m + px * px + py * py + pz * pz);
      const bx = px / E, by = py / E, bz = pz / E, sx = s * dx / L, sy = s * dy / L, sz = s * dz / L;   // unit vector towards the partner
      const bp = bx * sx + by * sy + bz * sz, tx = bx - bp * sx, ty = by - bp * sy, tz = bz - bp * sz;
      const g = Math.sqrt(Math.max(1 - (tx * tx + ty * ty + tz * tz), 1e-6)), a = F * g, b = F * bp / g;
      let fx = a * sx + b * tx, fy = a * sy + b * ty, fz = a * sz + b * tz;
      if (y[o] * y[o] + y[o + 1] * y[o + 1] < DET.coilR * DET.coilR && Math.abs(y[o + 2]) < DET.coilZ) { const q = s * 0.299792458e-2 * DET.B; fx += q * by; fy -= q * bx; }
      if (matter[k] > 0) { const be = Math.sqrt(bx * bx + by * by + bz * bz), l = matter[k] * dEdx(be) / Math.max(be, 1e-3); fx -= l * bx; fy -= l * by; fz -= l * bz; }
      out[o] = bx * C; out[o + 1] = by * C; out[o + 2] = bz * C; out[o + 3] = fx * C; out[o + 4] = fy * C; out[o + 5] = fz * C;
    }
  }

  /* start momenta: x = pair invariant mass / 2m (>1), y = pair rapidity, (cosTheta, phi) = direction in the pair frame, pairPT along phiJet+pi */
  function momenta(o) {
    const m = o.mass, p = m * Math.sqrt(o.x * o.x - 1), st = Math.sqrt(1 - o.cosTheta * o.cosTheta);
    const u = [p * st * Math.cos(o.phi), p * st * Math.sin(o.phi), p * o.cosTheta], M = 2 * m * o.x, pt = o.pairPT || 0, ph = o.phiPair || 0;
    const mt = Math.hypot(M, pt), P = [pt * Math.cos(ph), pt * Math.sin(ph), mt * Math.sinh(o.y || 0)], E = mt * Math.cosh(o.y || 0);
    return [1, -1].map(s => { const d = s * (P[0] * u[0] + P[1] * u[1] + P[2] * u[2]), k = d / (M * (E + M)) + m * o.x / M; return [0, 1, 2].map(i => s * u[i] + P[i] * k); });
  }

  function simulate(o) {
    const m = o.mass, F = stringForce(o.lambda), tMax = o.tMax || 400, maxSteps = o.maxSteps || 1.5e6, noMatter = !!o.noMatter;
    const p = o.p || momenta(o), v = o.vertex || [0, 0, 0], v2 = o.vertex2 || v;
    let y = Float64Array.from([...v, ...p[0], ...v2, ...p[1]]);
    const k1 = new Float64Array(12), k2 = new Float64Array(12), k3 = new Float64Array(12), k4 = new Float64Array(12), w = new Float64Array(12); let n = new Float64Array(12);
    const ke = (y, i) => { const a = y[i + 3], b = y[i + 4], c = y[i + 5], q = a * a + b * b + c * c; return q / (Math.sqrt(m * m + q) + m); };
    const E0 = ke(y, 0) + ke(y, 6), eps = 1e-3 * E0 / F, hits = [], path = [[0, ...y.slice(0, 3), ...y.slice(6, 9)]];
    let t = 0, stop = null, steps = 0, stride = o.dtPath || 0.02, tNext = stride, maxSep = 0, layers = [new Set(), new Set()], lossIn = null, inTracker = 0;
    const NB = DET.barrel.length, BR = DET.barrel.map(b => b[0]), BZ = DET.barrel.map(b => b[1]), ND = DET.discs.length, DZ = DET.discs.map(d => d[0]), D0 = DET.discs.map(d => d[1]), D1 = DET.discs.map(d => d[2]), R2 = 110 * 110;
    const at = (i, f) => y[i] + f * (n[i] - y[i]), add = (k, i, f, id) => { if (hits.length < 4000) hits.push({ q: k, layer: id, t: t + f * dt, x: at(i, f), y: at(i + 1, f), z: at(i + 2, f) }); layers[k].add(id); };
    const rho = i => { const g = region(Math.sqrt(y[i] * y[i] + y[i + 1] * y[i + 1]), y[i + 2]); return noMatter || !g ? 0 : g[5]; }, mat = [0, 0];
    let dt = 0;
    while (steps++ < maxSteps) {
      const qx = y[6] - y[0], qy = y[7] - y[1], qz = y[8] - y[2], L = Math.sqrt(qx * qx + qy * qy + qz * qz), K1 = ke(y, 0), K2 = ke(y, 6), Et = K1 + K2 + F * L, e = Et / 2;
      const E1 = m + K1, E2 = m + K2, rx = y[3] / E1 - y[9] / E2, ry = y[4] / E1 - y[10] / E2, rz = y[5] / E1 - y[11] / E2;
      const vrel = C * Math.sqrt(rx * rx + ry * ry + rz * rz) + 1e-9;
      dt = Math.min(0.02 * Math.sqrt(e * e + 2 * e * m) / (F * C), 0.15 * Math.sqrt(L * L + eps * eps) / vrel, 0.05);
      mat[0] = rho(0); mat[1] = rho(6);
      deriv(y, m, F, eps, k1, mat); for (let i = 0; i < 12; i++) w[i] = y[i] + dt / 2 * k1[i];
      deriv(w, m, F, eps, k2, mat); for (let i = 0; i < 12; i++) w[i] = y[i] + dt / 2 * k2[i];
      deriv(w, m, F, eps, k3, mat); for (let i = 0; i < 12; i++) w[i] = y[i] + dt * k3[i];
      deriv(w, m, F, eps, k4, mat); for (let i = 0; i < 12; i++) n[i] = y[i] + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
      for (let k = 0; k < 2; k++) {                                                                    // tracker hits
        const i = 6 * k, z0 = y[i + 2], z1 = n[i + 2], a0 = Math.abs(z0), a1 = Math.abs(z1), s0 = y[i] * y[i] + y[i + 1] * y[i + 1], s1 = n[i] * n[i] + n[i + 1] * n[i + 1];
        if (s0 > R2 && s1 > R2 || a0 > DET.trackerZ && a1 > DET.trackerZ) continue;
        for (let j = 0; j < NB; j++) { const R = BR[j]; if ((s0 < R * R) !== (s1 < R * R)) { const r0 = Math.sqrt(s0), f = (R - r0) / (Math.sqrt(s1) - r0); if (Math.abs(z0 + f * (z1 - z0)) < BZ[j]) add(k, i, f, j); } }
        for (let j = 0; j < ND; j++) { const d = DZ[j]; if ((a0 < d) !== (a1 < d) && z0 * z1 > 0) { const f = (d - a0) / (a1 - a0), r = Math.sqrt(s0) + f * (Math.sqrt(s1) - Math.sqrt(s0)); if (r > D0[j] && r < D1[j]) add(k, i, f, z0 > 0 ? 101 + j : 99 - j); } }
      }
      const swap = y; y = n; n = swap; t += dt; if (L > maxSep) maxSep = L;
      if (t >= tNext) { path.push([t, ...y.slice(0, 3), ...y.slice(6, 9)]); tNext = t + stride; if (path.length > 12000) { for (let i = 1; 2 * i < path.length; i++) path[i] = path[2 * i]; path.length = path.length >> 1; stride *= 2; } }
      const ra = Math.sqrt(y[0] * y[0] + y[1] * y[1]), rb = Math.sqrt(y[6] * y[6] + y[7] * y[7]), za = Math.abs(y[2]), zb = Math.abs(y[8]);
      if (ra < DET.trackerR && za < DET.trackerZ || rb < DET.trackerR && zb < DET.trackerZ) inTracker = t;
      if ((ra > DET.endR || za > DET.endZ) && (rb > DET.endR || zb > DET.endZ)) { stop = "left"; break; }
      if (Et < Math.min(1, 0.05 * E0)) { stop = "annihilated"; break; }                               // string and motion spent: the pair meets and annihilates
      if (t > tMax) { stop = "still moving"; break; }
    }
    path.push([t, ...y.slice(0, 3), ...y.slice(6, 9)]);
    const c = [0, 1, 2].map(i => (y[i] + y[6 + i]) / 2), reg = region(Math.hypot(c[0], c[1]), c[2]);
    const ev = { params: Object.assign({}, o), p, path, hits, layers: layers.map(s => s.size), end: stop || "step limit", tEnd: t, where: c, region: reg ? reg[0] : "gap", maxSep, tTracker: inTracker, steps, energy0: E0 };
    ev.plane = plane(hits); ev.signature = signature(ev); return ev;
  }

  /* plane through the origin of the hits: smallest eigenvector of their covariance (Jacobi). rms = thickness, cm */
  function plane(h) {
    if (h.length < 4) return null;
    const c = [0, 0, 0]; h.forEach(a => { c[0] += a.x; c[1] += a.y; c[2] += a.z; }); for (let i = 0; i < 3; i++) c[i] /= h.length;
    const A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    h.forEach(a => { const d = [a.x - c[0], a.y - c[1], a.z - c[2]]; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) A[i][j] += d[i] * d[j] / h.length; });
    for (let it = 0; it < 30; it++) for (const [i, j] of [[0, 1], [0, 2], [1, 2]]) {
      if (Math.abs(A[i][j]) < 1e-14) continue;
      const th = 0.5 * Math.atan2(2 * A[i][j], A[j][j] - A[i][i]), co = Math.cos(th), si = Math.sin(th);
      for (let k = 0; k < 3; k++) { const a = A[k][i], b = A[k][j]; A[k][i] = co * a - si * b; A[k][j] = si * a + co * b; }
      for (let k = 0; k < 3; k++) { const a = A[i][k], b = A[j][k]; A[i][k] = co * a - si * b; A[j][k] = si * a + co * b; const u = V[k][i], v = V[k][j]; V[k][i] = co * u - si * v; V[k][j] = si * u + co * v; }
    }
    const e = [0, 1, 2].sort((a, b) => A[a][a] - A[b][b]), col = i => [V[0][i], V[1][i], V[2][i]];
    return { centre: c, normal: col(e[0]), u: col(e[2]), v: col(e[1]), rms: Math.sqrt(Math.max(A[e[0]][e[0]], 0)), width: Math.sqrt(Math.max(A[e[1]][e[1]], 0)) };
  }

  /* what the detector would see; the cuts are illustrative */
  function signature(ev) {
    if (ev.end === "annihilated") { const dt = ev.tEnd % DET.bunchNs; return { key: "late", offset: Math.min(dt, DET.bunchNs - dt), crossing: Math.floor(ev.tEnd / DET.bunchNs) }; }
    if (Math.min(...ev.layers) < 4) return { key: "missed" };
    return { key: ev.maxSep < 0.01 ? "single" : "plane" };                                            // 100 um: about what the tracker can separate
  }

  /* random kinematics. Approximate leading-order distributions for m = 1 TeV, 13 TeV collisions, scaled with x = M/2m */
  const QX = [1.001, 1.024, 1.042, 1.072, 1.105, 1.138, 1.179, 1.229, 1.286, 1.368, 1.523, 1.684, 2.044], QY = [0.001, 0.034, 0.078, 0.165, 0.257, 0.338, 0.426, 0.53, 0.653, 0.788, 0.949, 1.096, 1.324], QP = [0, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9, .95, .99];
  const interp = (Q, u) => { u = Math.min(u, 0.989); let i = 1; while (QP[i] < u) i++; return Q[i - 1] + (Q[i] - Q[i - 1]) * (u - QP[i - 1]) / (QP[i] - QP[i - 1]); };
  function rng(seed) { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
  function sample(o, R) {
    /* slow: hand-picked rare case, a pair made almost at rest and nudged gently, so that it can stop in the calorimeter */
    const u = [R(), R(), R(), R(), R(), R()], sg = u[1] < .5 ? -1 : 1;
    return { x: o.slow ? 1.003 + 0.012 * u[0] : interp(QX, u[0]), y: sg * (o.slow ? 0.06 + 0.1 * u[2] : interp(QY, u[2])), cosTheta: 2 * u[3] - 1,
             phi: 2 * Math.PI * u[4], pairPT: o.slow ? 60 + 100 * u[5] * o.mass / 1000 : o.jetPT || 0, phiPair: 2 * Math.PI * ((u[5] * 7.3) % 1) };
  }

  root.Quirk = { DET, C, stringForce, dEdx, region, momenta, simulate, plane, sample, rng };
  if (typeof module !== "undefined") module.exports = root.Quirk;
})(typeof window !== "undefined" ? window : globalThis);
