// Edge-symmetry parametrization (experiment). Each type's tiling pairs edges and corners by its symmetries; that
// gives linear constraints on interior angles and on side lengths (edgesym-data.js). We parametrize that space
// directly: angles = g0 + Na·u (affine), sides = Bs·w made to close up by a linear projection (closure is linear in the
// sides once the angles are fixed). The tile is then laid down by turtle, and the cell is built by gluing tiles corner
// to corner along shared edge rays — no projection onto a constraint manifold, no tiling solver.
// The translation unit's area is held constant too. The unit is always the same number of tiles, so this fixes the
// tile's area: shape() scales the closed-up sides to that area, so every member of the space has it exactly.
import {EDGESYM} from './edgesym-data.js';
import {overlapArea, triangulate, reduceBasis} from './tiler.js';
export {EDGESYM};

const PI = Math.PI;
const dot = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0);
// orthonormal basis of the row space of A (rows), via Gram–Schmidt
function rowBasis(A) {
  const B = [];
  for (const r of A) {
    let v = r.slice(); for (const b of B) { const c = dot(v, b); v = v.map((x, i) => x - c * b[i]); }
    const l = Math.hypot(...v); if (l > 1e-9) B.push(v.map(x => x / l));
  }
  return B;
}
function nullBasis(A, m) {
  const Rb = rowBasis(A), out = [];
  for (let k = 0; k < m; k++) {
    let v = Array.from({length: m}, (_, i) => +(i === k));
    for (const b of [...Rb, ...out]) { const c = dot(v, b); v = v.map((x, i) => x - c * b[i]); }
    const l = Math.hypot(...v); if (l > 1e-9) out.push(v.map(x => x / l));
  }
  return out;
}
const anglesOf = P => { const n = P.length / 2; return Array.from({length: n}, (_, i) => {
  const p = (i + n - 1) % n, q = (i + 1) % n;
  const ax = P[2*i] - P[2*p], ay = P[2*i+1] - P[2*p+1], bx = P[2*q] - P[2*i], by = P[2*q+1] - P[2*i+1];
  return PI - Math.atan2(ax * by - ay * bx, ax * bx + ay * by);
}); };
const sidesOf = P => { const n = P.length / 2; return Array.from({length: n}, (_, i) => { const j = (i + 1) % n; return Math.hypot(P[2*j] - P[2*i], P[2*j+1] - P[2*i+1]); }); };

const areaOf = P => { const n = P.length / 2; let a = 0;
  for (let i = 0; i < n; i++) { const j = (i + 1) % n; a += P[2*i] * P[2*j+1] - P[2*j] * P[2*i+1]; }
  return a / 2; };

export function makeES(key, P0) {
  const D = EDGESYM[key], n = D.n;
  const Aa = D.angles.map(r => r.slice(0, n)), ba = D.angles.map(r => r[n] * PI);
  // particular angle solution nearest the stored tile's angles
  let g0 = anglesOf(P0);
  { // min-norm correction onto the constraints, via the normal equations
    const res = Aa.map((r, i) => ba[i] - dot(r, g0)), G = Aa.map(r => Aa.map(q => dot(r, q)));
    const y = gauss(G, res); g0 = g0.map((v, k) => v + Aa.reduce((s, r, i) => s + r[k] * y[i], 0)); }
  const Na = nullBasis(Aa, n), Bs = nullBasis(D.sides, n), da = Na.length, ds = Bs.length;
  const dof = da + ds - 2 - 1; // closure takes 2, constant area takes 1
  const tileArea = areaOf(P0); // unit area / number of tiles in the unit (D.cell.length)

  const angles = u => g0.map((v, i) => v + Na.reduce((s, b, k) => s + b[i] * u[k], 0));
  // theta = [u (da), w (ds), x0, y0, heading of side 0]
  const heads = (u, rot) => { const g = angles(u), h = [rot]; for (let i = 1; i < n; i++) h.push(h[i - 1] + PI - g[i]); return {g, h}; };
  // closure vectors of the side basis: z_k = sum_i Bs[k][i] e^{i h_i}
  const zs = h => Bs.map(b => [dot(b, h.map(Math.cos)), dot(b, h.map(Math.sin))]);
  function shape(th) {
    let u = th.slice(0, da), w = th.slice(da, da + ds); const [x0, y0, rot] = th.slice(da + ds);
    if (ds === 2) {
      // only two side directions: closure w1 z1 + w2 z2 = 0 needs z1 parallel to z2 — one real equation on the angles
      const f = v => { const [a, b] = zs(heads(v, 0).h); return (a[0] * b[1] - a[1] * b[0]) / (Math.hypot(...a) * Math.hypot(...b)); };
      for (let it = 0; it < 30; it++) {
        const f0 = f(u); if (Math.abs(f0) < 1e-15) break;
        const gr = u.map((_, k) => { const v = u.slice(); v[k] += 1e-7; return (f(v) - f0) / 1e-7; }), gg = dot(gr, gr);
        if (!gg) break; u = u.map((v, k) => v - f0 * gr[k] / gg);
      }
      const [a, b] = zs(heads(u, 0).h), lam = dot(a, b) / dot(b, b), r = Math.hypot(...w) || 1;
      const w2 = [1, -lam];
      const sum = Array.from({length: n}, (_, i) => Bs[0][i] * w2[0] + Bs[1][i] * w2[1]).reduce((t, v) => t + v, 0);
      const k = r / Math.hypot(...w2) * Math.sign(sum || 1); w = w2.map(v => v * k);
    }
    const {g, h} = heads(u, rot);
    const K = ds === 2 ? [] : rowBasis([h.map(Math.cos), h.map(Math.sin)].map(c => Bs.map(b => dot(c, b))));
    let wc = w.slice(); for (const k of K) { const c = dot(wc, k); wc = wc.map((x, i) => x - c * k[i]); }
    let s = Array.from({length: n}, (_, i) => Bs.reduce((t, b, k) => t + b[i] * wc[k], 0));
    const lay = (x, y) => { const Q = [x, y];
      for (let i = 0; i < n - 1; i++) Q.push(Q[2*i] + s[i] * Math.cos(h[i]), Q[2*i+1] + s[i] * Math.sin(h[i]));
      return Q; };
    // constant-area constraint (laid down from the origin to measure; a tile with no positive area gives NaN, rejected)
    const f = Math.sqrt(tileArea / areaOf(lay(0, 0))); s = s.map(v => v * f);
    const P = lay(x0, y0);
    return {P, g, s};
  }
  function thetaOf(P) {
    const g = anglesOf(P), s = sidesOf(P);
    return [...Na.map(b => dot(b, g.map((v, i) => v - g0[i]))), ...Bs.map(b => dot(b, s)), P[0], P[1], Math.atan2(P[3] - P[1], P[2] - P[0])];
  }
  // exact member of the space nearest P
  const snap = P => shape(thetaOf(P)).P;

  // move vertex i toward q (tile frame), disturbing the other vertices as little as possible
  function drag(P, i, q, mu = 0.05) {
    let th = thetaOf(P); const m = th.length;
    const res = t => { const Q = shape(t).P, r = [Q[2*i] - q[0], Q[2*i+1] - q[1]];
      for (let j = 0; j < n; j++) if (j !== i) r.push(mu * (Q[2*j] - P[2*j]), mu * (Q[2*j+1] - P[2*j+1]));
      return r; };
    let r = res(th), lam = 1e-6;
    for (let it = 0; it < 12; it++) {
      const J = Array.from({length: m}, (_, k) => { const t = th.slice(); t[k] += 1e-7; return res(t).map((v, j) => (v - r[j]) / 1e-7); });
      const M = J.map((a, x) => J.map((b, y) => dot(a, b) + (x === y ? lam : 0))), gr = J.map(a => -dot(a, r));
      const t2 = th.map((v, k) => v + gauss(M, gr)[k]), r2 = res(t2);
      if (dot(r2, r2) < dot(r, r)) { th = t2; r = r2; lam = Math.max(lam / 3, 1e-12); } else lam *= 10;
      if (dot(r, r) < 1e-24) break;
    }
    return shape(th);
  }

  // glue the cell together from the tile
  function build(P) {
    const V = Array.from({length: n}, (_, i) => ({x: P[2*i], y: P[2*i+1]}));
    const placed = new Map();
    const id = {L: [1, 0, 0, 1], t: {x: 0, y: 0}}, ap = (M, v) => ({x: M.L[0] * v.x + M.L[1] * v.y + M.t.x, y: M.L[2] * v.x + M.L[3] * v.y + M.t.y});
    const start = D.steps.length ? D.steps[0][1] : D.cell[0][0];
    placed.set(start, {M: id, W: V, det: 1});
    for (const [to, from, a, a2, b, b2, det] of D.steps) {
      const A = placed.get(from), pa = A.W[a], va = Math.atan2(A.W[a2].y - pa.y, A.W[a2].x - pa.x);
      const vb = Math.atan2(V[b2].y - V[b].y, V[b2].x - V[b].x);
      const al = det > 0 ? va - vb : va + vb, c = Math.cos(al), s = Math.sin(al);
      const L = det > 0 ? [c, -s, s, c] : [c, s, s, -c];
      const M = {L, t: {x: 0, y: 0}}, pb = ap(M, V[b]); M.t = {x: pa.x - pb.x, y: pa.y - pb.y};
      placed.set(to, {M, W: V.map(v => ap(M, v)), det});
    }
    const W0 = placed.get(start).W[0];
    const t1 = {x: placed.get(D.lat[0]).W[0].x - W0.x, y: placed.get(D.lat[0]).W[0].y - W0.y};
    const t2 = {x: placed.get(D.lat[1]).W[0].x - W0.x, y: placed.get(D.lat[1]).W[0].y - W0.y};
    const tiles = [], els = [];
    D.cell.forEach(([at, I, J], c) => {
      const T = placed.get(at), sx = -(I * t1.x + J * t2.x), sy = -(I * t1.y + J * t2.y);
      const W = T.W.map(v => ({x: v.x + sx, y: v.y + sy}));
      tiles.push({orbit: Math.floor(c / D.ord), poly: T.det > 0 ? W : W.slice().reverse()});
      if (c < D.ord) els.push({L: T.M.L, t: {x: T.M.t.x + sx, y: T.M.t.y + sy}});
    });
    return {lat: {t1, t2}, tiles, els};
  }
  // ---- dragging with the symmetry group held fixed in the plane (lattice vectors and the cell's isometries, hence its
  // rotation centers and mirror/glide lines). The group is a hard constraint: only the tile's vertices move, and only
  // as far as the fixed group allows (see dragFixed).
  const gvec = C => [C.lat.t1.x, C.lat.t1.y, C.lat.t2.x, C.lat.t2.y, ...C.els.flatMap(e => [...e.L, e.t.x, e.t.y])];
  const vvec = C => C.tiles[0].poly.flatMap(v => [v.x, v.y]);
  const evalT = th => { const P = shape(th).P, C = build(P); return {P, v: vvec(C), g: gvec(C)}; };
  const group = P => gvec(build(P));
  function jac(th) {
    const e0 = evalT(th), h = 1e-7;
    const cols = th.map((_, k) => { const t = th.slice(); t[k] += h; const e = evalT(t);
      return {v: e.v.map((x, j) => (x - e0.v[j]) / h), g: e.g.map((x, j) => (x - e0.g[j]) / h)}; });
    return {e0, cols};
  }
  // pseudo-inverse solve of the symmetric system M x = b, ignoring directions with eigenvalue < rel·max
  const pinv = (M, b, rel) => { const E = symEig(M), lmax = Math.max(...E.vals, 1e-300), x = new Array(b.length).fill(0);
    E.vecs.forEach((ev, k) => { if (E.vals[k] > rel * lmax) { const c = dot(ev, b) / E.vals[k]; ev.forEach((v, a) => { x[a] += c * v; }); } });
    return {x, E, lmax}; };
  const gerrOf = (e, G0) => Math.hypot(...e.g.map((x, j) => x - G0[j]));
  // Newton on the group alone (min-norm steps) until it is exactly G0 again; null if it won't converge
  function correct(th, G0) {
    for (let it = 0; it < 12; it++) {
      const {e0, cols} = jac(th); if (gerrOf(e0, G0) < 1e-12) return th;
      const m = th.length, A = Array.from({length: m}, (_, a) => Array.from({length: m}, (_, b) => dot(cols[a].g, cols[b].g)));
      const dg = e0.g.map((x, j) => G0[j] - x), {x} = pinv(A, cols.map(c => dot(c.g, dg)), 1e-9);
      th = th.map((v, k) => v + x[k]);
      if (!th.every(Number.isFinite)) return null;
    }
    return gerrOf(evalT(th), G0) < 1e-9 ? th : null;
  }
  // i: index into the marked tile (cell.tiles[0].poly); q: target in cell coordinates; G0: group to hold (from group()).
  // Predictor–corrector: step within the null space of the group's Jacobian toward the target (others weighted mu),
  // limited in size, then correct back onto the fixed group; stop when the vertex gets no closer.
  function dragFixed(P, i, q, G0, mu = 1e-3) {
    let th = correct(thetaOf(P), G0); if (!th) return shape(thetaOf(P));
    const v0 = evalT(th).v, verr = e => Math.hypot(e.v[2*i] - q[0], e.v[2*i+1] - q[1]);
    let cur = evalT(th), maxStep = 0.01;
    for (let step = 0; step < 60 && verr(cur) > 1e-10; step++) {
      const {e0, cols} = jac(th), m = th.length;
      const A = Array.from({length: m}, (_, a) => Array.from({length: m}, (_, b) => dot(cols[a].g, cols[b].g)));
      const {vals, vecs} = symEig(A), top = Math.max(...vals, 1e-300), N = vecs.filter((_, k) => vals[k] < 1e-9 * top), d = N.length;
      if (!d) break;
      const rows = [], rhs = [];
      for (let j = 0; j < n; j++) for (let c = 0; c < 2; c++) {
        const w = j === i ? 1 : mu, jr = cols.map(col => col.v[2*j + c]);
        rows.push(N.map(nv => w * dot(jr, nv))); rhs.push(w * ((j === i ? q[c] : v0[2*j + c]) - e0.v[2*j + c]));
      }
      const M = Array.from({length: d}, (_, a) => Array.from({length: d}, (_, b) => rows.reduce((s, r) => s + r[a] * r[b], 0)));
      const cf = pinv(M, Array.from({length: d}, (_, a) => rows.reduce((s, r, x) => s + r[a] * rhs[x], 0)), 1e-6).x;
      const dth = Array.from({length: m}, (_, k) => N.reduce((s, nv, a) => s + cf[a] * nv[k], 0));
      const mv = Math.hypot(dot(cols.map(c => c.v[2*i]), dth), dot(cols.map(c => c.v[2*i+1]), dth));
      if (mv < 1e-12) break;
      const f = Math.min(1, maxStep / mv), t2 = correct(th.map((v, k) => v + f * dth[k]), G0), e2 = t2 && evalT(t2);
      if (e2 && e2.v.every(Number.isFinite) && verr(e2) < verr(cur) - 1e-13) { th = t2; cur = e2; }
      else if ((maxStep /= 4) < 1e-6) break;
    }
    return shape(th);
  }
  // for each vertex of the marked tile: the direction it can move while changing the group least. With vertex velocity
  // Jv·dθ = d, the least group change |Jg·dθ|² (+ a tiny ε|dθ|²) is dᵀ S⁻¹ d with S = Jv (JgᵀJg + εI)⁻¹ Jvᵀ, so the
  // freest direction is S's top eigenvector. ratio = λ2/λ1 (near 1: about equally free both ways).
  function freeDirs(P) {
    const th = thetaOf(P), m = th.length, {cols} = jac(th);
    const M = Array.from({length: m}, (_, a) => Array.from({length: m}, (_, b) => dot(cols[a].g, cols[b].g)));
    const tr = M.reduce((s, r, k) => s + r[k], 0) / m, eps = 1e-6 * (tr || 1);
    M.forEach((r, k) => { r[k] += eps; });
    return Array.from({length: n}, (_, i) => {
      const X = [0, 1].map(c => gauss(M, cols.map(col => col.v[2*i + c])));
      const S = [0, 1].map(a => [0, 1].map(b => cols.reduce((s, col, k) => s + col.v[2*i + a] * X[b][k], 0)));
      const p = (S[0][0] + S[1][1]) / 2, d = Math.hypot((S[0][0] - S[1][1]) / 2, (S[0][1] + S[1][0]) / 2);
      const l1 = p + d, l2 = p - d, ang = 0.5 * Math.atan2(S[0][1] + S[1][0], S[0][0] - S[1][1]);
      // free1/free2 ≈ 1 when that direction leaves the group exactly fixed, ≪ 1 when it must change it
      const jv = cols.reduce((s, col) => s + col.v[2*i] ** 2 + col.v[2*i + 1] ** 2, 0) || 1;
      return {dx: Math.cos(ang), dy: Math.sin(ang), ratio: l1 > 0 ? Math.max(0, l2) / l1 : 1,
              free1: l1 * eps / jv, free2: Math.max(0, l2) * eps / jv};
    });
  }
  // how far the vertices can move with the group held fixed: largest |Jv·N| / |Jv| over the null space N of the
  // group's Jacobian (≈ 0: rigid — no vertex can move without changing the group)
  function fixedFreedom(P) {
    const th = thetaOf(P), m = th.length, {cols} = jac(th);
    const A = Array.from({length: m}, (_, a) => Array.from({length: m}, (_, b) => dot(cols[a].g, cols[b].g)));
    const {vals, vecs} = symEig(A), top = Math.max(...vals, 1e-300), N = vecs.filter((_, k) => vals[k] < 1e-9 * top);
    const jv = Math.sqrt(cols.reduce((s, c) => s + dot(c.v, c.v), 0) / m) || 1;
    return Math.max(0, ...N.map(nv => Math.hypot(...Array.from({length: 2 * n}, (_, r) => cols.reduce((s, c, k) => s + c.v[r] * nv[k], 0))))) / jv;
  }
  // ---- rigid types (no motion with the group fixed): hold one rotation center fixed instead, and let the rest of
  // the group (lattice etc.) change as little as possible. gvec layout: t1, t2, then per isometry L (4), t (2).
  // spec {k, I, J}: the rotation els[k] followed by translation I·t1 + J·t2; its center c solves (1 − L) c = t'.
  const centerOf = (g, {k, I, J}) => {
    const o = 4 + 6 * k, [a, b, c, d] = g.slice(o, o + 4), tx = g[o + 4] + I * g[0] + J * g[2], ty = g[o + 5] + I * g[1] + J * g[3];
    const A = 1 - a, B = -b, C = -c, Dd = 1 - d, det = A * Dd - B * C;
    return [(Dd * tx - B * ty) / det, (A * ty - C * tx) / det];
  };
  // the rotation center nearest the marked tile's centroid
  function pickCenter(P) {
    const C = build(P), g = gvec(C), poly = C.tiles[0].poly;
    const cx = poly.reduce((s, v) => s + v.x, 0) / n, cy = poly.reduce((s, v) => s + v.y, 0) / n;
    let best = null, bd = Infinity;
    C.els.forEach((e, k) => {
      const [a, b, c, d] = e.L; if (a * d - b * c < 0 || a + d > 2 - 1e-9) return; // rotations only
      for (let I = -3; I <= 3; I++) for (let J = -3; J <= 3; J++) {
        const ctr = centerOf(g, {k, I, J}), dd = Math.hypot(ctr[0] - cx, ctr[1] - cy);
        if (dd < bd) { bd = dd; best = {k, I, J, c0: ctr}; }
      }
    });
    return best;
  }
  function dragRelaxed(P, i, q, G0, spec, wc = 30, wg = 0.003, mu = 1e-5) {
    let th = thetaOf(P); const m = th.length, v0 = evalT(th).v;
    const res = t => { const e = evalT(t), r = [e.v[2*i] - q[0], e.v[2*i+1] - q[1]];
      if (spec) { const c = centerOf(e.g, spec); r.push(wc * (c[0] - spec.c0[0]), wc * (c[1] - spec.c0[1])); }
      for (let j = 0; j < G0.length; j++) r.push(wg * (e.g[j] - G0[j]));
      for (let j = 0; j < n; j++) if (j !== i) r.push(mu * (e.v[2*j] - v0[2*j]), mu * (e.v[2*j+1] - v0[2*j+1]));
      return r; };
    let r = res(th), lam = 1e-6;
    for (let it = 0; it < 15; it++) {
      const J = Array.from({length: m}, (_, k) => { const t = th.slice(); t[k] += 1e-7; return res(t).map((v, j) => (v - r[j]) / 1e-7); });
      const M = J.map((a, x) => J.map((b, y) => dot(a, b) + (x === y ? lam : 0))), gr = J.map(a => -dot(a, r));
      const t2 = th.map((v, k) => v + gauss(M, gr)[k]), r2 = res(t2);
      if (r2.every(Number.isFinite) && dot(r2, r2) < dot(r, r)) { th = t2; r = r2; lam = Math.max(lam / 3, 1e-12); } else lam *= 10;
      if (dot(r, r) < 1e-24) break;
    }
    return shape(th);
  }
  // ---- what a vertex drag holds fixed, exactly (a hard constraint h(θ) = 0): the whole symmetry group G0 where
  // motion is possible that way; for rigid types one rotation center plus the lattice's orientation (direction of
  // t1), so the coordinate system can neither slide nor turn (the lattice may still change shape, as little as possible).
  function holdOf(P) {
    const G0 = group(P);
    if (fixedFreedom(P) >= 1e-4) return {G0};
    const spec = pickCenter(P); return {G0, spec, o0: Math.atan2(G0[1], G0[0])};
  }
  const angDiff = a => Math.atan2(Math.sin(a), Math.cos(a));
  const hvec = (g, H) => H.spec
    ? [...centerOf(g, H.spec).map((c, k) => c - H.spec.c0[k]), angDiff(Math.atan2(g[1], g[0]) - H.o0)]
    : g.map((x, j) => x - H.G0[j]);
  function jacH(th, H) {
    const {e0, cols} = jac(th), h0 = hvec(e0.g, H);
    cols.forEach(c => { const g = e0.g.map((x, j) => x + 1e-7 * c.g[j]); c.h = hvec(g, H).map((x, j) => (x - h0[j]) / 1e-7); });
    return {e0, cols, h0};
  }
  // null space of the hard constraints' Jacobian (directions in θ that keep h = 0 to first order)
  function nullH(cols) {
    const m = cols.length, A = Array.from({length: m}, (_, a) => Array.from({length: m}, (_, b) => dot(cols[a].h, cols[b].h)));
    const {vals, vecs} = symEig(A), top = Math.max(...vals, 1e-300);
    return vecs.filter((_, k) => vals[k] < 1e-9 * top);
  }
  function correctH(th, H) {
    for (let it = 0; it < 12; it++) {
      const {cols, h0} = jacH(th, H); if (Math.hypot(...h0) < 1e-12) return th;
      const m = th.length, A = Array.from({length: m}, (_, a) => Array.from({length: m}, (_, b) => dot(cols[a].h, cols[b].h)));
      const {x} = pinv(A, cols.map(c => -dot(c.h, h0)), 1e-9);
      th = th.map((v, k) => v + x[k]);
      if (!th.every(Number.isFinite)) return null;
    }
    return Math.hypot(...hvec(evalT(th).g, H)) < 1e-9 ? th : null;
  }
  // each vertex's exact freedom with H held: the vertex velocities the null space allows span a 0-, 1- or 2-dimensional
  // set. rank 1: the vertex can only move along (dx, dy) — the tic; rank 2: any direction — the disk; rank 0: pinned.
  function motion(P, H) {
    const th = thetaOf(P), {cols} = jacH(th, H), N = nullH(cols);
    const S = Array.from({length: n}, (_, i) => {
      const V = N.map(nv => [0, 1].map(c => cols.reduce((s, col, k) => s + col.v[2*i + c] * nv[k], 0)));
      const a = V.reduce((s, v) => s + v[0] * v[0], 0), b = V.reduce((s, v) => s + v[0] * v[1], 0), c = V.reduce((s, v) => s + v[1] * v[1], 0);
      const p = (a + c) / 2, d = Math.hypot((a - c) / 2, b);
      return {l1: p + d, l2: Math.max(0, p - d), ang: 0.5 * Math.atan2(2 * b, a - c)};
    });
    const ref = Math.max(...S.map(s => s.l1), 1e-300);
    return S.map(s => ({dx: Math.cos(s.ang), dy: Math.sin(s.ang), l1: s.l1 / ref, l2: s.l2 / ref,
      rank: s.l1 < 1e-9 * ref ? 0 : s.l2 < 1e-10 * s.l1 ? 1 : 2})); // exact ranks: noise is ~1e-15, a weak but real freedom ≥ ~1e-6
  }
  // drag vertex i toward q (cell coordinates) with H held exactly. Predictor–corrector: step within the null space
  // toward the target (other vertices weighted mu; for rigid types the group's change weighted wg), limited in size,
  // then correct back onto h = 0; stop when the vertex gets no closer. A rank-1 vertex therefore only slides along its tic.
  function dragHeld(P, i, q, H, mu = 1e-3, wg = 0.03) {
    let th = correctH(thetaOf(P), H); if (!th) return shape(thetaOf(P));
    const v0 = evalT(th).v, verr = e => Math.hypot(e.v[2*i] - q[0], e.v[2*i+1] - q[1]);
    let cur = evalT(th), maxStep = 0.01;
    for (let step = 0; step < 60 && verr(cur) > 1e-10; step++) {
      const {e0, cols} = jacH(th, H), m = th.length, N = nullH(cols), d = N.length;
      if (!d) break;
      const rows = [], rhs = [];
      for (let j = 0; j < n; j++) for (let c = 0; c < 2; c++) {
        const w = j === i ? 1 : mu, jr = cols.map(col => col.v[2*j + c]);
        rows.push(N.map(nv => w * dot(jr, nv))); rhs.push(w * ((j === i ? q[c] : v0[2*j + c]) - e0.v[2*j + c]));
      }
      if (H.spec) for (let j = 0; j < H.G0.length; j++) { const jr = cols.map(col => col.g[j]); rows.push(N.map(nv => wg * dot(jr, nv))); rhs.push(0); }
      const M = Array.from({length: d}, (_, a) => Array.from({length: d}, (_, b) => rows.reduce((s, r) => s + r[a] * r[b], 0)));
      const cf = pinv(M, Array.from({length: d}, (_, a) => rows.reduce((s, r, x) => s + r[a] * rhs[x], 0)), 1e-6).x;
      const dth = Array.from({length: m}, (_, k) => N.reduce((s, nv, a) => s + cf[a] * nv[k], 0));
      const mv = Math.hypot(dot(cols.map(c => c.v[2*i]), dth), dot(cols.map(c => c.v[2*i+1]), dth));
      if (mv < 1e-12) break;
      const f = Math.min(1, maxStep / mv), t2 = correctH(th.map((v, k) => v + f * dth[k]), H), e2 = t2 && evalT(t2);
      if (e2 && e2.v.every(Number.isFinite) && verr(e2) < verr(cur) - 1e-13) { th = t2; cur = e2; }
      else if ((maxStep /= 4) < 1e-6) break;
    }
    return shape(th);
  }
  return {key, dof, shape, thetaOf, snap, drag, build, group, dragFixed, dragRelaxed, pickCenter, freeDirs, fixedFreedom, holdOf, motion, dragHeld, describe: [...D.describe, 'area of translation unit = constant']};
}

// total overlap area of a cell's tiles with each other and their lattice translates, relative to one tile's area
export function cellOverlap(cell) {
  const {tiles, lat} = cell, info = tiles.map(t => {
    let cx = 0, cy = 0; for (const v of t.poly) { cx += v.x; cy += v.y; } cx /= t.poly.length; cy /= t.poly.length;
    let r = 0; for (const v of t.poly) r = Math.max(r, Math.hypot(v.x - cx, v.y - cy));
    return {cx, cy, r, tris: triangulate(t.poly)};
  });
  let area = 0; for (const tr of info[0].tris) area += Math.abs((tr[1].x - tr[0].x) * (tr[2].y - tr[0].y) - (tr[2].x - tr[0].x) * (tr[1].y - tr[0].y)) / 2;
  const {a: r1, b: r2} = reduceBasis(lat.t1, lat.t2), N = tiles.length;
  let e = 0;
  for (let i = -3; i <= 3; i++) for (let j = -3; j <= 3; j++) {
    if (i < 0 || (i === 0 && j < 0)) continue;
    const sx = i * r1.x + j * r2.x, sy = i * r1.y + j * r2.y;
    for (let u = 0; u < N; u++) for (let v = 0; v < N; v++) {
      if (i === 0 && j === 0 && v <= u) continue;
      if (Math.hypot(info[v].cx + sx - info[u].cx, info[v].cy + sy - info[u].cy) >= info[u].r + info[v].r) continue;
      for (const ta of info[u].tris) for (const tb of info[v].tris) e += overlapArea(ta, tb, sx, sy);
    }
  }
  // a gap shows up as the cell being too large: compare cell area with the tiles' total area
  const det = Math.abs(lat.t1.x * lat.t2.y - lat.t1.y * lat.t2.x);
  return (e + Math.abs(det - N * area)) / area;
}

// eigen-decomposition of a symmetric matrix (cyclic Jacobi); vecs[k] is the eigenvector for vals[k]
function symEig(S) {
  const n = S.length, A = S.map(r => r.slice()), V = Array.from({length: n}, (_, i) => Array.from({length: n}, (_, j) => +(i === j)));
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0; for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += A[p][q] ** 2;
    if (off < 1e-30 * (A.reduce((s, r, i) => s + r[i] ** 2, 0) || 1)) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(A[p][q]) < 1e-300) continue;
      const th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.hypot(th, 1));
      const c = 1 / Math.hypot(t, 1), s = t * c;
      for (let k = 0; k < n; k++) { const a = A[k][p], b = A[k][q]; A[k][p] = c * a - s * b; A[k][q] = s * a + c * b; }
      for (let k = 0; k < n; k++) { const a = A[p][k], b = A[q][k]; A[p][k] = c * a - s * b; A[q][k] = s * a + c * b; }
      for (let k = 0; k < n; k++) { const a = V[k][p], b = V[k][q]; V[k][p] = c * a - s * b; V[k][q] = s * a + c * b; }
    }
  }
  return {vals: A.map((r, i) => r[i]), vecs: Array.from({length: n}, (_, k) => V.map(r => r[k]))};
}

function gauss(M, b) {
  const n = b.length, A = M.map((r, i) => [...r, b[i]]);
  for (let c = 0; c < n; c++) {
    let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
    [A[c], A[p]] = [A[p], A[c]];
    const v = A[c][c] || 1e-300;
    for (let r = c + 1; r < n; r++) { const f = A[r][c] / v; for (let k = c; k <= n; k++) A[r][k] -= f * A[c][k]; }
  }
  const x = new Array(n).fill(0);
  for (let r = n - 1; r >= 0; r--) { let s = A[r][n]; for (let k = r + 1; k < n; k++) s -= A[r][k] * x[k]; x[r] = s / (A[r][r] || 1e-300); }
  return x;
}
