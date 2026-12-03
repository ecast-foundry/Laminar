// The motion of a group element, as a path a viewer can animate.
//
// A `.sandwich` file gives each element g as an affine map x ↦ L x + t on
// Cartesian coordinates (Å). Here it is written as a symmetry element: a
// rotation about an axis, a reflection in a plane, an inversion or a
// rotoinversion about a point, plus a translation τ along what it fixes
// (screw, glide). The lattice translation added to t is chosen to make τ
// small and to put the axis, plane or point near the structure. The path
// x(s) = p + s τ + A(s)(x − p), s ∈ [0, 1], starts at the identity and ends
// at L x + t + T, with T a lattice translation; so it ends on g · c up to the
// lattice.
//
// No Three.js here: plain arrays, so that Node can test it
// (`node --test viewer/test`).

export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const scale = (a, k) => [a[0] * k, a[1] * k, a[2] * k];
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const norm = (a) => Math.sqrt(dot(a, a));
export const normalize = (a) => scale(a, 1 / norm(a));
export const cross = (a, b) => [
  a[1] * b[2] - a[2] * b[1],
  a[2] * b[0] - a[0] * b[2],
  a[0] * b[1] - a[1] * b[0],
];

export const I3 = [
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1],
];
export const mulMV = (M, x) => M.map((r) => dot(r, x));
export const mulMM = (A, B) =>
  A.map((r) => [0, 1, 2].map((j) => r[0] * B[0][j] + r[1] * B[1][j] + r[2] * B[2][j]));
const outer = (u, v) => u.map((ui) => v.map((vj) => ui * vj));
const lin = (A, B, k) => A.map((r, i) => r.map((v, j) => v + k * B[i][j]));

export function det3(M) {
  return dot(M[0], cross(M[1], M[2]));
}

export function inv3(M) {
  const [a, b, c] = M;
  const d = det3(M);
  // Columns of the inverse are the cross products of the rows.
  const r0 = cross(b, c), r1 = cross(c, a), r2 = cross(a, b);
  return [0, 1, 2].map((i) => [r0[i] / d, r1[i] / d, r2[i] / d]);
}

/** Rotation by `a` radians about the unit vector `u` (Rodrigues). */
export function rot(u, a) {
  const c = Math.cos(a), s = Math.sin(a), k = 1 - c;
  const [x, y, z] = u;
  return [
    [c + x * x * k, x * y * k - z * s, x * z * k + y * s],
    [y * x * k + z * s, c + y * y * k, y * z * k - x * s],
    [z * x * k - y * s, z * y * k + x * s, c + z * z * k],
  ];
}

const close = (A, B, eps = 1e-6) =>
  A.every((r, i) => r.every((v, j) => Math.abs(v - B[i][j]) < eps));

/** Axis `u` and angle `theta ∈ [0, π]` of a proper rotation `R`. */
export function rotationOf(R) {
  // sin θ and cos θ separately: acos alone loses half the digits near 0 and π.
  const w = [R[2][1] - R[1][2], R[0][2] - R[2][0], R[1][0] - R[0][1]];
  const sin = norm(w) / 2;
  const cos = (R[0][0] + R[1][1] + R[2][2] - 1) / 2;
  if (sin < 1e-6 && cos > 0) return { u: [0, 0, 1], theta: 0 };
  let u, theta;
  if (sin < 1e-4 && cos < 0) {
    // A half turn: R = 2 u uᵀ − I, a column of (R + I)/2 is a multiple of u.
    theta = Math.PI;
    const B = lin(R, I3, 1).map((r) => scale(r, 0.5));
    const cols = [0, 1, 2].map((j) => [B[0][j], B[1][j], B[2][j]]);
    u = normalize(cols.reduce((m, c) => (norm(c) > norm(m) ? c : m)));
    // Prefer the axis pointing to +z, then +y, then +x.
    const s = Math.abs(u[2]) > 1e-9 ? u[2] : Math.abs(u[1]) > 1e-9 ? u[1] : u[0];
    if (s < 0) u = scale(u, -1);
  } else {
    theta = Math.atan2(sin, cos);
    u = normalize(w);
  }
  if (!close(rot(u, theta), R)) u = scale(u, -1);
  return { u, theta };
}

/** The linear part and the translation of a 4×4 affine map. */
export const linear = (m) => [0, 1, 2].map((i) => m[i].slice(0, 3));
export const translation = (m) => [m[0][3], m[1][3], m[2][3]];
export const affine = (m, x) => add(mulMV(linear(m), x), translation(m));

/** The centroid of a list of points. */
export const centroid = (xs) =>
  scale(xs.reduce((s, x) => add(s, x), [0, 0, 0]), 1 / Math.max(1, xs.length));

// The point p and translation τ with t = (I − L) p + τ, τ fixed by L.
function center(kind, L, t, c, u, n) {
  switch (kind) {
    case 'identity':
      return { p: c, tau: t };
    case 'rotation': {
      const tau = scale(u, dot(t, u));
      const w = sub(t, tau);
      const any = Math.abs(u[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0];
      const e1 = normalize(cross(u, any)), e2 = cross(u, e1);
      const A = lin(I3, L, -1);
      const Ae1 = mulMV(A, e1), Ae2 = mulMV(A, e2);
      const m = [
        [dot(e1, Ae1), dot(e1, Ae2)],
        [dot(e2, Ae1), dot(e2, Ae2)],
      ];
      const r = [dot(e1, w), dot(e2, w)];
      const d = m[0][0] * m[1][1] - m[0][1] * m[1][0];
      const x1 = (r[0] * m[1][1] - m[0][1] * r[1]) / d;
      const x2 = (m[0][0] * r[1] - r[0] * m[1][0]) / d;
      return { p: add(add(scale(e1, x1), scale(e2, x2)), scale(u, dot(c, u))), tau };
    }
    case 'mirror': {
      const tn = dot(t, n);
      return { p: add(c, scale(n, tn / 2 - dot(c, n))), tau: sub(t, scale(n, tn)) };
    }
    default:
      // Inversion and rotoinversion: I − L is invertible, one fixed point.
      return { p: mulMV(inv3(lin(I3, L, -1)), t), tau: [0, 0, 0] };
  }
}

/**
 * The symmetry element of the affine map `m` (4×4, Cartesian), near the
 * point `c`, on a cell with in-plane vectors `vectors[0]`, `vectors[1]`.
 */
export function decompose(m, vectors, c) {
  const L = linear(m);
  const t0 = translation(m);
  let kind, u = null, theta = 0, n = null;
  if (det3(L) > 0) {
    ({ u, theta } = rotationOf(L));
    kind = theta < 1e-9 ? 'identity' : 'rotation';
  } else {
    const r = rotationOf(L.map((row) => row.map((v) => -v)));
    if (Math.abs(r.theta - Math.PI) < 1e-6) {
      kind = 'mirror';
      n = r.u;
    } else if (r.theta < 1e-9) {
      kind = 'inversion';
      u = [0, 0, 1];
    } else {
      kind = 'rotoinversion';
      u = r.u;
      theta = r.theta;
    }
  }
  let best = null;
  for (let i = -3; i <= 3; i++) {
    for (let j = -3; j <= 3; j++) {
      const T = add(scale(vectors[0], i), scale(vectors[1], j));
      const t = add(t0, T);
      const { p, tau } = center(kind, L, t, c, u, n);
      const key = [Math.round(norm(tau) * 1e4), norm(sub(p, c))];
      if (!best || key[0] < best.key[0] || (key[0] === best.key[0] && key[1] < best.key[1] - 1e-9)) {
        best = { key, T, t, p, tau };
      }
    }
  }
  return { kind, L, u, theta, n, t: best.t, T: best.T, p: best.p, tau: best.tau };
}

/** A proper motion x ↦ R x + t, as a rotation (or translation) near `c`. */
export function properMotion(R, t, c) {
  const { u, theta } = rotationOf(R);
  const kind = theta < 1e-9 ? 'identity' : 'rotation';
  const { p, tau } = center(kind, R, t, c, u, null);
  return { kind, L: R, u, theta, n: null, t, p, tau };
}

function shifts(vectors) {
  const out = [];
  for (let i = -3; i <= 3; i++) {
    for (let j = -3; j <= 3; j++) out.push(add(scale(vectors[0], i), scale(vectors[1], j)));
  }
  return out;
}

// In-plane distance.
const flat = (u, v) => Math.hypot(u[0] - v[0], u[1] - v[1]);

// The order of the candidates: the structure ends nearest home (so that
// motions do not carry it away, however many are applied), then the least
// screw or glide, then the axis nearest the structure.
const better = (d, best, c, end, home) => {
  const key = [Math.round(flat(end, home) * 1e3), Math.round(norm(d.tau) * 1e4), norm(sub(d.p, c))];
  for (let i = 0; i < key.length; i++) {
    if (!best || key[i] < best.key[i] - (i < 2 ? 0 : 1e-9)) return key;
    if (key[i] > best.key[i] + (i < 2 ? 0 : 1e-9)) return null;
  }
  return null;
};

/** The reflection of `x` in the plane through `q` with unit normal `n`. */
export function reflect(mirror, x) {
  return sub(x, scale(mirror.n, 2 * dot(sub(x, mirror.q), mirror.n)));
}

/**
 * How to show the motion of `m` in three dimensions: a proper motion (a
 * turn, a screw or a slide: rigid all along), then, for an improper
 * element, a reflection in a vertical plane (shown as a change, not as a
 * path, since no rigid path reaches it). An element that turns the stack
 * over is a turn of 180° about an axis in the plane, followed by a vertical
 * mirror if it is improper: `m_z = m_y · C₂x`. The plane passes through the
 * centre of the final structure; a vertical mirror is drawn where it is.
 *
 * Returns `{proper, mirror: {n, q} | null, T}`, with T the lattice
 * translation added: the end point of x is `L x + t + T`. T is chosen so
 * that the structure (centre `c`) ends nearest `home` in the plane.
 */
export function plan(m, vectors, c, home = c) {
  const L = linear(m);
  const t0 = translation(m);
  let best = null;
  if (det3(L) > 0) {
    for (const T of shifts(vectors)) {
      const proper = properMotion(L, add(t0, T), c);
      const key = better(proper, best, c, add(add(mulMV(L, c), t0), T), home);
      if (key) best = { key, proper, mirror: null, T };
    }
    return best;
  }
  // The mirror: L itself if it keeps z (a vertical mirror), or the vertical
  // plane containing `a` if L turns the stack over.
  const n = L[2][2] > 0
    ? rotationOf(L.map((row) => row.map((v) => -v))).u
    : normalize(cross([0, 0, 1], vectors[0]));
  const M = lin(I3, outer(n, n), -2);
  const R = mulMM(M, L);
  const vertical = L[2][2] > 0;
  for (const T of shifts(vectors)) {
    // A vertical mirror is drawn where it is (then only a glide is left
    // before it); after turning the stack over, through the final centre.
    const t = add(t0, T);
    const q = vertical
      ? add(c, scale(n, dot(t, n) / 2 - dot(c, n)))
      : add(mulMV(L, c), t);
    const t1 = add(mulMV(M, add(t0, T)), mulMV(lin(I3, M, -1), q));
    const proper = properMotion(R, t1, c);
    // Least glide, then the plane nearest the structure.
    const key = better(vertical ? { tau: proper.tau, p: q } : proper, best, c, add(mulMV(L, c), t), home);
    if (key) best = { key, proper, mirror: { n, q }, T };
  }
  return best;
}

/** Where `x` ends under the plan. */
export function endpoint(pl, x) {
  const y = along(pl.proper, x, 1);
  return pl.mirror ? reflect(pl.mirror, y) : y;
}

/** The linear part A(s) of the path, from I (s = 0) to L (s = 1). */
export function pathLinear(d, s) {
  switch (d.kind) {
    case 'identity':
      return I3;
    case 'rotation':
      return rot(d.u, s * d.theta);
    case 'mirror':
      return lin(I3, outer(d.n, d.n), -2 * s);
    default: {
      // L = −R(u, θ) = R(u, θ + π) · (I − 2 u uᵀ): turn, then go through.
      let a = d.theta + Math.PI;
      if (a > Math.PI) a -= 2 * Math.PI;
      return mulMM(rot(d.u, s * a), lin(I3, outer(d.u, d.u), -2 * s));
    }
  }
}

/** The point `x` moved by the fraction `s` of the motion `d`. */
export function along(d, x, s, A = pathLinear(d, s)) {
  return add(add(d.p, scale(d.tau, s)), mulMV(A, sub(x, d.p)));
}

const deg = (r) => Math.round((r * 180) / Math.PI);

function dirName(v) {
  const names = [
    [[1, 0, 0], 'x'],
    [[0, 1, 0], 'y'],
    [[0, 0, 1], 'z'],
  ];
  for (const [e, name] of names) {
    const k = dot(v, e);
    if (Math.abs(Math.abs(k) - 1) < 1e-6) return (k < 0 ? '−' : '') + name;
  }
  return '(' + v.map((x) => x.toFixed(2)).join(', ') + ')';
}

const small = (v) => norm(v) < 1e-6;

const WORDS = {
  es: {
    identity: 'identidad',
    translation: (v) => `traslación (${v}) Å`,
    turn: (a, ax) => `giro de ${a}° alrededor de ${ax}`,
    screw: (l) => `, helicoidal (${l} Å)`,
    mirror: (n) => `reflexión en el plano ⊥ ${n}`,
    glide: (l) => `, con deslizamiento de ${l} Å`,
    inversion: 'inversión en un punto',
    rotoinversion: (a, ax) => `rotoinversión: giro de ${a}° alrededor de ${ax} e inversión`,
    planeMirror: (n) => `espejo en el plano ⊥ ${n}`,
    then: (a, b) => `${a}, luego ${b}`,
  },
  en: {
    identity: 'identity',
    translation: (v) => `translation (${v}) Å`,
    turn: (a, ax) => `turn of ${a}° about ${ax}`,
    screw: (l) => `, screw (${l} Å)`,
    mirror: (n) => `reflection in the plane ⊥ ${n}`,
    glide: (l) => `, with a glide of ${l} Å`,
    inversion: 'inversion through a point',
    rotoinversion: (a, ax) => `rotoinversion: turn of ${a}° about ${ax} and inversion`,
    planeMirror: (n) => `mirror in the plane ⊥ ${n}`,
    then: (a, b) => `${a}, then ${b}`,
  },
};

/** How the plan shows the motion (`lang`: "es" or "en"). */
export function describePlan(pl, lang = 'es') {
  const w = WORDS[lang] || WORDS.es;
  const d = pl.proper;
  const still = d.kind === 'identity' && small(d.tau);
  if (!pl.mirror) return describe(d, lang);
  const mirror = w.planeMirror(dirName(pl.mirror.n));
  return still ? mirror : w.then(describe(d, lang), mirror);
}

/** A short description of the motion (`lang`: "es" or "en"). */
export function describe(d, lang = 'es') {
  const w = WORDS[lang] || WORDS.es;
  switch (d.kind) {
    case 'identity':
      return small(d.tau) ? w.identity : w.translation(d.tau.map((x) => x.toFixed(2)).join(', '));
    case 'rotation':
      return w.turn(deg(d.theta), dirName(d.u)) + (small(d.tau) ? '' : w.screw(norm(d.tau).toFixed(2)));
    case 'mirror':
      return w.mirror(dirName(d.n)) + (small(d.tau) ? '' : w.glide(norm(d.tau).toFixed(2)));
    case 'inversion':
      return w.inversion;
    default:
      return w.rotoinversion(deg(d.theta), dirName(d.u));
  }
}

/**
 * How the atoms slide into the mirror image, without fading and without
 * flattening: a vertical mirror keeps heights, so each atom (at `mids[i]`,
 * of species `species[i]`) moves in the plane to an occupied position of
 * the image, the nearest one free. `member` are the atoms of the image in
 * the cell (`{species, cart}`); their lattice translates are the occupied
 * positions. Returns, for each atom, `{k, y}`: the atom `member[k]` it
 * becomes and where (Å), every position used once; or null.
 */
export function slide(mids, species, member, vectors) {
  const [a, b] = vectors;
  const det = a[0] * b[1] - a[1] * b[0];
  // Atoms move among atoms of their species at their height: one group each.
  const groups = new Map();
  mids.forEach((x, i) => {
    const g = `${species[i]} ${Math.round(x[2] * 1e3)}`;
    if (!groups.has(g)) groups.set(g, []);
    groups.get(g).push(i);
  });
  const out = new Array(mids.length).fill(null);
  for (const rows of groups.values()) {
    // The occupied positions near each atom: images of the atoms of the image.
    const cols = new Map();
    for (const i of rows) {
      const x = mids[i];
      member.forEach((at, k) => {
        if (at.species !== species[i] || Math.abs(at.cart[2] - x[2]) > 1e-3) return;
        const v = sub(x, at.cart);
        const fi = Math.round((v[0] * b[1] - v[1] * b[0]) / det);
        const fj = Math.round((a[0] * v[1] - a[1] * v[0]) / det);
        for (let di = -2; di <= 2; di++) {
          for (let dj = -2; dj <= 2; dj++) {
            const key = `${k} ${fi + di} ${fj + dj}`;
            if (!cols.has(key)) cols.set(key, { k, y: add(at.cart, add(scale(a, fi + di), scale(b, fj + dj))) });
          }
        }
      });
    }
    const places = [...cols.values()];
    if (places.length < rows.length) return null;
    const cost = rows.map((i) => places.map((p) => {
      const d = sub(p.y, mids[i]);
      return dot(d, d);
    }));
    const pick = assign(cost);
    rows.forEach((i, r) => (out[i] = places[pick[r]]));
  }
  return out;
}

// The assignment of rows to distinct columns (rows ≤ columns) with the least
// total cost (Hungarian method, O(n² m)).
function assign(cost) {
  const n = cost.length, m = cost[0].length;
  const u = new Array(n + 1).fill(0), v = new Array(m + 1).fill(0);
  const p = new Array(m + 1).fill(0), way = new Array(m + 1).fill(0);
  for (let i = 1; i <= n; i++) {
    p[0] = i;
    let j0 = 0;
    const minv = new Array(m + 1).fill(Infinity), used = new Array(m + 1).fill(false);
    do {
      used[j0] = true;
      const i0 = p[j0];
      let delta = Infinity, j1 = 0;
      for (let j = 1; j <= m; j++) {
        if (used[j]) continue;
        const cur = cost[i0 - 1][j - 1] - u[i0] - v[j];
        if (cur < minv[j]) {
          minv[j] = cur;
          way[j] = j0;
        }
        if (minv[j] < delta) {
          delta = minv[j];
          j1 = j;
        }
      }
      for (let j = 0; j <= m; j++) {
        if (used[j]) {
          u[p[j]] += delta;
          v[j] -= delta;
        } else minv[j] -= delta;
      }
      j0 = j1;
    } while (p[j0] !== 0);
    do {
      const j1 = way[j0];
      p[j0] = p[j1];
      j0 = j1;
    } while (j0);
  }
  const rowOf = new Array(n);
  for (let j = 1; j <= m; j++) if (p[j]) rowOf[p[j] - 1] = j - 1;
  return rowOf;
}

/**
 * The mirror shown layer by layer, each layer rigid: it slides (and perhaps
 * turns about z) in its plane onto its place in the image, so its bonds
 * neither stretch nor break. A layer can do this when it has a vertical
 * mirror or glide of its own, as the layers of every instance do.
 *
 * `mids[i]` are the atoms before the mirror, `species[i]`, `layers[i]`;
 * `member` the atoms of the image in the cell (`{species, cart}`); `angles`
 * the turns about z allowed (those of the lattice); `home`, where layers
 * should end (in the plane), if anywhere. Returns
 * `{targets: [{k, y}], moves: Map(layer → {c, theta, shift})}`, with the
 * path of an atom of layer l: `c + s·shift + R_z(s·theta)(x − c)`; or null.
 */
export function layerSlides(mids, species, layers, member, vectors, angles, home = null) {
  const [a, b] = vectors;
  const det = a[0] * b[1] - a[1] * b[0];
  const inPlane = (v) => [(v[0] * b[1] - v[1] * b[0]) / det, (a[0] * v[1] - a[1] * v[0]) / det];
  const r = (x) => ((Math.round(x * 1e4) % 1e4) + 1e4) % 1e4;
  const keyOf = (sp, y, frac) => `${sp} ${r(frac[0])} ${r(frac[1])} ${Math.round(y[2] * 1e3)}`;
  const index = new Map();
  member.forEach((at, k) => {
    const f = inPlane(at.cart);
    index.set(keyOf(at.species, at.cart, f), k);
  });
  const byLayer = new Map();
  mids.forEach((_, i) => {
    if (!byLayer.has(layers[i])) byLayer.set(layers[i], []);
    byLayer.get(layers[i]).push(i);
  });
  const targets = new Array(mids.length);
  const moves = new Map();
  for (const [l, idx] of byLayer) {
    const c = centroid(idx.map((i) => mids[i]));
    let best = null;
    for (const theta of angles) {
      const R = rot([0, 0, 1], theta);
      const turned = idx.map((i) => add(c, mulMV(R, sub(mids[i], c))));
      // Translations that put the first atom on a place of its species.
      const x0 = turned[0];
      for (const at of member) {
        if (at.species !== species[idx[0]] || Math.abs(at.cart[2] - x0[2]) > 1e-3) continue;
        const f = inPlane(sub(x0, at.cart));
        for (let di = -1; di <= 1; di++) {
          for (let dj = -1; dj <= 1; dj++) {
            const y0 = add(at.cart, add(scale(a, Math.round(f[0]) + di), scale(b, Math.round(f[1]) + dj)));
            const shift = sub(y0, x0);
            const ks = [];
            let ok = true, cost = 0;
            for (let n = 0; n < idx.length && ok; n++) {
              const y = add(turned[n], shift);
              const k = index.get(keyOf(species[idx[n]], y, inPlane(y)));
              if (k === undefined) ok = false;
              else {
                ks.push({ k, y });
                cost = Math.max(cost, norm(sub(y, mids[idx[n]])));
              }
            }
            if (!ok) continue;
            cost += 0.8 * Math.abs(theta); // a slide reads better than a turn
            // A layer ends nearest home, so that layers stay together and in
            // place however many mirrors are applied.
            if (home) cost += 2 * flat(add(c, shift), home);
            if (!best || cost < best.cost - 1e-9) best = { cost, theta, shift, ks };
          }
        }
      }
    }
    if (!best) return null;
    idx.forEach((i, n) => (targets[i] = best.ks[n]));
    moves.set(l, { c, theta: best.theta, shift: best.shift });
  }
  return { targets, moves };
}

/** Where an atom of a layer is at the fraction `s` of its slide. */
export function layerAlong(move, x, s) {
  return add(add(move.c, scale(move.shift, s)), mulMV(rot([0, 0, 1], s * move.theta), sub(x, move.c)));
}

/** The turns about z of a lattice: hexagonal, square or rectangular. */
export function latticeTurns(lattice) {
  const deg = { hexagonal: [0, 60, -60, 120, -120, 180], square: [0, 90, -90, 180] }[lattice] || [0, 180];
  return deg.map((d) => (d * Math.PI) / 180);
}
