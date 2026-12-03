// The path of each element ends where the file says: on the member g · c,
// up to lattice translations in the plane. Run: node --test viewer/test
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

import {
  affine, along, centroid, decompose, det3, inv3, mulMV, norm, sub, pathLinear, describe,
  plan, endpoint, describePlan, slide, layerSlides, layerAlong, latticeTurns,
} from '../motion.js';

const here = dirname(fileURLToPath(import.meta.url));
const dir = join(here, '..', 'examples');
const files = readdirSync(dir).filter((f) => f.endsWith('.sandwich'));

function fracOf(vectors) {
  // x = Vᵀ f, so f = (Vᵀ)⁻¹ x.
  const Vt = [0, 1, 2].map((i) => [0, 1, 2].map((j) => vectors[j][i]));
  const W = inv3(Vt);
  return (x) => mulMV(W, x);
}

function key(species, fracs) {
  const r = (x, wrap) => {
    const y = wrap ? x - Math.floor(x) : x;
    const k = Math.round(y * 1e5);
    return wrap && k === 1e5 ? 0 : k;
  };
  return fracs.map((f, i) => `${species[i]} ${r(f[0], true)} ${r(f[1], true)} ${r(f[2], false)}`).sort();
}

test('there are examples', () => assert.ok(files.length >= 3));

for (const file of files) {
  test(`${file}: every path ends on g · c`, () => {
    const doc = JSON.parse(readFileSync(join(dir, file), 'utf8'));
    const vectors = doc.cell.vectors;
    const toFrac = fracOf(vectors);
    const given = doc.members[doc.material.given];
    const xs = given.atoms.map((a) => a.cart);
    const species = given.atoms.map((a) => a.species);
    const c = centroid(xs);
    doc.members.forEach((m) => {
      const target = key(m.atoms.map((a) => a.species), m.atoms.map((a) => a.frac));
      for (const gi of m.elements) {
        const el = doc.group.elements[gi];
        const d = decompose(el.cart, vectors, c);
        assert.ok(describe(d).length > 0);
        // s = 0 is the identity.
        xs.forEach((x) => assert.ok(norm(sub(along(d, x, 0), x)) < 1e-9));
        // s = 1 is the map of the file plus a lattice translation T.
        const ends = xs.map((x) => along(d, x, 1));
        ends.forEach((y, i) => {
          const want = affine(el.cart, xs[i]).map((v, k) => v + d.T[k]);
          assert.ok(norm(sub(y, want)) < 1e-6, `${el.label}: ${y} vs ${want}`);
        });
        assert.deepEqual(key(species, ends.map(toFrac)), target, `${el.label} → ${m.chain}`);
        // A proper motion is rigid all along.
        if (det3(d.L) > 0) {
          const mid = xs.map((x) => along(d, x, 0.37));
          for (let i = 1; i < xs.length; i++) {
            const before = norm(sub(xs[i], xs[0]));
            const after = norm(sub(mid[i], mid[0]));
            assert.ok(Math.abs(before - after) < 1e-6);
          }
        }
        // The plan shown: a rigid motion, then perhaps a vertical mirror.
        const pl = plan(el.cart, vectors, c);
        assert.ok(det3(pl.proper.L) > 0);
        if (pl.mirror) assert.ok(Math.abs(pl.mirror.n[2]) < 1e-9, 'the mirror is vertical');
        assert.ok(describePlan(pl).length > 0);
        const shown = xs.map((x) => endpoint(pl, x));
        shown.forEach((y, i) => {
          const want = affine(el.cart, xs[i]).map((v, k) => v + pl.T[k]);
          assert.ok(norm(sub(y, want)) < 1e-6, `${el.label} (plan): ${y} vs ${want}`);
        });
        assert.deepEqual(key(species, shown.map(toFrac)), target, `${el.label} (plan) → ${m.chain}`);
        // The proper part is rigid all along.
        const mid2 = xs.map((x) => along(pl.proper, x, 0.61));
        for (let i = 1; i < xs.length; i++) {
          assert.ok(Math.abs(norm(sub(xs[i], xs[0])) - norm(sub(mid2[i], mid2[0]))) < 1e-6);
        }
        // A(1) is L.
        pathLinear(d, 1).forEach((r, i) =>
          r.forEach((v, j) => assert.ok(Math.abs(v - d.L[i][j]) < 1e-9)),
        );
      }
    });
  });
}

test('symmetry elements are found where they are', () => {
  const doc = JSON.parse(readFileSync(join(dir, 'MoS2_1H_chiral_bilayer.sandwich'), 'utf8'));
  const given = doc.members[doc.material.given];
  const c = centroid(given.atoms.map((a) => a.cart));
  const v = doc.group.elements.find((e) => e.label === 'v');
  const d = decompose(v.cart, doc.cell.vectors, c);
  assert.equal(d.kind, 'mirror');
  // Turning the stack over: the mirror is the middle of the cell.
  assert.ok(Math.abs(d.p[2] - doc.cell.c / 2) < 1e-6);
  assert.ok(norm(d.tau) < 1e-9);
});

test('turning the stack over is a turn about an axis in the plane', () => {
  const doc = JSON.parse(readFileSync(join(dir, 'MoS2_1H_chiral_bilayer.sandwich'), 'utf8'));
  const c = centroid(doc.members[doc.material.given].atoms.map((a) => a.cart));
  const v = doc.group.elements.find((e) => e.label === 'v');
  const pl = plan(v.cart, doc.cell.vectors, c);
  assert.equal(pl.proper.kind, 'rotation');
  assert.ok(Math.abs(pl.proper.theta - Math.PI) < 1e-9);
  assert.ok(Math.abs(pl.proper.u[2]) < 1e-9, 'axis in the plane');
  assert.ok(pl.mirror, 'then a vertical mirror');
});

test('a mirror is shown as atoms sliding in the plane, by short steps', () => {
  let longest = 0;
  for (const file of files) {
    const doc = JSON.parse(readFileSync(join(dir, file), 'utf8'));
    const [a, b] = doc.cell.vectors;
    const given = doc.members[doc.material.given];
    // A 3 × 3 patch, as the viewer shows it.
    const xs = [], species = [];
    for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) {
      for (const at of given.atoms) {
        xs.push(at.cart.map((v, r) => v + i * a[r] + j * b[r]));
        species.push(at.species);
      }
    }
    const c = centroid(xs);
    const toFrac = fracOf(doc.cell.vectors);
    for (const m of doc.members) {
      const el = doc.group.elements[m.elements[0]];
      const pl = plan(el.cart, doc.cell.vectors, c);
      if (!pl.mirror) continue;
      const mids = xs.map((x) => along(pl.proper, x, 1));
      const s = slide(mids, species, m.atoms, doc.cell.vectors);
      assert.ok(s, `${file} ${el.label}: every atom finds a place`);
      // The places are atoms of the image, each once, at the same height.
      assert.equal(new Set(s.map((t) => t.y.map((v) => v.toFixed(4)).join())).size, xs.length);
      s.forEach((t, i) => {
        assert.ok(Math.abs(t.y[2] - mids[i][2]) < 1e-6);
        const f = toFrac(t.y), g = m.atoms[t.k].frac;
        [0, 1].forEach((r) => assert.ok(Math.abs((f[r] - g[r]) - Math.round(f[r] - g[r])) < 1e-6));
        longest = Math.max(longest, norm(sub(t.y, mids[i])) / norm(a));
      });
    }
  }
  // No atom crosses more than about one cell.
  assert.ok(longest < 1.0, `longest slide ${longest.toFixed(2)} a`);
  console.log(`# longest slide: ${longest.toFixed(2)} a`);
});

test('a mirror is shown as rigid layers sliding into the image', () => {
  let longest = 0, turns = 0, total = 0;
  for (const file of files) {
    const doc = JSON.parse(readFileSync(join(dir, file), 'utf8'));
    const [a, b] = doc.cell.vectors;
    const given = doc.members[doc.material.given];
    const xs = [], species = [], layers = [];
    for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) {
      for (const at of given.atoms) {
        xs.push(at.cart.map((v, r) => v + i * a[r] + j * b[r]));
        species.push(at.species);
        layers.push(at.layer);
      }
    }
    const c = centroid(xs);
    const toFrac = fracOf(doc.cell.vectors);
    for (const m of doc.members) {
      for (const gi of m.elements) {
        const el = doc.group.elements[gi];
        const pl = plan(el.cart, doc.cell.vectors, c);
        if (!pl.mirror) continue;
        total++;
        const mids = xs.map((x) => along(pl.proper, x, 1));
        const ls = layerSlides(mids, species, layers, m.atoms, doc.cell.vectors, latticeTurns(doc.cell.lattice));
        assert.ok(ls, `${file} ${el.label}: every layer slides rigidly`);
        // Rigid: the path keeps distances inside a layer, and ends on the targets.
        xs.forEach((_, i) => {
          const mv = ls.moves.get(layers[i]);
          assert.ok(norm(sub(layerAlong(mv, mids[i], 1), ls.targets[i].y)) < 1e-6);
          for (const j of [0, 5, 11]) {
            if (j >= xs.length || layers[j] !== layers[i]) continue;
            const d0 = norm(sub(mids[i], mids[j]));
            const d1 = norm(sub(layerAlong(mv, mids[i], 0.4), layerAlong(mv, mids[j], 0.4)));
            assert.ok(Math.abs(d0 - d1) < 1e-6);
          }
        });
        // The targets are atoms of the image, each once.
        assert.equal(new Set(ls.targets.map((t) => t.y.map((v) => v.toFixed(4)).join())).size, xs.length);
        ls.targets.forEach((t, i) => {
          const f = toFrac(t.y), g = m.atoms[t.k].frac;
          [0, 1].forEach((r) => assert.ok(Math.abs((f[r] - g[r]) - Math.round(f[r] - g[r])) < 1e-6));
          assert.ok(Math.abs(t.y[2] - mids[i][2]) < 1e-6);
          longest = Math.max(longest, norm(sub(t.y, mids[i])) / norm(a));
        });
        for (const mv of ls.moves.values()) if (Math.abs(mv.theta) > 1e-9) turns++;
      }
    }
  }
  console.log(`# ${total} mirrors; longest step ${longest.toFixed(2)} a; layers turned: ${turns}`);
});
