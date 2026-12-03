// However many elements are applied, the structure stays in its cell: each
// motion ends, among its lattice translates, nearest home; so does each
// layer in a mirror. This replays what the viewer does.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import {
  along, centroid, endpoint, inv3, latticeTurns, layerSlides, mulMV, norm, plan,
} from '../motion.js';

const dir = join(dirname(fileURLToPath(import.meta.url)), '..', 'examples');
const flat = (u, v) => Math.hypot(u[0] - v[0], u[1] - v[1]);

function random(seed) {
  let s = seed;
  return () => ((s = (s * 1103515245 + 12345) % 2147483648) / 2147483648);
}

for (const file of readdirSync(dir).filter((f) => f.endsWith('.sandwich'))) {
  test(`${file}: sixty motions do not carry the structure away`, () => {
    const doc = JSON.parse(readFileSync(join(dir, file), 'utf8'));
    const vectors = doc.cell.vectors;
    const [a, b] = vectors;
    const W = inv3([0, 1, 2].map((i) => [0, 1, 2].map((j) => vectors[j][i])));
    const r = (x) => ((Math.round(x * 1e4) % 1e4) + 1e4) % 1e4;
    const keyOf = (sp, y) => {
      const f = mulMV(W, y);
      return `${sp} ${r(f[0])} ${r(f[1])} ${Math.round(f[2] * 1e4)}`;
    };
    const memberOf = [];
    doc.members.forEach((m, k) => m.elements.forEach((g) => (memberOf[g] = k)));
    let current = doc.material.given;
    let h = doc.group.mul.findIndex((row) => row.every((v, j) => v === j));
    let atoms = [];
    for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) {
      for (const at of doc.members[current].atoms) {
        atoms.push({ x: at.cart.map((v, k) => v + i * a[k] + j * b[k]), species: at.species, layer: at.layer });
      }
    }
    const home = centroid(atoms.map((t) => t.x));
    const rand = random(file.length * 7919);
    let worst = 0;
    for (let step = 0; step < 60; step++) {
      const g = Math.floor(rand() * doc.group.order);
      const newH = doc.group.mul[g][h];
      const target = memberOf[newH];
      const image = doc.members[target].atoms;
      const c = centroid(atoms.map((t) => t.x));
      const pl = plan(doc.group.elements[g].cart, vectors, c, home);
      let next;
      if (pl.mirror) {
        const mids = atoms.map((t) => along(pl.proper, t.x, 1));
        const ls = layerSlides(mids, atoms.map((t) => t.species), atoms.map((t) => t.layer), image,
          vectors, latticeTurns(doc.cell.lattice), home);
        assert.ok(ls);
        next = ls.targets.map((t) => ({ x: t.y, species: image[t.k].species, layer: image[t.k].layer }));
      } else {
        const index = new Map(image.map((at) => [keyOf(at.species, at.cart), at]));
        next = atoms.map((t) => {
          const y = endpoint(pl, t.x);
          const at = index.get(keyOf(t.species, y));
          assert.ok(at, 'lands on the image');
          return { x: y, species: at.species, layer: at.layer };
        });
      }
      atoms = next;
      current = target;
      h = newH;
      worst = Math.max(worst, flat(centroid(atoms.map((t) => t.x)), home) / norm(a));
      for (let l = 0; l < doc.material.n; l++) {
        const xs = atoms.filter((t) => t.layer === l).map((t) => t.x);
        assert.ok(flat(centroid(xs), home) < norm(a), `layer ${l} stays home (step ${step})`);
      }
    }
    assert.ok(worst < 1, `the structure stays within a cell of home (${worst.toFixed(2)} a)`);
  });
}
