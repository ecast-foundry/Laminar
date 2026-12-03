// The trail agrees with the group: its product places the chain shown, the
// powers of an element cycle as the group says, and undoing restores it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import {
  identityOf, orderOf, placement, powers, runOf, startTrail, step, toMember, undoStep,
} from '../trail.js';

const dir = join(dirname(fileURLToPath(import.meta.url)), '..', 'examples');

function random(seed) {
  let s = seed;
  return () => ((s = (s * 1103515245 + 12345) % 2147483648) / 2147483648);
}

for (const file of readdirSync(dir).filter((f) => f.endsWith('.sandwich'))) {
  test(`${file}: the trail follows the group`, () => {
    const doc = JSON.parse(readFileSync(join(dir, file), 'utf8'));
    const { mul, elements } = doc.group;
    const inverse = elements.map((el) => el.inverse);
    const e = identityOf(mul);
    const memberOf = [];
    doc.members.forEach((m, k) => m.elements.forEach((g) => (memberOf[g] = k)));
    const rnd = random(7);
    const pick = () => Math.floor(rnd() * mul.length);

    // Start somewhere in the orbit, as "Start here" does.
    let h = pick();
    const trail = startTrail(mul, h, memberOf[h]);
    for (let i = 0; i < 40; i++) {
      const g = pick();
      const from = memberOf[h];
      h = mul[g][h];
      step(trail, mul, g, from, memberOf[h]);
      assert.equal(placement(trail, mul), h);
      // acc is the product of the steps, last on the left.
      const prod = trail.steps.reduce((x, s) => mul[s.g][x], e);
      assert.equal(trail.acc, prod);
      // Back at the start exactly when acc fixes the start.
      const back = memberOf[mul[trail.acc][trail.h0]] === trail.start;
      assert.equal(back, memberOf[h] === trail.start);
      // The elements from the start to member k take the start there.
      const k = memberOf[h];
      const xs = toMember(trail, mul, inverse, doc.members[k].elements);
      assert.ok(xs.includes(trail.acc));
      for (const x of xs) assert.equal(memberOf[mul[x][trail.h0]], k);
    }
    // Undoing all the way returns acc to e.
    while (trail.steps.length) {
      const last = trail.steps[trail.steps.length - 1];
      h = mul[inverse[last.g]][h];
      undoStep(trail, mul);
      assert.equal(placement(trail, mul), h);
    }
    assert.equal(trail.acc, e);

    for (let g = 0; g < mul.length; g++) {
      const m = orderOf(mul, g);
      assert.equal(m === 1, g === e);
      const p = powers(mul, memberOf, g, h);
      assert.equal(p.members.length, m);
      assert.equal(m % p.period, 0, 'the period divides the order');
      // g^period fixes the chain; no smaller power does.
      let x = h;
      for (let j = 1; j <= p.period; j++) {
        x = mul[g][x];
        assert.equal(memberOf[x] === memberOf[h], j === p.period);
      }
      // Applying g order times gives acc back unchanged.
      const t = startTrail(mul, h, memberOf[h]);
      for (let j = 0; j < m; j++) step(t, mul, g, 0, 0);
      assert.equal(t.acc, e);
      assert.equal(runOf(t), m);
    }
  });
}
