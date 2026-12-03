// The trail: which elements were applied, from which chain, and their
// product. Pure (it reads only the multiplication table and the members), so
// that it can be tested without a browser.
//
// Elements are indices into `group.elements`; `mul[g][h]` is g·h, and the
// action is a left action: applying g to h·c gives (g·h)·c. `memberOf[x]` is
// the member x·given. The trail starts at a chain c₀ = h0·given; after the
// steps g1, …, gm the chain shown is acc·c₀ with acc = gm ⋯ g1.

export const identityOf = (mul) => mul.findIndex((row) => row.every((v, j) => v === j));

/** The order of g: the least m ≥ 1 with g^m = e. */
export function orderOf(mul, g) {
  const e = identityOf(mul);
  let x = g, m = 1;
  while (x !== e) {
    x = mul[g][x];
    m++;
  }
  return m;
}

/**
 * The chains reached by the powers of g from the chain h·given:
 * `members[j]` is g^j·(h·given), j = 0 … order−1. `period` is the least
 * p ≥ 1 with g^p·c = c (it divides the order): g^p fixes the chain, and only
 * g^order is the identity.
 */
export function powers(mul, memberOf, g, h) {
  const order = orderOf(mul, g);
  const members = [];
  let x = h;
  for (let j = 0; j < order; j++) {
    members.push(memberOf[x]);
    x = mul[g][x];
  }
  const p = members.findIndex((k, j) => j > 0 && k === members[0]);
  return { order, members, period: p > 0 ? p : order };
}

/** A trail starting at the chain h0·given (the member `start`). */
export function startTrail(mul, h0, start) {
  return { start, h0, acc: identityOf(mul), steps: [] };
}

/** Records g, applied to the member `from`, which gave the member `to`. */
export function step(trail, mul, g, from, to) {
  trail.acc = mul[g][trail.acc];
  trail.steps.push({ g, from, to, acc: trail.acc });
}

/** Forgets the last step (after its inverse was applied). */
export function undoStep(trail, mul) {
  trail.steps.pop();
  const last = trail.steps[trail.steps.length - 1];
  trail.acc = last ? last.acc : identityOf(mul);
}

/** How many of the last steps are the same element (g, g, …, g = g^k). */
export function runOf(trail) {
  const s = trail.steps;
  if (!s.length) return 0;
  let k = 1;
  while (k < s.length && s[s.length - 1 - k].g === s[s.length - 1].g) k++;
  return k;
}

/** The element taking the given chain to the chain shown: acc·h0. */
export const placement = (trail, mul) => mul[trail.acc][trail.h0];

/**
 * The elements that take the start c₀ to the member k: x with
 * x·h0 ∈ members[k].elements, i.e. x = y·h0⁻¹. They form the coset
 * x·Stab(c₀).
 */
export function toMember(trail, mul, inverse, elementsOfK) {
  return elementsOfK.map((y) => mul[y][inverse[trail.h0]]).sort((a, b) => a - b);
}
