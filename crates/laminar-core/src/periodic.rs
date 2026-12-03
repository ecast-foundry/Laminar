//! Periodic chains: polytypes.
//!
//! Strata: `Framework/AdjacencyPeriodic.lean` (`PeriodicChain`: maps
//! `ℤ/k → rows`; a group `Γ` moves the positions through `ρ : Γ → D_k`;
//! `chainsP`), `Framework/PeriodicWalks.lean` (rotations as twisted blocks,
//! reflections cut open), `Instances/ClosePacked/Polytypes.lean`
//! (`cpPoly`, `polarPoly`, `genPoly`).
//!
//! A periodic chain of period `k` is a list of `k` rows, repeated forever;
//! with an adjacency rule, the last row lies under the first one of the
//! next period. Its group is built from the group `G` of the spec:
//!
//! - **turning over allowed** (Barlow): the pairs `(d, g)` of `D_k × G` with
//!   `d` a reflection exactly when `g` reverses the layers (`ε`): a fibre
//!   product of order `k |G|` (for close packing, `D_k × S₃`, `12k`);
//! - **polar layers** (ZnS type): the pairs `(d, g)` with `d` a rotation
//!   and `g ∈ G⁺`, order `k |G⁺|` (for close packing `ℤ/k × S₃`, `6k`).
//!
//! The action is `((d, g) · c)[d(i)] = g · c[i]`.

use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, Zero};

use crate::adjacency::Adjacency;
use crate::group::{Dihedral, Elt, FiniteGroup};
use crate::row_system::{RowChain, RowSystem};
use crate::spec::Spec;

/// Which symmetries of the period are allowed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PeriodGroup {
    /// `D_k`: rotations, and reflections (turning the stack over).
    Dihedral,
    /// `ℤ/k`: rotations only (polar layers that cannot be turned over).
    Cyclic,
}

/// The group of the periodic chains of period `k` over a row system.
pub struct PeriodicSystem<'a, S: Spec> {
    rs: &'a RowSystem<S>,
    k: usize,
    kind: PeriodGroup,
    group: FiniteGroup,
    /// For each element: `d`, and `g` as an element of the spec's group.
    parts: Vec<(Dihedral, Elt)>,
}

impl<'a, S: Spec> PeriodicSystem<'a, S> {
    /// The group of period `k ≥ 1`.
    pub fn new(rs: &'a RowSystem<S>, k: usize, kind: PeriodGroup) -> Self {
        assert!(k >= 1, "a period has at least one layer");
        let g = rs.group();
        let mut parts = Vec::new();
        for d in Dihedral::all(k) {
            for x in g.elements() {
                let ok = match kind {
                    PeriodGroup::Dihedral => d.is_reflection() == rs.flips(x),
                    PeriodGroup::Cyclic => !d.is_reflection() && !rs.flips(x),
                };
                if ok {
                    parts.push((d, x));
                }
            }
        }
        let group = FiniteGroup::from_elements(
            parts.clone(),
            |a, b| (a.0.mul(b.0, k), g.mul(a.1, b.1)),
            |a| format!("{}·{}", a.0.label(), g.label(a.1)),
        )
        .expect("a fibre product of groups is a group");
        PeriodicSystem {
            rs,
            k,
            kind,
            group,
            parts,
        }
    }

    /// An element as a pair: `d ∈ D_k` on the positions, and the element
    /// of the spec's group on the rows.
    pub fn part(&self, h: Elt) -> (Dihedral, Elt) {
        self.parts[h.index()]
    }

    /// The period `k`.
    pub fn k(&self) -> usize {
        self.k
    }

    /// `Dihedral` or `Cyclic`.
    pub fn kind(&self) -> PeriodGroup {
        self.kind
    }

    /// The group of the period.
    pub fn group(&self) -> &FiniteGroup {
        &self.group
    }

    /// The row system.
    pub fn row_system(&self) -> &RowSystem<S> {
        self.rs
    }

    /// `h · c`.
    pub fn act(&self, h: Elt, c: &[u16]) -> RowChain {
        let (d, g) = self.parts[h.index()];
        let mut out = vec![0u16; self.k];
        for (i, &w) in c.iter().enumerate() {
            out[d.act(i, self.k)] = self.rs.act(g, w);
        }
        out
    }

    /// κ: the least periodic chain of the orbit.
    pub fn kappa(&self, c: &[u16]) -> RowChain {
        self.group
            .elements()
            .map(|h| self.act(h, c))
            .min()
            .expect("non-empty group")
    }

    /// Whether `c` is canonical.
    pub fn is_canonical(&self, c: &[u16]) -> bool {
        self.group
            .elements()
            .skip(1)
            .all(|h| self.act(h, c).as_slice() >= c)
    }

    /// Whether `c` satisfies the rule all around the period.
    pub fn accepts(&self, rule: &Adjacency, c: &[u16]) -> bool {
        (0..self.k).all(|i| rule.allows(c[i], c[(i + 1) % self.k]))
    }

    /// `|Fix(h)|` on the periodic chains (with the rule, if any).
    pub fn fixed_count(&self, rule: Option<&Adjacency>, h: Elt) -> BigUint {
        let (d, g) = self.parts[h.index()];
        match rule {
            None => self.fixed_free(d, g),
            Some(rule) => match d {
                Dihedral::R(s) => self.fixed_rotation(rule, s, g),
                Dihedral::Sr(i) => self.fixed_reflection(rule, (self.k - i % self.k) % self.k, g),
            },
        }
    }

    /// Without a rule: a product over the cycles of `d` on the positions.
    fn fixed_free(&self, d: Dihedral, g: Elt) -> BigUint {
        let k = self.k;
        let grp = self.rs.group();
        let mut seen = vec![false; k];
        let mut out = BigUint::one();
        for start in 0..k {
            if seen[start] {
                continue;
            }
            let mut len = 0;
            let mut i = start;
            while !seen[i] {
                seen[i] = true;
                i = d.act(i, k);
                len += 1;
            }
            out *= BigUint::from(self.rs.fixed_rows(grp.pow(g, len)));
        }
        out
    }

    /// Rotation by `s` (twisted blocks): with `c = gcd(k, s)`, `L = k / c`,
    /// the chain is a block `x_0 … x_{c−1}` of rows fixed by `g^L`, followed
    /// by its images under `τ = g^t`, `t·(s/c) ≡ 1 (mod L)`.
    fn fixed_rotation(&self, rule: &Adjacency, s: usize, g: Elt) -> BigUint {
        let k = self.k;
        let grp = self.rs.group();
        let c = k.gcd(&s);
        let l = k / c;
        let t = if l == 1 {
            0
        } else {
            let a = (s / c) % l;
            (1..l)
                .find(|&t| (t * a) % l == 1)
                .expect("s/c is invertible mod L")
        };
        let tau = grp.pow(g, t);
        let f = self.rs.fixed_row_list(grp.pow(g, l));
        let mut total = BigUint::zero();
        for &x0 in &f {
            let mut v: Vec<BigUint> = f
                .iter()
                .map(|&y| {
                    if y == x0 {
                        BigUint::one()
                    } else {
                        BigUint::zero()
                    }
                })
                .collect();
            for _ in 1..c {
                v = f
                    .iter()
                    .map(|&y| {
                        f.iter()
                            .zip(&v)
                            .filter(|(&x, _)| rule.allows(x, y))
                            .fold(BigUint::zero(), |acc, (_, vx)| acc + vx)
                    })
                    .collect();
            }
            let tx0 = self.rs.act(tau, x0);
            for (&y, vy) in f.iter().zip(&v) {
                if rule.allows(y, tx0) {
                    total += vy;
                }
            }
        }
        total
    }

    /// Reflection `i ↦ s − i` (cut open): the chain is determined by a path
    /// from one axis of the reflection to the other.
    fn fixed_reflection(&self, rule: &Adjacency, s: usize, g: Elt) -> BigUint {
        let k = self.k;
        let rs = self.rs;
        let g2 = rs.group().mul(g, g);
        let fix_g = rs.fixed_row_list(g);
        let fix_g2 = rs.fixed_row_list(g2);
        // The path, its first position's set, and the end conditions.
        // `start_edge`: an axis through the edge before the first position.
        // `end_edge`: an axis through the edge after the last position.
        let (len, first_fixed, last_fixed, start_edge, end_edge) = if k % 2 == 1 {
            // One fixed position p; the other axis cuts an edge.
            ((k - 1) / 2 + 1, true, false, false, true)
        } else if s.is_multiple_of(2) {
            (k / 2 + 1, true, true, false, false)
        } else {
            (k / 2, false, false, true, true)
        };
        let set = |pos: usize| -> &Vec<u16> {
            if (pos == 0 && first_fixed) || (pos == len - 1 && last_fixed) {
                &fix_g
            } else {
                &fix_g2
            }
        };
        // Position 0 of the path.
        let first = set(0);
        let mut v: Vec<BigUint> = first
            .iter()
            .map(|&x| {
                if !start_edge || rule.allows(rs.act(g, x), x) {
                    BigUint::one()
                } else {
                    BigUint::zero()
                }
            })
            .collect();
        let mut prev = first;
        for pos in 1..len {
            let next = set(pos);
            v = next
                .iter()
                .map(|&y| {
                    prev.iter()
                        .zip(&v)
                        .filter(|(&x, _)| rule.allows(x, y))
                        .fold(BigUint::zero(), |acc, (_, vx)| acc + vx)
                })
                .collect();
            prev = next;
        }
        prev.iter()
            .zip(&v)
            .filter(|(&x, _)| !end_edge || rule.allows(x, rs.act(g, x)))
            .fold(BigUint::zero(), |acc, (_, vx)| acc + vx)
    }

    /// The Burnside sum `Σ_h |Fix(h)|`.
    pub fn burnside_sum(&self, rule: Option<&Adjacency>) -> BigUint {
        self.group
            .elements()
            .map(|h| self.fixed_count(rule, h))
            .sum()
    }

    /// **The number of polytypes** of period `k` (orbits of periodic
    /// chains), by Burnside.
    pub fn orbits(&self, rule: Option<&Adjacency>) -> BigUint {
        crate::counting::exact_div(self.burnside_sum(rule), self.group.order())
    }

    /// Calls `f` on every valid periodic chain of period `k`.
    pub fn for_each_chain<F: FnMut(&[u16])>(&self, rule: Option<&Adjacency>, mut f: F) {
        let q = self.rs.q() as u16;
        let mut c: Vec<u16> = Vec::with_capacity(self.k);
        fn go<F: FnMut(&[u16])>(
            c: &mut Vec<u16>,
            k: usize,
            q: u16,
            rule: Option<&Adjacency>,
            f: &mut F,
        ) {
            if c.len() == k {
                if rule.is_none_or(|a| a.allows(c[k - 1], c[0])) {
                    f(c);
                }
                return;
            }
            for w in 0..q {
                if let (Some(a), Some(&last)) = (rule, c.last()) {
                    if !a.allows(last, w) {
                        continue;
                    }
                }
                c.push(w);
                go(c, k, q, rule, f);
                c.pop();
            }
        }
        go(&mut c, self.k, q, rule, &mut f);
    }

    /// **The polytypes** of period `k`, one canonical periodic chain each,
    /// sorted (by enumeration of all periodic chains).
    pub fn polytypes(&self, rule: Option<&Adjacency>) -> Vec<RowChain> {
        let mut out = Vec::new();
        self.for_each_chain(rule, |c| {
            if self.is_canonical(c) {
                out.push(c.to_vec());
            }
        });
        out.sort();
        out
    }
}

/// The minimal period of a periodic chain: the least `d ∣ k` such that `c`
/// is its first `d` rows repeated (Strata's `minimalPeriod`).
pub fn minimal_period(c: &[u16]) -> usize {
    let k = c.len();
    (1..=k)
        .find(|&d| k.is_multiple_of(d) && (d..k).all(|i| c[i] == c[i - d]))
        .unwrap_or(k)
}
