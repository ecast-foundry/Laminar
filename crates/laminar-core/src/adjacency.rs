//! Constraints between adjacent layers.
//!
//! Strata: `Framework/Adjacency.lean` (`RowSystem.chainsAdj`, `IsAdjInvariant`,
//! `burnside_adj`, `chainsNe`, `burnside_ne`), `Framework/Walks.lean`
//! (`card_chained`: chains are walks in the graph of the rule).
//!
//! A rule `A(x, y)` says which row `y` may lie directly on row `x`. It must
//! be invariant under `G`, so that `G` acts on the constrained chains:
//! `A(x, y) ⇒ A(g x, g y)` when `g` keeps the layers and
//! `A(x, y) ⇒ A(g y, g x)` when `g` reverses them. [`Adjacency::new`]
//! checks it.
//!
//! The number of constrained chains fixed by `g` is a number of walks
//! ([`fixed_count_adj`]):
//!
//! - `g` keeps the layers: walks of `n` rows in the graph of `A` restricted
//!   to the rows fixed by `g`;
//! - `g` reverses them: the lower half determines the chain
//!   (`c[n−1−i] = g c[i]`), its rows are fixed by `g²`, and the middle
//!   is a row fixed by `g` (odd `n`) or the junction `A(x, g x)` (even `n`).

use std::fmt;

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::group::Elt;
use crate::row_system::RowSystem;
use crate::spec::Spec;
use crate::subgroups::Subgroup;

/// A rule between adjacent rows, invariant under `G`.
#[derive(Clone, Debug)]
pub struct Adjacency {
    name: String,
    q: usize,
    allowed: Vec<bool>,
}

/// The rule is not invariant under `G`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NotInvariant {
    /// The element.
    pub g: String,
    /// The pair of rows, written.
    pub pair: (String, String),
}

impl fmt::Display for NotInvariant {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "the adjacency rule is not invariant: {} breaks the pair ({}, {})",
            self.g, self.pair.0, self.pair.1
        )
    }
}

impl std::error::Error for NotInvariant {}

impl Adjacency {
    /// The rule `allowed(x, y)` on the rows of `rs` (`y` lies on `x`),
    /// checked for invariance.
    pub fn new<S: Spec>(
        rs: &RowSystem<S>,
        name: impl Into<String>,
        allowed: impl Fn(u16, u16) -> bool,
    ) -> Result<Self, NotInvariant> {
        let q = rs.q();
        let mut table = vec![false; q * q];
        for x in 0..q as u16 {
            for y in 0..q as u16 {
                table[x as usize * q + y as usize] = allowed(x, y);
            }
        }
        let rule = Adjacency {
            name: name.into(),
            q,
            allowed: table,
        };
        for g in rs.group().elements() {
            for x in 0..q as u16 {
                for y in 0..q as u16 {
                    if !rule.allows(x, y) {
                        continue;
                    }
                    let (gx, gy) = (rs.act(g, x), rs.act(g, y));
                    let ok = if rs.flips(g) {
                        rule.allows(gy, gx)
                    } else {
                        rule.allows(gx, gy)
                    };
                    if !ok {
                        return Err(NotInvariant {
                            g: rs.group().label(g).to_string(),
                            pair: (
                                crate::row_system::write_row(rs.row(x)),
                                crate::row_system::write_row(rs.row(y)),
                            ),
                        });
                    }
                }
            }
        }
        Ok(rule)
    }

    /// **Adjacent rows differ** (Strata's `chainsNe`): two adjacent layers
    /// never have the same row (kinds are not compared: in a heterostack
    /// they are free).
    pub fn not_equal<S: Spec>(rs: &RowSystem<S>) -> Self {
        Self::new(rs, "adjacent rows differ", |x, y| rs.row(x) != rs.row(y))
            .expect("row equality is invariant")
    }

    /// The name of the rule.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Whether `y` may lie on `x`.
    #[inline]
    pub fn allows(&self, x: u16, y: u16) -> bool {
        self.allowed[x as usize * self.q + y as usize]
    }

    /// Whether every pair of adjacent rows of `c` is allowed.
    pub fn accepts(&self, c: &[u16]) -> bool {
        c.windows(2).all(|w| self.allows(w[0], w[1]))
    }
}

/// `v ↦ v M` restricted to `rows`: `out[y] = Σ_x v[x] A(x, y)`.
fn step(rule: &Adjacency, rows: &[u16], v: &[BigUint]) -> Vec<BigUint> {
    rows.iter()
        .map(|&y| {
            rows.iter()
                .zip(v)
                .filter(|(&x, _)| rule.allows(x, y))
                .fold(BigUint::zero(), |acc, (_, vx)| acc + vx)
        })
        .collect()
}

/// `|Fix(g)|` on the chains of `n` layers satisfying the rule (walks).
pub fn fixed_count_adj<S: Spec>(rs: &RowSystem<S>, rule: &Adjacency, g: Elt, n: usize) -> BigUint {
    if n == 0 {
        return BigUint::one();
    }
    let grp = rs.group();
    if !rs.flips(g) {
        let rows = rs.fixed_row_list(g);
        let mut v = vec![BigUint::one(); rows.len()];
        for _ in 1..n {
            v = step(rule, &rows, &v);
        }
        return v.into_iter().sum();
    }
    let g2 = grp.mul(g, g);
    let half = rs.fixed_row_list(g2);
    let mid = rs.fixed_row_list(g);
    let m = n / 2;
    if m == 0 {
        // One layer, fixed by g.
        return BigUint::from(mid.len());
    }
    // Walks x_0 … x_{m-1} in Fix(g²).
    let mut v = vec![BigUint::one(); half.len()];
    for _ in 1..m {
        v = step(rule, &half, &v);
    }
    if n.is_multiple_of(2) {
        // Junction: A(x_{m-1}, g x_{m-1}).
        half.iter()
            .zip(&v)
            .filter(|(&x, _)| rule.allows(x, rs.act(g, x)))
            .fold(BigUint::zero(), |acc, (_, vx)| acc + vx)
    } else {
        // Middle row y fixed by g, with A(x_{m-1}, y) and A(y, g x_{m-1}).
        let mut total = BigUint::zero();
        for (&x, vx) in half.iter().zip(&v) {
            let gx = rs.act(g, x);
            let k = mid
                .iter()
                .filter(|&&y| rule.allows(x, y) && rule.allows(y, gx))
                .count();
            total += vx * BigUint::from(k);
        }
        total
    }
}

/// **The mark `β(H)` with a rule**: the chains of `n` layers satisfying
/// the rule and fixed by every element of `H` (walks). With
/// `H₀ = H ∩ G⁺`, the rows of such a chain are fixed by `H₀`. If `H`
/// keeps the layers, these are the walks in `Fix(H)`. Otherwise take a
/// flip `g ∈ H`. The lower half is a walk in `Fix(H₀)` and determines the
/// upper one (`c[n−1−i] = g c[i]`). The middle row is fixed by all of `H`
/// (odd `n`), or the junction `A(x, g x)` holds (even `n`), as in
/// [`fixed_count_adj`]. With `H = ⟨g⟩` this is `|Fix(g)|`.
pub fn mark_adj<S: Spec>(rs: &RowSystem<S>, rule: &Adjacency, h: &Subgroup, n: usize) -> BigUint {
    if n == 0 {
        return BigUint::one();
    }
    let els = h.elements();
    let fixed_by = |ks: &[Elt]| -> Vec<u16> {
        (0..rs.q() as u16)
            .filter(|&i| ks.iter().all(|&g| rs.act(g, i) == i))
            .collect()
    };
    let keep: Vec<Elt> = els.iter().copied().filter(|&g| !rs.flips(g)).collect();
    let Some(&g) = els.iter().find(|&&g| rs.flips(g)) else {
        let rows = fixed_by(&els);
        let mut v = vec![BigUint::one(); rows.len()];
        for _ in 1..n {
            v = step(rule, &rows, &v);
        }
        return v.into_iter().sum();
    };
    let half = fixed_by(&keep);
    let mid = fixed_by(&els);
    let m = n / 2;
    if m == 0 {
        return BigUint::from(mid.len());
    }
    let mut v = vec![BigUint::one(); half.len()];
    for _ in 1..m {
        v = step(rule, &half, &v);
    }
    let mut total = BigUint::zero();
    for (&x, vx) in half.iter().zip(&v) {
        let gx = rs.act(g, x);
        let ways = if n.is_multiple_of(2) {
            usize::from(rule.allows(x, gx))
        } else {
            mid.iter()
                .filter(|&&y| rule.allows(x, y) && rule.allows(y, gx))
                .count()
        };
        total += vx * BigUint::from(ways);
    }
    total
}

/// **Burnside for constrained chains** (`burnside_adj`):
/// `|G| · N(n) = Σ_g |Fix(g)|`. Returns the sum.
pub fn burnside_sum_adj<S: Spec>(rs: &RowSystem<S>, rule: &Adjacency, n: usize) -> BigUint {
    rs.group()
        .elements()
        .map(|g| fixed_count_adj(rs, rule, g, n))
        .sum()
}

/// The number of materials (orbits) of constrained chains of `n` layers.
pub fn orbits_adj<S: Spec>(rs: &RowSystem<S>, rule: &Adjacency, n: usize) -> BigUint {
    crate::counting::exact_div(burnside_sum_adj(rs, rule, n), rs.group().order())
}

/// Achiral materials with a rule: `2 Σ_{g flips} |Fix(g)| / |G|` (the same
/// identity as [`crate::counting::achiral`], with the fixed points counted
/// by walks).
pub fn achiral_adj<S: Spec>(rs: &RowSystem<S>, rule: &Adjacency, n: usize) -> BigUint {
    let s: BigUint = rs
        .group()
        .elements()
        .filter(|&g| rs.flips(g))
        .map(|g| fixed_count_adj(rs, rule, g, n))
        .sum();
    crate::counting::exact_div(s * 2u32, rs.group().order())
}

/// Chiral pairs with a rule: `N(n) − achiral`.
pub fn chiral_pairs_adj<S: Spec>(rs: &RowSystem<S>, rule: &Adjacency, n: usize) -> BigUint {
    orbits_adj(rs, rule, n) - achiral_adj(rs, rule, n)
}
