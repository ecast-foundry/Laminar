//! Naming a material: the canonical form κ, the orbit, the stabilizer.
//!
//! Strata: `κ` (`Framework/Canonical.lean`): the minimum of the orbit;
//! `κ_eq_iff`: `κ c = κ d` iff `c` and `d` are in the same orbit. The
//! order is `chainLexLe` (`Core/Order.lean`): rows compared from the bottom
//! layer up, each row lexicographically over the sites, which on a
//! [`RowChain`] is the order of the lists of row numbers.
//!
//! [`kappa`] computes the minimum over all of `G` directly (`|G|·n` row
//! comparisons, with early exit). [`kappa_columns`] is the fast path of
//! the Product Theorem (`κ_eq_inf'_κP`, `Framework/Product.lean`) with the
//! Column Theorem (`Framework/Columns.lean`) for `P = S_r`: sort the
//! columns, for each element of the layer group, and keep the least. Both
//! are tested equal.

use std::cmp::Ordering;

use crate::chain::Chain;
use crate::group::Elt;
use crate::row_system::{RowChain, RowSystem};
use crate::spec::Spec;
use crate::subgroups::Subgroup;

/// Row `i` of `g · c`, without building `g · c`.
#[inline]
fn image_row<S: Spec>(rs: &RowSystem<S>, g: Elt, c: &[u16], i: usize) -> u16 {
    let n = c.len();
    if rs.flips(g) {
        rs.act(g, c[n - 1 - i])
    } else {
        rs.act(g, c[i])
    }
}

/// Compares `g · c` with `h · c` in Strata's order.
#[inline]
fn compare_images<S: Spec>(rs: &RowSystem<S>, g: Elt, h: Elt, c: &[u16]) -> Ordering {
    for i in 0..c.len() {
        let a = image_row(rs, g, c, i);
        let b = image_row(rs, h, c, i);
        match a.cmp(&b) {
            Ordering::Equal => continue,
            o => return o,
        }
    }
    Ordering::Equal
}

/// `g · c`.
pub fn act<S: Spec>(rs: &RowSystem<S>, g: Elt, c: &[u16]) -> RowChain {
    (0..c.len()).map(|i| image_row(rs, g, c, i)).collect()
}

/// **κ**: the least chain of the orbit of `c`.
pub fn kappa<S: Spec>(rs: &RowSystem<S>, c: &[u16]) -> RowChain {
    kappa_with(rs, c).0
}

/// κ together with an element `g` such that `g · c = κ(c)`.
pub fn kappa_with<S: Spec>(rs: &RowSystem<S>, c: &[u16]) -> (RowChain, Elt) {
    let mut best = Elt::E;
    for g in rs.group().elements().skip(1) {
        if compare_images(rs, g, best, c) == Ordering::Less {
            best = g;
        }
    }
    (act(rs, best, c), best)
}

/// Whether `c` is canonical: `κ(c) = c` (the canonical filter of Strata,
/// `filterCanonical_complete`).
pub fn is_canonical<S: Spec>(rs: &RowSystem<S>, c: &[u16]) -> bool {
    rs.group()
        .elements()
        .skip(1)
        .all(|g| compare_images(rs, g, Elt::E, c) != Ordering::Less)
}

/// Whether `c` and `d` are in the same orbit (`κ_eq_iff`).
pub fn equivalent<S: Spec>(rs: &RowSystem<S>, c: &[u16], d: &[u16]) -> bool {
    c.len() == d.len() && kappa(rs, c) == kappa(rs, d)
}

/// The stabilizer `Stab(c) = {g | g · c = c}`.
pub fn stabilizer<S: Spec>(rs: &RowSystem<S>, c: &[u16]) -> Subgroup {
    let fixing: Vec<Elt> = rs
        .group()
        .elements()
        .filter(|&g| compare_images(rs, g, Elt::E, c) == Ordering::Equal)
        .collect();
    Subgroup::from_elements(rs.group(), &fixing).expect("a stabilizer is a subgroup")
}

/// One chain of an orbit, with the elements of `G` that carry the given
/// chain to it (a left coset of the stabilizer).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrbitMember {
    /// The chain.
    pub chain: RowChain,
    /// `{g | g · c = chain}`.
    pub elements: Vec<Elt>,
}

/// The orbit `G · c`, in increasing order (so the first member is κ(c)).
/// It has `|G| / |Stab(c)|` members.
pub fn orbit<S: Spec>(rs: &RowSystem<S>, c: &[u16]) -> Vec<OrbitMember> {
    let mut members: Vec<OrbitMember> = Vec::new();
    for g in rs.group().elements() {
        let d = act(rs, g, c);
        match members.iter_mut().find(|m| m.chain == d) {
            Some(m) => m.elements.push(g),
            None => members.push(OrbitMember {
                chain: d,
                elements: vec![g],
            }),
        }
    }
    members.sort_by(|a, b| a.chain.cmp(&b.chain));
    members
}

/// **κ by the Product and Column Theorems**, on the chain itself: for a
/// product spec with `P = S_r` (every permutation of the sites is a
/// symmetry, as in JAM), `κ(c) = min over the layer group K of
/// sort_columns(k · c)`, where `K` is the set of elements that fix every
/// site. Returns `None` when the spec is not of that kind.
pub fn kappa_columns<S: Spec>(spec: &S, chain: &Chain<S>) -> Option<Chain<S>> {
    let g = spec.group();
    let r = spec.r();
    let k: Vec<Elt> = g
        .elements()
        .filter(|&x| spec.site_act(x).iter().enumerate().all(|(j, &s)| j == s))
        .collect();
    let mut perms: Vec<&[usize]> = g.elements().map(|x| spec.site_act(x)).collect();
    perms.sort();
    perms.dedup();
    let factorial: usize = (1..=r).product();
    if perms.len() != factorial || k.len() * factorial != g.order() {
        return None;
    }
    k.iter()
        .map(|&x| {
            let mut cols = chain.act(spec, x).columns();
            cols.sort();
            Chain::from_columns(cols)
        })
        .min()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::instances::jam::JamOption;

    #[test]
    fn kappa_is_the_minimum_and_constant_on_orbits() {
        for opt in JamOption::ALL {
            let rs = opt.row_system(None).unwrap();
            let q = rs.q() as u16;
            // Every chain of 3 layers.
            for a in 0..q {
                for b in 0..q {
                    for c in 0..q {
                        let ch = vec![a, b, c];
                        let k = kappa(&rs, &ch);
                        let min = rs
                            .group()
                            .elements()
                            .map(|g| act(&rs, g, &ch))
                            .min()
                            .unwrap();
                        assert_eq!(k, min);
                        assert_eq!(is_canonical(&rs, &ch), k == ch);
                        let (k2, g) = kappa_with(&rs, &ch);
                        assert_eq!(k2, k);
                        assert_eq!(act(&rs, g, &ch), k);
                        let orb = orbit(&rs, &ch);
                        assert_eq!(orb[0].chain, k);
                        assert_eq!(orb.len() * stabilizer(&rs, &ch).order(), rs.group().order());
                        for m in orb {
                            assert_eq!(kappa(&rs, &m.chain), k);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn product_and_column_theorems_agree_with_kappa() {
        for opt in JamOption::ALL {
            let rs = opt.row_system(None).unwrap();
            let q = rs.q() as u16;
            for a in 0..q {
                for b in 0..q {
                    for c in 0..q {
                        let ch = vec![a, b, c];
                        let fast = kappa_columns(rs.spec(), &rs.decode(&ch)).unwrap();
                        assert_eq!(fast, rs.decode(&kappa(&rs, &ch)), "{opt:?} {ch:?}");
                    }
                }
            }
        }
    }
}
