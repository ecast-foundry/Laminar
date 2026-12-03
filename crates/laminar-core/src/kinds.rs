//! Several kinds of layer: heterostacks counted by composition.
//!
//! Strata: `Framework/Kinds.lean` (each layer has a kind; the symmetries
//! never change it), `Framework/AdjacencyKinds.lean` (`HeteroChain`: a chain
//! and a kind word; Burnside factorises by cycles), `Framework/TwoKinds.lean`
//! (`card_mul_twoGen`), `Instances/JAM/Heterostacks.lean`,
//! `Instances/PbO/Heterostacks.lean`.
//!
//! A heterochain is a [`RowChain`] over a row system with several kinds
//! ([`RowSystem::with_kinds`]); its kind word is read from its entries.
//! The **composition polynomial** `N_n(X) = Σ_s N_{n,s} ∏ X_i^{s_i}` counts
//! the materials with `s_i` layers of kind `i`. By Burnside with weights:
//!
//! ```text
//! |G| · N_n(X) = Σ_g ∏_{cycles O of layer_act(g, n)} Σ_i a_i(g^|O|) X_i^|O|
//! ```
//!
//! with `a_i(h)` the rows of kind `i` fixed by `h`.

use std::collections::BTreeMap;

use num_bigint::BigUint;

use crate::adjacency::Adjacency;
use crate::augment::for_each_material;
use crate::poly::Poly;
use crate::row_system::{RowChain, RowSystem};
use crate::spec::Spec;

/// `Σ_i a_i(h) X_i^L`.
fn cycle_weight<S: Spec>(rs: &RowSystem<S>, h: crate::group::Elt, len: u32) -> Poly {
    let k = rs.num_kinds();
    let mut p = Poly::zero(k);
    for i in 0..k {
        let a = rs.fixed_rows_of_kind(h, i as u16);
        p = p.add(&Poly::monomial(k, i, len, BigUint::from(a)));
    }
    p
}

/// **The composition polynomial** `N_n(X)` of the valid chains of `n`
/// layers (no adjacency rule), by Burnside over the cycles of the layers.
pub fn composition_polynomial<S: Spec>(rs: &RowSystem<S>, n: usize) -> Poly {
    let grp = rs.group();
    let k = rs.num_kinds();
    let mut sum = Poly::zero(k);
    for g in grp.elements() {
        let term = if rs.flips(g) {
            let g2 = grp.mul(g, g);
            cycle_weight(rs, g2, 2)
                .pow(n / 2)
                .mul(&cycle_weight(rs, g, 1).pow(n % 2))
        } else {
            cycle_weight(rs, g, 1).pow(n)
        };
        sum = sum.add(&term);
    }
    sum.exact_div(grp.order())
}

/// The composition of a heterochain: the number of layers of each kind.
pub fn composition<S: Spec>(rs: &RowSystem<S>, c: &[u16]) -> Vec<u32> {
    let mut s = vec![0u32; rs.num_kinds()];
    for &e in c {
        s[rs.kind(e) as usize] += 1;
    }
    s
}

/// The composition counts by enumeration (works with an adjacency rule):
/// for each composition, the number of materials.
pub fn composition_by_enumeration<S: Spec>(
    rs: &RowSystem<S>,
    n: usize,
    rule: Option<&Adjacency>,
) -> BTreeMap<Vec<u32>, u64> {
    let mut out = BTreeMap::new();
    for_each_material(rs, n, rule, |c| {
        *out.entry(composition(rs, c)).or_insert(0) += 1;
    });
    out
}

/// The materials of `n` layers with a given composition.
pub fn materials_with_composition<S: Spec>(
    rs: &RowSystem<S>,
    n: usize,
    rule: Option<&Adjacency>,
    s: &[u32],
) -> Vec<RowChain> {
    let mut out = Vec::new();
    for_each_material(rs, n, rule, |c| {
        if composition(rs, c) == s {
            out.push(c.to_vec());
        }
    });
    out.sort();
    out
}
