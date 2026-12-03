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
//!
//! **Free kinds on a constrained stack** (`Framework/AdjacencyKinds.lean`,
//! `Instances/ClosePacked/Hetero.lean`): when the rule constrains the
//! stack and the kinds decorate its layers freely, Burnside factorises
//!
//! ```text
//! |G| · N(X) = Σ_g |Fix_X(g)| · ∏_{cycles O of g on the layers} p_|O|
//! ```
//!
//! with `p_j = Σ_i X_i^j` and `|Fix_X(g)|` the constrained stacks fixed by
//! `g` (walks): [`free_kinds_polynomial`] for open stacks,
//! [`free_kinds_polytype_polynomial`] for polytypes.
//!
//! **On a substrate** (`Framework/KindsSubstrate.lean`,
//! `Instances/PbO/SubstrateStacks.lean`): pairs (substrate position,
//! stack), the substrate positions being the orbit of a row `s`. A pair is
//! fixed when both parts are, so `|G| · N_n = Σ_g s(g) · term(g)`
//! ([`substrate_polynomial`]). With the whole group the substrate can be
//! turned over (a monolayer); restricted to `G⁺` ([`ColumnarSpec::restrict`])
//! it cannot (a bulk substrate).
//!
//! [`ColumnarSpec::restrict`]: crate::spec::ColumnarSpec::restrict

use std::collections::BTreeMap;

use num_bigint::BigUint;

use crate::adjacency::{fixed_count_adj, Adjacency};
use crate::augment::for_each_material;
use crate::periodic::PeriodicSystem;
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

/// The weight of the chains fixed by `g` (`kterm`): a product over the
/// cycles of `g` on the layers.
fn kind_term<S: Spec>(rs: &RowSystem<S>, g: crate::group::Elt, n: usize) -> Poly {
    if rs.flips(g) {
        let g2 = rs.group().mul(g, g);
        cycle_weight(rs, g2, 2)
            .pow(n / 2)
            .mul(&cycle_weight(rs, g, 1).pow(n % 2))
    } else {
        cycle_weight(rs, g, 1).pow(n)
    }
}

/// **The composition polynomial** `N_n(X)` of the valid chains of `n`
/// layers (no adjacency rule), by Burnside over the cycles of the layers.
pub fn composition_polynomial<S: Spec>(rs: &RowSystem<S>, n: usize) -> Poly {
    let grp = rs.group();
    let mut sum = Poly::zero(rs.num_kinds());
    for g in grp.elements() {
        sum = sum.add(&kind_term(rs, g, n));
    }
    sum.exact_div(grp.order())
}

/// **Stacks on a substrate, by composition** (`card_mul_subGen`): pairs
/// (substrate position, chain of `n` layers) up to the group of `rs`, the
/// substrate positions being the orbit of the row `substrate`. Only the
/// stack is weighed: `|G| · N_n = Σ_g s(g) · term(g)`, `s(g)` the
/// substrate positions fixed by `g`.
pub fn substrate_polynomial<S: Spec>(rs: &RowSystem<S>, substrate: &[S::Token], n: usize) -> Poly {
    let spec = rs.spec();
    let grp = rs.group();
    let positions: std::collections::BTreeSet<Vec<S::Token>> =
        grp.elements().map(|g| spec.act_row(g, substrate)).collect();
    let mut sum = Poly::zero(rs.num_kinds());
    for g in grp.elements() {
        let fixed = positions
            .iter()
            .filter(|x| spec.act_row(g, x) == **x)
            .count();
        if fixed > 0 {
            let s = Poly::constant(rs.num_kinds(), BigUint::from(fixed));
            sum = sum.add(&s.mul(&kind_term(rs, g, n)));
        }
    }
    sum.exact_div(grp.order())
}

/// The power sum `p_j = Σ_i X_i^j` of `kinds` variables.
pub fn power_sum(kinds: usize, j: u32) -> Poly {
    let mut p = Poly::zero(kinds);
    for i in 0..kinds {
        p = p.add(&Poly::monomial(kinds, i, j, BigUint::from(1u32)));
    }
    p
}

/// `∏ p_len^count` over the cycles `(len, count)`.
fn cycle_factor(kinds: usize, cycles: &[(u32, usize)]) -> Poly {
    cycles.iter().fold(
        Poly::constant(kinds, BigUint::from(1u32)),
        |acc, &(len, count)| acc.mul(&power_sum(kinds, len).pow(count)),
    )
}

/// **Open heterostacks with free kinds** (`hetero_adj_poly`): the
/// composition polynomial of `n` layers of `kinds` kinds over the stacks of
/// `rs` (one kind) that obey `rule`. `p₁ⁿ` for an element keeping the
/// layers, `p₁^(n mod 2) p₂^⌊n/2⌋` for one reversing them.
pub fn free_kinds_polynomial<S: Spec>(
    rs: &RowSystem<S>,
    rule: Option<&Adjacency>,
    n: usize,
    kinds: usize,
) -> Poly {
    let grp = rs.group();
    let mut sum = Poly::zero(kinds);
    for g in grp.elements() {
        let fixed = match rule {
            Some(r) => fixed_count_adj(rs, r, g, n),
            None if rs.flips(g) => {
                BigUint::from(rs.fixed_rows(grp.mul(g, g))).pow((n / 2) as u32)
                    * BigUint::from(rs.fixed_rows(g)).pow((n % 2) as u32)
            }
            None => BigUint::from(rs.fixed_rows(g)).pow(n as u32),
        };
        let cycles = if rs.flips(g) {
            vec![(1, n % 2), (2, n / 2)]
        } else {
            vec![(1, n)]
        };
        let term = cycle_factor(kinds, &cycles);
        sum = sum.add(&term.mul(&Poly::constant(kinds, fixed)));
    }
    sum.exact_div(grp.order())
}

/// **Polytypes with free kinds** (`hetero_periodic_poly`,
/// `cpPolyHetero_closed`, `polarPolyHetero_closed`): the composition
/// polynomial of the polytypes of period `k` of `kinds` kinds.
/// A rotation of order `d` gives `p_d^(k/d)`; a reflection with `f` fixed
/// positions, `p₁^f p₂^((k−f)/2)`: the cycles of the element on the
/// positions.
pub fn free_kinds_polytype_polynomial<S: Spec>(
    ps: &PeriodicSystem<'_, S>,
    rule: Option<&Adjacency>,
    kinds: usize,
) -> Poly {
    let k = ps.k();
    let grp = ps.group();
    let mut sum = Poly::zero(kinds);
    for h in grp.elements() {
        let d = ps.part(h).0;
        // The cycles of d on the positions ℤ/k, by length.
        let mut seen = vec![false; k];
        let mut lengths: BTreeMap<u32, usize> = BTreeMap::new();
        for start in 0..k {
            let (mut i, mut len) = (start, 0u32);
            while !seen[i] {
                seen[i] = true;
                i = d.act(i, k);
                len += 1;
            }
            if len > 0 {
                *lengths.entry(len).or_insert(0) += 1;
            }
        }
        let cycles: Vec<(u32, usize)> = lengths.into_iter().collect();
        let term = cycle_factor(kinds, &cycles);
        sum = sum.add(&term.mul(&Poly::constant(kinds, ps.fixed_count(rule, h))));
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
