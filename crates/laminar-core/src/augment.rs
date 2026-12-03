//! Enumerating materials by canonical augmentation (*Growing as Pruning*).
//!
//! The children of a chain are the `2q` chains obtained by adding one valid
//! row below it (prepend) or on top of it (append); Theorem 1 of the paper:
//! the fiber (the set of canonical children) is the same for every chain of
//! an orbit.
//!
//! **Canonical parent.** The parent of a canonical chain `K` of `n ≥ 2`
//! layers is `p(K) = κ(K without its top row)`. Every canonical `K` is the
//! canonical form of a child of `p(K)`: if `K' = K[0..n−1] = h · p(K)`, then
//! `h⁻¹ · K` is `p(K)` with one row added below or on top. So walking from
//! each canonical chain `P` to the canonical forms `K` of its children with
//! `p(K) = P` visits every material exactly once: a depth-first search
//! that keeps no level in memory and splits into independent subtrees
//! (run in parallel with the `parallel` feature).
//!
//! With an adjacency rule, the children are the constrained ones; the
//! argument is the same, because the rule is invariant under `G`.

use std::collections::HashSet;

use crate::adjacency::Adjacency;
use crate::canonical::kappa;
use crate::row_system::{RowChain, RowSystem};
use crate::spec::Spec;

/// The children of `c`: the `q` chains with one row added below, then the
/// `q` chains with one row added on top (only those allowed by `rule`).
pub fn children<S: Spec>(rs: &RowSystem<S>, c: &[u16], rule: Option<&Adjacency>) -> Vec<RowChain> {
    let q = rs.q() as u16;
    let mut out = Vec::with_capacity(2 * q as usize);
    for w in 0..q {
        if c.first()
            .is_none_or(|&b| rule.is_none_or(|a| a.allows(w, b)))
        {
            let mut d = Vec::with_capacity(c.len() + 1);
            d.push(w);
            d.extend_from_slice(c);
            out.push(d);
        }
    }
    for w in 0..q {
        if c.last()
            .is_none_or(|&t| rule.is_none_or(|a| a.allows(t, w)))
        {
            let mut d = c.to_vec();
            d.push(w);
            out.push(d);
        }
    }
    out
}

/// The fiber of `c`: its canonical children, without repetitions, sorted.
/// Theorem 1 (*Growing as Pruning*): `fiber(g · c) = fiber(c)`.
pub fn fiber<S: Spec>(rs: &RowSystem<S>, c: &[u16], rule: Option<&Adjacency>) -> Vec<RowChain> {
    let mut out: Vec<RowChain> = children(rs, c, rule).iter().map(|d| kappa(rs, d)).collect();
    out.sort();
    out.dedup();
    out
}

/// The canonical parent `κ(K[0..n−1])` of a chain of `n ≥ 2` layers.
pub fn canonical_parent<S: Spec>(rs: &RowSystem<S>, k: &[u16]) -> RowChain {
    kappa(rs, &k[..k.len() - 1])
}

/// The materials of one layer: the canonical rows allowed alone.
fn roots<S: Spec>(rs: &RowSystem<S>) -> Vec<RowChain> {
    let mut out: Vec<RowChain> = (0..rs.q() as u16).map(|w| kappa(rs, &[w])).collect();
    out.sort();
    out.dedup();
    out
}

/// The canonical children of `p` whose canonical parent is `p`.
fn accepted_children<S: Spec>(
    rs: &RowSystem<S>,
    p: &[u16],
    rule: Option<&Adjacency>,
) -> Vec<RowChain> {
    let mut seen: HashSet<RowChain> = HashSet::new();
    let mut out = Vec::new();
    for child in children(rs, p, rule) {
        let k = kappa(rs, &child);
        if seen.contains(&k) {
            continue;
        }
        if canonical_parent(rs, &k) == p {
            seen.insert(k.clone());
            out.push(k);
        }
    }
    out
}

fn dfs<S: Spec, F: FnMut(&[u16])>(
    rs: &RowSystem<S>,
    p: &[u16],
    n: usize,
    rule: Option<&Adjacency>,
    f: &mut F,
) {
    if p.len() == n {
        f(p);
        return;
    }
    for k in accepted_children(rs, p, rule) {
        dfs(rs, &k, n, rule, f);
    }
}

/// Calls `f` on the canonical chain of every material of `n ≥ 1` layers
/// (optionally constrained by `rule`), in depth-first order.
pub fn for_each_material<S: Spec, F: FnMut(&[u16])>(
    rs: &RowSystem<S>,
    n: usize,
    rule: Option<&Adjacency>,
    mut f: F,
) {
    assert!(n >= 1, "a chain has at least one layer");
    for root in roots(rs) {
        dfs(rs, &root, n, rule, &mut f);
    }
}

/// **The materials of `n` layers**, one canonical chain each, sorted.
pub fn augment_to<S: Spec>(rs: &RowSystem<S>, n: usize, rule: Option<&Adjacency>) -> Vec<RowChain> {
    let mut out = Vec::new();
    for_each_material(rs, n, rule, |c| out.push(c.to_vec()));
    out.sort();
    out
}

/// The number of materials of `n` layers, by enumeration. With the
/// `parallel` feature, the subtrees below a shallow level are explored on
/// all cores.
pub fn count_by_enumeration<S: Spec>(rs: &RowSystem<S>, n: usize, rule: Option<&Adjacency>) -> u64 {
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        // Split at the deepest level with no more than a few thousand nodes.
        let mut frontier = roots(rs);
        let mut depth = 1;
        while depth < n && frontier.len() < 4096 {
            frontier = frontier
                .par_iter()
                .flat_map_iter(|p| accepted_children(rs, p, rule))
                .collect();
            depth += 1;
        }
        frontier
            .par_iter()
            .map(|p| {
                let mut k = 0u64;
                dfs(rs, p, n, rule, &mut |_| k += 1);
                k
            })
            .sum()
    }
    #[cfg(not(feature = "parallel"))]
    {
        let mut k = 0u64;
        for_each_material(rs, n, rule, |_| k += 1);
        k
    }
}
