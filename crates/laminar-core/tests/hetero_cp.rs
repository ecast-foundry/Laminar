//! Close-packed heterostacks (Strata: `Instances/ClosePacked/Hetero.lean`):
//! the composition polynomials with the adjacency rule, against Strata's
//! closed form and against enumeration.

use std::collections::BTreeMap;

use laminar_core::instances::close_packed::{hetero_positions, hetero_rule, positions, rule};
use laminar_core::kinds::{
    composition, composition_by_enumeration, free_kinds_polynomial, free_kinds_polytype_polynomial,
    power_sum,
};
use laminar_core::periodic::{PeriodGroup, PeriodicSystem};
use laminar_core::poly::Poly;
use laminar_core::BigUint;

fn c(kinds: usize, x: u64) -> Poly {
    Poly::constant(kinds, BigUint::from(x))
}

/// `cpHetero_open`: `4 N(n + 1) = 2ⁿ p₁^(n+1) + 0ⁿ p₁^(n+1)
/// + 2^(⌊n/2⌋+1) p₁^((n+1) mod 2) p₂^⌊(n+1)/2⌋`.
#[allow(clippy::manual_div_ceil)] // ⌊(n+1)/2⌋, as in the theorem
fn strata_open(kinds: usize, n: usize) -> Poly {
    let (p1, p2) = (power_sum(kinds, 1), power_sum(kinds, 2));
    let zero_n = if n == 0 { 1 } else { 0 };
    let a = c(kinds, (1u64 << n) + zero_n).mul(&p1.pow(n + 1));
    let b = c(kinds, 1u64 << (n / 2 + 1))
        .mul(&p1.pow((n + 1) % 2))
        .mul(&p2.pow((n + 1) / 2));
    a.add(&b).exact_div(4)
}

fn atoms(kinds: usize) -> Vec<String> {
    ["Cu", "Ag", "Au"][..kinds]
        .iter()
        .map(|s| s.to_string())
        .collect()
}

fn as_map(p: &Poly) -> BTreeMap<Vec<u32>, BigUint> {
    p.terms()
        .filter(|(_, v)| **v != BigUint::from(0u32))
        .map(|(e, v)| (e.clone(), v.clone()))
        .collect()
}

#[test]
fn open_stacks_match_strata() {
    let rs = positions(None);
    let r = rule(&rs);
    for kinds in 1..=3 {
        for n in 0..12 {
            assert_eq!(
                free_kinds_polynomial(&rs, Some(&r), n + 1, kinds),
                strata_open(kinds, n),
                "{kinds} kinds, {} layers",
                n + 1
            );
        }
    }
}

#[test]
fn open_stacks_match_enumeration() {
    let stacks = positions(None);
    let r = rule(&stacks);
    for kinds in 2..=3 {
        let rs = hetero_positions(&atoms(kinds));
        let hr = hetero_rule(&rs);
        for n in 1..=(if kinds == 2 { 7 } else { 5 }) {
            let p = free_kinds_polynomial(&stacks, Some(&r), n, kinds);
            let enumerated: BTreeMap<Vec<u32>, BigUint> =
                composition_by_enumeration(&rs, n, Some(&hr))
                    .into_iter()
                    .map(|(s, v)| (s, BigUint::from(v)))
                    .collect();
            assert_eq!(as_map(&p), enumerated, "{kinds} kinds, n = {n}");
        }
    }
}

#[test]
fn the_rule_reads_positions_not_species() {
    let rs = hetero_positions(&atoms(2));
    let r = hetero_rule(&rs);
    for x in 0..rs.q() as u16 {
        for y in 0..rs.q() as u16 {
            let same = laminar_core::instances::close_packed::position(&rs, x)
                == laminar_core::instances::close_packed::position(&rs, y);
            assert_eq!(r.allows(x, y), !same);
        }
    }
}

#[test]
fn polytypes_match_enumeration() {
    let stacks = positions(None);
    let r = rule(&stacks);
    for kind in [PeriodGroup::Dihedral, PeriodGroup::Cyclic] {
        for kinds in 1..=2 {
            let rs = hetero_positions(&atoms(kinds));
            let hr = hetero_rule(&rs);
            for k in 1..=7 {
                let p = free_kinds_polytype_polynomial(
                    &PeriodicSystem::new(&stacks, k, kind),
                    Some(&r),
                    kinds,
                );
                let ps = PeriodicSystem::new(&rs, k, kind);
                let mut enumerated: BTreeMap<Vec<u32>, BigUint> = BTreeMap::new();
                for t in ps.polytypes(Some(&hr)) {
                    *enumerated
                        .entry(composition(&rs, &t))
                        .or_insert_with(|| BigUint::from(0u32)) += 1u32;
                }
                assert_eq!(as_map(&p), enumerated, "{kind:?}, {kinds} kinds, k = {k}");
                // One kind: the polytypes of close packing.
                if kinds == 1 {
                    assert_eq!(
                        p.total(),
                        PeriodicSystem::new(&stacks, k, kind).orbits(Some(&r))
                    );
                }
            }
        }
    }
}

/// Orbit types with the rule (`count --types -o cp`): the marks by walks,
/// against the stabilizers of the enumerated stacks.
#[test]
fn orbit_types_with_the_rule_match_enumeration() {
    use laminar_core::augment::for_each_material;
    use laminar_core::canonical::stabilizer;
    use laminar_core::counting::orbit_types_adj;
    use laminar_core::subgroups::class_of;
    use laminar_core::Spec;
    let rs = positions(None);
    let r = rule(&rs);
    let classes = rs.spec().subgroup_classes();
    for n in 1..=10 {
        let mut counted = vec![0u64; classes.len()];
        for_each_material(&rs, n, Some(&r), |c| {
            counted[class_of(&classes, &stabilizer(&rs, c)).expect("a class")] += 1;
        });
        let types = orbit_types_adj(&rs, &r, &classes, n);
        let expected: Vec<BigUint> = counted.into_iter().map(BigUint::from).collect();
        assert_eq!(types, expected, "n = {n}");
    }
}
