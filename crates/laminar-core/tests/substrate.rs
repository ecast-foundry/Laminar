//! Stacks on a substrate, by composition (Strata:
//! `Instances/PbO/SubstrateStacks.lean`): `subFeTePoly` and `bulkPoly`.

use std::sync::Arc;

use laminar_core::instances::pbo::PboOption;
use laminar_core::kinds::{power_sum, substrate_polynomial};
use laminar_core::poly::Poly;
use laminar_core::token::parse_tokens;
use laminar_core::{BigUint, RowSystem, Spec};

fn c(kinds: usize, x: u64) -> Poly {
    Poly::constant(kinds, BigUint::from(x))
}

/// `4 · N_n = (4p₁)ⁿ + (2p₁)ⁿ + c_n (4p₂)^⌊n/2⌋`, `c_n = 2` (even), `6p₁`
/// (odd): FeSe and FeTe on an FeSe substrate that can be turned over.
#[test]
fn fese_fete_on_a_monolayer_substrate() {
    let spec = Arc::new(PboOption::FeSe.spec());
    assert_eq!(spec.group().order(), 64);
    let rs = RowSystem::with_kinds(
        spec,
        vec![
            ("FeSe".into(), vec![PboOption::FeSe.base_row()]),
            ("FeTe".into(), vec![PboOption::FeTe.base_row()]),
        ],
    )
    .unwrap();
    let (p1, p2) = (power_sum(2, 1), power_sum(2, 2));
    for n in 1..=6 {
        let cn = if n % 2 == 0 {
            c(2, 2)
        } else {
            c(2, 6).mul(&p1)
        };
        let want = c(2, 4)
            .mul(&p1)
            .pow(n)
            .add(&c(2, 2).mul(&p1).pow(n))
            .add(&cn.mul(&c(2, 4).mul(&p2).pow(n / 2)))
            .exact_div(4);
        let got = substrate_polynomial(&rs, &PboOption::FeSe.base_row(), n);
        assert_eq!(got, want, "n = {n}");
    }
    // subFeTePoly_two: 5p₁² + 2p₂.
    assert_eq!(
        substrate_polynomial(&rs, &PboOption::FeSe.base_row(), 2),
        c(2, 5).mul(&p1.pow(2)).add(&c(2, 2).mul(&p2))
    );
}

/// `2 · N_n = (4p₁)ⁿ + (2p₁)ⁿ` with four kinds (FeSe, FeTe, Janus with Se
/// up and with Te up) on a bulk substrate: the elements keeping `z`.
#[test]
fn four_kinds_on_a_bulk_substrate() {
    let full = PboOption::FeSe.spec();
    let bulk = full.restrict("pbo/bulk", |g| !full.flips(g)).unwrap();
    assert_eq!(bulk.group().order(), 32);
    let rs = RowSystem::with_kinds(
        Arc::new(bulk),
        vec![
            ("FeSe".into(), vec![PboOption::FeSe.base_row()]),
            ("FeTe".into(), vec![PboOption::FeTe.base_row()]),
            ("Janus".into(), vec![PboOption::Janus.base_row()]),
            (
                "JanusDown".into(),
                vec![parse_tokens("*Fe+Te*Fe-Se").unwrap()],
            ),
        ],
    )
    .unwrap();
    let p1 = power_sum(4, 1);
    for n in 1..=5 {
        let want = c(4, 4)
            .mul(&p1)
            .pow(n)
            .add(&c(4, 2).mul(&p1).pow(n))
            .exact_div(2);
        let got = substrate_polynomial(&rs, &PboOption::FeSe.base_row(), n);
        assert_eq!(got, want, "n = {n}");
    }
    // bulkPoly_two: 10 p₁².
    assert_eq!(
        substrate_polynomial(&rs, &PboOption::FeSe.base_row(), 2),
        c(4, 10).mul(&p1.pow(2))
    );
}

/// `card_orbits_prod_eq_stabilizer`: the pairs up to `G` are the stacks up
/// to the stabilizer `H` of the substrate row, counted with the same rows.
#[test]
fn pairs_up_to_g_are_stacks_up_to_the_stabilizer() {
    use laminar_core::kinds::{composition_by_enumeration, composition_polynomial};
    let spec = PboOption::FeSe.spec();
    let kinds = vec![
        ("FeSe".to_string(), vec![PboOption::FeSe.base_row()]),
        ("Janus".to_string(), vec![PboOption::Janus.base_row()]),
    ];
    let rs = RowSystem::with_kinds(Arc::new(spec.clone()), kinds).unwrap();
    let s = PboOption::FeSe.base_row();
    let h = spec.restrict("on", |g| spec.act_row(g, &s) == s).unwrap();
    let rows = |i: u16| -> Vec<Vec<laminar_core::Token>> {
        (0..rs.q() as u16)
            .filter(|&e| rs.kind(e) == i)
            .map(|e| rs.row(e).to_vec())
            .collect()
    };
    let on = RowSystem::with_kinds(
        Arc::new(h),
        vec![("FeSe".into(), rows(0)), ("Janus".into(), rows(1))],
    )
    .unwrap();
    assert_eq!(on.q(), rs.q());
    for n in 1..=4 {
        let p = substrate_polynomial(&rs, &s, n);
        assert_eq!(p, composition_polynomial(&on, n), "n = {n}");
        for (comp, count) in composition_by_enumeration(&on, n, None) {
            assert_eq!(p.coeff(&comp), BigUint::from(count), "n = {n}, {comp:?}");
        }
    }
}
