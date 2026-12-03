//! The square, rectangular and PbO-type cells (blueprint, stage 4).
//!
//! `strata-jam.json` has no block for the square and rectangular cells yet
//! (see `notes/` for the proposed extension of `Export.lean`). Until then
//! these tests check:
//!
//! 1. **relations proved in Strata**, with no number written here:
//!    - `card_orbits_vertical` (`Instances/PbO/Vertical.lean`): the PbO-type
//!      cell with vertical slots and the square cell have the same number
//!      of orbits; with `orbits_fese` = the formula of `orbits_adjP`, the
//!      FeSe-type layers count as the adjacent-planar square option;
//!    - `profile_adjP_eq_diagB` (`Instances/Square/Options.lean`): the
//!      adjacent-planar and diagonal-buckled options have the same profile;
//! 2. **Burnside = enumeration** for every option and small `n`
//!    (`burnside_profile`, `filterCanonical_complete`);
//! 3. **the closed forms of Strata's theorems**, transcribed (marked
//!    `transcribed:`): to be replaced by exported values.

use laminar_core::augment::count_by_enumeration;
use laminar_core::canonical::kappa;
use laminar_core::counting::{orbits, profiles};
use laminar_core::instances::pbo::PboOption;
use laminar_core::instances::square::{RectOption, SqOption};
use laminar_core::{BigUint, Spec};

#[test]
fn group_orders() {
    let sq = SqOption::AdjP.row_system(None).unwrap();
    assert_eq!(sq.group().order(), 16);
    let rect = RectOption::LongP.row_system(None).unwrap();
    assert_eq!(rect.group().order(), 8);
    let pbo = PboOption::FeSe.row_system().unwrap();
    assert_eq!(pbo.group().order(), 64);
}

/// `c2z_siteAct`, `c2z_lin`: some element other than the identity fixes
/// every site and every token of the PbO-type cell (the action is not
/// faithful), which is why it needs one group for three actions.
#[test]
fn pbo_has_a_non_trivial_element_acting_trivially() {
    let rs = PboOption::FeSe.row_system().unwrap();
    let spec = rs.spec();
    let trivial: Vec<_> = spec
        .group()
        .elements()
        .filter(|&g| spec.site_act(g).iter().enumerate().all(|(j, &s)| j == s) && !spec.flips(g))
        .collect();
    assert!(trivial.len() > 1, "C2z acts trivially on sites and tokens");
}

/// `card_orbits_vertical` with `orbits_fese`: FeSe-type stacks count as
/// the adjacent-planar square option, for every `n`.
#[test]
fn pbo_fese_counts_as_square_adjacent_planar() {
    let fese = PboOption::FeSe.row_system().unwrap();
    let adj = SqOption::AdjP.row_system(None).unwrap();
    for n in 1..=24 {
        assert_eq!(orbits(&fese, n), orbits(&adj, n), "n={n}");
    }
}

/// `profile_adjP_eq_diagB`.
#[test]
fn square_adjacent_planar_and_diagonal_buckled_have_the_same_profile() {
    let a = SqOption::AdjP.row_system(None).unwrap();
    let b = SqOption::DiagB.row_system(None).unwrap();
    let mut pa = profiles(&a);
    let mut pb = profiles(&b);
    pa.sort();
    pb.sort();
    assert_eq!(pa, pb);
}

/// Burnside through the profile = canonical augmentation, every option of
/// every cell.
#[test]
fn burnside_equals_enumeration_on_every_cell() {
    let mut systems = Vec::new();
    for o in SqOption::ALL {
        systems.push((format!("sq:{}", o.name()), o.row_system(None).unwrap()));
    }
    for o in RectOption::ALL {
        systems.push((format!("rect:{}", o.name()), o.row_system(None).unwrap()));
    }
    for o in PboOption::ALL {
        systems.push((format!("pbo:{}", o.name()), o.row_system().unwrap()));
    }
    for (name, rs) in &systems {
        for n in 1..=6 {
            let e = count_by_enumeration(rs, n, None);
            assert_eq!(BigUint::from(e), orbits(rs, n), "{name} n={n}");
        }
    }
}

/// The Column Theorem fails on the square (`diag_not_adj`): the adjacent
/// and diagonal rows have the same tokens but different orbits.
#[test]
fn square_rows_with_the_same_tokens_in_different_orbits() {
    let adj = SqOption::AdjP.row_system(None).unwrap();
    let diag = SqOption::DiagP.row_system(None).unwrap();
    for r in adj.rows() {
        assert!(!diag.rows().contains(r));
    }
    // And κ of a one-row chain is the least row of its orbit.
    for i in 0..adj.q() as u16 {
        assert_eq!(kappa(&adj, &[i]), vec![0]);
    }
}

fn closed(n: u32, f: impl Fn(u32, u32, u32) -> u64, order: u64) -> BigUint {
    let v = f(n, n / 2, n % 2);
    assert_eq!(v % order, 0);
    BigUint::from(v / order)
}

/// transcribed: `card_adjP` … (`q = 4, 2, 8, 4`), `card_longP` …
/// (`q = 2, 2, 2, 4, 4, 4`), `card_feseRows`, `card_janusRows` (`4, 8`).
#[test]
fn q_values_of_strata() {
    let sq: Vec<usize> = SqOption::ALL
        .iter()
        .map(|o| o.row_system(None).unwrap().q())
        .collect();
    assert_eq!(sq, vec![4, 2, 8, 4]);
    let rect: Vec<usize> = RectOption::ALL
        .iter()
        .map(|o| o.row_system(None).unwrap().q())
        .collect();
    assert_eq!(rect, vec![2, 2, 2, 4, 4, 4]);
    assert_eq!(PboOption::FeSe.row_system().unwrap().q(), 4);
    assert_eq!(PboOption::Janus.row_system().unwrap().q(), 8);
}

/// transcribed: the closed forms `orbits_adjP`, `orbits_diagP`,
/// `orbits_adjB`, `orbits_diagB` (square, `16 · N`), `orbits_rectP`,
/// `orbits_rectB` (rectangle, `8 · N`), `orbits_janus` (PbO, `16 · N`),
/// for `2 ≤ n ≤ 20`.
#[test]
fn closed_forms_of_strata() {
    let p = |b: u64, e: u32| b.pow(e);
    for n in 2..=20u32 {
        let adj = closed(
            n,
            |n, h, m| {
                p(4, n)
                    + 2 * p(2, n)
                    + p(4, h) * p(4, m)
                    + 3 * p(4, h) * p(0, m)
                    + 2 * p(4, h) * p(2, m)
            },
            16,
        );
        let diag_p = closed(
            n,
            |n, h, m| 4 * p(2, n) + 4 * p(2, h) * p(2, m) + 4 * p(2, h) * p(0, m),
            16,
        );
        let adj_b = closed(
            n,
            |n, h, m| p(8, n) + 4 * p(8, h) * p(0, m) + 2 * p(8, h) * p(4, m),
            16,
        );
        let rect_p = closed(
            n,
            |n, h, m| 2 * p(2, n) + 2 * p(2, h) * p(2, m) + 2 * p(2, h) * p(0, m),
            8,
        );
        let rect_b = closed(
            n,
            |n, h, m| p(4, n) + 3 * p(4, h) * p(0, m) + p(4, h) * p(4, m),
            8,
        );
        let janus = closed(
            n,
            |n, h, m| p(8, n) + 2 * p(4, n) + 6 * p(8, h) * p(0, m),
            16,
        );
        let n = n as usize;
        assert_eq!(
            orbits(&SqOption::AdjP.row_system(None).unwrap(), n),
            adj,
            "adjP n={n}"
        );
        assert_eq!(
            orbits(&SqOption::DiagB.row_system(None).unwrap(), n),
            adj,
            "diagB n={n}"
        );
        assert_eq!(
            orbits(&SqOption::DiagP.row_system(None).unwrap(), n),
            diag_p,
            "diagP n={n}"
        );
        assert_eq!(
            orbits(&SqOption::AdjB.row_system(None).unwrap(), n),
            adj_b,
            "adjB n={n}"
        );
        for o in [RectOption::LongP, RectOption::ShortP, RectOption::DiagP] {
            assert_eq!(
                orbits(&o.row_system(None).unwrap(), n),
                rect_p,
                "{o:?} n={n}"
            );
        }
        for o in [RectOption::LongB, RectOption::ShortB, RectOption::DiagB] {
            assert_eq!(
                orbits(&o.row_system(None).unwrap(), n),
                rect_b,
                "{o:?} n={n}"
            );
        }
        assert_eq!(
            orbits(&PboOption::Janus.row_system().unwrap(), n),
            janus,
            "pbo janus n={n}"
        );
    }
}
