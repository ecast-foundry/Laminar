//! Laminar against Strata: every number of `data/strata-jam.json`.
//!
//! The data is exported from Strata's definitions by
//! `~/Labs/Strata/notes/laminar/Export.lean`, which checks them against the
//! proved values and fails instead of writing bad data. It is never edited
//! by hand (see `docs/strata.md`).
//!
//! Each number is computed here in two independent ways where possible:
//! by counting (Burnside through the profile, marks, walks), for every `n`
//! of the data, and by enumeration (canonical augmentation), for the `n`
//! small enough to enumerate in a test.

use std::collections::HashMap;
use std::sync::Arc;

use laminar_core::adjacency::{orbits_adj, Adjacency};
use laminar_core::augment::{augment_to, count_by_enumeration, fiber, for_each_material};
use laminar_core::canonical::{act, kappa, stabilizer};
use laminar_core::counting::{
    achiral, burnside_sum, chiral_pairs, fixed_count, mark, orbit_types, orbits, profiles,
};
use laminar_core::instances::close_packed;
use laminar_core::instances::jam::{self, element, JamOption, OptionType};
use laminar_core::instances::pbo::{self, PboOption};
use laminar_core::kinds::{composition_by_enumeration, composition_polynomial};
use laminar_core::periodic::{PeriodGroup, PeriodicSystem};
use laminar_core::subgroups::{class_of, table_of_marks, Subgroup};
use laminar_core::token::parse_tokens;
use laminar_core::{BigUint, ColumnarSpec, Elt, RowSystem, Spec};
use serde_json::Value;

fn data() -> Value {
    serde_json::from_str(include_str!("data/strata-jam.json")).expect("valid JSON")
}

fn big(v: &Value) -> BigUint {
    BigUint::from(v.as_u64().expect("a natural number"))
}

fn usize_of(v: &Value) -> usize {
    v.as_u64().expect("a natural number") as usize
}

/// A JSON element `{perm, v}` of `S₃ × ℤ/2`, in Strata's convention.
fn elt(spec: &ColumnarSpec, e: &Value) -> Elt {
    let p: Vec<usize> = e["perm"].as_array().unwrap().iter().map(usize_of).collect();
    element(spec, [p[0], p[1], p[2]], e["v"].as_bool().unwrap())
}

fn subgroup(spec: &ColumnarSpec, c: &Value) -> Subgroup {
    let els: Vec<Elt> = c["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| elt(spec, e))
        .collect();
    Subgroup::from_elements(spec.group(), &els).expect("a subgroup")
}

/// How many layers to enumerate in a test, by `q` (the counting identities
/// are tested for every `n` of the data).
fn enumeration_limit(q: usize) -> usize {
    match q {
        0..=3 => 9,
        4..=6 => 6,
        _ => 5,
    }
}

// ---------------------------------------------------------------------------
// The group S3 x Z/2
// ---------------------------------------------------------------------------

#[test]
fn element_classes_match_strata() {
    let d = data();
    for o in [OptionType::Planar, OptionType::Buckled] {
        let spec = jam::jam_spec(o);
        let classes = spec.element_classes();
        let json = d["element_classes"].as_array().unwrap();
        assert_eq!(classes.len(), json.len());
        for (c, j) in classes.iter().zip(json) {
            assert_eq!(c.name, j["name"].as_str().unwrap());
            assert_eq!(c.elements.len(), usize_of(&j["size"]));
            assert!(c.elements.contains(&elt(&spec, &j["rep"])), "{}", c.name);
        }
    }
}

#[test]
fn subgroup_classes_and_table_of_marks_match_strata() {
    let d = data();
    let spec = jam::jam_spec(OptionType::Buckled);
    let classes = spec.subgroup_classes();
    let json = d["subgroup_classes"].as_array().unwrap();
    assert_eq!(classes.len(), json.len());
    for (c, j) in classes.iter().zip(json) {
        assert_eq!(c.name, j["name"].as_str().unwrap());
        assert_eq!(c.order(), usize_of(&j["order"]));
        assert_eq!(c.representative, subgroup(&spec, j), "{}", c.name);
        // Homospheric: the class contains an element turning the stack over.
        let homospheric = c.representative.elements().iter().any(|&g| spec.flips(g));
        assert_eq!(
            homospheric,
            j["homospheric"].as_bool().unwrap(),
            "{}",
            c.name
        );
    }
    let m = table_of_marks(spec.group(), &classes);
    let jm: Vec<Vec<u64>> = d["table_of_marks"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| {
            row.as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_u64().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(m, jm);
}

// ---------------------------------------------------------------------------
// The eight JAM options, n = 2..16
// ---------------------------------------------------------------------------

fn options() -> Vec<(JamOption, Value)> {
    data()["options"]
        .as_array()
        .unwrap()
        .iter()
        .map(|o| {
            let opt = JamOption::parse(o["laminar"].as_str().unwrap()).expect("known option");
            assert_eq!(opt.strata_name(), o["strata"].as_str().unwrap());
            assert_eq!(opt.number() as u64, o["option"].as_u64().unwrap());
            (opt, o.clone())
        })
        .collect()
}

#[test]
fn q_matches_strata() {
    for (opt, o) in options() {
        let rs = opt.row_system(None).unwrap();
        assert_eq!(rs.q(), usize_of(&o["q"]), "{opt:?}");
        // One orbit of rows: the rows are generated by one base row.
        assert_eq!(rs.row_orbits().len(), 1, "{opt:?}");
    }
}

#[test]
fn counts_by_profile_match_strata_for_every_n() {
    let d = data();
    for (opt, o) in options() {
        let rs = opt.row_system(None).unwrap();
        let spec = rs.spec();
        let classes = spec.subgroup_classes();
        let json_subgroups: Vec<Subgroup> = d["subgroup_classes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|c| subgroup(spec, c))
            .collect();
        let reps: Vec<Elt> = d["element_classes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|c| elt(spec, &c["rep"]))
            .collect();
        for v in o["values"].as_array().unwrap() {
            let n = usize_of(&v["n"]);
            let tag = format!("{opt:?} n={n}");
            assert_eq!(orbits(&rs, n), big(&v["orbits"]), "{tag}");
            assert_eq!(burnside_sum(&rs, n), big(&v["burnside_sum"]), "{tag}");
            for (g, f) in reps.iter().zip(v["fixed_by_class"].as_array().unwrap()) {
                assert_eq!(
                    fixed_count(&rs, *g, n),
                    big(f),
                    "{tag} fixed by {}",
                    spec.group().label(*g)
                );
            }
            for (h, m) in json_subgroups.iter().zip(v["marks"].as_array().unwrap()) {
                assert_eq!(mark(&rs, h, n), big(m), "{tag} mark");
            }
            let types = orbit_types(&rs, &classes, n);
            let json_types: Vec<BigUint> = v["orbit_types"]
                .as_array()
                .unwrap()
                .iter()
                .map(big)
                .collect();
            assert_eq!(types, json_types, "{tag} orbit types");
            assert_eq!(achiral(&rs, n), big(&v["achiral"]), "{tag} achiral");
            assert_eq!(
                chiral_pairs(&rs, n),
                big(&v["chiral_pairs"]),
                "{tag} chiral pairs"
            );
        }
    }
}

/// `|Fix(g)|` by brute force on all `qⁿ` chains, for every element (not
/// only class representatives): this tests the action itself, element by
/// element, in Strata's convention.
#[test]
fn fixed_points_by_brute_force_match_strata() {
    for (opt, o) in options() {
        let rs = opt.row_system(None).unwrap();
        let q = rs.q() as u16;
        for v in o["values"].as_array().unwrap() {
            let n = usize_of(&v["n"]);
            if (q as usize).pow(n as u32) > 25_000 {
                continue;
            }
            let mut fixed: HashMap<Elt, u64> = HashMap::new();
            let mut c = vec![0u16; n];
            loop {
                for g in rs.group().elements() {
                    if act(&rs, g, &c) == c {
                        *fixed.entry(g).or_default() += 1;
                    }
                }
                // Next chain.
                let mut i = 0;
                while i < n {
                    c[i] += 1;
                    if c[i] < q {
                        break;
                    }
                    c[i] = 0;
                    i += 1;
                }
                if i == n {
                    break;
                }
            }
            for g in rs.group().elements() {
                let f = fixed.get(&g).copied().unwrap_or(0);
                assert_eq!(BigUint::from(f), fixed_count(&rs, g, n), "{opt:?} n={n}");
            }
        }
    }
}

/// Enumeration by canonical augmentation gives the same materials, orbit
/// types and achiral counts as Strata.
#[test]
fn enumeration_matches_strata() {
    for (opt, o) in options() {
        let rs = opt.row_system(None).unwrap();
        let spec = rs.spec();
        let classes = spec.subgroup_classes();
        let limit = enumeration_limit(rs.q());
        for v in o["values"].as_array().unwrap() {
            let n = usize_of(&v["n"]);
            if n > limit {
                continue;
            }
            let tag = format!("{opt:?} n={n}");
            let mut count = 0u64;
            let mut types = vec![0u64; classes.len()];
            let mut ach = 0u64;
            for_each_material(&rs, n, None, |c| {
                count += 1;
                assert_eq!(kappa(&rs, c), c, "{tag}: not canonical");
                let st = stabilizer(&rs, c);
                types[class_of(&classes, &st).expect("a class")] += 1;
                if st.elements().iter().any(|&g| spec.flips(g)) {
                    ach += 1;
                }
            });
            assert_eq!(BigUint::from(count), big(&v["orbits"]), "{tag}");
            let json_types: Vec<u64> = v["orbit_types"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_u64().unwrap())
                .collect();
            assert_eq!(types, json_types, "{tag} orbit types");
            assert_eq!(BigUint::from(ach), big(&v["achiral"]), "{tag} achiral");
            assert_eq!(count_by_enumeration(&rs, n, None), count, "{tag} parallel");
        }
    }
}

/// Theorem 1 of *Growing as Pruning*: the fiber is constant on orbits.
#[test]
fn fiber_is_constant_on_orbits() {
    for opt in JamOption::ALL {
        let rs = opt.row_system(None).unwrap();
        for c in augment_to(&rs, 3, None) {
            let f = fiber(&rs, &c, None);
            for g in rs.group().elements() {
                assert_eq!(fiber(&rs, &act(&rs, g, &c), None), f, "{opt:?}");
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Heterostacks, counted by composition, n = 1..16
// ---------------------------------------------------------------------------

/// A row of the export: `[+0,*0,(+1-1)]` (JAM tokens) or
/// `[Fe,Se_up,Fe,Se_down]` (PbO vertical slots: in the plane, above,
/// below).
fn json_row(s: &str) -> Vec<laminar_core::Token> {
    let inner = s.trim_start_matches('[').trim_end_matches(']');
    let text: String = inner
        .split(',')
        .map(|t| {
            if let Some(a) = t.strip_suffix("_up") {
                format!("+{a}")
            } else if let Some(a) = t.strip_suffix("_down") {
                format!("-{a}")
            } else if t.starts_with(['+', '-', '*', '(']) {
                t.to_string()
            } else {
                format!("*{t}")
            }
        })
        .collect();
    parse_tokens(&text).expect("a row of the export")
}

fn hetero_system(h: &Value) -> RowSystem<ColumnarSpec> {
    let spec = match h["cell"].as_str().unwrap() {
        "JAM" => jam::jam_spec(OptionType::Buckled),
        "PbO" => pbo::pbo_spec(),
        other => panic!("unknown cell {other}"),
    };
    assert_eq!(spec.group().order(), usize_of(&h["group_order"]));
    let kinds = vec![
        (
            "unmarked".to_string(),
            vec![json_row(h["unmarked"].as_str().unwrap())],
        ),
        (
            "marked".to_string(),
            vec![json_row(h["marked"].as_str().unwrap())],
        ),
    ];
    RowSystem::with_kinds(Arc::new(spec), kinds).unwrap()
}

#[test]
fn heterostacks_match_strata() {
    for h in data()["heterostacks"].as_array().unwrap() {
        let rs = hetero_system(h);
        let name = h["name"].as_str().unwrap();
        for v in h["values"].as_array().unwrap() {
            let n = usize_of(&v["n"]);
            let p = composition_polynomial(&rs, n);
            // Coefficient of X^m: m layers of the marked kind.
            let coeffs: Vec<BigUint> = (0..=n)
                .map(|m| p.coeff(&[(n - m) as u32, m as u32]))
                .collect();
            let json: Vec<BigUint> = v["coeffs"].as_array().unwrap().iter().map(big).collect();
            assert_eq!(coeffs, json, "{name} n={n}");
            assert_eq!(p.total(), big(&v["orbits"]), "{name} n={n}");
            assert_eq!(
                orbits(&rs, n),
                big(&v["orbits"]),
                "{name} n={n} (all kinds)"
            );
            if n <= 3 {
                let by_enum = composition_by_enumeration(&rs, n, None);
                for (m, c) in json.iter().enumerate() {
                    let got = by_enum
                        .get(&vec![(n - m) as u32, m as u32])
                        .copied()
                        .unwrap_or(0);
                    assert_eq!(BigUint::from(got), *c, "{name} n={n} m={m} (enumeration)");
                }
            }
        }
    }
}

/// The ends of the heterostack polynomials are single-kind counts: JAM
/// (`coeffs[0]` of 1H/Janus is BPL ≅ option 5, `coeffs[n]` is BBU ≅ option
/// 7) and the PbO-type layers (`orbits_fese`, `orbits_janus`).
#[test]
fn heterostack_ends_are_single_kind_counts() {
    let d = data();
    let hs = d["heterostacks"].as_array().unwrap();
    let find = |name: &str| hs.iter().find(|h| h["name"] == name).unwrap();
    let ends = |name: &str, n: usize| -> (BigUint, BigUint) {
        let v = &find(name)["values"].as_array().unwrap()[n - 1];
        let c = v["coeffs"].as_array().unwrap();
        (big(&c[0]), big(&c[n]))
    };
    let oneh = JamOption::OneH.row_system(None).unwrap();
    let janus = JamOption::Janus1H.row_system(None).unwrap();
    let fese = PboOption::FeSe.row_system().unwrap();
    let fete = PboOption::FeTe.row_system().unwrap();
    let pj = PboOption::Janus.row_system().unwrap();
    for n in 1..=16 {
        let (lo, hi) = ends("1H/Janus1H", n);
        assert_eq!(orbits(&oneh, n), lo, "1H n={n}");
        assert_eq!(orbits(&janus, n), hi, "Janus 1H n={n}");
        let (lo, hi) = ends("FeSe/FeTe", n);
        assert_eq!(orbits(&fese, n), lo, "FeSe n={n}");
        assert_eq!(orbits(&fete, n), hi, "FeTe n={n}");
        let (_, hi) = ends("FeSe/JanusFeSeTe", n);
        assert_eq!(orbits(&pj, n), hi, "Janus FeSeTe n={n}");
    }
}

// ---------------------------------------------------------------------------
// Close packing
// ---------------------------------------------------------------------------

#[test]
fn close_packed_open_stacks_match_strata() {
    let rs = close_packed::positions(None);
    let rule = close_packed::rule(&rs);
    for v in data()["close_packed"]["open"].as_array().unwrap() {
        let n = usize_of(&v["n"]);
        assert_eq!(orbits_adj(&rs, &rule, n), big(&v["stacks"]), "n={n}");
        if n <= 12 {
            let k = count_by_enumeration(&rs, n, Some(&rule));
            assert_eq!(BigUint::from(k), big(&v["stacks"]), "n={n} (enumeration)");
            // Achiral stacks by walks = by enumeration (stabilizer turns over).
            let mut ach = 0u64;
            for_each_material(&rs, n, Some(&rule), |c| {
                if stabilizer(&rs, c).elements().iter().any(|&g| rs.flips(g)) {
                    ach += 1;
                }
            });
            assert_eq!(
                laminar_core::adjacency::achiral_adj(&rs, &rule, n),
                BigUint::from(ach),
                "n={n} achiral"
            );
        }
    }
}

#[test]
fn close_packed_polytypes_match_strata() {
    let rs = close_packed::positions(None);
    let rule = close_packed::rule(&rs);
    for v in data()["close_packed"]["polytypes"].as_array().unwrap() {
        let k = usize_of(&v["k"]);
        let barlow = PeriodicSystem::new(&rs, k, PeriodGroup::Dihedral);
        let polar = PeriodicSystem::new(&rs, k, PeriodGroup::Cyclic);
        assert_eq!(barlow.group().order(), 12 * k);
        assert_eq!(polar.group().order(), 6 * k);
        assert_eq!(
            barlow.orbits(Some(&rule)),
            big(&v["barlow"]),
            "Barlow k={k}"
        );
        assert_eq!(polar.orbits(Some(&rule)), big(&v["polar"]), "polar k={k}");
        if k <= 10 {
            assert_eq!(
                BigUint::from(barlow.polytypes(Some(&rule)).len()),
                big(&v["barlow"]),
                "Barlow k={k} (enumeration)"
            );
            assert_eq!(
                BigUint::from(polar.polytypes(Some(&rule)).len()),
                big(&v["polar"]),
                "polar k={k} (enumeration)"
            );
        }
    }
}

/// Without a rule, the open close-packed count by profile is not the
/// constrained one; with the rule `≠`, Burnside by walks and enumeration
/// agree for every element (a check of the walk formulas on each `g`).
#[test]
fn walks_match_brute_force_on_each_element() {
    use laminar_core::adjacency::fixed_count_adj;
    for opt in [JamOption::PL, JamOption::BU, JamOption::OneH] {
        let rs = opt.row_system(None).unwrap();
        let rule = Adjacency::not_equal(&rs);
        let q = rs.q() as u16;
        for n in 1..=5usize {
            for g in rs.group().elements() {
                let mut count = 0u64;
                let mut c = vec![0u16; n];
                loop {
                    if rule.accepts(&c) && act(&rs, g, &c) == c {
                        count += 1;
                    }
                    let mut i = 0;
                    while i < n {
                        c[i] += 1;
                        if c[i] < q {
                            break;
                        }
                        c[i] = 0;
                        i += 1;
                    }
                    if i == n {
                        break;
                    }
                }
                assert_eq!(
                    fixed_count_adj(&rs, &rule, g, n),
                    BigUint::from(count),
                    "{opt:?} n={n}"
                );
            }
        }
    }
}

/// The periodic fixed-point formulas (twisted blocks, reflections cut
/// open) against brute force, element by element, with and without a rule.
#[test]
fn periodic_fixed_points_match_brute_force() {
    for opt in [JamOption::PL, JamOption::BU] {
        let rs = opt.row_system(None).unwrap();
        let rule = Adjacency::not_equal(&rs);
        for k in 1..=6usize {
            for kind in [PeriodGroup::Dihedral, PeriodGroup::Cyclic] {
                let ps = PeriodicSystem::new(&rs, k, kind);
                for h in ps.group().elements() {
                    for r in [None, Some(&rule)] {
                        let mut count = 0u64;
                        ps.for_each_chain(r, |c| {
                            if ps.act(h, c) == c {
                                count += 1;
                            }
                        });
                        assert_eq!(
                            ps.fixed_count(r, h),
                            BigUint::from(count),
                            "{opt:?} k={k} {kind:?} {}",
                            ps.group().label(h)
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn profiles_have_one_entry_per_element() {
    let rs = JamOption::BBU.row_system(None).unwrap();
    assert_eq!(profiles(&rs).len(), 12);
}
