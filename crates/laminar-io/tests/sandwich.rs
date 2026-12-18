//! A `.sandwich` file keeps its promise: the motion of `g`, applied to the
//! atoms of the given chain, gives the atoms of `g · c`, a member of the
//! orbit; and its elements are named as the symmetries they are.

use std::collections::HashMap;

use laminar_core::InstanceId;
use laminar_io::{to_sandwich, Lattice, Mode, ReferenceCell, Spacing, DEFAULT_VACUUM};
use serde_json::Value;

fn cell(id: &InstanceId, names: &[String]) -> ReferenceCell {
    let lattice = match id {
        InstanceId::Jam(_) | InstanceId::Cp => Lattice::Hexagonal,
        InstanceId::Sq(_) | InstanceId::Pbo(_) => Lattice::Square,
        InstanceId::Rect(_) => Lattice::Rectangular { b: 4.1 },
    };
    ReferenceCell {
        a: 3.0,
        spacing: Spacing::Uniform(6.0),
        z_up: 1.2,
        z_down: -1.2,
        heights: HashMap::new(),
        vacuum: DEFAULT_VACUUM,
        shift: 0.3,
        species_map: names.iter().map(|n| (n.clone(), format!("X{n}"))).collect(),
        lattice,
    }
}

fn sandwich(name: &str, c: &[u16], mode: Mode) -> Value {
    let id = InstanceId::parse(name).unwrap();
    let inst = id.build(None).unwrap();
    let mut names: Vec<String> = Vec::new();
    for row in inst.rows.rows() {
        for t in row {
            for a in t.atoms() {
                if !names.iter().any(|n| **n == **a) {
                    names.push(a.to_string());
                }
            }
        }
    }
    let text = to_sandwich(&inst, &cell(&id, &names), c, mode, name).unwrap();
    serde_json::from_str(&text).unwrap()
}

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap()
}

fn key(atoms: impl Iterator<Item = (String, [f64; 3])>) -> Vec<(String, [i64; 3])> {
    let mut v: Vec<_> = atoms
        .map(|(s, p)| {
            let r = |x: f64| (((x - x.floor()) * 1e6).round() as i64) % 1_000_000;
            (s, [r(p[0]), r(p[1]), r(p[2])])
        })
        .collect();
    v.sort();
    v
}

fn atoms_of(member: &Value) -> Vec<(String, [f64; 3])> {
    member["atoms"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| {
            let p = &a["frac"];
            (
                a["species"].as_str().unwrap().to_string(),
                [f(&p[0]), f(&p[1]), f(&p[2])],
            )
        })
        .collect()
}

/// Every element carries the given chain onto the member it names.
fn check(doc: &Value) {
    let els = doc["group"]["elements"].as_array().unwrap();
    let members = doc["members"].as_array().unwrap();
    let given = &members[doc["material"]["given"].as_u64().unwrap() as usize];
    let source = atoms_of(given);
    let mut seen = vec![false; els.len()];
    for m in members {
        let target = key(atoms_of(m).into_iter());
        for i in m["elements"].as_array().unwrap() {
            let i = i.as_u64().unwrap() as usize;
            seen[i] = true;
            let fr = &els[i]["frac"];
            let moved = source.iter().map(|(s, p)| {
                let q: [f64; 3] = std::array::from_fn(|r| {
                    (0..3).map(|k| f(&fr[r][k]) * p[k]).sum::<f64>() + f(&fr[r][3])
                });
                (s.clone(), q)
            });
            assert_eq!(
                key(moved),
                target,
                "{}: {} does not carry {} to {}",
                doc["instance"]["name"],
                els[i]["label"],
                given["chain"],
                m["chain"]
            );
        }
    }
    assert!(seen.iter().all(|&s| s), "every element names one member");
    let order = doc["group"]["order"].as_u64().unwrap() as usize;
    let stab = doc["material"]["stabilizer"].as_array().unwrap().len();
    assert_eq!(members.len() * stab, order, "orbit-stabilizer");
}

#[test]
fn every_motion_carries_the_given_chain_to_its_image() {
    for id in InstanceId::all() {
        let name = id.name();
        let q = id.build(None).unwrap().rows.q() as u16;
        for c in [vec![0, q - 1], vec![q - 1, 0, q / 2]] {
            for mode in [Mode::Slab, Mode::Bulk] {
                check(&sandwich(&name, &c, mode));
            }
        }
    }
}

fn op_of<'a>(doc: &'a Value, label: &str) -> &'a Value {
    &doc["group"]["elements"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["label"] == label)
        .unwrap_or_else(|| panic!("no element {label}"))["op"]
}

#[test]
fn elements_are_named_as_symmetries() {
    // JAM: turning the stack over is the mirror z ↦ −z.
    let one_h = sandwich("OneH", &[0, 1], Mode::Slab);
    let v = op_of(&one_h, "v");
    assert_eq!(v["symbol"], "m");
    assert_eq!(v["normal"], serde_json::json!([0.0, 0.0, 1.0]));
    // Square: r1 turns the sites by a quarter turn about z.
    let sq = sandwich("sq:adjB", &[0, 1], Mode::Slab);
    let r1 = op_of(&sq, "r1");
    assert_eq!(r1["symbol"], "4");
    assert_eq!(r1["axis"], serde_json::json!([0.0, 0.0, 1.0]));
    // PbO with displaced Fe: C₂z fixes the sites and is a half turn.
    let polar = sandwich("pbo:polar", &[0, 1], Mode::Slab);
    let c2z = op_of(&polar, "(r0,r2)");
    assert_eq!(c2z["symbol"], "2");
    assert_eq!(c2z["axis"], serde_json::json!([0.0, 0.0, 1.0]));
    // The identity.
    assert_eq!(op_of(&polar, "(r0,r0)")["symbol"], "1");
    // The file says what it holds.
    assert_eq!(polar["format"], "sandwich");
    assert_eq!(polar["version"], 1);
    assert_eq!(polar["instance"]["spec"], "pbo/lateral");
    assert_eq!(polar["cell"]["mode"], "slab");
    assert_eq!(polar["material"]["canonical"], 0);
}

/// The sites are where the columns are: each atom sits on the site of its
/// column (up to its lateral displacement), and each element moves the sites
/// as its `site_act` says, so a viewer can draw the columns, empty ones too.
#[test]
fn sites_are_the_columns_and_the_group_moves_them() {
    let near = |u: f64, v: f64| {
        let d = (u - v).rem_euclid(1.0);
        d < 1e-6 || d > 1.0 - 1e-6
    };
    for id in InstanceId::all() {
        let name = id.name();
        let q = id.build(None).unwrap().rows.q() as u16;
        let doc = sandwich(&name, &[0, q - 1], Mode::Slab);
        let sites: Vec<[f64; 2]> = doc["cell"]["sites"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| [f(&s[0]), f(&s[1])])
            .collect();
        assert_eq!(
            sites.len() as u64,
            doc["instance"]["sites"].as_u64().unwrap(),
            "{name}"
        );
        for m in doc["members"].as_array().unwrap() {
            for a in m["atoms"].as_array().unwrap() {
                if a["token"].as_str().unwrap().contains('@') {
                    continue;
                }
                let s = sites[a["site"].as_u64().unwrap() as usize];
                let p = &a["frac"];
                assert!(near(f(&p[0]), s[0]) && near(f(&p[1]), s[1]), "{name}: {a}");
            }
        }
        for el in doc["group"]["elements"].as_array().unwrap() {
            let fr = &el["frac"];
            let act = el["site_act"].as_array().unwrap();
            for (j, s) in sites.iter().enumerate() {
                let p = [s[0], s[1], 0.5];
                let img: [f64; 2] = std::array::from_fn(|r| {
                    (0..3).map(|k| f(&fr[r][k]) * p[k]).sum::<f64>() + f(&fr[r][3])
                });
                let t = sites[act[j].as_u64().unwrap() as usize];
                assert!(
                    near(img[0], t[0]) && near(img[1], t[1]),
                    "{name}: {} sends site {j} to {img:?}, not to site {}",
                    el["label"],
                    act[j]
                );
            }
        }
    }
}
