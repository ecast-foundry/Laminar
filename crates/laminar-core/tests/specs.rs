//! Laminar's specs are Strata's, element by element.
//!
//! The `specs` block of `strata-jam.json` (Strata's `Export.lean`) lists,
//! for each spec, the elements of `G`, the product, the action on the sites
//! (`siteAct`), on the tokens (`tokenAct`, over the whole alphabet) and
//! whether each element flips the stack (`IsFlip ε`). Equal counts do not
//! show equal specs (the adjacent-planar and diagonal-buckled square
//! options count alike and are not isomorphic); this test does.
//!
//! The displacement cell (`pbo/lateral`) has 31 tokens, among them atoms
//! displaced in the plane (`*Fe@+x`), which `C₂z` moves although it fixes
//! the sites.
//!
//! Elements are matched by their action on the sites and on the layers,
//! which determines them in JAM and on the square and rectangular cells; on
//! the PbO-type cell that action is not faithful (`C2z` fixes the sites), so
//! they are matched by their label `(s,R)·mz`.

use laminar_core::instances::jam::{jam_spec, OptionType};
use laminar_core::instances::pbo::{pbo_lateral_spec, pbo_spec};
use laminar_core::instances::square::{rect_spec, sq_spec};
use laminar_core::token::parse_tokens;
use laminar_core::{ColumnarSpec, Elt, Spec, Token};
use serde_json::Value;

fn data() -> Value {
    serde_json::from_str(include_str!("data/strata-jam.json")).expect("valid JSON")
}

fn usizes(v: &Value) -> Vec<usize> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap() as usize)
        .collect()
}

fn spec(name: &str) -> ColumnarSpec {
    match name {
        "jam/planar" => jam_spec(OptionType::Planar),
        "jam/buckled" => jam_spec(OptionType::Buckled),
        "sq/planar" => sq_spec(OptionType::Planar),
        "sq/buckled" => sq_spec(OptionType::Buckled),
        "rect/planar" => rect_spec(OptionType::Planar),
        "rect/buckled" => rect_spec(OptionType::Buckled),
        "pbo/vertical" => pbo_spec(),
        "pbo/lateral" => pbo_lateral_spec(),
        other => panic!("unknown spec {other}"),
    }
}

/// Laminar's element for Strata's element `i`.
fn matching(spec: &ColumnarSpec, sp: &Value, i: usize) -> Elt {
    let e = &sp["elements"][i];
    if let Some(s) = e.get("s") {
        let label = format!(
            "({},{}){}",
            s.as_str().unwrap(),
            e["R"].as_str().unwrap(),
            if e["mz"].as_bool().unwrap() {
                "·mz"
            } else {
                ""
            }
        );
        return spec
            .group()
            .elements()
            .find(|&g| spec.group().label(g) == label)
            .unwrap_or_else(|| panic!("{}: no element {label}", spec.name()));
    }
    let sites = usizes(&sp["site_act"][i]);
    let flips = sp["flips"][i].as_bool().unwrap();
    spec.group()
        .elements()
        .find(|&g| spec.site_act(g) == sites.as_slice() && spec.flips(g) == flips)
        .unwrap_or_else(|| panic!("{}: no element {e}", spec.name()))
}

#[test]
fn specs_match_strata() {
    let d = data();
    let specs = d["specs"].as_array().unwrap();
    assert_eq!(specs.len(), 8);
    for sp in specs {
        let name = sp["name"].as_str().unwrap();
        let spec = spec(name);
        let order = sp["group_order"].as_u64().unwrap() as usize;
        assert_eq!(spec.name(), name);
        assert_eq!(
            spec.r(),
            sp["sites"].as_u64().unwrap() as usize,
            "{name}: sites"
        );
        assert_eq!(spec.group().order(), order, "{name}: |G|");

        let els: Vec<Elt> = (0..order).map(|i| matching(&spec, sp, i)).collect();
        let mut distinct = els.clone();
        distinct.sort();
        distinct.dedup();
        assert_eq!(distinct.len(), order, "{name}: a bijection of elements");
        assert_eq!(
            Some(els[0]),
            spec.group().elements().next(),
            "{name}: element 0 is the identity"
        );

        let tokens: Vec<Token> = sp["tokens"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| {
                let v = parse_tokens(t.as_str().unwrap()).expect("a token");
                assert_eq!(v.len(), 1);
                v[0].clone()
            })
            .collect();

        for (i, &g) in els.iter().enumerate() {
            let label = spec.group().label(g).to_string();
            assert_eq!(
                spec.site_act(g),
                usizes(&sp["site_act"][i]).as_slice(),
                "{name} {label}: site action"
            );
            assert_eq!(
                spec.flips(g),
                sp["flips"][i].as_bool().unwrap(),
                "{name} {label}: flip"
            );
            let images = usizes(&sp["token_act"][i]);
            for (t, &k) in tokens.iter().zip(&images) {
                assert_eq!(spec.token_act(g, t), tokens[k], "{name} {label}: token {t}");
            }
            let row = usizes(&sp["mul"][i]);
            for (j, &h) in els.iter().enumerate() {
                assert_eq!(
                    spec.group().mul(g, h),
                    els[row[j]],
                    "{name}: {label} · {}",
                    spec.group().label(h)
                );
            }
        }
    }
}
