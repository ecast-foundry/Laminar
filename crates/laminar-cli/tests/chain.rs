//! Integration tests for `chain` and `orbit`: one chain, its canonical
//! form, its orbit, in both syntaxes, and its export.

use assert_cmd::Command;

fn laminar() -> Command {
    let mut c = Command::cargo_bin("laminar").unwrap();
    c.arg("--no-config");
    c
}

fn json(args: &[&str]) -> serde_json::Value {
    let out = laminar().args(args).output().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

#[test]
fn chain_reports_both_syntaxes_and_the_canonical_form() {
    let j = json(&["chain", "*j+0(+k-k)/+0*j(+k-k)", "-o", "OneH", "--json"]);
    assert_eq!(j["chain"]["rows"], "*j+0(+k-k)/+0*j(+k-k)");
    assert_eq!(j["chain"]["columns"], "*j+0/+0*j/(+k-k)(+k-k)");
    assert_eq!(j["canonical"]["rows"], "+0*j(+k-k)/*j+0(+k-k)");
    assert_eq!(j["is_canonical"], false);
    assert_eq!(j["stabilizer"]["class"], "U4");
    assert_eq!(j["stabilizer"]["orbit_size"], 6);
    assert_eq!(j["stabilizer"]["achiral"], true);
    assert_eq!(j["word"]["class"], "pP");
}

#[test]
fn chain_reads_jam_columns() {
    let rows = json(&["chain", "+0*j(+k-k)/*j+0(+k-k)", "-o", "OneH", "--json"]);
    let cols = json(&[
        "chain",
        "+0*j/*j+0/(+k-k)(+k-k)",
        "-o",
        "OneH",
        "--syntax",
        "columns",
        "--json",
    ]);
    assert_eq!(rows["chain"], cols["chain"]);
    assert_eq!(rows["canonical"], cols["canonical"]);
}

#[test]
fn chain_rejects_invalid_rows() {
    laminar()
        .args(["chain", "+0+j+j/+0*j(+k-k)", "-o", "PL"])
        .assert()
        .failure()
        .stderr(predicates::str::contains("not a valid row"));
}

#[test]
fn chain_rejects_broken_adjacency() {
    laminar()
        .args(["chain", "AAB", "-o", "cp"])
        .assert()
        .failure()
        .stderr(predicates::str::contains("rule"));
}

#[test]
fn chain_exports_one_structure() {
    use std::io::Write;
    let mut cell = tempfile::NamedTempFile::new().unwrap();
    writeln!(
        cell,
        "a = 3.16\nd = 6.15\nz_up = 1.56\nz_down = -1.56\n[species_map]\nj = \"Mo\"\nk = \"S\""
    )
    .unwrap();
    let out = laminar()
        .args([
            "chain",
            "*j+0(+k-k)/+0*j(+k-k)",
            "-o",
            "OneH",
            "-e",
            "cif",
            "--reference-cell",
            cell.path().to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let cif = String::from_utf8(out.stdout).unwrap();
    assert_eq!(cif.lines().filter(|l| l.starts_with("Mo")).count(), 2);
    assert_eq!(cif.lines().filter(|l| l.starts_with("S")).count(), 4);
    // An open stack: a slab (6.15 + 2·1.56 Å of atoms, 15 Å of vacuum).
    assert!(cif.contains("# slab of 2 layers"));
    assert!(cif.contains("_cell_length_c     24.2700"));

    // --bulk: the periodic crystal of period 2, with a warning.
    let out = laminar()
        .args([
            "chain",
            "*j+0(+k-k)/+0*j(+k-k)",
            "-o",
            "OneH",
            "-e",
            "cif",
            "--bulk",
            "--reference-cell",
            cell.path().to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let cif = String::from_utf8(out.stdout).unwrap();
    assert!(cif.contains("_cell_length_c     12.3000"));
    assert!(String::from_utf8(out.stderr)
        .unwrap()
        .contains("not the counted"));
}

#[test]
fn polytypes_export_bulk() {
    use std::io::Write;
    let mut cell = tempfile::NamedTempFile::new().unwrap();
    writeln!(cell, "a = 2.5\nd = 2.05\nz_up = 0\nz_down = 0").unwrap();
    let out_dir = tempfile::tempdir().unwrap();
    let out = laminar()
        .args([
            "polytypes",
            "-o",
            "cp",
            "--atoms",
            "Si",
            "-k",
            "4",
            "-e",
            "cif",
            "--output",
            out_dir.path().to_str().unwrap(),
            "--reference-cell",
            cell.path().to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    // Close packing, k = 4: 2H (period 2) and 4H, Barlow's count.
    let mut files: Vec<_> = std::fs::read_dir(out_dir.path())
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    files.sort();
    assert_eq!(files.len(), 2);
    for f in files {
        let cif = std::fs::read_to_string(f).unwrap();
        assert!(cif.contains("# bulk, period 4 layers"));
        assert!(cif.contains("_cell_length_c     8.2000"));
    }
}

#[test]
fn chain_exports_the_canonical_form_in_columns() {
    laminar()
        .args([
            "chain",
            "*j+0(+k-k)/+0*j(+k-k)",
            "-o",
            "OneH",
            "-e",
            "stdout",
            "--canonical",
            "--to",
            "columns",
        ])
        .assert()
        .success()
        .stdout("+0*j/*j+0/(+k-k)(+k-k)\n");
}

#[test]
fn orbit_lists_every_chain_once() {
    let j = json(&["orbit", "+0*j(+k-k)/*j(+k-k)+0", "-o", "OneH", "--json"]);
    let members = j["members"].as_array().unwrap();
    // A chiral chain with trivial stabilizer: |G| = 12 chains.
    assert_eq!(j["size"], 12);
    assert_eq!(members.len(), 12);
    let mut chains: Vec<&str> = members
        .iter()
        .map(|m| m["chain"].as_str().unwrap())
        .collect();
    chains.sort();
    chains.dedup();
    assert_eq!(chains.len(), 12, "the members are distinct");
    assert_eq!(members[0]["canonical"], true);
    // Each member is produced by |Stab| = 1 element; all 12 elements appear.
    let total: usize = members
        .iter()
        .map(|m| m["elements"].as_array().unwrap().len())
        .sum();
    assert_eq!(total, 12);
}

#[test]
fn orbit_members_are_equivalent_and_share_the_canonical_form() {
    let j = json(&["orbit", "ABAC", "-o", "cp", "--json"]);
    let canonical =
        json(&["chain", "ABAC", "-o", "cp", "--json"])["canonical"]["positions"].clone();
    for m in j["members"].as_array().unwrap() {
        let c = json(&["chain", m["chain"].as_str().unwrap(), "-o", "cp", "--json"]);
        assert_eq!(c["canonical"]["positions"], canonical);
    }
}

#[test]
fn orbit_in_columns_chains_only() {
    let out = laminar()
        .args([
            "orbit",
            "+0+j+j",
            "-o",
            "PL",
            "--to",
            "columns",
            "--chains-only",
        ])
        .output()
        .unwrap();
    let s = String::from_utf8(out.stdout).unwrap();
    assert_eq!(s.lines().count(), 3);
}

#[test]
fn count_table_matches_materials() {
    let j = json(&["count", "-o", "BU", "-n", "2..5", "--types", "--json"]);
    let v = j["values"].as_array().unwrap();
    assert_eq!(v.len(), 4);
    assert_eq!(v[3]["orbits"], 666);
    let types: u64 = v[3]["orbit_types"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap())
        .sum();
    assert_eq!(types, 666);
}

#[test]
fn polytypes_of_close_packing() {
    let j = json(&["polytypes", "-k", "6", "--json"]);
    let p = &j["periods"][0];
    assert_eq!(p["count"], 4);
    let abc: Vec<&str> = p["polytypes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| t["abc"].as_str().unwrap())
        .collect();
    assert!(abc.contains(&"ABCABC"));
    assert!(abc.contains(&"ABABAB"));
}

#[test]
fn hetero_polynomial() {
    let j = json(&[
        "hetero", "--kind", "OneH", "--kind", "Janus1H", "-n", "2", "--json",
    ]);
    assert_eq!(j["values"][0]["total"], 33);
    assert_eq!(j["values"][0]["polynomial"], "5 X0^2 + 12 X0 X1 + 16 X1^2");
}

#[test]
fn hetero_close_packed() {
    // Open stacks: Strata's cpHetero_open; one kind gives cp_count.
    let j = json(&[
        "hetero",
        "--kind",
        "cp=Cu",
        "--kind",
        "cp=Ag",
        "-n",
        "4",
        "--composition",
        "2,2",
        "--json",
    ]);
    assert_eq!(j["values"][0]["total"], 36);
    assert_eq!(
        j["values"][0]["polynomial"],
        "3 X0^4 + 8 X0^3 X1 + 14 X0^2 X1^2 + 8 X0 X1^3 + 3 X1^4"
    );
    assert_eq!(j["values"][0]["materials"].as_array().unwrap().len(), 14);
    // Polytypes, Barlow and polar.
    let j = json(&[
        "hetero",
        "--kind",
        "cp=Cu",
        "--kind",
        "cp=Ag",
        "-n",
        "6",
        "--polytypes",
        "--json",
    ]);
    assert_eq!(j["values"][0]["total"], 90);
    let j = json(&[
        "hetero",
        "--kind",
        "cp=Cu",
        "--kind",
        "cp=Ag",
        "-n",
        "4",
        "--polytypes",
        "--polar",
        "--composition",
        "2,2",
        "--json",
    ]);
    assert_eq!(j["values"][0]["materials"].as_array().unwrap().len(), 6);
    // A close-packed kind names one species; --polytypes is for close packing.
    for bad in [
        &["hetero", "--kind", "cp", "--kind", "cp=Ag", "-n", "2"][..],
        &[
            "hetero",
            "--kind",
            "OneH",
            "--kind",
            "Janus1H",
            "-n",
            "2",
            "--polytypes",
        ],
    ] {
        assert!(!laminar().args(bad).output().unwrap().status.success());
    }
}

#[test]
fn hetero_on_a_substrate() {
    // subFeTePoly_two: 5 p₁² + 2 p₂; bulkPoly_two: 10 p₁².
    let j = json(&[
        "hetero",
        "--kind",
        "pbo:fese",
        "--kind",
        "pbo:fete",
        "-n",
        "2",
        "--substrate",
        "pbo:fese",
        "--json",
    ]);
    assert_eq!(j["values"][0]["polynomial"], "7 X0^2 + 10 X0 X1 + 7 X1^2");
    let j = json(&[
        "hetero",
        "--kind",
        "pbo:fese",
        "--kind",
        "pbo:fete",
        "--kind",
        "pbo:janus",
        "--kind",
        "*Fe+Te*Fe-Se",
        "-n",
        "2",
        "--substrate",
        "pbo:fese",
        "--bulk-substrate",
        "--json",
    ]);
    assert_eq!(j["group_order"], 32);
    assert_eq!(j["values"][0]["total"], 160);
    // The materials listed are the stacks up to the stabilizer.
    let j = json(&[
        "hetero",
        "--kind",
        "pbo:fese",
        "--kind",
        "pbo:fete",
        "-n",
        "2",
        "--substrate",
        "pbo:fese",
        "--composition",
        "1,1",
        "--json",
    ]);
    assert_eq!(j["values"][0]["materials"].as_array().unwrap().len(), 10);
}

#[test]
fn hetero_reads_one_chain() {
    let j = json(&[
        "hetero",
        "--kind",
        "cp=Cu",
        "--kind",
        "cp=Ag",
        "-n",
        "3",
        "--chain",
        "*Cu+0+0/+0*Ag+0/*Cu+0+0",
        "--json",
    ]);
    assert_eq!(j["composition"], serde_json::json!([2, 1]));
    assert_eq!(j["orbit_size"], 6);
    assert_eq!(j["achiral"], true);
    // A row in two kinds: the kind word decides.
    let j = json(&[
        "hetero",
        "--kind",
        "+0*X+0",
        "--kind",
        "*X+0+0",
        "-n",
        "2",
        "--chain",
        "*X+0+0/+0*X+0",
        "--kind-word",
        "1,0",
        "--json",
    ]);
    assert_eq!(j["kind_word"], serde_json::json!(["*X+0+0", "+0*X+0"]));
    // The close-packed rule is checked.
    let out = laminar()
        .args(["hetero", "--kind", "cp=Cu", "--kind", "cp=Ag", "-n", "2"])
        .args(["--chain", "*Cu+0+0/*Ag+0+0"])
        .output()
        .unwrap();
    assert!(!out.status.success());
}

#[test]
fn hetero_exports_one_composition() {
    use std::io::Write;
    // The Janus sulfur is named S2: its own height, species S.
    let mut cell = tempfile::NamedTempFile::new().unwrap();
    writeln!(
        cell,
        "a = 3.16\nd = 6.15\nz_up = 1.56\nz_down = -1.56\n\
         [heights]\nS2 = 1.62\nSe = 1.68\n[species_map]\nS2 = \"S\""
    )
    .unwrap();
    let cell = cell.path().to_str().unwrap().to_string();
    let kinds = ["hetero", "--kind", "OneH=Mo,S", "--kind", "Janus1H=W,S2,Se"];
    let run = |extra: &[&str]| laminar().args(kinds).args(extra).output().unwrap();

    // -e stdout: the chains alone, the 12 materials of composition (1, 1).
    let out = run(&["-n", "2", "--composition", "1,1", "-e", "stdout"]);
    assert!(out.status.success());
    let text = String::from_utf8(out.stdout).unwrap();
    assert_eq!(text.lines().count(), 12);
    assert!(text.lines().all(|l| l.contains("*Mo") && l.contains("*W")));

    // -e sandwich: one file per material; S2 is sulfur, at its own height.
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path().to_str().unwrap();
    let out = run(&[
        "-n",
        "2",
        "--composition",
        "1,1",
        "-e",
        "sandwich",
        "--output",
        d,
        "--reference-cell",
        &cell,
        "--json",
    ]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let files = j["files"].as_array().unwrap();
    assert_eq!(files.len(), 12);
    let doc: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(files[0].as_str().unwrap()).unwrap())
            .unwrap();
    assert_eq!(doc["instance"]["kinds"].as_array().unwrap().len(), 2);
    let given = doc["material"]["given"].as_u64().unwrap() as usize;
    let atoms = doc["members"][given]["atoms"].as_array().unwrap();
    assert!(atoms.iter().all(|a| a["species"] != "S2"));
    let height = |token: &str, species: &str| {
        atoms
            .iter()
            .filter(|a| a["token"].as_str().unwrap().contains(token) && a["species"] == species)
            .map(|a| a["cart"][2].as_f64().unwrap())
            .collect::<Vec<_>>()
    };
    let (w, s2) = (height("*W", "W")[0], height("+S2", "S"));
    assert!(s2.iter().all(|z| (z - w - 1.62).abs() < 1e-6));

    // Errors: no composition; a kind whose `+a` lies in the plane.
    assert!(!run(&["-n", "2", "-e", "xyz", "--output", d])
        .status
        .success());
    let out = laminar()
        .args(["hetero", "--kind", "PL=C", "--kind", "OneH=Mo,S", "-n", "2"])
        .args([
            "--composition",
            "1,1",
            "-e",
            "xyz",
            "--output",
            d,
            "--reference-cell",
            &cell,
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("buckled spec"));
}

#[test]
fn group_of_jam() {
    let j = json(&["group", "-o", "BBU", "--json"]);
    assert_eq!(j["order"], 12);
    assert_eq!(j["q"], 12);
    assert_eq!(j["subgroup_classes"].as_array().unwrap().len(), 10);
    assert_eq!(j["element_classes"][3]["name"], "tau_v");
}

#[test]
fn sandwich_files_hold_the_material() {
    use std::io::Write;
    let mut cell = tempfile::NamedTempFile::new().unwrap();
    writeln!(
        cell,
        "a = 3.16\nd = 6.15\nz_up = 1.56\nz_down = -1.56\n[species_map]\nj = \"Mo\"\nk = \"S\""
    )
    .unwrap();
    let cell = cell.path().to_str().unwrap().to_string();

    // chain: one file to stdout, the whole orbit inside.
    let out = laminar()
        .args([
            "chain",
            "*j+0(+k-k)/+0*j(+k-k)",
            "-o",
            "OneH",
            "-e",
            "sandwich",
        ])
        .args(["--reference-cell", &cell])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let doc: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(doc["format"], "sandwich");
    assert_eq!(
        doc["material"]["orbit_size"],
        doc["members"].as_array().unwrap().len()
    );

    // orbit: one file; materials: one per material.
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path().to_str().unwrap();
    let ok = |args: &[&str]| {
        let out = laminar().args(args).output().unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    };
    ok(&[
        "orbit",
        "*j+0(+k-k)/+0*j(+k-k)",
        "-o",
        "OneH",
        "-e",
        "sandwich",
        "--output",
        d,
        "--reference-cell",
        &cell,
    ]);
    assert_eq!(std::fs::read_dir(d).unwrap().count(), 1);
    let dir2 = tempfile::tempdir().unwrap();
    let d2 = dir2.path().to_str().unwrap();
    ok(&[
        "materials",
        "-o",
        "OneH",
        "-n",
        "2",
        "-e",
        "sandwich",
        "--output",
        d2,
        "--reference-cell",
        &cell,
    ]);
    // OneH has 5 materials of two layers.
    assert_eq!(std::fs::read_dir(d2).unwrap().count(), 5);

    // polytypes: not an open stack.
    let out = laminar()
        .args([
            "polytypes",
            "-o",
            "OneH",
            "-k",
            "2",
            "-e",
            "sandwich",
            "--output",
            d2,
            "--reference-cell",
            &cell,
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
}

#[test]
fn sample_draws_canonical_materials() {
    let j = json(&[
        "sample",
        "-o",
        "OneH",
        "-n",
        "3",
        "--steps",
        "40000",
        "--thin",
        "4",
        "--seed",
        "1",
        "--histogram",
        "--json",
    ]);
    // All 21 materials of three layers, each a canonical chain.
    assert_eq!(j["histogram"].as_object().unwrap().len(), 21);
    let total: u64 = j["histogram"]
        .as_object()
        .unwrap()
        .values()
        .map(|v| v.as_u64().unwrap())
        .sum();
    // Four chains by default, 10 000 draws each.
    assert_eq!(total, 40_000);
    // The same seed gives the same samples.
    let a = json(&[
        "sample", "-o", "cp", "-n", "8", "--steps", "500", "--seed", "9", "--json",
    ]);
    let b = json(&[
        "sample", "-o", "cp", "-n", "8", "--steps", "500", "--seed", "9", "--json",
    ]);
    assert_eq!(a["samples"], b["samples"]);
}

#[test]
fn sample_reports_its_diagnostics() {
    let j = json(&[
        "sample",
        "-o",
        "PL",
        "-n",
        "7",
        "--steps",
        "50000",
        "--thin",
        "10",
        "--seed",
        "3",
        "--diagnostics",
        "--json",
    ]);
    let d = &j["diagnostics"];
    assert_eq!(d["chains"], 4);
    assert_eq!(d["draws_per_chain"], 5000);
    // N(7) for PL, and every orbit type drawn about as often as it should.
    assert_eq!(d["materials"], "196");
    assert!(
        d["warnings"].as_array().unwrap().is_empty(),
        "{}",
        d["warnings"]
    );
    for t in d["orbit_types"].as_array().unwrap() {
        assert!(t["p"].as_f64().unwrap() > 1e-4, "{t}");
    }
    for o in d["observables"].as_array().unwrap() {
        if let Some(r) = o["rhat"].as_f64() {
            assert!(r < 1.01, "{o}");
        }
    }
    // Without --diagnostics the JSON has none.
    let j = json(&["sample", "-o", "PL", "-n", "4", "--steps", "200", "--json"]);
    assert!(j.get("diagnostics").is_none());
}
