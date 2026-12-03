//! Integration tests for the `materials` command.

use assert_cmd::Command;

#[test]
fn list_options() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args(["materials", "--list-options"])
        .assert()
        .success()
        .stdout(predicates::str::contains("PL"))
        .stdout(predicates::str::contains("OneH"))
        .stdout(predicates::str::contains("Janus1T"))
        .stdout(predicates::str::contains("sq:adjP"))
        .stdout(predicates::str::contains("cp"));
}

#[test]
fn count_pl_n6() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args(["materials", "-n", "6", "--option", "PL", "-q"])
        .assert()
        .success()
        .stdout("70\n");
}

#[test]
fn count_oneh_n4() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args(["materials", "-n", "4", "--option", "OneH", "-q"])
        .assert()
        .success()
        .stdout("120\n");
}

#[test]
fn count_janus1t_n3() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args(["materials", "-n", "3", "--option", "Janus1T", "-q"])
        .assert()
        .success()
        .stdout("144\n");
}

#[test]
fn stdout_pl_n2() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    let output = cmd
        .args(["materials", "-n", "2", "--option", "PL", "-e", "stdout"])
        .output()
        .unwrap();
    assert!(output.status.success());
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 2, "expected 2 classes at n=2");
}

#[test]
fn missing_export_fails() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args(["materials", "-n", "2", "--option", "PL"])
        .assert()
        .failure()
        .stderr(predicates::str::contains("--export is required"));
}

#[test]
fn missing_option_fails() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args(["materials", "-n", "2", "-q"])
        .assert()
        .failure()
        .stderr(predicates::str::contains("--option is required"));
}

#[test]
fn unknown_option_fails() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args(["materials", "-n", "2", "--option", "XYZ", "-q"])
        .assert()
        .failure()
        .stderr(predicates::str::contains("unknown option"));
}

#[test]
fn cif_without_reference_cell_fails() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args([
        "materials",
        "-n",
        "2",
        "--option",
        "PL",
        "-e",
        "cif",
        "--output",
        "/tmp/laminar_test",
    ])
    .assert()
    .failure()
    .stderr(predicates::str::contains("--reference-cell is required"));
}

#[test]
fn cif_export_end_to_end() {
    use std::io::Write;
    let mut cell = tempfile::NamedTempFile::new().unwrap();
    writeln!(cell, "a = 3.16").unwrap();
    writeln!(cell, "d = 6.15").unwrap();
    writeln!(cell, "z_up = 1.56").unwrap();
    writeln!(cell, "z_down = -1.56").unwrap();
    writeln!(cell, "[species_map]").unwrap();
    writeln!(cell, "j = \"Mo\"").unwrap();
    writeln!(cell, "k = \"S\"").unwrap();

    let out_dir = tempfile::tempdir().unwrap();

    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args([
        "materials",
        "-n",
        "2",
        "--option",
        "OneH",
        "-e",
        "cif",
        "--output",
        out_dir.path().to_str().unwrap(),
        "--reference-cell",
        cell.path().to_str().unwrap(),
    ])
    .assert()
    .success();

    // OneH n=2 has 5 classes → 5 CIF files.
    let entries: Vec<_> = std::fs::read_dir(out_dir.path())
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.path().extension().map(|s| s == "cif").unwrap_or(false))
        .collect();
    assert_eq!(
        entries.len(),
        5,
        "expected 5 CIF files, got {}",
        entries.len()
    );
}

#[test]
fn materials_json_count() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    let output = cmd
        .args(["materials", "-n", "6", "--option", "PL", "-q", "--json"])
        .output()
        .unwrap();
    assert!(output.status.success());
    let json: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(json["command"], "materials");
    assert_eq!(json["option"], "PL");
    assert_eq!(json["n"], 6);
    assert_eq!(json["mode"], "count");
    assert_eq!(json["count"], 70);
    assert!(json["metadata"]["laminar_version"].is_string());
}

#[test]
fn materials_json_stdout() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    let output = cmd
        .args([
            "materials",
            "-n",
            "2",
            "--option",
            "PL",
            "-e",
            "stdout",
            "--json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success());
    let json: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(json["mode"], "stdout");
    assert_eq!(json["count"], 2);
    assert_eq!(json["chains"].as_array().unwrap().len(), 2);
}

#[test]
fn materials_verbose_stderr() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    let output = cmd
        .args([
            "materials",
            "-n",
            "2",
            "--option",
            "PL",
            "-e",
            "stdout",
            "-v",
        ])
        .output()
        .unwrap();
    assert!(output.status.success());
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(
        stderr.contains("spec=jam/planar"),
        "expected 'spec=jam/planar' in stderr, got: {}",
        stderr
    );
}

#[test]
fn count_by_enumeration_agrees() {
    for (opt, n, expected) in [
        ("BU", "5", "666\n"),
        ("sq:adjB", "4", "280\n"),
        ("cp", "8", "36\n"),
    ] {
        for by in ["burnside", "enumeration"] {
            Command::cargo_bin("laminar")
                .unwrap()
                .args([
                    "--no-config",
                    "materials",
                    "-o",
                    opt,
                    "-n",
                    n,
                    "-q",
                    "--by",
                    by,
                ])
                .assert()
                .success()
                .stdout(expected);
        }
    }
}

#[test]
fn large_counts_are_exact() {
    // Janus1T, n = 30: far beyond 64 bits; JSON gives a string of digits.
    let output = Command::cargo_bin("laminar")
        .unwrap()
        .args([
            "--no-config",
            "materials",
            "-o",
            "Janus1T",
            "-n",
            "30",
            "-q",
            "--json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success());
    let json: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert!(json["count"].is_string());
    assert_eq!(json["method"], "burnside");
}

#[test]
fn refuses_to_list_too_many() {
    Command::cargo_bin("laminar")
        .unwrap()
        .args([
            "--no-config",
            "materials",
            "-o",
            "Janus1T",
            "-n",
            "12",
            "-e",
            "stdout",
        ])
        .assert()
        .failure()
        .stderr(predicates::str::contains("--force"));
}

#[test]
fn stdout_in_columns_syntax() {
    let output = Command::cargo_bin("laminar")
        .unwrap()
        .args([
            "--no-config",
            "materials",
            "-o",
            "OneH",
            "-n",
            "2",
            "-e",
            "stdout",
            "--syntax",
            "columns",
        ])
        .output()
        .unwrap();
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(
        stdout.lines().any(|l| l == "+0+0/*j*j/(+k-k)(+k-k)"),
        "{stdout}"
    );
}

#[test]
fn details_and_atoms() {
    let output = Command::cargo_bin("laminar")
        .unwrap()
        .args([
            "--no-config",
            "materials",
            "-o",
            "OneH",
            "--atoms",
            "Mo,S",
            "-n",
            "2",
            "-e",
            "stdout",
            "--details",
            "--json",
        ])
        .output()
        .unwrap();
    assert!(output.status.success());
    let json: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    let ms = json["materials"].as_array().unwrap();
    assert_eq!(ms.len(), 5);
    assert!(ms[0]["chain"].as_str().unwrap().contains("Mo"));
    let orbit_total: u64 = ms.iter().map(|m| m["orbit_size"].as_u64().unwrap()).sum();
    // The orbits partition the 6² chains.
    assert_eq!(orbit_total, 36);
}

#[test]
fn poscar_export() {
    use std::io::Write;
    let mut cell = tempfile::NamedTempFile::new().unwrap();
    writeln!(cell, "a = 3.16\nd = 6.15\nz_up = 1.56\nz_down = -1.56").unwrap();
    let out_dir = tempfile::tempdir().unwrap();
    Command::cargo_bin("laminar")
        .unwrap()
        .args([
            "--no-config",
            "materials",
            "-o",
            "OneH",
            "--atoms",
            "Mo,S",
            "-n",
            "2",
            "-e",
            "poscar",
            "--output",
            out_dir.path().to_str().unwrap(),
            "--reference-cell",
            cell.path().to_str().unwrap(),
        ])
        .assert()
        .success();
    let n = std::fs::read_dir(out_dir.path()).unwrap().count();
    assert_eq!(n, 5);
}
