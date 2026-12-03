//! Integration tests for the `modules` command.

use assert_cmd::Command;

#[test]
fn modules_text() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    cmd.args(["modules"])
        .assert()
        .success()
        .stdout(predicates::str::contains("hexagonal (JAM)"))
        .stdout(predicates::str::contains("columns"))
        .stdout(predicates::str::contains("pbo:fese"))
        .stdout(predicates::str::contains("cif"))
        .stdout(predicates::str::contains("stdout"));
}

#[test]
fn modules_json() {
    let mut cmd = Command::cargo_bin("laminar").unwrap();
    let output = cmd.args(["modules", "--json"]).output().unwrap();
    assert!(output.status.success());
    let json: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(json["options"][0]["name"], "PL");
    assert_eq!(json["options"][0]["group_order"], 12);
    assert_eq!(json["syntaxes"].as_array().unwrap().len(), 3);
    assert!(json["export_formats"].as_array().unwrap().len() >= 5);
}
