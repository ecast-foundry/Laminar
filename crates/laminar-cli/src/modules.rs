//! `modules`: the options, syntaxes and export formats.

use clap::Args;

use laminar_core::{InstanceId, Spec};

use crate::common::Result;

#[derive(Args, Debug)]
pub struct ModulesArgs {
    /// Emit JSON instead of text.
    #[arg(long)]
    pub json: bool,
}

const SYNTAXES: [(&str, &str, &str); 3] = [
    (
        "rows",
        "one row per layer (Laminar), rows separated by /",
        "+0*j(+k-k)/*j+0(+k-k)",
    ),
    (
        "columns",
        "one column per site (JAM), columns separated by /",
        "+0*j/*j+0/(+k-k)(+k-k)",
    ),
    (
        "positions",
        "one letter per layer: the occupied site (close packing)",
        "ABAC",
    ),
];

const FORMATS: [(&str, &str); 5] = [
    ("stdout", "chains on the terminal"),
    ("jam", "a text file, one chain per line"),
    ("cif", "Crystallographic Information File (P 1)"),
    ("poscar", "VASP POSCAR (direct coordinates)"),
    ("xyz", "extended XYZ (ASE, OVITO)"),
];

pub fn run(args: ModulesArgs) -> Result<()> {
    let ids = InstanceId::all();
    if args.json {
        let options: Vec<serde_json::Value> = ids
            .iter()
            .map(|id| {
                let inst = id.build(None).expect("every instance builds");
                serde_json::json!({
                    "name": id.name(),
                    "cell": id.cell(),
                    "description": id.description(),
                    "spec": inst.rows.spec().name(),
                    "group_order": inst.rows.group().order(),
                    "sites": inst.rows.spec().r(),
                    "q": inst.rows.q(),
                    "rule": inst.rule.as_ref().map(|r| r.name().to_string()),
                })
            })
            .collect();
        let json = serde_json::json!({
            "options": options,
            "syntaxes": SYNTAXES.iter().map(|(n, d, e)| serde_json::json!({"name": n, "description": d, "example": e})).collect::<Vec<_>>(),
            "export_formats": FORMATS.iter().map(|(n, d)| serde_json::json!({"name": n, "description": d})).collect::<Vec<_>>(),
        });
        println!("{}", serde_json::to_string_pretty(&json)?);
        return Ok(());
    }
    println!("Options (-o):");
    let mut cell = "";
    for id in &ids {
        if id.cell() != cell {
            cell = id.cell();
            let inst = id.build(None).expect("every instance builds");
            println!(
                "  {cell} — |G| = {}, {} sites",
                inst.rows.group().order(),
                inst.rows.spec().r()
            );
        }
        println!("    {:<14} {}", id.name(), id.description());
    }
    println!("\nSyntaxes (--syntax, --to):");
    for (n, d, e) in SYNTAXES {
        println!("  {n:<10} {d}: {e}");
    }
    println!("\nExport formats (-e):");
    for (n, d) in FORMATS {
        println!("  {n:<10} {d}");
    }
    Ok(())
}
