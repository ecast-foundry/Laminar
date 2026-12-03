//! `group`: the group of an option, its classes, its table of marks and
//! its rows.

use clap::Args;
use serde::Serialize;

use laminar_core::row_system::write_row;
use laminar_core::subgroups::table_of_marks;
use laminar_core::Spec;

use crate::common::{element_name, metadata, InstanceArgs, Metadata, Result};
use crate::config::Config;

#[derive(Args, Debug)]
pub struct GroupArgs {
    #[command(flatten)]
    pub instance: InstanceArgs,

    /// Add every subgroup of each class.
    #[arg(long)]
    pub all_subgroups: bool,

    /// Emit JSON.
    #[arg(long)]
    pub json: bool,
}

#[derive(Serialize)]
struct ElementClassOut {
    name: String,
    size: usize,
    flips: bool,
    elements: Vec<String>,
}

#[derive(Serialize)]
struct SubgroupClassOut {
    name: String,
    order: usize,
    size: usize,
    homospheric: bool,
    representative: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    members: Option<Vec<Vec<String>>>,
}

#[derive(Serialize)]
struct RowOut {
    row: String,
    kind: String,
    /// The order of the stabilizer of the row.
    stabilizer_order: usize,
}

#[derive(Serialize)]
struct GroupOutput {
    command: &'static str,
    option: String,
    spec: String,
    order: usize,
    sites: usize,
    element_classes: Vec<ElementClassOut>,
    subgroup_classes: Vec<SubgroupClassOut>,
    table_of_marks: Vec<Vec<u64>>,
    q: usize,
    rows: Vec<RowOut>,
    metadata: Metadata,
}

pub fn run(args: GroupArgs, cfg: &Config) -> Result<()> {
    let inst = args.instance.instance(cfg)?;
    let rs = &inst.rows;
    let spec = rs.spec();
    let g = rs.group();
    let ecs = spec.element_classes();
    let scs = spec.subgroup_classes();
    let marks = table_of_marks(g, &scs);
    let names = |els: &[laminar_core::Elt]| -> Vec<String> {
        els.iter().map(|&x| element_name(&inst, x)).collect()
    };
    let out = GroupOutput {
        command: "group",
        option: inst.id.name(),
        spec: spec.name().to_string(),
        order: g.order(),
        sites: spec.r(),
        element_classes: ecs
            .iter()
            .map(|c| ElementClassOut {
                name: c.name.clone(),
                size: c.elements.len(),
                flips: spec.flips(c.elements[0]),
                elements: c.elements.iter().map(|&x| g.label(x).to_string()).collect(),
            })
            .collect(),
        subgroup_classes: scs
            .iter()
            .map(|c| {
                let rep = c.representative.elements();
                SubgroupClassOut {
                    name: c.name.clone(),
                    order: c.order(),
                    size: c.members.len(),
                    homospheric: rep.iter().any(|&x| spec.flips(x)),
                    representative: names(&rep),
                    members: args
                        .all_subgroups
                        .then(|| c.members.iter().map(|m| names(&m.elements())).collect()),
                }
            })
            .collect(),
        table_of_marks: marks,
        q: rs.q(),
        rows: (0..rs.q() as u16)
            .map(|i| RowOut {
                row: write_row(rs.row(i)),
                kind: rs.kind_names()[rs.kind(i) as usize].clone(),
                stabilizer_order: g.elements().filter(|&x| rs.act(x, i) == i).count(),
            })
            .collect(),
        metadata: metadata(&inst, inst.default_syntax),
    };
    if args.json {
        println!("{}", serde_json::to_string_pretty(&out)?);
        return Ok(());
    }

    println!(
        "# {} — spec {}, |G| = {}, r = {} sites",
        out.option, out.spec, out.order, out.sites
    );
    println!("\nelement classes (✕ = turns the stack over):");
    for c in &out.element_classes {
        let flip = if c.flips { "✕" } else { " " };
        println!(
            "  {flip} {:<8} {:>2}  {}",
            c.name,
            c.size,
            c.elements.join("  ")
        );
    }
    println!(
        "\nsubgroup classes (H = homospheric: contains an element that turns the stack over):"
    );
    for c in &out.subgroup_classes {
        let h = if c.homospheric { "H" } else { " " };
        println!(
            "  {h} {:<5} order {:>3}  {:>2} conjugate(s)  {{{}}}",
            c.name,
            c.order,
            c.size,
            c.representative.join(", ")
        );
        if let Some(ms) = &c.members {
            for m in ms {
                println!("              {{{}}}", m.join(", "));
            }
        }
    }
    println!(
        "\ntable of marks M[i][j] = |(G/U_i)^{{U_j}}| (fixed points of U_j on the cosets of U_i):"
    );
    let w = out
        .subgroup_classes
        .iter()
        .map(|c| c.name.len())
        .max()
        .unwrap_or(2)
        .max(3);
    print!("  {:>w$}", "");
    for c in &out.subgroup_classes {
        print!(" {:>w$}", c.name);
    }
    println!();
    for (c, row) in out.subgroup_classes.iter().zip(&out.table_of_marks) {
        print!("  {:>w$}", c.name);
        for m in row {
            if *m == 0 {
                print!(" {:>w$}", ".");
            } else {
                print!(" {m:>w$}");
            }
        }
        println!();
    }
    println!("\nrows (q = {}):", out.q);
    for r in &out.rows {
        let kind = if rs.num_kinds() > 1 {
            format!("  [{}]", r.kind)
        } else {
            String::new()
        };
        println!("  {}   |Stab| = {}{kind}", r.row, r.stabilizer_order);
    }
    Ok(())
}
