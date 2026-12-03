//! `count`: a table of counts for a range of `n`, as in Strata's export.

use clap::Args;
use serde::Serialize;

use laminar_core::adjacency::{achiral_adj, burnside_sum_adj, chiral_pairs_adj, orbits_adj};
use laminar_core::counting::{achiral, burnside_sum, chiral_pairs, orbit_types, orbits};
use laminar_core::{BigUint, Spec};

use crate::common::{metadata, parse_range, InstanceArgs, Metadata, Result};
use crate::config::Config;
use crate::materials::json_count;

#[derive(Args, Debug)]
pub struct CountArgs {
    #[command(flatten)]
    pub instance: InstanceArgs,

    /// Numbers of layers: `8`, `2..16` or `2-16`.
    #[arg(short = 'n', long, value_name = "RANGE", default_value = "1..12")]
    pub layers: String,

    /// Add the orbit types: the materials whose stabilizer is in each class
    /// of subgroups (U1, U2, …).
    #[arg(long)]
    pub types: bool,

    /// Emit CSV.
    #[arg(long, conflicts_with = "json")]
    pub csv: bool,

    /// Emit JSON.
    #[arg(long)]
    pub json: bool,
}

#[derive(Serialize)]
struct Row {
    n: usize,
    orbits: serde_json::Value,
    burnside_sum: serde_json::Value,
    achiral: serde_json::Value,
    chiral_pairs: serde_json::Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    orbit_types: Option<Vec<serde_json::Value>>,
}

#[derive(Serialize)]
struct CountOutput {
    command: &'static str,
    option: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    rule: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    subgroup_classes: Option<Vec<String>>,
    values: Vec<Row>,
    metadata: Metadata,
}

pub fn run(args: CountArgs, cfg: &Config) -> Result<()> {
    let inst = args.instance.instance(cfg)?;
    let range = parse_range(&args.layers)?;
    let rs = &inst.rows;
    if args.types && inst.rule.is_some() {
        return Err("--types is not available with an adjacency rule (close packing) yet".into());
    }
    let classes = args.types.then(|| rs.spec().subgroup_classes());
    let mut rows = Vec::new();
    let mut table: Vec<Vec<String>> = Vec::new();
    for n in range {
        let (o, b, a, c): (BigUint, BigUint, BigUint, BigUint) = match &inst.rule {
            None => (
                orbits(rs, n),
                burnside_sum(rs, n),
                achiral(rs, n),
                chiral_pairs(rs, n),
            ),
            Some(rule) => (
                orbits_adj(rs, rule, n),
                burnside_sum_adj(rs, rule, n),
                achiral_adj(rs, rule, n),
                chiral_pairs_adj(rs, rule, n),
            ),
        };
        let types = classes.as_ref().map(|cl| orbit_types(rs, cl, n));
        let mut line = vec![
            n.to_string(),
            o.to_string(),
            a.to_string(),
            c.to_string(),
            b.to_string(),
        ];
        if let Some(t) = &types {
            line.extend(t.iter().map(|x| x.to_string()));
        }
        table.push(line);
        rows.push(Row {
            n,
            orbits: json_count(&o),
            burnside_sum: json_count(&b),
            achiral: json_count(&a),
            chiral_pairs: json_count(&c),
            orbit_types: types.map(|t| t.iter().map(json_count).collect()),
        });
    }
    let mut header: Vec<String> = ["n", "materials", "achiral", "chiral_pairs", "burnside_sum"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    if let Some(cl) = &classes {
        header.extend(cl.iter().map(|c| c.name.clone()));
    }

    if args.json {
        let out = CountOutput {
            command: "count",
            option: inst.id.name(),
            rule: inst.rule.as_ref().map(|r| r.name().to_string()),
            subgroup_classes: classes.map(|cl| cl.iter().map(|c| c.name.clone()).collect()),
            values: rows,
            metadata: metadata(&inst, inst.default_syntax),
        };
        println!("{}", serde_json::to_string_pretty(&out)?);
    } else if args.csv {
        println!("{}", header.join(","));
        for line in &table {
            println!("{}", line.join(","));
        }
    } else {
        println!(
            "# {} — |G| = {}, q = {}{}",
            inst.id.name(),
            rs.group().order(),
            rs.q(),
            inst.rule
                .as_ref()
                .map_or(String::new(), |r| format!(", rule: {}", r.name()))
        );
        let widths: Vec<usize> = (0..header.len())
            .map(|j| {
                table
                    .iter()
                    .map(|l| l[j].len())
                    .chain([header[j].len()])
                    .max()
                    .unwrap()
            })
            .collect();
        let fmt = |l: &[String]| -> String {
            l.iter()
                .zip(&widths)
                .map(|(s, w)| format!("{s:>w$}"))
                .collect::<Vec<_>>()
                .join("  ")
        };
        println!("{}", fmt(&header));
        for line in &table {
            println!("{}", fmt(line));
        }
    }
    Ok(())
}
