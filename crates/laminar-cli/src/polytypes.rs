//! `polytypes`: periodic chains (period `k`), up to the symmetries of the
//! period and of the layers. Exported as bulk by default: a polytype is a
//! periodic crystal, one period per cell.

use clap::Args;
use serde::Serialize;

use laminar_core::instances::close_packed::hagg_symbol;
use laminar_core::periodic::{minimal_period, PeriodGroup, PeriodicSystem};
use laminar_core::{InstanceId, Syntax};

use crate::common::{
    file_stem, metadata, parse_range, structure, write_chain, write_file, ExportArgs, InstanceArgs,
    Metadata, Result, Target, Written,
};
use crate::config::Config;
use crate::materials::json_count;
use laminar_io::Mode;

#[derive(Args, Debug)]
pub struct PolytypesArgs {
    #[command(flatten)]
    pub instance: InstanceArgs,

    /// Periods: `6`, `1..16` or `1-16`.
    #[arg(short = 'k', long, value_name = "RANGE")]
    pub period: String,

    /// Polar layers: rotations of the period only, and only the elements
    /// that do not turn the stack over (ZnS type). Default: Barlow's
    /// count, where the stack may be turned over.
    #[arg(long)]
    pub polar: bool,

    /// Count only.
    #[arg(short = 'q', long)]
    pub count: bool,

    /// List only the polytypes whose minimal period is `k`.
    #[arg(long)]
    pub primitive: bool,

    /// Emit JSON.
    #[arg(long)]
    pub json: bool,

    #[command(flatten)]
    pub export: ExportArgs,
}

#[derive(Serialize)]
struct Polytype {
    chain: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    file: Option<String>,
    minimal_period: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    hagg: Option<String>,
    /// Close packing: the least word in A, B, C of the polytype (the usual
    /// way of writing it, starting with A); κ itself starts with the least
    /// row in Strata's order, `C`.
    #[serde(skip_serializing_if = "Option::is_none")]
    abc: Option<String>,
}

#[derive(Serialize)]
struct PeriodOut {
    k: usize,
    group_order: usize,
    count: serde_json::Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    polytypes: Option<Vec<Polytype>>,
}

#[derive(Serialize)]
struct PolytypesOutput {
    command: &'static str,
    option: String,
    group: &'static str,
    periods: Vec<PeriodOut>,
    metadata: Metadata,
}

pub fn run(args: PolytypesArgs, cfg: &Config) -> Result<()> {
    let mut instance = args.instance.clone();
    if instance.option_name(cfg).is_none() {
        instance.option = Some("cp".into());
    }
    let inst = instance.instance(cfg)?;
    let syntax = instance.output_syntax(cfg, &inst)?;
    let kind = if args.polar {
        PeriodGroup::Cyclic
    } else {
        PeriodGroup::Dihedral
    };
    let rule = inst.rule.as_ref();
    // Structures: one file per polytype, bulk unless --slab.
    let export = match args.export.target(cfg, None)? {
        None => None,
        Some(Target::Structure(Written::Sandwich)) => {
            return Err(
                "polytypes: -e sandwich is for open stacks (its group is G, not D_k × G)".into(),
            );
        }
        Some(Target::Structure(format)) => {
            if args.count {
                return Err("-e with --count: there are no polytypes to write".into());
            }
            let what = format.extension();
            let dir = args.export.output_dir(cfg, what)?;
            let cell = args.export.reference_cell(cfg, what)?;
            Some((format, dir, cell, args.export.mode(Mode::Bulk)))
        }
        Some(_) => {
            return Err("polytypes exports structures only: -e cif, poscar or xyz".into());
        }
    };
    let name = inst.id.name();
    let mut written = 0;
    let mut periods = Vec::new();
    for k in parse_range(&args.period)? {
        let ps = PeriodicSystem::new(&inst.rows, k, kind);
        let count = ps.orbits(rule);
        let polytypes = if args.count {
            None
        } else {
            let mut list = Vec::new();
            for c in ps.polytypes(rule) {
                let d = minimal_period(&c);
                if args.primitive && d != k {
                    continue;
                }
                let file = match &export {
                    Some((format, dir, cell, mode)) => {
                        let what = format.extension();
                        let rows = write_chain(&inst, &c, Syntax::Rows)?;
                        let title = format!("{name} polytype k={k} {rows}");
                        let s = structure(&inst, cell, &c, *mode, *format, &title)?;
                        let path = dir.join(format!(
                            "{}_k{k:02}_{:04}.{what}",
                            file_stem(&name),
                            list.len()
                        ));
                        written += 1;
                        Some(write_file(&path, &s)?)
                    }
                    None => None,
                };
                list.push(Polytype {
                    chain: write_chain(&inst, &c, syntax)?,
                    file,
                    minimal_period: d,
                    hagg: (inst.id == InstanceId::Cp).then(|| hagg_symbol(&inst.rows, &c)),
                    abc: if inst.id == InstanceId::Cp {
                        let mut best: Option<String> = None;
                        for h in ps.group().elements() {
                            let w = write_chain(&inst, &ps.act(h, &c), Syntax::Positions)?;
                            if best.as_ref().is_none_or(|b| &w < b) {
                                best = Some(w);
                            }
                        }
                        best
                    } else {
                        None
                    },
                });
            }
            Some(list)
        };
        periods.push(PeriodOut {
            k,
            group_order: ps.group().order(),
            count: json_count(&count),
            polytypes,
        });
    }
    if let Some((format, dir, _, mode)) = &export {
        eprintln!(
            "[laminar] wrote {written} {} files ({}) to {}",
            format.extension(),
            mode.name(),
            dir.display()
        );
    }
    let group = if args.polar {
        "C_k × G⁺"
    } else {
        "D_k ×_ε G"
    };
    if args.json {
        let out = PolytypesOutput {
            command: "polytypes",
            option: inst.id.name(),
            group,
            periods,
            metadata: metadata(&inst, syntax),
        };
        println!("{}", serde_json::to_string_pretty(&out)?);
        return Ok(());
    }
    if args.count {
        println!("# {} polytypes, group {group}", inst.id.name());
        println!("{:>3}  {:>8}  {:>6}", "k", "count", "|Γ|");
        for p in &periods {
            println!(
                "{:>3}  {:>8}  {:>6}",
                p.k,
                p.count.to_string(),
                p.group_order
            );
        }
        return Ok(());
    }
    for p in &periods {
        println!(
            "# k = {}: {} polytypes (group {group}, order {})",
            p.k, p.count, p.group_order
        );
        for t in p.polytypes.as_deref().unwrap_or_default() {
            let hagg = t
                .hagg
                .as_ref()
                .map_or(String::new(), |h| format!("  Hägg {h}"));
            let abc = t.abc.as_ref().map_or(String::new(), |w| format!("  = {w}"));
            let period = if t.minimal_period != p.k {
                format!("  (period {})", t.minimal_period)
            } else {
                String::new()
            };
            println!("{}{abc}{hagg}{period}", t.chain);
        }
    }
    Ok(())
}
