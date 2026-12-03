//! `polytypes`: periodic chains (period `k`), up to the symmetries of the
//! period and of the layers.

use clap::Args;
use serde::Serialize;

use laminar_core::instances::close_packed::hagg_symbol;
use laminar_core::periodic::{minimal_period, PeriodGroup, PeriodicSystem};
use laminar_core::{InstanceId, Syntax};

use crate::common::{metadata, parse_range, write_chain, InstanceArgs, Metadata, Result};
use crate::config::Config;
use crate::sandwich::json_count;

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
}

#[derive(Serialize)]
struct Polytype {
    chain: String,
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
                list.push(Polytype {
                    chain: write_chain(&inst, &c, syntax)?,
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
