//! `materials`: the materials of `n` layers, one canonical chain each.

use clap::{Args, ValueEnum};
use serde::Serialize;

use laminar_core::adjacency::orbits_adj;
use laminar_core::augment::{augment_to, count_by_enumeration};
use laminar_core::counting::orbits;
use laminar_core::{BigUint, Instance, InstanceId, Spec};

use crate::common::{
    file_stem, metadata, stabilizer_info, structure, write_chain, write_file, ExportArgs,
    InstanceArgs, Metadata, Result, StabilizerInfo, Target,
};
use crate::config::Config;
use laminar_io::Mode;

/// How to count.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Method {
    /// Burnside through the profile (exact, any `n`).
    Burnside,
    /// Canonical augmentation (lists every material).
    Enumeration,
}

#[derive(Args, Debug)]
pub struct MaterialsArgs {
    #[command(flatten)]
    pub instance: InstanceArgs,

    /// Number of layers.
    #[arg(short = 'n', long, value_name = "N")]
    pub layers: Option<usize>,

    /// Count only (no chains).
    #[arg(short = 'q', long)]
    pub count: bool,

    /// How to count with -q.
    #[arg(long, value_enum, default_value_t = Method::Burnside)]
    pub by: Method,

    #[command(flatten)]
    pub export: ExportArgs,

    /// With -e stdout: add the stabilizer class, the orbit size and the
    /// chirality of each material.
    #[arg(long)]
    pub details: bool,

    /// Enumerate even when there are more than ten million materials.
    #[arg(long)]
    pub force: bool,

    /// List the options and exit.
    #[arg(long)]
    pub list_options: bool,

    /// Emit JSON to stdout.
    #[arg(long)]
    pub json: bool,

    /// Extra diagnostics on stderr.
    #[arg(short = 'v', long)]
    pub verbose: bool,
}

#[derive(Serialize)]
struct Material {
    chain: String,
    #[serde(flatten)]
    stabilizer: StabilizerInfo,
}

#[derive(Serialize)]
struct MaterialsOutput {
    command: &'static str,
    option: String,
    n: usize,
    mode: &'static str,
    /// Exact; a string when it does not fit in 64 bits.
    count: serde_json::Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    method: Option<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    chains: Option<Vec<String>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    materials: Option<Vec<Material>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    files: Option<Vec<String>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    output_dir: Option<String>,
    metadata: Metadata,
}

/// A count as JSON: a number when it fits, else a string of digits.
pub fn json_count(x: &BigUint) -> serde_json::Value {
    match u64::try_from(x) {
        Ok(v) => serde_json::Value::from(v),
        Err(_) => serde_json::Value::from(x.to_string()),
    }
}

/// The number of materials, by Burnside.
pub fn burnside_count(inst: &Instance, n: usize) -> BigUint {
    match &inst.rule {
        None => orbits(&inst.rows, n),
        Some(rule) => orbits_adj(&inst.rows, rule, n),
    }
}

const ENUMERATION_LIMIT: u64 = 10_000_000;

pub fn run(args: MaterialsArgs, cfg: &Config) -> Result<()> {
    if args.list_options {
        print_options();
        return Ok(());
    }
    let inst = args.instance.instance(cfg)?;
    let syntax = args.instance.output_syntax(cfg, &inst)?;
    let n = args
        .layers
        .or(cfg.defaults.layers)
        .ok_or("--layers is required")?;
    if n == 0 {
        return Err("--layers must be >= 1".into());
    }
    let name = inst.id.name();
    let base = |mode: &'static str, count: serde_json::Value| MaterialsOutput {
        command: "materials",
        option: name.clone(),
        n,
        mode,
        count,
        method: None,
        chains: None,
        materials: None,
        files: None,
        output_dir: None,
        metadata: metadata(&inst, syntax),
    };

    if args.count {
        let (count, method) = match args.by {
            Method::Burnside => (burnside_count(&inst, n), "burnside"),
            Method::Enumeration => (
                BigUint::from(count_by_enumeration(&inst.rows, n, inst.rule.as_ref())),
                "enumeration",
            ),
        };
        if args.json {
            let mut out = base("count", json_count(&count));
            out.method = Some(method);
            println!("{}", serde_json::to_string(&out)?);
        } else {
            println!("{count}");
        }
        return Ok(());
    }

    let target = args
        .export
        .target(cfg, None)?
        .ok_or("--export is required (use -e stdout to print, or -q to count)")?;

    let expected = burnside_count(&inst, n);
    if !args.force && expected > BigUint::from(ENUMERATION_LIMIT) {
        return Err(format!(
            "{name} has {expected} materials of {n} layers; count them with -q, or pass --force to list them"
        )
        .into());
    }
    let chains = augment_to(&inst.rows, n, inst.rule.as_ref());
    debug_assert_eq!(BigUint::from(chains.len()), expected);
    if args.verbose {
        eprintln!(
            "[laminar] spec={} |G|={} q={} syntax={} version={}",
            inst.rows.spec().name(),
            inst.rows.group().order(),
            inst.rows.q(),
            syntax.name(),
            env!("CARGO_PKG_VERSION")
        );
    }
    if args.verbose || !args.json {
        eprintln!("[laminar] option={name} n={n} materials={}", chains.len());
    }
    let count = serde_json::Value::from(chains.len());
    let texts = chains
        .iter()
        .map(|c| write_chain(&inst, c, syntax))
        .collect::<Result<Vec<String>>>()?;

    match target {
        Target::Stdout => {
            if args.json {
                let mut out = base("stdout", count);
                if args.details {
                    out.materials = Some(
                        chains
                            .iter()
                            .zip(&texts)
                            .map(|(c, t)| Material {
                                chain: t.clone(),
                                stabilizer: stabilizer_info(&inst, c),
                            })
                            .collect(),
                    );
                } else {
                    out.chains = Some(texts);
                }
                println!("{}", serde_json::to_string(&out)?);
            } else {
                for (c, t) in chains.iter().zip(&texts) {
                    if args.details {
                        let s = stabilizer_info(&inst, c);
                        let chirality = if s.achiral { "achiral" } else { "chiral" };
                        println!("{t}\t{}\t|orbit| = {}\t{chirality}", s.class, s.orbit_size);
                    } else {
                        println!("{t}");
                    }
                }
            }
        }
        Target::Jam => {
            let dir = args.export.output_dir(cfg, "jam")?;
            let path = dir.join(format!("n{n}_{}.jam", file_stem(&name)));
            let mut content = texts.join("\n");
            content.push('\n');
            let file = write_file(&path, &content)?;
            if !args.json {
                eprintln!("[laminar] wrote {file}");
            } else {
                let mut out = base("jam", count);
                out.files = Some(vec![file]);
                out.output_dir = Some(dir.display().to_string());
                println!("{}", serde_json::to_string(&out)?);
            }
        }
        Target::Structure(format) => {
            let what = format.extension();
            let dir = args.export.output_dir(cfg, what)?;
            let cell = args.export.reference_cell(cfg, what)?;
            let mode = args.export.mode(Mode::Slab);
            let mut files = Vec::with_capacity(chains.len());
            for (i, (c, t)) in chains.iter().zip(&texts).enumerate() {
                let title = format!("{name} n={n} #{i} {t}");
                let s = structure(&inst, &cell, c, mode, format, &title)?;
                files.push(write_file(
                    &dir.join(format!("material_{i:06}.{what}")),
                    &s,
                )?);
            }
            if !args.json {
                eprintln!(
                    "[laminar] wrote {} {what} files to {}",
                    files.len(),
                    dir.display()
                );
            } else {
                let mut out = base(what, count);
                out.files = Some(files);
                out.output_dir = Some(dir.display().to_string());
                println!("{}", serde_json::to_string(&out)?);
            }
        }
    }
    Ok(())
}

pub fn print_options() {
    let mut cell = "";
    for id in InstanceId::all() {
        if id.cell() != cell {
            cell = id.cell();
            println!("{cell}:");
        }
        println!("  {:<14} {}", id.name(), id.description());
    }
}
