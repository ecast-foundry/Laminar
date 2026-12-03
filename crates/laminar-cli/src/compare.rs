//! `compare`: are the chains the same material?

use std::collections::BTreeMap;
use std::path::PathBuf;

use clap::Args;
use serde::Serialize;

use laminar_core::canonical::kappa_with;
use laminar_core::{Instance, InstanceId, RowChain, Syntax};

use crate::common::{
    collect_chains, element_name, metadata, read_chain, write_chain, InstanceArgs, Metadata, Result,
};
use crate::config::Config;

#[derive(Args, Debug)]
pub struct CompareArgs {
    /// Chains to compare.
    #[arg(value_name = "CHAIN")]
    pub chains: Vec<String>,

    /// Read chains from a file (one per line; `#` comments ignored).
    /// Can be repeated.
    #[arg(long = "file", value_name = "PATH")]
    pub files: Vec<PathBuf>,

    #[command(flatten)]
    pub instance: InstanceArgs,

    /// Emit JSON to stdout.
    #[arg(long)]
    pub json: bool,

    /// Print only `true` or `false`; exit 1 if not equivalent.
    #[arg(short = 'q', long)]
    pub quiet: bool,

    /// Extra diagnostics on stderr.
    #[arg(short = 'v', long)]
    pub verbose: bool,
}

#[derive(Serialize)]
struct CompareOutput {
    command: &'static str,
    option: String,
    equivalent: bool,
    /// chain → κ(chain).
    canonical_keys: BTreeMap<String, String>,
    /// κ → the chains of that material.
    orbits: BTreeMap<String, Vec<String>>,
    /// chain → an element g with g · chain = κ(chain).
    to_canonical: BTreeMap<String, String>,
    metadata: Metadata,
}

/// The first instance in which every chain is valid.
fn infer(args: &InstanceArgs, cfg: &Config, raw: &[String]) -> Result<Instance> {
    let atoms = args.atoms(cfg);
    for id in InstanceId::all() {
        let Ok(inst) = id.build(atoms.as_deref()) else {
            continue;
        };
        let Ok(syntax) = args.input_syntax(cfg, &inst) else {
            continue;
        };
        if raw.iter().all(|c| read_chain(&inst, c, syntax).is_ok()) {
            return Ok(inst);
        }
    }
    Err(
        "no option holds every chain (pass --option, and --atoms if the atoms are not j, k, l)"
            .into(),
    )
}

pub fn run(args: CompareArgs, cfg: &Config) -> Result<()> {
    let raw = collect_chains(&args.chains, &args.files)?;
    if raw.is_empty() {
        return Err("no chains to compare (pass chains or --file)".into());
    }
    let inst = match args.instance.option_name(cfg) {
        Some(_) => args.instance.instance(cfg)?,
        None => infer(&args.instance, cfg, &raw)?,
    };
    let syntax: Syntax = args.instance.input_syntax(cfg, &inst)?;
    let out_syntax = args.instance.output_syntax(cfg, &inst)?;
    let name = inst.id.name();

    let mut parsed: Vec<RowChain> = Vec::with_capacity(raw.len());
    for (i, c) in raw.iter().enumerate() {
        let (_, rc) = read_chain(&inst, c, syntax).map_err(|e| format!("chain {i} ({c}): {e}"))?;
        parsed.push(rc);
    }

    let mut canonical_keys = BTreeMap::new();
    let mut to_canonical = BTreeMap::new();
    let mut orbits: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (r, c) in raw.iter().zip(&parsed) {
        let (k, g) = kappa_with(&inst.rows, c);
        let k = write_chain(&inst, &k, out_syntax)?;
        canonical_keys.insert(r.clone(), k.clone());
        to_canonical.insert(r.clone(), element_name(&inst, g));
        orbits.entry(k).or_default().push(r.clone());
    }
    let equivalent = orbits.len() == 1;

    if args.verbose {
        eprintln!(
            "[laminar] option={name} |G|={} chains={} materials={} version={}",
            inst.rows.group().order(),
            raw.len(),
            orbits.len(),
            env!("CARGO_PKG_VERSION")
        );
    }

    if args.quiet {
        println!("{equivalent}");
        if !equivalent {
            std::process::exit(1);
        }
    } else if args.json {
        let out = CompareOutput {
            command: "compare",
            option: name,
            equivalent,
            canonical_keys,
            orbits,
            to_canonical,
            metadata: metadata(&inst, out_syntax),
        };
        println!("{}", serde_json::to_string(&out)?);
    } else {
        println!("[compare] option={name}");
        println!("equivalent: {equivalent}");
        println!("canonical_keys:");
        for (r, k) in &canonical_keys {
            println!("  {r}  →  {k}   (g = {})", to_canonical[r]);
        }
        println!("orbits:");
        for (k, rs) in &orbits {
            println!("  {k}: {} chain(s)", rs.len());
            for r in rs {
                println!("    - {r}");
            }
        }
    }
    Ok(())
}
