//! `sample`: materials drawn uniformly at random (MCMC, `laminar-markov`),
//! for sizes too large to list. Several chains run in parallel; their
//! diagnostics (R̂, ESS, orbit types against the exact counts) are checked
//! on every run, and printed with `--diagnostics`.

use std::collections::BTreeMap;

use clap::Args;
use serde::Serialize;

use laminar_markov::{sample, Diagnostics, SampleConfig};

use crate::common::{metadata, write_chain, InstanceArgs, Metadata, Result};
use crate::config::Config;

#[derive(Args, Debug)]
pub struct SampleArgs {
    #[command(flatten)]
    pub instance: InstanceArgs,

    /// Number of layers.
    #[arg(short = 'n', long)]
    pub layers: usize,

    /// Steps of each chain, after its burn-in (with `--thin 100`, 1000
    /// draws per chain: enough for R̂ and ESS to say something).
    #[arg(long, default_value_t = 100_000)]
    pub steps: usize,

    /// Steps each chain discards first.
    #[arg(long, default_value_t = 1_000)]
    pub burn_in: usize,

    /// Record one state every `thin` steps.
    #[arg(long, default_value_t = 100)]
    pub thin: usize,

    /// Probability of a whole new chain at each step.
    #[arg(long, default_value_t = 0.01)]
    pub eps: f64,

    /// The seed: the same seed gives the same samples.
    #[arg(long, default_value_t = 0)]
    pub seed: u64,

    /// Independent chains, run in parallel. The samples are those of every
    /// chain, one chain after another.
    #[arg(long, default_value_t = 4)]
    pub chains: usize,

    /// Print the diagnostics: R̂ and ESS of each observable, and each orbit
    /// type drawn against its exact frequency (to stderr; in the JSON with
    /// `--json`). Warnings are printed in any case.
    #[arg(long)]
    pub diagnostics: bool,

    /// Print each material sampled once, with how often it was drawn.
    #[arg(long)]
    pub histogram: bool,

    /// Emit JSON.
    #[arg(long)]
    pub json: bool,
}

#[derive(Serialize)]
struct SampleOutput {
    command: &'static str,
    n: usize,
    steps: usize,
    burn_in: usize,
    thin: usize,
    eps: f64,
    seed: u64,
    chains: usize,
    acceptance: f64,
    samples: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    diagnostics: Option<DiagnosticsOut>,
    #[serde(skip_serializing_if = "Option::is_none")]
    histogram: Option<BTreeMap<String, usize>>,
    #[serde(flatten)]
    metadata: Metadata,
}

#[derive(Serialize)]
struct DiagnosticsOut {
    chains: usize,
    draws_per_chain: usize,
    acceptance: Vec<f64>,
    distinct: usize,
    materials: String,
    observables: Vec<ObservableOut>,
    orbit_types: Vec<TypeOut>,
    warnings: Vec<String>,
}

#[derive(Serialize)]
struct ObservableOut {
    name: String,
    mean: f64,
    ess: Option<f64>,
    rhat: Option<f64>,
}

#[derive(Serialize)]
struct TypeOut {
    class: String,
    order: usize,
    materials: String,
    expected: f64,
    observed: f64,
    /// `null` when infinite (a type with no material was drawn).
    z: Option<f64>,
    p: f64,
}

fn diagnostics_out(d: &Diagnostics) -> DiagnosticsOut {
    DiagnosticsOut {
        chains: d.chains,
        draws_per_chain: d.draws,
        acceptance: d.acceptance.clone(),
        distinct: d.distinct,
        materials: d.materials.clone(),
        observables: d
            .observables
            .iter()
            .map(|o| ObservableOut {
                name: o.name.clone(),
                mean: o.mean,
                ess: o.ess,
                rhat: o.rhat.filter(|r| r.is_finite()),
            })
            .collect(),
        orbit_types: d
            .orbit_types
            .iter()
            .map(|t| TypeOut {
                class: t.class.clone(),
                order: t.order,
                materials: t.materials.clone(),
                expected: t.expected,
                observed: t.observed,
                z: t.z.is_finite().then_some(t.z),
                p: t.p,
            })
            .collect(),
        warnings: d.warnings.clone(),
    }
}

fn opt(x: Option<f64>, digits: usize) -> String {
    match x {
        Some(v) if v.is_finite() => format!("{v:.digits$}"),
        Some(_) => "∞".into(),
        None => "—".into(),
    }
}

/// The diagnostics, as a report for a person.
fn report(d: &Diagnostics) -> String {
    let mut s = String::new();
    let acc: Vec<String> = d.acceptance.iter().map(|a| format!("{a:.3}")).collect();
    s += &format!(
        "diagnostics: {} chains × {} draws; acceptance {}\n",
        d.chains,
        d.draws,
        acc.join(", ")
    );
    s += &format!(
        "materials: N(n) = {}; {} distinct drawn\n",
        d.materials, d.distinct
    );
    let w = d
        .observables
        .iter()
        .map(|o| o.name.chars().count())
        .max()
        .unwrap_or(4)
        .max(10);
    // R̂ is two chars (R and a combining hat) but one column wide.
    s += &format!(
        "{:<w$}  {:>10}  {:>9}  {:>8}\n",
        "observable", "mean", "ESS", "R̂"
    );
    for o in &d.observables {
        s += &format!(
            "{:<w$}  {:>10.5}  {:>9}  {:>7}\n",
            o.name,
            o.mean,
            opt(o.ess, 0),
            opt(o.rhat, 4)
        );
    }
    s += &format!(
        "{:<6} {:>4}  {:>22}  {:>9}  {:>9}  {:>6}  {:>8}\n",
        "type", "|U|", "materials", "expected", "drawn", "z", "p"
    );
    for t in &d.orbit_types {
        s += &format!(
            "{:<6} {:>4}  {:>22}  {:>9.5}  {:>9.5}  {:>6}  {:>8.1e}\n",
            t.class,
            t.order,
            t.materials,
            t.expected,
            t.observed,
            opt(Some(t.z), 2),
            t.p
        );
    }
    if d.warnings.is_empty() {
        s += &format!(
            "ok: R̂ < {}, ESS ≥ {} per chain, p > {:.0e} for every orbit type\n",
            laminar_markov::diagnostics::RHAT_MAX,
            laminar_markov::diagnostics::ESS_PER_CHAIN_MIN,
            laminar_markov::diagnostics::P_MIN
        );
    }
    s
}

pub fn run(args: SampleArgs, cfg: &Config) -> Result<()> {
    let inst = args.instance.instance(cfg)?;
    let syntax = args.instance.output_syntax(cfg, &inst)?;
    let config = SampleConfig {
        n: args.layers,
        steps: args.steps,
        burn_in: args.burn_in,
        thin: args.thin,
        eps: args.eps,
        seed: args.seed,
        chains: args.chains,
    };
    let result = sample(&inst.rows, inst.rule.as_ref(), &config)?;
    let texts = result
        .samples
        .iter()
        .map(|c| write_chain(&inst, c, syntax))
        .collect::<Result<Vec<String>>>()?;
    let histogram = args.histogram.then(|| {
        let mut h = BTreeMap::new();
        for t in &texts {
            *h.entry(t.clone()).or_insert(0) += 1;
        }
        h
    });
    eprintln!(
        "[laminar] {} samples of n = {} ({} chains), acceptance {:.3}",
        texts.len(),
        args.layers,
        args.chains,
        result.acceptance
    );
    let d = &result.diagnostics;
    if args.diagnostics && !args.json {
        eprint!("{}", report(d));
    }
    for w in &d.warnings {
        eprintln!("[laminar] warning: {w}");
    }
    if !d.warnings.is_empty() && !args.diagnostics {
        eprintln!("[laminar] (--diagnostics for the whole report)");
    }
    if args.json {
        let out = SampleOutput {
            command: "sample",
            n: args.layers,
            steps: args.steps,
            burn_in: args.burn_in,
            thin: args.thin,
            eps: args.eps,
            seed: args.seed,
            chains: args.chains,
            acceptance: result.acceptance,
            diagnostics: args.diagnostics.then(|| diagnostics_out(d)),
            samples: if args.histogram { Vec::new() } else { texts },
            histogram,
            metadata: metadata(&inst, syntax),
        };
        println!("{}", serde_json::to_string(&out)?);
    } else if let Some(h) = histogram {
        for (t, k) in h {
            println!("{k}\t{t}");
        }
    } else {
        for t in texts {
            println!("{t}");
        }
    }
    Ok(())
}
