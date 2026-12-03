//! `sample`: materials drawn uniformly at random (MCMC, `laminar-markov`),
//! for sizes too large to list.

use std::collections::BTreeMap;

use clap::Args;
use serde::Serialize;

use laminar_markov::{sample, SampleConfig};

use crate::common::{metadata, write_chain, InstanceArgs, Metadata, Result};
use crate::config::Config;

#[derive(Args, Debug)]
pub struct SampleArgs {
    #[command(flatten)]
    pub instance: InstanceArgs,

    /// Number of layers.
    #[arg(short = 'n', long)]
    pub layers: usize,

    /// Steps recorded.
    #[arg(long, default_value_t = 10_000)]
    pub steps: usize,

    /// Steps discarded first.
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
    acceptance: f64,
    samples: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    histogram: Option<BTreeMap<String, usize>>,
    #[serde(flatten)]
    metadata: Metadata,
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
        "[laminar] {} samples of n = {}, acceptance {:.3}",
        texts.len(),
        args.layers,
        result.acceptance
    );
    if args.json {
        let out = SampleOutput {
            command: "sample",
            n: args.layers,
            steps: args.steps,
            burn_in: args.burn_in,
            thin: args.thin,
            eps: args.eps,
            seed: args.seed,
            acceptance: result.acceptance,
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
