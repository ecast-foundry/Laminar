//! Sampling materials uniformly: a Markov chain over the chains of `n`
//! layers whose projection to the orbits `X_n / G` is uniform
//! (`spec/mcmc_design.md`).
//!
//! The chain runs on the valid chains `X_n` (rows of a [`RowSystem`], with
//! an optional adjacency rule), with target `π(x) ∝ |Stab(x)|`. Every orbit
//! `c` then weighs `|c| · |Stab(c)| = |G|`: the same for all, so the
//! materials are sampled uniformly. The proposals are symmetric and
//! G-equivariant; at each step one of them is drawn:
//!
//! - **mutation**: one layer takes another row (probability `(1 − ε)/2`);
//! - **swap**: two layers exchange their rows (`(1 − ε)/2`);
//! - **independent**: a whole new chain, uniform over the `qⁿ` chains (`ε`),
//!   which makes the chain irreducible.
//!
//! A proposal breaking the rule is rejected. Metropolis–Hastings accepts
//! `y` with probability `min(1, |Stab(y)| / |Stab(x)|)`. Each sample is the
//! canonical form `κ(x)` of the state.

use laminar_core::adjacency::Adjacency;
use laminar_core::canonical::{kappa, stabilizer};
use laminar_core::{RowChain, RowSystem, Spec};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// How to sample.
#[derive(Clone, Debug)]
pub struct SampleConfig {
    /// Layers.
    pub n: usize,
    /// Steps recorded (after the burn-in).
    pub steps: usize,
    /// Steps discarded first.
    pub burn_in: usize,
    /// Record one state every `thin` steps (`≥ 1`).
    pub thin: usize,
    /// Probability of the independent proposal.
    pub eps: f64,
    /// The seed of the generator.
    pub seed: u64,
}

impl Default for SampleConfig {
    fn default() -> Self {
        SampleConfig {
            n: 4,
            steps: 10_000,
            burn_in: 1_000,
            thin: 1,
            eps: 0.01,
            seed: 0,
        }
    }
}

/// What the sampling gives.
#[derive(Clone, Debug)]
pub struct SampleResult {
    /// The canonical forms of the states recorded.
    pub samples: Vec<RowChain>,
    /// The fraction of proposals accepted.
    pub acceptance: f64,
}

/// Why sampling cannot start.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SampleError {
    /// No chain of `n` layers satisfies the rule.
    NoValidChain(usize),
    /// `n`, `thin` or `eps` out of range.
    BadConfig(String),
}

impl std::fmt::Display for SampleError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SampleError::NoValidChain(n) => write!(f, "no valid chain of {n} layers"),
            SampleError::BadConfig(s) => write!(f, "{s}"),
        }
    }
}

impl std::error::Error for SampleError {}

/// The Markov chain.
pub struct MarkovChain<'a, S: Spec> {
    rs: &'a RowSystem<S>,
    rule: Option<&'a Adjacency>,
    x: RowChain,
    stab_x: usize,
    eps: f64,
    rng: StdRng,
    proposed: u64,
    accepted: u64,
}

impl<'a, S: Spec> MarkovChain<'a, S> {
    /// A chain started at a valid chain of `n ≥ 1` layers, drawn at random.
    pub fn new(
        rs: &'a RowSystem<S>,
        rule: Option<&'a Adjacency>,
        n: usize,
        eps: f64,
        seed: u64,
    ) -> Result<Self, SampleError> {
        if !(0.0..=1.0).contains(&eps) {
            return Err(SampleError::BadConfig(format!(
                "eps = {eps} is not in [0, 1]"
            )));
        }
        if n == 0 {
            return Err(SampleError::BadConfig(
                "a chain has at least one layer".into(),
            ));
        }
        let mut rng = StdRng::seed_from_u64(seed);
        let x = start(rs, rule, n, &mut rng).ok_or(SampleError::NoValidChain(n))?;
        let stab_x = stabilizer(rs, &x).elements().len();
        Ok(MarkovChain {
            rs,
            rule,
            x,
            stab_x,
            eps,
            rng,
            proposed: 0,
            accepted: 0,
        })
    }

    /// The state.
    pub fn current(&self) -> &[u16] {
        &self.x
    }

    /// The canonical form of the state: the material.
    pub fn canonical(&self) -> RowChain {
        kappa(self.rs, &self.x)
    }

    /// The fraction of proposals accepted so far.
    pub fn acceptance(&self) -> f64 {
        if self.proposed == 0 {
            0.0
        } else {
            self.accepted as f64 / self.proposed as f64
        }
    }

    /// One step. Returns whether the proposal was accepted.
    pub fn step(&mut self) -> bool {
        self.proposed += 1;
        let y = self.propose();
        if !self.rule.is_none_or(|r| r.accepts(&y)) {
            return false;
        }
        let stab_y = stabilizer(self.rs, &y).elements().len();
        // Accept with probability min(1, |Stab(y)| / |Stab(x)|).
        if stab_y >= self.stab_x || self.rng.gen_range(0..self.stab_x) < stab_y {
            self.x = y;
            self.stab_x = stab_y;
            self.accepted += 1;
            true
        } else {
            false
        }
    }

    fn propose(&mut self) -> RowChain {
        let n = self.x.len();
        let q = self.rs.q() as u16;
        let mut y = self.x.clone();
        let u: f64 = self.rng.gen();
        if u < self.eps {
            for r in y.iter_mut() {
                *r = self.rng.gen_range(0..q);
            }
        } else if u < self.eps + (1.0 - self.eps) / 2.0 || n < 2 {
            // Another row, uniform among the q − 1 others.
            if q > 1 {
                let i = self.rng.gen_range(0..n);
                let r = self.rng.gen_range(0..q - 1);
                y[i] = if r >= y[i] { r + 1 } else { r };
            }
        } else {
            let i = self.rng.gen_range(0..n);
            let mut j = self.rng.gen_range(0..n - 1);
            if j >= i {
                j += 1;
            }
            y.swap(i, j);
        }
        y
    }
}

/// A valid chain to start from: a random walk in the graph of the rule,
/// restarted up to a hundred times.
fn start<S: Spec>(
    rs: &RowSystem<S>,
    rule: Option<&Adjacency>,
    n: usize,
    rng: &mut StdRng,
) -> Option<RowChain> {
    let q = rs.q() as u16;
    let Some(rule) = rule else {
        return Some((0..n).map(|_| rng.gen_range(0..q)).collect());
    };
    for _ in 0..100 {
        let mut c = vec![rng.gen_range(0..q)];
        while c.len() < n {
            let last = *c.last().expect("non-empty");
            let next: Vec<u16> = (0..q).filter(|&y| rule.allows(last, y)).collect();
            if next.is_empty() {
                break;
            }
            c.push(next[rng.gen_range(0..next.len())]);
        }
        if c.len() == n {
            return Some(c);
        }
    }
    None
}

/// **Samples materials uniformly**: `steps / thin` canonical forms after a
/// burn-in.
pub fn sample<S: Spec>(
    rs: &RowSystem<S>,
    rule: Option<&Adjacency>,
    config: &SampleConfig,
) -> Result<SampleResult, SampleError> {
    if config.thin == 0 {
        return Err(SampleError::BadConfig("thin must be at least 1".into()));
    }
    let mut chain = MarkovChain::new(rs, rule, config.n, config.eps, config.seed)?;
    for _ in 0..config.burn_in {
        chain.step();
    }
    let mut samples = Vec::with_capacity(config.steps / config.thin);
    for t in 1..=config.steps {
        chain.step();
        if t % config.thin == 0 {
            samples.push(chain.canonical());
        }
    }
    Ok(SampleResult {
        samples,
        acceptance: chain.acceptance(),
    })
}
