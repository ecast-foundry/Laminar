//! The diagnostics: R̂ and ESS on series whose answer is known, and the
//! sampler against the orbit types of Strata (`strata-jam.json`), for sizes
//! that are not enumerated.

use laminar_core::canonical::kappa;
use laminar_core::instances::close_packed::{positions, rule};
use laminar_core::instances::jam::JamOption;
use laminar_core::{BigUint, RowChain, RowSystem, Spec};
use laminar_markov::diagnostics::{diagnose, ess, split_rhat, Diagnostics, P_MIN, RHAT_MAX};
use laminar_markov::{sample, SampleConfig};
use num_traits::ToPrimitive;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde_json::Value;

fn strata() -> Value {
    serde_json::from_str(include_str!(
        "../../laminar-core/tests/data/strata-jam.json"
    ))
    .expect("valid JSON")
}

fn big(v: &Value) -> BigUint {
    v.to_string().parse().expect("a natural number")
}

/// The values of one JAM option and `n` in Strata's export.
fn jam_values(option: &str, n: usize) -> Value {
    strata()["options"]
        .as_array()
        .unwrap()
        .iter()
        .find(|o| o["laminar"] == option)
        .expect("the option is exported")["values"]
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["n"].as_u64() == Some(n as u64))
        .expect("n is exported")
        .clone()
}

fn normal(rng: &mut StdRng) -> f64 {
    // Box–Muller.
    let (u, v): (f64, f64) = (rng.gen::<f64>().max(1e-300), rng.gen());
    (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
}

#[test]
fn ess_of_independent_draws_is_their_number() {
    let mut rng = StdRng::seed_from_u64(1);
    let chains: Vec<Vec<f64>> = (0..4)
        .map(|_| (0..5000).map(|_| normal(&mut rng)).collect())
        .collect();
    let e = ess(&chains).unwrap();
    assert!((0.9..1.1).contains(&(e / 20_000.0)), "ESS = {e}");
    let r = split_rhat(&chains).unwrap();
    assert!(r < 1.005, "R̂ = {r}");
}

#[test]
fn ess_of_an_autoregressive_series_is_n_times_one_minus_phi_over_one_plus_phi() {
    let phi: f64 = 0.9;
    let mut rng = StdRng::seed_from_u64(2);
    let chains: Vec<Vec<f64>> = (0..4)
        .map(|_| {
            let mut x = normal(&mut rng) / (1.0 - phi * phi).sqrt();
            (0..50_000)
                .map(|_| {
                    x = phi * x + normal(&mut rng);
                    x
                })
                .collect()
        })
        .collect();
    let expected = 200_000.0 * (1.0 - phi) / (1.0 + phi);
    let e = ess(&chains).unwrap();
    assert!(
        (0.85..1.15).contains(&(e / expected)),
        "ESS = {e}, expected {expected}"
    );
}

#[test]
fn rhat_sees_chains_that_disagree() {
    let mut rng = StdRng::seed_from_u64(3);
    let chains: Vec<Vec<f64>> = (0..4)
        .map(|k| (0..2000).map(|_| normal(&mut rng) + k as f64).collect())
        .collect();
    assert!(split_rhat(&chains).unwrap() > 1.5);
    // A trend inside one chain shows in its two halves.
    let trend = vec![(0..2000)
        .map(|i| i as f64 / 100.0 + normal(&mut rng))
        .collect::<Vec<_>>()];
    assert!(split_rhat(&trend).unwrap() > 1.5);
    // Constant: nothing to say; constant but different: not mixed at all.
    assert_eq!(split_rhat(&[vec![1.0; 10], vec![1.0; 10]]), None);
    assert_eq!(ess(&[vec![1.0; 10]]), None);
    assert_eq!(
        split_rhat(&[vec![1.0; 10], vec![2.0; 10]]),
        Some(f64::INFINITY)
    );
}

/// A run that passes: no warnings, R̂ and every |z| under their limits.
fn healthy(d: &Diagnostics) {
    assert!(d.warnings.is_empty(), "{:#?}", d.warnings);
    let (name, r) = d.max_rhat().unwrap();
    assert!(r < RHAT_MAX, "R̂ = {r} for {name}");
    let (class, p) = d.min_p().unwrap();
    assert!(p > P_MIN, "p = {p} for {class}");
    // The equal-neighbour observables vary, so R̂ says something.
    assert!(d
        .observables
        .iter()
        .any(|o| o.name.starts_with("equal") && o.rhat.is_some()));
}

/// The orbit types of the diagnostics are Strata's.
fn types_are_strata(d: &Diagnostics, values: &Value) {
    let a: Vec<BigUint> = values["orbit_types"]
        .as_array()
        .unwrap()
        .iter()
        .map(big)
        .collect();
    let total = big(&values["orbits"]);
    assert_eq!(d.materials, total.to_string());
    let n_f = total.to_f64().unwrap();
    for t in &d.orbit_types {
        let i: usize = t.class[1..].parse::<usize>().unwrap() - 1;
        assert_eq!(t.materials, a[i].to_string(), "{}", t.class);
        assert!((t.expected - a[i].to_f64().unwrap() / n_f).abs() < 1e-12);
    }
    // Every type with materials is listed.
    let listed = d.orbit_types.len();
    let nonzero = a.iter().filter(|x| **x != BigUint::from(0u8)).count();
    assert!(listed >= nonzero);
}

#[test]
fn pl_with_ten_layers_draws_each_orbit_type_as_often_as_strata_says() {
    let rs = JamOption::PL.row_system(None).unwrap();
    let config = SampleConfig {
        n: 10,
        steps: 200_000,
        burn_in: 2_000,
        thin: 10,
        eps: 0.05,
        seed: 11,
        chains: 4,
    };
    let r = sample(&rs, None, &config).unwrap();
    let d = &r.diagnostics;
    assert_eq!((d.chains, d.draws), (4, 20_000));
    assert_eq!(r.samples.len(), 80_000);
    types_are_strata(d, &jam_values("PL", 10));
    healthy(d);
}

#[test]
fn one_h_with_eight_layers_too() {
    let rs = JamOption::OneH.row_system(None).unwrap();
    let config = SampleConfig {
        n: 8,
        steps: 200_000,
        burn_in: 2_000,
        thin: 10,
        eps: 0.05,
        seed: 12,
        chains: 4,
    };
    let d = sample(&rs, None, &config).unwrap().diagnostics;
    types_are_strata(&d, &jam_values("OneH", 8));
    healthy(&d);
}

#[test]
fn close_packing_with_its_rule_too() {
    let rs = positions(None);
    let r = rule(&rs);
    let n = 12;
    let config = SampleConfig {
        n,
        steps: 200_000,
        burn_in: 2_000,
        thin: 10,
        eps: 0.05,
        seed: 13,
        chains: 4,
    };
    let d = sample(&rs, Some(&r), &config).unwrap().diagnostics;
    let stacks = strata()["close_packed"]["open"]
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["n"].as_u64() == Some(n as u64))
        .unwrap()["stacks"]
        .clone();
    assert_eq!(d.materials, big(&stacks).to_string());
    healthy(&d);
}

/// Chains drawn uniformly over the chains `X_n`, not over the materials:
/// each material weighs its orbit, `|G| / |Stab|`.
fn uniform_over_chains<S: Spec>(
    rs: &RowSystem<S>,
    n: usize,
    chains: usize,
    draws: usize,
) -> Vec<Vec<RowChain>> {
    let mut rng = StdRng::seed_from_u64(5);
    let q = rs.q() as u16;
    (0..chains)
        .map(|_| {
            (0..draws)
                .map(|_| {
                    let c: RowChain = (0..n).map(|_| rng.gen_range(0..q)).collect();
                    kappa(rs, &c)
                })
                .collect()
        })
        .collect()
}

#[test]
fn a_sampler_without_the_correction_fails_the_orbit_types() {
    let rs = JamOption::PL.row_system(None).unwrap();
    let chains = uniform_over_chains(&rs, 6, 4, 5_000);
    let d = diagnose(&rs, None, 6, &chains, vec![1.0; 4]);
    types_are_strata(&d, &jam_values("PL", 6));
    let (class, p) = d.min_p().unwrap();
    assert!(p < 1e-12, "p = {p} for {class}");
    let (_, z) = d.max_z().unwrap();
    assert!(z > 8.0, "z = {z}");
    assert!(
        d.warnings.iter().any(|w| w.contains("not uniform")),
        "{:#?}",
        d.warnings
    );
}

#[test]
fn chains_stuck_apart_are_flagged() {
    let rs = JamOption::PL.row_system(None).unwrap();
    // Two chains, each stuck at one material of a different type.
    let a = kappa(&rs, &[0, 0, 0, 0, 0, 0]);
    let b = kappa(&rs, &[0, 1, 2, 0, 2, 1]);
    let d = diagnose(&rs, None, 6, &[vec![a; 50], vec![b; 50]], vec![0.0, 0.0]);
    assert!(
        d.warnings.iter().any(|w| w.contains("R̂")),
        "{:#?}",
        d.warnings
    );
    assert!(
        d.warnings.iter().any(|w| w.contains("accepted")),
        "{:#?}",
        d.warnings
    );
    assert_eq!(d.distinct, 2);
}
