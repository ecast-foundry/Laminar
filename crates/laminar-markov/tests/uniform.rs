//! The samples are uniform over the materials: every material appears, and
//! each about as often as the others.

use std::collections::HashMap;

use laminar_core::augment::augment_to;
use laminar_core::instances::close_packed::{positions, rule};
use laminar_core::instances::jam::JamOption;
use laminar_core::{RowSystem, Spec};
use laminar_markov::{sample, SampleConfig, SampleError};

/// Samples, then compares the frequencies with `1 / N`.
fn check<S: Spec>(rs: &RowSystem<S>, rule: Option<&laminar_core::adjacency::Adjacency>, n: usize) {
    let materials = augment_to(rs, n, rule);
    let config = SampleConfig {
        n,
        steps: 60_000 * materials.len(),
        burn_in: 2_000,
        thin: 1,
        eps: 0.05,
        seed: 7,
        chains: 1,
    };
    let result = sample(rs, rule, &config).unwrap();
    let mut seen: HashMap<Vec<u16>, usize> = HashMap::new();
    for s in &result.samples {
        *seen.entry(s.clone()).or_insert(0) += 1;
    }
    assert_eq!(seen.len(), materials.len(), "every material is sampled");
    for m in &materials {
        assert!(seen.contains_key(m), "the samples are canonical forms");
    }
    let mean = result.samples.len() as f64 / materials.len() as f64;
    for (m, &k) in &seen {
        let r = k as f64 / mean;
        assert!(
            (0.85..1.15).contains(&r),
            "{m:?}: {r:.3} of the mean (n = {n})"
        );
    }
    assert!(result.acceptance > 0.0);
}

#[test]
fn one_h_is_sampled_uniformly() {
    let rs = JamOption::OneH.row_system(None).unwrap();
    check(&rs, None, 2);
    check(&rs, None, 3);
}

#[test]
fn close_packing_with_its_rule_is_sampled_uniformly() {
    let rs = positions(None);
    let r = rule(&rs);
    check(&rs, Some(&r), 6);
    check(&rs, Some(&r), 7);
}

#[test]
fn bad_configurations_are_refused() {
    let rs = JamOption::PL.row_system(None).unwrap();
    let bad = SampleConfig {
        thin: 0,
        ..SampleConfig::default()
    };
    assert!(matches!(
        sample(&rs, None, &bad),
        Err(SampleError::BadConfig(_))
    ));
    let bad = SampleConfig {
        eps: 1.5,
        ..SampleConfig::default()
    };
    assert!(matches!(
        sample(&rs, None, &bad),
        Err(SampleError::BadConfig(_))
    ));
    // Close packing: one position, so no two adjacent layers.
    let cp = positions(None);
    let one = laminar_core::adjacency::Adjacency::new(&cp, "never", |_, _| false).unwrap();
    let cfg = SampleConfig {
        n: 2,
        ..SampleConfig::default()
    };
    assert_eq!(
        sample(&cp, Some(&one), &cfg).unwrap_err(),
        SampleError::NoValidChain(2)
    );
}
