//! **Diagnostics** of a sampling run (`spec/mcmc_design.md` §8, Q2, Q4).
//!
//! Several chains are run from independent random starts. Each draw is a
//! material (an orbit), so only quantities invariant under `G` are watched:
//!
//! - `|Stab|`, the order of the stabilizer;
//! - for each class `Uᵢ` of subgroups, whether the stabilizer is in `Uᵢ`
//!   (the orbit type);
//! - for each orbit of rows under `G`, the fraction of layers whose row is
//!   in it (when there is more than one);
//! - the fraction of layers whose row equals the row one layer up, and two
//!   layers up (`G` acts on all rows by one bijection and at most reverses
//!   the layers, so both are invariant). In close packing the first is 0 by
//!   the rule and the second is the fraction of `h` layers (Jagodzinski).
//!
//! For each one: its mean, the **split R̂** and the **effective sample size**
//! (ESS) over all chains, as in Vehtari, Gelman, Simpson, Carpenter and
//! Bürkner (2021), *Rank-normalization, folding, and localization: an
//! improved R̂*, Bayesian Analysis 16(2), without the rank normalization
//! (the observables are discrete). The ESS sums the autocorrelations by
//! Geyer's initial positive and monotone sequence.
//!
//! **The orbit types against the exact counts.** Sampling is uniform over
//! the materials, so the fraction of draws of type `Uᵢ` must be `aᵢ / N(n)`,
//! with `aᵢ` the number of materials of that type (`counting::orbit_types`,
//! checked against Strata). Each type gets `z = (p̂ − p) / √(p(1 − p)/ESS)`,
//! with the ESS of its indicator, and a two-sided p-value: normal when the
//! effective counts are large, Poisson (with `λ = p · ESS`) for a rare type,
//! where one draw too many is not yet a sign of bias. This is exact for
//! every `n`, without enumerating: a biased sampler (e.g. without the
//! Metropolis–Hastings correction) fails it.

use std::collections::HashSet;

use laminar_core::adjacency::Adjacency;
use laminar_core::canonical::stabilizer;
use laminar_core::counting::{orbit_types, orbit_types_adj};
use laminar_core::row_system::write_row;
use laminar_core::subgroups::class_of;
use laminar_core::{RowChain, RowSystem, Spec};
use num_traits::ToPrimitive;

/// R̂ above this: the chains have not mixed (Vehtari et al. 2021).
pub const RHAT_MAX: f64 = 1.01;
/// ESS below this many per chain: too few independent draws.
pub const ESS_PER_CHAIN_MIN: f64 = 100.0;
/// A p-value below this for an orbit type: the frequencies are not uniform
/// (about `|z| > 4` for a normal).
pub const P_MIN: f64 = 1e-4;

/// One observable over all the chains.
#[derive(Clone, Debug)]
pub struct Observable {
    /// Its name: `|Stab|`, `type U4`, `rows ~ +0*j(+k-k)`.
    pub name: String,
    /// The mean over all draws.
    pub mean: f64,
    /// The effective sample size; `None` if the observable is constant.
    pub ess: Option<f64>,
    /// Split R̂; `None` if the observable is constant.
    pub rhat: Option<f64>,
}

/// One orbit type: the frequency sampled against the exact one.
#[derive(Clone, Debug)]
pub struct TypeCheck {
    /// The class of the stabilizer (`U1`, …).
    pub class: String,
    /// The order of its subgroups.
    pub order: usize,
    /// `aᵢ`, the number of materials of this type (exact, as text).
    pub materials: String,
    /// `aᵢ / N(n)`.
    pub expected: f64,
    /// The fraction of draws of this type.
    pub observed: f64,
    /// `(observed − expected) / standard error`; infinite if a type with no
    /// material was drawn.
    pub z: f64,
    /// The two-sided p-value of the frequency drawn, if sampling is uniform.
    pub p: f64,
}

/// The diagnostics of a run.
#[derive(Clone, Debug)]
pub struct Diagnostics {
    /// The number of chains.
    pub chains: usize,
    /// Draws recorded per chain.
    pub draws: usize,
    /// The acceptance rate of each chain.
    pub acceptance: Vec<f64>,
    /// Distinct materials drawn.
    pub distinct: usize,
    /// `N(n)`, the number of materials (exact, as text).
    pub materials: String,
    /// The observables.
    pub observables: Vec<Observable>,
    /// The orbit types (only those with materials, or drawn).
    pub orbit_types: Vec<TypeCheck>,
    /// What looks wrong, in words; empty if nothing does.
    pub warnings: Vec<String>,
}

impl Diagnostics {
    /// The largest R̂, with its observable.
    pub fn max_rhat(&self) -> Option<(&str, f64)> {
        self.observables
            .iter()
            .filter_map(|o| o.rhat.map(|r| (o.name.as_str(), r)))
            .max_by(|a, b| a.1.total_cmp(&b.1))
    }

    /// The smallest ESS, with its observable.
    pub fn min_ess(&self) -> Option<(&str, f64)> {
        self.observables
            .iter()
            .filter_map(|o| o.ess.map(|e| (o.name.as_str(), e)))
            .min_by(|a, b| a.1.total_cmp(&b.1))
    }

    /// The largest `|z|` of the orbit types, with its class.
    pub fn max_z(&self) -> Option<(&str, f64)> {
        self.orbit_types
            .iter()
            .map(|t| (t.class.as_str(), t.z.abs()))
            .max_by(|a, b| a.1.total_cmp(&b.1))
    }

    /// The smallest p-value of the orbit types, with its class.
    pub fn min_p(&self) -> Option<(&str, f64)> {
        self.orbit_types
            .iter()
            .map(|t| (t.class.as_str(), t.p))
            .min_by(|a, b| a.1.total_cmp(&b.1))
    }
}

/// The diagnostics of `chains` (the canonical draws of each chain, all of
/// the same length) of `n` layers.
pub fn diagnose<S: Spec>(
    rs: &RowSystem<S>,
    rule: Option<&Adjacency>,
    n: usize,
    chains: &[Vec<RowChain>],
    acceptance: Vec<f64>,
) -> Diagnostics {
    let classes = rs.spec().subgroup_classes();
    let exact = match rule {
        None => orbit_types(rs, &classes, n),
        Some(r) => orbit_types_adj(rs, r, &classes, n),
    };
    let total: laminar_core::BigUint = exact.iter().sum();
    let total_f = total.to_f64().unwrap_or(f64::INFINITY);

    // The row orbits, and which one each row is in.
    let row_orbits = rs.row_orbits();
    let mut orbit_of = vec![0usize; rs.q()];
    for (j, o) in row_orbits.iter().enumerate() {
        for &r in o {
            orbit_of[r as usize] = j;
        }
    }

    // Per draw: the class of its stabilizer, and its rows by orbit.
    let mut class_series: Vec<Vec<usize>> = Vec::with_capacity(chains.len());
    let mut stab_series: Vec<Vec<f64>> = Vec::with_capacity(chains.len());
    let mut row_series: Vec<Vec<Vec<f64>>> = vec![Vec::new(); row_orbits.len()];
    let mut equal_series: [Vec<Vec<f64>>; 2] = [Vec::new(), Vec::new()];
    let mut distinct: HashSet<&RowChain> = HashSet::new();
    for chain in chains {
        let mut cls = Vec::with_capacity(chain.len());
        let mut st = Vec::with_capacity(chain.len());
        let mut rows = vec![Vec::with_capacity(chain.len()); row_orbits.len()];
        let mut equal = [
            Vec::with_capacity(chain.len()),
            Vec::with_capacity(chain.len()),
        ];
        for c in chain {
            for (d, e) in equal.iter_mut().enumerate() {
                let gap = d + 1;
                if n > gap {
                    let k = (0..n - gap).filter(|&i| c[i] == c[i + gap]).count();
                    e.push(k as f64 / (n - gap) as f64);
                }
            }
            distinct.insert(c);
            let h = stabilizer(rs, c);
            st.push(h.order() as f64);
            cls.push(class_of(&classes, &h).expect("a stabilizer is in some class"));
            let mut by = vec![0usize; row_orbits.len()];
            for &r in c {
                by[orbit_of[r as usize]] += 1;
            }
            for (j, k) in by.into_iter().enumerate() {
                rows[j].push(k as f64 / n as f64);
            }
        }
        class_series.push(cls);
        stab_series.push(st);
        for (j, s) in rows.into_iter().enumerate() {
            row_series[j].push(s);
        }
        for (d, e) in equal.into_iter().enumerate() {
            equal_series[d].push(e);
        }
    }

    let draws = chains.first().map_or(0, Vec::len);
    let all = (chains.len() * draws) as f64;
    let mut observables = vec![observable("|Stab|".into(), &stab_series)];
    let mut orbit_types_out = Vec::new();
    for (i, class) in classes.iter().enumerate() {
        let ind: Vec<Vec<f64>> = class_series
            .iter()
            .map(|s| s.iter().map(|&c| f64::from(u8::from(c == i))).collect())
            .collect();
        let expected = exact[i].to_f64().unwrap_or(0.0) / total_f;
        let observed = ind.iter().flatten().sum::<f64>() / all.max(1.0);
        if expected == 0.0 && observed == 0.0 {
            continue;
        }
        let obs = observable(format!("type {}", class.name), &ind);
        let ess = obs.ess.or(observables[0].ess).unwrap_or(all);
        let (z, p) = if expected == 0.0 || expected == 1.0 {
            if observed == expected {
                (0.0, 1.0)
            } else {
                (f64::INFINITY, 0.0)
            }
        } else {
            let z = (observed - expected) / (expected * (1.0 - expected) / ess).sqrt();
            (z, p_value(expected, observed, ess, z))
        };
        orbit_types_out.push(TypeCheck {
            class: class.name.clone(),
            order: class.order(),
            materials: exact[i].to_string(),
            expected,
            observed,
            z,
            p,
        });
        observables.push(obs);
    }
    for (d, s) in equal_series.iter().enumerate() {
        if n > d + 1 {
            observables.push(observable(format!("equal rows at distance {}", d + 1), s));
        }
    }
    if row_orbits.len() > 1 {
        for (j, o) in row_orbits.iter().enumerate() {
            let name = format!("rows ~ {}", write_row(rs.row(o[0])));
            observables.push(observable(name, &row_series[j]));
        }
    }

    let mut warnings = Vec::new();
    let m = chains.len();
    if draws < 4 {
        warnings.push(format!(
            "{draws} draws per chain: too few for R̂ and ESS (at least 4)"
        ));
    }
    for o in &observables {
        if let Some(r) = o.rhat {
            if r > RHAT_MAX {
                warnings.push(format!(
                    "R̂ = {r:.3} > {RHAT_MAX} for {}: the chains have not mixed",
                    o.name
                ));
            }
        }
        if let Some(e) = o.ess {
            if e < ESS_PER_CHAIN_MIN * m as f64 {
                warnings.push(format!(
                    "ESS = {e:.0} < {:.0} for {}: too few independent draws",
                    ESS_PER_CHAIN_MIN * m as f64,
                    o.name
                ));
            }
        }
    }
    if draws >= 4 && observables.iter().all(|o| o.rhat.is_none()) {
        warnings.push("every observable was constant: R̂ and ESS say nothing".into());
    }
    for t in &orbit_types_out {
        if t.p < P_MIN {
            warnings.push(format!(
                "type {}: {:.5} drawn, {:.5} expected (z = {:.1}, p = {:.1e}): not uniform",
                t.class, t.observed, t.expected, t.z, t.p
            ));
        }
    }
    for (i, a) in acceptance.iter().enumerate() {
        if *a < 0.01 {
            warnings.push(format!(
                "chain {i} accepted {:.2}% of its proposals",
                100.0 * a
            ));
        }
    }

    Diagnostics {
        chains: m,
        draws,
        acceptance,
        distinct: distinct.len(),
        materials: total.to_string(),
        observables,
        orbit_types: orbit_types_out,
        warnings,
    }
}

fn observable(name: String, chains: &[Vec<f64>]) -> Observable {
    let n: usize = chains.iter().map(Vec::len).sum();
    let mean = chains.iter().flatten().sum::<f64>() / (n.max(1) as f64);
    Observable {
        name,
        mean,
        ess: ess(chains),
        rhat: split_rhat(chains),
    }
}

/// The two-sided p-value of a frequency `observed` where `expected` was
/// expected, over `ess` effective draws: normal when both effective counts
/// are at least 25, Poisson with `λ = expected · ess` otherwise (rare types).
fn p_value(expected: f64, observed: f64, ess: f64, z: f64) -> f64 {
    let lambda = expected * ess;
    if lambda >= 25.0 && (1.0 - expected) * ess >= 25.0 {
        return erfc(z.abs() / std::f64::consts::SQRT_2).min(1.0);
    }
    if lambda > (1.0 - expected) * ess {
        // The rare side is "not of this type".
        return p_value(1.0 - expected, 1.0 - observed, ess, -z);
    }
    let k = (observed * ess).round() as u64;
    let tail = if (k as f64) >= lambda {
        poisson_upper(lambda, k)
    } else {
        poisson_lower(lambda, k)
    };
    (2.0 * tail).min(1.0)
}

fn ln_poisson(lambda: f64, i: u64) -> f64 {
    -lambda + i as f64 * lambda.ln() - ln_factorial(i)
}

fn ln_factorial(i: u64) -> f64 {
    if i < 32 {
        (2..=i).map(|j| (j as f64).ln()).sum()
    } else {
        // Stirling, with two corrections: error below 1e-10 for i ≥ 32.
        let x = i as f64;
        x * x.ln() - x + 0.5 * (2.0 * std::f64::consts::PI * x).ln() + 1.0 / (12.0 * x)
            - 1.0 / (360.0 * x * x * x)
    }
}

/// `P(X ≥ k)` for `X ~ Poisson(λ)`, `k ≥ λ`: the terms decrease.
fn poisson_upper(lambda: f64, k: u64) -> f64 {
    let mut sum = 0.0;
    let mut i = k;
    loop {
        let t = ln_poisson(lambda, i).exp();
        sum += t;
        if t < 1e-17 * sum || t == 0.0 {
            return sum;
        }
        i += 1;
    }
}

/// `P(X ≤ k)` for `X ~ Poisson(λ)`.
fn poisson_lower(lambda: f64, k: u64) -> f64 {
    (0..=k).map(|i| ln_poisson(lambda, i).exp()).sum()
}

/// The complementary error function (Numerical Recipes `erfcc`, relative
/// error below 1.2e-7).
fn erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let r = t
        * (-z * z - 1.265_512_23
            + t * (1.000_023_68
                + t * (0.374_091_96
                    + t * (0.096_784_18
                        + t * (-0.186_288_06
                            + t * (0.278_868_07
                                + t * (-1.135_203_98
                                    + t * (1.488_515_87
                                        + t * (-0.822_152_23 + t * 0.170_872_77)))))))))
            .exp();
    if x >= 0.0 {
        r
    } else {
        2.0 - r
    }
}

/// Each chain cut into its two halves (the middle draw of an odd chain is
/// dropped), so that a trend inside one chain shows as disagreement.
fn split(chains: &[Vec<f64>]) -> Option<Vec<&[f64]>> {
    let n = chains.iter().map(Vec::len).min()? / 2;
    if n < 2 {
        return None;
    }
    let mut out = Vec::with_capacity(2 * chains.len());
    for c in chains {
        out.push(&c[..n]);
        out.push(&c[c.len() - n..]);
    }
    Some(out)
}

fn mean(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / x.len() as f64
}

/// The sample variance (`n − 1` in the denominator).
fn var(x: &[f64]) -> f64 {
    let m = mean(x);
    x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (x.len() as f64 - 1.0)
}

/// **Split R̂**: `√(V̂⁺ / W)` over the half-chains, with `W` the mean of
/// their variances and `V̂⁺ = (N − 1)/N · W + B/N`, `B/N` the variance of
/// their means. Near 1 when the chains agree. `None` for a constant
/// observable or fewer than 4 draws per chain; infinite when each chain is
/// constant but they differ.
pub fn split_rhat(chains: &[Vec<f64>]) -> Option<f64> {
    let parts = split(chains)?;
    let n = parts[0].len() as f64;
    let w = mean(&parts.iter().map(|p| var(p)).collect::<Vec<_>>());
    let b_over_n = var(&parts.iter().map(|p| mean(p)).collect::<Vec<_>>());
    if w == 0.0 {
        return if b_over_n == 0.0 {
            None
        } else {
            Some(f64::INFINITY)
        };
    }
    Some((((n - 1.0) / n * w + b_over_n) / w).sqrt())
}

/// **Effective sample size** over all chains (split in halves): `M N / τ`,
/// with `τ = −1 + 2 Σ ρ̂ₜ` and `ρ̂ₜ = 1 − (W − mean autocovariance at t) / V̂⁺`,
/// summed by Geyer's initial positive and monotone sequence. `None` for a
/// constant observable or fewer than 4 draws per chain.
pub fn ess(chains: &[Vec<f64>]) -> Option<f64> {
    let parts = split(chains)?;
    let m = parts.len();
    let n = parts[0].len();
    let nf = n as f64;
    let acov: Vec<Vec<f64>> = parts.iter().map(|p| autocov(p)).collect();
    let mean_var = acov.iter().map(|a| a[0]).sum::<f64>() / m as f64 * nf / (nf - 1.0);
    let mut var_plus = mean_var * (nf - 1.0) / nf;
    if m > 1 {
        var_plus += var(&parts.iter().map(|p| mean(p)).collect::<Vec<_>>());
    }
    if var_plus == 0.0 {
        return None;
    }
    let rho =
        |t: usize| 1.0 - (mean_var - acov.iter().map(|a| a[t]).sum::<f64>() / m as f64) / var_plus;

    // Pairs ρ̂(2k) + ρ̂(2k+1) while positive (initial positive sequence).
    let mut r = vec![0.0; n];
    r[0] = 1.0;
    r[1] = rho(1);
    let (mut even, mut odd) = (1.0, r[1]);
    let mut t = 1;
    while t + 3 < n && even + odd > 0.0 {
        even = rho(t + 1);
        odd = rho(t + 2);
        if even + odd >= 0.0 {
            r[t + 1] = even;
            r[t + 2] = odd;
        }
        t += 2;
    }
    let max_t = t.saturating_sub(2).max(1);
    if even > 0.0 && max_t + 1 < n {
        r[max_t + 1] = even;
    }
    // Monotone: each pair no larger than the one before.
    let mut t = 1;
    while t + 2 <= max_t {
        if r[t + 1] + r[t + 2] > r[t - 1] + r[t] {
            r[t + 1] = (r[t - 1] + r[t]) / 2.0;
            r[t + 2] = r[t + 1];
        }
        t += 2;
    }
    let total = (m * n) as f64;
    let tail = if max_t + 1 < n { r[max_t + 1] } else { 0.0 };
    let tau = (-1.0 + 2.0 * r[..=max_t].iter().sum::<f64>() + tail).max(1.0 / total.log10());
    Some(total / tau)
}

/// The autocovariances of `x` at every lag (divided by `n`), by FFT.
fn autocov(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mu = mean(x);
    let size = (2 * n).next_power_of_two();
    let mut re: Vec<f64> = x.iter().map(|v| v - mu).collect();
    re.resize(size, 0.0);
    let mut im = vec![0.0; size];
    fft(&mut re, &mut im, false);
    for i in 0..size {
        re[i] = re[i] * re[i] + im[i] * im[i];
        im[i] = 0.0;
    }
    fft(&mut re, &mut im, true);
    re.truncate(n);
    for v in &mut re {
        *v /= n as f64;
    }
    re
}

/// An in-place radix-2 FFT (`re.len()` a power of two); the inverse is
/// scaled by `1/len`.
fn fft(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    let mut j = 0;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2;
    while len <= n {
        let ang = sign * 2.0 * std::f64::consts::PI / len as f64;
        let (wr, wi) = (ang.cos(), ang.sin());
        for start in (0..n).step_by(len) {
            let (mut cr, mut ci) = (1.0, 0.0);
            for k in 0..len / 2 {
                let (a, b) = (start + k, start + k + len / 2);
                let tr = re[b] * cr - im[b] * ci;
                let ti = re[b] * ci + im[b] * cr;
                re[b] = re[a] - tr;
                im[b] = im[a] - ti;
                re[a] += tr;
                im[a] += ti;
                let nr = cr * wr - ci * wi;
                ci = cr * wi + ci * wr;
                cr = nr;
            }
        }
        len <<= 1;
    }
    if inverse {
        for i in 0..n {
            re[i] /= n as f64;
            im[i] /= n as f64;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p_values() {
        // Normal: |z| = 1.96 is 5%.
        assert!((erfc(1.96 / std::f64::consts::SQRT_2) - 0.05).abs() < 1e-4);
        // Poisson: λ = 0.05, one draw: P(X ≥ 1) = 1 − e^−0.05.
        let p = p_value(0.05 / 400.0, 1.0 / 400.0, 400.0, 4.2);
        assert!((p - 2.0 * (1.0 - (-0.05f64).exp())).abs() < 1e-12, "{p}");
        // Five draws where 0.05 were expected: biased.
        assert!(p_value(0.05 / 400.0, 5.0 / 400.0, 400.0, 30.0) < 1e-7);
        // Exact sums against Stirling at the switch.
        let direct: f64 = (2..=40u64).map(|j| (j as f64).ln()).sum();
        assert!((ln_factorial(40) - direct).abs() < 1e-9);
    }

    #[test]
    fn autocov_by_fft_agrees_with_the_definition() {
        let x: Vec<f64> = (0..37).map(|i| ((i * 7919) % 101) as f64 / 10.0).collect();
        let n = x.len();
        let mu = mean(&x);
        let fast = autocov(&x);
        for t in 0..n {
            let slow: f64 = (0..n - t)
                .map(|i| (x[i] - mu) * (x[i + t] - mu))
                .sum::<f64>()
                / n as f64;
            assert!(
                (fast[t] - slow).abs() < 1e-9,
                "lag {t}: {} vs {slow}",
                fast[t]
            );
        }
    }
}
