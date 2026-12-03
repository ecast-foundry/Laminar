//! Polynomials with natural coefficients in one variable per kind of layer.
//!
//! Strata: `MvPolynomial ι ℤ` in `Framework/Kinds.lean`,
//! `Framework/PolyaWeight.lean`. The monomial `∏ X_i^{s_i}` marks `s_i`
//! layers of kind `i`.

use std::collections::BTreeMap;
use std::fmt;

use num_bigint::BigUint;
use num_traits::Zero;

/// A polynomial `Σ c_s ∏ X_i^{s_i}` with `c_s ∈ ℕ`.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct Poly {
    vars: usize,
    terms: BTreeMap<Vec<u32>, BigUint>,
}

impl Poly {
    /// The zero polynomial in `vars` variables.
    pub fn zero(vars: usize) -> Self {
        Poly {
            vars,
            terms: BTreeMap::new(),
        }
    }

    /// The constant `c`.
    pub fn constant(vars: usize, c: BigUint) -> Self {
        let mut p = Self::zero(vars);
        p.add_term(vec![0; vars], c);
        p
    }

    /// `c · X_i^e`.
    pub fn monomial(vars: usize, i: usize, e: u32, c: BigUint) -> Self {
        let mut exp = vec![0; vars];
        exp[i] = e;
        let mut p = Self::zero(vars);
        p.add_term(exp, c);
        p
    }

    /// The number of variables.
    pub fn vars(&self) -> usize {
        self.vars
    }

    /// Adds `c · X^exp`.
    pub fn add_term(&mut self, exp: Vec<u32>, c: BigUint) {
        if c.is_zero() {
            return;
        }
        let e = self.terms.entry(exp).or_insert_with(BigUint::zero);
        *e += c;
    }

    /// The coefficient of `X^exp`.
    pub fn coeff(&self, exp: &[u32]) -> BigUint {
        self.terms.get(exp).cloned().unwrap_or_default()
    }

    /// The terms, in increasing order of exponents.
    pub fn terms(&self) -> impl Iterator<Item = (&Vec<u32>, &BigUint)> {
        self.terms.iter()
    }

    /// `self + other`.
    pub fn add(&self, other: &Poly) -> Poly {
        let mut out = self.clone();
        for (e, c) in &other.terms {
            out.add_term(e.clone(), c.clone());
        }
        out
    }

    /// `self · other`.
    pub fn mul(&self, other: &Poly) -> Poly {
        let mut out = Poly::zero(self.vars);
        for (e1, c1) in &self.terms {
            for (e2, c2) in &other.terms {
                let e: Vec<u32> = e1.iter().zip(e2).map(|(a, b)| a + b).collect();
                out.add_term(e, c1 * c2);
            }
        }
        out
    }

    /// `selfᵏ`.
    pub fn pow(&self, k: usize) -> Poly {
        let mut out = Poly::constant(self.vars, BigUint::from(1u32));
        for _ in 0..k {
            out = out.mul(self);
        }
        out
    }

    /// `self / d`, every coefficient divisible (checked).
    pub fn exact_div(&self, d: usize) -> Poly {
        let mut out = Poly::zero(self.vars);
        for (e, c) in &self.terms {
            out.add_term(e.clone(), crate::counting::exact_div(c.clone(), d));
        }
        out
    }

    /// The value at `X_i = 1`: the sum of the coefficients.
    pub fn total(&self) -> BigUint {
        self.terms.values().sum()
    }

    /// For one variable: the coefficients of `X⁰, X¹, …, X^deg`.
    pub fn coefficients_1d(&self) -> Vec<BigUint> {
        assert_eq!(self.vars, 1, "coefficients_1d needs one variable");
        let deg = self.terms.keys().map(|e| e[0]).max().unwrap_or(0) as usize;
        (0..=deg).map(|k| self.coeff(&[k as u32])).collect()
    }
}

impl fmt::Display for Poly {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.terms.is_empty() {
            return write!(f, "0");
        }
        let mut parts = Vec::new();
        for (e, c) in self.terms.iter().rev() {
            let mono: Vec<String> = e
                .iter()
                .enumerate()
                .filter(|(_, &k)| k > 0)
                .map(|(i, &k)| {
                    let x = if self.vars == 1 {
                        "X".to_string()
                    } else {
                        format!("X{i}")
                    };
                    if k == 1 {
                        x
                    } else {
                        format!("{x}^{k}")
                    }
                })
                .collect();
            let s = match (mono.is_empty(), c == &BigUint::from(1u32)) {
                (true, _) => c.to_string(),
                (false, true) => mono.join(" "),
                (false, false) => format!("{c} {}", mono.join(" ")),
            };
            parts.push(s);
        }
        write!(f, "{}", parts.join(" + "))
    }
}
