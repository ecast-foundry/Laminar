//! Words of JAM chains (*Stacking as Words*, Section 3).
//!
//! The word of a JAM chain lists, layer by layer, the site of its
//! distinguished token: `*x` for options 5–8, `+0` for options 1–4
//! (*Stacking as Words*, p. 4). A word has two Boolean properties:
//!
//! - **S₃-palindromic**: some `σ ∈ S₃` maps the word to its reverse
//!   (not a strict palindrome);
//! - **periodic**: the word is `uᵐ` with `m ≥ 2`; its minimal period is
//!   Strata's `minimalPeriod`.
//!
//! The four combinations are the **word classes** `PP`, `Pp`, `pP`, `Ap`
//! (uppercase = yes): called "cells" in *Stacking as Words*; renamed here
//! because "cell" is the lateral cell (`docs/NOTATION.md` §1, rule 3).

use std::fmt;

use crate::chain::Chain;
use crate::instances::jam::JamOption;
use crate::spec::ColumnarSpec;
use crate::token::Token;

/// The class of a word: S₃-palindromic or not × periodic or not.
#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WordClass {
    /// S₃-palindromic and periodic.
    PP,
    /// Periodic, not S₃-palindromic.
    Pp,
    /// S₃-palindromic, not periodic.
    pP,
    /// Neither.
    Ap,
}

impl fmt::Display for WordClass {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

const S3_PERMS: [[u8; 3]; 6] = [
    [0, 1, 2],
    [1, 0, 2],
    [2, 1, 0],
    [0, 2, 1],
    [1, 2, 0],
    [2, 0, 1],
];

/// The word of a JAM chain, or `None` if a row has no distinguished token.
pub fn word(chain: &Chain<ColumnarSpec>, option: JamOption) -> Option<Vec<u8>> {
    let use_fixed = option.number() >= 5;
    chain
        .rows()
        .map(|row| {
            row.iter()
                .position(|t| {
                    if use_fixed {
                        matches!(t, Token::Fixed(_))
                    } else {
                        t.is_zero()
                    }
                })
                .map(|j| j as u8)
        })
        .collect()
}

/// Whether `w` equals its reverse.
pub fn is_palindromic_word(w: &[u8]) -> bool {
    w.iter().eq(w.iter().rev())
}

/// Whether some `σ ∈ S₃` maps `w` to its reverse.
pub fn is_s3_palindromic_word(w: &[u8]) -> bool {
    let n = w.len();
    S3_PERMS
        .iter()
        .any(|s| (0..n).all(|i| s[w[i] as usize] == w[n - 1 - i]))
}

/// The minimal period of `w` when `w` is periodic (`w = uᵐ`, `m ≥ 2`).
pub fn minimal_period(w: &[u8]) -> Option<usize> {
    let n = w.len();
    (1..n).find(|&d| n.is_multiple_of(d) && (d..n).all(|i| w[i] == w[i - d]))
}

/// Whether `w` is periodic.
pub fn is_periodic_word(w: &[u8]) -> bool {
    minimal_period(w).is_some()
}

/// The class of a word.
pub fn word_class(w: &[u8]) -> WordClass {
    match (is_s3_palindromic_word(w), is_periodic_word(w)) {
        (true, true) => WordClass::PP,
        (true, false) => WordClass::pP,
        (false, true) => WordClass::Pp,
        (false, false) => WordClass::Ap,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chain::Syntax;

    fn chain(s: &str) -> Chain<ColumnarSpec> {
        Chain::parse(s, 3, Syntax::Rows, "x").unwrap()
    }

    #[test]
    fn words_of_chains() {
        let c = chain("*j+0(+k-k)/*j+0(+k-k)");
        assert_eq!(word(&c, JamOption::OneH), Some(vec![0, 0]));
        assert_eq!(word(&chain("+j+0-j"), JamOption::BU), Some(vec![1]));
        assert_eq!(word(&chain("+0+j-j"), JamOption::OneH), None);
    }

    #[test]
    fn classes() {
        assert_eq!(word_class(&[0, 0, 0, 0]), WordClass::PP);
        assert_eq!(word_class(&[0, 1, 0, 1]), WordClass::PP);
        assert_eq!(word_class(&[0, 1, 0]), WordClass::pP);
        assert_eq!(word_class(&[0, 1, 1, 0]), WordClass::pP);
        assert_eq!(word_class(&[0, 0, 1, 0, 0, 1]), WordClass::Pp);
        assert_eq!(word_class(&[0, 0, 1]), WordClass::Ap);
        assert_eq!(minimal_period(&[0, 1, 2, 0, 1, 2]), Some(3));
        assert_eq!(minimal_period(&[0]), None);
    }

    /// Nonemptiness of the classes (*Stacking as Words*): `Pp` is non-empty
    /// iff `n` is composite and `n ≠ 4`; `Ap` iff `n ≥ 3`.
    #[test]
    fn class_nonemptiness() {
        for n in [2usize, 3, 4, 5, 6, 8] {
            let mut has = [false; 4];
            for m in 0..3usize.pow(n as u32) {
                let w: Vec<u8> = (0..n)
                    .map(|i| (m / 3usize.pow(i as u32) % 3) as u8)
                    .collect();
                has[word_class(&w) as usize] = true;
            }
            let composite = n >= 4 && (2..n).any(|d| n % d == 0);
            assert!(has[WordClass::PP as usize]);
            assert_eq!(has[WordClass::Pp as usize], composite && n != 4, "n={n}");
            assert!(has[WordClass::pP as usize]);
            assert_eq!(has[WordClass::Ap as usize], n >= 3, "n={n}");
        }
    }
}
