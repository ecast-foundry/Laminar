//! Chains: stacks written as `n × r` matrices of tokens.
//!
//! Strata: `S.Chain n` (`Framework/Spec.lean`), `Chain.column`
//! (`Orbits/Columns.lean`). `c[i][j]` is the token of layer `i` at site
//! `j`; layer `0` is the bottom of the stack.
//!
//! A chain is written in one of two syntaxes ([`Syntax`]), separated by `/`:
//!
//! - **rows** (Laminar): one row per layer, bottom first, each row its `r`
//!   tokens: `*j+0(+k-k)/+0*j(+k-k)`;
//! - **columns** (JAM, the original notation of xjam and canonJAM): one
//!   column per site, each column the `n` tokens of that site from the
//!   bottom layer up: `*j+0/+0*j/(+k-k)(+k-k)` is the same chain.
//!
//! A third syntax, **positions**, writes a chain whose rows each have one
//! occupied site as letters `A, B, C, …` (the site index): close packing,
//! `ABC` for the 3C stacking.

use std::fmt;
use std::marker::PhantomData;

use crate::group::Elt;
use crate::spec::{ColumnarSpec, Spec};
use crate::token::{format_tokens, parse_tokens, Token, TokenError};

/// How a chain is written.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum Syntax {
    /// One row per layer (Laminar): `row_0/row_1/…`.
    #[default]
    Rows,
    /// One column per site (JAM): `col_0/col_1/…`.
    Columns,
    /// One letter per layer, the occupied site (close packing): `ABAC`.
    Positions,
}

impl Syntax {
    /// `rows`, `columns`, `positions`.
    pub fn name(self) -> &'static str {
        match self {
            Syntax::Rows => "rows",
            Syntax::Columns => "columns",
            Syntax::Positions => "positions",
        }
    }
}

impl std::str::FromStr for Syntax {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "rows" | "row" | "laminar" => Ok(Syntax::Rows),
            "columns" | "column" | "cols" | "jam" => Ok(Syntax::Columns),
            "positions" | "position" | "abc" => Ok(Syntax::Positions),
            _ => Err(format!(
                "unknown syntax: {s} (available: rows, columns, positions)"
            )),
        }
    }
}

/// A chain of `n` layers over the alphabet of the spec `S`: an `n × r`
/// matrix of tokens. It is a written object; it need not be valid (its rows
/// need not belong to a row system).
pub struct Chain<S: Spec = ColumnarSpec> {
    n: usize,
    r: usize,
    tokens: Vec<S::Token>,
    _spec: PhantomData<fn() -> S>,
}

impl<S: Spec> Clone for Chain<S> {
    fn clone(&self) -> Self {
        Chain {
            n: self.n,
            r: self.r,
            tokens: self.tokens.clone(),
            _spec: PhantomData,
        }
    }
}

impl<S: Spec> PartialEq for Chain<S> {
    fn eq(&self, other: &Self) -> bool {
        self.n == other.n && self.r == other.r && self.tokens == other.tokens
    }
}

impl<S: Spec> Eq for Chain<S> {}

impl<S: Spec> std::hash::Hash for Chain<S> {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.n.hash(state);
        self.r.hash(state);
        self.tokens.hash(state);
    }
}

impl<S: Spec> PartialOrd for Chain<S> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

/// Strata's `chainLexLe`: rows compared from the bottom layer up, each row
/// lexicographically over the sites (for chains of equal shape).
impl<S: Spec> Ord for Chain<S> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        (self.n, self.r)
            .cmp(&(other.n, other.r))
            .then_with(|| self.tokens.cmp(&other.tokens))
    }
}

impl<S: Spec> fmt::Debug for Chain<S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let rows: Vec<String> = self
            .rows()
            .map(|row| row.iter().map(|t| t.to_string()).collect::<String>())
            .collect();
        write!(f, "Chain({})", rows.join("/"))
    }
}

/// Rows syntax, as in Laminar.
impl<S: Spec> fmt::Display for Chain<S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let rows: Vec<String> = self
            .rows()
            .map(|row| row.iter().map(|t| t.to_string()).collect::<String>())
            .collect();
        write!(f, "{}", rows.join("/"))
    }
}

impl<S: Spec> Chain<S> {
    /// A chain from its rows. Panics if the rows have different lengths.
    pub fn from_rows(rows: Vec<Vec<S::Token>>) -> Self {
        let n = rows.len();
        let r = rows.first().map_or(0, |w| w.len());
        assert!(
            rows.iter().all(|w| w.len() == r),
            "all rows of a chain have the same number of sites"
        );
        Chain {
            n,
            r,
            tokens: rows.into_iter().flatten().collect(),
            _spec: PhantomData,
        }
    }

    /// The number of layers.
    pub fn n(&self) -> usize {
        self.n
    }

    /// The number of sites.
    pub fn r(&self) -> usize {
        self.r
    }

    /// `c[i][j]`.
    pub fn token(&self, i: usize, j: usize) -> &S::Token {
        &self.tokens[i * self.r + j]
    }

    /// Row `i` (layer `i`).
    pub fn row(&self, i: usize) -> &[S::Token] {
        &self.tokens[i * self.r..(i + 1) * self.r]
    }

    /// The rows, bottom first.
    pub fn rows(&self) -> impl Iterator<Item = &[S::Token]> + '_ {
        (0..self.n).map(move |i| self.row(i))
    }

    /// Column `j`: the `n` tokens at site `j`, bottom first (Strata's
    /// `Chain.column`).
    pub fn column(&self, j: usize) -> Vec<S::Token> {
        (0..self.n).map(|i| self.token(i, j).clone()).collect()
    }

    /// The `r` columns.
    pub fn columns(&self) -> Vec<Vec<S::Token>> {
        (0..self.r).map(|j| self.column(j)).collect()
    }

    /// The chain read from its columns.
    pub fn from_columns(columns: Vec<Vec<S::Token>>) -> Self {
        let r = columns.len();
        let n = columns.first().map_or(0, |c| c.len());
        assert!(
            columns.iter().all(|c| c.len() == n),
            "columns of equal length"
        );
        let rows = (0..n)
            .map(|i| (0..r).map(|j| columns[j][i].clone()).collect())
            .collect();
        Self::from_rows(rows)
    }

    /// `g · c` (Strata's `ColumnarSpec.smul_apply`):
    /// `(g · c)[i][j] = token_act(g)(c[λ⁻¹(i)][s⁻¹(j)])`.
    pub fn act(&self, spec: &S, g: Elt) -> Self {
        assert_eq!(
            self.r,
            spec.r(),
            "chain and spec have different numbers of sites"
        );
        let lam = spec.layer_act(g, self.n);
        let mut rows: Vec<Vec<S::Token>> = vec![Vec::new(); self.n];
        for (i, row) in self.rows().enumerate() {
            rows[lam[i]] = spec.act_row(g, row);
        }
        Self::from_rows(rows)
    }

    /// The tokens, row by row.
    pub fn tokens(&self) -> &[S::Token] {
        &self.tokens
    }
}

/// An error while reading a chain.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ChainError {
    /// Empty text.
    Empty,
    /// A token error in part `part` (a row or a column).
    Token {
        /// `row` or `column`.
        what: &'static str,
        /// Index of the `/`-separated part.
        part: usize,
        /// The error.
        source: TokenError,
    },
    /// A row has the wrong number of tokens.
    RowLength {
        /// The row.
        row: usize,
        /// Tokens read.
        got: usize,
        /// Sites of the spec.
        expected: usize,
    },
    /// The number of columns is not `r`.
    ColumnCount {
        /// Columns read.
        got: usize,
        /// Sites of the spec.
        expected: usize,
    },
    /// Columns of different lengths.
    ColumnLength {
        /// The column.
        column: usize,
        /// Its length.
        got: usize,
        /// The length of column 0.
        expected: usize,
    },
    /// A letter outside the sites in the positions syntax.
    Position(char),
    /// The chain has a row that is not one occupied site (positions syntax).
    NotPositions(usize),
}

impl fmt::Display for ChainError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ChainError::Empty => write!(f, "empty chain"),
            ChainError::Token { what, part, source } => write!(f, "{what} {part}: {source}"),
            ChainError::RowLength { row, got, expected } => {
                write!(f, "row {row} has {got} tokens, expected {expected}")
            }
            ChainError::ColumnCount { got, expected } => write!(
                f,
                "{got} columns, expected {expected} (one per site; is the chain written by rows?)"
            ),
            ChainError::ColumnLength {
                column,
                got,
                expected,
            } => write!(
                f,
                "column {column} has {got} tokens, expected {expected} like column 0"
            ),
            ChainError::Position(c) => write!(f, "'{c}' is not a position letter"),
            ChainError::NotPositions(i) => {
                write!(f, "row {i} is not a single occupied site")
            }
        }
    }
}

impl std::error::Error for ChainError {}

impl<S: Spec<Token = Token>> Chain<S> {
    /// Reads a chain of `r` sites written in `syntax`. In the positions
    /// syntax, an occupied site is written `*atom`.
    pub fn parse(s: &str, r: usize, syntax: Syntax, atom: &str) -> Result<Self, ChainError> {
        let s = s.trim();
        if s.is_empty() {
            return Err(ChainError::Empty);
        }
        match syntax {
            Syntax::Rows => {
                let mut rows = Vec::new();
                for (i, part) in s.split('/').enumerate() {
                    let row = parse_tokens(part).map_err(|source| ChainError::Token {
                        what: "row",
                        part: i,
                        source,
                    })?;
                    if row.len() != r {
                        return Err(ChainError::RowLength {
                            row: i,
                            got: row.len(),
                            expected: r,
                        });
                    }
                    rows.push(row);
                }
                Ok(Self::from_rows(rows))
            }
            Syntax::Columns => {
                let mut cols = Vec::new();
                for (j, part) in s.split('/').enumerate() {
                    let col = parse_tokens(part).map_err(|source| ChainError::Token {
                        what: "column",
                        part: j,
                        source,
                    })?;
                    cols.push(col);
                }
                if cols.len() != r {
                    return Err(ChainError::ColumnCount {
                        got: cols.len(),
                        expected: r,
                    });
                }
                let n = cols[0].len();
                if n == 0 {
                    return Err(ChainError::Empty);
                }
                for (j, c) in cols.iter().enumerate() {
                    if c.len() != n {
                        return Err(ChainError::ColumnLength {
                            column: j,
                            got: c.len(),
                            expected: n,
                        });
                    }
                }
                Ok(Self::from_columns(cols))
            }
            Syntax::Positions => {
                let mut rows = Vec::new();
                for c in s.chars().filter(|c| !c.is_whitespace() && *c != '/') {
                    let up = c.to_ascii_uppercase();
                    let j = (up as u32).wrapping_sub('A' as u32) as usize;
                    if !up.is_ascii_uppercase() || j >= r {
                        return Err(ChainError::Position(c));
                    }
                    let mut row = vec![Token::Zero; r];
                    row[j] = Token::fixed(atom);
                    rows.push(row);
                }
                Ok(Self::from_rows(rows))
            }
        }
    }

    /// Writes the chain in `syntax`.
    pub fn format(&self, syntax: Syntax) -> Result<String, ChainError> {
        match syntax {
            Syntax::Rows => Ok(self.to_string()),
            Syntax::Columns => Ok(self
                .columns()
                .iter()
                .map(format_tokens)
                .collect::<Vec<_>>()
                .join("/")),
            Syntax::Positions => {
                let mut out = String::with_capacity(self.n);
                for (i, row) in self.rows().enumerate() {
                    let occupied: Vec<usize> = (0..self.r).filter(|&j| !row[j].is_zero()).collect();
                    match occupied.as_slice() {
                        [j] if *j < 26 => out.push((b'A' + *j as u8) as char),
                        _ => return Err(ChainError::NotPositions(i)),
                    }
                }
                Ok(out)
            }
        }
    }

    /// The chain with every atom renamed.
    pub fn rename(&self, f: &impl Fn(&str) -> crate::token::Atom) -> Self {
        Chain {
            n: self.n,
            r: self.r,
            tokens: self.tokens.iter().map(|t| t.rename(f)).collect(),
            _spec: PhantomData,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type C = Chain<ColumnarSpec>;

    #[test]
    fn rows_and_columns_are_the_same_chain() {
        let a = C::parse("*j+0(+k-k)/+0*j(+k-k)", 3, Syntax::Rows, "x").unwrap();
        let b = C::parse("*j+0/+0*j/(+k-k)(+k-k)", 3, Syntax::Columns, "x").unwrap();
        assert_eq!(a, b);
        assert_eq!(a.format(Syntax::Columns).unwrap(), "*j+0/+0*j/(+k-k)(+k-k)");
        assert_eq!(b.format(Syntax::Rows).unwrap(), "*j+0(+k-k)/+0*j(+k-k)");
    }

    #[test]
    fn reads_jam_output() {
        // xjam's option 5, n = 2: `*Mo*Mo/(+S-S)(+S-S)/+0+0`.
        let c = C::parse("*Mo*Mo/(+S-S)(+S-S)/+0+0", 3, Syntax::Columns, "x").unwrap();
        assert_eq!(c.n(), 2);
        assert_eq!(c.to_string(), "*Mo(+S-S)+0/*Mo(+S-S)+0");
    }

    #[test]
    fn positions() {
        let c = C::parse("ABC", 3, Syntax::Positions, "a").unwrap();
        assert_eq!(c.to_string(), "*a+0+0/+0*a+0/+0+0*a");
        assert_eq!(c.format(Syntax::Positions).unwrap(), "ABC");
    }

    #[test]
    fn errors_say_what_is_wrong() {
        assert!(matches!(
            C::parse("*j+0/+0*j", 3, Syntax::Rows, "x"),
            Err(ChainError::RowLength { row: 0, .. })
        ));
        assert!(matches!(
            C::parse("*j+0(+k-k)/+0*j(+k-k)", 3, Syntax::Columns, "x"),
            Err(ChainError::ColumnCount { got: 2, .. })
        ));
    }
}
