//! Tokens: the symbols of an alphabet (`A` in Strata).
//!
//! Strata: `Instances/JAM/Tokens.lean` (`Token Atom`: `zero`, `pos a`,
//! `neg a`, `fixed a`, `pair a b`; `Token.sign`). A token is a written
//! object; it may encode one or more species ("atoms").
//!
//! | token     | written  | meaning (vertical slots, `L = 1`)       |
//! |-----------|----------|-----------------------------------------|
//! | `Zero`    | `+0`     | empty site                              |
//! | `Pos(a)`  | `+a`     | `a` above the plane                     |
//! | `Neg(a)`  | `-a`     | `a` below the plane                     |
//! | `Fixed(a)`| `*a`     | `a` in the plane                        |
//! | `Pair(a,b)`| `(+a-b)`| `a` above and `b` below                 |
//! | `Shift(a,d)`| `*a@+x`| `a` in the plane, displaced along `d`   |
//!
//! `Shift` is the displacement slot of the PbO-type cell (Strata,
//! `Instances/PbO/Displacements.lean`, `Disp.lat i`): an atom in the plane
//! displaced along one of the four in-plane directions
//! `0 = +x, 1 = +y, 2 = −x, 3 = −y` ([`Dir`]). The vertical reflection fixes
//! it; the in-plane part of a symmetry turns the direction ([`Token::turn`]).
//!
//! The same alphabet serves every built-in cell: JAM, the square,
//! rectangular and PbO-type cells with vertical slots (Strata,
//! `Alphabets/VerticalSlots.lean`: `L = 1` is JAM) and close packing
//! (a position is `*a` on one site and `+0` on the others).
//!
//! **Order.** Strata's `tokenUnitRank`: `zero < pos < neg < fixed < pair`,
//! then the atom names. The canonical form κ is the minimum of the orbit
//! for this order, so Laminar's κ is Strata's κ (Laminar v0.1 used
//! `Fixed < Buckled < Empty < Up < Down`; both are valid, Strata proves κ
//! for any linear order, but only the same order gives the same chains).

use std::cmp::Ordering;
use std::fmt;
use std::sync::Arc;

/// The name of a species, e.g. `Mo`, `S`, or a placeholder letter `j`.
pub type Atom = Arc<str>;

/// An in-plane direction of the square lattice: `0 = +x`, `1 = +y`,
/// `2 = −x`, `3 = −y` (Strata's `Disp.lat i`, `i : ZMod 4`). `D₄` acts on
/// them as on the four corners of the square (`d4Perm`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Dir(pub u8);

impl Dir {
    /// The four directions.
    pub const ALL: [Dir; 4] = [Dir(0), Dir(1), Dir(2), Dir(3)];

    /// `+x`, `+y`, `-x`, `-y`.
    pub fn name(self) -> &'static str {
        ["+x", "+y", "-x", "-y"][self.0 as usize % 4]
    }

    /// Reads `+x`, `+y`, `-x`, `-y`.
    pub fn parse(s: &str) -> Option<Dir> {
        Dir::ALL.into_iter().find(|d| d.name() == s)
    }

    /// The unit vector, in lattice axes.
    pub fn vector(self) -> (f64, f64) {
        [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][self.0 as usize % 4]
    }
}

/// A token of the alphabet.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Token {
    /// `+0`: an empty site.
    Zero,
    /// `+a`: species `a` above the plane.
    Pos(Atom),
    /// `-a`: species `a` below the plane.
    Neg(Atom),
    /// `*a`: species `a` in the plane (fixed by the vertical reflection).
    Fixed(Atom),
    /// `(+a-b)`: `a` above and `b` below the plane.
    Pair(Atom, Atom),
    /// `*a@d`: species `a` in the plane, displaced along `d`.
    Shift(Atom, Dir),
}

impl Token {
    /// `+a`.
    pub fn pos(a: &str) -> Token {
        Token::Pos(a.into())
    }
    /// `-a`.
    pub fn neg(a: &str) -> Token {
        Token::Neg(a.into())
    }
    /// `*a`.
    pub fn fixed(a: &str) -> Token {
        Token::Fixed(a.into())
    }
    /// `(+a-b)`.
    pub fn pair(a: &str, b: &str) -> Token {
        Token::Pair(a.into(), b.into())
    }
    /// `*a@d`.
    pub fn shift(a: &str, d: Dir) -> Token {
        Token::Shift(a.into(), d)
    }

    /// The in-plane part of a symmetry: direction `i` goes to `dirs[i]`.
    pub fn turn(&self, dirs: &[u8; 4]) -> Token {
        match self {
            Token::Shift(a, d) => Token::Shift(a.clone(), Dir(dirs[d.0 as usize % 4])),
            t => t.clone(),
        }
    }

    /// The vertical reflection (`Token.sign`): `+a ↔ -a`,
    /// `(+a-b) ↦ (+b-a)`, `+0` and `*a` fixed. An involution.
    pub fn sign(&self) -> Token {
        match self {
            Token::Zero => Token::Zero,
            Token::Pos(a) => Token::Neg(a.clone()),
            Token::Neg(a) => Token::Pos(a.clone()),
            Token::Fixed(a) => Token::Fixed(a.clone()),
            Token::Pair(a, b) => Token::Pair(b.clone(), a.clone()),
            Token::Shift(a, d) => Token::Shift(a.clone(), *d),
        }
    }

    /// Strata's `tokenUnitRank`: `zero 0 < pos 1 < neg 2 < fixed 3 < pair 4`;
    /// displaced atoms last (`shift 5`, then the direction): Strata exports
    /// no canonical forms for the displacement cell, so this order is
    /// Laminar's.
    pub fn rank(&self) -> u8 {
        match self {
            Token::Zero => 0,
            Token::Pos(_) => 1,
            Token::Neg(_) => 2,
            Token::Fixed(_) => 3,
            Token::Pair(..) => 4,
            Token::Shift(..) => 5,
        }
    }

    /// The atoms of the token, in written order.
    pub fn atoms(&self) -> Vec<&Atom> {
        match self {
            Token::Zero => vec![],
            Token::Pos(a) | Token::Neg(a) | Token::Fixed(a) | Token::Shift(a, _) => vec![a],
            Token::Pair(a, b) => vec![a, b],
        }
    }

    /// The direction of a displaced atom.
    pub fn dir(&self) -> Option<Dir> {
        match self {
            Token::Shift(_, d) => Some(*d),
            _ => None,
        }
    }

    /// Whether the site carries no atom.
    pub fn is_zero(&self) -> bool {
        matches!(self, Token::Zero)
    }

    /// The same token with every atom renamed by `f`.
    pub fn rename(&self, f: &impl Fn(&str) -> Atom) -> Token {
        match self {
            Token::Zero => Token::Zero,
            Token::Pos(a) => Token::Pos(f(a)),
            Token::Neg(a) => Token::Neg(f(a)),
            Token::Fixed(a) => Token::Fixed(f(a)),
            Token::Pair(a, b) => Token::Pair(f(a), f(b)),
            Token::Shift(a, d) => Token::Shift(f(a), *d),
        }
    }
}

impl PartialOrd for Token {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Token {
    fn cmp(&self, other: &Self) -> Ordering {
        self.rank()
            .cmp(&other.rank())
            .then_with(|| self.atoms().cmp(&other.atoms()))
            .then_with(|| self.dir().cmp(&other.dir()))
    }
}

impl fmt::Display for Token {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Token::Zero => write!(f, "+0"),
            Token::Pos(a) => write!(f, "+{a}"),
            Token::Neg(a) => write!(f, "-{a}"),
            Token::Fixed(a) => write!(f, "*{a}"),
            Token::Pair(a, b) => write!(f, "(+{a}-{b})"),
            Token::Shift(a, d) => write!(f, "*{a}@{}", d.name()),
        }
    }
}

/// An error while reading tokens.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TokenError {
    /// The text ended inside a token.
    UnexpectedEnd,
    /// A character that cannot start or continue a token.
    UnexpectedChar(char, usize),
    /// A sign with no atom name after it.
    MissingAtom(usize),
    /// A `(` without its `)`.
    UnclosedParen(usize),
    /// The inside of `( … )` is not `+a-b` or `-b+a`.
    InvalidPair(String),
    /// `@` not followed by `+x`, `+y`, `-x` or `-y`.
    InvalidDir(usize),
}

impl fmt::Display for TokenError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TokenError::UnexpectedEnd => write!(f, "unexpected end of input"),
            TokenError::UnexpectedChar(c, i) => write!(f, "unexpected character '{c}' at {i}"),
            TokenError::MissingAtom(i) => write!(f, "missing atom name after the sign at {i}"),
            TokenError::UnclosedParen(i) => write!(f, "unclosed '(' at {i}"),
            TokenError::InvalidPair(s) => {
                write!(f, "invalid pair token ({s}): expected (+a-b) or (-b+a)")
            }
            TokenError::InvalidDir(i) => {
                write!(f, "invalid direction at {i}: expected @+x, @+y, @-x or @-y")
            }
        }
    }
}

impl std::error::Error for TokenError {}

fn is_atom_char(c: char) -> bool {
    c.is_alphanumeric() || c == '_'
}

/// Reads an atom name (letters, digits, `_`) at the start of `s`.
fn read_atom(s: &str) -> &str {
    let end = s
        .char_indices()
        .find(|&(_, c)| !is_atom_char(c))
        .map_or(s.len(), |(i, _)| i);
    &s[..end]
}

/// Reads a sequence of tokens written one after the other, e.g.
/// `*Mo+0(+S-S)`. Atom names are runs of letters, digits and `_`, so both
/// Laminar's placeholders (`+j`) and species (`*Mo`) are read. `+0` is the
/// empty token; a pair may be written `(+a-b)` or `(-b+a)`. Spaces are
/// ignored. An atom in the plane displaced along a direction is `*a@+x`
/// (`+x`, `+y`, `-x`, `-y`).
pub fn parse_tokens(s: &str) -> Result<Vec<Token>, TokenError> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < s.len() {
        let c = s[i..].chars().next().expect("non-empty");
        match c {
            ' ' | '\t' => i += 1,
            '+' | '-' | '*' => {
                let name = read_atom(&s[i + 1..]);
                if name.is_empty() {
                    return Err(TokenError::MissingAtom(i));
                }
                let t = match (c, name) {
                    ('+', "0") => Token::Zero,
                    ('+', a) => Token::pos(a),
                    ('-', a) => Token::neg(a),
                    (_, a) => Token::fixed(a),
                };
                i += 1 + name.len();
                if c == '*' && s[i..].starts_with('@') {
                    let d = s
                        .get(i + 1..i + 3)
                        .and_then(Dir::parse)
                        .ok_or(TokenError::InvalidDir(i))?;
                    out.push(Token::shift(name, d));
                    i += 3;
                } else {
                    out.push(t);
                }
            }
            '(' => {
                let end = s[i..].find(')').ok_or(TokenError::UnclosedParen(i))? + i;
                out.push(parse_pair(&s[i + 1..end])?);
                i = end + 1;
            }
            _ => return Err(TokenError::UnexpectedChar(c, i)),
        }
    }
    Ok(out)
}

fn parse_pair(inner: &str) -> Result<Token, TokenError> {
    let bad = || TokenError::InvalidPair(inner.to_string());
    let inner = inner.trim();
    let mut chars = inner.chars();
    let s1 = chars.next().ok_or_else(bad)?;
    let a = read_atom(&inner[1..]);
    let rest = &inner[1 + a.len()..];
    let mut rest_chars = rest.chars();
    let s2 = rest_chars.next().ok_or_else(bad)?;
    let b = read_atom(&rest[1..]);
    if a.is_empty() || b.is_empty() || 1 + b.len() != rest.len() {
        return Err(bad());
    }
    match (s1, s2) {
        ('+', '-') => Ok(Token::pair(a, b)),
        ('-', '+') => Ok(Token::pair(b, a)),
        _ => Err(bad()),
    }
}

/// Writes tokens one after the other.
pub fn format_tokens<'a>(tokens: impl IntoIterator<Item = &'a Token>) -> String {
    tokens.into_iter().map(|t| t.to_string()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_laminar_and_jam_tokens() {
        let ts = parse_tokens("*j+0(+k-k)").unwrap();
        assert_eq!(
            ts,
            vec![Token::fixed("j"), Token::Zero, Token::pair("k", "k")]
        );
        let ts = parse_tokens("*Mo(+S-Se)+0").unwrap();
        assert_eq!(
            ts,
            vec![Token::fixed("Mo"), Token::pair("S", "Se"), Token::Zero]
        );
        // A pair written with the lower atom first.
        assert_eq!(parse_tokens("(-k+l)").unwrap(), vec![Token::pair("l", "k")]);
        assert_eq!(format_tokens(&parse_tokens("+0-j+k").unwrap()), "+0-j+k");
    }

    #[test]
    fn displaced_atoms() {
        let ts = parse_tokens("*Fe@+x+Se*Fe@-x-Se").unwrap();
        assert_eq!(ts[0], Token::shift("Fe", Dir(0)));
        assert_eq!(ts[2], Token::shift("Fe", Dir(2)));
        assert_eq!(format_tokens(&ts), "*Fe@+x+Se*Fe@-x-Se");
        assert_eq!(ts[0].sign(), ts[0]);
        assert_eq!(ts[0].turn(&[1, 2, 3, 0]), Token::shift("Fe", Dir(1)));
        assert!(Token::fixed("Fe") < ts[0] && ts[0] < ts[2]);
        assert!(parse_tokens("*Fe@x").is_err());
        assert!(parse_tokens("*Fe@+z").is_err());
        assert!(parse_tokens("+Fe@+x").is_err());
    }

    #[test]
    fn rejects_bad_tokens() {
        assert!(parse_tokens("+").is_err());
        assert!(parse_tokens("j").is_err());
        assert!(parse_tokens("(+k-k").is_err());
        assert!(parse_tokens("(+k+k)").is_err());
        assert!(parse_tokens("(+k-)").is_err());
    }

    #[test]
    fn order_is_stratas_token_unit_rank() {
        let z = Token::Zero;
        let p = Token::pos("j");
        let n = Token::neg("j");
        let f = Token::fixed("j");
        let b = Token::pair("j", "j");
        assert!(z < p && p < n && n < f && f < b);
        assert!(Token::pos("j") < Token::pos("k"));
    }

    #[test]
    fn sign_is_an_involution() {
        for t in parse_tokens("+0+j-j*j(+j-k)").unwrap() {
            assert_eq!(t.sign().sign(), t);
        }
        assert_eq!(Token::pair("j", "k").sign(), Token::pair("k", "j"));
    }
}
