//! Finite groups given by their multiplication table.
//!
//! Every symmetry group of Laminar is finite and small (`|G| = 12` for JAM,
//! `64` for the PbO-type cell, `12k` for close-packed polytypes), so a group
//! is stored as a table: its elements are the indices `0..|G|` ([`Elt`]),
//! `0` is the identity, and products and inverses are table look-ups.
//!
//! A table is built from any concrete representation of the elements
//! (`FiniteGroup::from_elements`), which checks the group axioms instead of
//! trusting them (Strata proves them for its own groups; here they are
//! re-checked on the data).

use std::collections::HashMap;
use std::fmt;
use std::hash::Hash;

/// An element of a [`FiniteGroup`]: an index into its table. `Elt(0)` is
/// the identity.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Elt(pub u16);

impl Elt {
    /// The identity of every [`FiniteGroup`].
    pub const E: Elt = Elt(0);

    /// The index of the element in its table.
    #[inline]
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

/// An error in the data of a group.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GroupError {
    /// No elements were given.
    Empty,
    /// The first element is not a neutral element.
    NoIdentity,
    /// Two elements of the list are equal.
    Duplicate(String),
    /// A product falls outside the list.
    NotClosed(String, String),
    /// An element has no inverse in the list.
    NoInverse(String),
    /// `(gh)k ≠ g(hk)` for the named elements.
    NotAssociative(String, String, String),
    /// The group is too large for a table indexed by `u16`.
    TooLarge(usize),
}

impl fmt::Display for GroupError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            GroupError::Empty => write!(f, "a group needs at least one element"),
            GroupError::NoIdentity => write!(f, "the first element must be the identity"),
            GroupError::Duplicate(g) => write!(f, "element {g} is listed twice"),
            GroupError::NotClosed(g, h) => write!(f, "the product {g}·{h} is not in the list"),
            GroupError::NoInverse(g) => write!(f, "element {g} has no inverse"),
            GroupError::NotAssociative(g, h, k) => {
                write!(f, "the product is not associative on {g}, {h}, {k}")
            }
            GroupError::TooLarge(n) => write!(f, "group of order {n} is too large (max 65535)"),
        }
    }
}

impl std::error::Error for GroupError {}

/// A finite group, as a multiplication table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FiniteGroup {
    order: usize,
    /// `table[g * order + h] = g * h`.
    table: Vec<u16>,
    inv: Vec<u16>,
    labels: Vec<String>,
}

impl FiniteGroup {
    /// Builds the table of a group from a list of its elements, a
    /// multiplication and a label for each element.
    ///
    /// The first element must be the identity. The axioms (closure,
    /// identity, inverses, associativity) are checked; associativity is
    /// checked exhaustively up to order 256 and on a deterministic sample
    /// above.
    pub fn from_elements<T, M, L>(elements: Vec<T>, mul: M, label: L) -> Result<Self, GroupError>
    where
        T: Clone + Eq + Hash,
        M: Fn(&T, &T) -> T,
        L: Fn(&T) -> String,
    {
        let order = elements.len();
        if order == 0 {
            return Err(GroupError::Empty);
        }
        if order > u16::MAX as usize {
            return Err(GroupError::TooLarge(order));
        }
        let labels: Vec<String> = elements.iter().map(&label).collect();
        let mut index: HashMap<T, u16> = HashMap::with_capacity(order);
        for (i, x) in elements.iter().enumerate() {
            if index.insert(x.clone(), i as u16).is_some() {
                return Err(GroupError::Duplicate(labels[i].clone()));
            }
        }
        let mut table = vec![0u16; order * order];
        for (i, x) in elements.iter().enumerate() {
            for (j, y) in elements.iter().enumerate() {
                let p = mul(x, y);
                let k = *index
                    .get(&p)
                    .ok_or_else(|| GroupError::NotClosed(labels[i].clone(), labels[j].clone()))?;
                table[i * order + j] = k;
            }
        }
        // Identity: element 0.
        for j in 0..order {
            if table[j] as usize != j || table[j * order] as usize != j {
                return Err(GroupError::NoIdentity);
            }
        }
        // Inverses.
        let mut inv = vec![0u16; order];
        for i in 0..order {
            let found =
                (0..order).find(|&j| table[i * order + j] == 0 && table[j * order + i] == 0);
            match found {
                Some(j) => inv[i] = j as u16,
                None => return Err(GroupError::NoInverse(labels[i].clone())),
            }
        }
        let group = FiniteGroup {
            order,
            table,
            inv,
            labels,
        };
        group.check_associative()?;
        Ok(group)
    }

    fn check_associative(&self) -> Result<(), GroupError> {
        let n = self.order;
        let step = if n <= 256 { 1 } else { (n / 64).max(1) };
        for a in (0..n).step_by(step) {
            for b in 0..n {
                let ab = self.table[a * n + b] as usize;
                for c in (0..n).step_by(step) {
                    let bc = self.table[b * n + c] as usize;
                    if self.table[ab * n + c] != self.table[a * n + bc] {
                        return Err(GroupError::NotAssociative(
                            self.labels[a].clone(),
                            self.labels[b].clone(),
                            self.labels[c].clone(),
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    /// `|G|`.
    #[inline]
    pub fn order(&self) -> usize {
        self.order
    }

    /// The product `g h`.
    #[inline]
    pub fn mul(&self, g: Elt, h: Elt) -> Elt {
        Elt(self.table[g.index() * self.order + h.index()])
    }

    /// The inverse `g⁻¹`.
    #[inline]
    pub fn inv(&self, g: Elt) -> Elt {
        Elt(self.inv[g.index()])
    }

    /// `gᵏ`.
    pub fn pow(&self, g: Elt, k: usize) -> Elt {
        let mut out = Elt::E;
        for _ in 0..k {
            out = self.mul(out, g);
        }
        out
    }

    /// The conjugate `x g x⁻¹`.
    #[inline]
    pub fn conj(&self, x: Elt, g: Elt) -> Elt {
        self.mul(self.mul(x, g), self.inv(x))
    }

    /// All elements, identity first.
    pub fn elements(&self) -> impl Iterator<Item = Elt> + '_ {
        (0..self.order as u16).map(Elt)
    }

    /// The label of an element (for display).
    pub fn label(&self, g: Elt) -> &str {
        &self.labels[g.index()]
    }

    /// The element with the given label, if any.
    pub fn by_label(&self, label: &str) -> Option<Elt> {
        self.labels
            .iter()
            .position(|l| l == label)
            .map(|i| Elt(i as u16))
    }

    /// The order of an element: the least `k ≥ 1` with `gᵏ = e`.
    pub fn element_order(&self, g: Elt) -> usize {
        let mut x = g;
        let mut k = 1;
        while x != Elt::E {
            x = self.mul(x, g);
            k += 1;
        }
        k
    }

    /// The conjugacy classes, each sorted, in order of their least element
    /// (so the class of the identity comes first).
    pub fn conjugacy_classes(&self) -> Vec<Vec<Elt>> {
        let mut seen = vec![false; self.order];
        let mut classes = Vec::new();
        for g in self.elements() {
            if seen[g.index()] {
                continue;
            }
            let mut class: Vec<Elt> = self.elements().map(|x| self.conj(x, g)).collect();
            class.sort();
            class.dedup();
            for h in &class {
                seen[h.index()] = true;
            }
            classes.push(class);
        }
        classes
    }
}

/// A permutation of `0..m`, stored as the list of images: `p[i]` is the
/// image of `i`.
pub type Perm = Vec<usize>;

/// The composition `p ∘ q` (first `q`, then `p`).
pub fn compose(p: &[usize], q: &[usize]) -> Perm {
    q.iter().map(|&i| p[i]).collect()
}

/// The inverse permutation.
pub fn invert(p: &[usize]) -> Perm {
    let mut out = vec![0; p.len()];
    for (i, &pi) in p.iter().enumerate() {
        out[pi] = i;
    }
    out
}

/// Whether `p` is a permutation of `0..p.len()`.
pub fn is_perm(p: &[usize]) -> bool {
    let mut seen = vec![false; p.len()];
    for &i in p {
        if i >= p.len() || seen[i] {
            return false;
        }
        seen[i] = true;
    }
    true
}

/// The cycle notation of a permutation (`e` for the identity), e.g.
/// `(0 1 2)`.
pub fn cycle_notation(p: &[usize]) -> String {
    let mut seen = vec![false; p.len()];
    let mut out = String::new();
    for start in 0..p.len() {
        if seen[start] || p[start] == start {
            seen[start] = true;
            continue;
        }
        let mut cycle = vec![start];
        seen[start] = true;
        let mut i = p[start];
        while i != start {
            cycle.push(i);
            seen[i] = true;
            i = p[i];
        }
        out.push('(');
        out.push_str(
            &cycle
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(" "),
        );
        out.push(')');
    }
    if out.is_empty() {
        "e".to_string()
    } else {
        out
    }
}

/// All permutations of `0..m`, the identity first (lexicographic order).
pub fn all_perms(m: usize) -> Vec<Perm> {
    let mut out = Vec::new();
    let mut p: Perm = (0..m).collect();
    loop {
        out.push(p.clone());
        // Next permutation in lexicographic order.
        let Some(i) = (0..m.saturating_sub(1)).rev().find(|&i| p[i] < p[i + 1]) else {
            break;
        };
        let j = (i + 1..m).rev().find(|&j| p[j] > p[i]).expect("exists");
        p.swap(i, j);
        p[i + 1..].reverse();
    }
    out
}

/// An element of the dihedral group `D_m` of order `2m`, as in Mathlib's
/// `DihedralGroup m`: `R(i)` the rotations, `Sr(i)` the reflections.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Dihedral {
    /// The rotation `r i`.
    R(usize),
    /// The reflection `sr i`.
    Sr(usize),
}

impl Dihedral {
    /// All `2m` elements, `r 0` first.
    pub fn all(m: usize) -> Vec<Dihedral> {
        (0..m)
            .map(Dihedral::R)
            .chain((0..m).map(Dihedral::Sr))
            .collect()
    }

    /// Mathlib's multiplication in `DihedralGroup m`:
    /// `r i · r j = r (i + j)`, `r i · sr j = sr (j − i)`,
    /// `sr i · r j = sr (i + j)`, `sr i · sr j = r (j − i)`.
    pub fn mul(self, other: Dihedral, m: usize) -> Dihedral {
        use Dihedral::*;
        let sub = |a: usize, b: usize| (a + m - b) % m;
        match (self, other) {
            (R(i), R(j)) => R((i + j) % m),
            (R(i), Sr(j)) => Sr(sub(j, i)),
            (Sr(i), R(j)) => Sr((i + j) % m),
            (Sr(i), Sr(j)) => R(sub(j, i)),
        }
    }

    /// The natural action on the vertices `ℤ/m` (Strata's `d4Act` for
    /// `m = 4`): `r i : x ↦ x + i`, `sr i : x ↦ −x − i`.
    pub fn act(self, x: usize, m: usize) -> usize {
        match self {
            Dihedral::R(i) => (x + i) % m,
            Dihedral::Sr(i) => (2 * m - x % m - i % m) % m,
        }
    }

    /// The permutation of `ℤ/m`.
    pub fn perm(self, m: usize) -> Perm {
        (0..m).map(|x| self.act(x, m)).collect()
    }

    /// Whether the element is a reflection.
    pub fn is_reflection(self) -> bool {
        matches!(self, Dihedral::Sr(_))
    }

    /// `r1`, `sr3`, …
    pub fn label(self) -> String {
        match self {
            Dihedral::R(i) => format!("r{i}"),
            Dihedral::Sr(i) => format!("sr{i}"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s3() -> FiniteGroup {
        FiniteGroup::from_elements(all_perms(3), |p, q| compose(p, q), |p| cycle_notation(p))
            .unwrap()
    }

    #[test]
    fn s3_has_three_classes() {
        let g = s3();
        assert_eq!(g.order(), 6);
        let sizes: Vec<usize> = g.conjugacy_classes().iter().map(|c| c.len()).collect();
        assert_eq!(sizes, vec![1, 3, 2]);
    }

    #[test]
    fn dihedral_is_a_group_and_acts() {
        for m in 1..=8 {
            let els = Dihedral::all(m);
            let g = FiniteGroup::from_elements(els.clone(), |a, b| a.mul(*b, m), |a| a.label())
                .unwrap();
            assert_eq!(g.order(), 2 * m);
            // The action is a homomorphism: (ab)·x = a·(b·x).
            for a in &els {
                for b in &els {
                    for x in 0..m {
                        assert_eq!(a.mul(*b, m).act(x, m), a.act(b.act(x, m), m));
                    }
                }
            }
        }
    }

    #[test]
    fn rejects_non_groups() {
        // {0, 1} under max is not a group (1 has no inverse).
        let r = FiniteGroup::from_elements(vec![0u8, 1], |a, b| *a.max(b), |a| a.to_string());
        assert!(matches!(r, Err(GroupError::NoInverse(_))));
    }

    #[test]
    fn cycle_notation_reads() {
        assert_eq!(cycle_notation(&[0, 1, 2]), "e");
        assert_eq!(cycle_notation(&[1, 0, 2]), "(0 1)");
        assert_eq!(cycle_notation(&[1, 2, 0]), "(0 1 2)");
    }
}
