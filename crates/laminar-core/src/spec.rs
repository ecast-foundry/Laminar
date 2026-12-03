//! Specs: an alphabet, `r` sites, one group `G` and its three actions.
//!
//! Strata: `Framework/Spec.lean` (`ColumnarSpec`), `Framework/ProductSpec.lean`
//! (`ProductSpec`, `G = P × K`), `Framework/Flip.lean` (`FlipSpec`,
//! `K = ℤ/2`; `IsFlip ε`). ADR-0015, ADR-0016: a spec is a value, and one
//! group acts through three homomorphisms.
//!
//! The action on a chain is Strata's left action (`ColumnarSpec.smul_apply`):
//!
//! ```text
//! (g · c)[i][j] = token_act(g)( c[ layer_act(g, n)⁻¹(i) ][ site_act(g)⁻¹(j) ] )
//! ```
//!
//! Every spec of Laminar is a **flip spec** (Strata's `IsFlip ε`): an element
//! either keeps the layers or reverses them, and `ε(g)` says which
//! ([`Spec::flips`]). Every instance of Strata is one (JAM, close packing,
//! square, rectangular, PbO-type).

use std::fmt;
use std::hash::Hash;
use std::sync::OnceLock;

use crate::group::{compose, is_perm, Elt, FiniteGroup, Perm};
use crate::subgroups::{subgroup_classes, Subgroup, SubgroupClass};
use crate::token::Token;

/// A spec: the data of a columnar `G`-set (Strata's `ColumnarSpec`), in a
/// flip spec (`IsFlip ε`).
pub trait Spec: Send + Sync {
    /// The alphabet.
    type Token: Clone + Ord + Hash + fmt::Debug + fmt::Display + Send + Sync;

    /// A short name, e.g. `jam/buckled`.
    fn name(&self) -> &str;

    /// The number of sites (columns) of a layer.
    fn r(&self) -> usize;

    /// The symmetry group `G`.
    fn group(&self) -> &FiniteGroup;

    /// `site_act(g)`: the image of each site, `j ↦ s_g(j)`.
    fn site_act(&self, g: Elt) -> &[usize];

    /// `token_act(g)` applied to one token.
    fn token_act(&self, g: Elt, t: &Self::Token) -> Self::Token;

    /// `ε(g)`: whether `g` reverses the layers (`layer_act(g, n)` is the
    /// reversal `i ↦ n − 1 − i`) or keeps them (the identity).
    fn flips(&self, g: Elt) -> bool;

    /// `layer_act(g, n)` as a permutation of `0..n`.
    fn layer_act(&self, g: Elt, n: usize) -> Perm {
        if self.flips(g) {
            (0..n).rev().collect()
        } else {
            (0..n).collect()
        }
    }

    /// The action on one row: `(g · w)[s_g(j)] = a_g(w[j])`.
    fn act_row(&self, g: Elt, row: &[Self::Token]) -> Vec<Self::Token> {
        let s = self.site_act(g);
        let mut out = row.to_vec();
        for (j, t) in row.iter().enumerate() {
            out[s[j]] = self.token_act(g, t);
        }
        out
    }

    /// The conjugacy classes of elements, with their names (`C1, …` unless
    /// the instance names them, e.g. JAM's `e, v, tau, …`).
    fn element_classes(&self) -> Vec<ElementClass> {
        self.group()
            .conjugacy_classes()
            .into_iter()
            .enumerate()
            .map(|(i, elements)| ElementClass {
                name: format!("C{}", i + 1),
                elements,
            })
            .collect()
    }

    /// The conjugacy classes of subgroups, with their names (`U1, …`).
    fn subgroup_classes(&self) -> Vec<SubgroupClass> {
        subgroup_classes(self.group())
    }

    /// The proper subgroup `G⁺ = ker ε` (the elements keeping the layers).
    fn proper(&self) -> Subgroup {
        let g = self.group();
        let keep: Vec<Elt> = g.elements().filter(|&x| !self.flips(x)).collect();
        Subgroup::generated(g, &keep)
    }
}

/// A conjugacy class of elements.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ElementClass {
    /// The name, e.g. `tau_v`.
    pub name: String,
    /// The elements, sorted.
    pub elements: Vec<Elt>,
}

/// How one group element acts on the tokens of [`Token`].
///
/// Always a vertical part (identity or the sign `+a ↔ −a`) and an in-plane
/// part that turns the directions of displaced atoms (`*a@d`, the
/// displacement cell). Values are normalized: an in-plane part that keeps
/// every direction is written [`TokenMap::Identity`] or [`TokenMap::Sign`],
/// so equal maps compare equal.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TokenMap {
    /// Tokens are kept.
    Identity,
    /// The vertical reflection `Token::sign`.
    Sign,
    /// Direction `i` goes to `dirs[i]`, then the sign if `sign`
    /// (Strata's `dispSmul`: `D₄` on the directions, `m_z` on `±z`).
    Turn {
        /// The permutation of the directions `+x, +y, −x, −y`.
        dirs: [u8; 4],
        /// Whether `+a ↔ −a` too.
        sign: bool,
    },
}

const KEEP_DIRS: [u8; 4] = [0, 1, 2, 3];

impl TokenMap {
    /// The map from its parts, normalized.
    pub fn from_parts(dirs: [u8; 4], sign: bool) -> TokenMap {
        match (dirs == KEEP_DIRS, sign) {
            (true, false) => TokenMap::Identity,
            (true, true) => TokenMap::Sign,
            (false, sign) => TokenMap::Turn { dirs, sign },
        }
    }

    /// The parts: the permutation of the directions and the sign.
    pub fn parts(self) -> ([u8; 4], bool) {
        match self {
            TokenMap::Identity => (KEEP_DIRS, false),
            TokenMap::Sign => (KEEP_DIRS, true),
            TokenMap::Turn { dirs, sign } => (dirs, sign),
        }
    }

    /// Whether the map exchanges `+a` and `−a`.
    pub fn signs(self) -> bool {
        self.parts().1
    }

    /// Applies the map.
    pub fn apply(self, t: &Token) -> Token {
        match self {
            TokenMap::Identity => t.clone(),
            TokenMap::Sign => t.sign(),
            TokenMap::Turn { dirs, sign } => {
                let t = t.turn(&dirs);
                if sign {
                    t.sign()
                } else {
                    t
                }
            }
        }
    }

    /// The composition `self ∘ other`.
    pub fn compose(self, other: TokenMap) -> TokenMap {
        let (d1, s1) = self.parts();
        let (d2, s2) = other.parts();
        TokenMap::from_parts(std::array::from_fn(|i| d1[d2[i] as usize]), s1 ^ s2)
    }
}

/// An error in the data of a spec.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SpecError {
    /// A list has the wrong length.
    Length(&'static str, usize, usize),
    /// A site action is not a permutation of `0..r`.
    NotAPermutation(String),
    /// One of the three actions is not a homomorphism.
    NotAHomomorphism(&'static str, String, String),
    /// A naming refers to a set that is not a class or not a subgroup.
    BadNaming(String),
    /// The elements kept by a restriction are not a subgroup.
    NotASubgroup(String),
}

impl fmt::Display for SpecError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SpecError::Length(what, got, want) => {
                write!(f, "{what}: {got} entries, expected {want}")
            }
            SpecError::NotAPermutation(g) => {
                write!(f, "the site action of {g} is not a permutation")
            }
            SpecError::NotAHomomorphism(what, g, h) => {
                write!(f, "the {what} is not a homomorphism (on {g}, {h})")
            }
            SpecError::BadNaming(s) => write!(f, "invalid naming: {s}"),
            SpecError::NotASubgroup(s) => write!(f, "not a subgroup: {s}"),
        }
    }
}

impl std::error::Error for SpecError {}

/// A spec as a value (Strata's `ColumnarSpec`, ADR-0015): the alphabet is
/// [`Token`], the token action of each element is the identity or the
/// vertical reflection, and the layer action is a flip (`ε`).
///
/// Built-in instances are in [`crate::instances`]; [`ColumnarSpec::flip_spec`]
/// builds the product case `G = P × ℤ/2` (Strata's `FlipSpec`).
#[derive(Debug)]
pub struct ColumnarSpec {
    name: String,
    r: usize,
    group: FiniteGroup,
    site_act: Vec<Perm>,
    token_act: Vec<TokenMap>,
    flips: Vec<bool>,
    element_names: Vec<(String, Elt)>,
    subgroup_names: Vec<(String, Vec<Elt>)>,
    subgroup_cache: OnceLock<Vec<SubgroupClass>>,
}

impl Clone for ColumnarSpec {
    fn clone(&self) -> Self {
        ColumnarSpec {
            name: self.name.clone(),
            r: self.r,
            group: self.group.clone(),
            site_act: self.site_act.clone(),
            token_act: self.token_act.clone(),
            flips: self.flips.clone(),
            element_names: self.element_names.clone(),
            subgroup_names: self.subgroup_names.clone(),
            subgroup_cache: OnceLock::new(),
        }
    }
}

impl ColumnarSpec {
    /// Builds a spec from its group and the three actions, one entry per
    /// element of the group. Checks that the site action is a permutation
    /// of `0..r` and that the three actions are homomorphisms.
    pub fn new(
        name: impl Into<String>,
        r: usize,
        group: FiniteGroup,
        site_act: Vec<Perm>,
        token_act: Vec<TokenMap>,
        flips: Vec<bool>,
    ) -> Result<Self, SpecError> {
        let order = group.order();
        for (what, len) in [
            ("site action", site_act.len()),
            ("token action", token_act.len()),
            ("flips", flips.len()),
        ] {
            if len != order {
                return Err(SpecError::Length(what, len, order));
            }
        }
        for g in group.elements() {
            let s = &site_act[g.index()];
            if s.len() != r || !is_perm(s) {
                return Err(SpecError::NotAPermutation(group.label(g).to_string()));
            }
        }
        for g in group.elements() {
            for h in group.elements() {
                let gh = group.mul(g, h).index();
                let err = |what| {
                    SpecError::NotAHomomorphism(
                        what,
                        group.label(g).to_string(),
                        group.label(h).to_string(),
                    )
                };
                if site_act[gh] != compose(&site_act[g.index()], &site_act[h.index()]) {
                    return Err(err("site action"));
                }
                if token_act[gh] != token_act[g.index()].compose(token_act[h.index()]) {
                    return Err(err("token action"));
                }
                if flips[gh] != (flips[g.index()] ^ flips[h.index()]) {
                    return Err(err("layer action"));
                }
            }
        }
        Ok(ColumnarSpec {
            name: name.into(),
            r,
            group,
            site_act,
            token_act,
            flips,
            element_names: Vec::new(),
            subgroup_names: Vec::new(),
            subgroup_cache: OnceLock::new(),
        })
    }

    /// **The restriction to a subgroup** (Strata's `ColumnarSpec.restrict`):
    /// the elements `keep` selects, in their order, with the same actions.
    /// For instance the elements keeping `z` (`G⁺`): a substrate that
    /// cannot be turned over (`SubstrateStacks.lean`, `bulkSpec`).
    pub fn restrict(
        &self,
        name: impl Into<String>,
        keep: impl Fn(Elt) -> bool,
    ) -> Result<Self, SpecError> {
        let kept: Vec<Elt> = self.group.elements().filter(|&g| keep(g)).collect();
        let group = FiniteGroup::from_elements(
            kept.clone(),
            |a, b| self.group.mul(*a, *b),
            |a| self.group.label(*a).to_string(),
        )
        .map_err(|e| SpecError::NotASubgroup(e.to_string()))?;
        ColumnarSpec::new(
            name,
            self.r,
            group,
            kept.iter()
                .map(|g| self.site_act[g.index()].clone())
                .collect(),
            kept.iter().map(|g| self.token_act[g.index()]).collect(),
            kept.iter().map(|g| self.flips[g.index()]).collect(),
        )
    }

    /// **A flip spec** (Strata's `FlipSpec`): a site group `P` (given by
    /// labelled permutations of `0..r`, closed under composition, identity
    /// first), the layer group `ℤ/2 = {1, v}` reversing the stack, and the
    /// token action `sigma` of `v` (identity for planar layers, the sign for
    /// buckled ones). `G = P × ℤ/2`, elements ordered `(p, 1), (p, v)` for
    /// each `p`; the label of `(p, v)` is the label of `p` followed by `v`.
    pub fn flip_spec(
        name: impl Into<String>,
        r: usize,
        site_group: Vec<(String, Perm)>,
        sigma: TokenMap,
    ) -> Result<Self, SpecError> {
        let mut elements = Vec::with_capacity(2 * site_group.len());
        for (label, p) in &site_group {
            for v in [false, true] {
                elements.push((p.clone(), v, label.clone()));
            }
        }
        let group = FiniteGroup::from_elements(
            elements.iter().map(|(p, v, _)| (p.clone(), *v)).collect(),
            |a, b| (compose(&a.0, &b.0), a.1 ^ b.1),
            |a| {
                let (_, _, label) = elements
                    .iter()
                    .find(|(p, v, _)| *p == a.0 && *v == a.1)
                    .expect("element of the list");
                match (label.as_str(), a.1) {
                    (l, false) => l.to_string(),
                    ("e", true) => "v".to_string(),
                    (l, true) => format!("{l}v"),
                }
            },
        )
        .map_err(|e| SpecError::BadNaming(format!("site group: {e}")))?;
        let site_act = elements.iter().map(|(p, _, _)| p.clone()).collect();
        let token_act = elements
            .iter()
            .map(|(_, v, _)| if *v { sigma } else { TokenMap::Identity })
            .collect();
        let flips = elements.iter().map(|(_, v, _)| *v).collect();
        ColumnarSpec::new(name, r, group, site_act, token_act, flips)
    }

    /// Names the conjugacy classes of elements by a representative each.
    pub fn with_element_names(mut self, names: Vec<(String, Elt)>) -> Result<Self, SpecError> {
        let classes = self.group.conjugacy_classes();
        if names.len() != classes.len() {
            return Err(SpecError::BadNaming(format!(
                "{} element names for {} classes",
                names.len(),
                classes.len()
            )));
        }
        for c in &classes {
            if names.iter().filter(|(_, g)| c.contains(g)).count() != 1 {
                return Err(SpecError::BadNaming(
                    "each class needs exactly one named representative".into(),
                ));
            }
        }
        self.element_names = names;
        Ok(self)
    }

    /// Names the conjugacy classes of subgroups by a representative each
    /// (given by its elements). The classes are then listed in this order.
    pub fn with_subgroup_names(
        mut self,
        names: Vec<(String, Vec<Elt>)>,
    ) -> Result<Self, SpecError> {
        for (name, els) in &names {
            if Subgroup::from_elements(&self.group, els).is_none() {
                return Err(SpecError::BadNaming(format!("{name} is not a subgroup")));
            }
        }
        self.subgroup_names = names;
        self.subgroup_cache = OnceLock::new();
        let classes = self.compute_subgroup_classes()?;
        let _ = self.subgroup_cache.set(classes);
        Ok(self)
    }

    fn compute_subgroup_classes(&self) -> Result<Vec<SubgroupClass>, SpecError> {
        let mut classes = subgroup_classes(&self.group);
        if self.subgroup_names.is_empty() {
            return Ok(classes);
        }
        if self.subgroup_names.len() != classes.len() {
            return Err(SpecError::BadNaming(format!(
                "{} subgroup names for {} classes",
                self.subgroup_names.len(),
                classes.len()
            )));
        }
        let mut out = Vec::with_capacity(classes.len());
        for (name, els) in &self.subgroup_names {
            let h = Subgroup::from_elements(&self.group, els).expect("checked");
            let i = classes
                .iter()
                .position(|c| c.contains(&h))
                .ok_or_else(|| SpecError::BadNaming(format!("{name}: no class")))?;
            let mut c = classes.remove(i);
            c.name = name.clone();
            c.representative = h;
            out.push(c);
        }
        if !classes.is_empty() {
            return Err(SpecError::BadNaming("two names for one class".into()));
        }
        Ok(out)
    }

    /// The token action of `g` as a map.
    pub fn token_map(&self, g: Elt) -> TokenMap {
        self.token_act[g.index()]
    }
}

impl Spec for ColumnarSpec {
    type Token = Token;

    fn name(&self) -> &str {
        &self.name
    }

    fn r(&self) -> usize {
        self.r
    }

    fn group(&self) -> &FiniteGroup {
        &self.group
    }

    fn site_act(&self, g: Elt) -> &[usize] {
        &self.site_act[g.index()]
    }

    fn token_act(&self, g: Elt, t: &Token) -> Token {
        self.token_act[g.index()].apply(t)
    }

    fn flips(&self, g: Elt) -> bool {
        self.flips[g.index()]
    }

    fn element_classes(&self) -> Vec<ElementClass> {
        let classes = self.group.conjugacy_classes();
        let mut out: Vec<(usize, ElementClass)> = classes
            .into_iter()
            .enumerate()
            .map(|(i, elements)| {
                match self
                    .element_names
                    .iter()
                    .position(|(_, g)| elements.contains(g))
                {
                    Some(k) => (
                        k,
                        ElementClass {
                            name: self.element_names[k].0.clone(),
                            elements,
                        },
                    ),
                    None => (
                        i,
                        ElementClass {
                            name: format!("C{}", i + 1),
                            elements,
                        },
                    ),
                }
            })
            .collect();
        // Named classes are listed in the order of their names.
        out.sort_by_key(|(k, _)| *k);
        out.into_iter().map(|(_, c)| c).collect()
    }

    fn subgroup_classes(&self) -> Vec<SubgroupClass> {
        self.subgroup_cache
            .get_or_init(|| {
                self.compute_subgroup_classes()
                    .expect("subgroup names were checked when they were set")
            })
            .clone()
    }
}
