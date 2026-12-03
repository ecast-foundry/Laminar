//! Counting without generating: profiles, Burnside, marks, orbit types,
//! chirality.
//!
//! Strata:
//! - `Framework/FixedPoints.lean`, `burnside_cycles`: `|Fix(g)|` is a
//!   product over the cycles of `layer_act(g, n)`;
//! - `Framework/Flip.lean`: `profile`, `fixOfProfile`, `card_fixed_flip`,
//!   **`burnside_profile`**: `|G| · N(n) = Σ_g fix(profile(g), n)`;
//! - `Alphabets/Chirality.lean`: `card_mul_numAchiral`,
//!   `card_mul_numChiral` (the chiral/achiral split, Burnside twisted by
//!   the sign `ε`);
//! - `Alphabets/SubgroupMarks.lean`, `Instances/JAM/ChainMarks.lean`: the
//!   marks `β(H)`, chains fixed by all of `H`;
//! - `Alphabets/OrbitTypes.lean` (`mark_eq_sum_orbits`),
//!   `Instances/JAM/OrbitTypes.lean` (`marks_system`): the orbit types,
//!   from `β = a · M`.
//!
//! Every number is exact (`BigUint`); a division that should be exact is
//! checked, and a remainder is a bug that stops the program
//! ([`exact_div`]).

use num_bigint::{BigInt, BigUint};
use num_traits::{One, Signed, ToPrimitive, Zero};

use crate::adjacency::{mark_adj, orbits_adj, Adjacency};
use crate::group::Elt;
use crate::row_system::RowSystem;
use crate::spec::Spec;
use crate::subgroups::{table_of_marks, Subgroup, SubgroupClass};

/// `a / b`, which must be exact. Panics with a clear message otherwise:
/// a remainder means the counting identity failed, which is a bug.
pub fn exact_div(a: BigUint, b: usize) -> BigUint {
    let b = BigUint::from(b);
    let (q, rem) = (&a / &b, &a % &b);
    assert!(
        rem.is_zero(),
        "counting identity failed: {a} is not divisible by {b} (please report)"
    );
    q
}

/// The profile of an element (Strata's `profile`):
/// whether it keeps the layers, and the numbers of valid rows fixed by `g`
/// and by `g²`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Profile {
    /// `ε(g) = 1`: `g` keeps the order of the layers.
    pub keeps: bool,
    /// `a_g = #{w ∈ R | g · w = w}`.
    pub a: u64,
    /// `b_g = #{w ∈ R | g² · w = w}`.
    pub b: u64,
}

impl Profile {
    /// `|Fix(g)|` on chains of `n` layers (`fixOfProfile`):
    /// `aⁿ` if `g` keeps the layers, `b^⌊n/2⌋ · a^(n mod 2)` otherwise.
    pub fn fixed(&self, n: usize) -> BigUint {
        if self.keeps {
            BigUint::from(self.a).pow(n as u32)
        } else {
            BigUint::from(self.b).pow((n / 2) as u32) * BigUint::from(self.a).pow((n % 2) as u32)
        }
    }
}

/// The profile of `g`.
pub fn profile<S: Spec>(rs: &RowSystem<S>, g: Elt) -> Profile {
    let g2 = rs.group().mul(g, g);
    Profile {
        keeps: !rs.flips(g),
        a: rs.fixed_rows(g) as u64,
        b: rs.fixed_rows(g2) as u64,
    }
}

/// The profiles of all elements, in the order of the group.
pub fn profiles<S: Spec>(rs: &RowSystem<S>) -> Vec<Profile> {
    rs.group().elements().map(|g| profile(rs, g)).collect()
}

/// `|Fix(g)|` on the valid chains of `n` layers (`card_fixed_flip`).
pub fn fixed_count<S: Spec>(rs: &RowSystem<S>, g: Elt, n: usize) -> BigUint {
    profile(rs, g).fixed(n)
}

/// The Burnside sum `Σ_g |Fix(g)| = |G| · N(n)`.
pub fn burnside_sum<S: Spec>(rs: &RowSystem<S>, n: usize) -> BigUint {
    profiles(rs).iter().map(|p| p.fixed(n)).sum()
}

/// **`N(n)`**: the number of materials (orbits of valid chains of `n`
/// layers), by Burnside through the profile.
pub fn orbits<S: Spec>(rs: &RowSystem<S>, n: usize) -> BigUint {
    exact_div(burnside_sum(rs, n), rs.group().order())
}

/// `|Fix(g)|` for one element of each conjugacy class of elements (not
/// multiplied by the size of the class), in the order of
/// [`Spec::element_classes`].
pub fn fixed_by_class<S: Spec>(rs: &RowSystem<S>, n: usize) -> Vec<(String, usize, BigUint)> {
    rs.spec()
        .element_classes()
        .into_iter()
        .map(|c| {
            let fixed = fixed_count(rs, c.elements[0], n);
            (c.name, c.elements.len(), fixed)
        })
        .collect()
}

/// The achiral materials: orbits fixed by some element that reverses the
/// layers (`card_mul_numAchiral`: `|G| · a = 2 Σ_{ε(g) = −1} |Fix(g)|`).
pub fn achiral<S: Spec>(rs: &RowSystem<S>, n: usize) -> BigUint {
    let improper: BigUint = profiles(rs)
        .iter()
        .filter(|p| !p.keeps)
        .map(|p| p.fixed(n))
        .sum();
    exact_div(improper * 2u32, rs.group().order())
}

/// The chiral materials, each an enantiomeric pair (`card_mul_numChiral`:
/// `|G| · c = Σ_{ε(g) = 1} |Fix(g)| − Σ_{ε(g) = −1} |Fix(g)|`).
pub fn chiral_pairs<S: Spec>(rs: &RowSystem<S>, n: usize) -> BigUint {
    let (mut proper, mut improper) = (BigUint::zero(), BigUint::zero());
    for p in profiles(rs) {
        if p.keeps {
            proper += p.fixed(n);
        } else {
            improper += p.fixed(n);
        }
    }
    assert!(proper >= improper, "chiral split failed (please report)");
    exact_div(proper - improper, rs.group().order())
}

/// **The mark `β(H)`**: the number of valid chains of `n` layers fixed by
/// every element of `H`. With `H₀ = H ∩ G⁺` (the elements keeping the
/// layers): `f(H)ⁿ` if `H = H₀`, and `f(H₀)^⌊n/2⌋ · f(H)^(n mod 2)`
/// otherwise, where `f(K)` counts the rows fixed by all of `K`.
pub fn mark<S: Spec>(rs: &RowSystem<S>, h: &Subgroup, n: usize) -> BigUint {
    let els = h.elements();
    let keep: Vec<Elt> = els.iter().copied().filter(|&g| !rs.flips(g)).collect();
    let f_h = BigUint::from(rs.fixed_by_subgroup(h));
    if keep.len() == els.len() {
        return f_h.pow(n as u32);
    }
    let h0 = Subgroup::from_elements(rs.group(), &keep).expect("H ∩ ker ε is a subgroup");
    let f_h0 = BigUint::from(rs.fixed_by_subgroup(&h0));
    f_h0.pow((n / 2) as u32) * f_h.pow((n % 2) as u32)
}

/// The marks of the representatives of the subgroup classes.
pub fn marks<S: Spec>(rs: &RowSystem<S>, classes: &[SubgroupClass], n: usize) -> Vec<BigUint> {
    classes
        .iter()
        .map(|c| mark(rs, &c.representative, n))
        .collect()
}

/// **Orbit types**: `a_i`, the number of materials whose stabilizer is
/// conjugate to `U_i`, from the marks by solving `β = a · M` (the table of
/// marks is triangular; see [`crate::subgroups`]). The solution is checked
/// to be a list of natural numbers summing to `N(n)`.
pub fn orbit_types<S: Spec>(
    rs: &RowSystem<S>,
    classes: &[SubgroupClass],
    n: usize,
) -> Vec<BigUint> {
    solve_types(rs, classes, marks(rs, classes, n), orbits(rs, n))
}

/// **Orbit types with an adjacency rule** (close packing): the same
/// system, with the marks counted by walks ([`mark_adj`]).
pub fn orbit_types_adj<S: Spec>(
    rs: &RowSystem<S>,
    rule: &Adjacency,
    classes: &[SubgroupClass],
    n: usize,
) -> Vec<BigUint> {
    let beta = classes
        .iter()
        .map(|c| mark_adj(rs, rule, &c.representative, n))
        .collect();
    solve_types(rs, classes, beta, orbits_adj(rs, rule, n))
}

/// Solves `β = a · M` for the orbit types (the table of marks is
/// triangular) and checks the solution against `N(n)`.
fn solve_types<S: Spec>(
    rs: &RowSystem<S>,
    classes: &[SubgroupClass],
    beta: Vec<BigUint>,
    expected: BigUint,
) -> Vec<BigUint> {
    let m = table_of_marks(rs.group(), classes);
    let k = classes.len();
    let mut a: Vec<BigInt> = vec![BigInt::zero(); k];
    for j in (0..k).rev() {
        let mut rest = BigInt::from(beta[j].clone());
        for i in j + 1..k {
            rest -= &a[i] * BigInt::from(m[i][j]);
        }
        let d = BigInt::from(m[j][j]);
        assert!(
            (&rest % &d).is_zero() && !rest.is_negative(),
            "orbit types: the system of marks has no natural solution (please report)"
        );
        a[j] = rest / d;
    }
    let a: Vec<BigUint> = a
        .into_iter()
        .map(|x| x.to_biguint().expect("non-negative"))
        .collect();
    let total: BigUint = a.iter().sum();
    assert_eq!(
        total, expected,
        "orbit types do not sum to N(n) (please report)"
    );
    a
}

/// All the counts of one `n`, as in Strata's export (`strata-jam.json`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Counts {
    /// The number of layers.
    pub n: usize,
    /// `N(n)`.
    pub orbits: BigUint,
    /// `Σ_g |Fix(g)|`.
    pub burnside_sum: BigUint,
    /// `(class name, class size, |Fix(g)|)` for each class of elements.
    pub fixed_by_class: Vec<(String, usize, BigUint)>,
    /// `β(U_i)` for each class of subgroups.
    pub marks: Vec<BigUint>,
    /// `a_i` for each class of subgroups.
    pub orbit_types: Vec<BigUint>,
    /// Achiral materials.
    pub achiral: BigUint,
    /// Chiral materials (enantiomeric pairs).
    pub chiral_pairs: BigUint,
}

/// Every count of [`Counts`] for `n` layers. `classes` are the subgroup
/// classes (pass `None` to skip marks and orbit types, which need the
/// subgroup lattice).
pub fn counts<S: Spec>(rs: &RowSystem<S>, classes: Option<&[SubgroupClass]>, n: usize) -> Counts {
    let (marks, orbit_types) = match classes {
        Some(c) => (marks(rs, c, n), orbit_types(rs, c, n)),
        None => (vec![], vec![]),
    };
    Counts {
        n,
        orbits: orbits(rs, n),
        burnside_sum: burnside_sum(rs, n),
        fixed_by_class: fixed_by_class(rs, n),
        marks,
        orbit_types,
        achiral: achiral(rs, n),
        chiral_pairs: chiral_pairs(rs, n),
    }
}

/// `x` as `u64`, if it fits.
pub fn to_u64(x: &BigUint) -> Option<u64> {
    x.to_u64()
}

/// `1`.
pub fn one() -> BigUint {
    BigUint::one()
}
