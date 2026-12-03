//! The PbO/FeSe-type cell: the group of the scaffold, order 64.
//!
//! Strata: `Instances/PbO/Group.lean` (`G0`, `G`, `siteAct`, `lin`, `eps`,
//! `pboSpec`), `Instances/PbO/Vertical.lean` (`vSpec`, `feseRow`,
//! `janusRow`), `Instances/PbO/Stacks.lean` (`orbits_fese`,
//! `orbits_janus`), `Instances/PbO/Heterostacks.lean` (`feteRow`,
//! `feTePoly`, `seTePoly`).
//!
//! Four sites `0 = (0,0)`, `1 = (½,0)`, `2 = (½,½)`, `3 = (0,½)` of the
//! small square. An element is a pair `(s, R)` of `D₄ × D₄` (`s` acts on the
//! sites, `R` is the in-plane linear part) with `ℓ(s) = χ(R)` (both exchange
//! the axes or neither), times `⟨m_z⟩`: `|G| = 8 · 8 / 2 · 2 = 64`. This is
//! the case that needs one group for the three actions (ADR-0016): `C₂z`
//! fixes every site but is not the identity.
//!
//! With vertical slots (`vSpec`), only `m_z` acts on the tokens (the
//! vertical reflection) and it turns the stack over; the tokens are those of
//! JAM (`L = 1`): Fe in the plane is `*Fe`, Se above `+Se`, below `-Se`.
//! The model with in-plane displacements (`Lateral.lean`, polar and
//! antipolar layers) needs another alphabet and is not built here.

use std::sync::Arc;

use crate::group::{Dihedral, FiniteGroup};
use crate::row_system::RowSystem;
use crate::spec::{ColumnarSpec, TokenMap};
use crate::token::{parse_tokens, Token};

/// `parity i`: `0` for even `i`, `1` for odd (`1`, `v` in Strata).
fn parity(i: usize) -> u8 {
    (i % 2) as u8
}

/// `χ`: whether a point-group symmetry exchanges the axes.
fn chi(d: Dihedral) -> u8 {
    match d {
        Dihedral::R(i) | Dihedral::Sr(i) => parity(i),
    }
}

/// `ℓ`: whether a symmetry of the small square exchanges the axes.
fn ell(d: Dihedral) -> u8 {
    match d {
        Dihedral::R(i) => parity(i),
        Dihedral::Sr(i) => parity(i + 1),
    }
}

/// The PbO-type spec with vertical slots (`vSpec`).
pub fn pbo_spec() -> ColumnarSpec {
    let mut elements = Vec::with_capacity(64);
    for s in Dihedral::all(4) {
        for rr in Dihedral::all(4) {
            if ell(s) == chi(rr) {
                for mz in [false, true] {
                    elements.push((s, rr, mz));
                }
            }
        }
    }
    let group = FiniteGroup::from_elements(
        elements.clone(),
        |a, b| (a.0.mul(b.0, 4), a.1.mul(b.1, 4), a.2 ^ b.2),
        |a| {
            let mz = if a.2 { "·mz" } else { "" };
            format!("({},{}){}", a.0.label(), a.1.label(), mz)
        },
    )
    .expect("the fibre product times <m_z> is a group");
    let site_act = elements.iter().map(|(s, _, _)| s.perm(4)).collect();
    let token_act = elements
        .iter()
        .map(|&(_, _, mz)| {
            if mz {
                TokenMap::Sign
            } else {
                TokenMap::Identity
            }
        })
        .collect();
    let flips = elements.iter().map(|&(_, _, mz)| mz).collect();
    ColumnarSpec::new("pbo/vertical", 4, group, site_act, token_act, flips)
        .expect("Strata's pboSpec is a flip spec")
}

/// The layers of the PbO-type cell with vertical slots.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PboOption {
    /// FeSe-type: `[Fe, Se↑, Fe, Se↓]` (`feseRow`), `q = 4`.
    FeSe,
    /// Janus FeSeTe: `[Fe, Se↑, Fe, Te↓]` (`janusRow`), `q = 8`.
    Janus,
    /// FeTe: `[Fe, Te↑, Fe, Te↓]` (`feteRow`), `q = 4`.
    FeTe,
}

impl PboOption {
    /// All options.
    pub const ALL: [PboOption; 3] = [PboOption::FeSe, PboOption::Janus, PboOption::FeTe];

    /// The name.
    pub fn name(self) -> &'static str {
        match self {
            PboOption::FeSe => "fese",
            PboOption::Janus => "janus",
            PboOption::FeTe => "fete",
        }
    }

    /// The base row.
    pub fn base_row_text(self) -> &'static str {
        match self {
            PboOption::FeSe => "*Fe+Se*Fe-Se",
            PboOption::Janus => "*Fe+Se*Fe-Te",
            PboOption::FeTe => "*Fe+Te*Fe-Te",
        }
    }

    /// The base row as tokens.
    pub fn base_row(self) -> Vec<Token> {
        parse_tokens(self.base_row_text()).expect("valid base row")
    }

    /// The row system.
    pub fn row_system(self) -> Result<RowSystem<ColumnarSpec>, String> {
        RowSystem::generated(Arc::new(pbo_spec()), vec![self.base_row()]).map_err(|e| e.to_string())
    }
}

/// Heterostacks of two PbO-type layers (Strata's `feteGen`, `seTeGen`).
pub fn hetero_row_system(kinds: &[PboOption]) -> Result<RowSystem<ColumnarSpec>, String> {
    RowSystem::with_kinds(
        Arc::new(pbo_spec()),
        kinds
            .iter()
            .map(|k| (k.name().to_string(), vec![k.base_row()]))
            .collect(),
    )
    .map_err(|e| e.to_string())
}
