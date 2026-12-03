//! Export of chains to atomic structures.
//!
//! A [`ReferenceCell`] turns the tokens of a chain into atoms (the user
//! chooses the lattice, the spacing of the layers, the heights and the
//! species), as a slab (an open stack, with vacuum) or as bulk (a periodic
//! crystal, a polytype) ([`Mode`]); [`export`] writes them as CIF, POSCAR
//! or extended XYZ.

pub mod export;
pub mod reference_cell;

pub use export::{export, to_cif, write, Format};
pub use reference_cell::{
    Atom, Lattice, Mode, Placement, ReferenceCell, ReferenceCellError, Spacing, Structure,
    DEFAULT_VACUUM,
};

/// The usual placement for a spec: planar when no element turning the
/// stack over changes the tokens.
pub fn placement_of(spec: &laminar_core::ColumnarSpec) -> Placement {
    use laminar_core::{Spec, TokenMap};
    let signed = spec
        .group()
        .elements()
        .any(|g| spec.token_map(g) == TokenMap::Sign);
    if signed {
        Placement::Signed
    } else {
        Placement::Planar
    }
}
