//! Export of chains to atomic structures.
//!
//! A [`ReferenceCell`] turns the tokens of a chain into atoms (the user
//! chooses the lattice, the spacing of the layers, the heights and the
//! species), as a slab (an open stack, with vacuum) or as bulk (a periodic
//! crystal, a polytype) ([`Mode`]); [`export`] writes them as CIF, POSCAR
//! or extended XYZ. [`to_sandwich`] writes a whole material for a viewer:
//! its group, the rigid motion of each element ([`isometries`]) and every
//! chain of its orbit.

pub mod export;
pub mod reference_cell;
pub mod sandwich;
pub mod symmetry;

pub use export::{export, to_cif, write, Format};
pub use reference_cell::{
    Atom, Lattice, Mode, Placement, ReferenceCell, ReferenceCellError, Spacing, Structure,
    DEFAULT_VACUUM,
};
pub use sandwich::{rows_to_sandwich, to_sandwich, Named, SandwichError, SANDWICH_VERSION};
pub use symmetry::{isometries, Isometry, OpKind};

/// The usual placement for a spec: planar when no element exchanges `+a`
/// and `−a`.
pub fn placement_of(spec: &laminar_core::ColumnarSpec) -> Placement {
    use laminar_core::Spec;
    let signed = spec.group().elements().any(|g| spec.token_map(g).signs());
    if signed {
        Placement::Signed
    } else {
        Placement::Planar
    }
}
