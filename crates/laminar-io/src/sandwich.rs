//! The `.sandwich` format: one material, its group and its orbit, for a
//! viewer.
//!
//! CIF and POSCAR describe one structure. A material is more: a chain up to
//! the symmetries of a spec, which carry it to the other chains of its
//! orbit. A `.sandwich` file holds what a viewer needs to show that without
//! Laminar: the group (its elements, classes and product, how each acts on
//! the sites and on the layers), **the rigid motion of each element**
//! (`symmetry`), the cell, and every chain of the orbit with its atoms
//! (layer, site and token of each). Applying the motion of `g` to the atoms
//! of the given chain gives the atoms of `g · c`, a member of the orbit
//! (`tests/sandwich.rs`).
//!
//! JSON, version 1:
//!
//! ```text
//! {format: "sandwich", version: 1, generator, title,
//!  instance: {name, description, spec, sites, placement, kinds?},
//!  group: {order, mul[i][j], elements[i]: {label, class, flips, site_act,
//!          inverse, op: {symbol, axis | normal, order}, frac 4×4, cart 4×4}},
//!  cell: {lattice, mode, layers, a, b, c, gamma, vectors, spacing: {uniform: d},
//!        vacuum, shift, sites[j]: [x, y]},
//!  material: {n, given, canonical, orbit_size, stabilizer[], achiral},
//!  members[k]: {chain, columns, elements[], atoms[]: {species, layer, site,
//!               token, frac, cart}}}
//! ```
//!
//! Indices refer to `group.elements` and `members`. `members` is the orbit
//! in increasing order (`members[0]` is the canonical form κ); `given` is
//! the chain the file was written for; `members[k].elements` are the `g`
//! with `g · given = members[k]`. `frac` maps fractional coordinates of
//! every member's cell (they share it); `cart` maps Cartesian ones (Å).
//! `cell.sites[j]` is the fractional in-plane position of site `j`, the
//! column `j` of the chains: empty sites included, so that a viewer can draw
//! every column (added in Laminar 0.2; older files lack it).

use std::fmt;

use serde_json::{json, Value};

use laminar_core::canonical::{orbit, stabilizer};
use laminar_core::{ColumnarSpec, Instance, RowSystem, Spec, Syntax};

use crate::placement_of;
use crate::reference_cell::{Mode, Placement, ReferenceCell, ReferenceCellError, Spacing};
use crate::symmetry::{isometries, OpKind};

/// The version of the format written.
pub const SANDWICH_VERSION: u32 = 1;

/// Why a `.sandwich` file cannot be written.
#[derive(Debug, Clone, PartialEq)]
pub enum SandwichError {
    /// The reference cell cannot export the chains.
    Cell(ReferenceCellError),
    /// An element has no rigid motion on this cell.
    NoIsometry(String),
    /// A chain cannot be written.
    Chain(String),
}

impl fmt::Display for SandwichError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SandwichError::Cell(e) => write!(f, "{e}"),
            SandwichError::NoIsometry(g) => {
                write!(f, "the element {g} is not a rigid motion of this cell")
            }
            SandwichError::Chain(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for SandwichError {}

impl From<ReferenceCellError> for SandwichError {
    fn from(e: ReferenceCellError) -> Self {
        SandwichError::Cell(e)
    }
}

fn op_json(kind: &OpKind) -> Value {
    let mut v = json!({ "symbol": kind.symbol() });
    match kind {
        OpKind::Rotation { order, axis } | OpKind::Rotoinversion { order, axis } => {
            v["order"] = json!(order);
            v["axis"] = json!(axis);
        }
        OpKind::Mirror { normal } => v["normal"] = json!(normal),
        OpKind::Identity | OpKind::Inversion => {}
    }
    v
}

fn round(x: f64) -> f64 {
    let r = (x * 1e9).round() / 1e9;
    if r == 0.0 {
        0.0
    } else {
        r
    }
}

/// The `.sandwich` file of the material of the chain `c` (row indices of
/// `inst.rows`), as a slab or as bulk.
pub fn to_sandwich(
    inst: &Instance,
    cell: &ReferenceCell,
    c: &[u16],
    mode: Mode,
    title: &str,
) -> Result<String, SandwichError> {
    let named = Named {
        name: inst.id.name(),
        description: inst.id.description().to_string(),
    };
    rows_to_sandwich(&inst.rows, &named, cell, c, mode, title)
}

/// What a `.sandwich` file calls its rows: the instance, or the kinds of a
/// heterostack.
pub struct Named {
    /// The name (`OneH`, or `OneH + Janus1H=Mo,S,Se`).
    pub name: String,
    /// A description.
    pub description: String,
}

/// The `.sandwich` file of the material of the chain `c` (row indices of
/// `rs`): an instance, or a heterostack (then `instance.kinds` names the
/// kinds of layer).
pub fn rows_to_sandwich(
    rs: &RowSystem<ColumnarSpec>,
    named: &Named,
    cell: &ReferenceCell,
    c: &[u16],
    mode: Mode,
    title: &str,
) -> Result<String, SandwichError> {
    let spec = rs.spec();
    let group = spec.group();
    let placement = placement_of(spec);
    let write = |d: &[u16], syn: Syntax| {
        rs.decode(d)
            .format(syn)
            .map_err(|e| SandwichError::Chain(e.to_string()))
    };

    // The group, with the motion of each element.
    let motions = isometries(cell, rs, placement)?;
    let classes = spec.element_classes();
    let class_of = |g| {
        classes
            .iter()
            .find(|cl| cl.elements.contains(&g))
            .map_or(String::new(), |cl| cl.name.clone())
    };
    let given_structure = cell.structure(&rs.decode(c), placement, mode)?;
    let vectors = given_structure.vectors();
    let mut elements = Vec::with_capacity(group.order());
    for g in group.elements() {
        let label = group.label(g).to_string();
        let iso = motions[g.index()]
            .as_ref()
            .ok_or_else(|| SandwichError::NoIsometry(label.clone()))?;
        let cart = iso.cartesian(&vectors);
        elements.push(json!({
            "label": label,
            "class": class_of(g),
            "flips": spec.flips(g),
            "site_act": spec.site_act(g),
            "inverse": group.inv(g).index(),
            "op": op_json(&iso.kind),
            "frac": iso.frac.map(|r| r.map(round)),
            "cart": cart,
        }));
    }
    let mul: Vec<Vec<usize>> = group
        .elements()
        .map(|g| group.elements().map(|h| group.mul(g, h).index()).collect())
        .collect();

    // The orbit, with the atoms of each member.
    let members = orbit(rs, c);
    let given = members
        .iter()
        .position(|m| m.chain.as_slice() == c)
        .expect("the chain is in its orbit");
    let stab = stabilizer(rs, c).elements();
    let mut out_members = Vec::with_capacity(members.len());
    for m in &members {
        let s = cell.structure(&rs.decode(&m.chain), placement, mode)?;
        let atoms: Vec<Value> = s
            .atoms
            .iter()
            .map(|a| {
                let token = rs.rows()[m.chain[a.layer] as usize][a.site].to_string();
                let cart: [f64; 3] =
                    std::array::from_fn(|k| round((0..3).map(|i| a.frac[i] * vectors[i][k]).sum()));
                json!({
                    "species": a.species,
                    "layer": a.layer,
                    "site": a.site,
                    "token": token,
                    "frac": a.frac.map(round),
                    "cart": cart,
                })
            })
            .collect();
        out_members.push(json!({
            "chain": write(&m.chain, Syntax::Rows)?,
            "columns": write(&m.chain, Syntax::Columns)?,
            "elements": m.elements.iter().map(|g| g.index()).collect::<Vec<_>>(),
            "atoms": atoms,
        }));
    }

    let st = &given_structure;
    let mut doc = json!({
        "format": "sandwich",
        "version": SANDWICH_VERSION,
        "generator": format!("Laminar {}", env!("CARGO_PKG_VERSION")),
        "title": title,
        "instance": {
            "name": named.name,
            "description": named.description,
            "spec": spec.name(),
            "sites": spec.r(),
            "placement": match placement {
                Placement::Signed => "signed",
                Placement::Planar => "planar",
            },
        },
        "group": {
            "order": group.order(),
            "elements": elements,
            "mul": mul,
        },
        "cell": {
            "lattice": cell.lattice.name(),
            "mode": st.mode.name(),
            "layers": st.layers,
            "a": st.lengths[0],
            "b": st.lengths[1],
            "c": round(st.lengths[2]),
            "gamma": st.gamma,
            "vectors": vectors.map(|r| r.map(round)),
            "spacing": match &cell.spacing {
                Spacing::Uniform(d) => json!({ "uniform": d }),
            },
            "vacuum": st.vacuum,
            "shift": cell.shift,
            "sites": (0..cell.lattice.sites())
                .map(|j| {
                    let (x, y) = cell.lattice.site(j);
                    [round(x), round(y)]
                })
                .collect::<Vec<_>>(),
        },
        "material": {
            "n": c.len(),
            "given": given,
            "canonical": 0,
            "orbit_size": members.len(),
            "stabilizer": stab.iter().map(|g| g.index()).collect::<Vec<_>>(),
            "achiral": stab.iter().any(|&g| spec.flips(g)),
        },
        "members": out_members,
    });
    if rs.num_kinds() > 1 {
        doc["instance"]["kinds"] = json!(rs.kind_names());
    }
    Ok(serde_json::to_string_pretty(&doc).expect("JSON values serialize"))
}
