//! The reference cell: from tokens to atomic coordinates.
//!
//! A chain says which token sits at each site of each layer; the reference
//! cell says where the sites are, how far apart the layers are, at which
//! height the atoms above and below the plane sit, and which species each
//! atom name stands for. **It is the user's choice, never inferred.**
//!
//! Tokens (Strata's alphabet) and heights, for a layer whose plane is at
//! height `z₀` (`h(a)` is `heights[a]` when given, else `z_up`, and the
//! atom below the plane goes at `−h(a)`, else `z_down`):
//!
//! | token | atoms |
//! |---|---|
//! | `+0` | none |
//! | `*a` | `a` at `z₀` (in the plane) |
//! | `+a` | `a` at `z₀ + h(a)`; at `z₀` when the spec is planar |
//! | `-a` | `a` at `z₀ − h(a)` |
//! | `(+a-b)` | `a` at `z₀ + h(a)` and `b` at `z₀ − h(b)` |
//! | `*a@d` | `a` at `z₀`, moved `shift` Å from its site along `d` (`+x` is along `a`, `+y` along `b`) |
//!
//! In a planar option (`v` keeps the tokens: PL, BPL, 1H, the planar
//! square and rectangular options) the sign of `+a` carries no geometry:
//! JAM writes in-plane atoms that way. The exporter places them in the
//! plane (see [`Placement`]).
//!
//! **Two objects, two modes** ([`Mode`]). Strata counts open stacks (`n`
//! layers up to `G`: `chain`, `orbit`, `materials`) and periodic stacks
//! (polytypes of period `k`, up to `D_k`). An open stack is exported as a
//! *slab*: its `n` layers and vacuum above and below. A polytype is
//! exported as *bulk*: one period, layer `k − 1` followed by layer `0` of
//! the next cell. The spacing `d` is a physical constant (Å between the
//! planes of adjacent layers), so `c` is computed, never given:
//! `c = (extent of the atoms) + vacuum` for a slab, `c = Σ d` for bulk.
//!
//! **The geometry realizes the action.** Every symmetry of the spec must be
//! a rigid motion of the export (`tests/geometry.rs`): the sites realize
//! the site action, and an element that flips the stack is `z ↦ −z`, so
//! the heights must be mirror images (V7) and the spacing must not change
//! when the stack is turned over ([`Spacing`]). Every spec of Laminar has
//! such an element.
//!
//! Validation (checked against the chain before any export):
//! - V1: the chain has `-a` → its height below is not `0`;
//! - V2: the chain has `(+a-b)` → `a` above the plane, `b` below;
//! - V4: `+a` placed out of the plane → its height is not `0`;
//! - V6: the lattice has as many sites as the chain has columns;
//! - V7: an atom out of the plane without its own height → `z_down = −z_up`
//!   (the flip `z ↦ −z` sends `+a` to `−a`); a height in `heights` is `> 0`;
//! - V9: `d > 0`, `vacuum ≥ 0`;
//! - V10: the chain has `*a@d` → `shift > 0` and a square or rectangular
//!   lattice (the directions are its axes);
//! - V11: `a > 0`, and `b > 0` for a rectangular lattice (finite numbers).

use std::collections::HashMap;
use std::fmt;

use laminar_core::{Chain, Token};

/// The 2D lattice of the cell and its sites.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Lattice {
    /// Hexagonal, `γ = 120°`: three sites, the Wyckoff positions 1a, 1b,
    /// 1c of `P6/mmm`: `(0,0)`, `(⅓,⅔)`, `(⅔,⅓)` (JAM, close packing).
    Hexagonal,
    /// Square, `b = a`: four sites `(0,0)`, `(½,0)`, `(½,½)`, `(0,½)`,
    /// numbered around the square as in Strata (`ℤ/4`). For the PbO type
    /// (FeSe: `a ≈ 3.77 Å`), Fe sits on `(0,0)`, `(½,½)` and Se on the
    /// other two, above and below.
    Square,
    /// Rectangular, `b ≠ a`: the four sites of [`Lattice::Square`].
    Rectangular {
        /// The second lattice parameter (Å).
        b: f64,
    },
}

impl Lattice {
    /// The number of sites.
    pub fn sites(&self) -> usize {
        match self {
            Lattice::Hexagonal => 3,
            Lattice::Square | Lattice::Rectangular { .. } => 4,
        }
    }

    /// The fractional in-plane position of site `j`.
    pub fn site(&self, j: usize) -> (f64, f64) {
        match self {
            Lattice::Hexagonal => [(0.0, 0.0), (1.0 / 3.0, 2.0 / 3.0), (2.0 / 3.0, 1.0 / 3.0)][j],
            Lattice::Square | Lattice::Rectangular { .. } => {
                [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)][j]
            }
        }
    }

    /// The name (`hexagonal`, `square`, `rectangular`).
    pub fn name(&self) -> &'static str {
        match self {
            Lattice::Hexagonal => "hexagonal",
            Lattice::Square => "square",
            Lattice::Rectangular { .. } => "rectangular",
        }
    }
}

/// The distance between the planes of adjacent layers.
///
/// It is a function of the pair of rows, `d(below, above)`: the registry of
/// the two layers (AA′ and AB stackings of MoS₂ are not equally far apart)
/// and, in a heterostack, their kinds. Today it is a constant. Any other
/// spacing must keep the action a rigid motion:
/// `d(g·w, g·w′) = d(w, w′)` for an element `g` keeping the layer order and
/// `d(g·w′, g·w) = d(w, w′)` for one flipping the stack.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Spacing {
    /// The same distance `d` (Å) between every two adjacent layers.
    Uniform(f64),
}

impl Spacing {
    /// The distance (Å) from the plane of the layer `below` to that of the
    /// layer `above`.
    pub fn between(&self, _below: &[Token], _above: &[Token]) -> f64 {
        match self {
            Spacing::Uniform(d) => *d,
        }
    }

    /// The smallest distance the spacing can give (validated `> 0`).
    fn least(&self) -> f64 {
        match self {
            Spacing::Uniform(d) => *d,
        }
    }
}

/// What the structure is along the stacking axis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// An open stack (the object `chain`, `orbit` and `materials` count):
    /// the `n` layers with `vacuum` between periodic images.
    Slab,
    /// A periodic crystal of period `n` (a polytype): layer `n − 1` is
    /// followed by layer `0` of the next cell, `c = Σ d`.
    Bulk,
}

impl Mode {
    /// `slab` or `bulk`.
    pub fn name(self) -> &'static str {
        match self {
            Mode::Slab => "slab",
            Mode::Bulk => "bulk",
        }
    }

    /// Reads `slab` or `bulk`.
    pub fn parse(s: &str) -> Option<Mode> {
        match s.to_ascii_lowercase().as_str() {
            "slab" => Some(Mode::Slab),
            "bulk" => Some(Mode::Bulk),
            _ => None,
        }
    }
}

/// The default vacuum of a slab (Å).
pub const DEFAULT_VACUUM: f64 = 15.0;

/// A reference cell for exporting chains.
#[derive(Clone, Debug)]
pub struct ReferenceCell {
    /// The lattice parameter `a` (Å).
    pub a: f64,
    /// The distance between the planes of adjacent layers.
    pub spacing: Spacing,
    /// Height of the atoms above the plane of a layer (Å), for atoms
    /// without their own height.
    pub z_up: f64,
    /// Height of the atoms below the plane of a layer (Å, negative; V7:
    /// `−z_up`).
    pub z_down: f64,
    /// Atom name → its height `h > 0` (Å): the atom goes at `+h` above the
    /// plane and at `−h` below it (S and Se of a Janus layer).
    pub heights: HashMap<String, f64>,
    /// Empty space between the periodic images of a slab (Å).
    pub vacuum: f64,
    /// In-plane displacement of the atoms `*a@d` from their site (Å).
    pub shift: f64,
    /// Atom name → chemical species (`j → Mo`). Names not in the map that
    /// look like an element (`Mo`, `S`, `Fe`) are used as they are.
    pub species_map: HashMap<String, String>,
    /// The lattice and its sites.
    pub lattice: Lattice,
}

/// How to place the atoms of `+a`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Placement {
    /// The sign is vertical: `+a` above the plane (buckled specs).
    Signed,
    /// The spec is planar: `+a` in the plane.
    Planar,
}

/// One atom, in fractional coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    /// The chemical species.
    pub species: String,
    /// The layer (0 is the bottom one).
    pub layer: usize,
    /// The site.
    pub site: usize,
    /// Fractional coordinates.
    pub frac: [f64; 3],
}

/// A positioned structure: the cell and its atoms.
#[derive(Clone, Debug, PartialEq)]
pub struct Structure {
    /// Slab or bulk.
    pub mode: Mode,
    /// The number of layers.
    pub layers: usize,
    /// `a`, `b`, `c` (Å).
    pub lengths: [f64; 3],
    /// The angle `γ` (degrees); `α = β = 90°`.
    pub gamma: f64,
    /// The vacuum of a slab (Å); `0` for bulk.
    pub vacuum: f64,
    /// The atoms, layer by layer and site by site.
    pub atoms: Vec<Atom>,
}

impl Structure {
    /// The lattice vectors (Å, Cartesian, rows `a`, `b`, `c`).
    pub fn vectors(&self) -> [[f64; 3]; 3] {
        let g = self.gamma.to_radians();
        let [a, b, c] = self.lengths;
        [
            [a, 0.0, 0.0],
            [b * g.cos(), b * g.sin(), 0.0],
            [0.0, 0.0, c],
        ]
    }

    /// A one-line description (`slab of 4 layers, vacuum 15.00 Å`).
    pub fn describe(&self) -> String {
        match self.mode {
            Mode::Slab => format!(
                "slab of {} layers, vacuum {:.2} Å (an open stack)",
                self.layers, self.vacuum
            ),
            Mode::Bulk => format!("bulk, period {} layers (a periodic crystal)", self.layers),
        }
    }
}

impl ReferenceCell {
    /// A hexagonal cell with spacing `d`, the default vacuum and empty maps.
    pub fn hexagonal(a: f64, d: f64, z_up: f64, z_down: f64) -> Self {
        ReferenceCell {
            a,
            spacing: Spacing::Uniform(d),
            z_up,
            z_down,
            heights: HashMap::new(),
            vacuum: DEFAULT_VACUUM,
            shift: 0.0,
            species_map: HashMap::new(),
            lattice: Lattice::Hexagonal,
        }
    }

    /// Adds `atom → species` to the map.
    pub fn with_species(mut self, atom: &str, species: &str) -> Self {
        self.species_map
            .insert(atom.to_string(), species.to_string());
        self
    }

    /// Gives `atom` its own height `h` (Å, `> 0`).
    pub fn with_height(mut self, atom: &str, h: f64) -> Self {
        self.heights.insert(atom.to_string(), h);
        self
    }

    /// Loads a cell from a TOML file:
    ///
    /// ```toml
    /// # examples/MoS2_1H.toml
    /// a = 3.16
    /// d = 6.15          # or c = 12.30 with layers = 2 (d = c / layers)
    /// z_up = 1.56
    /// z_down = -1.56
    /// vacuum = 15.0     # optional (slabs)
    /// shift = 0.1       # optional: displaced atoms `*a@+x` (Å)
    /// lattice = "hexagonal"   # or "square", or "rectangular" with b = …
    ///
    /// [species_map]
    /// j = "Mo"
    /// k = "S"
    ///
    /// [heights]         # optional: atoms with their own height
    /// ```
    pub fn from_toml(path: &std::path::Path) -> Result<Self, Box<dyn std::error::Error>> {
        let s = std::fs::read_to_string(path).map_err(|e| {
            format!(
                "failed to read ReferenceCell from '{}': {e}",
                path.display()
            )
        })?;
        Self::from_toml_str(&s).map_err(|e| {
            format!(
                "failed to parse ReferenceCell from '{}': {e}",
                path.display()
            )
            .into()
        })
    }

    /// Reads a cell from TOML text.
    pub fn from_toml_str(s: &str) -> Result<Self, String> {
        let t: ReferenceCellToml = toml::from_str(s).map_err(|e| e.to_string())?;
        let lattice = match (t.lattice.as_deref().unwrap_or("hexagonal"), t.b) {
            ("hexagonal" | "hex", None) => Lattice::Hexagonal,
            ("square" | "tetragonal", None) => Lattice::Square,
            ("rectangular" | "rect", Some(b)) => Lattice::Rectangular { b },
            ("rectangular" | "rect", None) => return Err("a rectangular lattice needs b".into()),
            (other, None) => {
                return Err(format!(
                    "unknown lattice '{other}' (hexagonal, square, rectangular)"
                ))
            }
            (_, Some(_)) => return Err("b is only for a rectangular lattice".into()),
        };
        let d = spacing_from(t.d, t.c, t.layers)?;
        let cell = ReferenceCell {
            a: t.a,
            spacing: Spacing::Uniform(d),
            z_up: t.z_up,
            z_down: t.z_down,
            heights: t.heights,
            vacuum: t.vacuum.unwrap_or(DEFAULT_VACUUM),
            shift: t.shift.unwrap_or(0.0),
            species_map: t.species_map,
            lattice,
        };
        cell.check_lengths().map_err(|e| e.to_string())?;
        Ok(cell)
    }

    /// V9: `d > 0`, `vacuum ≥ 0`; V11: `a > 0`, `b > 0`. Checked on reading
    /// a cell and before every export.
    pub fn check_lengths(&self) -> Result<(), ReferenceCellError> {
        let (a, b) = (self.a, self.b());
        if !(a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite()) {
            return Err(ReferenceCellError::V11 { a, b });
        }
        let d = self.spacing.least();
        if !(d > 0.0 && self.vacuum >= 0.0) {
            return Err(ReferenceCellError::V9 {
                d,
                vacuum: self.vacuum,
            });
        }
        Ok(())
    }

    /// The height of `atom` above the plane.
    pub fn above(&self, atom: &str) -> f64 {
        self.heights.get(atom).copied().unwrap_or(self.z_up)
    }

    /// The height of `atom` below the plane (negative).
    pub fn below(&self, atom: &str) -> f64 {
        self.heights.get(atom).map_or(self.z_down, |h| -h)
    }

    /// Checks the cell against a chain (rules V1–V11).
    pub fn validate(&self, chain: &Chain, placement: Placement) -> Result<(), ReferenceCellError> {
        if chain.r() != self.lattice.sites() {
            return Err(ReferenceCellError::V6 {
                lattice: self.lattice.name(),
                sites: self.lattice.sites(),
                columns: chain.r(),
            });
        }
        self.check_lengths()?;
        for (atom, &h) in &self.heights {
            if !(h > 0.0) {
                return Err(ReferenceCellError::V8 {
                    atom: atom.clone(),
                    h,
                });
            }
        }
        // The atoms out of the plane, and whether one uses z_up / z_down.
        let mut default_heights = false;
        let mut out_of_plane = |a: &str| default_heights |= !self.heights.contains_key(a);
        for t in chain.tokens() {
            match t {
                Token::Neg(a) => {
                    out_of_plane(a);
                    if self.below(a) == 0.0 {
                        return Err(ReferenceCellError::V1 {
                            z_down: self.z_down,
                        });
                    }
                }
                Token::Pos(a) if placement == Placement::Signed => {
                    out_of_plane(a);
                    if self.above(a) == 0.0 {
                        return Err(ReferenceCellError::V4 { z_up: self.z_up });
                    }
                }
                Token::Pair(a, b) => {
                    out_of_plane(a);
                    out_of_plane(b);
                    if !(self.below(b) < 0.0 && 0.0 < self.above(a)) {
                        return Err(ReferenceCellError::V2 {
                            z_up: self.above(a),
                            z_down: self.below(b),
                        });
                    }
                }
                Token::Shift(..) => {
                    if !(self.shift > 0.0) || self.lattice == Lattice::Hexagonal {
                        return Err(ReferenceCellError::V10 {
                            shift: self.shift,
                            lattice: self.lattice.name(),
                        });
                    }
                }
                _ => {}
            }
        }
        if default_heights && (self.z_up + self.z_down).abs() > 1e-9 {
            return Err(ReferenceCellError::V7 {
                z_up: self.z_up,
                z_down: self.z_down,
            });
        }
        Ok(())
    }

    /// The species of an atom name: the map, or the name itself when it
    /// looks like an element symbol (an uppercase letter, then at most two
    /// lowercase letters).
    pub fn species(&self, atom: &str) -> Result<String, ReferenceCellError> {
        if let Some(s) = self.species_map.get(atom) {
            return Ok(s.clone());
        }
        let mut chars = atom.chars();
        let looks_like_element = chars.next().is_some_and(|c| c.is_ascii_uppercase())
            && atom.len() <= 3
            && chars.all(|c| c.is_ascii_lowercase());
        if looks_like_element {
            Ok(atom.to_string())
        } else {
            Err(ReferenceCellError::MissingSpecies(atom.to_string()))
        }
    }

    /// The structure of a chain (validated first): a slab of its `n` layers
    /// or the periodic crystal of period `n`.
    pub fn structure(
        &self,
        chain: &Chain,
        placement: Placement,
        mode: Mode,
    ) -> Result<Structure, ReferenceCellError> {
        self.validate(chain, placement)?;
        let rows: Vec<&[Token]> = chain.rows().collect();
        let n = rows.len();
        // The planes, in Å from the plane of layer 0.
        let mut planes = vec![0.0; n];
        for i in 1..n {
            planes[i] = planes[i - 1] + self.spacing.between(rows[i - 1], rows[i]);
        }
        // Atoms with Cartesian heights (Å).
        let mut atoms = Vec::new();
        for (i, row) in rows.iter().enumerate() {
            for (j, token) in row.iter().enumerate() {
                let (x, y) = self.lattice.site(j);
                // An atom at height `dz` (Å) and in-plane offset `(ux, uy)`
                // (Å along the lattice axes).
                let mut put =
                    |atom: &str, ux: f64, uy: f64, dz: f64| -> Result<(), ReferenceCellError> {
                        atoms.push(Atom {
                            species: self.species(atom)?,
                            layer: i,
                            site: j,
                            frac: [x + ux / self.a, y + uy / self.b(), planes[i] + dz],
                        });
                        Ok(())
                    };
                match token {
                    Token::Zero => {}
                    Token::Fixed(a) => put(a, 0.0, 0.0, 0.0)?,
                    Token::Pos(a) => put(
                        a,
                        0.0,
                        0.0,
                        match placement {
                            Placement::Signed => self.above(a),
                            Placement::Planar => 0.0,
                        },
                    )?,
                    Token::Neg(a) => put(a, 0.0, 0.0, self.below(a))?,
                    Token::Pair(a, b) => {
                        put(a, 0.0, 0.0, self.above(a))?;
                        put(b, 0.0, 0.0, self.below(b))?;
                    }
                    Token::Shift(a, d) => {
                        let (ux, uy) = d.vector();
                        put(a, ux * self.shift, uy * self.shift, 0.0)?;
                    }
                }
            }
        }
        let (c, shift, vacuum) = match mode {
            Mode::Slab => {
                // The extent of the atoms (and of the planes, for empty
                // layers), centred, with `vacuum` between the images.
                let zs = atoms
                    .iter()
                    .map(|a| a.frac[2])
                    .chain(planes.iter().copied());
                let lo = zs.clone().fold(f64::INFINITY, f64::min);
                let hi = zs.fold(f64::NEG_INFINITY, f64::max);
                (hi - lo + self.vacuum, self.vacuum / 2.0 - lo, self.vacuum)
            }
            Mode::Bulk => {
                // Layer n − 1 is followed by layer 0 of the next cell; the
                // planes sit at half that gap above the bottom of the cell.
                let wrap = self.spacing.between(rows[n - 1], rows[0]);
                (planes[n - 1] + wrap, wrap / 2.0, 0.0)
            }
        };
        for a in &mut atoms {
            // In the plane, inside the cell (a displaced atom may cross 0).
            a.frac[0] = a.frac[0].rem_euclid(1.0);
            a.frac[1] = a.frac[1].rem_euclid(1.0);
            let z = (a.frac[2] + shift) / c;
            a.frac[2] = match mode {
                Mode::Slab => z,
                Mode::Bulk => z.rem_euclid(1.0),
            };
        }
        Ok(Structure {
            mode,
            layers: n,
            lengths: [self.a, self.b(), c],
            gamma: self.gamma(),
            vacuum,
            atoms,
        })
    }

    /// The second lattice parameter.
    pub fn b(&self) -> f64 {
        match self.lattice {
            Lattice::Rectangular { b } => b,
            _ => self.a,
        }
    }

    /// The angle `γ` (degrees).
    pub fn gamma(&self) -> f64 {
        match self.lattice {
            Lattice::Hexagonal => 120.0,
            _ => 90.0,
        }
    }
}

/// The spacing from TOML: `d`, or `c` of a period of `layers` layers.
fn spacing_from(d: Option<f64>, c: Option<f64>, layers: Option<usize>) -> Result<f64, String> {
    match (d, c, layers) {
        (Some(d), None, None) => Ok(d),
        (None, Some(c), Some(k)) if k > 0 => Ok(c / k as f64),
        (None, Some(_), None) => Err(
            "c is the length of a period: give `layers` (its number of layers, d = c / layers), or give d"
                .into(),
        ),
        (None, None, _) => Err("missing d (Å between the planes of adjacent layers)".into()),
        _ => Err("give either d, or c with layers".into()),
    }
}

/// A cell that cannot export a chain.
#[derive(Debug, Clone, PartialEq)]
pub enum ReferenceCellError {
    /// `-a` with height `0` below the plane.
    V1 { z_down: f64 },
    /// `(+a-b)` without `a` above the plane and `b` below it.
    V2 { z_up: f64, z_down: f64 },
    /// `+a` out of the plane with height `0`.
    V4 { z_up: f64 },
    /// The lattice has a different number of sites.
    V6 {
        lattice: &'static str,
        sites: usize,
        columns: usize,
    },
    /// Heights that are not mirror images: `z_down ≠ −z_up`.
    V7 { z_up: f64, z_down: f64 },
    /// A height in `heights` that is not `> 0`.
    V8 { atom: String, h: f64 },
    /// `d ≤ 0` or `vacuum < 0`.
    V9 { d: f64, vacuum: f64 },
    /// Displaced atoms with `shift ≤ 0` or on a hexagonal lattice.
    V10 { shift: f64, lattice: &'static str },
    /// `a ≤ 0` or `b ≤ 0` (or not finite).
    V11 { a: f64, b: f64 },
    /// An atom name with no species.
    MissingSpecies(String),
}

impl fmt::Display for ReferenceCellError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ReferenceCellError::V1 { z_down } => {
                write!(f, "V1: the chain has -a tokens but z_down = {z_down} (must be ≠ 0)")
            }
            ReferenceCellError::V2 { z_up, z_down } => write!(
                f,
                "V2: the chain has (+a-b) pairs but the heights are {z_up} above and {z_down} below (must have below < 0 < above)"
            ),
            ReferenceCellError::V4 { z_up } => {
                write!(f, "V4: the chain has +a tokens above the plane but z_up = {z_up} (must be ≠ 0)")
            }
            ReferenceCellError::V6 { lattice, sites, columns } => write!(
                f,
                "V6: a {lattice} lattice has {sites} sites, the chain has {columns} columns"
            ),
            ReferenceCellError::V7 { z_up, z_down } => write!(
                f,
                "V7: z_up = {z_up}, z_down = {z_down} are not mirror images (turning the stack over sends +a to -a, so z_down must be -z_up); atoms with different heights go in [heights]"
            ),
            ReferenceCellError::V8 { atom, h } => {
                write!(f, "V8: heights.{atom} = {h} (must be > 0; the atom goes at ±h)")
            }
            ReferenceCellError::V9 { d, vacuum } => write!(
                f,
                "V9: d = {d}, vacuum = {vacuum} (must have d > 0 and vacuum ≥ 0)"
            ),
            ReferenceCellError::V11 { a, b } => write!(
                f,
                "V11: a = {a}, b = {b} (the lattice parameters must be finite and > 0)"
            ),
            ReferenceCellError::V10 { shift, lattice } => write!(
                f,
                "V10: the chain has displaced atoms *a@d but shift = {shift} on a {lattice} lattice (must have shift > 0, square or rectangular)"
            ),
            ReferenceCellError::MissingSpecies(s) => {
                write!(f, "no species for the atom '{s}' (add it to species_map, or name the atoms with --atoms)")
            }
        }
    }
}

impl std::error::Error for ReferenceCellError {}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct ReferenceCellToml {
    a: f64,
    d: Option<f64>,
    c: Option<f64>,
    layers: Option<usize>,
    z_up: f64,
    z_down: f64,
    vacuum: Option<f64>,
    shift: Option<f64>,
    #[serde(default)]
    heights: HashMap<String, f64>,
    #[serde(default)]
    species_map: HashMap<String, String>,
    lattice: Option<String>,
    b: Option<f64>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use laminar_core::Syntax;

    fn chain(s: &str) -> Chain {
        let r = laminar_core::token::parse_tokens(s.split('/').next().unwrap())
            .unwrap()
            .len();
        Chain::parse(s, r, Syntax::Rows, "X").unwrap()
    }

    fn cell(z_up: f64, z_down: f64) -> ReferenceCell {
        ReferenceCell::hexagonal(3.0, 10.0, z_up, z_down)
            .with_species("j", "X")
            .with_species("k", "Y")
            .with_species("l", "Z")
    }

    #[test]
    fn v1() {
        let c = chain("+0+j-j");
        assert!(matches!(
            cell(1.5, 0.0).validate(&c, Placement::Signed),
            Err(ReferenceCellError::V1 { .. })
        ));
        assert!(cell(1.5, -1.5).validate(&c, Placement::Signed).is_ok());
    }

    #[test]
    fn v2_and_v7() {
        let c = chain("+0*j(+k-k)");
        assert!(matches!(
            cell(1.5, 1.5).validate(&c, Placement::Planar),
            Err(ReferenceCellError::V2 { .. })
        ));
        assert!(matches!(
            cell(1.5, 0.5).validate(&c, Placement::Planar),
            Err(ReferenceCellError::V2 { .. })
        ));
        assert!(matches!(
            cell(2.0, -1.0).validate(&c, Placement::Planar),
            Err(ReferenceCellError::V7 { .. })
        ));
        assert!(cell(1.5, -1.5).validate(&c, Placement::Planar).is_ok());
        // A Janus pair: each atom at its own height, ±h.
        let j = chain("+0*j(+k-l)");
        assert!(matches!(
            cell(1.7, -1.5).validate(&j, Placement::Signed),
            Err(ReferenceCellError::V7 { .. })
        ));
        let janus = cell(0.0, 0.0).with_height("k", 1.7).with_height("l", 1.5);
        assert!(janus.validate(&j, Placement::Signed).is_ok());
        assert!(matches!(
            cell(0.0, 0.0)
                .with_height("k", 1.7)
                .with_height("l", -1.5)
                .validate(&j, Placement::Signed),
            Err(ReferenceCellError::V8 { .. })
        ));
        assert!(matches!(
            cell(1.6, 0.5).validate(&j, Placement::Signed),
            Err(ReferenceCellError::V2 { .. })
        ));
    }

    #[test]
    fn v4_only_out_of_the_plane() {
        let c = chain("+0+j+j");
        assert!(matches!(
            cell(0.0, 0.0).validate(&c, Placement::Signed),
            Err(ReferenceCellError::V4 { .. })
        ));
        assert!(cell(0.0, 0.0).validate(&c, Placement::Planar).is_ok());
    }

    #[test]
    fn v6_sites_and_columns() {
        let c = chain("*Fe+Se*Fe-Se");
        assert!(matches!(
            cell(1.5, -1.5).validate(&c, Placement::Signed),
            Err(ReferenceCellError::V6 { .. })
        ));
        let mut sq = cell(1.5, -1.5);
        sq.lattice = Lattice::Square;
        assert!(sq.validate(&c, Placement::Signed).is_ok());
    }

    #[test]
    fn species_fall_back_to_element_names() {
        let c = cell(1.5, -1.5);
        assert_eq!(c.species("j").unwrap(), "X");
        assert_eq!(c.species("Mo").unwrap(), "Mo");
        assert_eq!(c.species("Se").unwrap(), "Se");
        assert!(matches!(
            c.species("m"),
            Err(ReferenceCellError::MissingSpecies(_))
        ));
        assert!(matches!(
            c.species("MoS"),
            Err(ReferenceCellError::MissingSpecies(_))
        ));
    }

    fn zs(s: &Structure) -> Vec<f64> {
        s.atoms.iter().map(|a| a.frac[2]).collect()
    }

    #[test]
    fn bulk_heights() {
        // d = 10, two layers: c = 20, planes at 5 and 15 Å.
        let c = chain("+0*j(+k-k)/+0*j(+k-k)");
        let s = cell(1.0, -1.0)
            .structure(&c, Placement::Planar, Mode::Bulk)
            .unwrap();
        assert_eq!(s.lengths[2], 20.0);
        assert_eq!(s.atoms.len(), 6);
        let z = zs(&s);
        assert!((z[0] - 0.25).abs() < 1e-12);
        assert!((z[1] - 0.30).abs() < 1e-12);
        assert!((z[2] - 0.20).abs() < 1e-12);
        assert!((z[3] - 0.75).abs() < 1e-12);
        // Planar: +j in the plane.
        let pl = cell(1.0, -1.0)
            .structure(&chain("+0+j+j"), Placement::Planar, Mode::Bulk)
            .unwrap();
        assert_eq!(pl.lengths[2], 10.0);
        assert!(zs(&pl).iter().all(|z| (z - 0.5).abs() < 1e-12));
    }

    #[test]
    fn slab_heights() {
        // Two layers 10 Å apart, atoms 1 Å above and below: extent 12 Å,
        // vacuum 15 Å, c = 27 Å; the bottom atom at 7.5 Å.
        let c = chain("+0*j(+k-k)/+0*j(+k-k)");
        let s = cell(1.0, -1.0)
            .structure(&c, Placement::Planar, Mode::Slab)
            .unwrap();
        assert_eq!(s.lengths[2], 27.0);
        assert_eq!(s.vacuum, 15.0);
        let z: Vec<f64> = zs(&s).iter().map(|z| z * 27.0).collect();
        let expected = [8.5, 9.5, 7.5, 18.5, 19.5, 17.5];
        for (a, b) in z.iter().zip(expected) {
            assert!((a - b).abs() < 1e-9, "{z:?}");
        }
        // The same stack doubles its extent, not its vacuum.
        let four = chain("+0*j(+k-k)/+0*j(+k-k)/+0*j(+k-k)/+0*j(+k-k)");
        let s4 = cell(1.0, -1.0)
            .structure(&four, Placement::Planar, Mode::Slab)
            .unwrap();
        assert_eq!(s4.lengths[2], 47.0);
        // d is a constant of the material: bulk of n layers is n·d.
        let b4 = cell(1.0, -1.0)
            .structure(&four, Placement::Planar, Mode::Bulk)
            .unwrap();
        assert_eq!(b4.lengths[2], 40.0);
    }

    #[test]
    fn displaced_atoms_v10() {
        let c = chain("*Fe@+x+Se*Fe@-x-Se");
        let mut sq = cell(1.5, -1.5);
        sq.lattice = Lattice::Square;
        assert!(matches!(
            sq.validate(&c, Placement::Signed),
            Err(ReferenceCellError::V10 { .. })
        ));
        sq.shift = 0.3;
        let s = sq.structure(&c, Placement::Signed, Mode::Bulk).unwrap();
        // a = 3: +x moves Fe at (0,0) by 0.1; −x moves Fe at (½,½) to 0.4.
        assert!((s.atoms[0].frac[0] - 0.1).abs() < 1e-12);
        assert!((s.atoms[2].frac[0] - 0.4).abs() < 1e-12);
        assert!((s.atoms[2].frac[1] - 0.5).abs() < 1e-12);
        let mut hex = cell(1.5, -1.5);
        hex.shift = 0.3;
        let c3 = chain("*j@+x+0+0");
        assert!(matches!(
            hex.validate(&c3, Placement::Signed),
            Err(ReferenceCellError::V10 { .. })
        ));
    }

    #[test]
    fn lengths_v9() {
        let c = chain("+0*j(+k-k)");
        let mut bad = cell(1.0, -1.0);
        bad.spacing = Spacing::Uniform(0.0);
        assert!(matches!(
            bad.validate(&c, Placement::Planar),
            Err(ReferenceCellError::V9 { .. })
        ));
        let mut bad = cell(1.0, -1.0);
        bad.vacuum = -1.0;
        assert!(matches!(
            bad.validate(&c, Placement::Planar),
            Err(ReferenceCellError::V9 { .. })
        ));
    }

    #[test]
    fn lattice_v11() {
        let c = chain("+0*j(+k-k)");
        for a in [0.0, -3.0, f64::NAN, f64::INFINITY] {
            let mut bad = cell(1.0, -1.0);
            bad.a = a;
            assert!(matches!(
                bad.validate(&c, Placement::Planar),
                Err(ReferenceCellError::V11 { .. })
            ));
        }
        let mut bad = cell(1.0, -1.0);
        bad.lattice = Lattice::Rectangular { b: 0.0 };
        assert!(matches!(
            bad.check_lengths(),
            Err(ReferenceCellError::V11 { .. })
        ));
        let toml = |a: &str| format!("a = {a}\nd = 6\nz_up = 1.5\nz_down = -1.5\n");
        assert!(ReferenceCell::from_toml_str(&toml("3")).is_ok());
        let err = ReferenceCell::from_toml_str(&toml("0")).unwrap_err();
        assert!(err.starts_with("V11"), "{err}");
    }

    #[test]
    fn from_toml() {
        let cell = ReferenceCell::from_toml_str(
            "a = 3.16\nd = 6.15\nz_up = 1.56\nz_down = -1.56\n[species_map]\nj = \"Mo\"\nk = \"S\"\n",
        )
        .unwrap();
        assert_eq!(cell.lattice, Lattice::Hexagonal);
        assert_eq!(cell.spacing, Spacing::Uniform(6.15));
        assert_eq!(cell.vacuum, DEFAULT_VACUUM);
        assert_eq!(cell.species("j").unwrap(), "Mo");
        // c of a known polytype: 2H-MoS2, two layers.
        let c2 = ReferenceCell::from_toml_str(
            "a = 3.16\nc = 12.30\nlayers = 2\nz_up = 1.56\nz_down = -1.56\nvacuum = 20\n",
        )
        .unwrap();
        assert_eq!(c2.spacing, Spacing::Uniform(6.15));
        assert_eq!(c2.vacuum, 20.0);
        // c alone is ambiguous (the old meaning: the whole stack).
        let err = ReferenceCell::from_toml_str("a = 3.16\nc = 12.30\nz_up = 1\nz_down = -1\n")
            .unwrap_err();
        assert!(err.contains("layers"), "{err}");
        assert!(ReferenceCell::from_toml_str(
            "a = 3\nd = 3\nc = 6\nlayers = 2\nz_up = 1\nz_down = -1\n"
        )
        .is_err());
        let sq = ReferenceCell::from_toml_str(
            "a = 3.77\nd = 5.52\nz_up = 1.47\nz_down = -1.47\nlattice = \"square\"\n",
        )
        .unwrap();
        assert_eq!(sq.lattice, Lattice::Square);
        let r = ReferenceCell::from_toml_str(
            "a = 3\nb = 4\nd = 5\nz_up = 1\nz_down = -1\nlattice = \"rectangular\"\n",
        )
        .unwrap();
        assert_eq!(r.b(), 4.0);
        assert!(ReferenceCell::from_toml_str(
            "a = 3\nd = 5\nz_up = 1\nz_down = -1\nlattice = \"rectangular\"\n"
        )
        .is_err());
        // Janus heights.
        let j = ReferenceCell::from_toml_str(
            "a = 3.2\nd = 6.4\nz_up = 0\nz_down = 0\n[heights]\nS = 1.56\nSe = 1.67\n",
        )
        .unwrap();
        assert_eq!((j.above("Se"), j.below("S")), (1.67, -1.56));
        assert!(ReferenceCell::from_toml_str("a = 3\nd = 0\nz_up = 1\nz_down = -1\n").is_err());
    }
}
