//! The reference cell: from tokens to atomic coordinates.
//!
//! A chain says which token sits at each site of each layer; the reference
//! cell says where the sites are, how far apart the layers are, at which
//! height the atoms above and below the plane sit, and which species each
//! atom name stands for. **It is the user's choice, never inferred.**
//!
//! Tokens (Strata's alphabet) and heights, for a layer at height `z₀`:
//!
//! | token | atoms |
//! |---|---|
//! | `+0` | none |
//! | `*a` | `a` at `z₀` (in the plane) |
//! | `+a` | `a` at `z₀ + z_up`; at `z₀` when the spec is planar |
//! | `-a` | `a` at `z₀ + z_down` |
//! | `(+a-b)` | `a` at `z₀ + z_up` and `b` at `z₀ + z_down` |
//!
//! In a planar option (`v` keeps the tokens: PL, BPL, 1H, the planar
//! square and rectangular options) the sign of `+a` carries no geometry:
//! JAM writes in-plane atoms that way. The exporter places them in the
//! plane (see [`Placement`]).
//!
//! Validation (checked against the chain before any export):
//! - V1: the chain has `-a` → `z_down ≠ 0`;
//! - V2: the chain has `(+a-b)` → `z_down < 0 < z_up`;
//! - V2a: the chain has `(+a-a)` → `|z_up| = |z_down|` (the pair is symmetric);
//! - V4: `+a` placed out of the plane → `z_up ≠ 0`;
//! - V6: the lattice has as many sites as the chain has columns.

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

/// A reference cell for exporting chains.
#[derive(Clone, Debug)]
pub struct ReferenceCell {
    /// The lattice parameter `a` (Å).
    pub a: f64,
    /// The length `c` of the whole stack (Å); the layers are equally spaced.
    pub c: f64,
    /// Height of the atoms above the plane of a layer (Å).
    pub z_up: f64,
    /// Height of the atoms below the plane of a layer (Å, negative).
    pub z_down: f64,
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

impl ReferenceCell {
    /// A hexagonal cell with an empty species map.
    pub fn hexagonal(a: f64, c: f64, z_up: f64, z_down: f64) -> Self {
        ReferenceCell {
            a,
            c,
            z_up,
            z_down,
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

    /// Loads a cell from a TOML file:
    ///
    /// ```toml
    /// # examples/MoS2_1H.toml
    /// a = 3.16
    /// c = 12.30
    /// z_up = 1.56
    /// z_down = -1.56
    /// lattice = "hexagonal"   # or "square", or "rectangular" with b = …
    ///
    /// [species_map]
    /// j = "Mo"
    /// k = "S"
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
        Ok(ReferenceCell {
            a: t.a,
            c: t.c,
            z_up: t.z_up,
            z_down: t.z_down,
            species_map: t.species_map,
            lattice,
        })
    }

    /// Checks the cell against a chain (rules V1–V6).
    pub fn validate(&self, chain: &Chain, placement: Placement) -> Result<(), ReferenceCellError> {
        if chain.r() != self.lattice.sites() {
            return Err(ReferenceCellError::V6 {
                lattice: self.lattice.name(),
                sites: self.lattice.sites(),
                columns: chain.r(),
            });
        }
        let tokens = chain.tokens();
        let has_neg = tokens.iter().any(|t| matches!(t, Token::Neg(_)));
        let has_pos = tokens.iter().any(|t| matches!(t, Token::Pos(_)));
        let pairs: Vec<&Token> = tokens
            .iter()
            .filter(|t| matches!(t, Token::Pair(..)))
            .collect();
        if has_neg && self.z_down == 0.0 {
            return Err(ReferenceCellError::V1 {
                z_down: self.z_down,
            });
        }
        if !pairs.is_empty() && !(self.z_down < 0.0 && 0.0 < self.z_up) {
            return Err(ReferenceCellError::V2 {
                z_up: self.z_up,
                z_down: self.z_down,
            });
        }
        for t in pairs {
            if let Token::Pair(up, down) = t {
                if up == down && (self.z_up.abs() - self.z_down.abs()).abs() > 1e-9 {
                    return Err(ReferenceCellError::V2a {
                        z_up: self.z_up,
                        z_down: self.z_down,
                        atom: up.to_string(),
                    });
                }
            }
        }
        if has_pos && placement == Placement::Signed && self.z_up == 0.0 {
            return Err(ReferenceCellError::V4 { z_up: self.z_up });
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

    /// The atoms of a chain, in fractional coordinates, layer by layer and
    /// site by site (validated first).
    pub fn atoms(
        &self,
        chain: &Chain,
        placement: Placement,
    ) -> Result<Vec<Atom>, ReferenceCellError> {
        self.validate(chain, placement)?;
        let n = chain.n();
        let mut out = Vec::new();
        for (i, row) in chain.rows().enumerate() {
            let z0 = (2.0 * i as f64 + 1.0) / (2.0 * n as f64);
            for (j, token) in row.iter().enumerate() {
                let (x, y) = self.lattice.site(j);
                let mut put = |atom: &str, dz: f64| -> Result<(), ReferenceCellError> {
                    out.push(Atom {
                        species: self.species(atom)?,
                        layer: i,
                        site: j,
                        frac: [x, y, z0 + dz / self.c],
                    });
                    Ok(())
                };
                match token {
                    Token::Zero => {}
                    Token::Fixed(a) => put(a, 0.0)?,
                    Token::Pos(a) => put(
                        a,
                        match placement {
                            Placement::Signed => self.z_up,
                            Placement::Planar => 0.0,
                        },
                    )?,
                    Token::Neg(a) => put(a, self.z_down)?,
                    Token::Pair(a, b) => {
                        put(a, self.z_up)?;
                        put(b, self.z_down)?;
                    }
                }
            }
        }
        Ok(out)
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

    /// The lattice vectors (Å, Cartesian, rows `a`, `b`, `c`).
    pub fn vectors(&self) -> [[f64; 3]; 3] {
        let g = self.gamma().to_radians();
        let b = self.b();
        [
            [self.a, 0.0, 0.0],
            [b * g.cos(), b * g.sin(), 0.0],
            [0.0, 0.0, self.c],
        ]
    }
}

/// A cell that cannot export a chain.
#[derive(Debug, Clone, PartialEq)]
pub enum ReferenceCellError {
    /// `-a` with `z_down = 0`.
    V1 { z_down: f64 },
    /// `(+a-b)` without `z_down < 0 < z_up`.
    V2 { z_up: f64, z_down: f64 },
    /// `(+a-a)` with `|z_up| ≠ |z_down|`.
    V2a {
        z_up: f64,
        z_down: f64,
        atom: String,
    },
    /// `+a` out of the plane with `z_up = 0`.
    V4 { z_up: f64 },
    /// The lattice has a different number of sites.
    V6 {
        lattice: &'static str,
        sites: usize,
        columns: usize,
    },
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
                "V2: the chain has (+a-b) pairs but z_up = {z_up}, z_down = {z_down} (must have z_down < 0 < z_up)"
            ),
            ReferenceCellError::V2a { z_up, z_down, atom } => write!(
                f,
                "V2a: the pair (+{atom}-{atom}) is symmetric but |z_up| = {} ≠ |z_down| = {}",
                z_up.abs(),
                z_down.abs()
            ),
            ReferenceCellError::V4 { z_up } => {
                write!(f, "V4: the chain has +a tokens above the plane but z_up = {z_up} (must be ≠ 0)")
            }
            ReferenceCellError::V6 { lattice, sites, columns } => write!(
                f,
                "V6: a {lattice} lattice has {sites} sites, the chain has {columns} columns"
            ),
            ReferenceCellError::MissingSpecies(s) => {
                write!(f, "no species for the atom '{s}' (add it to species_map, or name the atoms with --atoms)")
            }
        }
    }
}

impl std::error::Error for ReferenceCellError {}

#[derive(serde::Deserialize)]
struct ReferenceCellToml {
    a: f64,
    c: f64,
    z_up: f64,
    z_down: f64,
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
    fn v2_and_v2a() {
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
            Err(ReferenceCellError::V2a { .. })
        ));
        assert!(cell(1.5, -1.5).validate(&c, Placement::Planar).is_ok());
        // A Janus pair may be asymmetric.
        let j = chain("+0*j(+k-l)");
        assert!(cell(1.7, -1.5).validate(&j, Placement::Signed).is_ok());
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

    #[test]
    fn atoms_heights() {
        let c = chain("+0*j(+k-k)/+0*j(+k-k)");
        let atoms = cell(1.0, -1.0).atoms(&c, Placement::Planar).unwrap();
        assert_eq!(atoms.len(), 6);
        let z: Vec<f64> = atoms.iter().map(|a| a.frac[2]).collect();
        assert!((z[0] - 0.25).abs() < 1e-12);
        assert!((z[1] - 0.35).abs() < 1e-12);
        assert!((z[2] - 0.15).abs() < 1e-12);
        // Planar: +j in the plane.
        let pl = cell(1.0, -1.0)
            .atoms(&chain("+0+j+j"), Placement::Planar)
            .unwrap();
        assert!(pl.iter().all(|a| (a.frac[2] - 0.5).abs() < 1e-12));
    }

    #[test]
    fn from_toml() {
        let cell = ReferenceCell::from_toml_str(
            "a = 3.16\nc = 12.30\nz_up = 1.56\nz_down = -1.56\n[species_map]\nj = \"Mo\"\nk = \"S\"\n",
        )
        .unwrap();
        assert_eq!(cell.lattice, Lattice::Hexagonal);
        assert_eq!(cell.species("j").unwrap(), "Mo");
        let sq = ReferenceCell::from_toml_str(
            "a = 3.77\nc = 5.5\nz_up = 1.47\nz_down = -1.47\nlattice = \"square\"\n",
        )
        .unwrap();
        assert_eq!(sq.lattice, Lattice::Square);
        let r = ReferenceCell::from_toml_str(
            "a = 3\nb = 4\nc = 5\nz_up = 1\nz_down = -1\nlattice = \"rectangular\"\n",
        )
        .unwrap();
        assert_eq!(r.b(), 4.0);
        assert!(ReferenceCell::from_toml_str(
            "a = 3\nc = 5\nz_up = 1\nz_down = -1\nlattice = \"rectangular\"\n"
        )
        .is_err());
    }
}
