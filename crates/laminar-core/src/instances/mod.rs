//! The instances: specs and row systems built from a cell and an option.
//!
//! Strata: `Instances/` (blueprint §7). A spec is a value (ADR-0015), built
//! at run time from the name of an instance:
//!
//! | cell | names | group |
//! |---|---|---|
//! | hexagonal (JAM) | `PL`, `BPL`, `BU`, `BBU`, `OneH`, `OneT`, `Janus1H`, `Janus1T` (or `jam:…`, `1`…`8`) | `S₃ × ℤ/2`, 12 |
//! | square | `sq:adjP`, `sq:diagP`, `sq:adjB`, `sq:diagB` | `D₄ × ℤ/2`, 16 |
//! | rectangular | `rect:longP`, `rect:shortP`, `rect:diagP`, `rect:longB`, `rect:shortB`, `rect:diagB` | `D₂ × ℤ/2`, 8 |
//! | PbO type | `pbo:fese`, `pbo:janus`, `pbo:fete`; displaced: `pbo:polar`, `pbo:antipolar` | order 64 |
//! | close packing | `cp` (adjacent layers differ) | `S₃ × ℤ/2`, 12 |

pub mod close_packed;
pub mod jam;
pub mod pbo;
pub mod square;

use crate::adjacency::Adjacency;
use crate::chain::Syntax;
use crate::row_system::RowSystem;
use crate::spec::ColumnarSpec;

use jam::JamOption;
use pbo::PboOption;
use square::{RectOption, SqOption};

/// The name of an instance.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum InstanceId {
    /// A JAM option (hexagonal cell).
    Jam(JamOption),
    /// An option of the square cell.
    Sq(SqOption),
    /// An option of the rectangular cell.
    Rect(RectOption),
    /// A layer of the PbO-type cell.
    Pbo(PboOption),
    /// Close packing.
    Cp,
}

impl InstanceId {
    /// Every instance.
    pub fn all() -> Vec<InstanceId> {
        let mut v: Vec<InstanceId> = JamOption::ALL.into_iter().map(InstanceId::Jam).collect();
        v.extend(SqOption::ALL.into_iter().map(InstanceId::Sq));
        v.extend(RectOption::ALL.into_iter().map(InstanceId::Rect));
        v.extend(PboOption::ALL.into_iter().map(InstanceId::Pbo));
        v.push(InstanceId::Cp);
        v
    }

    /// The name (`PL`, `sq:adjP`, `pbo:fese`, `cp`): JAM options keep
    /// Laminar's short names.
    pub fn name(&self) -> String {
        match self {
            InstanceId::Jam(o) => o.name().to_string(),
            InstanceId::Sq(o) => format!("sq:{}", o.name()),
            InstanceId::Rect(o) => format!("rect:{}", o.name()),
            InstanceId::Pbo(o) => format!("pbo:{}", o.name()),
            InstanceId::Cp => "cp".to_string(),
        }
    }

    /// The cell.
    pub fn cell(&self) -> &'static str {
        match self {
            InstanceId::Jam(_) => "hexagonal (JAM)",
            InstanceId::Sq(_) => "square",
            InstanceId::Rect(_) => "rectangular",
            InstanceId::Pbo(_) => "PbO type",
            InstanceId::Cp => "close packing",
        }
    }

    /// A one-line description.
    pub fn description(&self) -> String {
        match self {
            InstanceId::Jam(o) => format!(
                "({}) {}, base row {}",
                o.number(),
                o.description(),
                o.base_row_text()
            ),
            InstanceId::Sq(o) => format!("square cell, base row {}", o.base_row_text()),
            InstanceId::Rect(o) => format!("rectangular cell, base row {}", o.base_row_text()),
            InstanceId::Pbo(o) => format!("PbO-type cell, base row {}", o.base_row_text()),
            InstanceId::Cp => "close-packed positions A, B, C; adjacent layers differ".to_string(),
        }
    }

    /// Reads a name: `PL`, `jam:PL`, `5`, `sq:adjP`, `rect:longB`,
    /// `pbo:fese`, `cp` (case-insensitive).
    pub fn parse(s: &str) -> Result<InstanceId, String> {
        let t = s.trim();
        let lower = t.to_ascii_lowercase();
        let (prefix, rest) = match lower.split_once(':') {
            Some((p, r)) => (p.to_string(), r.to_string()),
            None => (String::new(), lower.clone()),
        };
        let found = match prefix.as_str() {
            "" | "jam" => JamOption::parse(&rest).map(InstanceId::Jam).or_else(|| {
                (prefix.is_empty() && (rest == "cp" || rest == "close-packed"))
                    .then_some(InstanceId::Cp)
            }),
            "sq" | "square" => SqOption::ALL
                .into_iter()
                .find(|o| o.name().to_ascii_lowercase() == rest)
                .map(InstanceId::Sq),
            "rect" | "rectangle" => RectOption::ALL
                .into_iter()
                .find(|o| o.name().to_ascii_lowercase() == rest)
                .map(InstanceId::Rect),
            "pbo" => PboOption::ALL
                .into_iter()
                .find(|o| o.name() == rest)
                .map(InstanceId::Pbo),
            "cp" if rest.is_empty() || rest == "positions" => Some(InstanceId::Cp),
            _ => None,
        };
        found.ok_or_else(|| {
            format!(
                "unknown option: {t} (available: {})",
                InstanceId::all()
                    .iter()
                    .map(|i| i.name())
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        })
    }

    /// Builds the instance. `species` renames the placeholder atoms of the
    /// base row (`j, k, l` in that order; for close packing, the one
    /// species).
    pub fn build(&self, species: Option<&[String]>) -> Result<Instance, String> {
        let (rows, rule, syntax, atom) = match self {
            InstanceId::Jam(o) => (o.row_system(species)?, None, Syntax::Rows, None),
            InstanceId::Sq(o) => (o.row_system(species)?, None, Syntax::Rows, None),
            InstanceId::Rect(o) => (o.row_system(species)?, None, Syntax::Rows, None),
            InstanceId::Pbo(o) => {
                if species.is_some() {
                    return Err("the PbO-type layers name their species (Fe, Se, Te)".into());
                }
                (o.row_system()?, None, Syntax::Rows, None)
            }
            InstanceId::Cp => {
                let atom = match species {
                    None => close_packed::DEFAULT_ATOM.to_string(),
                    Some([a]) => a.clone(),
                    Some(s) => {
                        return Err(format!("close packing has one species, {} given", s.len()))
                    }
                };
                let rows = close_packed::positions(Some(&atom));
                let rule = close_packed::rule(&rows);
                (rows, Some(rule), Syntax::Positions, Some(atom))
            }
        };
        Ok(Instance {
            id: *self,
            rows,
            rule,
            default_syntax: syntax,
            atom: atom.unwrap_or_else(|| close_packed::DEFAULT_ATOM.to_string()),
        })
    }
}

/// An instance: its row system and, for close packing, its adjacency rule.
pub struct Instance {
    /// The name.
    pub id: InstanceId,
    /// The valid rows.
    pub rows: RowSystem<ColumnarSpec>,
    /// The rule between adjacent layers, if any.
    pub rule: Option<Adjacency>,
    /// The syntax used by default to write chains.
    pub default_syntax: Syntax,
    /// The species written in the positions syntax.
    pub atom: String,
}
