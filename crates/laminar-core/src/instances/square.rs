//! The square and rectangular cells: `P = D₄` and `P = D₂` on four sites.
//!
//! Strata: `Instances/Square/Spec.lean` (`d4Act`, `sqSpec`, `sqPlanar`,
//! `sqBuckled`), `Instances/Square/Options.lean` (`adjP`, `diagP`, `adjB`,
//! `diagB`, `orbits_*`), `Instances/Rectangle/Spec.lean` (`D2`, `rectSpec`),
//! `Instances/Rectangle/Options.lean` (`longP`, `shortP`, `diagP`,
//! `longB`, `shortB`, `diagB`).
//!
//! Four sites at the corners of the cell, numbered cyclically `0, 1, 2, 3`
//! (`ℤ/4`); `D₄` acts by `r i : x ↦ x + i`, `sr i : x ↦ −x − i`. The
//! rectangle keeps the long edges `{0, 1}`, `{2, 3}`:
//! `D₂ = {r0, r2, sr1, sr3}`. The layer group is `ℤ/2`, planar or buckled.
//! These options are illustrations (Strata: "not physical input"): they
//! exercise a site group smaller than `S_r`, where the Column Theorem
//! fails.

use std::sync::Arc;

use crate::group::Dihedral;
use crate::instances::jam::OptionType;
use crate::row_system::RowSystem;
use crate::spec::{ColumnarSpec, TokenMap};
use crate::token::{parse_tokens, Token};

fn cell_spec(name: &str, els: Vec<Dihedral>, o: OptionType) -> ColumnarSpec {
    let site_group = els.into_iter().map(|d| (d.label(), d.perm(4))).collect();
    let sigma = match o {
        OptionType::Planar => TokenMap::Identity,
        OptionType::Buckled => TokenMap::Sign,
    };
    let suffix = match o {
        OptionType::Planar => "planar",
        OptionType::Buckled => "buckled",
    };
    ColumnarSpec::flip_spec(format!("{name}/{suffix}"), 4, site_group, sigma)
        .expect("a dihedral site group gives a flip spec")
}

/// The square cell (`sqSpec`): `D₄ × ℤ/2`, order 16.
pub fn sq_spec(o: OptionType) -> ColumnarSpec {
    cell_spec("sq", Dihedral::all(4), o)
}

/// The rectangular cell (`rectSpec`): `D₂ × ℤ/2`, order 8.
pub fn rect_spec(o: OptionType) -> ColumnarSpec {
    use Dihedral::*;
    cell_spec("rect", vec![R(0), R(2), Sr(1), Sr(3)], o)
}

/// The options of the square cell (Strata, `Instances/Square/Options.lean`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SqOption {
    /// Adjacent, planar: `[+j, +j, 0, 0]`, `q = 4`.
    AdjP,
    /// Diagonal, planar: `[+j, 0, +j, 0]`, `q = 2`.
    DiagP,
    /// Adjacent, buckled: `[+j, −j, 0, 0]`, `q = 8`.
    AdjB,
    /// Diagonal, buckled: `[+j, 0, −j, 0]`, `q = 4`.
    DiagB,
}

impl SqOption {
    /// All options.
    pub const ALL: [SqOption; 4] = [
        SqOption::AdjP,
        SqOption::DiagP,
        SqOption::AdjB,
        SqOption::DiagB,
    ];

    /// Strata's name.
    pub fn name(self) -> &'static str {
        match self {
            SqOption::AdjP => "adjP",
            SqOption::DiagP => "diagP",
            SqOption::AdjB => "adjB",
            SqOption::DiagB => "diagB",
        }
    }

    /// The base row.
    pub fn base_row_text(self) -> &'static str {
        match self {
            SqOption::AdjP => "+j+j+0+0",
            SqOption::DiagP => "+j+0+j+0",
            SqOption::AdjB => "+j-j+0+0",
            SqOption::DiagB => "+j+0-j+0",
        }
    }

    /// Planar or buckled.
    pub fn option_type(self) -> OptionType {
        match self {
            SqOption::AdjP | SqOption::DiagP => OptionType::Planar,
            _ => OptionType::Buckled,
        }
    }

    /// The row system.
    pub fn row_system(self, species: Option<&[String]>) -> Result<RowSystem<ColumnarSpec>, String> {
        let row = base(self.base_row_text(), species)?;
        RowSystem::generated(Arc::new(sq_spec(self.option_type())), vec![row])
            .map_err(|e| e.to_string())
    }
}

/// The options of the rectangular cell (Strata,
/// `Instances/Rectangle/Options.lean`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RectOption {
    /// Long edge, planar: `[+j, +j, 0, 0]`.
    LongP,
    /// Short edge, planar: `[0, +j, +j, 0]`.
    ShortP,
    /// Diagonal, planar: `[+j, 0, +j, 0]`.
    DiagP,
    /// Long edge, buckled: `[+j, −j, 0, 0]`.
    LongB,
    /// Short edge, buckled: `[0, +j, −j, 0]`.
    ShortB,
    /// Diagonal, buckled: `[+j, 0, −j, 0]`.
    DiagB,
}

impl RectOption {
    /// All options.
    pub const ALL: [RectOption; 6] = [
        RectOption::LongP,
        RectOption::ShortP,
        RectOption::DiagP,
        RectOption::LongB,
        RectOption::ShortB,
        RectOption::DiagB,
    ];

    /// Strata's name.
    pub fn name(self) -> &'static str {
        match self {
            RectOption::LongP => "longP",
            RectOption::ShortP => "shortP",
            RectOption::DiagP => "diagP",
            RectOption::LongB => "longB",
            RectOption::ShortB => "shortB",
            RectOption::DiagB => "diagB",
        }
    }

    /// The base row.
    pub fn base_row_text(self) -> &'static str {
        match self {
            RectOption::LongP => "+j+j+0+0",
            RectOption::ShortP => "+0+j+j+0",
            RectOption::DiagP => "+j+0+j+0",
            RectOption::LongB => "+j-j+0+0",
            RectOption::ShortB => "+0+j-j+0",
            RectOption::DiagB => "+j+0-j+0",
        }
    }

    /// Planar or buckled.
    pub fn option_type(self) -> OptionType {
        match self {
            RectOption::LongP | RectOption::ShortP | RectOption::DiagP => OptionType::Planar,
            _ => OptionType::Buckled,
        }
    }

    /// The row system.
    pub fn row_system(self, species: Option<&[String]>) -> Result<RowSystem<ColumnarSpec>, String> {
        let row = base(self.base_row_text(), species)?;
        RowSystem::generated(Arc::new(rect_spec(self.option_type())), vec![row])
            .map_err(|e| e.to_string())
    }
}

fn base(text: &str, species: Option<&[String]>) -> Result<Vec<Token>, String> {
    let row = parse_tokens(text).expect("valid base row");
    crate::instances::jam::rename_atoms(row, &["j"], species)
}
