//! What the commands share: choosing an instance, reading and writing
//! chains, exporting structures, JSON metadata.

use std::fs;
use std::path::{Path, PathBuf};

use clap::Args;
use serde::Serialize;

use laminar_core::canonical::stabilizer;
use laminar_core::subgroups::class_of;
use laminar_core::{
    Chain, ColumnarSpec, Elt, Instance, InstanceId, RowChain, RowSystem, Spec, Syntax,
};
use laminar_io::{export, placement_of, rows_to_sandwich, Format, Mode, Named, ReferenceCell};

use crate::config::Config;

/// The error type of the commands.
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// Metadata attached to every JSON output.
#[derive(Serialize)]
pub struct Metadata {
    pub laminar_version: &'static str,
    /// The instance (`PL`, `sq:adjP`, `cp`, …).
    pub option: String,
    /// The spec (`jam/planar`, `pbo/vertical`, …).
    pub spec: String,
    /// The order of the group.
    pub group_order: usize,
    /// How chains are written in this output.
    pub syntax: &'static str,
    /// Where the definitions and the reference numbers come from.
    pub reference: &'static str,
}

/// The metadata of an output.
pub fn metadata(inst: &Instance, syntax: Syntax) -> Metadata {
    Metadata {
        laminar_version: env!("CARGO_PKG_VERSION"),
        option: inst.id.name(),
        spec: inst.rows.spec().name().to_string(),
        group_order: inst.rows.group().order(),
        syntax: syntax.name(),
        reference: "Strata (Lean 4): strata-jam.json",
    }
}

/// Which instance, which atoms, which syntax.
#[derive(Args, Debug, Clone, Default)]
pub struct InstanceArgs {
    /// The option: PL, BPL, BU, BBU, OneH, OneT, Janus1H, Janus1T (or 1–8),
    /// sq:adjP, rect:longB, pbo:fese, cp, … (see `laminar modules`).
    #[arg(short = 'o', long, value_name = "OPT")]
    pub option: Option<String>,

    /// Names of the atoms of the base row, in the order j,k,l (e.g.
    /// `--atoms Mo,S`); for close packing, the one species.
    #[arg(long, value_name = "A,B,…", value_delimiter = ',')]
    pub atoms: Option<Vec<String>>,

    /// How chains are written: rows (Laminar, one row per layer:
    /// `+0*j(+k-k)/*j+0(+k-k)`), columns (JAM, one column per site:
    /// `+0*j/*j+0/(+k-k)(+k-k)`) or positions (close packing: `ABAC`).
    #[arg(long, value_name = "SYNTAX")]
    pub syntax: Option<String>,

    /// Write the output chains in another syntax than the input ones.
    #[arg(long, value_name = "SYNTAX")]
    pub to: Option<String>,
}

impl InstanceArgs {
    /// The option given on the command line or in the config.
    pub fn option_name(&self, cfg: &Config) -> Option<String> {
        self.option.clone().or_else(|| cfg.defaults.option.clone())
    }

    /// The atoms given on the command line or in the config.
    pub fn atoms(&self, cfg: &Config) -> Option<Vec<String>> {
        self.atoms.clone().or_else(|| cfg.defaults.atoms.clone())
    }

    /// Builds the instance; it must be named.
    pub fn instance(&self, cfg: &Config) -> Result<Instance> {
        let name = self
            .option_name(cfg)
            .ok_or("--option is required (see `laminar modules` for the options)")?;
        let id = InstanceId::parse(&name)?;
        Ok(id.build(self.atoms(cfg).as_deref())?)
    }

    /// The input syntax: the flag, the config, or the instance's default.
    pub fn input_syntax(&self, cfg: &Config, inst: &Instance) -> Result<Syntax> {
        match self.syntax.as_deref().or(cfg.defaults.syntax.as_deref()) {
            Some(s) => Ok(s.parse()?),
            None => Ok(inst.default_syntax),
        }
    }

    /// The output syntax: `--to`, else the input syntax.
    pub fn output_syntax(&self, cfg: &Config, inst: &Instance) -> Result<Syntax> {
        match self.to.as_deref() {
            Some(s) => Ok(s.parse()?),
            None => self.input_syntax(cfg, inst),
        }
    }
}

/// Reads a chain of the instance and checks that every row is valid.
pub fn read_chain(inst: &Instance, text: &str, syntax: Syntax) -> Result<(Chain, RowChain)> {
    let chain = Chain::parse(text, inst.rows.spec().r(), syntax, &inst.atom)?;
    let rc = inst.rows.encode(&chain, None)?;
    if let Some(rule) = &inst.rule {
        if !rule.accepts(&rc) {
            return Err(format!("two adjacent layers break the rule '{}'", rule.name()).into());
        }
    }
    Ok((chain, rc))
}

/// Writes a row chain of the instance.
pub fn write_chain(inst: &Instance, c: &[u16], syntax: Syntax) -> Result<String> {
    Ok(inst.rows.decode(c).format(syntax)?)
}

/// Collects the chains of the positional arguments and of the files (one
/// per line; blank lines and `#` comments ignored).
pub fn collect_chains(positional: &[String], files: &[PathBuf]) -> Result<Vec<String>> {
    let mut out: Vec<String> = positional.to_vec();
    for path in files {
        let content = fs::read_to_string(path)
            .map_err(|e| format!("failed to read chains from '{}': {e}", path.display()))?;
        out.extend(
            content
                .lines()
                .map(str::trim)
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
                .map(String::from),
        );
    }
    Ok(out)
}

/// The name of an element: its label, and its class when the instance
/// names the classes (`(0 1)v [tau_v]`).
pub fn element_name(inst: &Instance, g: Elt) -> String {
    let spec = inst.rows.spec();
    let label = spec.group().label(g).to_string();
    match spec
        .element_classes()
        .into_iter()
        .find(|c| c.elements.contains(&g))
    {
        // Generic class names (C1, C2, …) add nothing to the label.
        Some(c) if c.name != label && !is_generic_class_name(&c.name) => {
            format!("{label} [{}]", c.name)
        }
        _ => label,
    }
}

fn is_generic_class_name(name: &str) -> bool {
    name.strip_prefix('C')
        .is_some_and(|d| !d.is_empty() && d.chars().all(|c| c.is_ascii_digit()))
}

/// What the stabilizer of a chain says.
#[derive(Serialize, Clone, Debug)]
pub struct StabilizerInfo {
    /// The order of the stabilizer.
    pub order: usize,
    /// Its class of subgroups (`U2`, …).
    pub class: String,
    /// Its elements.
    pub elements: Vec<String>,
    /// The number of chains of the orbit, `|G| / |Stab|`.
    pub orbit_size: usize,
    /// Whether some element of the stabilizer turns the stack over.
    pub achiral: bool,
}

/// The stabilizer of a row chain.
pub fn stabilizer_info(inst: &Instance, c: &[u16]) -> StabilizerInfo {
    let rs = &inst.rows;
    let st = stabilizer(rs, c);
    let classes = rs.spec().subgroup_classes();
    let class = class_of(&classes, &st)
        .map(|i| classes[i].name.clone())
        .unwrap_or_else(|| "?".into());
    let els = st.elements();
    StabilizerInfo {
        order: els.len(),
        class,
        elements: els.iter().map(|&g| element_name(inst, g)).collect(),
        orbit_size: rs.group().order() / els.len(),
        achiral: els.iter().any(|&g| rs.flips(g)),
    }
}

/// Where structures go.
#[derive(Args, Debug, Clone, Default)]
pub struct ExportArgs {
    /// Output: stdout, jam (a text file of chains), cif, poscar, xyz, or
    /// sandwich (the material for a viewer: its group, motions and orbit).
    #[arg(short = 'e', long, value_name = "FORMAT")]
    pub export: Option<String>,

    /// Output directory (files are named after the option and `n`).
    #[arg(long, value_name = "DIR")]
    pub output: Option<PathBuf>,

    /// Reference cell (TOML) for cif, poscar and xyz.
    #[arg(long, value_name = "PATH")]
    pub reference_cell: Option<PathBuf>,

    /// Write each structure as a slab: its layers and vacuum above and
    /// below (the default for open stacks: chain, orbit, materials).
    #[arg(long, conflicts_with = "bulk")]
    pub slab: bool,

    /// Write each structure as a periodic crystal whose period is the
    /// stack (the default for polytypes).
    #[arg(long)]
    pub bulk: bool,
}

/// An export target.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    /// The terminal.
    Stdout,
    /// A text file with one chain per line.
    Jam,
    /// Structure files.
    Structure(Written),
}

/// What a structure file holds: one structure (CIF, POSCAR, XYZ), or the
/// whole material for a viewer (`.sandwich`: the group, its motions and the
/// orbit).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Written {
    /// One structure.
    File(Format),
    /// A `.sandwich` file.
    Sandwich,
}

impl Written {
    /// The file extension.
    pub fn extension(self) -> &'static str {
        match self {
            Written::File(f) => f.extension(),
            Written::Sandwich => "sandwich",
        }
    }
}

impl ExportArgs {
    /// The target, from the flag or the config (`default` when neither).
    pub fn target(&self, cfg: &Config, default: Option<Target>) -> Result<Option<Target>> {
        let Some(s) = self
            .export
            .as_deref()
            .or(cfg.defaults.export_format.as_deref())
        else {
            return Ok(default);
        };
        Ok(Some(match s {
            "stdout" => Target::Stdout,
            "jam" | "txt" | "chains" => Target::Jam,
            "sandwich" => Target::Structure(Written::Sandwich),
            other => Target::Structure(Written::File(Format::parse(other).ok_or_else(|| {
                format!(
                    "unsupported export format: {other} (available: stdout, jam, cif, poscar, xyz, sandwich)"
                )
            })?)),
        }))
    }

    /// The output directory (required).
    pub fn output_dir(&self, cfg: &Config, what: &str) -> Result<PathBuf> {
        let dir = self
            .output
            .clone()
            .or_else(|| cfg.defaults.output.clone())
            .ok_or_else(|| format!("--output is required for -e {what}"))?;
        fs::create_dir_all(&dir)?;
        Ok(dir)
    }

    /// The mode of the structures: the flag, or the mode of the object the
    /// command counts. A mode that is not the counted object's is allowed,
    /// with a warning.
    pub fn mode(&self, counted: Mode) -> Mode {
        let mode = if self.slab {
            Mode::Slab
        } else if self.bulk {
            Mode::Bulk
        } else {
            counted
        };
        match (counted, mode) {
            (Mode::Slab, Mode::Bulk) => eprintln!(
                "[laminar] warning: --bulk writes each open stack of n layers as the periodic \
                 crystal of period n (layer n-1 followed by layer 0): a polytype, not the counted \
                 stack; different stacks may give the same crystal (see `laminar polytypes`)"
            ),
            (Mode::Bulk, Mode::Slab) => eprintln!(
                "[laminar] warning: --slab writes one period of each polytype with vacuum, not \
                 the periodic crystal that was counted"
            ),
            _ => {}
        }
        mode
    }

    /// The reference cell (required for structures).
    pub fn reference_cell(&self, cfg: &Config, what: &str) -> Result<ReferenceCell> {
        let path = self
            .reference_cell
            .clone()
            .or_else(|| cfg.defaults.reference_cell.clone())
            .ok_or_else(|| format!("--reference-cell is required for -e {what}"))?;
        ReferenceCell::from_toml(&path)
    }
}

/// Writes one chain as a structure (or its material, for `.sandwich`), as
/// a slab or as bulk.
pub fn structure(
    inst: &Instance,
    cell: &ReferenceCell,
    c: &[u16],
    mode: Mode,
    written: Written,
    title: &str,
) -> Result<String> {
    let named = Named {
        name: inst.id.name(),
        description: inst.id.description().to_string(),
    };
    rows_structure(&inst.rows, &named, cell, c, mode, written, title)
}

/// [`structure`] for any rows: those of an instance, or the kinds of a
/// heterostack.
pub fn rows_structure(
    rs: &RowSystem<ColumnarSpec>,
    named: &Named,
    cell: &ReferenceCell,
    c: &[u16],
    mode: Mode,
    written: Written,
    title: &str,
) -> Result<String> {
    match written {
        Written::File(format) => Ok(export(
            &rs.decode(c),
            cell,
            placement_of(rs.spec()),
            mode,
            format,
            title,
        )?),
        Written::Sandwich => Ok(rows_to_sandwich(rs, named, cell, c, mode, title)?),
    }
}

/// A file-name-safe version of an option name (`sq:adjP` → `sq-adjP`).
pub fn file_stem(name: &str) -> String {
    name.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' {
                c
            } else {
                '-'
            }
        })
        .collect()
}

/// Writes `content` to `path` and returns the path as text.
pub fn write_file(path: &Path, content: &str) -> Result<String> {
    fs::write(path, content).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    Ok(path.display().to_string())
}

/// Reads `n`, `a..b` or `a-b` as an inclusive range.
pub fn parse_range(s: &str) -> Result<std::ops::RangeInclusive<usize>> {
    let parse = |t: &str| -> Result<usize> {
        t.trim()
            .parse::<usize>()
            .map_err(|_| format!("'{t}' is not a natural number").into())
    };
    let (a, b) = if let Some((a, b)) = s.split_once("..") {
        (parse(a)?, parse(b.trim_start_matches('='))?)
    } else if let Some((a, b)) = s.split_once('-') {
        (parse(a)?, parse(b)?)
    } else {
        let a = parse(s)?;
        (a, a)
    };
    if a == 0 || a > b {
        return Err(format!("bad range '{s}' (need 1 ≤ a ≤ b)").into());
    }
    Ok(a..=b)
}
