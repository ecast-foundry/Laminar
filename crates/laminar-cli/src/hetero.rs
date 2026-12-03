//! `hetero`: heterostacks, several kinds of layer counted by composition.

use std::sync::Arc;

use clap::Args;
use serde::Serialize;

use laminar_core::instances::jam::{jam_spec, JamOption, OptionType};
use laminar_core::instances::pbo::pbo_spec;
use laminar_core::kinds::{composition, composition_polynomial, materials_with_composition};
use laminar_core::token::parse_tokens;
use laminar_core::{ColumnarSpec, InstanceId, RowChain, RowSystem, Spec, Syntax, Token};
use laminar_io::{Mode, Named};

use crate::common::{parse_range, rows_structure, write_file, ExportArgs, Result, Target};
use crate::config::Config;
use crate::materials::json_count;

#[derive(Args, Debug)]
pub struct HeteroArgs {
    /// A kind of layer, repeated: an option (`OneH`, `Janus1H=Mo,S,Se`,
    /// `pbo:fese`) or a base row (`+0*Mo(+S-S)`). JAM kinds share the
    /// buckled spec of S₃ × ℤ/2 (as Strata's heterostacks); PbO kinds the
    /// group of order 64.
    #[arg(long = "kind", value_name = "KIND", required = true)]
    pub kinds: Vec<String>,

    /// Numbers of layers: `4`, `1..8`.
    #[arg(short = 'n', long, value_name = "RANGE")]
    pub layers: String,

    /// List the materials with this composition (layers of each kind, in
    /// the order of --kind: `2,2`).
    #[arg(long, value_name = "S1,S2,…", value_delimiter = ',')]
    pub composition: Option<Vec<u32>>,

    /// How to write the chains.
    #[arg(long, value_name = "SYNTAX", default_value = "rows")]
    pub syntax: String,

    /// Emit JSON.
    #[arg(long)]
    pub json: bool,

    /// With --composition and one `n`: export those materials (`-e cif`,
    /// `poscar`, `xyz`, `sandwich`, `jam`, `stdout`). Heights go by atom
    /// name, so the same element at two heights in two kinds takes two
    /// names (`--kind Janus1H=Mo,S2,Se` and `S2 = "S"` in the cell's
    /// species_map, with its own entry in heights).
    #[command(flatten)]
    pub export: ExportArgs,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Cell {
    Jam,
    Pbo,
}

/// A JAM option whose rows put `+a` in the plane: under the buckled spec
/// of heterostacks, `+a` is above it.
fn planar_signed(spec: &str) -> Option<JamOption> {
    let name = spec.split_once('=').map_or(spec, |(n, _)| n);
    match InstanceId::parse(name) {
        Ok(InstanceId::Jam(o)) if matches!(o, JamOption::PL | JamOption::BPL) => Some(o),
        _ => None,
    }
}

fn kind_row(spec: &str) -> Result<(Cell, Vec<Token>)> {
    if spec.starts_with(['+', '-', '*', '(']) {
        let row = parse_tokens(spec)?;
        let cell = match row.len() {
            3 => Cell::Jam,
            4 => Cell::Pbo,
            r => {
                return Err(format!(
                    "a row of {r} sites is not a JAM (3) or PbO-type (4) row: {spec}"
                )
                .into())
            }
        };
        return Ok((cell, row));
    }
    let (name, atoms) = match spec.split_once('=') {
        Some((n, a)) => (
            n,
            Some(
                a.split(',')
                    .map(|s| s.trim().to_string())
                    .collect::<Vec<_>>(),
            ),
        ),
        None => (spec, None),
    };
    match InstanceId::parse(name)? {
        InstanceId::Jam(o) => Ok((Cell::Jam, o.base_row(atoms.as_deref())?)),
        InstanceId::Pbo(o) => {
            if atoms.is_some() {
                return Err("the PbO-type layers name their species".into());
            }
            Ok((Cell::Pbo, o.base_row()))
        }
        other => Err(format!("{} cannot be a kind of a heterostack yet", other.name()).into()),
    }
}

/// The row system of the kinds.
fn system(kinds: &[String]) -> Result<RowSystem<ColumnarSpec>> {
    let mut cell = None;
    let mut entries = Vec::new();
    for k in kinds {
        let (c, row) = kind_row(k)?;
        if cell.is_some_and(|x| x != c) {
            return Err("every kind must be of the same cell".into());
        }
        cell = Some(c);
        entries.push((k.clone(), vec![row]));
    }
    let spec = match cell.ok_or("no kinds")? {
        Cell::Jam => jam_spec(OptionType::Buckled),
        Cell::Pbo => pbo_spec(),
    };
    Ok(RowSystem::with_kinds(Arc::new(spec), entries)?)
}

#[derive(Serialize)]
struct Term {
    composition: Vec<u32>,
    count: serde_json::Value,
}

#[derive(Serialize)]
struct Material {
    chain: String,
    kinds: Vec<String>,
}

#[derive(Serialize)]
struct LayerCount {
    n: usize,
    total: serde_json::Value,
    polynomial: String,
    terms: Vec<Term>,
    #[serde(skip_serializing_if = "Option::is_none")]
    materials: Option<Vec<Material>>,
}

#[derive(Serialize)]
struct HeteroOutput {
    command: &'static str,
    kinds: Vec<String>,
    spec: String,
    group_order: usize,
    rows_per_kind: Vec<usize>,
    values: Vec<LayerCount>,
    #[serde(skip_serializing_if = "Option::is_none")]
    files: Option<Vec<String>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    output_dir: Option<String>,
    laminar_version: &'static str,
}

/// Writes the materials of one composition (`chains`, rows of `rs`).
/// Returns the files written and their directory.
fn export_materials(
    args: &HeteroArgs,
    cfg: &Config,
    rs: &RowSystem<ColumnarSpec>,
    target: Target,
    composition: &[u32],
    chains: &[RowChain],
    syntax: Syntax,
) -> Result<(Vec<String>, Option<String>)> {
    let name = args.kinds.join(" + ");
    let n: u32 = composition.iter().sum();
    let comp = composition
        .iter()
        .map(|k| k.to_string())
        .collect::<Vec<_>>()
        .join("-");
    let texts = chains
        .iter()
        .map(|c| Ok(rs.decode(c).format(syntax)?))
        .collect::<Result<Vec<String>>>()?;
    match target {
        Target::Stdout => {
            for t in &texts {
                println!("{t}");
            }
            Ok((Vec::new(), None))
        }
        Target::Jam => {
            let dir = args.export.output_dir(cfg, "jam")?;
            let path = dir.join(format!("hetero_n{n}_c{comp}.jam"));
            let mut content = texts.join("\n");
            content.push('\n');
            let file = write_file(&path, &content)?;
            Ok((vec![file], Some(dir.display().to_string())))
        }
        Target::Structure(written) => {
            if let Some(o) = args.kinds.iter().find_map(|k| planar_signed(k)) {
                return Err(format!(
                    "{} puts its atoms `+a` in the plane, but heterostacks use the buckled spec, \
                     where `+a` is above it: write that kind as a base row (`+0*j+0` for one \
                     atom in the plane) to export it",
                    o.name()
                )
                .into());
            }
            let what = written.extension();
            let dir = args.export.output_dir(cfg, what)?;
            let cell = args.export.reference_cell(cfg, what)?;
            let mode = args.export.mode(Mode::Slab);
            let named = Named {
                name: name.clone(),
                description: format!(
                    "heterostack of {} kinds: {}",
                    args.kinds.len(),
                    composition
                        .iter()
                        .zip(&args.kinds)
                        .map(|(k, n)| format!("{k} × {n}"))
                        .collect::<Vec<_>>()
                        .join(", ")
                ),
            };
            let mut files = Vec::with_capacity(chains.len());
            for (i, (c, t)) in chains.iter().zip(&texts).enumerate() {
                let title = format!("{name} n={n} #{i} {t}");
                let s = rows_structure(rs, &named, &cell, c, mode, written, &title)?;
                files.push(write_file(
                    &dir.join(format!("hetero_n{n}_c{comp}_{i:06}.{what}")),
                    &s,
                )?);
            }
            Ok((files, Some(dir.display().to_string())))
        }
    }
}

pub fn run(args: HeteroArgs, cfg: &Config) -> Result<()> {
    if args.kinds.len() < 2 {
        return Err("a heterostack needs at least two --kind".into());
    }
    let rs = system(&args.kinds)?;
    let syntax: Syntax = args.syntax.parse()?;
    if let Some(s) = &args.composition {
        if s.len() != args.kinds.len() {
            return Err(format!(
                "--composition has {} numbers for {} kinds",
                s.len(),
                args.kinds.len()
            )
            .into());
        }
    }
    let rows_per_kind: Vec<usize> = (0..rs.num_kinds())
        .map(|k| {
            (0..rs.q() as u16)
                .filter(|&i| rs.kind(i) as usize == k)
                .count()
        })
        .collect();
    // Only an explicit -e exports: a default format in the config does not
    // turn counting into writing files.
    let target = match &args.export.export {
        Some(_) => args.export.target(cfg, None)?,
        None => None,
    };
    let range = parse_range(&args.layers)?;
    if target.is_some() {
        let ok = args.composition.as_ref().is_some_and(|s| {
            range.start() == range.end() && s.iter().sum::<u32>() as usize == *range.start()
        });
        if !ok {
            return Err(
                "-e exports the materials of one composition: give --composition and one -n, \
                 the sum of the composition"
                    .into(),
            );
        }
    }
    let mut exported = (None, None);
    let mut values = Vec::new();
    for n in range {
        let p = composition_polynomial(&rs, n);
        let terms: Vec<Term> = p
            .terms()
            .map(|(e, c)| Term {
                composition: e.clone(),
                count: json_count(c),
            })
            .collect();
        let materials = match &args.composition {
            Some(s) if s.iter().sum::<u32>() as usize == n => {
                let mut list = Vec::new();
                let chains = materials_with_composition(&rs, n, None, s);
                if let Some(t) = target {
                    let (files, dir) = export_materials(&args, cfg, &rs, t, s, &chains, syntax)?;
                    if !args.json && !files.is_empty() {
                        eprintln!(
                            "[laminar] wrote {} files to {}",
                            files.len(),
                            dir.as_deref().unwrap_or(".")
                        );
                    }
                    exported = (Some(files), dir);
                }
                for c in chains {
                    debug_assert_eq!(&composition(&rs, &c), s);
                    list.push(Material {
                        chain: rs.decode(&c).format(syntax)?,
                        kinds: rs
                            .kind_word(&c)
                            .iter()
                            .map(|&k| rs.kind_names()[k as usize].clone())
                            .collect(),
                    });
                }
                Some(list)
            }
            _ => None,
        };
        values.push(LayerCount {
            n,
            total: json_count(&p.total()),
            polynomial: p.to_string(),
            terms,
            materials,
        });
    }
    let out = HeteroOutput {
        command: "hetero",
        kinds: args.kinds.clone(),
        spec: rs.spec().name().to_string(),
        group_order: rs.group().order(),
        rows_per_kind,
        values,
        files: exported.0,
        output_dir: exported.1,
        laminar_version: env!("CARGO_PKG_VERSION"),
    };
    // -e stdout prints the chains alone.
    if target == Some(Target::Stdout) && !args.json {
        return Ok(());
    }
    if args.json {
        println!("{}", serde_json::to_string_pretty(&out)?);
        return Ok(());
    }
    println!(
        "# heterostacks of {} — spec {}, |G| = {}, rows per kind {:?}",
        out.kinds
            .iter()
            .enumerate()
            .map(|(i, k)| format!("X{i} = {k}"))
            .collect::<Vec<_>>()
            .join(", "),
        out.spec,
        out.group_order,
        out.rows_per_kind
    );
    for v in &out.values {
        println!(
            "n = {:>2}  total {:>10}   N(X) = {}",
            v.n, v.total, v.polynomial
        );
        if let Some(ms) = &v.materials {
            for m in ms {
                println!("    {}   [{}]", m.chain, m.kinds.join(" "));
            }
        }
    }
    Ok(())
}
