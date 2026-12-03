//! `hetero`: heterostacks, several kinds of layer counted by composition.

use std::sync::Arc;

use clap::Args;
use serde::Serialize;

use laminar_core::instances::jam::{jam_spec, OptionType};
use laminar_core::instances::pbo::pbo_spec;
use laminar_core::kinds::{composition, composition_polynomial, materials_with_composition};
use laminar_core::token::parse_tokens;
use laminar_core::{ColumnarSpec, InstanceId, RowSystem, Spec, Syntax, Token};

use crate::common::{parse_range, Result};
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
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Cell {
    Jam,
    Pbo,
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
    laminar_version: &'static str,
}

pub fn run(args: HeteroArgs, _cfg: &Config) -> Result<()> {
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
    let mut values = Vec::new();
    for n in parse_range(&args.layers)? {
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
                for c in materials_with_composition(&rs, n, None, s) {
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
        laminar_version: env!("CARGO_PKG_VERSION"),
    };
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
