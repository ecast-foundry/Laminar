//! `hetero`: heterostacks, several kinds of layer counted by composition.

use std::sync::Arc;

use clap::Args;
use serde::Serialize;

use laminar_core::adjacency::Adjacency;
use laminar_core::canonical;
use laminar_core::instances::close_packed::{self, cp_spec, hetero_rule};
use laminar_core::instances::jam::{jam_spec, JamOption, OptionType};
use laminar_core::instances::pbo::pbo_spec;
use laminar_core::kinds::{
    composition, composition_polynomial, free_kinds_polynomial, free_kinds_polytype_polynomial,
    materials_with_composition, substrate_polynomial,
};
use laminar_core::periodic::{PeriodGroup, PeriodicSystem};
use laminar_core::poly::Poly;
use laminar_core::token::parse_tokens;
use laminar_core::{Chain, ColumnarSpec, InstanceId, RowChain, RowSystem, Spec, Syntax, Token};
use laminar_io::{Mode, Named};

use crate::common::{parse_range, rows_structure, write_file, ExportArgs, Result, Target};
use crate::config::Config;
use crate::materials::json_count;

#[derive(Args, Debug)]
pub struct HeteroArgs {
    /// A kind of layer, repeated: an option (`OneH`, `Janus1H=Mo,S,Se`,
    /// `pbo:fese`, `cp=Cu`) or a base row (`+0*Mo(+S-S)`). JAM kinds share
    /// the buckled spec of S₃ × ℤ/2 (as Strata's heterostacks); PbO kinds
    /// the group of order 64; close-packed kinds (`cp=Cu`, `cp=Ag`: one
    /// species each) the positions A, B, C, adjacent layers never in the
    /// same position whatever their kinds.
    #[arg(long = "kind", value_name = "KIND", required = true)]
    pub kinds: Vec<String>,

    /// Numbers of layers (`4`, `1..8`); with --polytypes, periods.
    #[arg(short = 'n', long, value_name = "RANGE")]
    pub layers: String,

    /// List the materials with this composition (layers of each kind, in
    /// the order of --kind: `2,2`).
    #[arg(long, value_name = "S1,S2,…", value_delimiter = ',')]
    pub composition: Option<Vec<u32>>,

    /// Close packing: count the polytypes of period `n` (periodic
    /// crystals, Barlow: the stack may be turned over), not open stacks.
    #[arg(long)]
    pub polytypes: bool,

    /// With --polytypes: polar layers (ZnS type), never turned over.
    #[arg(long, requires = "polytypes")]
    pub polar: bool,

    /// Stacks on a substrate (`*Fe+Se*Fe-Se`, `pbo:fese`): pairs
    /// (substrate position, stack) up to the group. The substrate can be
    /// turned over (a monolayer) unless --bulk-substrate.
    #[arg(long, value_name = "ROW", conflicts_with = "polytypes")]
    pub substrate: Option<String>,

    /// With --substrate: a bulk substrate, never turned over (the elements
    /// keeping `z`). A Janus layer then has two kinds, one per polarity.
    #[arg(long, requires = "substrate")]
    pub bulk_substrate: bool,

    /// Examine one heterochain instead of counting: its canonical form,
    /// orbit, stabilizer and chirality (and, with -e, its structure or its
    /// material). Read in --syntax.
    #[arg(long, value_name = "CHAIN", conflicts_with_all = ["composition", "polytypes"])]
    pub chain: Option<String>,

    /// With --chain: the kind of each layer (`0,1,1`, in the order of
    /// --kind), needed only when a row belongs to two kinds.
    #[arg(
        long,
        value_name = "K1,K2,…",
        value_delimiter = ',',
        requires = "chain"
    )]
    pub kind_word: Option<Vec<u16>>,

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
    Cp,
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
        InstanceId::Cp => match atoms.as_deref() {
            Some([a]) => Ok((Cell::Cp, vec![Token::fixed(a), Token::Zero, Token::Zero])),
            _ => Err(
                format!("a close-packed kind names its species, one: `cp=Cu` (got `{spec}`)")
                    .into(),
            ),
        },
        InstanceId::Pbo(o) => {
            if atoms.is_some() {
                return Err("the PbO-type layers name their species".into());
            }
            Ok((Cell::Pbo, o.base_row()))
        }
        other => Err(format!("{} cannot be a kind of a heterostack yet", other.name()).into()),
    }
}

/// The kinds as rows: their row system, the cell and, for close packing,
/// the rule between adjacent layers.
struct Kinds {
    rs: RowSystem<ColumnarSpec>,
    cell: Cell,
    rule: Option<Adjacency>,
    substrate: Option<Substrate>,
}

/// A substrate: its row, and the rows of the kinds under its stabilizer
/// `H` (the pairs up to `G` are the stacks up to `H`:
/// `card_orbits_prod_eq_stabilizer`).
struct Substrate {
    row: Vec<Token>,
    on: RowSystem<ColumnarSpec>,
}

impl Kinds {
    /// The rows the materials are listed in.
    fn listing(&self) -> &RowSystem<ColumnarSpec> {
        self.substrate.as_ref().map_or(&self.rs, |s| &s.on)
    }
}

/// The row system of the kinds (and of the substrate, if any).
fn system(args: &HeteroArgs) -> Result<Kinds> {
    let kinds = &args.kinds;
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
    let cell = cell.ok_or("no kinds")?;
    let mut spec = match cell {
        Cell::Jam => jam_spec(OptionType::Buckled),
        Cell::Pbo => pbo_spec(),
        Cell::Cp => cp_spec(),
    };
    if args.bulk_substrate {
        let full = spec.clone();
        spec = full.restrict(format!("{}/bulk", full.name()), |g| !full.flips(g))?;
    }
    let rs = RowSystem::with_kinds(Arc::new(spec.clone()), entries)?;
    let rule = (cell == Cell::Cp).then(|| hetero_rule(&rs));
    let substrate = match &args.substrate {
        None => None,
        Some(text) => {
            let (c, row) = kind_row(text)?;
            if c != cell || c == Cell::Cp {
                return Err(
                    "the substrate is a JAM or PbO-type row of the cell of the kinds".into(),
                );
            }
            let fixes = |g| spec.act_row(g, &row) == row;
            let h = spec.restrict(format!("{}/on-substrate", spec.name()), fixes)?;
            let names = rs.kind_names().to_vec();
            let rows_of = |i: usize| -> Vec<Vec<Token>> {
                (0..rs.q() as u16)
                    .filter(|&e| rs.kind(e) as usize == i)
                    .map(|e| rs.row(e).to_vec())
                    .collect()
            };
            let on = RowSystem::with_kinds(
                Arc::new(h),
                names
                    .iter()
                    .enumerate()
                    .map(|(i, n)| (n.clone(), rows_of(i)))
                    .collect(),
            )?;
            Some(Substrate { row, on })
        }
    };
    Ok(Kinds {
        rs,
        cell,
        rule,
        substrate,
    })
}

/// The composition polynomial of `n` layers (or of period `n`).
fn polynomial(args: &HeteroArgs, k: &Kinds, n: usize) -> Poly {
    let kinds = k.rs.num_kinds();
    if let Some(sub) = &k.substrate {
        return substrate_polynomial(&k.rs, &sub.row, n);
    }
    if k.cell != Cell::Cp {
        return composition_polynomial(&k.rs, n);
    }
    // Close packing: free kinds on the stacks of one kind (Hetero.lean).
    let stacks = close_packed::positions(None);
    let rule = close_packed::rule(&stacks);
    if args.polytypes {
        let ps = PeriodicSystem::new(&stacks, n, period_group(args));
        free_kinds_polytype_polynomial(&ps, Some(&rule), kinds)
    } else {
        free_kinds_polynomial(&stacks, Some(&rule), n, kinds)
    }
}

fn period_group(args: &HeteroArgs) -> PeriodGroup {
    if args.polar {
        PeriodGroup::Cyclic
    } else {
        PeriodGroup::Dihedral
    }
}

/// The materials (or polytypes) with the composition `s`, sorted.
fn listed(args: &HeteroArgs, k: &Kinds, n: usize, s: &[u32]) -> Vec<RowChain> {
    if args.polytypes {
        let ps = PeriodicSystem::new(&k.rs, n, period_group(args));
        let mut out: Vec<RowChain> = ps
            .polytypes(k.rule.as_ref())
            .into_iter()
            .filter(|c| composition(&k.rs, c) == s)
            .collect();
        out.sort();
        out
    } else {
        materials_with_composition(k.listing(), n, k.rule.as_ref(), s)
    }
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
            planar_kinds_refused(args)?;
            let what = written.extension();
            let dir = args.export.output_dir(cfg, what)?;
            let cell = args.export.reference_cell(cfg, what)?;
            let counted = if args.polytypes {
                Mode::Bulk
            } else {
                Mode::Slab
            };
            let mode = args.export.mode(counted);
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

#[derive(Serialize)]
struct Examined {
    command: &'static str,
    kinds: Vec<String>,
    chain: String,
    kind_word: Vec<String>,
    composition: Vec<u32>,
    canonical: String,
    is_canonical: bool,
    orbit_size: usize,
    stabilizer: Vec<String>,
    achiral: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    file: Option<String>,
    laminar_version: &'static str,
}

/// `--chain`: one heterochain, read with the kinds.
fn examine(args: &HeteroArgs, cfg: &Config, k: &Kinds, text: &str, syntax: Syntax) -> Result<()> {
    let rs = k.listing();
    let chain = Chain::parse(text, rs.spec().r(), syntax, close_packed::DEFAULT_ATOM)?;
    let c = rs.encode(&chain, args.kind_word.as_deref())?;
    if let Some(rule) = &k.rule {
        if !rule.accepts(&c) {
            return Err(format!("two adjacent layers break the rule '{}'", rule.name()).into());
        }
    }
    let kappa = canonical::kappa(rs, &c);
    let stab = canonical::stabilizer(rs, &c).elements();
    let names = rs.kind_names();
    let n = c.len();
    let mut out = Examined {
        command: "hetero",
        kinds: args.kinds.clone(),
        chain: rs.decode(&c).format(syntax)?,
        kind_word: rs
            .kind_word(&c)
            .iter()
            .map(|&i| names[i as usize].clone())
            .collect(),
        composition: composition(rs, &c),
        canonical: rs.decode(&kappa).format(syntax)?,
        is_canonical: kappa == c,
        orbit_size: rs.group().order() / stab.len(),
        stabilizer: stab
            .iter()
            .map(|&g| rs.group().label(g).to_string())
            .collect(),
        achiral: stab.iter().any(|&g| rs.flips(g)),
        file: None,
        laminar_version: env!("CARGO_PKG_VERSION"),
    };
    // -e: the structure of this chain, or its material (.sandwich).
    let target = match &args.export.export {
        Some(_) => args.export.target(cfg, None)?,
        None => None,
    };
    if target.is_some() && k.substrate.is_some() {
        return Err("-e with --substrate: the substrate is not a layer of the chain".into());
    }
    if let Some(Target::Structure(written)) = target {
        planar_kinds_refused(args)?;
        let what = written.extension();
        let cell = args.export.reference_cell(cfg, what)?;
        let named = Named {
            name: args.kinds.join(" + "),
            description: format!("heterostack of {} kinds", args.kinds.len()),
        };
        let title = format!("{} n={n} {}", named.name, out.chain);
        let s = rows_structure(
            rs,
            &named,
            &cell,
            &c,
            args.export.mode(Mode::Slab),
            written,
            &title,
        )?;
        match &args.export.output {
            Some(_) => {
                let dir = args.export.output_dir(cfg, what)?;
                out.file = Some(write_file(
                    &dir.join(format!("hetero_chain_n{n}.{what}")),
                    &s,
                )?);
            }
            None => {
                print!("{s}");
                return Ok(());
            }
        }
    } else if target.is_some() {
        return Err("with --chain, -e writes a structure: cif, poscar, xyz or sandwich".into());
    }
    if args.json {
        println!("{}", serde_json::to_string_pretty(&out)?);
        return Ok(());
    }
    println!("chain        {}", out.chain);
    println!("kinds        {}", out.kind_word.join(" "));
    println!("composition  {:?}", out.composition);
    println!(
        "canonical    {}{}",
        out.canonical,
        if out.is_canonical {
            "  (this chain)"
        } else {
            ""
        }
    );
    println!(
        "orbit        {} chains; stabilizer {{{}}}; {}",
        out.orbit_size,
        out.stabilizer.join(", "),
        if out.achiral { "achiral" } else { "chiral" }
    );
    if let Some(f) = &out.file {
        eprintln!("[laminar] wrote {f}");
    }
    Ok(())
}

/// PL and BPL kinds cannot be written as structures (see [`planar_signed`]).
fn planar_kinds_refused(args: &HeteroArgs) -> Result<()> {
    if let Some(o) = args.kinds.iter().find_map(|k| planar_signed(k)) {
        return Err(format!(
            "{} puts its atoms `+a` in the plane, but heterostacks use the buckled spec, \
             where `+a` is above it: write that kind as a base row (`+0*j+0` for one \
             atom in the plane) to export it",
            o.name()
        )
        .into());
    }
    Ok(())
}

pub fn run(args: HeteroArgs, cfg: &Config) -> Result<()> {
    if args.kinds.len() < 2 {
        return Err("a heterostack needs at least two --kind".into());
    }
    let k = system(&args)?;
    if args.polytypes && k.cell != Cell::Cp {
        return Err("--polytypes counts close-packed heterostacks (`--kind cp=Cu`)".into());
    }
    let rs = &k.rs;
    let syntax: Syntax = args.syntax.parse()?;
    if let Some(text) = &args.chain {
        return examine(&args, cfg, &k, text, syntax);
    }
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
    if target.is_some() && args.substrate.is_some() {
        return Err(
            "-e with --substrate: the substrate is not a layer of the chains; export the \
             stack with the substrate written as one more kind"
                .into(),
        );
    }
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
        if args.polytypes && n == 0 {
            return Err("a period has at least one layer".into());
        }
        let p = polynomial(&args, &k, n);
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
                let chains = listed(&args, &k, n, s);
                if let Some(t) = target {
                    let (files, dir) =
                        export_materials(&args, cfg, k.listing(), t, s, &chains, syntax)?;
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
                    debug_assert_eq!(&composition(k.listing(), &c), s);
                    list.push(Material {
                        chain: k.listing().decode(&c).format(syntax)?,
                        kinds: k
                            .listing()
                            .kind_word(&c)
                            .iter()
                            .map(|&i| rs.kind_names()[i as usize].clone())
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
