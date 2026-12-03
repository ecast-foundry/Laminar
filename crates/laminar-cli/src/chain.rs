//! `chain`: one chain: both syntaxes, κ, stabilizer, orbit size,
//! chirality, word; export it (or its canonical form) as a structure.

use std::path::PathBuf;

use clap::Args;
use serde::Serialize;

use laminar_core::canonical::{is_canonical, kappa_with};
use laminar_core::words::{minimal_period, word, word_class};
use laminar_core::{InstanceId, Spec, Syntax};

use crate::common::{
    element_name, metadata, read_chain, stabilizer_info, structure, write_chain, write_file,
    ExportArgs, InstanceArgs, Metadata, Result, StabilizerInfo, Target,
};
use crate::config::Config;
use laminar_io::Mode;

#[derive(Args, Debug)]
pub struct ChainArgs {
    /// The chain.
    #[arg(value_name = "CHAIN")]
    pub chain: String,

    #[command(flatten)]
    pub instance: InstanceArgs,

    /// Export the canonical form κ instead of the chain as given.
    #[arg(long)]
    pub canonical: bool,

    #[command(flatten)]
    pub export: ExportArgs,

    /// Write the export to this file (default: the terminal).
    #[arg(long = "file", value_name = "PATH")]
    pub file: Option<PathBuf>,

    /// Emit JSON to stdout.
    #[arg(long)]
    pub json: bool,
}

#[derive(Serialize)]
struct Writings {
    rows: String,
    columns: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    positions: Option<String>,
}

#[derive(Serialize)]
struct WordInfo {
    word: Vec<u8>,
    class: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    minimal_period: Option<usize>,
}

#[derive(Serialize)]
struct ChainOutput {
    command: &'static str,
    option: String,
    n: usize,
    chain: Writings,
    canonical: Writings,
    is_canonical: bool,
    /// An element g with g · chain = κ.
    to_canonical: String,
    stabilizer: StabilizerInfo,
    #[serde(skip_serializing_if = "Option::is_none")]
    word: Option<WordInfo>,
    metadata: Metadata,
}

fn writings(inst: &laminar_core::Instance, c: &[u16]) -> Result<Writings> {
    Ok(Writings {
        rows: write_chain(inst, c, Syntax::Rows)?,
        columns: write_chain(inst, c, Syntax::Columns)?,
        positions: write_chain(inst, c, Syntax::Positions).ok(),
    })
}

pub fn run(args: ChainArgs, cfg: &Config) -> Result<()> {
    let inst = args.instance.instance(cfg)?;
    let syntax = args.instance.input_syntax(cfg, &inst)?;
    let out_syntax = args.instance.output_syntax(cfg, &inst)?;
    let (chain, c) = read_chain(&inst, &args.chain, syntax)?;
    let (k, g) = kappa_with(&inst.rows, &c);
    let chosen = if args.canonical { &k } else { &c };
    let name = inst.id.name();

    // Export.
    if let Some(target) = args.export.target(cfg, None)? {
        let text = match target {
            Target::Stdout | Target::Jam => {
                format!("{}\n", write_chain(&inst, chosen, out_syntax)?)
            }
            Target::Structure(format) => {
                let cell = args.export.reference_cell(cfg, format.extension())?;
                let mode = args.export.mode(Mode::Slab);
                let title = format!("{name} {}", write_chain(&inst, chosen, Syntax::Rows)?);
                structure(&inst, &cell, chosen, mode, format, &title)?
            }
        };
        match &args.file {
            Some(path) => {
                let f = write_file(path, &text)?;
                eprintln!("[laminar] wrote {f}");
            }
            None => print!("{text}"),
        }
        return Ok(());
    }

    let stab = stabilizer_info(&inst, &c);
    let word_info = match inst.id {
        InstanceId::Jam(o) => word(&chain, o).map(|w| WordInfo {
            class: word_class(&w).to_string(),
            minimal_period: minimal_period(&w),
            word: w,
        }),
        _ => None,
    };
    let out = ChainOutput {
        command: "chain",
        option: name.clone(),
        n: chain.n(),
        chain: writings(&inst, &c)?,
        canonical: writings(&inst, &k)?,
        is_canonical: is_canonical(&inst.rows, &c),
        to_canonical: element_name(&inst, g),
        stabilizer: stab,
        word: word_info,
        metadata: metadata(&inst, out_syntax),
    };
    if args.json {
        println!("{}", serde_json::to_string_pretty(&out)?);
        return Ok(());
    }

    let rs = &inst.rows;
    let header = match inst.id {
        InstanceId::Jam(o) => format!("{name} ({}) {}", o.number(), o.description()),
        other => format!("{name}: {}", other.description()),
    };
    println!("option       {header}");
    println!(
        "spec         {}   |G| = {}   r = {} sites   q = {} rows",
        rs.spec().name(),
        rs.group().order(),
        rs.spec().r(),
        rs.q()
    );
    println!("layers       n = {}", out.n);
    print_writings("chain", &out.chain);
    print_writings("canonical κ", &out.canonical);
    println!(
        "             {}; g = {} maps the chain to κ",
        if out.is_canonical {
            "the chain is canonical"
        } else {
            "the chain is not canonical"
        },
        out.to_canonical
    );
    let s = &out.stabilizer;
    println!(
        "stabilizer   {} (order {}): {{{}}}",
        s.class,
        s.order,
        s.elements.join(", ")
    );
    println!(
        "orbit        {} chains (|G| / |Stab|; list them with `laminar orbit`)",
        s.orbit_size
    );
    println!(
        "chirality    {}",
        if s.achiral {
            "achiral: an element of the stabilizer turns the stack over"
        } else {
            "chiral: the stack turned over is another material"
        }
    );
    if let Some(w) = &out.word {
        let period = w.minimal_period.map_or("not periodic".to_string(), |p| {
            format!("minimal period {p}")
        });
        println!("word         {:?}   class {}   {period}", w.word, w.class);
    }
    Ok(())
}

fn print_writings(label: &str, w: &Writings) {
    println!("{label:<12} rows       {}", w.rows);
    println!("{:<12} columns    {}", "", w.columns);
    if let Some(p) = &w.positions {
        println!("{:<12} positions  {p}", "");
    }
}
