//! `orbit`: every chain of the material of a chain, with the elements of
//! the group that produce it.

use clap::Args;
use serde::Serialize;

use laminar_core::canonical::orbit;

use crate::common::{
    element_name, file_stem, metadata, read_chain, stabilizer_info, structure, write_chain,
    write_file, ExportArgs, InstanceArgs, Metadata, Result, StabilizerInfo, Target, Written,
};
use crate::config::Config;
use laminar_io::Mode;

#[derive(Args, Debug)]
pub struct OrbitArgs {
    /// A chain of the material.
    #[arg(value_name = "CHAIN")]
    pub chain: String,

    #[command(flatten)]
    pub instance: InstanceArgs,

    #[command(flatten)]
    pub export: ExportArgs,

    /// Print the chains only, without the group elements.
    #[arg(long)]
    pub chains_only: bool,

    /// Emit JSON to stdout.
    #[arg(long)]
    pub json: bool,
}

#[derive(Serialize)]
struct Member {
    chain: String,
    /// The elements g with g · (given chain) = this chain: a left coset of
    /// the stabilizer.
    elements: Vec<String>,
    canonical: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    file: Option<String>,
}

#[derive(Serialize)]
struct OrbitOutput {
    command: &'static str,
    option: String,
    n: usize,
    chain: String,
    size: usize,
    stabilizer: StabilizerInfo,
    members: Vec<Member>,
    metadata: Metadata,
}

pub fn run(args: OrbitArgs, cfg: &Config) -> Result<()> {
    let inst = args.instance.instance(cfg)?;
    let syntax = args.instance.input_syntax(cfg, &inst)?;
    let out_syntax = args.instance.output_syntax(cfg, &inst)?;
    let (chain, c) = read_chain(&inst, &args.chain, syntax)?;
    let members = orbit(&inst.rows, &c);
    let name = inst.id.name();
    let target = args
        .export
        .target(cfg, Some(Target::Stdout))?
        .expect("a default");

    let mut out_members = Vec::with_capacity(members.len());
    for (i, m) in members.iter().enumerate() {
        out_members.push(Member {
            chain: write_chain(&inst, &m.chain, out_syntax)?,
            elements: m.elements.iter().map(|&g| element_name(&inst, g)).collect(),
            canonical: i == 0,
            file: None,
        });
    }

    match target {
        Target::Stdout => {}
        Target::Jam => {
            let dir = args.export.output_dir(cfg, "jam")?;
            let path = dir.join(format!("orbit_{}_n{}.jam", file_stem(&name), chain.n()));
            let text: String = out_members
                .iter()
                .map(|m| format!("{}\n", m.chain))
                .collect();
            let f = write_file(&path, &text)?;
            if !args.json {
                eprintln!("[laminar] wrote {f}");
            }
            if !args.json {
                return Ok(());
            }
        }
        Target::Structure(format) => {
            let what = format.extension();
            let dir = args.export.output_dir(cfg, what)?;
            let cell = args.export.reference_cell(cfg, what)?;
            let mode = args.export.mode(Mode::Slab);
            // One `.sandwich` file holds the whole orbit.
            if format == Written::Sandwich {
                let title = format!(
                    "{name} {}",
                    write_chain(&inst, &c, laminar_core::Syntax::Rows)?
                );
                let s = structure(&inst, &cell, &c, mode, format, &title)?;
                let f = write_file(
                    &dir.join(format!(
                        "orbit_{}_n{}.sandwich",
                        file_stem(&name),
                        chain.n()
                    )),
                    &s,
                )?;
                if !args.json {
                    eprintln!("[laminar] wrote {f}");
                    return Ok(());
                }
            } else {
                for (i, (m, om)) in members.iter().zip(out_members.iter_mut()).enumerate() {
                    let title = format!(
                        "{name} orbit member {i} {}",
                        write_chain(&inst, &m.chain, laminar_core::Syntax::Rows)?
                    );
                    let s = structure(&inst, &cell, &m.chain, mode, format, &title)?;
                    om.file = Some(write_file(&dir.join(format!("member_{i:04}.{what}")), &s)?);
                }
            }
            if !args.json && format != Written::Sandwich {
                eprintln!(
                    "[laminar] wrote {} {what} files to {}",
                    members.len(),
                    dir.display()
                );
                return Ok(());
            }
        }
    }

    let out = OrbitOutput {
        command: "orbit",
        option: name.clone(),
        n: chain.n(),
        chain: write_chain(&inst, &c, out_syntax)?,
        size: members.len(),
        stabilizer: stabilizer_info(&inst, &c),
        members: out_members,
        metadata: metadata(&inst, out_syntax),
    };
    if args.json {
        println!("{}", serde_json::to_string_pretty(&out)?);
    } else if args.chains_only {
        for m in &out.members {
            println!("{}", m.chain);
        }
    } else {
        let s = &out.stabilizer;
        println!(
            "# orbit of {} ({name}, n = {}): {} chains = |G| {} / |Stab| {} ({})",
            out.chain,
            out.n,
            out.size,
            inst.rows.group().order(),
            s.order,
            s.class
        );
        println!("# chain\tg such that g · chain₀ = chain   (κ is marked *)");
        let width = out
            .members
            .iter()
            .map(|m| m.chain.chars().count())
            .max()
            .unwrap_or(0);
        for m in &out.members {
            let mark = if m.canonical { "*" } else { " " };
            println!("{mark} {:<width$}  {}", m.chain, m.elements.join(", "));
        }
    }
    Ok(())
}
