//! Laminar CLI.

mod chain;
mod common;
mod compare;
mod config;
mod count;
mod group;
mod hetero;
mod materials;
mod modules;
mod orbit;
mod polytypes;
mod sample;

use clap::{Parser, Subcommand};
use std::process::ExitCode;

/// Layered materials as columnar G-sets (built on Strata).
///
/// A material is an orbit of chains: n layers, one row of tokens per layer
/// (`+0*j(+k-k)/*j+0(+k-k)`), or one column per site in JAM's syntax
/// (`+0*j/*j+0/(+k-k)(+k-k)`).
#[derive(Parser)]
#[command(name = "laminar")]
#[command(version = env!("CARGO_PKG_VERSION"))]
#[command(about = "Enumerate, canonicalize, count and export layered stackings (built on Strata)")]
#[command(propagate_version = true)]
struct Cli {
    /// Ignore config files (`./.laminar.conf` and `~/.config/laminar/laminar.conf`).
    #[arg(long, global = true)]
    pub no_config: bool,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// The materials of n layers: one canonical chain each (or their count).
    Materials(materials::MaterialsArgs),
    /// One chain: both syntaxes, canonical form, stabilizer, chirality; export it.
    Chain(chain::ChainArgs),
    /// Every chain of the material of a chain, with the group elements.
    Orbit(orbit::OrbitArgs),
    /// Whether chains are the same material.
    Compare(compare::CompareArgs),
    /// A table of counts for a range of n (materials, chirality, orbit types).
    Count(count::CountArgs),
    /// The group of an option: classes, table of marks, rows.
    Group(group::GroupArgs),
    /// Periodic stackings (polytypes) of period k.
    Polytypes(polytypes::PolytypesArgs),
    /// Heterostacks: several kinds of layer, counted by composition.
    Hetero(hetero::HeteroArgs),
    /// Materials drawn uniformly at random (MCMC), for large n.
    Sample(sample::SampleArgs),
    /// The options, syntaxes and export formats.
    Modules(modules::ModulesArgs),
}

fn main() -> ExitCode {
    // Die quietly when the reader of a pipe goes away (`laminar … | head`),
    // as Unix tools do, instead of panicking on the next print.
    #[cfg(unix)]
    unsafe {
        libc::signal(libc::SIGPIPE, libc::SIG_DFL);
    }
    let cli = Cli::parse();
    let cfg = if cli.no_config {
        config::Config::default()
    } else {
        config::Config::load()
    };
    let result = match cli.command {
        Commands::Materials(args) => materials::run(args, &cfg),
        Commands::Chain(args) => chain::run(args, &cfg),
        Commands::Orbit(args) => orbit::run(args, &cfg),
        Commands::Compare(args) => compare::run(args, &cfg),
        Commands::Count(args) => count::run(args, &cfg),
        Commands::Group(args) => group::run(args, &cfg),
        Commands::Polytypes(args) => polytypes::run(args, &cfg),
        Commands::Hetero(args) => hetero::run(args, &cfg),
        Commands::Sample(args) => sample::run(args, &cfg),
        Commands::Modules(args) => modules::run(args),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("[laminar] error: {e}");
            ExitCode::FAILURE
        }
    }
}
