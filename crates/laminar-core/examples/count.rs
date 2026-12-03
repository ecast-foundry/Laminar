//! Count the materials of `n` layers of an option, by Burnside and (for
//! small `n`) by canonical augmentation.
//!
//! Usage:
//!   cargo run --release --example count -- <option> <n>
//!   cargo run --release --example count -- PL 8
//!   cargo run --release --example count -- sq:adjB 6
//!   cargo run --release --example count -- cp 10
//!
//! Options: PL, BPL, BU, BBU, OneH, OneT, Janus1H, Janus1T, sq:…, rect:…,
//! pbo:…, cp.

use laminar_core::adjacency::orbits_adj;
use laminar_core::augment::count_by_enumeration;
use laminar_core::counting::orbits;
use laminar_core::InstanceId;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 3 {
        eprintln!("usage: count <option> <n>");
        std::process::exit(1);
    }
    let id = InstanceId::parse(&args[1]).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(1)
    });
    let n: usize = args[2].parse().unwrap_or_else(|_| {
        eprintln!("n must be a natural number");
        std::process::exit(1)
    });
    let inst = id.build(None).expect("a valid instance");
    let rs = &inst.rows;
    let by_burnside = match &inst.rule {
        None => orbits(rs, n),
        Some(rule) => orbits_adj(rs, rule, n),
    };
    println!(
        "{}  q = {}  |G| = {}  n = {n}",
        id.name(),
        rs.q(),
        rs.group().order()
    );
    println!("Burnside:    {by_burnside}");
    if (rs.q() as f64).powi(n as i32) / rs.group().order() as f64 <= 5e7 {
        let t = std::time::Instant::now();
        let e = count_by_enumeration(rs, n, inst.rule.as_ref());
        println!("enumeration: {e}  ({:.2?})", t.elapsed());
    }
}
