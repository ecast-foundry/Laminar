//! κ: by brute force over the group vs. the Product and Column theorems.

use criterion::{black_box, criterion_group, criterion_main, BenchmarkId, Criterion};
use laminar_core::canonical::{kappa, kappa_columns};
use laminar_core::instances::jam::JamOption;
use laminar_core::RowChain;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

fn random_chains(q: usize, n: usize, count: usize) -> Vec<RowChain> {
    let mut rng = StdRng::seed_from_u64(0xC0FFEE_u64.wrapping_add(n as u64));
    (0..count)
        .map(|_| (0..n).map(|_| rng.gen_range(0..q) as u16).collect())
        .collect()
}

fn bench_kappa(c: &mut Criterion) {
    let mut group = c.benchmark_group("kappa");
    group.sample_size(20);
    for option in [JamOption::PL, JamOption::BU, JamOption::OneH] {
        let rs = option.row_system(None).unwrap();
        for n in [4usize, 8, 16] {
            let chains = random_chains(rs.q(), n, 50);
            group.bench_with_input(
                BenchmarkId::new("group", format!("{option:?}/n{n}")),
                &chains,
                |b, chains| {
                    b.iter(|| {
                        for c in chains {
                            black_box(kappa(&rs, c));
                        }
                    })
                },
            );
            let decoded: Vec<_> = chains.iter().map(|c| rs.decode(c)).collect();
            group.bench_with_input(
                BenchmarkId::new("columns", format!("{option:?}/n{n}")),
                &decoded,
                |b, chains| {
                    b.iter(|| {
                        for c in chains {
                            black_box(kappa_columns(rs.spec(), c));
                        }
                    })
                },
            );
        }
    }
    group.finish();
}

criterion_group!(benches, bench_kappa);
criterion_main!(benches);
