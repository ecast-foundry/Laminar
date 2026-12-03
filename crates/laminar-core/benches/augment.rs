//! Enumeration by canonical augmentation.

use criterion::{black_box, criterion_group, criterion_main, BenchmarkId, Criterion};
use laminar_core::augment::count_by_enumeration;
use laminar_core::instances::jam::JamOption;
use std::time::Duration;

fn bench_augment(c: &mut Criterion) {
    let mut group = c.benchmark_group("count_by_enumeration");
    group.sample_size(10);
    group.measurement_time(Duration::from_secs(3));
    for option in [JamOption::PL, JamOption::BU, JamOption::OneH] {
        let rs = option.row_system(None).unwrap();
        for n in [4usize, 6] {
            group.bench_with_input(BenchmarkId::new(format!("{option:?}"), n), &n, |b, &n| {
                b.iter(|| black_box(count_by_enumeration(&rs, n, None)))
            });
        }
    }
    group.finish();
}

criterion_group!(benches, bench_augment);
criterion_main!(benches);
