# Benchmarks

## v0.2 (rebuilt on Strata)

**Hardware:** AMD Ryzen 5 4600H, Fedora 44, Rust 1.99.1, release profile.
**Date:** 2026-12-03. **Command:** `cargo bench -p laminar-core`
(Criterion 0.5), with the machine otherwise idle. Each κ measurement
canonicalizes 50 random chains; the times are medians.

### κ: by the group vs by columns

| Option | n | `kappa` (group) | `kappa_columns` | columns / group |
|---|---|---|---|---|
| PL | 4 | 4.30 µs | 212 µs | 49× |
| PL | 8 | 4.48 µs | 360 µs | 80× |
| PL | 16 | 5.33 µs | 631 µs | 118× |
| BU | 4 | 4.02 µs | 200 µs | 50× |
| BU | 8 | 4.33 µs | 329 µs | 76× |
| BU | 16 | 5.08 µs | 614 µs | 121× |
| OneH | 4 | 3.88 µs | 217 µs | 56× |
| OneH | 8 | 4.55 µs | 407 µs | 89× |
| OneH | 16 | 5.42 µs | 730 µs | 135× |

`kappa` works on row indices with the precomputed action table
(`|G|` lookups per layer); `kappa_columns` (Product + Column theorems)
works on decoded tokens and allocates. **`kappa` is the one to use**;
`kappa_columns` stays as the second, independent route of the tests.
Making it fast (indices instead of tokens) is possible but not needed.

### Counting by enumeration (`count_by_enumeration`)

| Option | n = 4 | n = 6 |
|---|---|---|
| PL | 71.5 µs | 173 µs |
| BU | 134 µs | 1.48 ms |
| OneH | 132 µs | 1.44 ms |

The counts themselves come from Burnside and do not enumerate; these
times bound `materials` and `orbit` for small `n`.

---

## v0.1.0-alpha.3 (before the rebuild)

> Measured on v0.1.0, before the rebuild on Strata (`kappa_fast`,
> `augment_to(n, option)` are the v0.1 names; see `spec/CHANGELOG.md`).
> The v0.2 benchmarks are `cargo bench -p laminar-core` (`canon`, `augment`);
> the pymatgen validation is rerun by `experiments/validate_vs_pymatgen.py`.

**Hardware:** AMD Ryzen 5 4600H, Fedora 44, Rust 1.98.1, release profile.
**Date:** 2026-10-28.
**Command:** `cargo bench -p laminar-core` (Criterion 0.5, `html_reports`).

## κ: literal vs fast

| Opción | k | literal | fast | Speedup |
|---|---|---|---|---|
| PL | 4 | 782.66 µs | 168.99 µs | 4.63× |
| PL | 6 | 1301.8 µs | 280.64 µs | 4.64× |
| PL | 8 | 1982.0 µs | 376.20 µs | 5.27× |
| BU | 4 | 907.87 µs | 185.82 µs | 4.89× |
| BU | 6 | 1523.4 µs | 323.51 µs | 4.71× |
| BU | 8 | 2192.7 µs | 429.02 µs | 5.11× |
| OneH | 4 | 1299.5 µs | 273.76 µs | 4.75× |
| OneH | 6 | 2134.7 µs | 410.49 µs | 5.20× |
| OneH | 8 | 3012.3 µs | 599.49 µs | 5.02× |

**Theoretical speedup:** 6× (12 evaluations → 2).
**Measured:** ~4.6–5.3×. The gap is `sort_cols` allocation cost
(`Vec<Token>` × 3). Fase 2+ may narrow it via buffer reuse.

## children vs fiber

| Opción | k | children | fiber | Ratio |
|---|---|---|---|---|
| PL | 4 | 91.9 µs | 803.5 µs | 8.74× |
| PL | 6 | 137.9 µs | 1127.3 µs | 8.18× |
| BU | 4 | 218.6 µs | 1722.7 µs | 7.88× |
| BU | 6 | 288.1 µs | 2452.9 µs | 8.52× |
| OneH | 4 | 291.8 µs | 2312.0 µs | 7.92× |
| OneH | 6 | 378.9 µs | 3190.4 µs | 8.42× |

`fiber` calls `kappa_fast` per child, so the ~8× cost is expected
(κ + hashing + allocation per child).

## augment_to growth

| Opción | n=3 | n=4 | n=4/n=3 |
|---|---|---|---|
| PL | 67.8 µs | 214.0 µs | 3.16× |
| BU | 327.9 µs | 1874.2 µs | 5.71× |
| OneH | 444.7 µs | 2493.6 µs | 5.61× |

Growth is consistent with class counts (PL: 3→10, BU/OneH: 5→120).
PL grows slower because q=3 (vs q=6).

## Notes

- `--quick` mode (`cargo bench -- --quick`) reduces total time to ~30s
  at the cost of precision. Use it during development.
- Full run: ~5 min. Use for `docs/benchmarks.md` (this file).
- Gnuplot not installed → plotters backend. HTML report at
  `target/criterion/report/index.html`.
