# pymatgen external validation

**Date:** 2026-12-17
**Laminar version:** 0.2.0-dev
**pymatgen version:** 2026.10.24
**Script:** `experiments/validate_vs_pymatgen.py`

## What this validates

For each (option, n), every material of `n` layers is exported to CIF as
a slab (`laminar materials -e cif` writes the same files) and checked.
Three checks can fail the run:

1. **Parse.** pymatgen reads every CIF.
2. **Formula.** Every CIF has the composition of `n` layers (Mo₂S₄ for
   MoS₂ with `n = 2`).
3. **Orbit.** Every chain of the orbit of a material gives the same
   structure as its canonical chain, up to an isometry. A group element of
   the spec that the geometry did not realize as an isometry would give
   two different structures for one material, and this check would fail.

The matcher is tight (`ltol = 0.01`, `stol = 0.01`, `angle_tol = 0.5°`):
chains of one orbit give exactly isometric structures. It is also
discriminating, so check 3 is not empty: with the same tolerances it tells
every pair of different materials apart (column "pymatgen groups").

A fourth number is information, not a check: how many groups pymatgen
makes of the materials. Fewer groups than materials would mean two
materials with isometric structures, that is, a symmetry outside the
group of the spec. The count of materials is Strata's theorem; the
structures are one geometric realization of it.

## Results

```
option    n materials orbit chains pymatgen groups  checks 1-3
------------------------------------------------------------------
PL        2         2            9               2  OK
BPL       2         5           36               5  OK
BU        2         5           36               5  OK
BBU       2        16          144              16  OK
OneH      2         5           36               5  OK
OneT      2         5           36               5  OK
Janus1H   2        16          144              16  OK
Janus1T   2        16          144              16  OK
PL        3         4           27               4  OK
BU        3        21          216              21  OK
OneH      3        21          216              21  OK
Janus1H   3       144         1728             144  OK
```

- Checks 1–3 pass in the 12 cases: 260 materials, 2 772 chains of their
  orbits.
- pymatgen joins no materials: as many groups as materials in every case.

## Earlier report (v0.1.0)

The report of 2026-10-28 claimed "no over-counting" with a check that
could not fail (`group_structures` never returns more groups than
structures), and read its merges backwards: BU with `n = 3` gave 21
materials in 10 pymatgen groups, which means that Laminar *did* separate
structures pymatgen found equivalent. The likely cause was the export,
not the count (the counts agree with Strata): v0.1 wrote each open stack
as a periodic crystal whose period was the stack, so stacks equal up to a
cyclic shift of their layers became one crystal; its `c` did not grow
with `n` either, which put atoms on top of each other. Since v0.2 an open stack is written as a slab with vacuum,
and a periodic crystal only for a polytype (`laminar polytypes -e`).

## Known limitations

- `n ≥ 4` is not run here (120 materials for BU, 1 776 for BBU). The
  counts for `n` up to 16 are tested against Strata's export in
  `crates/laminar-core/tests/`.
- pymatgen warns about the `P 1` symmetry and its CIF parser API; the
  script silences those warnings.
