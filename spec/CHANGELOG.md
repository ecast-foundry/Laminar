# Changelog

All notable changes to Laminar are documented here.

The strict semver policy of `README.md` applies from `0.2.0-beta.1`
onwards.
During alpha, public-type changes bump the alpha tag (e.g.,
`0.1.0-alpha.1` → `0.1.0-alpha.2`) and are recorded here with a
`**BREAKING**` marker.

---

## v0.2.0 (unreleased, `0.2.0-dev`) — Rebuilt on Strata

**BREAKING (whole API):** Laminar is rebuilt on **Strata** (Lean 4), the
certified reference for its concepts and numbers (`docs/strata.md`). The
core is no longer JAM-specific: a material is an orbit of chains of rows
over an alphabet of tokens, under one finite group acting on the sites,
the tokens and the layers (a *columnar G-set*). JAM is one instance among
five cells. No compatibility aliases are kept.

**Not tied to any paper.** The comparison against the tables of the JAM
papers (`experiments/parity_canonjam.py`) is removed: the papers are being
rewritten, and Laminar's reference is Strata (`strata-jam.json`).

**Removed: word classes.** The module `words` (`WordClass`: `PP`, `Pp`,
`pP`, `Ap`), the `word` block of `laminar chain` and the Python
`Chain.word`, `.word_class`, `.word_period` are gone until Strata
formalizes the word classes; they came from an article, not from a result
of Strata. Canonical augmentation (`augment`) stays: its counts are tested
against Strata, and its proof is pending in Strata.

### Renames (Strata's `docs/NOTATION.md`)

| v0.1 | v0.2 |
|---|---|
| `JamChain` | `Chain<S>` (rows and columns; `S = ColumnarSpec`) |
| `JamOption` (core type) | `instances::jam::JamOption`, a selector that builds the spec and its `RowSystem` |
| `all_rows(option)` | `RowSystem::generated(spec, base_rows)` |
| `Perm3`, `GroupElement`, `Group` | `FiniteGroup` + `Spec::site_act`, `token_act`, `layer_act` |
| `kappa_literal`, `kappa_fast` | `canonical::kappa` (group), `canonical::kappa_columns` (Product + Column theorems) |
| `children::augment_to(n, option)` | `augment::augment_to(&rows, n, rule)` |
| `Stabilizer` (by size) | the class `U1…U10` of the stabilizer (`subgroups::class_of`) |
| `Cell` (`PP`, `Pp`, `pP`, `Ap`) | `words::WordClass` ("cell" is the lateral cell) |
| `Token::{Empty, Up, Down, Fixed, Buckled}` | `Token::{Zero, Pos, Neg, Fixed, Pair}` (`+0`, `+a`, `-a`, `*a`, `(+a-b)`) |
| `k` (number of layers) | `n`; `k` is the period of a periodic stack |
| `cells::period` | `words::minimal_period` |
| "symmetry module", `StackingMode` | `Spec` |

**Changed order of tokens.** Chains are compared as in Strata
(`chainLexLe`): tokens by `+0 < +a < -a < *a < (+a-b)`, then by atoms.
Canonical representatives therefore differ from v0.1 (the orbits and
counts do not).

**Fixed.** `(-k+l)` was read as two atoms `-k`, `+l`; a pair may now be
written in either order and is stored as `(+a-b)`.

### New

- **Core (`laminar-core`)**: finite groups from a multiplication, classes
  of subgroups and the table of marks; `ColumnarSpec` and flip specs;
  `RowSystem` (generated rows, kinds); κ, orbit, stabilizer; enumeration
  by canonical augmentation (parallel); exact counting (`BigUint`) by
  profiles: Burnside, fixed points by class, marks, orbit types, achiral
  materials and chiral pairs; adjacency rules counted by walks; periodic
  chains (polytypes, Barlow `D_k ×_ε G` and polar `C_k × G⁺`);
  heterostacks counted by composition polynomials.
- **Instances**: JAM (8 options), square (`sq:adjP`, …), rectangle
  (`rect:longP`, …), PbO type (`pbo:fese`, `pbo:janus`, `pbo:fete`),
  close packing (`cp`).
- **Syntaxes**: rows (Laminar: `+0*j(+k-k)/*j+0(+k-k)`), columns (JAM:
  `+0*j/*j+0/(+k-k)(+k-k)`), positions (close packing: `ABAC`).
- **CLI**: `chain` (one chain: both syntaxes, κ, stabilizer, chirality,
  export), `orbit` (every chain of the material, with the group elements),
  `count`, `group`, `polytypes`, `hetero`; `--option` takes every instance,
  `--atoms Mo,S` names the atoms, `--syntax/--to` choose the syntax;
  exact counts at any `n`.
- **IO**: square and rectangular lattices; POSCAR and extended XYZ besides
  CIF; planar specs place `+a` in the plane; element-like atom names need
  no species map.
- **Python**: `Instance`, `Chain` (with `orbit()`, `stabilizer()`,
  `export()`), exact Python ints for counts.

### `materials` (was `sandwich`) and the `.sandwich` format

- **BREAKING.** The command `laminar sandwich` is now `laminar materials`,
  and Python's `laminar.sandwich(...)` is `laminar.materials(...)`, as
  `Instance.materials(n)` already was. A material is a stack up to
  symmetry (Strata's `NOTATION.md`). The name *Sandwich* is kept for the
  viewer.
- **`.sandwich`** (`docs/sandwich-format.md`) is a JSON file with one
  material, its group and its orbit:
  - the elements, classes and product of the group;
  - the rigid motion of each element, as fractional and Cartesian affine
    maps named by Hermann–Mauguin symbol (`laminar_io::isometries`);
  - the cell;
  - every chain of the orbit, with its atoms (layer, site, token).

  It is written by `-e sandwich` in `chain`, `orbit` (one file for the
  orbit) and `materials` (one per material), and by
  `Chain.to_sandwich(cell, mode)` in Python.
- **The promise.** Each motion carries the atoms of the given chain onto
  those of its image, for every instance, as a slab and as bulk
  (`laminar-io/tests/sandwich.rs`).
- **Sandwich, the viewer** (`viewer/`, a prototype): a static page with
  Three.js. It shows a `.sandwich` file and animates the motion of each
  element of the group, carrying the chain onto `g · c`. It also shows the
  orbit and the stabilizer, shows layers that travel with flips, assembles
  them one by one, and exports PNG and WebM. Its motion paths are tested
  with Node (`viewer/test`).
  Mirrors are shown as rigid layers sliding in their planes. The interface
  is in Spanish and English. There are 25 examples
  (`viewer/examples/make.sh`).
  Motions end near where the structure was first drawn, so it never
  drifts out of its cell. A second material can be drawn beside the
  first: the viewer says whether the two are identical, equivalent (by
  which element) or inequivalent. Labels (layer letters, element symbols)
  and ambient occlusion are available.
- **`.sandwich`: `cell.sites`**, the fractional in-plane position of each
  site (column), empty ones included; tested against the atoms and against
  `site_act` (`tests/sandwich.rs`). Older files still load.
- **Sandwich: figures.** Supersampled rendering (no grain in the ambient
  occlusion, no steps on edges) and a transparent canvas. PNG export at
  ×2–×6, transparent and cropped to the structure by its alpha. The
  columns (an axis per site, numbered, rings from above). Views along
  `a`, `b`, `c` are orthographic, with the cell drawn as the polygon of
  the projection; a slab's cell has the height of its stack.

### Close-packed heterostacks, orbit types with a rule, substrates

Strata: `Framework/AdjacencyKinds.lean`, `Instances/ClosePacked/Hetero.lean`,
`Framework/KindsSubstrate.lean`, `Instances/PbO/SubstrateStacks.lean`.

- **Close-packed heterostacks.** `hetero --kind cp=Cu --kind cp=Ag` counts
  them by composition, open stacks and (`--polytypes`, `--polar`)
  polytypes. Kinds decorate the stack freely, so Burnside factorises:
  `|G| N = Σ_g |Fix(g)| ∏_cycles p_|O|` (`kinds::free_kinds_polynomial`,
  `free_kinds_polytype_polynomial`, `power_sum`).
  `close_packed::hetero_positions` and `hetero_rule` compare positions,
  not rows: `*Cu` on `*Ag` in the same position is not allowed. Tested
  against `cpHetero_open` and against enumeration (`tests/hetero_cp.rs`).
- **Orbit types with a rule.** `count --types -o cp` works. The marks are
  counted by walks (`adjacency::mark_adj`, `counting::orbit_types_adj`)
  and checked against the stabilizers of the enumerated stacks.
- **Substrates.** `kinds::substrate_polynomial` counts pairs (substrate
  position, stack) by composition: `|G| N = Σ_g s(g) term(g)`.
  `ColumnarSpec::restrict` gives the group of a substrate that cannot be
  turned over (`G⁺`). Tested against `subFeTePoly` and `bulkPoly`
  (`tests/substrate.rs`).
- **`hetero --chain`** reads one heterochain with its kinds
  (`--kind-word` when a row belongs to two kinds). It gives the canonical
  form, the orbit, the stabilizer and the chirality, and with `-e` its
  structure or its `.sandwich`.

### Sampling (`laminar-markov`, `laminar sample`)

- **BREAKING (`laminar-markov`).** The skeleton `sample(n, steps, seed)`
  becomes the MCMC of `spec/mcmc_design.md`: `sample(rs, rule, &config)`,
  `MarkovChain`, `SampleConfig`, `SampleResult`, `SampleError`. The
  target is `π ∝ |Stab|`, with mutation, swap and independent proposals,
  and it works with an adjacency rule. The samples are uniform over the
  materials. `tests/uniform.rs` checks the frequencies; it fails without
  the Metropolis–Hastings correction.
- `laminar sample -o OPT -n N [--steps --burn-in --thin --eps --seed
  --chains --diagnostics --histogram --json]`.
- **Diagnostics** (`laminar_markov::diagnostics`, §8 of the design):
  - several chains (`SampleConfig::chains`, CLI `--chains`, default 4)
    run in parallel from independent random starts; chain 0 keeps the
    seed, so one chain gives the samples it gave before;
  - split R̂ and ESS over all chains (Vehtari et al. 2021, without rank
    normalization; Geyer's initial positive and monotone sequence) for
    observables invariant under `G`: `|Stab|`, the orbit type, the rows by
    row orbit, rows equal at distance 1 and 2 (the `h` fraction in close
    packing);
  - **orbit types against the exact counts:** sampling is uniform, so the
    fraction of draws of type `Uᵢ` must be `aᵢ / N(n)`
    (`counting::orbit_types`, Strata's values). Each type gets `z` and a
    two-sided p-value (Poisson for rare types). Exact for every `n`,
    without enumerating; a sampler uniform over chains instead of
    materials fails it (`tests/diagnostics.rs`, against `strata-jam.json`
    for PL n = 10, 1H n = 8, close packing n = 12);
  - warnings (R̂ > 1.01, ESS < 100 per chain, p < 1e-4, every observable
    constant, acceptance < 1%) are printed on every run; the report with
    `--diagnostics` (stderr, or in the JSON).
- **Changed:** `--steps` is per chain, and its default is 100 000 (with
  `--thin 100`, 1000 draws per chain, 4000 samples): at 100 draws per
  chain the ESS sat at the threshold. About 0.1 s for n = 12–24.

### Benchmarks v0.2

`docs/benchmarks.md`: `kappa` (by the group, on indices) is 50–135×
faster than `kappa_columns` (on tokens). The latter stays as the
independent route of the tests.

### Python bindings on PyO3 0.30

- PyO3 0.22 → 0.30: Python 3.14 is supported without
  `PYO3_USE_ABI3_FORWARD_COMPATIBILITY`.
- `Chain.word` stays a list of ints (PyO3 now turns a `Vec<u8>` into
  `bytes`).

### `hetero -e`: heterostacks as structures

- `laminar hetero … --composition S -n N -e FORMAT` writes the materials
  of one composition: `cif`, `poscar`, `xyz`, `sandwich` (one file per
  material), `jam` or `stdout`.
- Heights go by atom name. The same element at two heights in two kinds
  takes two names, e.g. `--kind Janus1H=W,S2,Se` with `S2 = "S"` in
  `species_map` and `S2` in `heights`.
- `PL` and `BPL` kinds are refused. Their `+a` lies in the plane, but
  heterostacks count with the buckled spec, where `+a` is above it.
- `.sandwich` gains an optional `instance.kinds`. `laminar_io` gains
  `rows_to_sandwich`, which takes any rows with a name (`Named`), not only
  an instance.

### PbO type with Fe displaced in the plane

Strata: `Instances/PbO/Displacements.lean`, `Lateral.lean` and
`Chirality.lean`.

- **Alphabet.** `Token::Shift(a, d)`, written `*a@d`, is an atom in the
  plane displaced along `d ∈ {+x, +y, −x, −y}` ([`Dir`]); `*Fe@+x` is Fe
  displaced along `+x`. The vertical reflection fixes it. `TokenMap::Turn`
  turns the directions by the in-plane part of an element.
- **Spec.** `pbo_lateral_spec()` (`pbo/lateral`, Strata's `lSpec`): the
  scaffold group of order 64 now acts on the atoms with its whole point
  group, so `C₂z` fixes the sites and moves `*Fe@+x` to `*Fe@-x`
  (`c2z_moves`).
- **Instances.** `pbo:polar` (`*Fe@+x+Se*Fe@+x-Se`) and `pbo:antipolar`
  (`*Fe@+x+Se*Fe@-x-Se`), with `q = 16`. They are different orbits with the
  same counts (`orbits_polar`, `orbits_antipolar_eq`): 11, 88, 1232
  materials for `n = 2, 3, 4`.
- **Heterostacks.** A PbO heterostack with a displaced kind is read in the
  displacement cell, where vertical layers count alike
  (`card_orbits_vertRows`).
- **Export.** `shift` in the reference cell is the displacement in Å along
  the lattice axes. V10 requires `shift > 0` and a square or rectangular
  lattice. In-plane coordinates are written inside the cell.
- **Validation.** Laminar is checked against Strata in three ways:
  - the `pbo/lateral` spec element by element (31 tokens);
  - `pbo:polar` and `pbo:antipolar` against the `cells` block: profile,
    orbits, achiral counts (`achiral_polar`, `achiral_antipolar`) and
    chiral pairs for `n = 2..16`;
  - the geometry test, with displaced atoms.

  The test JSON is read with exact numbers (`arbitrary_precision`),
  because `64 · N` passes `u64` at `n = 16`.

### Structures: slab or bulk (BREAKING for reference cells)

The exported structure follows the object Strata counts:

- **Slab.** An open stack (`chain`, `orbit`, `sandwich`) is written with
  its `n` layers and `vacuum` (default 15 Å) between periodic images.
- **Bulk.** A polytype (`polytypes`, which now exports with `-e`) is a
  periodic crystal: one period per cell, layer `k − 1` followed by layer
  `0`.
- **Overrides.** `--slab` and `--bulk` change the mode, with a warning.
  In Python, use `export(cell, format, mode="slab"|"bulk")`.

v0.1 wrote every stack as bulk. That is a different object: it adds an
interface between the last layer and the first, and different stacks give
the same crystal.

**The reference cell gives `d`, not `c`.** `d` is the distance between the
planes of adjacent layers, a constant of the material. The cell length is
computed: the extent of the atoms plus `vacuum` for a slab, `Σ d = n·d`
for bulk. A TOML can give `c` with `layers` of a known polytype
(`d = c / layers`). `c` alone is rejected, since it used to mean the whole
stack. Unknown fields are rejected. In Python, every argument after `a` is
keyword-only.

The spacing is a `Spacing` value, `between(below, above)`. Today it is
uniform. A spacing by pair of layers (registry, kinds of layer) must not
change under the group: `d(g·w, g·w′) = d(w, w′)`, or
`d(g·w′, g·w) = d(w, w′)` for an element that flips the stack.

**Heights are mirror images.**

- **V7:** `z_down = −z_up` is required, because turning the stack over
  (`z ↦ −z`) is a symmetry of every spec. V7 replaces V2a.
- **`heights`:** an atom with its own height `h` goes in `heights` and sits
  at `±h`. Janus MoSSe uses this: `examples/MoSSe_Janus1H.toml`.
- **V8:** each value in `heights` must be `> 0`.
- **V9:** `d > 0` and `vacuum ≥ 0`.
- **V11:** `a > 0`, and `b > 0` for a rectangular lattice. A cell with
  `a = 0` used to be accepted and wrote every atom of a layer at one point.

**Writers.** Each file says what it is: a CIF comment
(`# slab of 4 layers, vacuum 15.00 Å`), the POSCAR title, and in extended
XYZ `mode=` plus `pbc="T T F"` for a slab.

### Validation

- Every number of Strata's export (`tests/data/strata-jam.json`): the
  classes and table of marks of `S₃ × ℤ/2`; for the 8 options and
  `n = 2..16`: materials, Burnside sums, fixed points by class, marks,
  orbit types, achiral counts, chiral pairs (by counting for every `n`,
  by enumeration for small `n`, fixed points by brute force element by
  element); heterostacks `n = 1..16`; close-packed stacks `n = 1..16`
  and polytypes `k = 1..16`.
- Square, rectangle and PbO type (FeSe, FeTe, Janus): against the `cells`
  block of `strata-jam.json` (spec, base row, `q`, group order, profile
  over the group, orbit counts, achiral orbits and chiral pairs
  `n = 2..16`); FeTe also against the all-marked coefficients of
  `FeSe/FeTe`; relations proved in Strata (equal profiles,
  `card_orbits_vertical`) and Burnside = enumeration.
- The seven specs (`jam`, `sq`, `rect` planar and buckled, `pbo/vertical`)
  against the `specs` block, element by element: product, action on the
  sites, on every token, and the flip (`tests/specs.rs`).
- The geometry realizes the action (`laminar-io/tests/geometry.rs`): for
  every instance and every element `g`, the export of `g · c` is the image
  of the export of `c` under an isometry (a point operation of the
  lattice, found by search, a translation, and `z ↦ 1 − z` when `g` flips
  the stack), as a slab and as bulk. Heights that are not mirror images
  break it, so V7 rejects them. Janus layers with their own heights pass.
- 110 Rust tests + 27 Python tests; parity with the published tables
  37/37; pymatgen validation 12/12.

---

## v0.1.0 — 2026-11-08 — First functional release (AGPL-3.0-or-later)

**BREAKING (license):** Laminar is now licensed under the GNU Affero
General Public License version 3 or later (`AGPL-3.0-or-later`),
replacing the previous MIT OR Apache-2.0 dual license. The change is
not retroactive: `v0.1.0-alpha.5` and earlier releases remain under
their original licenses (already published). This release replaces
the deleted `v0.1.0-alpha.5` snapshot with the current functional
state under AGPL.

**Summary:** the full core is implemented and validated:
- Parser for all 8 JAM options (PL, BPL, BU, BBU, OneH, OneT, Janus1H, Janus1T).
- O(k) canonicalization (constant 2, fast path).
- Canonical augmentation (isomorph-free, one representative per orbit).
- Structural cell classification (four cells, word-based).
- ReferenceCell + CIF export.
- CLI (`sandwich`, `compare`, `modules`) with config loading.
- Python bindings (PyO3).
- 138 tests (121 Rust + 17 Python), 0 failures.
- Parity vs published tables: 37/37.
- pymatgen external validation: 12/12 cases, no over-counting.

**Open:** MCMC sampler (`laminar-markov` spec in `spec/mcmc_design.md`,
implementation in progress), `sample` CLI, DFT case study.

---

## v0.1.0-alpha.5 — 2026-10-28 — CLI + Python + validation

CLI (`sandwich`, `compare`, `modules`), config loading, Python bindings,
and external validation against pymatgen. Fase 1B is complete at
`v0.1.0-alpha.4` (see below).

**Highlights:**
- 121 Rust tests + 17 Python tests = 138 total.
- Parity vs Papers 1 and 3: 37/37 counts.
- pymatgen external validation: 12/12 cases, no over-counting.
- 8/8 JAM options, CLI + Python bindings.

## v0.1.0-alpha.5 — in development (Fase 2)

### Fase 5 — pymatgen external validation

**Added**
- `experiments/validate_vs_pymatgen.py`: for each (option, n), generate
  canonical chains, export to CIF, parse with pymatgen, verify
  stoichiometry, and group with `StructureMatcher`.
- `docs/pymatgen_validation.md`: methodology + results.

**Validated**
- 12/12 cases (all 8 options at n=2; PL/BU/OneH/Janus1H at n=3).
- Parseability: 100%.
- Stoichiometry: 100%.
- No over-counting: `pymatgen groups <= Laminar classes` in every case.

**Open**
- **D9:** CIF lacks `_symmetry_equiv_pos_as_xyz`. pymatgen warns but
  parses correctly. Fix: add `_symmetry_equiv_pos_as_xyz` loop with
  `x, y, z` for `P 1`. Deferred to v0.2.0 (cosmetic; no test breakage).

### Fase 4 — Python bindings (PyO3 + maturin)

### Fase 4 — Python bindings (PyO3 + maturin)

**Added**
- `crates/laminar-py/` activated in workspace, feature `python` gated.
- `src/bindings.rs`: `PyJamChain`, `PyReferenceCell`, `sandwich()`,
  `compare()`, `modules()`, `version()`.
- `pyproject.toml` for `maturin develop`.
- `python/tests/test_laminar.py`: 17 tests (version, modules, sandwich,
  compare, JamChain, ReferenceCell, to_cif).
- `examples/python_quickstart.py`.
- `README.md`: usage + API reference.

**Notes**
- PyO3 0.22 uses the `Bound<'py, T>` API: `import_bound`, `PyDict::new_bound`.
- Python 3.14 requires `PYO3_USE_ABI3_FORWARD_COMPATIBILITY=1` with PyO3 0.22
  (max supported is 3.13). Proper fix (bump to pyo3 0.25) deferred to v0.2.0.
- Cell for k=1: pP (palindromic, not periodic). Documented in test.

### Fase 3 — modules + Laminar.conf

### Fase 3 — modules + Laminar.conf

**Added**
- `laminar modules [--json]`: list available symmetry modules, notation
  modules, and export formats.
- `crates/laminar-cli/src/config.rs`: TOML config with hierarchy
  CLI > env (`LAMINAR_*`) > `./.laminar.conf` > `~/.config/laminar/laminar.conf`
  > built-in defaults.
- `--no-config` global flag to ignore config files.
- `examples/laminar.conf`: sample config.
- Config fields: `modules.{symmetry,notation}`, `defaults.{option,output,
  export_format,layers,reference_cell}`, `behavior.verbosity`.
- 4 config tests (parse modules, parse defaults, missing file, invalid file).
- 2 modules tests (text, json).

**Verified**
- `laminar modules` → lists honeycomb, jam, cif, stdout.
- With `.laminar.conf` in cwd, `sandwich -q` uses the config defaults.
- With `--no-config`, defaults are ignored.

### Fase 2c — JSON, quiet, verbose

CLI (`sandwich`, `compare`) and Python bindings. Fase 1B is complete at
`v0.1.0-alpha.4` (see below).

### Fase 2c — JSON, quiet, verbose

**Added**
- `--json` on `sandwich` and `compare`: stable JSON schema to stdout.
  - `sandwich --json`: `{command, option, n, mode, count, chains?,
    files?, output_dir?, metadata}`.
  - `compare --json`: `{command, option, equivalent, canonical_keys,
    orbits, metadata}`.
- `-q/--quiet` on `compare`: prints `true` or `false`, exits 1 if
  not equivalent (shell-friendly).
- `-v/--verbose` on both: extra stderr diagnostics (symmetry, notation,
  version).
- `crates/laminar-cli/src/common.rs`: shared `Metadata` struct.
- `serde = { derive }` + `serde_json` as deps in `laminar-cli`.
- 6 new tests (3 sandwich, 3 compare), including exit-code check for
  `compare -q`.

**Verified**
- `laminar sandwich -n 6 --option PL -q --json | jq .count` → 70.
- `laminar compare A B --option PL -q` → `true`, exit 0.
- `laminar compare A B' --option PL -q` → `false`, exit 1.
- 115 tests total.

### Fase 2b — `compare` CLI

**Added**
- `crates/laminar-cli/src/compare.rs`:
  - `laminar compare <chain1> <chain2> ... [--option OPT]`: check
    equivalence between positional chains.
  - `laminar compare --file A.txt --file B.txt [--option OPT]`: read
    chains from files (`#` comments ignored, empty lines skipped).
  - Infers option from the chains if `--option` is not given.
  - Output: `equivalent: true|false`, `canonical_keys`, `orbits`.
- 7 integration tests in `crates/laminar-cli/tests/compare.rs`.

**Verified**
- `compare "+0+j+j" "+j+0+j" --option PL` → `equivalent: true`.
- `compare "+0+j+j/+j+0+j" "+0+j+j/+0+j+j" --option PL` → `equivalent: false`.
- `compare "+0*j(+k-k)" "*j+0(+k-k)" --option OneH` → `equivalent: true`.
- 109 tests total.

### Fase 2a — `sandwich` CLI (basic)

**Added**
- `crates/laminar-cli/src/sandwich.rs`:
  - `sandwich -n K --option OPT -e stdout`: print all canonical classes.
  - `sandwich -n K --option OPT -q`: print the class count.
  - `sandwich -n K --option OPT -e jam --output DIR`: write JAM file.
  - `sandwich -n K --option OPT -e cif --output DIR --reference-cell FILE`: write CIF files.
  - `sandwich --list-options`: list the 8 JAM options.
- `ReferenceCell::from_toml(path)` in `laminar-io` (serde + toml,
  with contextual error messages).
- `examples/MoS2_1H.toml`: sample ReferenceCell.
- 10 integration tests in `crates/laminar-cli/tests/sandwich.rs`,
  including `cif_export_end_to_end`.
- 1 test `from_toml_parses_reference_cell` in `laminar-io`.
- `tempfile` as dev-dep in `laminar-io` and `laminar-cli`;
  `assert_cmd` + `predicates` in `laminar-cli`.

**Verified**
- `sandwich -n 6 --option PL -q` → 70.
- `sandwich -n 2 --option OneH -e cif` → 5 CIFs (Mo at in-plane z,
  S buckled).
- 102 tests total (68 core + 22 io + 10 cli + 2 e2e).

**Deferred**
- Templates (`"ACB[]AC"`): Fase 2d.
- `compare`: Fase 2b.
- `--json`, `--verbose`, `--quiet`: Fase 2c.
- `--threads`, `--stream`: Fase 2.5.

---

## v0.1.0-alpha.4 — 2026-10-28 — Fase 1B complete

---

## v0.1.0-alpha.4 — 2026-10-28 — Fase 1B complete


## v0.1.0-alpha.4 — in development (Fase 1B)

Fase 1B adds parser, tests, and CIF coverage for the five options not
covered in Fase 1A: BPL (2), BBU (4), OneT (6), Janus1H (7), Janus1T (8).

### Fase 1B.4 — CIF Janus + 1T tests

**Added**
- 3 tests in `cif.rs`:
  - `cif_one_t_1t_mos2`: 1T MoS₂ (`[*j, +k, -k]`), verifies Mo at
    layer midplane and S at 4 distinct z levels (2 per layer × up/down).
  - `cif_janus1h_mossse`: Janus MoSSe 1H (`[+0, *j, (+k-l)]`),
    verifies S above Mo and Se below Mo.
  - `cif_janus1t_mossse`: Janus MoSSe 1T (`[*j, +k, -l]`), same
    z-checks as 1H.
- 4 tests in `reference_cell.rs` for Janus V2a behavior:
  - symmetric z (|z_up| == |z_down|) passes,
  - asymmetric z (e.g., S at 1.7, Se at -1.5) passes,
  - non-negative z_down fails,
  - z_up == z_down fails.
- Helper `mossse_janus_cell()` (species_map: j=Mo, k=S, l=Se).
- Helper `janus_cell(z_up, z_down)`.

### Fase 1B.3 — OneH uses *j + word() uses distinguished token

**Fixed**
- **OneH (option 5): metal is `*j` (fixed-site), not `+j`.** Per
  Tabla 7 of *Orbits as Multisets* (`[+0, *j, (+k-k)]`). The previous
  `+j` gave correct counts (the orbit is isomorphic) but incorrect
  chain representation and incorrect z-coordinate in CIF (metal
  displaced by `z_up` instead of in-plane).
- **`word()` uses the *distinguished token* per *Stacking as Words*
  p.4:** `*j` (Fixed) for options 5-8, `+0` (Empty) for options 1-4.
  Previously used `+0` for all options, which was wrong for 5-8.

**Changed**
- `validate_row(OneH)`: `1×Empty + 1×Fixed + 1×Buckled` (was `1×Up`).
- `all_rows(OneH)`: permute `[+0, *j, (+k-k)]` (was `[+0, +j, (+k-k)]`).
- `word()`: now option-aware (`Fixed` for 5-8, `Empty` for 1-4).

**Added**
- 3 new tests in `cells.rs`:
  - `word_uses_fixed_for_options_5_through_8`
  - `word_uses_empty_for_options_1_through_4`
  - updated `word_of_mos2_bilayer` (now `[0, 0]` instead of `[1, 1]`)
- 1 new test in `types.rs`: `parse_oneh_rejects_plus_j_metal`.
- `canon.rs` tests updated to `*j` for OneH (4 tests, no production
  code changed).

**Validated**
- 68 tests passing, 37/37 parity (counts unchanged: orbit is
  isomorphic with `*j` and `+j`; only representation differs).
- `Mo2S4` from `scripts/skeleton.sh` (Mo now at correct in-plane z).

### Fase 1B.2 — Parser OneT + Janus1H + Janus1T

**Added**
- `validate_row` for OneT, Janus1H, Janus1T.
- `all_rows`: OneT (6), Janus1H (12), Janus1T (12).
- 7 tests in `types.rs` + 6 tests in `children.rs` (including
  `fiber_theorem1_{one_t,janus1h,janus1t}`).
- `count.rs` example accepts all 8 options.
- `parity_canonjam.py` covers 37 counts (all 8 options).

**Implementation note**
- Options 6, 7, 8 use `*j` (fixed-site) for the metal, per Tabla 7
  of *Orbits as Multisets* and per the physics (metal is in-plane in
  1T TMDCs). Under `v = sign∘flip`, `+j` would map to `-j` (outside
  the row set) and break the group action; `*j` is invariant under
  `sign`, so the group action closes.
- Two test expectations corrected from `InvalidRowForOption` to
  `MismatchedLetters` (more specific, consistent with PL/BPL/BU/BBU).

**Validated**
- OneT: n=2..6 → 5, 21, 120, 666, 3960 (matches Paper 1, Table 3, BPL/BU).
- Janus1H: n=2..5 → 16, 144, 1776, 20736 (matches BBU).
- Janus1T: n=2..5 → 16, 144, 1776, 20736 (matches BBU).

### Fase 1B.1 — Parser BPL + BBU

**Added**
- `validate_row` for BPL (2×Up different letters) and BBU
  (Up + Down different letters, both orientations).
- `all_rows`: BPL (6), BBU (12).
- 7 tests in `types.rs` + 4 tests in `children.rs`.
- `count.rs` example accepts BPL and BBU.
- `parity_canonjam.py` includes BPL and BBU tables.

**Validated**
- BPL: n=2..6 → 5, 21, 120, 666, 3960 (matches Paper 1, Table 3).
- BBU: n=2..5 → 16, 144, 1776, 20736 (matches Paper 1, Table 3).

### Open
- **D8:** `pl_cell` uses `z_up = 0.01` (not 0.0) to satisfy V4.
  Refinement deferred to v0.2.0 (needs decision on V4 semantics for
  planar options).

---

## v0.1.0-alpha.3 — 2026-10-28 — Fase 1A complete

Parser, canonicalization, cell classifier, canonical augmentation, and
CIF export for options PL (1), BU (3), OneH (5). The theoretical kernel
of Papers 1-3 is fully implemented for these three options.

### Fase 1A summary

| Sub-fase | Delivered |
|---|---|
| 1A.1 | Parser PL/BU/OneH |
| 1A.2 | `kappa_fast` (Theorem 3) + column-major comparison |
| 1A.3 | Word-based cells (S3-palindromic predicate) |
| 1A.4 | `children` + `fiber` (Theorem 1) |
| 1A.5 | `augment_to` (Theorem 2) + parity vs paper tables |
| 1A.6 | `ReferenceCell` V1-V5 + CIF export |
| 1A.7 | Criterion benchmarks |

**57 tests** (41 core + 14 io + 2 e2e), 0 failures.
**Parity:** 15/15 counts match Paper 1, Table 3 and Paper 3, Table 4.
**Perf:** κ_fast 4.63–5.27× faster than κ_literal.

### Fase 1A.7 — Criterion benchmarks

**Added**
- `benches/canon.rs`: `kappa_literal` vs `kappa_fast` (PL/BU/OneH, k ∈ {4,6,8}), `sample_size(20)`.
- `benches/children.rs`: `children` + `fiber` (PL/BU/OneH, k ∈ {4,6}), `sample_size(10)`.
- `benches/augment.rs`: `augment_to` (PL/BU/OneH, n ∈ {3,4}), `sample_size(10)`.
  `n=5` skipped: ~500 ms/call for BU/OneH, unworkable for Criterion.
- `scripts/bench.sh`: `--quick` mode, filtered output, points to HTML report.
- `criterion = 0.5` as dev-dependency with `html_reports`.
- `docs/benchmarks.md` with measured results.

**Measured** (AMD Ryzen 5 4600H, release)
- κ_fast speedup vs κ_literal: **4.63–5.27×** (theoretical 6×).
- fiber vs children ratio: **7.88–8.74×**.
- augment_to n=3→4 growth: 3.16× (PL), 5.71× (BU), 5.61× (OneH).

### Fase 1A.6 — ReferenceCell V1-V5 + CIF tests

**Added**
- `ReferenceCellError::V2a`: symmetric buckled pairs (up == down)
  must have |z_up| == |z_down|.
- 10 tests in `reference_cell.rs` (V1, V2, V2a, V4, missing species).
- 4 tests in `cif.rs` (OneH MoS₂, PL monoelemental, BU buckled,
  invalid cell rejection). `count_atoms` verifies stoichiometry.
- `scripts/validate_cif.py`: external validation with pymatgen / ASE.

**Deferred**
- Janus1H (option 7) and 1T (option 6) CIF tests: parser support
  in Fase 1B (delivered in 1B.4).

### Fase 1A.5 — augment_to + parity vs paper tables

**Added**
- `children::augment_to(n, option)`: canonical augmentation
  (Paper 3, Theorem 2).
- `examples/count.rs`: `cargo run --example count -- <option> <n>`.
- `experiments/parity_canonjam.py`: parity vs paper tables.
- 4 tests: `augment_to_{pl,bu,oneh}_counts`,
  `augment_to_classes_are_canonical`,
  `burnside_pl_n6_is_70`,
  `literal_and_fast_agree_pl_k6_exhaustive`.

**Validated**
- PL: n=2..6 → 2, 4, 10, 25, 70 (matches Paper 1, Table 3).
- BU: n=2..6 → 5, 21, 120, 666, 3960.
- OneH: n=2..6 → 5, 21, 120, 666, 3960 (same as BPL/BU, per Paper 3,
  Table 4).
- PL n=6 = 70 independently verified via Burnside
  (`(3^6 + 3^3 + 3·1 + 3·3^3)/12 = 70`) and by exhaustive
  `kappa_literal == kappa_fast` on all 729 PL chains at k=6.

### Fase 1A.4 — children + fiber (Paper 3, Theorem 1)

**Added**
- `children.rs` (module under feature `children`):
  - `all_rows(option)`: PL (3 rows), BU (6), OneH (6).
  - `prepend(row, chain)`, `append(row, chain)`.
  - `children(chain)`: 2q chains (q prepends + q appends).
  - `fiber(chain)`: canonical children, deduplicated.
- Public re-exports in `lib.rs`.
- Feature `children` enabled by default; `children = ["canon"]`.
- 7 tests in `children.rs`, including `fiber_theorem1_random` (2160
  fiber comparisons across PL/BU/OneH, k ∈ {2,3,4}, all 12 g ∈ G).

**Validated**
- Theorem 1 of *Growing as Pruning* (fiber G-invariance) holds
  empirically for all tested chains and options.

### Fase 1A.3 — Word-based cells with S3-palindromic predicate

**Fixed**
- `cell_word` / `cell` now use **S3-palindromic** (∃σ ∈ S3 with
  σ(w) = w^rev), not strict-palindrome. This is the `pa` predicate
  of *Stacking as Words* (Definition 3). The previous strict-palindrome
  was under-counting PP and over-counting Pp/pP for k ≥ 3.
- `cell_nonemptiness_pattern` test: fixed k=2 expectations
  (pP(2) is nonempty, `[0,1]`; Ap(2) is empty, all length-2 words
  are S3-pal).

**Added**
- Public word-level API in `cells.rs`:
  - `word(chain) -> Vec<u8>` (column index of the distinguished token)
  - `is_palindromic_word(w)` (strict, Ramsdell H)
  - `is_s3_palindromic_word(w)` (Definition 3, the `pa` predicate)
  - `period_word(w)`, `is_periodic_word(w)`, `cell_word(w)`
- Chain-level wrappers: `is_s3_palindromic(chain)` (new), alongside
  existing `is_palindromic`, `period`, `is_periodic`, `cell`.
- Test `cell_nonemptiness_pattern`: exhaustive over all `3^k` words
  for k ∈ {2, 3, 4, 5, 6, 8} (7650 words), verifies Paper 2 Theorem 2.
- 8 tests in `cells.rs`.

### Fase 1A.2 — `kappa_fast` real (Theorem 3) + column-major fix

**Fixed**
- `kappa_literal` and `kappa_fast` now compare **column-major**
  (Definition 6 of *Orbits as Multisets*), not row-major. Equivalent
  for k=2 (both orders give the same minimum), divergent for k ≥ 3.
  This is the ordering used by `canonJAM`; the previous row-major
  would have failed bit-parity at k ≥ 3.

**Added**
- `JamChain::cols() -> [Vec<Token>; 3]`: the three columns as k-tuples.
- `kappa_fast` implements Theorem 3:
  `min(sort_cols(a), sort_cols(v(a)))`. Two evaluations of
  `sort_cols`, one comparison, no enumeration of the 12 group elements.
  O(k) with constant 2.
- 3 new tests in `canon.rs`:
  - `literal_and_fast_agree_on_mos2_bilayer_full` (exhaustive, OneH k=2, 36 chains)
  - `literal_and_fast_agree_pl_k3` (exhaustive, PL k=3, 27 chains)
  - `literal_and_fast_agree_random` (PL/BU/OneH at k ∈ {6,8,10,12}, N=100 each)
- `rand = 0.8` as a `[dev-dependencies]` in `laminar-core`.

### Fase 1A.1 — Parser for PL, BU, OneH

**Added**
- `validate_row` handles PL (2×Up same letter), BU (Up+Down same
  letter), OneH (Empty + Up + Buckled with `up == down`). *(OneH's
  `Up` was later changed to `Fixed` in Fase 1B.3, per Tabla 7.)*
- `ParseError::MismatchedLetters { row, option, first, second }` for
  PL/BU letter mismatches (e.g., `+j+0+k` in PL).
- `JamChain::from_rows(rows, option)` constructor for internal use
  (bypasses `parse` + validation; caller is responsible for validity).
- `describe_row(row) -> String` helper, produces `E=n, U=n, ...` for
  error messages.
- 7 new tests in `types.rs`: `parse_pl_rows`,
  `parse_pl_rejects_mismatched_letters`, `parse_pl_rejects_down_token`,
  `parse_bu_rows`, `parse_bu_rejects_mismatched_letters`,
  `parse_oneh_rows`, `from_rows_constructs_chain`.

**Changed**
- `ParseError::InvalidRowForOption.got`: `(usize, usize, usize)` →
  `String` (produced by `describe_row`).
- Convention: `parse_row` errors are wrapped in `Row { row, source }`;
  `validate_row` errors are returned **directly** with their own `row`
  field. This avoids `row N: row N: ...` in Display.

### Infrastructure

- `scripts/check.sh`: one-shot `fmt --check` + `build` + `test` +
  `skeleton.sh`, exits 0 only if all pass. First diagnostic when
  `cargo test` "does nothing" is `cargo test --no-run` (compiles tests
  without running them; `cargo build` does not).

---

## v0.1.0-alpha.2 — 2026-10-28 — Fase 0.5 complete

Walking skeleton for MoS₂ 1H bilayer, 5-crate workspace, and fixes for
the four bugs found during validation.

### Added
- `crates/laminar-io/` with `ReferenceCell`, `SiteOccupancy` (via `Token`),
  `to_cif`, and the V1–V5 validation rules.
- `crates/laminar-markov/` (stub, Fase 6).
- `crates/laminar-cli/` (stub, Fase 2).
- `crates/skeleton/` — walking skeleton for MoS₂ 1H bilayer.
- `crates/skeleton/tests/e2e.rs` — end-to-end test.
- `scripts/skeleton.sh` — one-shot build + run + external validation.
- `Token` implements `Ord` via an explicit `rank()`, per Definition 6
  of *Orbits as Multisets*.

### Changed
- **BREAKING:** renamed `laminar_core::Option` → `laminar_core::JamOption`
  to avoid shadowing `std::option::Option` from the prelude. All internal
  uses updated (types, group, canon, cells, skeleton, e2e test).
- `kappa_literal` compares by `a.rows().cmp(b.rows())` (`Token::Ord`),
  not by `a.raw().cmp(b.raw())` (ASCII string order).
- `to_cif` signature: third argument (`space_group`) is now `_space_group`
  (ignored in v0.1.0). The CIF always uses `P 1` for explicit atoms.
- Workspace version: `0.1.0-alpha.1` → `0.1.0-alpha.2`.

### Fixed
- **Bug 1:** `to_cif` wrote `_symmetry_space_group_name_H-M 'P 63/m m c'`
  with 6 explicit atoms. ASE interpreted the 6 atoms as the asymmetric
  unit and applied the 24 symmetry ops of P6₃/mmc, producing Mo4S8 instead
  of Mo2S4. **Fix:** always write `P 1` for explicit-atom CIF. A symmetric
  variant (asymmetric unit + non-trivial space group) is deferred to v0.2.0.
- **Bug 2:** `kappa_literal` used `raw().cmp()`, which orders by ASCII
  characters. ASCII has `'(' (0x28) < '*' (0x2A) < '+' (0x2B) < '-' (0x2D)`,
  so `(+k-k)` sorted before `*j`, contradicting Definition 6 of
  *Orbits as Multisets* (Fixed ≺ Buckled ≺ Empty ≺ Up ≺ Down).
  **Fix:** `Token::Ord` with the paper's ranks.
  Canonical of MoS₂ 1H bilayer: `(+k-k)+0+j/(+k-k)+0+j`.
- **Bug 3:** `enum Cell` variant `pP` triggered `non_camel_case_types`.
  **Fix:** `#[allow(non_camel_case_types)]` with a comment explaining the
  mixed-case encoding (uppercase = yes, lowercase = no).
- **Bug 4:** `Option` shadowing in `partial_cmp` return type.
  **Fix:** resolved by rename to `JamOption` (see Changed).

### Removed
- Old crates `jam-core`, `canonjamr`, `caugjamr` (merged into `laminar-core`).

---

## v0.1.0-alpha.1 — 2026-10-28 — Initial spec

- 5-crate architecture (core, io, markov, cli, py).
- Feature flags in core (`canon`, `children`, `cells`).
- `ReferenceCell` with `SiteOccupancy`.
- MCMC spec with Independent Sampler fallback.
- `JamChain` as a lightweight value type (no cached metadata).
- Time budget: 18–20 weeks.

### Open at this snapshot
- **D1:** Venue for Paper 4 (JOSS vs SoftwareX). Deadline: end of Fase 5.
- **D2:** `--augment-mode strict` in v0.2.0? Deadline: end of Fase 6.
- **D3:** Full space group or only P6₃/mmc / P6̄m2? Deadline: end of Fase 1.5.
- **D4:** `laminar-markov` without `laminar-io`? Deadline: end of Fase 4.
- **D5:** `to_ase()` via PyO3 or pure Python on `to_cif()`? Deadline: end of Fase 4.
- **D6:** Keep `JamOption` or rename. **Resolved:** keep `JamOption`.
- **D7:** Word projection for options 6 and 8 (no `+0` token).
  **Resolved:** use `*j` (Fixed) per *Stacking as Words* p.4.
