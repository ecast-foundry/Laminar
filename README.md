# Laminar
[Leer en español](README.es.md)

A Rust workspace for the exact enumeration, canonicalization, counting and export of stacking configurations in layered materials. Ships with a CLI and Python bindings.

Laminar is built on **[Strata](https://github.com/ecast-foundry/Strata)** (Lean 4), the certified reference for its concepts and numbers. In Strata's terms a layered material is a *columnar G-set*: a chain of `n` layers, one row of tokens per layer, under one finite group `G` acting on the sites, on the tokens and on the layers. JAM is one instance; the hexagonal, square, rectangular, PbO-type and close-packed cells share one generic core. Every number Laminar computes is tested against the values Strata proves ([`docs/strata.md`](docs/strata.md)).

- Version: `0.2.0-dev` (unreleased; the last release is `0.1.0`)
- License: AGPL-3.0-or-later
- Zenodo (v0.1.0): [10.5281/zenodo.24064345](https://doi.org/10.5281/zenodo.24064345) (concept: [10.5281/zenodo.23628779](https://doi.org/10.5281/zenodo.23628779))

## Vocabulary

Laminar uses Strata's vocabulary (`docs/NOTATION.md` in Strata), in snake_case.

| level | words |
|---|---|
| physical | **site** (a lateral position of the cell), **layer**, **stack**, **material** (a stack up to symmetry) |
| written | **column** (the tokens of one site), **token** (`+0`, `+a`, `-a`, `*a`, `(+a-b)`), **row** (the tokens of one layer), **chain** (`n` rows) |

`n` is the number of layers and `k` the period of a periodic stack. A material is an orbit of chains; its **canonical chain** κ is the least chain of the orbit.

## Two ways of writing a chain

Both syntaxes are read and written everywhere (`--syntax`, `--to`):

| syntax | what is listed | example (MoS₂ 1H bilayer) |
|---|---|---|
| `rows` (Laminar) | each layer: its row of tokens, layers separated by `/` | `+0*j(+k-k)/*j+0(+k-k)` |
| `columns` (JAM) | each site: its column of tokens, bottom layer first, sites separated by `/` | `+0*j/*j+0/(+k-k)(+k-k)` |
| `positions` (close packing) | each layer: the letter of its occupied site | `ABAC` |

## Scope

| cell | options (`-o`) | group |
|---|---|---|
| hexagonal (JAM) | `PL`, `BPL`, `BU`, `BBU`, `OneH`, `OneT`, `Janus1H`, `Janus1T` (or `1`–`8`) | `S₃ × ℤ/2`, order 12 |
| square | `sq:adjP`, `sq:diagP`, `sq:adjB`, `sq:diagB` | `D₄ × ℤ/2`, 16 |
| rectangular | `rect:longP`, `rect:shortP`, `rect:diagP`, `rect:longB`, `rect:shortB`, `rect:diagB` | `D₂ × ℤ/2`, 8 |
| PbO type | `pbo:fese`, `pbo:janus`, `pbo:fete`; Fe displaced in the plane: `pbo:polar`, `pbo:antipolar` (`*Fe@+x`) | order 64 |
| close packing | `cp` (adjacent layers in different positions) | `S₃ × ℤ/2`, 12 |

| capability | |
|---|---|
| canonical form κ, orbit, stabilizer and its class `U1…U10` | any instance |
| enumeration (canonical augmentation, parallel) | any instance, with adjacency rules |
| exact counts (Burnside by profiles, arbitrary precision) | materials, fixed points by class, marks, orbit types (also with adjacency rules), achiral, chiral pairs |
| periodic stacks | polytypes (Barlow `D_k` and polar `C_k`), Hägg symbols |
| heterostacks | several kinds of layer, composition polynomials; close-packed (open and periodic); on a substrate; one heterochain (`--chain`) |
| sampling | uniform over the materials (MCMC), with adjacency rules |
| export | CIF, POSCAR, extended XYZ (hexagonal, square, rectangular lattices), `.sandwich` (a material for the viewer) |
| interfaces | CLI, Rust library, Python (PyO3) |


## Quick start

### CLI

```bash
# Count the materials of n layers (exact, any n)
laminar materials -o PL -n 6 -q                 # 70
laminar materials -o Janus1T -n 30 -q           # 19781359483314155663086382481408

# List them, in rows or in JAM's columns, with named atoms
laminar materials -o OneH --atoms Mo,S -n 2 -e stdout --syntax columns --details

# One chain: both syntaxes, canonical form, stabilizer, chirality
laminar chain "*j+0(+k-k)/+0*j(+k-k)" -o OneH
laminar chain "+0*j/*j+0/(+k-k)(+k-k)" -o OneH --syntax columns --json

# Export one chain (or its canonical form) as a structure
laminar chain "*j+0(+k-k)/+0*j(+k-k)" -o OneH -e cif --reference-cell examples/MoS2_1H.toml
laminar chain "*j+0(+k-k)/+0*j(+k-k)" -o OneH -e stdout --canonical --to columns

# Every chain of its material, with the group elements that produce it
laminar orbit "*j+0(+k-k)/+0*j(+k-k)" -o OneH --to columns
laminar orbit "*j+0(+k-k)/+0*j(+k-k)" -o OneH -e poscar --output out/ --reference-cell examples/MoS2_1H.toml

# Are these the same material?
laminar compare "+0*j(+k-k)" "*j+0(+k-k)" -o OneH

# Tables as in Strata's export
laminar count -o BU -n 2..10 --types
laminar group -o BBU
laminar polytypes -k 1..8                       # close packing
laminar hetero --kind OneH --kind Janus1H -n 1..4
laminar hetero --kind OneH=Mo,S --kind Janus1H=W,S2,Se -n 2 --composition 1,1 \
  -e sandwich --output out/ --reference-cell cell.toml   # S2: a sulfur at its own height
laminar hetero --kind cp=Cu --kind cp=Ag -n 1..8 --polytypes   # close-packed polytypes
laminar hetero --kind pbo:fese --kind pbo:fete -n 1..4 --substrate pbo:fese
laminar hetero --kind OneH=Mo,S --kind Janus1H=W,S,Se --chain "+0*Mo(+S-S)/+0*W(+S-Se)"
laminar count -o cp -n 1..10 --types                     # orbit types with the rule
laminar sample -o BBU -n 30 --seed 1 --diagnostics      # uniform samples, n too large to list;
                                                         # 4 chains, R̂, ESS, orbit types vs exact

# Every material of n layers as a structure file (slabs: open stacks with vacuum)
laminar materials -o OneH -n 4 -e cif --output out/ --reference-cell examples/MoS2_1H.toml

# Every polytype of period k as a structure file (bulk: periodic crystals)
laminar polytypes -o cp --atoms Si -k 6 -e cif --output out/ --reference-cell cp.toml
```

Structures follow the object that is counted. An open stack (`chain`, `orbit`, `materials`) is written as a **slab**: its `n` layers with `vacuum` above and below. A polytype (`polytypes`) is written as **bulk**: one period per cell, layer `k − 1` followed by layer `0`. `--bulk` and `--slab` override this, with a warning. The reference cell gives `d`, the distance between adjacent layers (a constant of the material; or `c` and `layers` of a known polytype), and the heights of the atoms. Those heights must be mirror images, because turning the stack over is a symmetry. An atom with its own height goes in `[heights]` (S and Se of Janus MoSSe, `examples/MoSSe_Janus1H.toml`).

`laminar modules` lists the options, syntaxes and formats. A config file (`./.laminar.conf` or `~/.config/laminar/laminar.conf`, see `examples/laminar.conf`) can set `option`, `layers`, `syntax`, `atoms`, `output`, `export_format` and `reference_cell`.

### Rust

```rust
use laminar_core::augment::augment_to;
use laminar_core::canonical::{kappa, orbit};
use laminar_core::counting::orbits;
use laminar_core::instances::jam::JamOption;
use laminar_core::{Chain, Syntax};

let rows = JamOption::OneH.row_system(None)?;          // the 6 valid rows
let chain = Chain::parse("+0*j/*j+0/(+k-k)(+k-k)", 3, Syntax::Columns, "X")?;
let c = rows.encode(&chain, None)?;                     // checks every row
println!("κ = {}", rows.decode(&kappa(&rows, &c)));
for m in orbit(&rows, &c) {
    println!("{}", rows.decode(&m.chain).format(Syntax::Columns)?);
}
assert_eq!(augment_to(&rows, 2, None).len(), 5);
assert_eq!(orbits(&rows, 2), 5u32.into());
```

### Python

```python
import laminar

laminar.materials(n=6, option="PL", count=True)          # 70

oneh = laminar.Instance("OneH", atoms=["Mo", "S"])
for m in oneh.materials(2):
    print(m.rows, m.columns, m.stabilizer()["class"])

c = laminar.chain("*j+0(+k-k)/+0*j(+k-k)", option="OneH")
print(c.canonical().rows, c.to_canonical, c.achiral)
for chain, elements in c.orbit():
    print(chain.columns, elements)

cell = laminar.ReferenceCell(a=3.16, d=6.15, z_up=1.56, z_down=-1.56,
                             species_map={"j": "Mo", "k": "S"})
print(c.export(cell, "poscar"))
atoms = c.to_ase(cell)                                  # a slab; needs ase
bulk = c.export(cell, "cif", mode="bulk")                # the periodic crystal
```

See [`crates/laminar-py/README.md`](crates/laminar-py/README.md) and `examples/python_quickstart.py`.

## Architecture

```text
Laminar/
├── crates/
│   ├── laminar-core/     # columnar G-sets: groups, specs, row systems, chains, κ,
│   │                     # augmentation, counting, adjacency, polytypes, kinds, instances
│   ├── laminar-io/       # ReferenceCell; CIF, POSCAR, extended XYZ
│   ├── laminar-cli/      # materials, chain, orbit, compare, count, group, polytypes, hetero, modules
│   ├── laminar-py/       # PyO3 bindings
│   ├── laminar-markov/   # sampling (MCMC, uniform over the materials)
│   └── skeleton/         # walking skeleton: chain → κ → CIF
├── docs/                 # strata.md (the reference), architecture.md
├── examples/             # reference cells, config, Python quickstart
├── experiments/          # parity vs published tables, pymatgen validation
└── spec/                 # CHANGELOG, sampling design
```

The module map with each module's counterpart in Strata is in [`docs/architecture.md`](docs/architecture.md).

## Validation

| check | result |
|---|---|
| Strata's export (`strata-jam.json`): 8 options × `n = 2..16`, heterostacks, close packing | every number, by counting and by enumeration |
| square, rectangle, PbO type | relations proved in Strata, Burnside = enumeration, Strata's closed forms |
| tests | 156 Rust + 31 Python, 0 failures |
| counts vs published tables | 36/37 match; the other is an erratum of the paper (PL, n = 6: printed 66, Strata 70) |
| pymatgen external validation | 12 cases: every CIF parses with the right formula, every orbit gives one structure up to isometry |

Reproduce:

```bash
./scripts/check.sh
cargo test --workspace --release
python experiments/parity_canonjam.py
python experiments/validate_vs_pymatgen.py
cd crates/laminar-py && source .venv/bin/activate && maturin develop --release && python -m pytest python/tests/ -v
```

## Roadmap

| stage | description | state |
|---|---|---|
| Strata blueprint 1–7 | vocabulary, generic core, profiles, other cells, adjacency, polytypes, kinds | done |
| sampling | Markov chains over the orbit space | done |
| `sample` CLI | with diagnostics (R̂, ESS, orbit types against the exact counts) | done |
| DFT case study | | planned |
| release | software paper, crates.io, PyPI | planned |

Full history: [`spec/CHANGELOG.md`](spec/CHANGELOG.md).

## Citation

```
Castillo, E. (2026). Laminar: Infrastructure for laminar stacking
(Version 0.1.0) [Computer software].
https://doi.org/10.5281/zenodo.24064345
```

The concept DOI (`10.5281/zenodo.23628779`) always points to the latest version. GitHub's "Cite this repository" button generates BibTeX from `CITATION.cff`.

## License and governance

Licensed under AGPL-3.0-or-later (`LICENSE`). Founder-led project (`GOVERNANCE.md`); the name "Laminar" is a trademark (`TRADEMARK.md`). Contributions under DCO (`CONTRIBUTING.md`).
