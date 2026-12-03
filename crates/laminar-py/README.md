# laminar (Python bindings)

Python bindings for [Laminar](https://github.com/edgar-castillo-sci/Laminar):
layered materials as columnar G-sets, built on Strata. Enumerate,
canonicalize, count and export stackings of the hexagonal (JAM), square,
rectangular, PbO-type and close-packed cells.

**Status:** `0.2.0.dev0` (unreleased). The API of `0.1.0` (`JamChain`) is
replaced by `Instance` and `Chain`.

## Installation (development)

From `crates/laminar-py/`:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install maturin pytest
maturin develop --release
```

With Python newer than PyO3 0.22 supports (3.14), set
`PYO3_USE_ABI3_FORWARD_COMPATIBILITY=1` before `maturin develop`, or bump
`pyo3` in `Cargo.toml`.

## Quick start

```python
import laminar

# Exact counts (Python ints, any size)
laminar.materials(n=6, option="PL", count=True)            # 70
laminar.materials(n=40, option="Janus1T", count=True)      # > 2**64

# An instance: its group, its rows, its materials
oneh = laminar.Instance("OneH", atoms=["Mo", "S"])
oneh.group_order, oneh.q, oneh.rows                        # 12, 6, [...]
for m in oneh.materials(2):                                # canonical chains
    print(m.rows, "|", m.columns, m.stabilizer()["class"])
oneh.counts(5)            # orbits, burnside_sum, achiral, chiral_pairs, orbit_types

# One chain, in Laminar's rows or JAM's columns
c = laminar.chain("+0*j/*j+0/(+k-k)(+k-k)", option="OneH", syntax="columns")
c.rows                    # '+0*j(+k-k)/*j+0(+k-k)'
c.canonical().rows        # κ
c.to_canonical            # an element g with g · c = κ
c.stabilizer()            # {'order', 'class', 'elements', 'orbit_size', 'achiral'}
c.word, c.word_class      # JAM word and its class (PP, Pp, pP, Ap)

# Its whole orbit, with the group elements that produce each chain
for chain, elements in c.orbit():
    print(chain.columns, elements)
laminar.orbit("+0+j+j", option="PL", to="columns")         # as text

# Close packing: polytypes
cp = laminar.Instance("cp")
cp.polytypes(6)           # [{'chain', 'minimal_period', 'hagg', 'abc'}, ...]
cp.count_polytypes(12, polar=True)

# Export
cell = laminar.ReferenceCell(a=3.16, d=6.15, z_up=1.56, z_down=-1.56,
                             species_map={"j": "Mo", "k": "S"})
c.to_cif(cell)                    # a slab: the open stack, with vacuum
c.to_cif(cell, mode="bulk")       # the periodic crystal of period n (a polytype)
c.export(cell, "poscar")
c.export(cell, "xyz")
atoms = c.to_ase(cell)    # needs ase
```

## API

### Module functions

| function | returns |
|---|---|
| `materials(n, option, count=False, syntax=None, atoms=None)` | canonical chains (`list[str]`) or their number (`int`) |
| `chain(text, option, syntax="rows", atoms=None)` | `Chain` |
| `orbit(text, option, syntax="rows", to=None, atoms=None)` | `[(text, [elements])]`, κ first |
| `compare(chains, option, syntax="rows", atoms=None)` | `{equivalent, canonical_keys, orbits}` |
| `modules()` | options, syntaxes, export formats |
| `version()` | the version |

`option`: `PL`, `BPL`, `BU`, `BBU`, `OneH`, `OneT`, `Janus1H`, `Janus1T`
(or `1`–`8`), `sq:adjP`, …, `rect:longP`, …, `pbo:fese`, `pbo:janus`,
`pbo:fete`, `cp`. `syntax`: `rows`, `columns`, `positions`. `atoms`: the
names of the placeholder atoms `j, k, l` of the base row.

### `Instance(option, atoms=None)`

| member | |
|---|---|
| `.name`, `.description`, `.spec`, `.group_order`, `.sites`, `.q`, `.rows`, `.rule` | the instance |
| `.chain(text, syntax="rows")` | read a chain (every row is checked) |
| `.materials(n)` | the canonical chains of `n` layers |
| `.count(n, method="burnside")` | the number of materials (`"enumeration"` to enumerate) |
| `.counts(n)` | every count of Strata's export for `n` |
| `.polytypes(k, polar=False, syntax=None)`, `.count_polytypes(k, polar=False)` | periodic stacks of period `k` |
| `.element_classes()`, `.subgroup_classes()`, `.table_of_marks()` | the group |

### `Chain`

| member | |
|---|---|
| `Chain.parse(text, option, syntax="rows", atoms=None)` | static constructor |
| `.n`, `.rows`, `.columns`, `.positions`, `.format(syntax)` | the chain |
| `.canonical()`, `.is_canonical`, `.to_canonical`, `.equivalent(other)` | κ |
| `.stabilizer()`, `.orbit_size`, `.achiral`, `.orbit()` | symmetry |
| `.word`, `.word_class`, `.word_period` | JAM words |
| `.export(cell, format, mode="slab")`, `.to_cif(cell, mode)`, `.to_ase(cell, mode)` | structures (`slab` or `bulk`) |

### `ReferenceCell(a, *, d=None, c=None, layers=None, z_up=0.0, z_down=0.0, heights=None, vacuum=15.0, species_map=None, lattice="hexagonal", b=None)`

`d` is the distance between the planes of adjacent layers (Å), a constant
of the material; or give `c` and `layers` of a known polytype
(`d = c / layers`). The length `c` of an exported cell is computed: the
extent of the atoms plus `vacuum` for a slab, `n·d` for bulk. Heights are
mirror images (`z_down = −z_up`, V7), because turning the stack over is a
symmetry; an atom with its own height `h` goes in `heights` and sits at
`±h` (S and Se of a Janus layer). `lattice`: `hexagonal` (3 sites),
`square` or `rectangular` with `b` (4 sites).
`ReferenceCell.from_toml(path)` reads the same fields
(`examples/MoS2_1H.toml`, `examples/FeSe_PbO.toml`,
`examples/MoSSe_Janus1H.toml`). Atom names that look like elements (`Mo`,
`S`) need no species map. In planar options, `+a` atoms sit in the plane.

## Tests and validation

```bash
python -m pytest python/tests/ -v
python experiments/validate_vs_pymatgen.py
```
