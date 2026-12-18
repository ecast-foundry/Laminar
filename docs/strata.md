# Strata: the reference for rebuilding Laminar

Laminar is being rebuilt from the perspective of **columnar G-sets**, the
theory formalised in Strata (Lean 4 + Mathlib). In that perspective, JAM
is not the core but one instance:
- a material is a chain of rows over an alphabet of tokens;
- one finite group `G` acts on it through three actions: on the sites, on
  the tokens and on the layers;
- the cells (hexagonal/JAM, close packing, square, rectangular, PbO-type)
  are instances of one generic core.

Strata proves every definition and every number Laminar needs. This file
says where Strata is, what to read there, how to get its reference data,
and how to use them in Laminar.

## 1. Where Strata is

| what | where |
|---|---|
| local checkout (maintainer's machine) | `~/Labs/Strata` |
| public repository | <https://github.com/ecast-foundry/Strata> |
| version this file was written against | commit `fa95bb2` (2026-12-03) |

Strata is read-only from Laminar. Never edit, build into or commit to
Strata from a Laminar session. A problem found in Strata is reported to
the maintainer.

## 2. What to read, in this order

1. **`docs/NOTATION.md`**: the shared vocabulary of the article, Strata,
   canonJAM and Laminar. Laminar uses Strata's words, in snake_case:
   - `siteAct` is `site_act`, `tokenAct` is `token_act`, `layerAct` is
     `layer_act`;
   - `RowSystem` and `Chain` keep their names.

   The tables give, for each concept, Laminar's current name and its
   target name.
2. **`docs/laminar/BLUEPRINT.md`**: the plan for Laminar:
   - the generic core, piece by piece, each piece with its Strata module
     and theorem;
   - the instances;
   - seven stages, each ending with tests against Strata's values.
3. **`README.md`**, §3 Layout: the map of Strata's modules.
4. ADRs, when a design choice needs its reasons:
   - ADR-0015 and ADR-0016: a spec is a value; one group, three actions;
   - ADR-0019: constraints between adjacent layers and periodic stacks;
   - ADR-0020: the shared vocabulary and the blueprint.
5. The Lean modules the blueprint cites, when a precise definition is
   needed.

## 3. Reading Lean as a Rust programmer

Port **definitions**, not proofs. Use **theorems** as test oracles.

| Lean | Rust reading |
|---|---|
| `structure ColumnarSpec where …` | a struct (here: the data of a spec) |
| `def f …` | a function; this is what Laminar implements |
| `theorem t : lhs = rhs` | a guarantee; in Laminar, an `assert_eq!` that must hold |
| `S.Chain n` | `Chain<S>` with `n` rows |
| `G →* Equiv.Perm X` | a group homomorphism, that is, an action of `G` on `X` |
| `Fintype.card X`, `Nat.card X` | the number of elements of `X` |
| `Quotient (orbitRel G X)` | the orbits: one element per material |
| `MvPolynomial ι ℤ` | a polynomial in one variable per kind of layer |
| `∑ g : G, …` | a sum over every element of `G` |

Most counting theorems have the shape
`|G| · N(n) = Σ_g fixed_count(g, n)` together with a closed form in `n`.
Laminar computes the left side by enumeration (`augment_to`) and the right
side from row data. Both must equal Strata's value.

## 4. Reference data

The numbers for Laminar's tests are exported from Strata by a script kept
in the maintainer's private notes, inside the Strata checkout. They are
not in the public repository.

| file (in `~/Labs/Strata/notes/laminar/`) | content |
|---|---|
| `Export.lean` | the export script: evaluates Strata's definitions, checks them against the proved values, fails instead of writing bad data |
| `strata-jam.json` | the data (see below) |
| `README.md` | the JSON schema field by field, the theorem behind each field, a Rust test skeleton, and the discrepancies found in Laminar v0.1.0 (Spanish) |

The blocks of `strata-jam.json`:
- the group `S₃ × ℤ/2`: element classes, subgroup classes `U1…U10` and
  the table of marks;
- the 8 JAM options for `n = 2..16`: materials, Burnside sum, fixed points
  by class, marks, orbit types, achiral counts and chiral pairs;
- `heterostacks`: two kinds of layer, counted by composition;
- `close_packed`:
  - open stacks for `n = 1..16`;
  - Barlow and ZnS polytypes for `k = 1..16`.

**Regenerating** (from `~/Labs/Strata`, always under a memory cap; an
uncapped Lean build can freeze the machine):

```bash
systemd-run --user --scope -q -p MemoryMax=6G -p MemorySwapMax=0 \
  lake env lean --run notes/laminar/Export.lean > notes/laminar/strata-jam.json
```

**Using it in Laminar:**
1. Copy the JSON to `crates/laminar-core/tests/data/strata-jam.json`.
2. Add `serde_json` as a dev-dependency of `laminar-core`.
3. Read the values in the tests, instead of the hand-written arrays of
   `children.rs` (`augment_to_*_counts`, `burnside_pl_n6_is_70`).

The JSON is never edited by hand. If the format must change, change
`Export.lean` (ask the maintainer).

## 5. What changes in Laminar

Stage 1 of the blueprint is the vocabulary. The main renames:

| Laminar now | target | why |
|---|---|---|
| `JamChain` | `Chain<S>` with `S = JamSpec` | a chain is generic over the spec |
| `JamOption` | a selector that builds a JAM spec and its `RowSystem` | options are instances, not the core |
| `all_rows(option)` | `RowSystem::generated(base_rows)` | the valid rows are generated by `G` from base rows |
| `Perm3`, `GroupElement`, `Group` | `S::G` with `site_act`, `token_act`, `layer_act` | one group, three actions |
| `kappa_literal`, `kappa_fast` | `kappa` (with the fast path as its implementation) | one canonical form: the minimum of the orbit |
| `Stabilizer` (by size) | the conjugacy class `U1…U10` of the stabilizer | orbit types need the class, not the size |
| `Cell` (`PP`, `Pp`, `pP`, `Ap`) | a name without "cell" (to be chosen) | "cell" is reserved for the lateral cell |
| `k` for the number of layers (README, docs) | `n` | `k` is the period of a periodic stack |
| "symmetry module", `StackingMode` | `Spec` | Strata's name for the data of a cell and its group |

**Status (`0.2.0-dev`):** every rename above is done. `Cell` became
`WordClass` and was then removed (2026-12-17) until Strata formalizes
the word classes; the stabilizer is classified by its class `U1…U10`;
the element classes are named `e, v, tau, tau_v, omega, omega_v`; the
hand-written counts are gone (the tests read `strata-jam.json`, copied
to `crates/laminar-core/tests/data/`). Laminar now uses Strata's left
action. See `docs/architecture.md` for the module map.

The known discrepancies of Laminar v0.1.0 are listed in
`notes/laminar/README.md`:
- `Stabilizer` classifies by size;
- `is_buckled` is `false` for Janus 1H and is unused;
- the counts are duplicated by hand in `children.rs`;
- the element classes have no names: use `e, v, tau, tau_v, omega,
  omega_v`.

**A convention to check:** Strata's action is a left action,
`(g · c)[i][j] = token_act(g)(c[layer_act(g, n)⁻¹(i)][site_act(g)⁻¹(j)])`.
Laminar's `Perm3(p)` maps `row'[i] = row[p[i]]`, which is the action of
`p⁻¹`. Conjugacy classes and subgroups are unaffected; the fixed points of
one given element are not.

## 6. The order of work

Follow the stages of `docs/laminar/BLUEPRINT.md` (§8 there):
1. vocabulary;
2. generic core with JAM as the first instance;
3. counting by profiles;
4. the other cells;
5. adjacency (close packing);
6. periodic chains (polytypes);
7. kinds of layer.

Each stage ends when its tests pass against Strata's values. When a stage
needs data that `strata-jam.json` does not have yet, ask the maintainer to
extend `Export.lean`.

## 7. When Strata changes

- New results or renames in Strata: regenerate the JSON, copy it, and
  check `docs/NOTATION.md` for new or changed names.
- When Strata and Laminar disagree on a number, Strata's theorem is the
  reference. When they disagree on a name, `docs/NOTATION.md` is.
