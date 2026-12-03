# Architecture

Laminar is a Cargo workspace. Its core implements the definitions of
**Strata** (Lean 4); its tests check Strata's numbers
([`strata.md`](strata.md)). Names follow Strata's `docs/NOTATION.md`.

## Crates

| crate | role | depends on |
|---|---|---|
| `laminar-core` | columnar G-sets: every definition, every count | `num-bigint`, `rayon` (optional, default) |
| `laminar-io` | reference cells; CIF, POSCAR, extended XYZ | core |
| `laminar-cli` | the `laminar` binary | core, io |
| `laminar-py` | Python bindings (PyO3, feature `python`) | core, io |
| `laminar-markov` | sampling (stub) | core |
| `skeleton` | walking skeleton (chain → κ → CIF) | core, io |

## `laminar-core`, module by module

| module | what | Strata |
|---|---|---|
| `group` | `FiniteGroup` (from a multiplication, axioms checked), permutations, `Dihedral` | Mathlib groups, `DihedralGroup` |
| `subgroups` | subgroups as bit sets, classes of conjugate subgroups, table of marks | `Framework/SubgroupLattice.lean`, `Burnside/SubgroupClasses.lean` |
| `token` | `Token` = `+0`, `+a`, `-a`, `*a`, `(+a-b)`; sign; order | `Instances/JAM/Tokens.lean` |
| `spec` | trait `Spec` (`site_act`, `token_act`, `layer_act`, `flips`); `ColumnarSpec`; flip specs | `Framework/Spec.lean`, `ProductSpec.lean`, `Flip.lean` |
| `chain` | `Chain<S>`: rows, columns; syntaxes rows / columns / positions | `S.Chain n`, `Chain.column` |
| `row_system` | `RowSystem::generated`, kinds, action tables on row indices | `RowSystem.generated` |
| `canonical` | κ (least chain of the orbit, `chainLexLe`), orbit, stabilizer; κ by the Product and Column theorems | `Framework/Canonical.lean`, `Product.lean`, `Columns.lean` |
| `augment` | enumeration by canonical augmentation (canonical parent, fiber) | *Growing as Pruning* |
| `counting` | profiles, Burnside, fixed points by class, marks, orbit types, achiral, chiral pairs | `Framework/Flip.lean`, `Alphabets/Chirality.lean`, `OrbitTypes.lean` |
| `adjacency` | invariant rules between adjacent layers; fixed points by walks | `Framework/Adjacency.lean`, `Walks.lean` |
| `periodic` | periodic chains; `D_k ×_ε G` and `C_k × G⁺`; fixed points by twisted blocks and cut-open reflections | `Framework/AdjacencyPeriodic.lean`, `PeriodicWalks.lean` |
| `kinds`, `poly` | heterostacks; composition polynomials | `Framework/Kinds.lean`, `AdjacencyKinds.lean` |
| `instances` | JAM, square, rectangle, PbO type, close packing; `InstanceId::parse` | `Instances/` |
| `words` | words of JAM chains and their classes `PP`, `Pp`, `pP`, `Ap` | *Stacking as Words* |

## Design

1. **A spec is a value** (Strata ADR-0015): `ColumnarSpec` holds the group
   table and the three actions; instances build it at run time. The
   algorithms are generic over the `Spec` trait.
2. **One group, three actions** (ADR-0016): the PbO-type cell needs it
   (`C₂z` fixes every site and token but is not the identity).
3. **Rows are interned.** A `RowSystem` numbers the valid rows and
   tabulates `g · row` for every `g`; chains in the algorithms are
   `Vec<u16>` of row indices, decoded to tokens only for input and output.
4. **Two independent computations of every number**: counting (Burnside
   through the profile, walks, polynomials; exact `BigUint`) and
   enumeration (canonical augmentation). Tests compare both with
   Strata's export.
5. **Strata's left action**:
   `(g · c)[i][j] = token_act(g)(c[layer_act(g)⁻¹(i)][site_act(g)⁻¹(j)])`;
   elements are written by the cycles of `site_act` and `v` when they
   turn the stack over (`(0 1)v`; `sr1` for the dihedral cells), and
   named by Strata's classes where it names them (`tau_v`, `U4`).
6. **Parallelism**: enumeration splits the augmentation tree across cores
   (`rayon`, feature `parallel`, on by default).
