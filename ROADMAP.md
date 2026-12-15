# Roadmap

## v0.1.0 (released) — JAM on the honeycomb lattice
- Parser for the 8 JAM options, canonicalization, canonical augmentation,
  word classes, CIF export, CLI, Python bindings.

## v0.2.0 (in progress, `0.2.0-dev`) — Rebuilt on Strata
- Generic core of columnar G-sets (Strata's blueprint, stages 1–7):
  vocabulary, specs and row systems, counting by profiles, the square,
  rectangular and PbO-type cells, adjacency (close packing), periodic
  chains (polytypes), kinds of layer (heterostacks).
- Rows and JAM columns syntaxes; export of one chain and listing of its
  orbit; POSCAR and extended XYZ.
- Tests read every count from Strata's export (`strata-jam.json`),
  including the square, rectangular and PbO-type cells.
- Sampling over the orbit space (`laminar-markov`, `laminar sample`), with
  R̂, ESS and a check of the orbit types against the exact counts.
- PbO-type layers with Fe displaced in the plane (polar and antipolar).
- The `.sandwich` format and its viewer (`viewer/`).

## Coverage of the theory

What Strata proves about columnar `G`-sets and Laminar does not compute
yet (reviewed 2026-12-15, Strata `803633f`). The blueprint's stages cover
the study of a *given* instance; these items are about making instances
and comparing them.

1. **Comparing `G`-sets** (`Alphabets/Marks.lean`, `Equivalence.lean`,
   `Framework/Twist.lean`). Are two options the same configuration space,
   or do they only have the same counts?
   - Same group: equal orbit types for a given `n` decide it (Marks Lemma).
     `count --types` already prints them; a function and a command are
     missing. Tests: the isomorphic JAM options, and BPL ≅ BU iff `n` is
     even.
   - Up to an automorphism of `G` (a twist): polar and antipolar PbO
     layers, `sq:adjP` and `sq:diagB`, the rectangular pairs.
2. **Instances defined by the user.** `ColumnarSpec::new` and
   `RowSystem::generated` are general, but the CLI and Python only accept
   the built-in names (`hetero --kind` also takes a base row, on the JAM
   cell and with at least two kinds). Missing: a file with the sites, the generators of the
   group and their actions, the base rows and the adjacency rule. Test:
   rewrite the built-in instances as files and get the same counts.
3. **Theory of alphabets** (`Strata/Alphabets/`).
   - The space of rules (`RowOrbits.lean`): list every row orbit of an
     alphabet with its composition, stabilizer and chirality, and choose
     valid rows from them. Test: the eight JAM options.
   - The minimal alphabet (`Minimal.lean`): tokens interchangeable in every
     context. Test: JAM options 1–6 and 8 are minimal, option 7 is not.
   - Slot models (`Slots.lean`, `VerticalSlots.lean`): `Token` is fixed to
     one height on each side of the plane and the four directions of the
     square lattice. Several heights need a general alphabet; wait for a
     material that asks for it.
4. **Polytypes by type.** `periodic` counts and lists polytypes, without
   their chirality or orbit types. Strata has them for periodic stacks of
   two choices (`Test/StackChirality.lean`, `Test/StackTypes.lean`), not for
   close packing.
5. **A chosen subgroup.** `ColumnarSpec::restrict` is only reachable through
   `hetero --substrate`; counting and listing under any subgroup (`G⁺`, a
   layer group) is missing.

The twists of item 1 and the whole of item 3 need new blocks in Strata's
export before their tests can be written. Open in Strata as well:
composition polynomials with a rule that depends on the kinds of layer,
layers of several sublayers, supercells.

## Next
- The coverage items above, in that order.
- `sample`: export of the structures drawn (`-e`), Boltzmann weights
  (`spec/mcmc_design.md`, Q1).
- A distance between layers that depends on the pair (`Spacing`).
- Release of v0.2.0: merge, tag, Zenodo, crates.io and PyPI.
- DFT case study; software paper.
