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

## Next
- Sampling over the orbit space (`laminar-markov`, `spec/mcmc_design.md`)
  and the `sample` command.
- The PbO model with lateral displacements (polar and antipolar layers).
- DFT case study; software paper; crates.io and PyPI.
