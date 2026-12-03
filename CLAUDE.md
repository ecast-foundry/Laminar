# Laminar

Laminar is being rebuilt on **Strata** (`~/Labs/Strata`, Lean 4), the
certified reference for its concepts and numbers. Read
[`docs/strata.md`](docs/strata.md) before naming, designing or testing
anything: it says where Strata is, what to read there
(`docs/NOTATION.md`, `docs/laminar/BLUEPRINT.md`), how to get the reference
data, and which Laminar names change.

Rules:

- Use Strata's vocabulary (`docs/NOTATION.md`), in snake_case. The two
  levels are distinct:
  - physical: site, layer, stack, material;
  - written: column, token, row, chain.
- `n` is the number of layers and `k` the period of a periodic stack.
- Follow the stages of the blueprint; each stage ends with tests against
  Strata's values (`strata-jam.json`), never against hand-written arrays.
- Strata is read-only from here. Never edit, commit to or build Strata
  from a Laminar session, except to regenerate the reference data with the
  memory-capped command in `docs/strata.md`. Report problems in Strata to
  the maintainer.
- When Strata and Laminar disagree on a number, Strata's theorem is the
  reference; when they disagree on a name, `docs/NOTATION.md` is.
