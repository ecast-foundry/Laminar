# The `.sandwich` format (version 1)

A `.sandwich` file holds one **material**: a chain up to the symmetries of
its spec, with what a viewer needs to show it without Laminar. That covers
the structure, the group, the rigid motion of each element, and every chain
of its orbit. CIF and POSCAR describe one structure. A CIF may list the
symmetry operations of the crystal (its own stabilizer), but not how the
elements of `G` carry one chain to *another* chain of its orbit. It also
does not record the turning over of the stack, nor layers, sites and tokens.

Written by `laminar chain|orbit|materials … -e sandwich --reference-cell
CELL` and by `Chain.to_sandwich(cell, mode="slab")` in Python, from
`laminar_io::to_sandwich`. Polytypes are not written this way: their group
is `D_k × G`, not `G`.

## Promise

For every element `g` (index `i`) and every member `k` with
`i ∈ members[k].elements`:

```text
group.elements[i].frac  ·  (atoms of members[given])  =  atoms of members[k]
```

in fractional coordinates, modulo lattice translations in the plane, with
species matched. `laminar-io/tests/sandwich.rs` checks this for every
instance, as a slab and as bulk. A viewer can therefore animate the motion
of `g` on the given chain and land exactly on `g · c`.

## Schema

```text
{
  "format": "sandwich", "version": 1, "generator": "Laminar 0.2.0-dev", "title": …,
  "instance": {name, description, spec, sites, placement: "signed" | "planar",
               kinds?: [names of the kinds of layer, for a heterostack]},
  "group": {
    "order": |G|,
    "mul": [[index of g_i · g_j]],
    "elements": [{
      "label": "r1", "class": "C4", "flips": bool,
      "site_act": [s_g(0), …], "inverse": index,
      "op": {"symbol": "1" | "2" | "3" | "4" | "6" | "-1" | "m" | "-3" | "-4" | "-6",
             "order"?, "axis"? (rotations, rotoinversions), "normal"? (mirrors)},
      "frac": 4×4 affine map on fractional coordinates,
      "cart": 4×4 affine map on Cartesian coordinates (Å) of this cell
    }]
  },
  "cell": {lattice, mode: "slab" | "bulk", layers, a, b, c, gamma,
           vectors (rows a, b, c, Å), spacing: {uniform: d}, vacuum, shift,
           sites: [[x, y], …]},
  "material": {n, given, canonical: 0, orbit_size, stabilizer: [indices], achiral},
  "members": [{
    "chain": rows syntax, "columns": columns syntax,
    "elements": [i such that g_i · given = this member],
    "atoms": [{species, layer, site, token, frac: [x, y, z], cart: [x, y, z]}]
  }]
}
```

- `cell.sites[j]` is the fractional in-plane position of site `j`, that
  is, of column `j` of the chains, empty sites included (graphene leaves
  one of its three sites empty in every layer). The elements move the
  sites as `site_act` says: `frac` maps site `j` onto site `site_act[j]`
  up to a lattice translation (`laminar-io/tests/sandwich.rs`). A viewer
  draws the columns from it. Files written before it lack the field; a
  reader can recover the occupied sites from the atoms (`site`, `frac`).
- `members` is the orbit in increasing order, so `members[0]` is the
  canonical form κ. `given` is the chain the file was written for.
- The `elements` of the members form a partition of the group into left
  cosets of the stabilizer: `orbit_size · |stabilizer| = order`.
- `op` names the linear part in Cartesian axes (Hermann–Mauguin). Turning
  the stack over is `z ↦ −z` about the middle of the cell (`m` with normal
  `z` when nothing else moves). The in-plane translation is in `frac` and
  `cart`.
- **Ambiguous motions.** When several motions move the sites alike, the
  file keeps the one that carries the atoms of every row of the instance.
  Among those it keeps the one needing the least lattice translation.
  Example: on the PbO-type cell, `C₂z` is a half turn when Fe is displaced
  (`*Fe@+x`); on vertical layers it moves no atom, and the file keeps the
  identity.

## Versions

- 1 (Laminar 0.2.0-dev): first version.
