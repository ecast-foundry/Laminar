# Sandwich — a viewer of `.sandwich` files

A prototype. It shows one material of Laminar (a `.sandwich` file,
`docs/sandwich-format.md`) and moves it by the elements of its group: the
motion of `g` carries the chain shown onto `g · c`, another chain of its
orbit, or onto itself when `g` is in its stabilizer.

```sh
laminar chain "+0*j(+k-k)/*j(+k-k)+0" -o OneH -e sandwich \
    --reference-cell examples/MoS2_1H.toml > bilayer.sandwich
python3 -m http.server -d viewer 8000     # then open http://localhost:8000
```

Twenty-five examples cover every family of Laminar:
- planar and buckled layers (graphene, h-BN, silicene);
- TMDs (MoS₂ 2H and 3R, TiS₂ 1T, Janus MoSSe);
- close packing (Cu fcc and hcp);
- illustrative square and rectangular cells;
- PbO-type FeSe (shifted, Janus FeSe/FeTe, Fe displaced: polar and
  antipolar);
- a heterostack, MoS₂ on Janus WSSe (`laminar hetero -e sandwich`);
- the five MoS₂ 1H bilayers, all of them, to compare.

`examples/make.sh` regenerates them from the cells in `examples/cells/`.
Open another file with the button or drop it on the window. Opened from
`file://`, the page works too, but the bundled examples do not load. Three.js
comes from a CDN (jsDelivr, pinned to 0.170.0), so the first load needs a
network connection.

What it does:

- **The group, by class.** A click animates the motion of the element; the
  status line says what the element is and how it is drawn.
  Elements in the stabilizer of the chain shown have a gold border; those
  that turn the stack over have `↕`. Hovering shows the symmetry element:
  - an axis, in blue;
  - a mirror plane, in violet;
  - an inversion center, as a point;
  - a screw or glide translation, as an arrow.
- **The trail.** What was applied, from which chain, and the product. The
  action is on the left: after `g₁, …, gₘ` from the start `c₀`, the chain
  shown is `h · c₀` with `h = gₘ ⋯ g₁`. Each step lists its element, the
  members it went from and to, and `h` after it. Being back at the *chain*
  `c₀` only needs `h` in `Stab(c₀)`; `h = e` means more, every layer in its
  place (see the letters). On the buttons, `h` marks the product and `⟲` its
  inverse. *Deshacer* applies the inverse of the last element, *Volver a c₀*
  applies `h⁻¹`, and *Empezar aquí* makes the chain shown the new `c₀`.
  The pure part is `trail.js`, tested in `test/trail.test.mjs`.
- **One element, from the chain shown.** Hovering shows its order and the
  chains its powers go through, e.g. `0 → 4 → 3 → 0 → …`. The chain comes
  back after `p` steps, where `gᵖ` fixes it; `h` comes back only after the
  order. The gold borders are the stabilizer of the chain *shown*, so they
  move with it: `Stab(h · c₀) = h · Stab(c₀) · h⁻¹`.
- **The orbit.** A click goes to that chain by an element of the group
  (`g = e_k · h⁻¹`, with `h` the element that took the given chain to the
  one shown).
- **Compare.** A second material is drawn on the right: another chain of
  the orbit, an example or a file, and any member of its orbit. The panel
  says whether the two are identical, equivalent (and by which element:
  *Apply g* carries the material shown onto the other) or inequivalent,
  i.e. different materials. Chains are compared by their atoms, so `*j`
  and `*Mo` written for the same atom agree. Materials of another
  instance, number of layers or reference cell are not compared.
- **Layers.** A layer keeps a letter (A, B, …) that travels with it. After
  a flip, A is on top. Layers can be hidden, and *Ensamblar* drops them in
  one by one.
- **The view:**
  - color by species or by layer;
  - in-plane replicas, atom size, bonds (different species, same layer,
    `1.15 (r₁ + r₂)`), the cell;
  - the **columns**: an axis through each site, across the stack (column
    `j` of the chain, from `cell.sites`), dashed, in the colour of its
    site, numbered `0, 1, 2, …` as in the labels of the elements; seen
    from above, a ring per site, so that empty sites (the centre of a
    hexagon of graphene) are seen too;
  - perspective or orthographic projection, dark background;
  - views along `a`, `b`, `c`: they are projections, so they switch to
    the orthographic camera, and the cell is drawn as the polygon of the
    projection (the parallelogram `a, b` from above; `b` or `a` by the
    height of the stack from the side), over the atoms. In perspective
    the cell is a box. For a slab the cell is drawn with the height of
    the stack, not with its vacuum;
  - labels: the letter of each layer, the element symbols of one cell, or
    both; they are drawn on top, so they are never hidden;
  - shading by ambient occlusion (GTAO), on by default: atoms shade each
    other where they nestle, as in a photograph of a ball model. The
    picture is supersampled (drawn at least twice as fine as the screen),
    so the shading has no grain and the edges no steps;
  - lines (cell, columns) keep their width on the screen and in exports.
- **Export.** A PNG at ×2, ×3, ×4 or ×6 the size on screen, itself drawn
  twice as fine and averaged down; by default with a transparent
  background and cropped to what is drawn (its alpha), with a small
  margin. WebM video of the canvas, for talks and videos.

How a motion is drawn (`motion.js`, tested in `test/`): in three
dimensions, and without flattening anything.

- **First, a proper motion**, rigid all along: a turn, a screw or a slide
  about an axis near the structure, shown in blue, with the translation as
  an orange arrow.
- **Then, for an improper element, a mirror in a vertical plane**, shown
  faintly in violet where it is. No rigid path reaches a mirror image, but
  a vertical mirror keeps heights. So **each layer, rigid, slides in its
  plane onto its place in the image**, turning about `z` too if it must.
  Its bonds neither stretch nor break, and nothing fades or flattens. This
  works when each layer has a vertical mirror or glide of its own, as every
  layer of every instance does (tested on all 218 mirrors of the examples).
  If a layer could not move this way, its atoms would slide one by one.
- **Turning the stack over** is a turn of 180° about an axis in the plane.
  For example, `m_z = m_y · C₂x`: the stack turns over about `x`, then it
  is reflected in the plane ⊥ `y`. The rotoinversions `-1`, `-4` and `-6`
  are drawn the same way.

The structure stays where the motion leaves it, and it does not wander.
A motion is defined only up to lattice translations, so among them each
motion (and each layer, in a mirror) takes the one that ends nearest
*home*, the centre of the patch as first drawn. The structure never ends
farther than about half a cell from home, however many elements are
applied; `test/drift.test.mjs` replays 60 random ones on every example. Its atoms are exactly those
of `g · c`, up to lattice translations, matched atom by atom. The camera
does not move. *Reacomodar réplicas* redraws the patch inside the cell.
Each test checks, for every element of every bundled example, that the
proper part is rigid and that the end point is the map of the file.

**Displaced atoms** (`*a@d`):

- a red arrow on each atom shows its displacement `d`;
- *Exagerar* (×1 to ×10) magnifies the displacement;
- from ×2 on, a grey ghost marks the site the atom left.

```sh
cd viewer && node --test test/*.test.mjs
```

The interface is in Spanish and English (the ES/EN buttons, or `?lang=en`). The words are in `i18n.js`, and a test checks that both languages have every key the page uses.
