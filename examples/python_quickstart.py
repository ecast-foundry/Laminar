"""Laminar Python quickstart.

Requires: `maturin develop --release` from `crates/laminar-py/`.
"""

import laminar

print(f"Laminar version: {laminar.__version__}")

# 1. Count materials (exact, by Burnside; any n)
print(f"\nPL n=6: {laminar.materials(n=6, option='PL', count=True)} materials")
print(f"Janus1T n=30: {laminar.materials(n=30, option='Janus1T', count=True)} materials")

# 2. The materials of n layers, one canonical chain each, in both syntaxes
oneh = laminar.Instance("OneH", atoms=["Mo", "S"])
print(f"\n{oneh}: n=2")
for m in oneh.materials(2):
    print(f"  rows {m.rows:28}  columns (JAM) {m.columns}")

# 3. One chain: canonical form, stabilizer, chirality
c = laminar.chain("*j+0(+k-k)/+0*j(+k-k)", option="OneH")
print(f"\n{c.rows}: κ = {c.canonical().rows}, g = {c.to_canonical}")
print(f"stabilizer: {c.stabilizer()}")

# 4. Its whole orbit, with the group elements that produce each chain
for chain, elements in c.orbit():
    print(f"  {chain.columns:28} {', '.join(elements)}")

# 5. Counts as in Strata's export
print(f"\nBU n=5: {laminar.Instance('BU').counts(5)}")

# 6. Close-packed polytypes of period 6
for p in laminar.Instance("cp").polytypes(6):
    print(f"  {p['chain']} = {p['abc']}  Hägg {p['hagg']}  period {p['minimal_period']}")

# 7. Export a structure
cell = laminar.ReferenceCell(a=3.16, d=6.15, z_up=1.56, z_down=-1.56,
                             species_map={"j": "Mo", "k": "S"})
print("\nPOSCAR:")
print(c.export(cell, "poscar"))                 # a slab; mode="bulk" for a crystal
