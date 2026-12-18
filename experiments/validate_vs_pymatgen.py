#!/usr/bin/env python3
"""External validation of Laminar's structures with pymatgen.

For each (option, n), every material of `n` layers is exported to CIF (a
slab, as `laminar materials -e cif` writes it) and checked:

1. **Parse.** pymatgen reads every CIF.
2. **Formula.** Every CIF has the composition of `n` layers.
3. **Orbit.** Every chain of the orbit of a material gives the same
   structure as its canonical chain, up to an isometry (StructureMatcher
   with tight tolerances). This is what can go wrong: a group element of
   the spec that the geometry does not realize as an isometry would give
   two different structures for one material.

Checks 1–3 fail the run. Then, for information only:

4. **Joins.** How many groups pymatgen makes of the materials, with the
   same tight matcher. Fewer groups than materials means that two
   materials give isometric structures: a symmetry outside the group of
   the spec (for example a translation of the whole stack in the plane).
   It is reported, not failed: the count of materials is Strata's
   theorem, the structures are only one geometric realization.

Usage (with the module built: `maturin develop` in crates/laminar-py):
    python3 experiments/validate_vs_pymatgen.py

Exit code: 0 if checks 1–3 pass in every case, 1 otherwise.
"""

import sys
import time
import warnings
from collections import Counter

import laminar
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

# pymatgen warns about the CIF parser API and the P 1 symmetry; not ours to fix.
warnings.filterwarnings("ignore", module=r"pymatgen(\..*)?")

# d = c / 2 of the bulk 2-layer polytype. Planar options: +j sits in the
# plane, the heights are not used.
CELLS = {
    "PL":      dict(a=2.46, d=3.35, z_up=0.0,  z_down=0.0,   species_map={"j": "C"}),
    "BPL":     dict(a=2.50, d=3.33, z_up=0.0,  z_down=0.0,   species_map={"j": "B", "k": "N"}),
    "BU":      dict(a=3.30, d=5.25, z_up=0.50, z_down=-0.50, species_map={"j": "P"}),
    "BBU":     dict(a=3.50, d=6.00, z_up=0.50, z_down=-0.50, species_map={"j": "B", "k": "N"}),
    "OneH":    dict(a=3.16, d=6.15, z_up=1.56, z_down=-1.56, species_map={"j": "Mo", "k": "S"}),
    "OneT":    dict(a=3.16, d=6.15, z_up=1.56, z_down=-1.56, species_map={"j": "Mo", "k": "S"}),
    "Janus1H": dict(a=3.20, d=6.25, z_up=1.60, z_down=-1.60, species_map={"j": "Mo", "k": "S", "l": "Se"}),
    "Janus1T": dict(a=3.20, d=6.25, z_up=1.60, z_down=-1.60, species_map={"j": "Mo", "k": "S", "l": "Se"}),
}

PER_LAYER = {
    "PL":      Counter({"C": 2}),
    "BPL":     Counter({"B": 1, "N": 1}),
    "BU":      Counter({"P": 2}),
    "BBU":     Counter({"B": 1, "N": 1}),
    "OneH":    Counter({"Mo": 1, "S": 2}),
    "OneT":    Counter({"Mo": 1, "S": 2}),
    "Janus1H": Counter({"Mo": 1, "S": 1, "Se": 1}),
    "Janus1T": Counter({"Mo": 1, "S": 1, "Se": 1}),
}

# Chains of one orbit give exactly isometric structures (up to rounding),
# so the matcher can be tight.
MATCHER = StructureMatcher(
    primitive_cell=False, scale=False, attempt_supercell=False,
    ltol=0.01, stol=0.01, angle_tol=0.5,
)


def structure(chain, cell) -> Structure:
    return Structure.from_str(chain.to_cif(cell), fmt="cif")


def formula(s: Structure) -> Counter:
    return Counter({str(el): int(round(x)) for el, x in s.composition.items()})


def run_one(option: str, n: int) -> dict:
    cell = laminar.ReferenceCell(**CELLS[option])
    expected = Counter({k: v * n for k, v in PER_LAYER[option].items()})
    problems = []
    canon = []
    orbit_chains = 0
    for chain in laminar.Instance(option).materials(n):
        try:
            s = structure(chain, cell)
        except Exception as e:
            problems.append(f"parse {chain.rows}: {e}")
            continue
        if formula(s) != expected:
            problems.append(f"formula {chain.rows}: {dict(formula(s))}")
        for member, elements in chain.orbit():
            orbit_chains += 1
            if not MATCHER.fit(s, structure(member, cell)):
                problems.append(
                    f"orbit {chain.rows}: {member.rows} ({', '.join(elements)}) "
                    "is not isometric to it"
                )
        canon.append(s)
    groups = len(MATCHER.group_structures(canon)) if canon else 0
    return {
        "materials": len(canon),
        "orbit_chains": orbit_chains,
        "groups": groups,
        "problems": problems,
    }


def main() -> int:
    cases = [(opt, 2) for opt in CELLS] + [
        (opt, 3) for opt in ["PL", "BU", "OneH", "Janus1H"]
    ]
    print(f"[pymatgen] {len(cases)} cases\n")
    print(f"{'option':8} {'n':>2} {'materials':>9} {'orbit chains':>12} "
          f"{'pymatgen groups':>15}  checks 1-3")
    print("-" * 66)
    failures = 0
    joined = 0
    for option, n in cases:
        t0 = time.time()
        try:
            r = run_one(option, n)
        except Exception as e:
            print(f"{option:8} {n:>2} ERROR: {e}")
            failures += 1
            continue
        ok = not r["problems"]
        failures += not ok
        joined += r["groups"] < r["materials"]
        print(f"{option:8} {n:>2} {r['materials']:>9} {r['orbit_chains']:>12} "
              f"{r['groups']:>15}  {'OK' if ok else 'FAIL'}  ({time.time() - t0:.1f}s)")
        for p in r["problems"][:5]:
            print(f"    {p}")
    print()
    if joined:
        print(f"[pymatgen] {joined} case(s) where pymatgen joins materials "
              "(information, see the docstring).")
    if failures == 0:
        print(f"[pymatgen] checks 1-3 pass in all {len(cases)} cases.")
        return 0
    print(f"[pymatgen] {failures} case(s) FAIL.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
