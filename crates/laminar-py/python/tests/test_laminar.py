"""Tests for the laminar Python bindings."""

import laminar
import pytest


def mos2_cell():
    return laminar.ReferenceCell(
        a=3.16, d=6.15, z_up=1.56, z_down=-1.56,
        species_map={"j": "Mo", "k": "S"},
    )


# ---------- module ----------


def test_version():
    assert laminar.__version__
    assert laminar.version() == laminar.__version__


def test_modules():
    mods = laminar.modules()
    assert "PL" in mods["options"]
    assert "sq:adjP" in mods["options"]
    assert "cp" in mods["options"]
    assert mods["syntaxes"] == ["rows", "columns", "positions"]
    assert "cif" in mods["export_formats"]


# ---------- materials ----------


def test_materials_count():
    assert laminar.materials(n=6, option="PL", count=True) == 70
    assert laminar.materials(n=2, option="OneH", count=True) == 5
    assert laminar.materials(n=4, option="OneH", count=True) == 120


def test_materials_count_is_exact_beyond_64_bits():
    big = laminar.materials(n=40, option="Janus1T", count=True)
    assert isinstance(big, int)
    assert big > 2**64


def test_materials_lists_chains():
    chains = laminar.materials(n=2, option="PL")
    assert len(chains) == 2
    assert all(isinstance(c, str) for c in chains)


def test_materials_columns_and_atoms():
    chains = laminar.materials(n=2, option="OneH", syntax="columns", atoms=["Mo", "S"])
    assert "+0+0/*Mo*Mo/(+S-S)(+S-S)" in chains


def test_materials_unknown_option():
    with pytest.raises(ValueError, match="unknown option"):
        laminar.materials(n=2, option="XYZ", count=True)


# ---------- compare ----------


def test_compare_equivalent():
    result = laminar.compare(["+0+j+j", "+j+0+j"], option="PL")
    assert result["equivalent"] is True
    assert len(result["orbits"]) == 1


def test_compare_non_equivalent():
    result = laminar.compare(["+0+j+j/+j+0+j", "+0+j+j/+0+j+j"], option="PL")
    assert result["equivalent"] is False
    assert len(result["orbits"]) == 2


def test_compare_invalid_chain():
    with pytest.raises(ValueError, match="chain"):
        laminar.compare(["invalid"], option="PL")


# ---------- Chain ----------


def test_chain_both_syntaxes():
    c = laminar.chain("*j+0(+k-k)/+0*j(+k-k)", option="OneH")
    assert c.n == 2
    assert c.rows == "*j+0(+k-k)/+0*j(+k-k)"
    assert c.columns == "*j+0/+0*j/(+k-k)(+k-k)"
    same = laminar.chain(c.columns, option="OneH", syntax="columns")
    assert same == c


def test_chain_canonical_and_stabilizer():
    c = laminar.Chain.parse("*j+0(+k-k)/+0*j(+k-k)", "OneH")
    k = c.canonical()
    assert k.rows == "+0*j(+k-k)/*j+0(+k-k)"
    assert k.is_canonical and not c.is_canonical
    assert c.equivalent(k)
    st = c.stabilizer()
    assert st["class"] == "U4"
    assert st["orbit_size"] == 6 == c.orbit_size
    assert c.achiral


def test_chain_orbit():
    c = laminar.chain("+0*j(+k-k)/*j(+k-k)+0", option="OneH")
    members = c.orbit()
    assert len(members) == 12
    assert members[0][0] == c.canonical()
    assert all(m.equivalent(c) for m, _ in members)
    assert sum(len(els) for _, els in members) == 12


def test_orbit_function_in_columns():
    members = laminar.orbit("+0+j+j", option="PL", to="columns")
    assert len(members) == 3
    assert all(len(text.split("/")) == 3 for text, _ in members)


def test_chain_word():
    c = laminar.chain("*j+0(+k-k)/*j+0(+k-k)", option="OneH")
    assert c.word == [0, 0]
    assert c.word_class == "PP"
    assert c.word_period == 1


def test_chain_invalid():
    with pytest.raises(ValueError, match="row"):
        laminar.chain("invalid", option="PL")
    with pytest.raises(ValueError, match="not a valid row"):
        laminar.chain("+0*j(+k-k)", option="PL")


# ---------- Instance ----------


def test_instance_counts_match_strata_shape():
    bu = laminar.Instance("BU")
    assert (bu.group_order, bu.q, bu.sites) == (12, 6, 3)
    c = bu.counts(5)
    assert c["orbits"] == 666
    assert c["achiral"] + c["chiral_pairs"] == c["orbits"]
    assert sum(c["orbit_types"].values()) == c["orbits"]
    assert bu.count(5, method="enumeration") == 666


def test_instance_materials_are_canonical():
    oneh = laminar.Instance("OneH")
    ms = oneh.materials(3)
    assert len(ms) == oneh.count(3)
    assert all(m.is_canonical for m in ms)


def test_close_packing_and_polytypes():
    cp = laminar.Instance("cp")
    assert cp.rule
    assert cp.count(8) == 36
    ps = cp.polytypes(6)
    assert len(ps) == cp.count_polytypes(6) == 4
    assert {p["minimal_period"] for p in ps} == {2, 3, 6}
    assert {"ABABAB", "ABCABC"} <= {p["abc"] for p in ps}
    assert cp.count_polytypes(6, polar=True) >= len(ps)


def test_other_cells():
    assert laminar.Instance("sq:adjP").group_order == 16
    assert laminar.Instance("rect:longB").group_order == 8
    fese = laminar.Instance("pbo:fese")
    assert fese.group_order == 64
    assert fese.count(4) == 24


def test_group_tables():
    jam = laminar.Instance("PL")
    assert list(jam.element_classes()) == sorted(["e", "v", "tau", "tau_v", "omega", "omega_v"])
    names = [n for n, _, _ in jam.subgroup_classes()]
    assert names == [f"U{i}" for i in range(1, 11)]
    marks = jam.table_of_marks()
    assert marks[0][0] == 12


# ---------- ReferenceCell and export ----------


def test_reference_cell_constructor():
    cell = mos2_cell()
    assert cell.a == 3.16 and cell.b == 3.16
    assert cell.lattice == "hexagonal"
    assert cell.species_map["j"] == "Mo"
    assert cell.d == 6.15 and cell.vacuum == 15.0
    # c of a known polytype: 2H-MoS2 has two layers per period.
    assert laminar.ReferenceCell(a=3.16, c=12.30, layers=2, z_up=1.56, z_down=-1.56).d == 6.15
    with pytest.raises(ValueError):
        laminar.ReferenceCell(a=3.16, c=12.30, z_up=1.56, z_down=-1.56)
    with pytest.raises(TypeError):
        laminar.ReferenceCell(3.16, 12.30, 1.56, -1.56)  # the old positional form


def test_reference_cell_from_toml(tmp_path):
    p = tmp_path / "cell.toml"
    p.write_text('a = 3.77\nd = 5.52\nz_up = 1.47\nz_down = -1.47\nlattice = "square"\n')
    cell = laminar.ReferenceCell.from_toml(str(p))
    assert cell.lattice == "square"


def test_chain_to_cif():
    c = laminar.chain("*j+0(+k-k)", option="OneH")
    cif = c.to_cif(mos2_cell())
    assert "_cell_length_a" in cif
    assert sum(1 for l in cif.splitlines() if l.startswith("Mo")) == 1
    assert sum(1 for l in cif.splitlines() if l.startswith("S")) == 2


def test_chain_export_formats_with_named_atoms():
    c = laminar.chain("*Mo+0(+S-S)/+0*Mo(+S-S)", option="OneH", atoms=["Mo", "S"])
    cell = laminar.ReferenceCell(a=3.16, d=6.15, z_up=1.56, z_down=-1.56)
    poscar = c.export(cell, "poscar")
    assert poscar.splitlines()[5].split() == ["Mo", "S"]
    xyz = c.export(cell, "xyz")
    assert xyz.splitlines()[0] == "6"


def test_fese_on_square_lattice():
    c = laminar.chain("*Fe+Se*Fe-Se", option="pbo:fese")
    cell = laminar.ReferenceCell(a=3.77, d=5.52, z_up=1.47, z_down=-1.47, lattice="square")
    cif = c.to_cif(cell)
    assert "_cell_angle_gamma  90.0000" in cif


def test_to_ase():
    pytest.importorskip("ase")
    c = laminar.chain("*j+0(+k-k)/+0*j(+k-k)", option="OneH")
    atoms = c.to_ase(mos2_cell())
    assert atoms.get_chemical_formula() == "Mo2S4"
    assert list(atoms.pbc) == [True, True, False]
    bulk = c.to_ase(mos2_cell(), mode="bulk")
    assert list(bulk.pbc) == [True, True, True]
    assert abs(bulk.cell.lengths()[2] - 12.30) < 1e-9


def test_slab_and_bulk():
    c = laminar.chain("*j+0(+k-k)/+0*j(+k-k)", option="OneH")
    slab = c.to_cif(mos2_cell())
    assert "# slab of 2 layers" in slab
    assert "_cell_length_c     24.2700" in slab
    bulk = c.export(mos2_cell(), "cif", mode="bulk")
    assert "_cell_length_c     12.3000" in bulk
    with pytest.raises(ValueError):
        c.export(mos2_cell(), "cif", mode="periodic")


def test_janus_heights():
    c = laminar.chain("+0*j(+k-l)", option="Janus1H")
    asym = laminar.ReferenceCell(a=3.2, d=6.4, z_up=1.56, z_down=-1.67,
                                 species_map={"j": "Mo", "k": "S", "l": "Se"})
    with pytest.raises(ValueError, match="V7"):
        c.to_cif(asym)
    cell = laminar.ReferenceCell(a=3.2, d=6.4, heights={"k": 1.56, "l": 1.67},
                                 species_map={"j": "Mo", "k": "S", "l": "Se"})
    assert cell.heights == {"k": 1.56, "l": 1.67}
    assert "Se" in c.to_cif(cell)


def test_pbo_displaced_layers():
    polar = laminar.Instance("pbo:polar")
    assert polar.spec == "pbo/lateral" and polar.q == 16
    assert [polar.count(n) for n in (2, 3, 4)] == [11, 88, 1232]
    assert laminar.Instance("pbo:antipolar").count(4) == 1232
    c = laminar.chain("*Fe@+x+Se*Fe@-x-Se", option="pbo:antipolar")
    cell = laminar.ReferenceCell(a=3.77, d=5.52, z_up=1.47, z_down=-1.47,
                                 lattice="square", shift=0.1)
    assert cell.shift == 0.1
    assert "Fe" in c.to_cif(cell)
    with pytest.raises(ValueError, match="V10"):
        c.to_cif(laminar.ReferenceCell(a=3.77, d=5.52, z_up=1.47, z_down=-1.47,
                                       lattice="square"))


def test_to_sandwich():
    import json
    c = laminar.chain("*j+0(+k-k)/+0*j(+k-k)", option="OneH")
    doc = json.loads(c.to_sandwich(mos2_cell()))
    assert doc["format"] == "sandwich" and doc["version"] == 1
    assert doc["group"]["order"] == 12
    assert doc["cell"]["mode"] == "slab"
    members = doc["members"]
    assert len(members) * len(doc["material"]["stabilizer"]) == 12
    assert members[doc["material"]["given"]]["chain"] == "*j+0(+k-k)/+0*j(+k-k)"
    v = next(e for e in doc["group"]["elements"] if e["label"] == "v")
    assert v["op"]["symbol"] == "m"


def test_reference_cell_lengths_are_checked_when_built():
    # V11: the lattice parameter; V9: the spacing and the vacuum.
    for kwargs in (dict(a=0.0, d=6.15), dict(a=-3.0, d=6.15),
                   dict(a=3.16, d=0.0), dict(a=3.16, d=6.15, vacuum=-1.0)):
        with pytest.raises(ValueError):
            laminar.ReferenceCell(z_up=1.56, z_down=-1.56, **kwargs)
