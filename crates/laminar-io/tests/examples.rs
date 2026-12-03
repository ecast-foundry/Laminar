//! The reference cells in `examples/` load and export their chains.

use std::path::PathBuf;

use laminar_core::{Chain, InstanceId, Syntax};
use laminar_io::{export, placement_of, Format, Mode, ReferenceCell, Spacing};

fn example(name: &str) -> ReferenceCell {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    ReferenceCell::from_toml(&p).unwrap_or_else(|e| panic!("{name}: {e}"))
}

fn cif(cell: &ReferenceCell, option: &str, text: &str, mode: Mode) -> String {
    let inst = InstanceId::parse(option).unwrap().build(None).unwrap();
    let chain = Chain::parse(
        text,
        laminar_core::Spec::r(inst.rows.spec()),
        Syntax::Rows,
        &inst.atom,
    )
    .unwrap();
    export(
        &chain,
        cell,
        placement_of(inst.rows.spec()),
        mode,
        Format::Cif,
        option,
    )
    .unwrap()
}

#[test]
fn examples_load_and_export() {
    let mos2 = example("MoS2_1H.toml");
    assert_eq!(mos2.spacing, Spacing::Uniform(6.15));
    let bulk = cif(&mos2, "OneH", "+0*j(+k-k)/*j+0(+k-k)", Mode::Bulk);
    assert!(bulk.contains("_cell_length_c     12.3000"));

    let fese = example("FeSe_PbO.toml");
    let s = cif(&fese, "pbo:fese", "*Fe+Se*Fe-Se/*Fe+Se*Fe-Se", Mode::Slab);
    assert!(s.contains("# slab of 2 layers"));

    let janus = example("MoSSe_Janus1H.toml");
    let s = cif(&janus, "Janus1H", "+0*j(+k-l)/*j+0(+l-k)", Mode::Slab);
    assert_eq!(s.lines().filter(|l| l.starts_with("Se")).count(), 2);
}
