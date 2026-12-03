//! End to end: chain → κ → CIF.

use laminar_core::canonical::{kappa, kappa_columns};
use laminar_core::instances::jam::JamOption;
use laminar_core::{Chain, Syntax};
use laminar_io::{placement_of, to_cif, Mode, ReferenceCell};

#[test]
fn skeleton_pipeline() {
    let rs = JamOption::OneH.row_system(None).unwrap();
    let chain = Chain::parse("*j+0(+k-k)/*j+0(+k-k)", 3, Syntax::Rows, "X").unwrap();
    assert_eq!(chain.n(), 2);
    let c = rs.encode(&chain, None).unwrap();
    assert_eq!(
        rs.decode(&kappa(&rs, &c)),
        kappa_columns(rs.spec(), &chain).unwrap()
    );

    let cell = ReferenceCell::hexagonal(3.16, 6.15, 1.56, -1.56)
        .with_species("j", "Mo")
        .with_species("k", "S");
    let cif = to_cif(&chain, &cell, placement_of(rs.spec()), Mode::Slab, "MoS2").unwrap();
    assert_eq!(cif.lines().filter(|l| l.contains(" Mo ")).count(), 2);
    assert_eq!(cif.lines().filter(|l| l.contains(" S ")).count(), 4);
}

#[test]
fn kappa_two_ways_for_n2_to_n4() {
    let rs = JamOption::OneH.row_system(None).unwrap();
    for n in 2..=4 {
        let text = vec!["*j+0(+k-k)"; n].join("/");
        let chain = Chain::parse(&text, 3, Syntax::Rows, "X").unwrap();
        let c = rs.encode(&chain, None).unwrap();
        assert_eq!(
            rs.decode(&kappa(&rs, &c)),
            kappa_columns(rs.spec(), &chain).unwrap(),
            "{text}"
        );
    }
}
