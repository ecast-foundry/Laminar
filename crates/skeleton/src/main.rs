//! Walking skeleton: the whole pipeline on one MoS₂ 1H bilayer.
//!
//! instance → chain (rows and JAM columns) → κ (group and Column Theorem)
//! → reference cell → CIF.
//!
//! Stop criterion:
//! 1. κ by the group = κ by the Product and Column theorems;
//! 2. the CIF is written to `out/MoS2_1H.cif`;
//! 3. pymatgen and ASE can read it;
//! 4. its stoichiometry is 2 Mo + 4 S.

use std::fs;

use laminar_core::canonical::{kappa, kappa_columns};
use laminar_core::instances::jam::JamOption;
use laminar_core::{Chain, Syntax};
use laminar_io::{placement_of, to_cif, Mode, ReferenceCell};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // 1. A MoS₂ 1H bilayer: Mo at 1a, nothing at 1b, S above and below 1c.
    let rs = JamOption::OneH.row_system(Some(&["Mo".into(), "S".into()]))?;
    let chain = Chain::parse("*Mo+0(+S-S)/*Mo+0(+S-S)", 3, Syntax::Rows, "X")?;
    println!(
        "[skeleton] chain (rows):    {}",
        chain.format(Syntax::Rows)?
    );
    println!(
        "[skeleton] chain (columns): {}",
        chain.format(Syntax::Columns)?
    );
    let c = rs.encode(&chain, None)?;

    // 2. κ two ways.
    let by_group = rs.decode(&kappa(&rs, &c));
    let by_columns = kappa_columns(rs.spec(), &chain).expect("JAM is a product spec with P = S3");
    assert_eq!(
        by_group, by_columns,
        "κ by the group != κ by the Column Theorem"
    );
    println!("[skeleton] κ agrees: {by_group}");

    // 3. Reference cell (the atoms are named, no species map needed): d =
    //    6.15 Å between adjacent layers (bulk 2H-MoS₂, c = 12.30 Å / 2).
    let cell = ReferenceCell::hexagonal(3.16, 6.15, 1.56, -1.56);

    // 4. CIF: the bilayer is an open stack, written as a slab.
    let cif = to_cif(
        &chain,
        &cell,
        placement_of(rs.spec()),
        Mode::Slab,
        "MoS2_1H bilayer",
    )?;
    fs::create_dir_all("out")?;
    let path = "out/MoS2_1H.cif";
    fs::write(path, &cif)?;
    println!("[skeleton] CIF written to {path}");

    let n_mo = cif.lines().filter(|l| l.contains(" Mo ")).count();
    let n_s = cif.lines().filter(|l| l.contains(" S ")).count();
    println!("[skeleton] stoichiometry: {n_mo} Mo, {n_s} S");
    assert_eq!(n_mo, 2, "expected 2 Mo atoms");
    assert_eq!(n_s, 4, "expected 4 S atoms");

    println!("\n[skeleton] validate with:");
    println!("  python3 -c 'from pymatgen.core import Structure; print(Structure.from_file(\"{path}\").composition)'");
    println!(
        "  python3 -c 'from ase.io import read; print(read(\"{path}\").get_chemical_formula())'"
    );
    println!("\n[skeleton] PASSED");
    Ok(())
}
