//! The Rust example of the README, kept compiling.

use laminar_core::augment::augment_to;
use laminar_core::canonical::{kappa, orbit};
use laminar_core::counting::orbits;
use laminar_core::instances::jam::JamOption;
use laminar_core::{Chain, Syntax};

#[test]
fn readme_example() -> Result<(), Box<dyn std::error::Error>> {
    let rows = JamOption::OneH.row_system(None)?; // the 6 valid rows
    let chain = Chain::parse("+0*j/*j+0/(+k-k)(+k-k)", 3, Syntax::Columns, "X")?;
    let c = rows.encode(&chain, None)?; // checks every row
    println!("κ = {}", rows.decode(&kappa(&rows, &c)));
    for m in orbit(&rows, &c) {
        println!("{}", rows.decode(&m.chain).format(Syntax::Columns)?);
    }
    assert_eq!(augment_to(&rows, 2, None).len(), 5);
    assert_eq!(orbits(&rows, 2), 5u32.into());
    Ok(())
}
