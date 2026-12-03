//! Writers: CIF, POSCAR (VASP), extended XYZ.
//!
//! Every writer takes a positioned [`Structure`] (from
//! [`ReferenceCell::structure`]) and writes its atoms explicitly, without
//! symmetry (`P 1`): a space group with explicit atoms makes readers such
//! as ASE expand them again. Each file says whether it is a slab (an open
//! stack, with vacuum) or bulk (a periodic crystal).

use std::collections::BTreeMap;
use std::fmt::Write;

use laminar_core::Chain;

use crate::reference_cell::{Atom, Mode, Placement, ReferenceCell, ReferenceCellError, Structure};

/// An export format.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Format {
    /// Crystallographic Information File, `P 1`.
    Cif,
    /// VASP POSCAR, direct coordinates.
    Poscar,
    /// Extended XYZ (ASE, OVITO), Cartesian coordinates.
    Xyz,
}

impl Format {
    /// Every format.
    pub const ALL: [Format; 3] = [Format::Cif, Format::Poscar, Format::Xyz];

    /// The file extension.
    pub fn extension(self) -> &'static str {
        match self {
            Format::Cif => "cif",
            Format::Poscar => "vasp",
            Format::Xyz => "xyz",
        }
    }

    /// Reads `cif`, `poscar`/`vasp`, `xyz`/`extxyz`.
    pub fn parse(s: &str) -> Option<Format> {
        match s.to_ascii_lowercase().as_str() {
            "cif" => Some(Format::Cif),
            "poscar" | "vasp" => Some(Format::Poscar),
            "xyz" | "extxyz" => Some(Format::Xyz),
            _ => None,
        }
    }
}

/// Writes a chain in a format, as a slab or as bulk ([`Mode`]). `title`
/// names the structure (a CIF data block, the POSCAR comment line, the XYZ
/// comment).
pub fn export(
    chain: &Chain,
    cell: &ReferenceCell,
    placement: Placement,
    mode: Mode,
    format: Format,
    title: &str,
) -> Result<String, ReferenceCellError> {
    Ok(write(
        &cell.structure(chain, placement, mode)?,
        format,
        title,
    ))
}

/// Writes a positioned structure in a format.
pub fn write(s: &Structure, format: Format, title: &str) -> String {
    match format {
        Format::Cif => write_cif(s, title),
        Format::Poscar => write_poscar(s, title),
        Format::Xyz => write_xyz(s, title),
    }
}

/// Writes a chain as CIF (`P 1`).
pub fn to_cif(
    chain: &Chain,
    cell: &ReferenceCell,
    placement: Placement,
    mode: Mode,
    title: &str,
) -> Result<String, ReferenceCellError> {
    export(chain, cell, placement, mode, Format::Cif, title)
}

/// The CIF data block: the first word of the title, made safe.
fn block_name(title: &str) -> String {
    let s: String = title
        .split_whitespace()
        .next()
        .unwrap_or("")
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if s.is_empty() {
        "laminar".into()
    } else {
        s
    }
}

fn write_cif(st: &Structure, title: &str) -> String {
    let atoms = &st.atoms;
    let mut s = String::new();
    writeln!(s, "# {title}").unwrap();
    writeln!(s, "# {}", st.describe()).unwrap();
    writeln!(s, "# written by Laminar {}", env!("CARGO_PKG_VERSION")).unwrap();
    writeln!(s, "data_{}", block_name(title)).unwrap();
    writeln!(s, "_cell_length_a     {:.4}", st.lengths[0]).unwrap();
    writeln!(s, "_cell_length_b     {:.4}", st.lengths[1]).unwrap();
    writeln!(s, "_cell_length_c     {:.4}", st.lengths[2]).unwrap();
    writeln!(s, "_cell_angle_alpha  90.0000").unwrap();
    writeln!(s, "_cell_angle_beta   90.0000").unwrap();
    writeln!(s, "_cell_angle_gamma  {:.4}", st.gamma).unwrap();
    writeln!(s, "_symmetry_space_group_name_H-M 'P 1'").unwrap();
    writeln!(s, "_symmetry_Int_Tables_number 1").unwrap();
    writeln!(s, "loop_\n_symmetry_equiv_pos_as_xyz\n'x, y, z'\n").unwrap();
    writeln!(s, "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z").unwrap();
    for (i, a) in atoms.iter().enumerate() {
        writeln!(
            s,
            "{}{} {} {:.6} {:.6} {:.6}",
            a.species,
            i + 1,
            a.species,
            a.frac[0],
            a.frac[1],
            a.frac[2]
        )
        .unwrap();
    }
    s
}

/// The species in order of first appearance, and the atoms grouped by
/// species (POSCAR needs them together).
fn by_species(atoms: &[Atom]) -> Vec<(String, Vec<&Atom>)> {
    let mut order: Vec<String> = Vec::new();
    let mut groups: BTreeMap<String, Vec<&Atom>> = BTreeMap::new();
    for a in atoms {
        if !groups.contains_key(&a.species) {
            order.push(a.species.clone());
        }
        groups.entry(a.species.clone()).or_default().push(a);
    }
    order
        .into_iter()
        .map(|s| {
            let g = groups.remove(&s).unwrap();
            (s, g)
        })
        .collect()
}

fn write_poscar(st: &Structure, title: &str) -> String {
    let atoms = &st.atoms;
    let mut s = String::new();
    writeln!(s, "{title} ({})", st.mode.name()).unwrap();
    writeln!(s, "1.0").unwrap();
    for v in st.vectors() {
        writeln!(s, "  {:14.8} {:14.8} {:14.8}", v[0], v[1], v[2]).unwrap();
    }
    let groups = by_species(atoms);
    writeln!(
        s,
        "  {}",
        groups
            .iter()
            .map(|(sp, _)| sp.as_str())
            .collect::<Vec<_>>()
            .join("  ")
    )
    .unwrap();
    writeln!(
        s,
        "  {}",
        groups
            .iter()
            .map(|(_, g)| g.len().to_string())
            .collect::<Vec<_>>()
            .join("  ")
    )
    .unwrap();
    writeln!(s, "Direct").unwrap();
    for (_, g) in &groups {
        for a in g {
            writeln!(s, "  {:.8} {:.8} {:.8}", a.frac[0], a.frac[1], a.frac[2]).unwrap();
        }
    }
    s
}

fn write_xyz(st: &Structure, title: &str) -> String {
    let atoms = &st.atoms;
    let v = st.vectors();
    // A slab is not periodic along the stacking axis (as `ase.build` writes
    // surfaces); bulk is.
    let pbc = match st.mode {
        Mode::Slab => "T T F",
        Mode::Bulk => "T T T",
    };
    let mut s = String::new();
    writeln!(s, "{}", atoms.len()).unwrap();
    let lattice: Vec<String> = v.iter().flatten().map(|x| format!("{x:.8}")).collect();
    writeln!(
        s,
        "Lattice=\"{}\" Properties=species:S:1:pos:R:3:layer:I:1:site:I:1 pbc=\"{pbc}\" mode={} title=\"{}\"",
        lattice.join(" "),
        st.mode.name(),
        title.replace('"', "'")
    )
    .unwrap();
    for a in atoms {
        let p: Vec<f64> = (0..3)
            .map(|k| a.frac[0] * v[0][k] + a.frac[1] * v[1][k] + a.frac[2] * v[2][k])
            .collect();
        writeln!(
            s,
            "{} {:.8} {:.8} {:.8} {} {}",
            a.species, p[0], p[1], p[2], a.layer, a.site
        )
        .unwrap();
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference_cell::Lattice;
    use laminar_core::Syntax;

    fn chain(s: &str, r: usize) -> Chain {
        Chain::parse(s, r, Syntax::Rows, "X").unwrap()
    }

    fn mos2() -> ReferenceCell {
        ReferenceCell::hexagonal(3.16, 6.15, 1.56, -1.56)
            .with_species("j", "Mo")
            .with_species("k", "S")
            .with_species("l", "Se")
    }

    fn count(cif: &str, species: &str) -> usize {
        cif.lines()
            .filter(|l| l.split_whitespace().nth(1) == Some(species))
            .count()
    }

    fn z_values(cif: &str, species: &str) -> Vec<f64> {
        cif.lines()
            .filter(|l| l.split_whitespace().nth(1) == Some(species))
            .filter_map(|l| l.split_whitespace().nth(4)?.parse().ok())
            .collect()
    }

    #[test]
    fn cif_one_h() {
        let c = chain("+0*j(+k-k)/+0*j(+k-k)", 3);
        let cif = to_cif(&c, &mos2(), Placement::Planar, Mode::Bulk, "MoS2 2H").unwrap();
        assert!(cif.starts_with("# MoS2 2H\n"));
        assert!(cif.contains("\ndata_MoS2\n"));
        assert!(cif.contains("_symmetry_space_group_name_H-M 'P 1'"));
        assert!(cif.contains("_cell_angle_gamma  120.0000"));
        assert_eq!(count(&cif, "Mo"), 2);
        assert_eq!(count(&cif, "S"), 4);
    }

    #[test]
    fn cif_one_t() {
        let c = chain("*j+k-k/*j+k-k", 3);
        let cif = to_cif(&c, &mos2(), Placement::Signed, Mode::Bulk, "1T").unwrap();
        let s: std::collections::HashSet<i64> = z_values(&cif, "S")
            .iter()
            .map(|z| (z * 1e4).round() as i64)
            .collect();
        assert_eq!(s.len(), 4);
    }

    #[test]
    fn cif_janus_layout() {
        for (text, placement) in [
            ("+0*j(+k-l)/+0*j(+k-l)", Placement::Signed),
            ("*j+k-l/*j+k-l", Placement::Signed),
        ] {
            let cif = to_cif(&chain(text, 3), &mos2(), placement, Mode::Bulk, "janus").unwrap();
            let mo = z_values(&cif, "Mo");
            let s = z_values(&cif, "S");
            let se = z_values(&cif, "Se");
            assert_eq!((mo.len(), s.len(), se.len()), (2, 2, 2));
            for m in &mo {
                assert!(s.iter().any(|z| z > m && z - m < 0.25), "S above Mo");
                assert!(se.iter().any(|z| z < m && m - z < 0.25), "Se below Mo");
            }
        }
    }

    #[test]
    fn element_names_need_no_map() {
        let c = chain("*Mo+S-S/*Mo+S-S", 3);
        let cell = ReferenceCell::hexagonal(3.16, 6.15, 1.56, -1.56);
        let cif = to_cif(&c, &cell, Placement::Signed, Mode::Bulk, "x").unwrap();
        assert_eq!(count(&cif, "Mo"), 2);
        assert_eq!(count(&cif, "S"), 4);
    }

    #[test]
    fn fese_on_a_square_lattice() {
        let c = chain("*Fe+Se*Fe-Se", 4);
        let mut cell = ReferenceCell::hexagonal(3.77, 5.52, 1.47, -1.47);
        cell.lattice = Lattice::Square;
        let cif = to_cif(&c, &cell, Placement::Signed, Mode::Bulk, "FeSe").unwrap();
        assert!(cif.contains("_cell_angle_gamma  90.0000"));
        assert_eq!(count(&cif, "Fe"), 2);
        assert_eq!(count(&cif, "Se"), 2);
    }

    #[test]
    fn poscar_groups_species() {
        let c = chain("+0*j(+k-k)/+0*j(+k-k)", 3);
        let p = export(
            &c,
            &mos2(),
            Placement::Planar,
            Mode::Bulk,
            Format::Poscar,
            "MoS2",
        )
        .unwrap();
        let lines: Vec<&str> = p.lines().collect();
        assert_eq!(lines[5].split_whitespace().collect::<Vec<_>>(), ["Mo", "S"]);
        assert_eq!(lines[6].split_whitespace().collect::<Vec<_>>(), ["2", "4"]);
        assert_eq!(lines[7], "Direct");
        assert_eq!(lines.len(), 8 + 6);
    }

    #[test]
    fn xyz_is_cartesian() {
        let c = chain("+0*j(+k-k)", 3);
        let x = export(
            &c,
            &mos2(),
            Placement::Planar,
            Mode::Bulk,
            Format::Xyz,
            "MoS2",
        )
        .unwrap();
        let lines: Vec<&str> = x.lines().collect();
        assert_eq!(lines[0], "3");
        assert!(lines[1].starts_with("Lattice=\""));
        // Mo at site 1 = (1/3, 2/3) of a hexagonal cell: x = 0, y = a/√3.
        let mo: Vec<f64> = lines[2]
            .split_whitespace()
            .skip(1)
            .take(3)
            .map(|v| v.parse().unwrap())
            .collect();
        assert!(mo[0].abs() < 1e-6);
        assert!((mo[1] - 3.16 / 3f64.sqrt()).abs() < 1e-6);
        // One layer as bulk: c = d, the plane at d/2.
        assert!((mo[2] - 6.15 / 2.0).abs() < 1e-6);
    }

    #[test]
    fn slab_and_bulk_say_what_they_are() {
        let c = chain("+0*j(+k-k)/+0*j(+k-k)", 3);
        let slab = export(&c, &mos2(), Placement::Planar, Mode::Slab, Format::Cif, "x").unwrap();
        assert!(slab.contains("# slab of 2 layers, vacuum 15.00 Å"));
        // Extent 6.15 + 2·1.56 Å, plus 15 Å of vacuum.
        assert!(slab.contains("_cell_length_c     24.2700"));
        let bulk = export(&c, &mos2(), Placement::Planar, Mode::Bulk, Format::Cif, "x").unwrap();
        assert!(bulk.contains("# bulk, period 2 layers"));
        assert!(bulk.contains("_cell_length_c     12.3000"));
        let x = export(&c, &mos2(), Placement::Planar, Mode::Slab, Format::Xyz, "x").unwrap();
        assert!(x.contains("pbc=\"T T F\" mode=slab"));
        let p = export(
            &c,
            &mos2(),
            Placement::Planar,
            Mode::Bulk,
            Format::Poscar,
            "x",
        )
        .unwrap();
        assert!(p.starts_with("x (bulk)\n"));
    }
}
