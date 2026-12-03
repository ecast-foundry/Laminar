//! The geometry realizes the action.
//!
//! A reference cell turns chains into atoms. For the export to mean what the
//! counts mean, every symmetry `g` of the spec must be a rigid motion of the
//! exported structure: exporting `g · c` must give the image of the export
//! of `c` under an isometry. This test checks it for every instance, every
//! element of its group and every chain of one and two layers:
//!
//! - in the plane, the isometry is a point operation `M` of the lattice
//!   (an integer matrix keeping the metric, found by search, not written by
//!   hand) followed by a translation `t`, such that site `j` goes to site
//!   `s_g(j)` modulo the lattice (Strata's `siteAct`). Several may move the
//!   sites alike (on the PbO-type cell, `C₂z` fixes them all, as the
//!   identity does); one of them must carry the atoms, displaced ones
//!   (`*a@d`) included;
//! - vertically, `z ↦ 1 − z` when `g` flips the stack, `z` otherwise, for
//!   both a slab (open stack, with vacuum) and bulk (period `n`);
//! - the atoms of `g · c` must be the images of the atoms of `c`, species
//!   included (Strata's `tokenAct` on the heights: `+a` in the plane for a
//!   planar spec, `+a ↔ −a` for a buckled one).
//!
//! So the site positions realize `D₄` and `D₂` (notes §9), the displaced
//! atoms realize the in-plane part of the PbO-type group, the placement of
//! `+a` follows the token action (§8), and the heights are mirror images
//! (V7, or each atom at `±h` of its own, as S and Se of a Janus layer).

use std::collections::HashMap;

use laminar_core::canonical::act;
use laminar_core::{Chain, ColumnarSpec, InstanceId, RowSystem, Spec};
use laminar_io::{
    placement_of, Lattice, Mode, Placement, ReferenceCell, ReferenceCellError, Spacing,
    DEFAULT_VACUUM,
};

const A: f64 = 3.0;
const B_RECT: f64 = 4.1;
const EPS: f64 = 1e-9;

type Mat = [[i32; 2]; 2];

fn lattice_of(id: &InstanceId) -> Lattice {
    match id {
        InstanceId::Jam(_) | InstanceId::Cp => Lattice::Hexagonal,
        InstanceId::Sq(_) | InstanceId::Pbo(_) => Lattice::Square,
        InstanceId::Rect(_) => Lattice::Rectangular { b: B_RECT },
    }
}

/// The metric of the in-plane lattice, `G_ij = a_i · a_j`.
fn metric(l: &Lattice) -> [[f64; 2]; 2] {
    match l {
        Lattice::Hexagonal => [[A * A, -A * A / 2.0], [-A * A / 2.0, A * A]],
        Lattice::Square => [[A * A, 0.0], [0.0, A * A]],
        Lattice::Rectangular { b } => [[A * A, 0.0], [0.0, b * b]],
    }
}

/// The point operations of the lattice: integer matrices with `Mᵀ G M = G`.
fn point_ops(g: [[f64; 2]; 2]) -> Vec<Mat> {
    let vals: [i32; 3] = [-1, 0, 1];
    let mut out = Vec::new();
    for &a in &vals {
        for &b in &vals {
            for &c in &vals {
                for &d in &vals {
                    let m = [[a, b], [c, d]];
                    let mut ok = (a * d - b * c).abs() == 1;
                    for i in 0..2 {
                        for j in 0..2 {
                            let mut s = 0.0;
                            for k in 0..2 {
                                for l in 0..2 {
                                    s += m[k][i] as f64 * g[k][l] * m[l][j] as f64;
                                }
                            }
                            ok &= (s - g[i][j]).abs() < EPS;
                        }
                    }
                    if ok {
                        out.push(m);
                    }
                }
            }
        }
    }
    out
}

fn apply(m: &Mat, p: (f64, f64)) -> (f64, f64) {
    (
        m[0][0] as f64 * p.0 + m[0][1] as f64 * p.1,
        m[1][0] as f64 * p.0 + m[1][1] as f64 * p.1,
    )
}

fn same_mod_1(x: f64, y: f64) -> bool {
    let d = x - y;
    (d - d.round()).abs() < EPS
}

/// The isometries `(M, t)` sending site `j` to site `perm[j]` modulo the
/// lattice.
fn isometries(lat: &Lattice, ops: &[Mat], perm: &[usize]) -> Vec<(Mat, (f64, f64))> {
    ops.iter()
        .filter_map(|m| {
            let p0 = apply(m, lat.site(0));
            let q0 = lat.site(perm[0]);
            let t = (q0.0 - p0.0, q0.1 - p0.1);
            (0..lat.sites())
                .all(|j| {
                    let p = apply(m, lat.site(j));
                    let q = lat.site(perm[j]);
                    same_mod_1(p.0 + t.0, q.0) && same_mod_1(p.1 + t.1, q.1)
                })
                .then_some((*m, t))
        })
        .collect()
}

/// Atoms as a sorted list of (species, coordinates modulo 1 on a fine grid).
fn key(atoms: impl Iterator<Item = (String, [f64; 3])>) -> Vec<(String, [i64; 3])> {
    let mut v: Vec<(String, [i64; 3])> = atoms
        .map(|(s, f)| {
            let r = |x: f64| {
                let y = x - x.floor();
                let k = (y * 1e6).round() as i64;
                if k == 1_000_000 {
                    0
                } else {
                    k
                }
            };
            (s, [r(f[0]), r(f[1]), r(f[2])])
        })
        .collect();
    v.sort();
    v
}

fn atom_names(rs: &RowSystem<ColumnarSpec>) -> Vec<String> {
    let mut names = Vec::new();
    for row in rs.rows() {
        for t in row {
            for a in t.atoms().into_iter().map(|a| &**a) {
                if !names.iter().any(|n: &String| n == a) {
                    names.push(a.to_string());
                }
            }
        }
    }
    names
}

/// Heights: `z_up`, `z_down` for every atom, then the atoms with their own.
struct Heights<'a> {
    z_up: f64,
    z_down: f64,
    own: &'a [(&'a str, f64)],
}

const MIRROR: Heights = Heights {
    z_up: 1.2,
    z_down: -1.2,
    own: &[],
};

fn cell(id: &InstanceId, rs: &RowSystem<ColumnarSpec>, h: &Heights) -> ReferenceCell {
    // A distinct species for each atom name, so that no two are confused.
    let species_map: HashMap<String, String> = atom_names(rs)
        .into_iter()
        .map(|n| (n.clone(), format!("X{n}")))
        .collect();
    ReferenceCell {
        a: A,
        spacing: Spacing::Uniform(6.5),
        z_up: h.z_up,
        z_down: h.z_down,
        heights: h.own.iter().map(|&(a, x)| (a.to_string(), x)).collect(),
        vacuum: DEFAULT_VACUUM,
        shift: 0.3,
        species_map,
        lattice: lattice_of(id),
    }
}

fn chain(rs: &RowSystem<ColumnarSpec>, c: &[u16]) -> Chain {
    Chain::from_rows(c.iter().map(|&i| rs.rows()[i as usize].clone()).collect())
}

/// Every chain of `n` layers (rows by index), `n = 1, 2`.
fn small_chains(q: usize) -> Vec<Vec<u16>> {
    let mut out: Vec<Vec<u16>> = (0..q as u16).map(|i| vec![i]).collect();
    for i in 0..q as u16 {
        for j in 0..q as u16 {
            out.push(vec![i, j]);
        }
    }
    out
}

/// The elements `g` (labels) whose isometry does not carry the atoms of `c`
/// onto those of `g · c`, for some small chain `c`, in a mode.
fn failures(id: &InstanceId, h: &Heights, mode: Mode) -> Vec<String> {
    let inst = id.build(None).expect("an instance");
    let rs = &inst.rows;
    let spec = rs.spec();
    let lat = lattice_of(id);
    let ops = point_ops(metric(&lat));
    let cell = cell(id, rs, h);
    let placement = placement_of(spec);
    let mut bad = Vec::new();
    for g in spec.group().elements() {
        let label = spec.group().label(g).to_string();
        let candidates = isometries(&lat, &ops, spec.site_act(g));
        if candidates.is_empty() {
            bad.push(format!("{label}: no isometry of the lattice"));
            continue;
        }
        let flips = spec.flips(g);
        let pairs: Vec<_> = small_chains(rs.q())
            .into_iter()
            .map(|c| {
                let before = cell
                    .structure(&chain(rs, &c), placement, mode)
                    .expect("valid atoms");
                let after = cell
                    .structure(&chain(rs, &act(rs, g, &c)), placement, mode)
                    .expect("valid atoms");
                assert_eq!(before.lengths, after.lengths, "the same cell");
                (before, after)
            })
            .collect();
        // One rigid motion for every chain.
        let carries = |(m, t): &(Mat, (f64, f64))| {
            pairs.iter().all(|(before, after)| {
                let moved = before.atoms.iter().map(|a| {
                    let (x, y) = apply(m, (a.frac[0], a.frac[1]));
                    let z = if flips { 1.0 - a.frac[2] } else { a.frac[2] };
                    (a.species.clone(), [x + t.0, y + t.1, z])
                });
                key(moved) == key(after.atoms.iter().map(|a| (a.species.clone(), a.frac)))
            })
        };
        if !candidates.iter().any(carries) {
            bad.push(format!("{label}: no rigid motion carries the atoms"));
        }
    }
    bad
}

#[test]
fn every_symmetry_is_a_rigid_motion_of_the_export() {
    for id in InstanceId::all() {
        for mode in [Mode::Slab, Mode::Bulk] {
            let bad = failures(&id, &MIRROR, mode);
            assert!(bad.is_empty(), "{} ({mode:?}): {:?}", id.name(), bad);
        }
    }
}

/// The site positions alone: every element of every spec moves the sites by
/// a point operation of the lattice and a translation. On the rectangle the
/// point group is `mm` (no diagonal mirror, no fourfold axis), and `D₂`
/// (`r0, r2, sr1, sr3`) still fits: its reflections are the axis mirrors.
#[test]
fn site_positions_realize_the_site_group() {
    for id in InstanceId::all() {
        let inst = id.build(None).expect("an instance");
        let spec = inst.rows.spec();
        let lat = lattice_of(&id);
        let ops = point_ops(metric(&lat));
        for g in spec.group().elements() {
            assert!(
                !isometries(&lat, &ops, spec.site_act(g)).is_empty(),
                "{}: {}",
                id.name(),
                spec.group().label(g)
            );
        }
    }
    assert_eq!(point_ops(metric(&Lattice::Hexagonal)).len(), 12);
    assert_eq!(point_ops(metric(&Lattice::Square)).len(), 8);
    assert_eq!(
        point_ops(metric(&Lattice::Rectangular { b: B_RECT })).len(),
        4
    );
}

/// The flip identifies `+a` with `−a`: with heights that are not mirror
/// images (`z_down ≠ −z_up`), the export of a buckled chain and that of its
/// flip would be different structures, although they are the same material.
/// V7 rejects them; a Janus layer gives each atom its own height, `±h`.
#[test]
fn heights_are_mirror_images() {
    let bu = InstanceId::parse("BU").unwrap();
    let inst = bu.build(None).unwrap();
    assert!(placement_of(inst.rows.spec()) == Placement::Signed);
    let asymmetric = Heights {
        z_up: 1.2,
        z_down: -0.8,
        own: &[],
    };
    let c = chain(&inst.rows, &[0, 1]);
    let err = cell(&bu, &inst.rows, &asymmetric)
        .structure(&c, Placement::Signed, Mode::Slab)
        .unwrap_err();
    assert!(matches!(err, ReferenceCellError::V7 { .. }));

    // Janus: S-like k at ±1.56, Se-like l at ±1.67.
    let janus = Heights {
        z_up: 0.0,
        z_down: 0.0,
        own: &[("k", 1.56), ("l", 1.67)],
    };
    for name in ["Janus1H", "Janus1T"] {
        let id = InstanceId::parse(name).unwrap();
        for mode in [Mode::Slab, Mode::Bulk] {
            let bad = failures(&id, &janus, mode);
            assert!(bad.is_empty(), "{name} ({mode:?}): {bad:?}");
        }
    }
}
