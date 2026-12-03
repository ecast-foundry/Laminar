//! The rigid motion of each group element.
//!
//! An element `g` of the spec acts on chains; on exported structures it is
//! an isometry: exporting `g · c` gives the image of the export of `c`
//! (`tests/geometry.rs`). This module finds that isometry and names it:
//!
//! - in the plane, a point operation `M` of the lattice (an integer matrix
//!   keeping the metric, found by search) and a translation `t` sending
//!   site `j` to site `s_g(j)`;
//! - vertically, `z ↦ 1 − z` (fractional) when `g` flips the stack.
//!
//! Several `(M, t)` may move the sites alike (on the PbO-type cell `C₂z`
//! fixes every site, as the identity does). The one kept carries the atoms
//! of every row of the instance (one layer each) onto those of its image,
//! displaced atoms included; among those, the one closest to a motion of
//! the sites themselves, with the least lattice translation needed.
//!
//! Each isometry is named by its linear part in Cartesian axes
//! (Hermann–Mauguin): `1`, a rotation `n` about an axis, `-1`, a mirror `m`
//! with its normal, or a rotoinversion `-n`.

use laminar_core::canonical::act;
use laminar_core::{Chain, ColumnarSpec, Elt, RowSystem, Spec};

use crate::reference_cell::{Lattice, Mode, Placement, ReferenceCell, ReferenceCellError};

const EPS: f64 = 1e-9;

/// An in-plane point operation, an integer matrix in lattice axes.
pub type Mat2 = [[i32; 2]; 2];

/// The kind of a rigid motion, from its linear part.
#[derive(Clone, Debug, PartialEq)]
pub enum OpKind {
    /// `1`.
    Identity,
    /// A proper rotation of order `order` about `axis` (Cartesian, unit).
    Rotation { order: u32, axis: [f64; 3] },
    /// `-1`.
    Inversion,
    /// `m`, the mirror with this normal (Cartesian, unit).
    Mirror { normal: [f64; 3] },
    /// `-n`: a rotation of order `order` about `axis` followed by `-1`.
    Rotoinversion { order: u32, axis: [f64; 3] },
}

impl OpKind {
    /// The Hermann–Mauguin symbol: `1`, `2`, `4`, `-1`, `m`, `-4`, ….
    pub fn symbol(&self) -> String {
        match self {
            OpKind::Identity => "1".into(),
            OpKind::Rotation { order, .. } => order.to_string(),
            OpKind::Inversion => "-1".into(),
            OpKind::Mirror { .. } => "m".into(),
            OpKind::Rotoinversion { order, .. } => format!("-{order}"),
        }
    }
}

/// The rigid motion of one element.
#[derive(Clone, Debug, PartialEq)]
pub struct Isometry {
    /// The point operation in the plane (lattice axes).
    pub m: Mat2,
    /// The translation in the plane (fractional).
    pub t: (f64, f64),
    /// Whether `z ↦ 1 − z` (the element flips the stack).
    pub flips: bool,
    /// The affine map on fractional coordinates, `4 × 4`.
    pub frac: [[f64; 4]; 4],
    /// What it is.
    pub kind: OpKind,
}

impl Isometry {
    /// Applies the map to fractional coordinates.
    pub fn apply(&self, p: [f64; 3]) -> [f64; 3] {
        let f = &self.frac;
        std::array::from_fn(|i| f[i][0] * p[0] + f[i][1] * p[1] + f[i][2] * p[2] + f[i][3])
    }

    /// The affine map on Cartesian coordinates (Å) of a cell with these
    /// lattice vectors (rows `a`, `b`, `c`), `4 × 4`.
    pub fn cartesian(&self, vectors: &[[f64; 3]; 3]) -> [[f64; 4]; 4] {
        let a = columns(vectors);
        let ai = inverse3(&a);
        let lin: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| self.frac[i][j]));
        let l = mul3(&mul3(&a, &lin), &ai);
        let tf = [self.frac[0][3], self.frac[1][3], self.frac[2][3]];
        let t: [f64; 3] = std::array::from_fn(|i| (0..3).map(|k| a[i][k] * tf[k]).sum());
        let mut out = [[0.0; 4]; 4];
        for i in 0..3 {
            for j in 0..3 {
                out[i][j] = clean(l[i][j]);
            }
            out[i][3] = clean(t[i]);
        }
        out[3][3] = 1.0;
        out
    }
}

/// The metric of the in-plane lattice (`G_ij = a_i · a_j`, `a = 1`).
fn metric(l: &Lattice, a: f64) -> [[f64; 2]; 2] {
    match l {
        Lattice::Hexagonal => [[1.0, -0.5], [-0.5, 1.0]],
        Lattice::Square => [[1.0, 0.0], [0.0, 1.0]],
        Lattice::Rectangular { b } => [[1.0, 0.0], [0.0, (b / a) * (b / a)]],
    }
}

/// The point operations of the lattice: integer matrices with `Mᵀ G M = G`.
pub fn point_ops(lattice: &Lattice, a: f64) -> Vec<Mat2> {
    let g = metric(lattice, a);
    let vals: [i32; 3] = [-1, 0, 1];
    let mut out = Vec::new();
    for &m00 in &vals {
        for &m01 in &vals {
            for &m10 in &vals {
                for &m11 in &vals {
                    let m = [[m00, m01], [m10, m11]];
                    if (m00 * m11 - m01 * m10).abs() != 1 {
                        continue;
                    }
                    let keeps = (0..2).all(|i| {
                        (0..2).all(|j| {
                            let s: f64 = (0..2)
                                .flat_map(|k| (0..2).map(move |l| (k, l)))
                                .map(|(k, l)| m[k][i] as f64 * g[k][l] * m[l][j] as f64)
                                .sum();
                            (s - g[i][j]).abs() < EPS
                        })
                    });
                    if keeps {
                        out.push(m);
                    }
                }
            }
        }
    }
    out
}

fn apply2(m: &Mat2, p: (f64, f64)) -> (f64, f64) {
    (
        m[0][0] as f64 * p.0 + m[0][1] as f64 * p.1,
        m[1][0] as f64 * p.0 + m[1][1] as f64 * p.1,
    )
}

fn frac_part(x: f64) -> f64 {
    let y = x - x.floor();
    if (1.0 - y).abs() < EPS {
        0.0
    } else {
        y
    }
}

/// The candidates `(M, t)` sending site `j` to site `perm[j]` modulo the
/// lattice, with the lattice translation they need (`Σ |wrap|`).
fn candidates(lat: &Lattice, ops: &[Mat2], perm: &[usize]) -> Vec<(Mat2, (f64, f64), f64)> {
    let mut out = Vec::new();
    for m in ops {
        let p0 = apply2(m, lat.site(0));
        let q0 = lat.site(perm[0]);
        let t = (frac_part(q0.0 - p0.0), frac_part(q0.1 - p0.1));
        let mut wrap = 0.0;
        let ok = (0..lat.sites()).all(|j| {
            let p = apply2(m, lat.site(j));
            let q = lat.site(perm[j]);
            let (dx, dy) = (p.0 + t.0 - q.0, p.1 + t.1 - q.1);
            wrap += dx.abs() + dy.abs();
            (dx - dx.round()).abs() < EPS && (dy - dy.round()).abs() < EPS
        });
        if ok {
            out.push((*m, t, wrap));
        }
    }
    out
}

/// Atoms as a sorted list of (species, coordinates modulo 1 on a grid).
fn key(atoms: impl Iterator<Item = (String, [f64; 3])>) -> Vec<(String, [i64; 3])> {
    let mut v: Vec<(String, [i64; 3])> = atoms
        .map(|(s, f)| {
            let r = |x: f64| ((frac_part(x) * 1e6).round() as i64) % 1_000_000;
            (s, [r(f[0]), r(f[1]), r(f[2])])
        })
        .collect();
    v.sort();
    v
}

fn affine(m: &Mat2, t: (f64, f64), flips: bool) -> [[f64; 4]; 4] {
    let (z, tz) = if flips { (-1.0, 1.0) } else { (1.0, 0.0) };
    [
        [m[0][0] as f64, m[0][1] as f64, 0.0, t.0],
        [m[1][0] as f64, m[1][1] as f64, 0.0, t.1],
        [0.0, 0.0, z, tz],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

/// The rigid motion of every element of the group of `rows`, for
/// structures exported with `cell` (in either mode: the map is the same in
/// fractional coordinates). `None` for an element with no such motion
/// (never, for the instances of Laminar: `tests/geometry.rs`).
pub fn isometries(
    cell: &ReferenceCell,
    rows: &RowSystem<ColumnarSpec>,
    placement: Placement,
) -> Result<Vec<Option<Isometry>>, ReferenceCellError> {
    let spec = rows.spec();
    let ops = point_ops(&cell.lattice, cell.a);
    // One layer of each row, and its image.
    let probe = |g: Elt| -> Result<Vec<_>, ReferenceCellError> {
        (0..rows.q() as u16)
            .map(|i| {
                let one = |c: &[u16]| {
                    Chain::from_rows(c.iter().map(|&k| rows.rows()[k as usize].clone()).collect())
                };
                let before = cell.structure(&one(&[i]), placement, Mode::Bulk)?;
                let after = cell.structure(&one(&act(rows, g, &[i])), placement, Mode::Bulk)?;
                Ok((before, after))
            })
            .collect()
    };
    let vectors = unit_vectors(cell);
    let mut out = Vec::with_capacity(spec.group().order());
    for g in spec.group().elements() {
        let flips = spec.flips(g);
        let pairs = probe(g)?;
        let mut found: Option<(Mat2, (f64, f64), f64)> = None;
        for (m, t, wrap) in candidates(&cell.lattice, &ops, spec.site_act(g)) {
            let frac = affine(&m, t, flips);
            let iso = |p: [f64; 3]| -> [f64; 3] {
                std::array::from_fn(|i| {
                    frac[i][0] * p[0] + frac[i][1] * p[1] + frac[i][2] * p[2] + frac[i][3]
                })
            };
            let carries = pairs.iter().all(|(before, after)| {
                key(before
                    .atoms
                    .iter()
                    .map(|a| (a.species.clone(), iso(a.frac))))
                    == key(after.atoms.iter().map(|a| (a.species.clone(), a.frac)))
            });
            if carries && found.as_ref().is_none_or(|f| wrap < f.2 - EPS) {
                found = Some((m, t, wrap));
            }
        }
        out.push(found.map(|(m, t, _)| {
            let frac = affine(&m, t, flips);
            let mut iso = Isometry {
                m,
                t,
                flips,
                frac,
                kind: OpKind::Identity,
            };
            iso.kind = classify(&iso.cartesian(&vectors));
            iso
        }));
    }
    Ok(out)
}

/// Lattice vectors with `c = 1` along `z`: the kind of a motion does not
/// depend on `c`.
fn unit_vectors(cell: &ReferenceCell) -> [[f64; 3]; 3] {
    let g = cell.gamma().to_radians();
    let b = cell.b();
    [
        [cell.a, 0.0, 0.0],
        [b * g.cos(), b * g.sin(), 0.0],
        [0.0, 0.0, 1.0],
    ]
}

fn columns(v: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| v[j][i]))
}

fn mul3(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn det3(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn inverse3(m: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let d = det3(m);
    let c = |i: usize, j: usize| {
        let r: Vec<usize> = (0..3).filter(|&x| x != j).collect();
        let k: Vec<usize> = (0..3).filter(|&x| x != i).collect();
        let minor = m[r[0]][k[0]] * m[r[1]][k[1]] - m[r[0]][k[1]] * m[r[1]][k[0]];
        if (i + j) % 2 == 0 {
            minor / d
        } else {
            -minor / d
        }
    };
    std::array::from_fn(|i| std::array::from_fn(|j| c(i, j)))
}

fn clean(x: f64) -> f64 {
    let r = (x * 1e9).round() / 1e9;
    if r == 0.0 {
        0.0
    } else {
        r
    }
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    // A canonical sign: the first non-zero component positive.
    let s = v
        .iter()
        .find(|x| x.abs() > 1e-9)
        .map_or(1.0, |x| x.signum());
    std::array::from_fn(|i| clean(s * v[i] / n))
}

/// The axis of a proper rotation `r` (Cartesian, orthogonal).
fn axis(r: &[[f64; 3]; 3]) -> [f64; 3] {
    let skew = [r[2][1] - r[1][2], r[0][2] - r[2][0], r[1][0] - r[0][1]];
    if skew.iter().any(|x| x.abs() > 1e-6) {
        return unit(skew);
    }
    // A half turn: the axis is the largest column of `r + 1`.
    let p: [[f64; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|j| r[i][j] + if i == j { 1.0 } else { 0.0 }));
    let col = (0..3)
        .map(|j| [p[0][j], p[1][j], p[2][j]])
        .max_by(|u, v| {
            let n = |w: &[f64; 3]| w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
            n(u).total_cmp(&n(v))
        })
        .expect("three columns");
    unit(col)
}

/// The order of a proper rotation from its trace.
fn order(r: &[[f64; 3]; 3]) -> u32 {
    let tr = r[0][0] + r[1][1] + r[2][2];
    let theta = ((tr - 1.0) / 2.0).clamp(-1.0, 1.0).acos();
    if theta < 1e-6 {
        1
    } else {
        (2.0 * std::f64::consts::PI / theta).round() as u32
    }
}

/// Names a Cartesian affine map by its linear part.
pub fn classify(cart: &[[f64; 4]; 4]) -> OpKind {
    let l: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| cart[i][j]));
    if det3(&l) > 0.0 {
        match order(&l) {
            1 => OpKind::Identity,
            n => OpKind::Rotation {
                order: n,
                axis: axis(&l),
            },
        }
    } else {
        let p: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| -l[i][j]));
        match order(&p) {
            1 => OpKind::Inversion,
            2 => OpKind::Mirror { normal: axis(&p) },
            n => OpKind::Rotoinversion {
                order: n,
                axis: axis(&p),
            },
        }
    }
}
