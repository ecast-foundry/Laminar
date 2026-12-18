//! PyO3 bindings: `Instance`, `Chain`, `ReferenceCell` and module
//! functions (`sandwich`, `chain`, `orbit`, `compare`, `count`,
//! `polytypes`, `modules`).

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use laminar_core::adjacency::{achiral_adj, burnside_sum_adj, chiral_pairs_adj, orbits_adj};
use laminar_core::augment::{augment_to, count_by_enumeration};
use laminar_core::canonical::{is_canonical, kappa_with, orbit, stabilizer};
use laminar_core::counting::{achiral, burnside_sum, chiral_pairs, orbit_types, orbits};
use laminar_core::instances::close_packed::hagg_symbol;
use laminar_core::periodic::{minimal_period, PeriodGroup, PeriodicSystem};
use laminar_core::row_system::write_row;
use laminar_core::subgroups::{class_of, table_of_marks};
use laminar_core::words::{minimal_period as word_period, word, word_class};
use laminar_core::{BigUint, Elt, Instance, InstanceId, RowChain, Spec, Syntax};
use laminar_io::{
    export, placement_of, to_sandwich, Format, Lattice, Mode, ReferenceCell, Spacing,
    DEFAULT_VACUUM,
};

fn err<E: std::fmt::Display>(e: E) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn syntax(s: &str) -> PyResult<Syntax> {
    s.parse().map_err(err)
}

/// A `BigUint` as a Python `int` (exact, any size).
fn big(py: Python<'_>, x: &BigUint) -> PyResult<Py<PyAny>> {
    let int = py.import("builtins")?.getattr("int")?;
    Ok(int.call1((x.to_string(),))?.unbind())
}

fn build(option: &str, atoms: Option<Vec<String>>) -> PyResult<Arc<Instance>> {
    let id = InstanceId::parse(option).map_err(err)?;
    Ok(Arc::new(id.build(atoms.as_deref()).map_err(err)?))
}

fn element_name(inst: &Instance, g: Elt) -> String {
    let spec = inst.rows.spec();
    let label = spec.group().label(g).to_string();
    match spec
        .element_classes()
        .into_iter()
        .find(|c| c.elements.contains(&g))
    {
        Some(c)
            if c.name != label
                && !c
                    .name
                    .strip_prefix('C')
                    .is_some_and(|d| d.chars().all(|x| x.is_ascii_digit())) =>
        {
            format!("{label} [{}]", c.name)
        }
        _ => label,
    }
}

// ---------------------------------------------------------------------------
// Instance
// ---------------------------------------------------------------------------

/// An option (JAM, square, rectangle, PbO type, close packing): its group,
/// its rows and, for close packing, its adjacency rule.
#[pyclass(name = "Instance", module = "laminar", frozen)]
#[derive(Clone)]
pub struct PyInstance {
    inner: Arc<Instance>,
}

impl PyInstance {
    fn read(&self, text: &str, syn: Syntax) -> PyResult<RowChain> {
        let inst = &self.inner;
        let chain =
            laminar_core::Chain::parse(text, inst.rows.spec().r(), syn, &inst.atom).map_err(err)?;
        let rc = inst.rows.encode(&chain, None).map_err(err)?;
        if let Some(rule) = &inst.rule {
            if !rule.accepts(&rc) {
                return Err(err(format!(
                    "two adjacent layers break the rule '{}'",
                    rule.name()
                )));
            }
        }
        Ok(rc)
    }

    fn wrap(&self, c: RowChain) -> PyChain {
        PyChain {
            inst: self.inner.clone(),
            c,
        }
    }
}

#[pymethods]
impl PyInstance {
    /// `Instance("OneH", atoms=["Mo", "S"])`.
    #[new]
    #[pyo3(signature = (option, atoms=None))]
    fn new(option: &str, atoms: Option<Vec<String>>) -> PyResult<Self> {
        Ok(Self {
            inner: build(option, atoms)?,
        })
    }

    #[getter]
    fn name(&self) -> String {
        self.inner.id.name()
    }
    #[getter]
    fn description(&self) -> String {
        self.inner.id.description()
    }
    #[getter]
    fn spec(&self) -> String {
        self.inner.rows.spec().name().to_string()
    }
    #[getter]
    fn group_order(&self) -> usize {
        self.inner.rows.group().order()
    }
    /// The number of sites `r`.
    #[getter]
    fn sites(&self) -> usize {
        self.inner.rows.spec().r()
    }
    /// The number of valid rows `q`.
    #[getter]
    fn q(&self) -> usize {
        self.inner.rows.q()
    }
    /// The valid rows.
    #[getter]
    fn rows(&self) -> Vec<String> {
        self.inner
            .rows
            .rows()
            .iter()
            .map(|r| write_row(r))
            .collect()
    }
    /// The adjacency rule, if any.
    #[getter]
    fn rule(&self) -> Option<String> {
        self.inner.rule.as_ref().map(|r| r.name().to_string())
    }

    /// Reads a chain (`syntax`: rows, columns or positions).
    #[pyo3(signature = (text, syntax="rows"))]
    fn chain(&self, text: &str, syntax: &str) -> PyResult<PyChain> {
        Ok(self.wrap(self.read(text, self::syntax(syntax)?)?))
    }

    /// The materials of `n` layers: one canonical chain each.
    fn materials(&self, n: usize) -> PyResult<Vec<PyChain>> {
        if n == 0 {
            return Err(err("n must be >= 1"));
        }
        Ok(augment_to(&self.inner.rows, n, self.inner.rule.as_ref())
            .into_iter()
            .map(|c| self.wrap(c))
            .collect())
    }

    /// The number of materials of `n` layers (`method`: burnside or
    /// enumeration). Exact, any size.
    #[pyo3(signature = (n, method="burnside"))]
    fn count(&self, py: Python<'_>, n: usize, method: &str) -> PyResult<Py<PyAny>> {
        let inst = &self.inner;
        let x = match method {
            "burnside" => match &inst.rule {
                None => orbits(&inst.rows, n),
                Some(rule) => orbits_adj(&inst.rows, rule, n),
            },
            "enumeration" => BigUint::from(count_by_enumeration(&inst.rows, n, inst.rule.as_ref())),
            other => {
                return Err(err(format!(
                    "unknown method: {other} (burnside, enumeration)"
                )))
            }
        };
        big(py, &x)
    }

    /// Every count of `n` layers: materials, Burnside sum, achiral, chiral
    /// pairs and (without a rule) the orbit types by class of subgroups.
    fn counts(&self, py: Python<'_>, n: usize) -> PyResult<Py<PyAny>> {
        let inst = &self.inner;
        let rs = &inst.rows;
        let d = PyDict::new(py);
        d.set_item("n", n)?;
        match &inst.rule {
            None => {
                d.set_item("orbits", big(py, &orbits(rs, n))?)?;
                d.set_item("burnside_sum", big(py, &burnside_sum(rs, n))?)?;
                d.set_item("achiral", big(py, &achiral(rs, n))?)?;
                d.set_item("chiral_pairs", big(py, &chiral_pairs(rs, n))?)?;
                let classes = rs.spec().subgroup_classes();
                let types = PyDict::new(py);
                for (c, a) in classes.iter().zip(orbit_types(rs, &classes, n)) {
                    types.set_item(&c.name, big(py, &a)?)?;
                }
                d.set_item("orbit_types", types)?;
            }
            Some(rule) => {
                d.set_item("orbits", big(py, &orbits_adj(rs, rule, n))?)?;
                d.set_item("burnside_sum", big(py, &burnside_sum_adj(rs, rule, n))?)?;
                d.set_item("achiral", big(py, &achiral_adj(rs, rule, n))?)?;
                d.set_item("chiral_pairs", big(py, &chiral_pairs_adj(rs, rule, n))?)?;
            }
        }
        Ok(d.into_any().unbind())
    }

    /// The polytypes of period `k` (Barlow's group, or `polar=True`):
    /// a list of dicts with the canonical chain, its minimal period and,
    /// for close packing, its Hägg symbol.
    #[pyo3(signature = (k, polar=false, syntax=None))]
    fn polytypes(
        &self,
        py: Python<'_>,
        k: usize,
        polar: bool,
        syntax: Option<&str>,
    ) -> PyResult<Vec<Py<PyAny>>> {
        if k == 0 {
            return Err(err("k must be >= 1"));
        }
        let inst = &self.inner;
        let syn = match syntax {
            Some(s) => self::syntax(s)?,
            None => inst.default_syntax,
        };
        let kind = if polar {
            PeriodGroup::Cyclic
        } else {
            PeriodGroup::Dihedral
        };
        let ps = PeriodicSystem::new(&inst.rows, k, kind);
        let mut out = Vec::new();
        for c in ps.polytypes(inst.rule.as_ref()) {
            let d = PyDict::new(py);
            d.set_item("chain", inst.rows.decode(&c).format(syn).map_err(err)?)?;
            d.set_item("minimal_period", minimal_period(&c))?;
            if inst.id == InstanceId::Cp {
                d.set_item("hagg", hagg_symbol(&inst.rows, &c))?;
                // The least word in A, B, C of the polytype (starts with A).
                let abc = ps
                    .group()
                    .elements()
                    .filter_map(|h| {
                        inst.rows
                            .decode(&ps.act(h, &c))
                            .format(Syntax::Positions)
                            .ok()
                    })
                    .min();
                d.set_item("abc", abc)?;
            }
            out.push(d.into_any().unbind());
        }
        Ok(out)
    }

    /// The number of polytypes of period `k`.
    #[pyo3(signature = (k, polar=false))]
    fn count_polytypes(&self, py: Python<'_>, k: usize, polar: bool) -> PyResult<Py<PyAny>> {
        let kind = if polar {
            PeriodGroup::Cyclic
        } else {
            PeriodGroup::Dihedral
        };
        let ps = PeriodicSystem::new(&self.inner.rows, k, kind);
        big(py, &ps.orbits(self.inner.rule.as_ref()))
    }

    /// The classes of elements: `{name: [labels]}`.
    fn element_classes(&self) -> BTreeMap<String, Vec<String>> {
        let spec = self.inner.rows.spec();
        spec.element_classes()
            .into_iter()
            .map(|c| {
                (
                    c.name,
                    c.elements
                        .iter()
                        .map(|&g| spec.group().label(g).to_string())
                        .collect(),
                )
            })
            .collect()
    }

    /// The classes of subgroups, in order: `[(name, order, representative)]`.
    fn subgroup_classes(&self) -> Vec<(String, usize, Vec<String>)> {
        self.inner
            .rows
            .spec()
            .subgroup_classes()
            .iter()
            .map(|c| {
                (
                    c.name.clone(),
                    c.order(),
                    c.representative
                        .elements()
                        .iter()
                        .map(|&g| element_name(&self.inner, g))
                        .collect(),
                )
            })
            .collect()
    }

    /// The table of marks `M[i][j] = |(G/U_i)^{U_j}|`.
    fn table_of_marks(&self) -> Vec<Vec<u64>> {
        let spec = self.inner.rows.spec();
        table_of_marks(spec.group(), &spec.subgroup_classes())
    }

    fn __repr__(&self) -> String {
        format!(
            "Instance({:?}, |G|={}, q={})",
            self.inner.id.name(),
            self.inner.rows.group().order(),
            self.inner.rows.q()
        )
    }
}

// ---------------------------------------------------------------------------
// Chain
// ---------------------------------------------------------------------------

/// A valid chain of an instance.
#[pyclass(name = "Chain", module = "laminar", frozen)]
#[derive(Clone)]
pub struct PyChain {
    inst: Arc<Instance>,
    c: RowChain,
}

impl PyChain {
    /// The word of a JAM chain.
    fn jam_word(&self) -> Option<Vec<u8>> {
        match self.inst.id {
            InstanceId::Jam(o) => word(&self.inst.rows.decode(&self.c), o),
            _ => None,
        }
    }

    fn text(&self, syn: Syntax) -> PyResult<String> {
        self.inst.rows.decode(&self.c).format(syn).map_err(err)
    }
}

#[pymethods]
impl PyChain {
    /// `Chain.parse(text, option, syntax="rows", atoms=None)`.
    #[staticmethod]
    #[pyo3(signature = (text, option, syntax="rows", atoms=None))]
    fn parse(text: &str, option: &str, syntax: &str, atoms: Option<Vec<String>>) -> PyResult<Self> {
        let inst = PyInstance {
            inner: build(option, atoms)?,
        };
        Ok(inst.wrap(inst.read(text, self::syntax(syntax)?)?))
    }

    /// The instance.
    #[getter]
    fn instance(&self) -> PyInstance {
        PyInstance {
            inner: self.inst.clone(),
        }
    }
    /// The number of layers.
    #[getter]
    fn n(&self) -> usize {
        self.c.len()
    }
    /// Rows syntax (Laminar): `+0*j(+k-k)/*j+0(+k-k)`.
    #[getter]
    fn rows(&self) -> PyResult<String> {
        self.text(Syntax::Rows)
    }
    /// Columns syntax (JAM): `+0*j/*j+0/(+k-k)(+k-k)`.
    #[getter]
    fn columns(&self) -> PyResult<String> {
        self.text(Syntax::Columns)
    }
    /// Positions syntax (close packing), or None.
    #[getter]
    fn positions(&self) -> Option<String> {
        self.text(Syntax::Positions).ok()
    }
    /// The chain in a syntax.
    fn format(&self, syntax: &str) -> PyResult<String> {
        self.text(self::syntax(syntax)?)
    }

    /// κ: the canonical chain of the material.
    fn canonical(&self) -> PyChain {
        PyChain {
            inst: self.inst.clone(),
            c: kappa_with(&self.inst.rows, &self.c).0,
        }
    }
    /// An element g with g · chain = κ.
    #[getter]
    fn to_canonical(&self) -> String {
        element_name(&self.inst, kappa_with(&self.inst.rows, &self.c).1)
    }
    #[getter]
    fn is_canonical(&self) -> bool {
        is_canonical(&self.inst.rows, &self.c)
    }
    /// Whether two chains are the same material.
    fn equivalent(&self, other: &PyChain) -> PyResult<bool> {
        if self.inst.id != other.inst.id {
            return Err(err("chains of different options"));
        }
        Ok(kappa_with(&self.inst.rows, &self.c).0 == kappa_with(&other.inst.rows, &other.c).0)
    }

    /// The stabilizer: `{order, class, elements, orbit_size, achiral}`.
    fn stabilizer(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let rs = &self.inst.rows;
        let st = stabilizer(rs, &self.c);
        let classes = rs.spec().subgroup_classes();
        let els = st.elements();
        let d = PyDict::new(py);
        d.set_item("order", els.len())?;
        d.set_item(
            "class",
            class_of(&classes, &st).map(|i| classes[i].name.clone()),
        )?;
        d.set_item(
            "elements",
            els.iter()
                .map(|&g| element_name(&self.inst, g))
                .collect::<Vec<_>>(),
        )?;
        d.set_item("orbit_size", rs.group().order() / els.len())?;
        d.set_item("achiral", els.iter().any(|&g| rs.flips(g)))?;
        Ok(d.into_any().unbind())
    }
    /// The number of chains of the material.
    #[getter]
    fn orbit_size(&self) -> usize {
        self.inst.rows.group().order() / stabilizer(&self.inst.rows, &self.c).order()
    }
    /// Whether the stack turned over is the same material.
    #[getter]
    fn achiral(&self) -> bool {
        stabilizer(&self.inst.rows, &self.c)
            .elements()
            .iter()
            .any(|&g| self.inst.rows.flips(g))
    }

    /// The orbit: `[(chain, [elements g with g · self = chain])]`, κ first.
    fn orbit(&self) -> Vec<(PyChain, Vec<String>)> {
        orbit(&self.inst.rows, &self.c)
            .into_iter()
            .map(|m| {
                (
                    PyChain {
                        inst: self.inst.clone(),
                        c: m.chain,
                    },
                    m.elements
                        .iter()
                        .map(|&g| element_name(&self.inst, g))
                        .collect(),
                )
            })
            .collect()
    }

    /// JAM options: the word (the site of the distinguished token of each
    /// layer), or None. A list of ints: PyO3 would make a `Vec<u8>` bytes.
    #[getter]
    fn word(&self) -> Option<Vec<u32>> {
        self.jam_word()
            .map(|w| w.into_iter().map(u32::from).collect())
    }
    /// JAM options: the class of the word (`PP`, `Pp`, `pP`, `Ap`).
    #[getter]
    fn word_class(&self) -> Option<String> {
        self.jam_word().map(|w| word_class(&w).to_string())
    }
    /// JAM options: the minimal period of the word, if periodic.
    #[getter]
    fn word_period(&self) -> Option<usize> {
        self.jam_word().and_then(|w| word_period(&w))
    }

    /// The structure in a format (`cif`, `poscar`, `xyz`), as a `slab` (the
    /// open stack, with vacuum: the default) or as `bulk` (the periodic
    /// crystal whose period is the chain: for a polytype).
    #[pyo3(signature = (cell, format="cif", mode="slab"))]
    fn export(
        &self,
        cell: PyRef<'_, PyReferenceCell>,
        format: &str,
        mode: &str,
    ) -> PyResult<String> {
        let f = Format::parse(format)
            .ok_or_else(|| err(format!("unknown format: {format} (cif, poscar, xyz)")))?;
        let m =
            Mode::parse(mode).ok_or_else(|| err(format!("unknown mode: {mode} (slab, bulk)")))?;
        let title = format!("{} {}", self.inst.id.name(), self.text(Syntax::Rows)?);
        export(
            &self.inst.rows.decode(&self.c),
            &cell.inner,
            placement_of(self.inst.rows.spec()),
            m,
            f,
            &title,
        )
        .map_err(err)
    }
    /// The structure as CIF.
    #[pyo3(signature = (cell, mode="slab"))]
    fn to_cif(&self, cell: PyRef<'_, PyReferenceCell>, mode: &str) -> PyResult<String> {
        self.export(cell, "cif", mode)
    }
    /// The material as a `.sandwich` file (JSON) for a viewer: its group,
    /// the rigid motion of each element and every chain of its orbit.
    #[pyo3(signature = (cell, mode="slab"))]
    fn to_sandwich(&self, cell: PyRef<'_, PyReferenceCell>, mode: &str) -> PyResult<String> {
        let m =
            Mode::parse(mode).ok_or_else(|| err(format!("unknown mode: {mode} (slab, bulk)")))?;
        let title = format!("{} {}", self.inst.id.name(), self.text(Syntax::Rows)?);
        to_sandwich(&self.inst, &cell.inner, &self.c, m, &title).map_err(err)
    }
    /// The structure as `ase.Atoms` (needs `ase`).
    #[pyo3(signature = (cell, mode="slab"))]
    fn to_ase(
        &self,
        py: Python<'_>,
        cell: PyRef<'_, PyReferenceCell>,
        mode: &str,
    ) -> PyResult<Py<PyAny>> {
        let xyz = self.export(cell, "xyz", mode)?;
        let string_io = py.import("io")?.getattr("StringIO")?.call1((xyz,))?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("format", "extxyz")?;
        let atoms = py
            .import("ase.io")?
            .getattr("read")?
            .call((string_io,), Some(&kwargs))?;
        Ok(atoms.unbind())
    }

    fn __eq__(&self, other: &PyChain) -> bool {
        self.inst.id == other.inst.id && self.c == other.c
    }
    fn __hash__(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.inst.id.name().hash(&mut h);
        self.c.hash(&mut h);
        h.finish()
    }
    fn __str__(&self) -> PyResult<String> {
        self.text(self.inst.default_syntax)
    }
    fn __repr__(&self) -> PyResult<String> {
        Ok(format!(
            "Chain({:?}, option={:?})",
            self.text(self.inst.default_syntax)?,
            self.inst.id.name()
        ))
    }
}

// ---------------------------------------------------------------------------
// ReferenceCell
// ---------------------------------------------------------------------------

/// Lattice, heights and species for exporting structures.
#[pyclass(name = "ReferenceCell", module = "laminar")]
#[derive(Clone)]
pub struct PyReferenceCell {
    inner: ReferenceCell,
}

#[pymethods]
impl PyReferenceCell {
    /// `ReferenceCell(a, *, d=None, c=None, layers=None, z_up=0.0,
    /// z_down=0.0, heights=None, vacuum=15.0, shift=0.0, species_map=None,
    /// lattice="hexagonal", b=None)`.
    ///
    /// `d` is the distance between the planes of adjacent layers (Å); or
    /// give `c` and `layers` of a known polytype (`d = c / layers`). An atom
    /// in `heights` goes at `±h`; the others at `z_up`, `z_down = −z_up`.
    #[new]
    #[pyo3(signature = (
        a, *, d=None, c=None, layers=None, z_up=0.0, z_down=0.0, heights=None,
        vacuum=DEFAULT_VACUUM, shift=0.0, species_map=None, lattice="hexagonal", b=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        a: f64,
        d: Option<f64>,
        c: Option<f64>,
        layers: Option<usize>,
        z_up: f64,
        z_down: f64,
        heights: Option<std::collections::HashMap<String, f64>>,
        vacuum: f64,
        shift: f64,
        species_map: Option<std::collections::HashMap<String, String>>,
        lattice: &str,
        b: Option<f64>,
    ) -> PyResult<Self> {
        let d = match (d, c, layers) {
            (Some(d), None, None) => d,
            (None, Some(c), Some(k)) if k > 0 => c / k as f64,
            _ => {
                return Err(err(
                    "give d (Å between adjacent layers), or c and layers of a period",
                ))
            }
        };
        let lattice = match (lattice, b) {
            ("hexagonal", None) => Lattice::Hexagonal,
            ("square", None) => Lattice::Square,
            ("rectangular", Some(b)) => Lattice::Rectangular { b },
            _ => {
                return Err(err(
                    "lattice: 'hexagonal', 'square', or 'rectangular' with b",
                ))
            }
        };
        let inner = ReferenceCell {
            a,
            spacing: Spacing::Uniform(d),
            z_up,
            z_down,
            heights: heights.unwrap_or_default(),
            vacuum,
            shift,
            species_map: species_map.unwrap_or_default(),
            lattice,
        };
        inner.check_lengths().map_err(err)?;
        Ok(Self { inner })
    }

    #[staticmethod]
    fn from_toml(path: &str) -> PyResult<Self> {
        let cell = ReferenceCell::from_toml(Path::new(path))
            .map_err(|e| PyIOError::new_err(e.to_string()))?;
        Ok(Self { inner: cell })
    }

    #[getter]
    fn a(&self) -> f64 {
        self.inner.a
    }
    #[getter]
    fn b(&self) -> f64 {
        self.inner.b()
    }
    /// The distance between the planes of adjacent layers (Å).
    #[getter]
    fn d(&self) -> f64 {
        let Spacing::Uniform(d) = self.inner.spacing else {
            unreachable!("only uniform spacing")
        };
        d
    }
    #[getter]
    fn vacuum(&self) -> f64 {
        self.inner.vacuum
    }
    /// In-plane displacement of the atoms `*a@d` (Å).
    #[getter]
    fn shift(&self) -> f64 {
        self.inner.shift
    }
    #[getter]
    fn heights(&self) -> std::collections::HashMap<String, f64> {
        self.inner.heights.clone()
    }
    #[getter]
    fn z_up(&self) -> f64 {
        self.inner.z_up
    }
    #[getter]
    fn z_down(&self) -> f64 {
        self.inner.z_down
    }
    #[getter]
    fn lattice(&self) -> &'static str {
        self.inner.lattice.name()
    }
    #[getter]
    fn species_map(&self) -> std::collections::HashMap<String, String> {
        self.inner.species_map.clone()
    }

    fn __repr__(&self) -> String {
        format!(
            "ReferenceCell(a={}, d={}, z_up={}, z_down={}, lattice={:?})",
            self.inner.a,
            self.d(),
            self.inner.z_up,
            self.inner.z_down,
            self.inner.lattice.name()
        )
    }
}

// ---------------------------------------------------------------------------
// Module functions
// ---------------------------------------------------------------------------

/// `materials(n, option, count=False, syntax="rows", atoms=None)`: the
/// canonical chains of the materials of `n` layers (as text), or their
/// number.
#[pyfunction]
#[pyo3(signature = (n, option, count=false, syntax=None, atoms=None))]
fn materials(
    py: Python<'_>,
    n: usize,
    option: &str,
    count: bool,
    syntax: Option<&str>,
    atoms: Option<Vec<String>>,
) -> PyResult<Py<PyAny>> {
    let inst = PyInstance {
        inner: build(option, atoms)?,
    };
    if count {
        return inst.count(py, n, "burnside");
    }
    let syn = match syntax {
        Some(s) => self::syntax(s)?,
        None => inst.inner.default_syntax,
    };
    let texts = inst
        .materials(n)?
        .iter()
        .map(|c| c.text(syn))
        .collect::<PyResult<Vec<String>>>()?;
    Ok(texts.into_pyobject(py)?.into_any().unbind())
}

/// `chain(text, option, syntax="rows", atoms=None)`.
#[pyfunction]
#[pyo3(signature = (text, option, syntax="rows", atoms=None))]
fn chain(text: &str, option: &str, syntax: &str, atoms: Option<Vec<String>>) -> PyResult<PyChain> {
    PyChain::parse(text, option, syntax, atoms)
}

/// `orbit(text, option, syntax="rows", to=None, atoms=None)`: the chains
/// of the material, as `[(text, [elements])]`, κ first.
#[pyfunction]
#[pyo3(signature = (text, option, syntax="rows", to=None, atoms=None))]
fn orbit_of(
    text: &str,
    option: &str,
    syntax: &str,
    to: Option<&str>,
    atoms: Option<Vec<String>>,
) -> PyResult<Vec<(String, Vec<String>)>> {
    let c = PyChain::parse(text, option, syntax, atoms)?;
    let out = self::syntax(to.unwrap_or(syntax))?;
    c.orbit()
        .into_iter()
        .map(|(m, els)| Ok((m.text(out)?, els)))
        .collect()
}

/// `compare(chains, option, syntax="rows", atoms=None)`.
#[pyfunction]
#[pyo3(signature = (chains, option, syntax="rows", atoms=None))]
fn compare(
    py: Python<'_>,
    chains: Vec<String>,
    option: &str,
    syntax: &str,
    atoms: Option<Vec<String>>,
) -> PyResult<Py<PyAny>> {
    let inst = PyInstance {
        inner: build(option, atoms)?,
    };
    let syn = self::syntax(syntax)?;
    let mut canonical_keys = BTreeMap::new();
    let mut orbits: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (i, raw) in chains.iter().enumerate() {
        let c = inst
            .read(raw, syn)
            .map_err(|e| err(format!("chain {i} ({raw}): {e}")))?;
        let k = inst
            .inner
            .rows
            .decode(&kappa_with(&inst.inner.rows, &c).0)
            .format(syn)
            .map_err(err)?;
        canonical_keys.insert(raw.clone(), k.clone());
        orbits.entry(k).or_default().push(raw.clone());
    }
    let d = PyDict::new(py);
    d.set_item("equivalent", orbits.len() == 1)?;
    d.set_item("canonical_keys", canonical_keys)?;
    d.set_item("orbits", orbits)?;
    Ok(d.into_any().unbind())
}

/// `modules()`: the options, syntaxes and export formats.
#[pyfunction]
fn modules(py: Python<'_>) -> PyResult<Py<PyAny>> {
    let d = PyDict::new(py);
    d.set_item(
        "options",
        InstanceId::all()
            .iter()
            .map(|i| i.name())
            .collect::<Vec<_>>(),
    )?;
    d.set_item("syntaxes", vec!["rows", "columns", "positions"])?;
    d.set_item("export_formats", vec!["cif", "poscar", "xyz"])?;
    Ok(d.into_any().unbind())
}

/// `version()`.
#[pyfunction]
fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

#[pymodule]
fn laminar(_py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyInstance>()?;
    m.add_class::<PyChain>()?;
    m.add_class::<PyReferenceCell>()?;
    m.add_function(wrap_pyfunction!(materials, m)?)?;
    m.add_function(wrap_pyfunction!(chain, m)?)?;
    m.add_function(wrap_pyfunction!(orbit_of, m)?)?;
    m.add("orbit", m.getattr("orbit_of")?)?;
    m.add_function(wrap_pyfunction!(compare, m)?)?;
    m.add_function(wrap_pyfunction!(modules, m)?)?;
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
