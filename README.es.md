# Laminar
[Read in English](README.md)

Un workspace de Rust para la enumeración exacta, canonicalización, conteo y exportación de configuraciones de apilamiento en materiales laminares. Incluye una CLI y bindings de Python.

Laminar está construido sobre **[Strata](https://github.com/ecast-foundry/Strata)** (Lean 4), la referencia certificada de sus conceptos y números. En los términos de Strata, un material laminar es un *G-conjunto columnar*: una cadena de `n` capas, una fila de tokens por capa, bajo un grupo finito `G` que actúa sobre los sitios, los tokens y las capas. JAM es una instancia; las celdas hexagonal, cuadrada, rectangular, tipo PbO y de empaquetamiento compacto comparten un mismo núcleo genérico. Cada número que calcula Laminar se prueba contra los valores que Strata demuestra ([`docs/strata.md`](docs/strata.md)).

- Versión: `0.2.0-dev` (sin publicar; la última publicada es `0.1.0`)
- Licencia: AGPL-3.0-or-later
- Zenodo (v0.1.0): [10.5281/zenodo.24064345](https://doi.org/10.5281/zenodo.24064345) (concepto: [10.5281/zenodo.23628779](https://doi.org/10.5281/zenodo.23628779))

## Vocabulario

Laminar usa el vocabulario de Strata (`docs/NOTATION.md` en Strata), en snake_case.

| nivel | palabras |
|---|---|
| físico | **site** (sitio: una posición lateral de la celda), **layer** (capa), **stack** (apilamiento), **material** (un apilamiento salvo simetría) |
| escrito | **column** (columna: los tokens de un sitio), **token** (`+0`, `+a`, `-a`, `*a`, `(+a-b)`), **row** (fila: los tokens de una capa), **chain** (cadena: `n` filas) |

`n` es el número de capas y `k` el periodo de un apilamiento periódico. Un material es una órbita de cadenas; su **cadena canónica** κ es la menor cadena de la órbita.

## Dos formas de escribir una cadena

Ambas sintaxis se leen y escriben en todas partes (`--syntax`, `--to`):

| sintaxis | qué se enumera | ejemplo (bicapa de MoS₂ 1H) |
|---|---|---|
| `rows` (Laminar) | cada capa: su fila de tokens, capas separadas por `/` | `+0*j(+k-k)/*j+0(+k-k)` |
| `columns` (JAM) | cada sitio: su columna de tokens, de la capa inferior hacia arriba, sitios separados por `/` | `+0*j/*j+0/(+k-k)(+k-k)` |
| `positions` (empaquetamiento compacto) | cada capa: la letra de su sitio ocupado | `ABAC` |

## Alcance

| celda | opciones (`-o`) | grupo |
|---|---|---|
| hexagonal (JAM) | `PL`, `BPL`, `BU`, `BBU`, `OneH`, `OneT`, `Janus1H`, `Janus1T` (o `1`–`8`) | `S₃ × ℤ/2`, orden 12 |
| cuadrada | `sq:adjP`, `sq:diagP`, `sq:adjB`, `sq:diagB` | `D₄ × ℤ/2`, 16 |
| rectangular | `rect:longP`, `rect:shortP`, `rect:diagP`, `rect:longB`, `rect:shortB`, `rect:diagB` | `D₂ × ℤ/2`, 8 |
| tipo PbO | `pbo:fese`, `pbo:janus`, `pbo:fete`; Fe desplazado en el plano: `pbo:polar`, `pbo:antipolar` (`*Fe@+x`) | orden 64 |
| empaquetamiento compacto | `cp` (capas adyacentes en posiciones distintas) | `S₃ × ℤ/2`, 12 |

| capacidad | |
|---|---|
| forma canónica κ, órbita, estabilizador y su clase `U1…U10` | cualquier instancia |
| enumeración (aumentación canónica, en paralelo) | cualquier instancia, con reglas de adyacencia |
| conteos exactos (Burnside por perfiles, precisión arbitraria) | materiales, puntos fijos por clase, marcas, tipos de órbita, aquirales, pares quirales |
| apilamientos periódicos | politipos (Barlow `D_k` y polar `C_k`), símbolos de Hägg |
| heteroapilamientos | varias clases de capa, polinomios de composición |
| muestreo | uniforme sobre los materiales (MCMC), con reglas de adyacencia |
| exportación | CIF, POSCAR, XYZ extendido (redes hexagonal, cuadrada, rectangular) |
| interfaces | CLI, biblioteca de Rust, Python (PyO3) |


## Inicio rápido

### CLI

```bash
# Contar los materiales de n capas (exacto, cualquier n)
laminar materials -o PL -n 6 -q                 # 70
laminar materials -o Janus1T -n 30 -q           # 19781359483314155663086382481408

# Listarlos, en filas o en las columnas de JAM, con átomos con nombre
laminar materials -o OneH --atoms Mo,S -n 2 -e stdout --syntax columns --details

# Una cadena: ambas sintaxis, forma canónica, estabilizador, quiralidad
laminar chain "*j+0(+k-k)/+0*j(+k-k)" -o OneH
laminar chain "+0*j/*j+0/(+k-k)(+k-k)" -o OneH --syntax columns --json

# Exportar una cadena (o su forma canónica) como estructura
laminar chain "*j+0(+k-k)/+0*j(+k-k)" -o OneH -e cif --reference-cell examples/MoS2_1H.toml
laminar chain "*j+0(+k-k)/+0*j(+k-k)" -o OneH -e stdout --canonical --to columns

# Todas las cadenas de su material, con los elementos del grupo que las producen
laminar orbit "*j+0(+k-k)/+0*j(+k-k)" -o OneH --to columns
laminar orbit "*j+0(+k-k)/+0*j(+k-k)" -o OneH -e poscar --output out/ --reference-cell examples/MoS2_1H.toml

# ¿Son el mismo material?
laminar compare "+0*j(+k-k)" "*j+0(+k-k)" -o OneH

# Tablas como en la exportación de Strata
laminar count -o BU -n 2..10 --types
laminar group -o BBU
laminar polytypes -k 1..8                       # empaquetamiento compacto
laminar hetero --kind OneH --kind Janus1H -n 1..4

# Cada material de n capas como archivo de estructura (slabs: pilas abiertas con vacío)
laminar materials -o OneH -n 4 -e cif --output out/ --reference-cell examples/MoS2_1H.toml

# Cada politipo de periodo k como archivo de estructura (bulk: cristales periódicos)
laminar polytypes -o cp --atoms Si -k 6 -e cif --output out/ --reference-cell cp.toml
```

Las estructuras siguen al objeto que se cuenta. Una pila abierta (`chain`, `orbit`, `materials`) se escribe como **slab**: sus `n` capas con `vacuum` arriba y abajo. Un politipo (`polytypes`) se escribe como **bulk**: un periodo por celda, la capa `k − 1` seguida de la capa `0`. `--bulk` y `--slab` cambian esto, con un aviso. La celda de referencia da `d`, la distancia entre capas adyacentes (una constante del material; o `c` y `layers` de un politipo conocido), y las alturas de los átomos. Esas alturas deben ser especulares, porque voltear la pila es una simetría. Un átomo con altura propia va en `[heights]` (S y Se del MoSSe Janus, `examples/MoSSe_Janus1H.toml`).

`laminar modules` enumera las opciones, sintaxis y formatos. Un archivo de configuración (`./.laminar.conf` o `~/.config/laminar/laminar.conf`, ver `examples/laminar.conf`) puede fijar `option`, `layers`, `syntax`, `atoms`, `output`, `export_format` y `reference_cell`.

### Rust

```rust
use laminar_core::augment::augment_to;
use laminar_core::canonical::{kappa, orbit};
use laminar_core::counting::orbits;
use laminar_core::instances::jam::JamOption;
use laminar_core::{Chain, Syntax};

let rows = JamOption::OneH.row_system(None)?;          // las 6 filas válidas
let chain = Chain::parse("+0*j/*j+0/(+k-k)(+k-k)", 3, Syntax::Columns, "X")?;
let c = rows.encode(&chain, None)?;                     // valida cada fila
println!("κ = {}", rows.decode(&kappa(&rows, &c)));
for m in orbit(&rows, &c) {
    println!("{}", rows.decode(&m.chain).format(Syntax::Columns)?);
}
assert_eq!(augment_to(&rows, 2, None).len(), 5);
assert_eq!(orbits(&rows, 2), 5u32.into());
```

### Python

```python
import laminar

laminar.materials(n=6, option="PL", count=True)          # 70

oneh = laminar.Instance("OneH", atoms=["Mo", "S"])
for m in oneh.materials(2):
    print(m.rows, m.columns, m.stabilizer()["class"])

c = laminar.chain("*j+0(+k-k)/+0*j(+k-k)", option="OneH")
print(c.canonical().rows, c.to_canonical, c.achiral)
for chain, elements in c.orbit():
    print(chain.columns, elements)

cell = laminar.ReferenceCell(a=3.16, d=6.15, z_up=1.56, z_down=-1.56,
                             species_map={"j": "Mo", "k": "S"})
print(c.export(cell, "poscar"))
atoms = c.to_ase(cell)                                  # requiere ase
```

Ver [`crates/laminar-py/README.md`](crates/laminar-py/README.md) y `examples/python_quickstart.py`.

## Arquitectura

```text
Laminar/
├── crates/
│   ├── laminar-core/     # G-conjuntos columnares: grupos, specs, sistemas de filas, cadenas, κ,
│   │                     # aumentación, conteo, adyacencia, politipos, clases de capa, instancias
│   ├── laminar-io/       # ReferenceCell; CIF, POSCAR, XYZ extendido
│   ├── laminar-cli/      # materials, chain, orbit, compare, count, group, polytypes, hetero, modules
│   ├── laminar-py/       # bindings PyO3
│   ├── laminar-markov/   # muestreo (MCMC, uniforme sobre los materiales)
│   └── skeleton/         # esqueleto: cadena → κ → CIF
├── docs/                 # strata.md (la referencia), architecture.md
├── examples/             # celdas de referencia, configuración, quickstart de Python
├── experiments/          # paridad con tablas publicadas, validación con pymatgen
└── spec/                 # CHANGELOG, diseño del muestreo
```

El mapa de módulos con su contraparte en Strata está en [`docs/architecture.md`](docs/architecture.md).

## Validación

| verificación | resultado |
|---|---|
| exportación de Strata (`strata-jam.json`): 8 opciones × `n = 2..16`, heteroapilamientos, empaquetamiento compacto | cada número, por conteo y por enumeración |
| cuadrada, rectangular, tipo PbO | relaciones demostradas en Strata, Burnside = enumeración, fórmulas cerradas de Strata |
| tests | 156 de Rust + 31 de Python, 0 fallos |
| conteos vs tablas publicadas | 36/37 coinciden; el otro es una errata del artículo (PL, n = 6: impreso 66, Strata 70) |
| validación externa con pymatgen | 12 casos: cada CIF se lee con la fórmula correcta, cada órbita da una sola estructura salvo isometría |

Reproducir:

```bash
./scripts/check.sh
cargo test --workspace --release
python experiments/parity_canonjam.py
python experiments/validate_vs_pymatgen.py
cd crates/laminar-py && source .venv/bin/activate && maturin develop --release && python -m pytest python/tests/ -v
```

## Hoja de ruta

| etapa | descripción | estado |
|---|---|---|
| blueprint de Strata 1–7 | vocabulario, núcleo genérico, perfiles, otras celdas, adyacencia, politipos, clases de capa | hecho |
| muestreo | cadenas de Markov sobre el espacio de órbitas | hecho |
| CLI `sample` | con diagnósticos (R̂, ESS, tipos de órbita contra los conteos exactos) | hecho |
| caso de estudio DFT | | planeado |
| publicación | artículo de software, crates.io, PyPI | planeado |

Historial completo: [`spec/CHANGELOG.md`](spec/CHANGELOG.md).

## Cita

```
Castillo, E. (2026). Laminar: Infrastructure for laminar stacking
(Version 0.1.0) [Computer software].
https://doi.org/10.5281/zenodo.24064345
```

El DOI de concepto (`10.5281/zenodo.23628779`) siempre apunta a la última versión. El botón "Cite this repository" de GitHub genera el BibTeX desde `CITATION.cff`.

## Licencia y gobernanza

Licenciado bajo AGPL-3.0-or-later (`LICENSE`). Proyecto dirigido por su fundador (`GOVERNANCE.md`); el nombre "Laminar" es una marca (`TRADEMARK.md`). Contribuciones bajo DCO (`CONTRIBUTING.md`).
