// The words of the interface, in Spanish and English.
//
// Static text carries `data-i18n="key"` (text), `data-i18n-title="key"`
// (tooltip) or `data-i18n-html="key"`; dynamic text calls `t(key, vars)`,
// with `{name}` placeholders.

const STR = {
  es: {
    subtitle: 'visor de materiales laminares de Laminar',
    file: 'Archivo',
    open: 'Abrir .sandwich…',
    examples: '— ejemplos —',
    material: 'Material',
    layers: 'Capas',
    assemble: 'Ensamblar',
    allLayers: 'Todas',
    displacements: 'Desplazamientos',
    arrows: 'flechas en los átomos desplazados',
    exaggerate: 'Exagerar',
    ghostNote: 'Con ×2 o más, un fantasma marca el sitio que el átomo dejó.',
    view: 'Vista',
    color: 'Color',
    bySpecies: 'por especie',
    byLayer: 'por capa',
    replicas: 'Réplicas',
    atoms: 'Átomos',
    duration: 'Duración',
    repatch: 'Reacomodar réplicas',
    repatchTitle: 'Vuelve a dibujar las réplicas en la celda; la cámara no se mueve',
    bonds: 'enlaces',
    cell: 'celda',
    ortho: 'proyección ortográfica',
    dark: 'fondo oscuro',
    side: 'lateral',
    export: 'Exportar',
    record: '● Grabar vídeo',
    stop: '■ Detener',
    drop: 'Arrastra aquí un archivo <span class="mono">.sandwich</span> o elige un ejemplo',
    group: 'Grupo',
    groupNote: 'Clic: aplica el elemento al material mostrado. <span style="color:var(--fix)">▢</span> deja fijo el material (estabilizador); <span style="color:var(--flip)">↕</span> voltea la pila.',
    orbit: 'Órbita',
    // dynamic
    instance: 'instancia',
    cellFact: 'celda',
    nLayers: 'capas',
    orbitSize: '|órbita|',
    stabSize: '|estab.|',
    chirality: 'quiralidad',
    achiral: 'aquiral',
    chiral: 'quiral',
    columns: 'columnas',
    layer: 'capa',
    position: 'posición {n}',
    bottom: ' (abajo)',
    top: ' (arriba)',
    order: 'orden {n}, {spec}',
    klass: 'clase {c}',
    orbitSub: '{n} cadenas; clic: ir a esa cadena con un elemento del grupo',
    given: 'dado',
    shownAs: 'Se ve como: {how}.',
    sameMember: 'Miembro {a} → el mismo: <b>{g}</b> está en su estabilizador.',
    toMember: 'Miembro {a} → miembro {b}.',
    notSandwich: 'No es un archivo .sandwich v1',
    cannotRead: 'No se pudo leer {url} ({why}). Desde file:// los ejemplos no cargan: sirve la carpeta con  python3 -m http.server -d viewer  o abre el archivo con el botón.',
    // example groups
    gJam: 'Planares y ondulados (JAM)',
    gTmd: 'Dicalcogenuros (TMD)',
    gCp: 'Empaquetamiento compacto',
    gSqRect: 'Celdas cuadrada y rectangular',
    gPbo: 'Tipo PbO (FeSe)',
    exGrAB: 'grafeno, bicapa AB (Bernal)',
    exGrABC: 'grafeno, tricapa ABC (romboédrica)',
    exBnAA: 'h-BN, bicapa AA′ (B sobre N)',
    exBnChiral: 'h-BN, bicapa quiral',
    exSi: 'siliceno ondulado, bicapa quiral',
    exMoS2chiral: 'MoS₂ 1H, bicapa quiral',
    exMoS2_2H: 'MoS₂ 2H, tricapa',
    exMoS2_3R: 'MoS₂ 3R, tricapa',
    exTiS2: 'TiS₂ 1T, bicapa quiral',
    exJanus1H: 'MoSSe Janus 1H, bicapa',
    exJanus1T: 'MoSSe Janus 1T, bicapa',
    exCuFcc: 'Cu, ABC (fcc)',
    exCuHcp: 'Cu, ABAB (hcp)',
    exSquare: 'cuadrada (ilustrativa), bicapa',
    exRect: 'rectangular (ilustrativa), bicapa',
    exFeSeShift: 'FeSe, bicapa desplazada',
    exFeSeTe: 'FeSe/FeTe Janus, bicapa quiral',
    exPolar: 'FeSe con Fe desplazado: polar, tricapa',
    exAntipolar: 'FeSe con Fe desplazado: antipolar, bicapa',
  },
  en: {
    subtitle: "a viewer of Laminar's layered materials",
    file: 'File',
    open: 'Open .sandwich…',
    examples: '— examples —',
    material: 'Material',
    layers: 'Layers',
    assemble: 'Assemble',
    allLayers: 'All',
    displacements: 'Displacements',
    arrows: 'arrows on displaced atoms',
    exaggerate: 'Exaggerate',
    ghostNote: 'From ×2 on, a ghost marks the site the atom left.',
    view: 'View',
    color: 'Color',
    bySpecies: 'by species',
    byLayer: 'by layer',
    replicas: 'Replicas',
    atoms: 'Atoms',
    duration: 'Duration',
    repatch: 'Re-tile replicas',
    repatchTitle: 'Redraws the replicas inside the cell; the camera does not move',
    bonds: 'bonds',
    cell: 'cell',
    ortho: 'orthographic projection',
    dark: 'dark background',
    side: 'side',
    export: 'Export',
    record: '● Record video',
    stop: '■ Stop',
    drop: 'Drop a <span class="mono">.sandwich</span> file here or pick an example',
    group: 'Group',
    groupNote: 'Click: applies the element to the material shown. <span style="color:var(--fix)">▢</span> fixes the material (stabilizer); <span style="color:var(--flip)">↕</span> turns the stack over.',
    orbit: 'Orbit',
    instance: 'instance',
    cellFact: 'cell',
    nLayers: 'layers',
    orbitSize: '|orbit|',
    stabSize: '|stab.|',
    chirality: 'chirality',
    achiral: 'achiral',
    chiral: 'chiral',
    columns: 'columns',
    layer: 'layer',
    position: 'position {n}',
    bottom: ' (bottom)',
    top: ' (top)',
    order: 'order {n}, {spec}',
    klass: 'class {c}',
    orbitSub: '{n} chains; click: go to that chain by an element of the group',
    given: 'given',
    shownAs: 'Shown as: {how}.',
    sameMember: 'Member {a} → the same one: <b>{g}</b> is in its stabilizer.',
    toMember: 'Member {a} → member {b}.',
    notSandwich: 'Not a .sandwich v1 file',
    cannotRead: 'Could not read {url} ({why}). From file:// the examples do not load: serve the folder with  python3 -m http.server -d viewer  or open the file with the button.',
    gJam: 'Planar and buckled (JAM)',
    gTmd: 'Dichalcogenides (TMD)',
    gCp: 'Close packing',
    gSqRect: 'Square and rectangular cells',
    gPbo: 'PbO type (FeSe)',
    exGrAB: 'graphene, AB bilayer (Bernal)',
    exGrABC: 'graphene, ABC trilayer (rhombohedral)',
    exBnAA: "h-BN, AA′ bilayer (B over N)",
    exBnChiral: 'h-BN, chiral bilayer',
    exSi: 'buckled silicene, chiral bilayer',
    exMoS2chiral: 'MoS₂ 1H, chiral bilayer',
    exMoS2_2H: 'MoS₂ 2H, trilayer',
    exMoS2_3R: 'MoS₂ 3R, trilayer',
    exTiS2: 'TiS₂ 1T, chiral bilayer',
    exJanus1H: 'MoSSe Janus 1H, bilayer',
    exJanus1T: 'MoSSe Janus 1T, bilayer',
    exCuFcc: 'Cu, ABC (fcc)',
    exCuHcp: 'Cu, ABAB (hcp)',
    exSquare: 'square (illustrative), bilayer',
    exRect: 'rectangular (illustrative), bilayer',
    exFeSeShift: 'FeSe, shifted bilayer',
    exFeSeTe: 'FeSe/FeTe Janus, chiral bilayer',
    exPolar: 'FeSe with Fe displaced: polar, trilayer',
    exAntipolar: 'FeSe with Fe displaced: antipolar, bilayer',
  },
};

const stored = (() => {
  try {
    return localStorage.getItem('sandwich.lang');
  } catch {
    return null;
  }
})();
let lang = stored || ((navigator.language || 'es').toLowerCase().startsWith('es') ? 'es' : 'en');

export const getLang = () => lang;

export function setLang(l) {
  lang = STR[l] ? l : 'es';
  try {
    localStorage.setItem('sandwich.lang', lang);
  } catch {
    /* private mode */
  }
  document.documentElement.lang = lang;
  applyStatic();
}

export function t(key, vars = {}) {
  const s = STR[lang][key] ?? STR.es[key] ?? key;
  return s.replace(/\{(\w+)\}/g, (_, k) => (vars[k] ?? `{${k}}`));
}

export function applyStatic(root = document) {
  root.querySelectorAll('[data-i18n]').forEach((e) => (e.textContent = t(e.dataset.i18n)));
  root.querySelectorAll('[data-i18n-html]').forEach((e) => (e.innerHTML = t(e.dataset.i18nHtml)));
  root.querySelectorAll('[data-i18n-title]').forEach((e) => (e.title = t(e.dataset.i18nTitle)));
  root.querySelectorAll('[data-i18n-label]').forEach((e) => (e.label = t(e.dataset.i18nLabel)));
  root.querySelectorAll('[data-lang]').forEach((e) => e.classList.toggle('on', e.dataset.lang === lang));
}

/** Every key of one language is in the other (for the tests). */
export const KEYS = { es: Object.keys(STR.es), en: Object.keys(STR.en) };
