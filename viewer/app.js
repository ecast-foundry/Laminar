// Sandwich: a viewer of `.sandwich` files (Laminar's materials).
//
// Shows the chain of a material as a structure, and moves it by the
// elements of its group: the motion of g carries the member shown onto
// g · (member), another chain of the same orbit (or the same one, if g is
// in its stabilizer). The structure stays where the motion leaves it: its
// atoms are those of the new member, up to lattice translations. Layers keep
// a letter (A, B, …) that travels with them, so that turning the stack over
// can be followed.

import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { RoomEnvironment } from 'three/addons/environments/RoomEnvironment.js';
import { EffectComposer } from 'three/addons/postprocessing/EffectComposer.js';
import { RenderPass } from 'three/addons/postprocessing/RenderPass.js';
import { GTAOPass } from 'three/addons/postprocessing/GTAOPass.js';
import { ShaderPass } from 'three/addons/postprocessing/ShaderPass.js';
import { LineSegments2 } from 'three/addons/lines/LineSegments2.js';
import { LineSegmentsGeometry } from 'three/addons/lines/LineSegmentsGeometry.js';
import { LineMaterial } from 'three/addons/lines/LineMaterial.js';

import {
  add, along, centroid, decompose, describe, describePlan, endpoint, inv3, mulMV, norm,
  latticeTurns, layerAlong, layerSlides, normalize, pathLinear, plan, rot, scale, slide, sub,
} from './motion.js';
import { element, LAYER_COLORS } from './elements.js';
import { getLang, setLang, t } from './i18n.js';
import {
  identityOf, orderOf, placement, powers, runOf, startTrail, step, toMember, undoStep,
} from './trail.js';

const $ = (id) => document.getElementById(id);
const view = $('view');

// ---------------------------------------------------------------- scene

// The canvas is transparent: the page shows through it (white, or dark), and
// an exported PNG keeps only the structure, with exact soft edges.
const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, preserveDrawingBuffer: true });
renderer.setClearColor(0x000000, 0);
renderer.toneMapping = THREE.ACESFilmicToneMapping;
renderer.toneMappingExposure = 1.05;
view.appendChild(renderer.domElement);

// Supersampling: the picture is drawn at least twice as fine as the screen and
// the browser averages it down. With ambient occlusion this is what keeps the
// shading smooth: its noise and its edges average out below a pixel.
const screenRatio = () => Math.min(3, Math.max(2, window.devicePixelRatio || 1));
renderer.setPixelRatio(screenRatio());

const scene = new THREE.Scene();
const pmrem = new THREE.PMREMGenerator(renderer);
scene.environment = pmrem.fromScene(new RoomEnvironment(), 0.04).texture;
const keyLight = new THREE.DirectionalLight(0xffffff, 1.4);
scene.add(keyLight, keyLight.target);
scene.add(new THREE.AmbientLight(0xffffff, 0.12));

const persp = new THREE.PerspectiveCamera(28, 1, 0.1, 5000);
const ortho = new THREE.OrthographicCamera(-1, 1, 1, -1, -5000, 5000);
persp.up.set(0, 0, 1);
ortho.up.set(0, 0, 1);
let camera = persp;
let controls = makeControls(new THREE.Vector3());

// Ambient occlusion: atoms shade each other where they nestle, as in a
// photograph of a ball model. Labels are drawn on top, unshaded. Edges are
// smoothed by the supersampling, not by multisampling: a multisampled edge
// would mix colours whose occlusion was computed for one side only, and show
// a light rim. The occlusion is denoised without crossing edges.
const composer = new EffectComposer(renderer);
const renderPass = new RenderPass(scene, camera);
const gtao = new GTAOPass(scene, camera, 1, 1);
gtao.blendIntensity = 1;
gtao.updateGtaoMaterial({ radius: 2, distanceExponent: 1, thickness: 3, scale: 1.3, samples: 24 });
gtao.updatePdMaterial({ lumaPhi: 10, depthPhi: 0.6, normalPhi: 8, radius: 7, rings: 3, samples: 24 });
// Lines of the cell and the columns cast no occlusion (they are fat lines,
// meshes to three, and would shade the atoms behind them).
const hideForAO = gtao.overrideVisibility.bind(gtao);
gtao.overrideVisibility = function () {
  hideForAO();
  this.scene.traverse((o) => {
    if (o.userData.noAO) o.visible = false;
  });
};
// The output, with alpha: tone mapping and sRGB on the colour itself (not on
// colour × coverage), then premultiplied again for the transparent canvas, so
// that edges over the page are neither dark nor light.
const outputPass = new ShaderPass({
  name: 'StraightAlphaOutput',
  uniforms: { tDiffuse: { value: null }, exposure: { value: 1.05 } },
  vertexShader: `varying vec2 vUv;
    void main() { vUv = uv; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`,
  fragmentShader: `uniform sampler2D tDiffuse; uniform float exposure; varying vec2 vUv;
    vec3 sbFit(vec3 v) {
      vec3 a = v * (v + 0.0245786) - 0.000090537;
      vec3 b = v * (0.983729 * v + 0.4329510) + 0.238081;
      return a / b;
    }
    vec3 sbAces(vec3 color) {
      const mat3 IN = mat3(vec3(0.59719, 0.07600, 0.02840), vec3(0.35458, 0.90834, 0.13383), vec3(0.04823, 0.01566, 0.83777));
      const mat3 OUT = mat3(vec3(1.60475, -0.10208, -0.00327), vec3(-0.53108, 1.10813, -0.07276), vec3(-0.07367, -0.00605, 1.07602));
      color *= exposure / 0.6;
      color = IN * color;
      color = sbFit(color);
      color = OUT * color;
      return clamp(color, 0.0, 1.0);
    }
    vec3 sbSrgb(vec3 c) { return mix(c * 12.92, 1.055 * pow(c, vec3(1.0 / 2.4)) - 0.055, step(0.0031308, c)); }
    void main() {
      vec4 t = texture2D(tDiffuse, vUv);
      float a = clamp(t.a, 0.0, 1.0);
      if (a < 1e-4) { gl_FragColor = vec4(0.0); return; }
      vec3 c = sbSrgb(sbAces(t.rgb / a));
      gl_FragColor = vec4(c * a, a);
    }`,
});
// Its own tone mapping and sRGB: three must not add (and redefine) its own.
outputPass.material.toneMapped = false;
composer.addPass(renderPass);
composer.addPass(gtao);
composer.addPass(outputPass);
const labelScene = new THREE.Scene();

function draw() {
  if (S.ao) composer.render();
  else renderer.render(scene, camera);
  renderer.autoClear = false;
  renderer.clearDepth();
  renderer.render(labelScene, camera);
  renderer.autoClear = true;
}

function makeControls(target) {
  const c = new OrbitControls(camera, renderer.domElement);
  c.enableDamping = true;
  c.dampingFactor = 0.12;
  c.target.copy(target);
  return c;
}

const SPHERE = new THREE.SphereGeometry(1, 48, 32);
const CYLINDER = new THREE.CylinderGeometry(1, 1, 1, 20, 1, true);
const CONE = new THREE.ConeGeometry(1, 1, 20);
const SHARED = new Set([SPHERE, CYLINDER, CONE]);

// ---------------------------------------------------------------- state

const S = {
  doc: null,
  name: 'sandwich',
  vectors: null,
  toFrac: null,
  current: 0, // index of the member shown
  h: 0, // an element taking the given chain to the member shown
  e: 0, // the identity
  trail: null, // the elements applied since the start c₀, and their product (trail.js)
  info: null, // the element described under the group (the last one applied)
  memberOf: [], // element index → member index (of g · given)
  letters: [], // position of a layer → its letter (index), carried by flips
  hidden: new Set(), // letters hidden
  colorBy: 'species',
  nx: 3,
  ny: 3,
  size: 0.5,
  bonds: true,
  cell: true,
  columns: false, // the columns: an axis through each site, across the stack
  arrows: true,
  exaggerate: 1,
  duration: 2,
  ao: true,
  labels: 'layers', // none, layers, species, both
  cmp: null, // the material compared: {doc, k, structure}
  busy: false,
  structure: null,
  helper: null,
  frame: { center: new THREE.Vector3(), radius: 10 },
};

const letter = (i) => String.fromCharCode(65 + (i % 26)) + (i >= 26 ? Math.floor(i / 26) : '');

// ---------------------------------------------------------------- tweens

const tweens = [];
const ease = (s) => (s < 0.5 ? 4 * s * s * s : 1 - Math.pow(-2 * s + 2, 3) / 2);
function tween(seconds, update, done) {
  tweens.push({ t0: performance.now(), ms: seconds * 1000, update, done });
}
function stepTweens(now) {
  for (let i = tweens.length - 1; i >= 0; i--) {
    const tw = tweens[i];
    const s = Math.min(1, (now - tw.t0) / tw.ms);
    tw.update(s);
    if (s >= 1) {
      tweens.splice(i, 1);
      tw.done && tw.done();
    }
  }
}

// ---------------------------------------------------------------- atoms

// The in-plane displacement of a token `*a@d` (Å, Cartesian), or null.
function offsetOf(token) {
  const m = /@([+-])([xy])/.exec(token || '');
  if (!m || !S.doc.cell.shift) return null;
  const dir = normalize(S.vectors[m[2] === 'x' ? 0 : 1]);
  return scale(dir, (m[1] === '-' ? -1 : 1) * S.doc.cell.shift);
}

function record(at, x) {
  return { x, off: offsetOf(at.token), species: at.species, layer: at.layer, token: at.token };
}

// The member `k` as a patch of nx × ny cells.
function atomsOf(k) {
  const [a, b] = S.vectors;
  const out = [];
  const i0 = -Math.floor((S.nx - 1) / 2), j0 = -Math.floor((S.ny - 1) / 2);
  for (let i = i0; i < i0 + S.nx; i++) {
    for (let j = j0; j < j0 + S.ny; j++) {
      for (const at of S.doc.members[k].atoms) {
        out.push(record(at, add(at.cart, add(scale(a, i), scale(b, j)))));
      }
    }
  }
  return out;
}

const fracKey = (species, f) => {
  const r = (x) => ((Math.round(x * 1e4) % 1e4) + 1e4) % 1e4;
  return `${species} ${r(f[0])} ${r(f[1])} ${Math.round(f[2] * 1e4)}`;
};

// The atoms of member `k` at the points `ys` (the images of `atoms`), or
// null if some point is not an atom of `k`.
function matchAtoms(atoms, ys, k) {
  const index = new Map();
  for (const at of S.doc.members[k].atoms) index.set(fracKey(at.species, at.frac), at);
  const out = [];
  for (let i = 0; i < ys.length; i++) {
    const at = index.get(fracKey(atoms[i].species, S.toFrac(ys[i])));
    if (!at) return null;
    out.push(record(at, ys[i]));
  }
  return out;
}

// Where an atom is drawn: its displacement may be exaggerated.
const shown = (at) => (at.off ? add(at.x, scale(at.off, S.exaggerate - 1)) : at.x);
const arrowLength = (at) => element(at.species).radius * S.size + 1.0;

// ---------------------------------------------------------------- structure

function colorOf(at) {
  return S.colorBy === 'layer'
    ? LAYER_COLORS[S.letters[at.layer] % LAYER_COLORS.length]
    : element(at.species).color;
}

function buildStructure(atoms) {
  const root = new THREE.Group();
  const n = S.doc.material.n;
  const layers = Array.from({ length: n }, () => new THREE.Group());
  layers.forEach((g, l) => {
    g.visible = !S.hidden.has(S.letters[l]);
    root.add(g);
  });
  const mats = new Map();
  const mat = (key, make) => {
    if (!mats.has(key)) mats.set(key, make());
    return mats.get(key);
  };
  const ball = (color, l) =>
    mat(`${color}|${l}`, () => new THREE.MeshStandardMaterial({ color, roughness: 0.3, metalness: 0.05 }));
  const arrowMat = (l) =>
    mat(`arrow|${l}`, () => new THREE.MeshStandardMaterial({ color: 0xb3261e, roughness: 0.4 }));
  const ghostMat = (l) =>
    mat(`ghost|${l}`, () => new THREE.MeshStandardMaterial({
      color: 0x999999, roughness: 0.6, transparent: true, opacity: 0.35, depthWrite: false,
    }));

  const items = atoms.map((at) => ({ ...at }));
  for (const it of items) {
    const p0 = shown(it);
    it.p0 = p0;
    it.mesh = new THREE.Mesh(SPHERE, ball(colorOf(it), it.layer));
    it.mesh.scale.setScalar(element(it.species).radius * S.size);
    it.mesh.position.set(...p0);
    layers[it.layer].add(it.mesh);
    if (it.off && S.arrows) {
      // An arrow out of the atom, along its displacement.
      it.tip0 = add(p0, scale(normalize(it.off), arrowLength(it)));
      it.shaft = new THREE.Mesh(CYLINDER, arrowMat(it.layer));
      it.head = new THREE.Mesh(CONE, arrowMat(it.layer));
      it.tip = new THREE.Vector3(...it.tip0);
      layers[it.layer].add(it.shaft, it.head);
    }
    if (it.off && S.exaggerate > 1) {
      // The site the atom left.
      it.site0 = sub(it.x, it.off);
      it.ghost = new THREE.Mesh(SPHERE, ghostMat(it.layer));
      it.ghost.scale.setScalar(element(it.species).radius * S.size * 0.55);
      it.ghost.position.set(...it.site0);
      layers[it.layer].add(it.ghost);
    }
  }
  const bonds = [];
  if (S.bonds) {
    for (let i = 0; i < items.length; i++) {
      for (let j = i + 1; j < items.length; j++) {
        const p = items[i], q = items[j];
        // Bonds join different species; in a one-element material, any two.
        if (p.layer !== q.layer || (p.species === q.species && !S.mono)) continue;
        const cut = 1.15 * (element(p.species).radius + element(q.species).radius);
        if (norm(sub(p.x, q.x)) > cut) continue;
        const halves = [p, q].map((it) => {
          const m = new THREE.Mesh(CYLINDER, ball(colorOf(it), it.layer));
          layers[it.layer].add(m);
          return m;
        });
        bonds.push({ p, q, halves });
      }
    }
  }
  root.userData = { atoms: items, bonds, layers, labels: makeLabels(items, layers, n) };
  updateDecor(root);
  const frameDecor = makeFrame(items);
  root.add(frameDecor.group);
  root.userData.frame = frameDecor;
  root.userData.labels.push(...frameDecor.labels);
  return root;
}

// ---------------------------------------------------------------- labels

const textures = new Map();
function textTexture(text, color) {
  const dark = document.body.classList.contains('dark');
  const key = `${text}|${color}|${dark}`;
  if (!textures.has(key)) {
    const px = 64;
    const c = document.createElement('canvas');
    const ctx = c.getContext('2d');
    const font = `600 ${px}px system-ui, -apple-system, "Segoe UI", sans-serif`;
    ctx.font = font;
    c.width = Math.ceil(ctx.measureText(text).width) + 28;
    c.height = Math.ceil(px * 1.35);
    ctx.font = font;
    ctx.textBaseline = 'middle';
    ctx.lineJoin = 'round';
    ctx.lineWidth = 12;
    ctx.strokeStyle = dark ? 'rgba(20,20,24,0.9)' : 'rgba(255,255,255,0.95)';
    ctx.strokeText(text, 14, c.height / 2);
    ctx.fillStyle = color;
    ctx.fillText(text, 14, c.height / 2);
    const tex = new THREE.CanvasTexture(c);
    tex.colorSpace = THREE.SRGBColorSpace;
    textures.set(key, tex);
  }
  return textures.get(key);
}

function textSprite(text, color, size) {
  const map = textTexture(text, color);
  const m = new THREE.SpriteMaterial({ map, depthTest: false, depthWrite: false, transparent: true, toneMapped: false });
  const sprite = new THREE.Sprite(m);
  sprite.scale.set((size * map.image.width) / map.image.height, size, 1);
  sprite.renderOrder = 10;
  return sprite;
}

// Labels follow an atom: layer letters beside each layer, element symbols on
// the atoms of the cell drawn.
function makeLabels(items, layers, n) {
  const out = [];
  const dark = document.body.classList.contains('dark');
  const ink = dark ? '#e8e8ea' : '#1d1d1f';
  if (!S.noLetters && (S.labels === 'layers' || S.labels === 'both')) {
    for (let l = 0; l < n; l++) {
      const own = items.filter((it) => it.layer === l);
      if (!own.length) continue;
      const anchor = own.reduce((m, it) => (it.x[0] - it.x[1] * 0.3 < m.x[0] - m.x[1] * 0.3 ? it : m));
      const sprite = textSprite(letter(S.letters[l]), S.colorBy === 'layer'
        ? LAYER_COLORS[S.letters[l] % LAYER_COLORS.length] : ink, 1.3);
      out.push({ sprite, anchor, offset: new THREE.Vector3(-2.2, 0, 0), group: layers[l] });
    }
  }
  if (S.labels === 'species' || S.labels === 'both') {
    for (const it of items) {
      const f = S.toFrac(it.x);
      if (f[0] < -1e-6 || f[0] >= 1 - 1e-6 || f[1] < -1e-6 || f[1] >= 1 - 1e-6) continue;
      const sprite = textSprite(it.species, ink, 0.7);
      const r = element(it.species).radius * S.size;
      out.push({ sprite, anchor: it, offset: new THREE.Vector3(0, 0, r + 0.45), group: layers[it.layer] });
    }
  }
  return out;
}

function updateLabels(root) {
  for (const lb of root.userData.labels || []) {
    lb.sprite.position.copy(lb.anchor.mesh.position).add(lb.offset).add(root.position);
    lb.sprite.visible = lb.group.visible;
  }
}

// A structure enters and leaves the scene with its labels.
function mount(root) {
  scene.add(root);
  for (const lb of root.userData.labels || []) labelScene.add(lb.sprite);
  updateLabels(root);
}

function unmount(root) {
  scene.remove(root);
  for (const lb of root.userData.labels || []) {
    labelScene.remove(lb.sprite);
    lb.sprite.material.dispose();
  }
  dispose(root);
}

const Y = new THREE.Vector3(0, 1, 0);
const _d = new THREE.Vector3(), _m = new THREE.Vector3();

// A cylinder from `a` to `b`.
function stretch(mesh, a, b, r) {
  _d.subVectors(b, a);
  const len = _d.length();
  mesh.position.addVectors(a, b).multiplyScalar(0.5);
  mesh.scale.set(r, Math.max(len, 1e-6), r);
  if (len > 1e-9) mesh.quaternion.setFromUnitVectors(Y, _d.normalize());
}

function updateDecor(root) {
  const r = 0.11 + 0.1 * S.size;
  for (const bd of root.userData.bonds) {
    const a = bd.p.mesh.position, b = bd.q.mesh.position;
    _m.addVectors(a, b).multiplyScalar(0.5);
    stretch(bd.halves[0], a, _m.clone(), r);
    stretch(bd.halves[1], b, _m.clone(), r);
  }
  for (const it of root.userData.atoms) {
    if (!it.shaft) continue;
    const a = it.mesh.position, tip = it.tip;
    const len = tip.distanceTo(a);
    it.shaft.visible = it.head.visible = len > 0.35;
    if (len <= 0.35) continue;
    const dir = tip.clone().sub(a).normalize();
    const head = 0.32;
    const base = tip.clone().addScaledVector(dir, -head);
    stretch(it.shaft, a, base, 0.075);
    it.head.position.copy(base).addScaledVector(dir, head / 2);
    it.head.scale.set(0.19, head, 0.19);
    it.head.quaternion.setFromUnitVectors(Y, dir);
  }
}

// ---------------------------------------------------------------- cell and columns

// Lines keep their width on the screen (and in an export, the same width
// relative to the picture): fat lines, in pixels of the drawing buffer.
const lineMaterials = new Set();
const LINE_PX = { cell: 1.6, column: 1.1 };
function lineMaterial(color, px, opts = {}) {
  const m = new LineMaterial({ color, linewidth: px, worldUnits: false, ...opts });
  m.userData.px = px;
  lineMaterials.add(m);
  sizeLines(m);
  return m;
}
function sizeLines(m) {
  const pr = renderer.getPixelRatio();
  m.resolution.set(view.clientWidth * pr, view.clientHeight * pr);
  m.linewidth = m.userData.px * pr;
}
function fatLines(points, material, order = 0) {
  const geo = new LineSegmentsGeometry().setPositions(points.flatMap((p) => [p.x, p.y, p.z]));
  const l = new LineSegments2(geo, material);
  if (material.dashed) l.computeLineDistances();
  l.userData.noAO = true;
  l.renderOrder = order;
  return l;
}

// The colours of the sites (columns 0, 1, 2, 3), as in the figures of the book.
const SITE_COLORS = ['#2b6cb0', '#c05621', '#2f855a', '#805ad5', '#b83280', '#2c7a7b'];

// The vertical extent drawn: the whole cell for bulk; for a slab, the stack
// (its atoms, with a margin), not the vacuum around it.
function stackSpan(items) {
  const doc = S.doc;
  if (doc.cell.mode === 'bulk') return [0, S.vectors[2][2]];
  let lo = Infinity, hi = -Infinity;
  for (const it of items) {
    lo = Math.min(lo, it.x[2]);
    hi = Math.max(hi, it.x[2]);
  }
  const d = (doc.cell.spacing && doc.cell.spacing.uniform) || 3;
  const pad = Math.min(1.6, 0.4 * d);
  return [lo - pad, hi + pad];
}

// The fractional in-plane positions of the sites: from the file (all of them,
// empty ones too) or, for older files, from the atoms that sit on them.
function sitesOf() {
  if (S.doc.cell.sites) return S.doc.cell.sites;
  const r = S.doc.instance.sites, out = new Array(r).fill(null);
  for (const m of S.doc.members) {
    for (const at of m.atoms) {
      if (!/@/.test(at.token) && out[at.site] === null) out[at.site] = [at.frac[0], at.frac[1]];
    }
  }
  return out;
}

// The frame of the structure: its cell, as a box (in perspective) and as the
// polygon a projection along a, b or c shows; and its columns, an axis through
// each site of the patch drawn, with a ring where it ends on top.
function makeFrame(items) {
  const group = new THREE.Group();
  const dark = document.body.classList.contains('dark');
  const V = S.vectors.map((v) => new THREE.Vector3(...v));
  const [a, b] = V;
  const [z0, z1] = stackSpan(items);
  const up = new THREE.Vector3(0, 0, 1);
  const at = (p, z) => p.clone().setZ(z);
  const O = new THREE.Vector3();
  const views = {};
  const labels = [];
  const dashed = [];

  if (S.cell) {
    const ink = dark ? 0x9a9aa2 : 0x55555c;
    const box = lineMaterial(ink, LINE_PX.cell);
    const flat = lineMaterial(ink, LINE_PX.cell, { depthTest: false, depthWrite: false });
    const bottom = [O, a, a.clone().add(b), b].map((p) => at(p, z0));
    const top = bottom.map((p) => at(p, z1));
    const ring = (ps) => ps.flatMap((p, i) => [p, ps[(i + 1) % ps.length]]);
    views['3d'] = fatLines([...ring(bottom), ...ring(top), ...bottom.flatMap((p, i) => [p, top[i]])], box);
    // Seen along c: the parallelogram a, b, over everything.
    views.c = fatLines(ring(top), flat, 5);
    // Seen along a (b): the parallelogram of b (a) and the height of the stack.
    views.a = fatLines(ring([O, b, b.clone().add(up.clone().multiplyScalar(z1 - z0)), up.clone().multiplyScalar(z1 - z0)]
      .map((p) => p.clone().add(new THREE.Vector3(0, 0, z0)))), flat, 5);
    views.b = fatLines(ring([O, a, a.clone().add(up.clone().multiplyScalar(z1 - z0)), up.clone().multiplyScalar(z1 - z0)]
      .map((p) => p.clone().add(new THREE.Vector3(0, 0, z0)))), flat, 5);
    for (const v of Object.values(views)) group.add(v);
  }

  if (S.columns) {
    const sites = sitesOf();
    const i0 = -Math.floor((S.nx - 1) / 2), j0 = -Math.floor((S.ny - 1) / 2);
    const ringGeo = new THREE.RingGeometry(0.11, 0.2, 32);
    sites.forEach((f, j) => {
      if (!f) return;
      const color = SITE_COLORS[j % SITE_COLORS.length];
      const mat = lineMaterial(new THREE.Color(color), LINE_PX.column,
        { dashed: true, dashSize: 0.35, gapSize: 0.22, transparent: true, opacity: 0.75 });
      dashed.push(mat);
      const ringMat = new THREE.MeshBasicMaterial({ color, side: THREE.DoubleSide, toneMapped: false });
      const pts = [];
      for (let i = i0; i < i0 + S.nx; i++) {
        for (let k = j0; k < j0 + S.ny; k++) {
          // The sites of the cells drawn, as the atoms are.
          const p = a.clone().multiplyScalar(f[0] + i).add(b.clone().multiplyScalar(f[1] + k));
          pts.push(at(p, z0), at(p, z1));
          const rg = new THREE.Mesh(ringGeo, ringMat);
          rg.position.copy(at(p, z1 + 0.02));
          rg.userData.noAO = true;
          group.add(rg);
          if (i === 0 && k === 0) {
            const sprite = textSprite(String(j), color, 0.8);
            const anchor = { mesh: { position: at(p, z1).add(new THREE.Vector3(0.35, 0.35, 0.45)) } };
            labels.push({ sprite, anchor, offset: new THREE.Vector3(), group: { visible: true } });
          }
        }
      }
      const cols = fatLines(pts, mat, 1);
      group.add(cols);
    });
  }
  return { group, views, labels, dashed };
}

// The cell as the view asks: in a projection along a, b or c (orthographic,
// looking down that axis), the polygon of that projection; otherwise the box.
const _dir = new THREE.Vector3();
function axisOfView() {
  if (camera !== ortho || !S.vectors) return '3d';
  camera.getWorldDirection(_dir);
  const near = (v) => Math.abs(_dir.dot(new THREE.Vector3(...v).normalize())) > 0.9995;
  if (Math.abs(_dir.z) > 0.9995) return 'c';
  if (near(S.vectors[0])) return 'a';
  if (near(S.vectors[1])) return 'b';
  return '3d';
}
function orientFrame(root) {
  const fr = root && root.userData.frame;
  if (!fr) return;
  const axis = axisOfView();
  for (const [k, v] of Object.entries(fr.views)) v.visible = k === axis;
  // In a projection the columns of the cells behind coincide: solid lines,
  // which read the same whatever the depth; in perspective, dashed.
  for (const m of fr.dashed) m.dashed = axis === '3d';
}

function setOpacity(obj, o) {
  obj.traverse((m) => {
    const mt = m.material;
    if (!mt) return;
    // Materials are shared: their own opacity is kept on them, once.
    if (mt.userData.base === undefined) mt.userData.base = mt.opacity;
    mt.transparent = o < 1 || mt.userData.base < 1;
    mt.opacity = o * mt.userData.base;
  });
}

function dispose(obj) {
  obj.traverse((m) => {
    if (m.geometry && !SHARED.has(m.geometry)) m.geometry.dispose();
    if (m.material) {
      lineMaterials.delete(m.material);
      m.material.dispose();
    }
  });
}

function show(atoms) {
  if (S.structure) unmount(S.structure);
  S.structure = buildStructure(atoms);
  mount(S.structure);
  if (S.cmp) showCompare();
}

// The atoms shown, as records (without their meshes).
const currentAtoms = () =>
  S.structure.userData.atoms.map(({ x, off, species, layer, token }) => ({ x, off, species, layer, token }));

// Home: where the structure was drawn in its cell. Every motion ends, among
// its lattice translates, nearest home, so the structure does not wander.
function setHome() {
  S.home = centroid(S.structure.userData.atoms.map((a) => a.x));
}

// Redraw the same atoms (a display option changed).
function redraw() {
  if (S.doc && !S.busy) show(currentAtoms());
}

// ---------------------------------------------------------------- camera

function frame(dir = new THREE.Vector3(0.38, -1, 0.3)) {
  // The atoms, not the cell: a slab's cell is mostly vacuum.
  const box = new THREE.Box3();
  for (const it of S.structure.userData.atoms) box.expandByPoint(new THREE.Vector3(...it.x));
  if (S.cmp && S.cmp.structure) {
    const off = S.cmp.structure.position;
    for (const it of S.cmp.structure.userData.atoms) {
      box.expandByPoint(new THREE.Vector3(...it.x).add(off));
    }
  }
  box.expandByScalar(1.5);
  const sphere = box.getBoundingSphere(new THREE.Sphere());
  S.frame = { center: sphere.center, radius: sphere.radius };
  const dist = (sphere.radius / Math.sin(THREE.MathUtils.degToRad(persp.fov / 2))) * 0.95;
  camera.position.copy(sphere.center).addScaledVector(dir.clone().normalize(), dist);
  controls.target.copy(sphere.center);
  camera.zoom = 1;
  resize();
  controls.update();
}

function resize() {
  const w = view.clientWidth, h = view.clientHeight;
  renderer.setSize(w, h);
  composer.setPixelRatio(renderer.getPixelRatio());
  composer.setSize(w, h);
  for (const m of lineMaterials) sizeLines(m);
  persp.aspect = w / h;
  persp.updateProjectionMatrix();
  const r = S.frame.radius * 1.1;
  ortho.left = (-r * w) / h;
  ortho.right = (r * w) / h;
  ortho.top = r;
  ortho.bottom = -r;
  ortho.updateProjectionMatrix();
}
new ResizeObserver(resize).observe(view);

function setCamera(next) {
  if (next === camera) return;
  next.position.copy(camera.position);
  next.zoom = 1;
  const target = controls.target.clone();
  controls.dispose();
  camera = next;
  renderPass.camera = camera;
  gtao.camera = camera;
  controls = makeControls(target);
  resize();
}

// ---------------------------------------------------------------- symmetry elements

const AXIS = new THREE.MeshBasicMaterial({ color: 0x2f6fb5, transparent: true, opacity: 0.85 });
const PLANE = new THREE.MeshBasicMaterial({
  color: 0x8a5cc2, transparent: true, opacity: 0.08, side: THREE.DoubleSide, depthWrite: false,
});
const PLANE_EDGE = new THREE.LineBasicMaterial({ color: 0x8a5cc2 });

function showHelper(pl) {
  hideHelper();
  const g = new THREE.Group();
  const R = S.frame.radius;
  const d = pl.proper;
  const p = new THREE.Vector3(...d.p);
  if (d.kind === 'rotation') {
    const axis = new THREE.Mesh(CYLINDER, AXIS);
    axis.scale.set(0.07, 2.2 * R, 0.07);
    axis.position.copy(p);
    axis.quaternion.setFromUnitVectors(Y, new THREE.Vector3(...d.u));
    g.add(axis);
  }
  if (norm(d.tau) > 1e-6) {
    const t = new THREE.Vector3(...d.tau);
    g.add(new THREE.ArrowHelper(t.clone().normalize(), p, t.length(), 0xd0501f, 0.45, 0.3));
  }
  if (pl.mirror) {
    const geo = new THREE.PlaneGeometry(1.5 * R, 1.5 * R);
    const plane = new THREE.Mesh(geo, PLANE);
    plane.add(new THREE.LineSegments(new THREE.EdgesGeometry(geo), PLANE_EDGE));
    plane.position.set(...pl.mirror.q);
    plane.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), new THREE.Vector3(...pl.mirror.n));
    plane.visible = false;
    g.userData.plane = plane;
    g.add(plane);
  }
  S.helper = g;
  scene.add(g);
}

function hideHelper() {
  if (S.helper) {
    scene.remove(S.helper);
    S.helper.traverse((m) => m.geometry && !SHARED.has(m.geometry) && m.geometry.dispose());
    S.helper = null;
  }
}

function planOf(g) {
  const c = centroid(S.structure.userData.atoms.map((a) => a.x));
  return plan(S.doc.group.elements[g].cart, S.vectors, c, S.home);
}

function nameOf(g) {
  const el = S.doc.group.elements[g];
  const c = centroid(S.structure.userData.atoms.map((a) => a.x));
  return describe(decompose(el.cart, S.vectors, c), getLang());
}

// ---------------------------------------------------------------- the group acting

const mul = (g, h) => S.doc.group.mul[g][h];
const stabilizes = (g) => S.memberOf[mul(g, S.h)] === S.current;

function apply(g, opts = {}) {
  if (S.busy || !S.doc) return;
  const el = S.doc.group.elements[g];
  const accAfter = opts.undo
    ? (S.trail.steps.length > 1 ? S.trail.steps[S.trail.steps.length - 2].acc : S.e)
    : mul(g, S.trail.acc);
  const pl = planOf(g);
  const newH = mul(g, S.h);
  const target = S.memberOf[newH];
  const from = S.current;
  const old = S.structure;
  const atoms = old.userData.atoms;

  // Where the motion leaves the atoms: those of the new member.
  const ends = matchAtoms(atoms, atoms.map((a) => endpoint(pl, a.x)), target);
  if (!ends) console.warn(`${el.label}: the motion does not land on member ${target}`);

  status(() =>
    `<b>${el.label}</b> <span class="mono">${el.op.symbol}</span>: ${nameOf(g)}. ` +
      `<span class="sub">${t('shownAs', { how: describePlan(pl, getLang()) })}</span><br>` +
      (target === from
        ? t('sameMember', { a: from, g: el.label })
        : t('toMember', { a: from, b: target })) +
      ' ' + (opts.undo ? t('undone', { g: el.label }) : '') + accSentence(accAfter, target),
  );
  showHelper(pl);
  S.busy = true;

  const d = pl.proper;
  const moves = d.kind !== 'identity' || norm(d.tau) > 1e-6;
  // A slide takes time in proportion to its length; a turn, the full time.
  const lattice = norm(S.vectors[0]);
  const time = d.kind === 'identity'
    ? S.duration * Math.min(1, Math.max(0.3, norm(d.tau) / lattice))
    : S.duration;
  const turn = () => {
    tween(time, (s) => {
      const e = ease(s);
      const A = pathLinear(d, e);
      for (const it of atoms) {
        it.mesh.position.set(...along(d, it.p0, e, A));
        if (it.tip) it.tip.set(...along(d, it.tip0, e, A));
        if (it.ghost) it.ghost.position.set(...along(d, it.site0, e, A));
      }
      updateDecor(old);
    }, reflectThenSettle);
  };
  const reflectThenSettle = () => {
    // The layers travel: a flip reverses their positions.
    if (el.flips) S.letters = S.letters.slice().reverse();
    S.current = target;
    S.h = newH;
    if (opts.undo) undoStep(S.trail, S.doc.group.mul);
    else step(S.trail, S.doc.group.mul, g, from, target);
    console.assert(placement(S.trail, S.doc.group.mul) === S.h, 'the trail lost the chain shown');
    S.info = g;
    const image = S.doc.members[target].atoms;
    // A mirror: each layer, rigid, slides (and perhaps turns about z) in its
    // plane onto its place in the image; heights do not change.
    let records = ends, layered = null;
    const A1 = pathLinear(d, 1);
    const mids = atoms.map((a) => along(d, a.x, 1));
    if (pl.mirror) {
      const species = atoms.map((a) => a.species);
      layered = layerSlides(mids, species, atoms.map((a) => a.layer), image, S.vectors,
        latticeTurns(S.doc.cell.lattice), S.home);
      const places = layered ? layered.targets : slide(mids, species, image, S.vectors);
      records = places && places.map((t) => record(image[t.k], t.y));
    }
    const fresh = buildStructure(records || atomsOf(target));
    const finish = () => {
      mount(fresh);
      unmount(old);
      S.structure = fresh;
      hideHelper();
      S.busy = false;
      panels();
    };
    if (!pl.mirror || !records) {
      finish(); // the same atoms, in the same places
      return;
    }
    const plane = S.helper && S.helper.userData.plane;
    if (plane) plane.visible = true;
    const Z = [0, 0, 1];
    const paths = atoms.map((it, i) => {
      const mv = layered ? layered.moves.get(it.layer) : null;
      const offMid = it.off ? mulMV(A1, it.off) : null;
      return { mv, offMid, offNew: records[i].off, x0: mids[i], x1: records[i].x };
    });
    tween(Math.max(0.9, 0.7 * S.duration), (s) => {
      const e = ease(s);
      atoms.forEach((it, i) => {
        const q = paths[i];
        // The atom on its site, moving with its layer (or alone, if a layer
        // cannot move rigidly).
        const x = q.mv ? layerAlong(q.mv, q.x0, e) : add(scale(q.x0, 1 - e), scale(q.x1, e));
        // Its displacement turns with the layer into the one of the image.
        let o = null;
        if (q.offMid && q.offNew) {
          const turned = q.mv ? mulMV(rot(Z, e * q.mv.theta), q.offMid) : q.offMid;
          o = add(scale(turned, 1 - e), scale(q.offNew, e));
        }
        const shownAt = o ? add(x, scale(o, S.exaggerate - 1)) : x;
        it.mesh.position.set(...shownAt);
        if (it.tip) {
          const k = o ? norm(o) / norm(q.offMid) : 0;
          const tip = k > 1e-6 ? add(shownAt, scale(normalize(o), arrowLength(it) * k)) : shownAt;
          it.tip.set(...tip);
        }
        if (it.ghost && o) it.ghost.position.set(...sub(x, o));
      });
      updateDecor(old);
    }, finish);
  };
  if (moves) turn();
  else reflectThenSettle();
}

// Undo: apply the inverse of the last element, and forget that step.
function undo() {
  const s = S.trail.steps;
  if (s.length) apply(inv(s[s.length - 1].g), { undo: true });
}

// Back to the start: one motion, by the inverse of the product.
function back() {
  if (S.trail.acc !== S.e) apply(inv(S.trail.acc));
}

// The chain shown becomes the start c₀: the product is e again, and the
// layers take their letters A, B, … from the bottom.
function restart() {
  if (S.busy || !S.doc) return;
  S.trail = startTrail(S.doc.group.mul, S.h, S.current);
  S.letters = Array.from({ length: S.doc.material.n }, (_, i) => i);
  S.info = null;
  redraw();
  panels();
  status(() => t('restarted', { k: S.current }));
}

function goTo(k) {
  if (k === S.current) return;
  const e = S.doc.members[k].elements[0];
  apply(mul(e, S.doc.group.elements[S.h].inverse));
}

function assemble() {
  if (S.busy || !S.doc) return;
  S.busy = true;
  const layers = S.structure.userData.layers;
  const lift = S.frame.radius * 0.9;
  layers.forEach((g) => {
    g.position.z = lift;
    setOpacity(g, 0);
  });
  const each = Math.max(0.5, S.duration * 0.4);
  const next = (l) => {
    if (l >= layers.length) {
      S.busy = false;
      return;
    }
    tween(each, (s) => {
      const e = ease(s);
      layers[l].position.z = lift * (1 - e);
      setOpacity(layers[l], Math.min(1, 1.6 * e));
    }, () => {
      setOpacity(layers[l], 1);
      next(l + 1);
    });
  };
  next(0);
}

// ---------------------------------------------------------------- the trail, in words

const inv = (g) => S.doc.group.elements[g].inverse;
const lab = (g) => S.doc.group.elements[g].label;
const code = (g) => `<b class="mono">${lab(g)}</b>`;
// g^k, with parentheses when the label is not one symbol: (0 1 2)v → ((0 1 2)v)².
const SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹';
const sup = (k) => String(k).split('').map((d) => SUP[d]).join('');
function pow(g, k) {
  const l = lab(g);
  const one = /^[A-Za-z_]+$|^\([^()]*\)$/.test(l);
  return `<b class="mono">${one ? l : `(${l})`}${sup(k)}</b>`;
}

// Where the product h of the trail leaves the start c₀ (`member` is h·c₀).
function accSentence(acc, member, withH = true) {
  if (acc === S.e) return t('accIsE');
  const where = member === S.trail.start
    ? t('accFixes') + (S.doc.group.elements[acc].flips ? ' ' + t('accFlips') : '')
    : t('accMoves', { k: member });
  return (withH ? t('accShort', { h: code(acc) }) + ' ' : '') + where;
}

// One element, seen from the chain shown: its order, and the chains its
// powers reach before it comes back.
function infoOf(g) {
  const el = S.doc.group.elements[g];
  const p = powers(S.doc.group.mul, S.memberOf, g, S.h);
  const head = `${code(g)} <span class="mono sub">${el.op.symbol}</span> · ${t('klass', { c: el.class })} · ` +
    t('orderOf', { m: p.order }) + (el.flips ? ` · <span style="color:var(--flip)">↕</span> ${t('flipsShort')}` : '');
  if (p.order === 1) return `${head}<br>${t('isIdentity')}`;
  const seq = [...p.members, p.members[0]]
    .map((k, j) => (j === 0 ? `<b>${k}</b>` : `${k}`))
    .join(' → ');
  let tail;
  if (p.period === p.order) {
    tail = t('cycleFull', { m: p.order, gm: pow(g, p.order) });
  } else {
    const gp = mulPow(g, p.period);
    tail = t('cyclePart', { p: p.period, gp: pow(g, p.period), x: code(gp), m: p.order, gm: pow(g, p.order) }) +
      (S.doc.group.elements[gp].flips ? ' ' + t('accFlips') : '');
  }
  return `${head}<br><span class="sub">${nameOf(g)}</span><br>${t('powersFrom', { k: S.current })} ` +
    `<span class="mono">${seq}</span><br>${tail}`;
}

function mulPow(g, k) {
  let x = S.e;
  for (let j = 0; j < k; j++) x = mul(g, x);
  return x;
}

function trailPanel() {
  const tr = S.trail;
  const m = S.doc.members[tr.start];
  $('trail-sub').innerHTML = t('trailStart', { k: tr.start, chain: `<span class="mono">${m.chain}</span>` });
  const acc = tr.acc;
  let html = tr.steps.length === 0
    ? t('trailEmpty')
    : (acc === S.e
      ? t('accNowE')
      : t('accNow', { h: code(acc), c: S.doc.group.elements[acc].class, m: orderOf(S.doc.group.mul, acc) }) +
        ' ' + accSentence(acc, S.current, false));
  const r = runOf(tr);
  if (r > 1) html += '<br>' + t('runOf', { g: code(tr.steps[tr.steps.length - 1].g), r, gr: pow(tr.steps[tr.steps.length - 1].g, r) });
  $('acc').innerHTML = html;
  const ol = $('steps');
  ol.innerHTML = tr.steps.map((s, i) => {
    const tag = s.to === tr.start
      ? `<span class="badge ${s.acc === S.e ? 'e' : ''}">${s.acc === S.e ? 'h = e' : 'c₀'}</span>`
      : '';
    const same = s.from === s.to ? ` <span class="sub">(${t('fixed')})</span>` : '';
    return `<li><span class="i">${i + 1}.</span><span class="mono">${lab(s.g)}</span><span class="sub">${s.from} → ${s.to}${same}</span>` +
      `<span>h = <span class="mono">${lab(s.acc)}</span> ${tag}</span></li>`;
  }).join('');
  ol.scrollTop = ol.scrollHeight;
  $('undo').disabled = tr.steps.length === 0;
  $('back').disabled = acc === S.e;
  $('restart').disabled = tr.steps.length === 0 && acc === S.e;
}

// ---------------------------------------------------------------- panels

// The status line, kept as a function so that it can be said again in
// another language.
let statusOf = () => '';
function status(f) {
  statusOf = f;
  $('status').innerHTML = f();
}

function panels() {
  compareVerdict();
  const doc = S.doc;
  const m = doc.members[S.current];
  const n = doc.material.n;
  $('chain').textContent = m.chain;
  const stab = doc.group.elements.map((_, g) => g).filter(stabilizes);
  const facts = [
    [t('instance'), `${doc.instance.name}`],
    ['', `<span class="sub">${doc.instance.description}</span>`],
    [t('cellFact'), `${doc.cell.lattice}, ${doc.cell.mode}, a = ${doc.cell.a} Å`],
    [t('nLayers'), `${n}`],
    ['|G|', `${doc.group.order}`],
    [t('orbitSize'), `${doc.material.orbit_size}`],
    [t('stabSize'), `${stab.length}`],
    [t('chirality'), doc.material.achiral ? t('achiral') : t('chiral')],
    [t('columns'), `<span class="mono">${m.columns}</span>`],
  ];
  $('facts').innerHTML = facts.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('');

  // Layers, top first.
  $('layers').innerHTML = '';
  for (let l = n - 1; l >= 0; l--) {
    const L = S.letters[l];
    const row = document.createElement('label');
    row.className = 'row';
    const swatch = S.colorBy === 'layer'
      ? `<span class="dot" style="background:${LAYER_COLORS[L % LAYER_COLORS.length]}"></span>`
      : '';
    row.innerHTML = `<input type="checkbox" ${S.hidden.has(L) ? '' : 'checked'}> ${swatch}
      ${t('layer')} <b>${letter(L)}</b> <span class="sub">${t('position', { n: l })}${l === 0 ? t('bottom') : l === n - 1 ? t('top') : ''}</span>`;
    row.querySelector('input').onchange = (ev) => {
      if (ev.target.checked) S.hidden.delete(L);
      else S.hidden.add(L);
      S.structure.userData.layers[l].visible = ev.target.checked;
    };
    $('layers').appendChild(row);
  }

  // Legend.
  const species = [...new Set(m.atoms.map((a) => a.species))];
  $('legend').innerHTML = species
    .map((s) => `<span><span class="dot" style="background:${element(s).color}"></span>${s}</span>`)
    .join('');

  // Group, by class.
  $('group-sub').textContent = t('order', { n: doc.group.order, spec: doc.instance.spec });
  const byClass = new Map();
  doc.group.elements.forEach((el, g) => {
    if (!byClass.has(el.class)) byClass.set(el.class, []);
    byClass.get(el.class).push(g);
  });
  const acc = S.trail.acc;
  const box = $('elements');
  box.innerHTML = '';
  for (const [cls, gs] of byClass) {
    const head = document.createElement('div');
    head.className = 'cls';
    head.textContent = t('klass', { c: cls });
    box.appendChild(head);
    for (const g of gs) {
      const el = doc.group.elements[g];
      const b = document.createElement('button');
      const isAcc = acc !== S.e && g === acc, isBack = acc !== S.e && g === inv(acc);
      b.className = 'el' + (stabilizes(g) ? ' fix' : '') + (el.flips ? ' flip' : '') +
        (isAcc ? ' acc' : '') + (g === S.info ? ' last' : '');
      b.innerHTML = `<span class="lab mono">${el.label}</span><span class="sym mono">${el.op.symbol}</span>` +
        (isAcc ? `<span class="mark" title="${t('markAcc')}">h</span>` : '') +
        (isBack ? `<span class="mark" title="${t('markBack')}">⟲</span>` : '');
      b.title = `${nameOf(g)}. ${t('shownAs', { how: describePlan(planOf(g), getLang()) })}`;
      b.onclick = () => apply(g);
      b.onmouseenter = () => {
        if (S.busy) return;
        showHelper(planOf(g));
        if (S.helper.userData.plane) S.helper.userData.plane.visible = true;
        $('el-info').innerHTML = infoOf(g);
      };
      b.onmouseleave = () => {
        if (S.busy) return;
        hideHelper();
        $('el-info').innerHTML = S.info === null ? t('infoHint') : infoOf(S.info);
      };
      box.appendChild(b);
    }
  }
  $('el-info').innerHTML = S.info === null ? t('infoHint') : infoOf(S.info);

  trailPanel();

  // Orbit.
  $('orbit-sub').textContent = t('orbitSub', { n: doc.material.orbit_size });
  const list = $('members');
  list.innerHTML = '';
  const visited = new Set(S.trail.steps.map((s) => s.to));
  doc.members.forEach((mm, k) => {
    const b = document.createElement('button');
    b.className = 'member' + (k === S.current ? ' current' : '') + (visited.has(k) ? ' visited' : '');
    const xs = toMember(S.trail, doc.group.mul, doc.group.elements.map((x) => x.inverse), mm.elements);
    b.title = t('fromStart', { k: S.trail.start, gs: xs.map(lab).join(', ') });
    const badges = [
      k === 0 ? 'κ' : '',
      k === doc.material.given ? t('given') : '',
      k === S.trail.start ? 'c₀' : '',
    ]
      .filter(Boolean)
      .map((t) => `<span class="badge">${t}</span>`)
      .join(' ');
    b.innerHTML = `<span class="k">${k}</span><span class="c mono">${mm.chain}</span>${badges}`;
    b.onclick = () => goTo(k);
    list.appendChild(b);
  });
}

// ---------------------------------------------------------------- comparing

// The material compared is drawn to the right, with its own cell and group;
// the structure builders read their material from `S`, so it is lent to them.
const CTX = ['doc', 'vectors', 'toFrac', 'letters', 'hidden', 'mono', 'noLetters'];
function within(ctx, f) {
  const saved = {};
  for (const k of CTX) {
    saved[k] = S[k];
    S[k] = ctx[k];
  }
  try {
    return f();
  } finally {
    for (const k of CTX) S[k] = saved[k];
  }
}

function contextOf(doc) {
  const vectors = doc.cell.vectors;
  const W = inv3([0, 1, 2].map((i) => [0, 1, 2].map((j) => vectors[j][i])));
  return {
    doc,
    vectors,
    toFrac: (x) => mulMV(W, x),
    letters: Array.from({ length: doc.material.n }, (_, i) => i),
    hidden: new Set(),
    mono: new Set(doc.members[0].atoms.map((x) => x.species)).size === 1,
    noLetters: true,
  };
}

// A chain as its atoms: names do not matter (`*j` and `*Mo` may be the same).
const atomSet = (doc, k) => doc.members[k].atoms.map((a) => fracKey(a.species, a.frac)).sort().join('|');

function loadCompare(doc, k = doc.material.given) {
  if (S.cmp && S.cmp.structure) unmount(S.cmp.structure);
  S.cmp = { doc, ctx: contextOf(doc), k, structure: null };
  const sel = $('cmp-member');
  sel.innerHTML = doc.members.map((m, i) => `<option value="${i}">${i} · ${m.chain}</option>`).join('');
  sel.value = String(k);
  $('cmp-box').style.display = '';
  showCompare();
  frame(camera.position.clone().sub(controls.target));
  compareVerdict();
}

function showCompare() {
  const c = S.cmp;
  if (c.structure) unmount(c.structure);
  c.structure = within(c.ctx, () => buildStructure(atomsOf(c.k)));
  // To the right of the material shown, at the same height.
  const box = (atoms) => {
    const b = new THREE.Box3();
    for (const it of atoms) b.expandByPoint(new THREE.Vector3(...it.x));
    return b;
  };
  const a = box(S.structure.userData.atoms), b = box(c.structure.userData.atoms);
  const ca = a.getCenter(new THREE.Vector3()), cb = b.getCenter(new THREE.Vector3());
  c.structure.position.set(a.max.x - b.min.x + 6, ca.y - cb.y, ca.z - cb.z);
  mount(c.structure);
}

function clearCompare() {
  if (!S.cmp) return;
  if (S.cmp.structure) unmount(S.cmp.structure);
  S.cmp = null;
  $('cmp-box').style.display = 'none';
  $('cmp-examples').value = '';
  frame(camera.position.clone().sub(controls.target));
}

function compareVerdict() {
  if (!S.cmp) return;
  const A = S.doc, B = S.cmp.doc;
  const go = $('cmp-go');
  go.style.display = 'none';
  const same = (u, v) => u.every((r, i) => r.every((x, j) => Math.abs(x - v[i][j]) < 1e-4));
  let html;
  if (A.instance.name !== B.instance.name || A.material.n !== B.material.n) {
    html = t('cmpOther');
  } else if (!same(A.cell.vectors, B.cell.vectors)) {
    html = t('cmpCell');
  } else {
    const target = atomSet(B, S.cmp.k);
    const kA = S.atomSets.indexOf(target);
    if (kA === S.current) html = t('cmpIdentical');
    else if (kA >= 0) {
      const g = mul(A.members[kA].elements[0], A.group.elements[S.h].inverse);
      const label = A.group.elements[g].label;
      html = t('cmpEquivalent', { g: label, k: kA });
      go.textContent = t('cmpGo', { g: label });
      go.onclick = () => apply(g);
      go.style.display = '';
    } else html = t('cmpInequivalent');
  }
  $('cmp-verdict').innerHTML = html;
}

// ---------------------------------------------------------------- loading

function load(doc, name) {
  if (doc.format !== 'sandwich' || doc.version !== 1) {
    alert(t('notSandwich'));
    return;
  }
  S.doc = doc;
  S.name = name.replace(/\.(sandwich|json)$/, '');
  S.vectors = doc.cell.vectors;
  const W = inv3([0, 1, 2].map((i) => [0, 1, 2].map((j) => S.vectors[j][i])));
  S.toFrac = (x) => mulMV(W, x);
  S.memberOf = new Array(doc.group.order);
  doc.members.forEach((m, k) => m.elements.forEach((g) => (S.memberOf[g] = k)));
  S.current = doc.material.given;
  S.e = identityOf(doc.group.mul);
  S.h = S.e;
  S.trail = startTrail(doc.group.mul, S.h, S.current);
  S.info = null;
  S.letters = Array.from({ length: doc.material.n }, (_, i) => i);
  S.mono = new Set(doc.members[0].atoms.map((x) => x.species)).size === 1;
  S.hidden = new Set();
  S.atomSets = doc.members.map((_, i) => atomSet(doc, i));
  const displaced = doc.members[0].atoms.some((a) => /@/.test(a.token));
  $('displacements').style.display = displaced ? '' : 'none';
  hideHelper();
  show(atomsOf(S.current));
  setHome();
  frame();
  panels();
  status(() => `${doc.title}`);
  $('drop').style.display = 'none';
  document.title = `Sandwich — ${S.name}`;
}

async function loadUrl(url) {
  try {
    const r = await fetch(url);
    if (!r.ok) throw new Error(`${r.status}`);
    load(await r.json(), url.split('/').pop());
  } catch (e) {
    alert(t('cannotRead', { url, why: e.message }));
  }
}

function loadFile(file) {
  file.text().then((t) => load(JSON.parse(t), file.name));
}

$('open').onclick = () => $('file').click();
$('file').onchange = (e) => e.target.files[0] && loadFile(e.target.files[0]);
$('examples').onchange = (e) => e.target.value && loadUrl(e.target.value);
const main = document.querySelector('main');
main.addEventListener('dragover', (e) => {
  e.preventDefault();
  $('drop').classList.add('over');
});
main.addEventListener('dragleave', () => $('drop').classList.remove('over'));
main.addEventListener('drop', (e) => {
  e.preventDefault();
  $('drop').classList.remove('over');
  const f = e.dataTransfer.files[0];
  if (f) loadFile(f);
});

// ---------------------------------------------------------------- controls

$('color-by').onchange = (e) => {
  S.colorBy = e.target.value;
  redraw();
  panels();
};
const repatch = () => {
  if (S.doc && !S.busy) {
    show(atomsOf(S.current));
    setHome();
  }
};
for (const id of ['nx', 'ny']) {
  $(id).onchange = (e) => {
    S[id] = Math.max(1, Math.min(6, +e.target.value || 1));
    repatch();
  };
}
$('repatch').onclick = repatch;
$('size').oninput = (e) => {
  S.size = +e.target.value;
  redraw();
};
$('speed').oninput = (e) => (S.duration = +e.target.value);
$('bonds').onchange = (e) => {
  S.bonds = e.target.checked;
  redraw();
};
$('cell').onchange = (e) => {
  S.cell = e.target.checked;
  redraw();
};
$('columns').onchange = (e) => {
  S.columns = e.target.checked;
  redraw();
};
$('arrows').onchange = (e) => {
  S.arrows = e.target.checked;
  redraw();
};
$('exag').oninput = (e) => {
  S.exaggerate = +e.target.value;
  $('exag-val').textContent = `×${S.exaggerate}`;
  redraw();
};
$('ortho').onchange = (e) => setCamera(e.target.checked ? ortho : persp);
$('dark').onchange = (e) => {
  document.body.classList.toggle('dark', e.target.checked);
  redraw();
};
$('assemble').onclick = assemble;
$('ao').onchange = (e) => (S.ao = e.target.checked);
$('labels').onchange = (e) => {
  S.labels = e.target.value;
  redraw();
};
// Comparing: another chain of the orbit, an example or a file.
$('cmp-examples').innerHTML = $('examples').innerHTML;
$('cmp-examples').querySelector('option[value=""]').dataset.i18n = 'cmpExamples';
$('cmp-orbit').onclick = () => S.doc && loadCompare(S.doc, (S.current + 1) % S.doc.members.length);
$('cmp-examples').onchange = async (e) => {
  if (!S.doc || !e.target.value) return;
  try {
    const r = await fetch(e.target.value);
    loadCompare(await r.json());
  } catch (err) {
    alert(t('cannotRead', { url: e.target.value, why: err.message }));
  }
};
$('cmp-open').onclick = () => $('cmp-file').click();
$('cmp-file').onchange = (e) => {
  const f = e.target.files[0];
  if (f && S.doc) f.text().then((txt) => loadCompare(JSON.parse(txt)));
};
$('cmp-member').onchange = (e) => {
  S.cmp.k = +e.target.value;
  showCompare();
  compareVerdict();
};
$('cmp-clear').onclick = clearCompare;
$('all-layers').onclick = () => {
  S.hidden.clear();
  S.structure && S.structure.userData.layers.forEach((g) => (g.visible = true));
  S.doc && panels();
};
document.querySelectorAll('[data-view]').forEach((b) => {
  b.onclick = () => {
    if (!S.doc) return;
    const [a, bb] = S.vectors.map((v) => new THREE.Vector3(...v).normalize());
    const dirs = {
      side: new THREE.Vector3(0.38, -1, 0.3),
      a: a.clone().negate(),
      b: bb.clone().negate(),
      c: new THREE.Vector3(0, -1e-3, 1),
    };
    // Along an axis is a projection: orthographic, so that the cell is the
    // polygon of the projection and not a box seen in perspective.
    if (b.dataset.view !== 'side' && camera !== ortho) {
      $('ortho').checked = true;
      setCamera(ortho);
    }
    frame(dirs[b.dataset.view]);
  };
});

function download(url, name) {
  const a = document.createElement('a');
  a.href = url;
  a.download = name;
  a.click();
}

// A PNG of the view, drawn natively: at `scale` times the size on screen, from
// a picture twice as fine again (supersampled), with a transparent background
// (or the page's), cropped to what is drawn (alpha) with a margin.
function exportPNG({ scale = 3, transparent = true, crop = true, margin = 0.04 } = {}) {
  const w = view.clientWidth, h = view.clientHeight;
  const gl = renderer.getContext();
  const limit = Math.min(gl.getParameter(gl.MAX_TEXTURE_SIZE), 8192);
  const fine = Math.max(scale, Math.min(2 * scale, Math.floor(limit / Math.max(w, h))));
  const setRatio = (r) => {
    renderer.setPixelRatio(r);
    renderer.setSize(w, h, false);
    composer.setPixelRatio(r);
    composer.setSize(w, h);
    for (const m of lineMaterials) sizeLines(m);
  };
  const before = renderer.getPixelRatio();
  setRatio(fine);
  if (S.structure) orientFrame(S.structure);
  draw();
  const W = Math.round(w * scale), H = Math.round(h * scale);
  let out = document.createElement('canvas');
  out.width = W;
  out.height = H;
  let ctx = out.getContext('2d');
  ctx.imageSmoothingEnabled = true;
  ctx.imageSmoothingQuality = 'high';
  ctx.drawImage(renderer.domElement, 0, 0, W, H);
  setRatio(before);
  if (crop) {
    const px = ctx.getImageData(0, 0, W, H).data;
    let x0 = W, y0 = H, x1 = -1, y1 = -1;
    for (let y = 0; y < H; y++) {
      for (let x = 0; x < W; x++) {
        if (px[4 * (y * W + x) + 3] > 3) {
          if (x < x0) x0 = x;
          if (x > x1) x1 = x;
          if (y < y0) y0 = y;
          if (y > y1) y1 = y;
        }
      }
    }
    if (x1 >= x0) {
      const m = Math.round(margin * Math.max(x1 - x0, y1 - y0));
      const cw = x1 - x0 + 1 + 2 * m, ch = y1 - y0 + 1 + 2 * m;
      const cut = document.createElement('canvas');
      cut.width = cw;
      cut.height = ch;
      cut.getContext('2d').drawImage(out, x0, y0, x1 - x0 + 1, y1 - y0 + 1, m, m, x1 - x0 + 1, y1 - y0 + 1);
      out = cut;
      ctx = out.getContext('2d');
    }
  }
  if (!transparent) {
    ctx.globalCompositeOperation = 'destination-over';
    ctx.fillStyle = getComputedStyle(view).backgroundColor;
    ctx.fillRect(0, 0, out.width, out.height);
  }
  return out.toDataURL('image/png');
}

$('png').onclick = () => {
  const url = exportPNG({
    scale: +$('png-scale').value,
    transparent: $('png-transparent').checked,
    crop: $('png-crop').checked,
  });
  download(url, `${S.name}_m${S.current}.png`);
};

let recorder = null;
$('rec').onclick = () => {
  if (recorder) {
    recorder.stop();
    return;
  }
  const mime = ['video/webm;codecs=vp9', 'video/webm'].find((m) => MediaRecorder.isTypeSupported(m));
  const chunks = [];
  recorder = new MediaRecorder(renderer.domElement.captureStream(60), {
    mimeType: mime,
    videoBitsPerSecond: 16e6,
  });
  recorder.ondataavailable = (e) => chunks.push(e.data);
  recorder.onstop = () => {
    download(URL.createObjectURL(new Blob(chunks, { type: 'video/webm' })), `${S.name}.webm`);
    recorder = null;
    $('rec').classList.remove('on');
    $('rec').textContent = t('record');
  };
  recorder.start();
  $('rec').classList.add('on');
  $('rec').textContent = t('stop');
};

// ---------------------------------------------------------------- loop

renderer.setAnimationLoop((now) => {
  stepTweens(now);
  controls.update();
  keyLight.position.copy(camera.position).add(new THREE.Vector3(0, 0, S.frame.radius));
  keyLight.target.position.copy(controls.target);
  if (S.structure) {
    updateLabels(S.structure);
    orientFrame(S.structure);
  }
  if (S.cmp && S.cmp.structure) {
    updateLabels(S.cmp.structure);
    orientFrame(S.cmp.structure);
  }
  draw();
});
resize();

// Language.
document.querySelectorAll('[data-lang]').forEach((b) => {
  b.onclick = () => {
    setLang(b.dataset.lang);
    if (recorder) $('rec').textContent = t('stop');
    if (S.doc) {
      panels();
      $('status').innerHTML = statusOf();
    }
  };
});
setLang(new URLSearchParams(location.search).get('lang') || getLang());

// For tests and links: ?file=examples/x.sandwich
const param = new URLSearchParams(location.search).get('file');
if (param) loadUrl(param);
$('undo').onclick = undo;
$('back').onclick = back;
$('restart').onclick = restart;
window.sandwich = { S, apply, undo, back, restart, goTo, assemble, load, loadCompare, exportPNG, camera: () => camera };
