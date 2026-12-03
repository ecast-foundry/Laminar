// Colors (Jmol) and covalent radii (Å, Cordero et al. 2008) of the elements
// found in layered materials. Unknown species get a color from their name.

const T = {
  H: ['#ffffff', 0.31], Li: ['#cc80ff', 1.28], B: ['#ffb5b5', 0.84], C: ['#909090', 0.76],
  N: ['#3050f8', 0.71], O: ['#ff0d0d', 0.66], F: ['#90e050', 0.57], Na: ['#ab5cf2', 1.66],
  Mg: ['#8aff00', 1.41], Al: ['#bfa6a6', 1.21], Si: ['#f0c8a0', 1.11], P: ['#ff8000', 1.07],
  S: ['#e6c619', 1.05], Cl: ['#1ff01f', 1.02], K: ['#8f40d4', 2.03], Ca: ['#3dff00', 1.76],
  Sc: ['#e6e6e6', 1.7], Ti: ['#bfc2c7', 1.6], V: ['#a6a6ab', 1.53], Cr: ['#8a99c7', 1.39],
  Mn: ['#9c7ac7', 1.39], Fe: ['#e06633', 1.32], Co: ['#f090a0', 1.26], Ni: ['#50d050', 1.24],
  Cu: ['#c88033', 1.32], Zn: ['#7d80b0', 1.22], Ga: ['#c28f8f', 1.22], Ge: ['#668f8f', 1.2],
  As: ['#bd80e3', 1.19], Se: ['#ffa100', 1.2], Br: ['#a62929', 1.2], Sr: ['#00ff00', 1.95],
  Y: ['#94ffff', 1.9], Zr: ['#94e0e0', 1.75], Nb: ['#73c2c9', 1.64], Mo: ['#54b5b5', 1.54],
  Ru: ['#248f8f', 1.46], Rh: ['#0a7d8c', 1.42], Pd: ['#006985', 1.39], Ag: ['#c0c0c0', 1.45],
  Cd: ['#ffd98f', 1.44], In: ['#a67573', 1.42], Sn: ['#668080', 1.39], Sb: ['#9e63b5', 1.39],
  Te: ['#d47a00', 1.38], I: ['#940094', 1.39], Ba: ['#00c900', 2.15], La: ['#70d4ff', 2.07],
  Hf: ['#4dc2ff', 1.75], Ta: ['#4da6ff', 1.7], W: ['#2194d6', 1.62], Re: ['#267dab', 1.51],
  Pt: ['#d0d0e0', 1.36], Au: ['#ffd123', 1.36], Pb: ['#575961', 1.46], Bi: ['#9e4fb5', 1.48],
};

function hashColor(name) {
  let h = 0;
  for (const ch of name) h = (h * 31 + ch.charCodeAt(0)) % 360;
  return `hsl(${h}, 65%, 55%)`;
}

export function element(species) {
  const e = T[species];
  return e ? { color: e[0], radius: e[1] } : { color: hashColor(species), radius: 1.2 };
}

/** Distinct colors for coloring by layer. */
export const LAYER_COLORS = [
  '#4e79a7', '#f28e2b', '#59a14f', '#e15759', '#76b7b2',
  '#edc948', '#b07aa1', '#ff9da7', '#9c755f', '#bab0ac',
];
