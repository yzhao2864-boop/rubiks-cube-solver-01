// Whole-cube rotations at the facelet level + cubie inverse.
// Facelet coordinates are derived from cube.mjs's own cubie tables (corner/edge facelet
// slots and their home positions in 3D: x -> R, y -> U, z -> F), so the geometry cannot
// disagree with the cubie model the solver and checker share.

import { Cube } from './cube.mjs';

const FACE_ORDER = 'URFDLB';
const f = (face, n) => 9 * FACE_ORDER.indexOf(face) + n - 1;
const CORNER_FACELET = [
  [f('U', 9), f('R', 1), f('F', 3)], [f('U', 7), f('F', 1), f('L', 3)],
  [f('U', 1), f('L', 1), f('B', 3)], [f('U', 3), f('B', 1), f('R', 3)],
  [f('D', 3), f('F', 9), f('R', 7)], [f('D', 1), f('L', 9), f('F', 7)],
  [f('D', 7), f('B', 9), f('L', 7)], [f('D', 9), f('R', 9), f('B', 7)],
];
const EDGE_FACELET = [
  [f('U', 6), f('R', 2)], [f('U', 8), f('F', 2)], [f('U', 4), f('L', 2)], [f('U', 2), f('B', 2)],
  [f('D', 6), f('R', 8)], [f('D', 2), f('F', 8)], [f('D', 4), f('L', 8)], [f('D', 8), f('B', 8)],
  [f('F', 6), f('R', 4)], [f('F', 4), f('L', 6)], [f('B', 6), f('L', 4)], [f('B', 4), f('R', 6)],
];
const CORNER_COLOR = ['URF', 'UFL', 'ULB', 'UBR', 'DFR', 'DLF', 'DBL', 'DRB'];
const EDGE_COLOR = ['UR', 'UF', 'UL', 'UB', 'DR', 'DF', 'DL', 'DB', 'FR', 'FL', 'BL', 'BR'];
// Home positions of the cubies, in the order above.
const CORNER_POS = [[1,1,1],[-1,1,1],[-1,1,-1],[1,1,-1],[1,-1,1],[-1,-1,1],[-1,-1,-1],[1,-1,-1]];
const EDGE_POS = [[1,1,0],[0,1,1],[-1,1,0],[0,1,-1],[1,-1,0],[0,-1,1],[-1,-1,0],[0,-1,-1],[1,0,1],[-1,0,1],[-1,0,-1],[1,0,-1]];
const NORMAL = { U: [0,1,0], R: [1,0,0], F: [0,0,1], D: [0,-1,0], L: [-1,0,0], B: [0,0,-1] };

const facelets = new Array(54);
for (let i = 0; i < 6; i++) {
  const face = FACE_ORDER[i];
  facelets[9 * i + 4] = { pos: NORMAL[face], normal: NORMAL[face] };
}
CORNER_FACELET.forEach((slots, ci) => {
  slots.forEach((idx, k) => { facelets[idx] = { pos: CORNER_POS[ci], normal: NORMAL[CORNER_COLOR[ci][k]] }; });
});
EDGE_FACELET.forEach((slots, ei) => {
  slots.forEach((idx, k) => { facelets[idx] = { pos: EDGE_POS[ei], normal: NORMAL[EDGE_COLOR[ei][k]] }; });
});

const keyOf = (pos, normal) => pos.join(',') + '|' + normal.join(',');
const indexByKey = new Map(facelets.map((fl, i) => [keyOf(fl.pos, fl.normal), i]));
const applyMat = (M, v) => [
  M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2],
  M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2],
  M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2],
];

function allRotations() {
  const perms = [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
  const det3 = (M) =>
    M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
  const out = [];
  for (const p of perms) for (let s = 0; s < 8; s++) {
    const signs = [s & 1 ? -1 : 1, s & 2 ? -1 : 1, s & 4 ? -1 : 1];
    const M = [[0,0,0],[0,0,0],[0,0,0]];
    for (let row = 0; row < 3; row++) M[row][p[row]] = signs[row];
    if (det3(M) === 1) out.push(M);
  }
  return out;
}

export const ROTATIONS = allRotations().map((M) => {
  const perm = new Array(54);
  for (let i = 0; i < 54; i++) {
    const fl = facelets[i];
    perm[i] = indexByKey.get(keyOf(applyMat(M, fl.pos), applyMat(M, fl.normal)));
  }
  return { M, perm, faceMap: null };
});

/**
 * Rotate a facelet string into a new frame: geometric rotation, then rename colours
 * so the centres sit at their canonical faces again. Parses with Cube.fromFacelets.
 */
export function rotateFacelets(s, rot) {
  const raw = new Array(54);
  for (let i = 0; i < 54; i++) raw[rot.perm[i]] = s[i];
  const rename = {};
  for (let i = 0; i < 6; i++) rename[raw[9 * i + 4]] = FACE_ORDER[i];
  return raw.map((ch) => rename[ch]).join('');
}

/** Compute by probing how moves translate for this rotation: faceMap[rotatedFace] = originalFace. */
export function computeFaceMap(rot) {
  const forward = new Array(6);
  for (let fc = 0; fc < 6; fc++) {
    const target = rotateFacelets(new Cube().turn(fc * 3).toFacelets(), rot);
    for (let g = 0; g < 6; g++) {
      if (new Cube().turn(g * 3).toFacelets() === target) { forward[fc] = g; break; }
    }
  }
  const faceMap = new Array(6);
  forward.forEach((g, fc) => { faceMap[g] = fc; });
  rot.faceMap = faceMap;
  return faceMap;
}

/** Map a solution found on the rotated cube back to the original frame. */
export function unmapMoves(moves, rot) {
  if (!rot.faceMap) computeFaceMap(rot);
  return moves.map((m) => rot.faceMap[(m / 3) | 0] * 3 + (m % 3));
}

/** The inverse of a cubie cube (group inverse under Cube's multiply). */
export function inverseCube(c) {
  const inv = new Cube();
  for (let i = 0; i < 8; i++) {
    inv.cp[c.cp[i]] = i;
    inv.co[c.cp[i]] = (3 - c.co[i]) % 3;
  }
  for (let i = 0; i < 12; i++) {
    inv.ep[c.ep[i]] = i;
    inv.eo[c.ep[i]] = c.eo[i];
  }
  return inv;
}

/** Invert a solution: reverse order, invert each move's power. */
export function invertMoves(moves) {
  return moves.slice().reverse().map((m) => {
    const p = m % 3;
    return m - p + (p === 1 ? 1 : p === 0 ? 2 : 0);
  });
}
