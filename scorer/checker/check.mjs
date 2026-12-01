// rubiks-cube-solver-01's checker (scripts/releases/new-solver-home.ts's contract): an instance is one scrambled cube,
// cube.txt its facelet string; the entry's answer is solution.txt, a move string (cube.mjs: U, U2, U', R, ... F', the
// half-turn metric, moves separated by white space, at most 1,024 bytes). The checker replays the moves on the cube:
// a solution that leaves it solved earns 200 points plus 800 x min(1, par / moves)^2, where par is the key's, the
// scramble's length L less two moves (L bounds the cube's optimal distance; par is a bar under it); one that does not,
// 0. A token that is no move makes the answer invalid.

import { Cube, parseMoves } from './cube.mjs';

export const SOLVED_POINTS = 200;
export const LENGTH_POINTS = 800;

export function points(files, key, outputs) {
  const cube = Cube.fromFacelets(files['cube.txt'].trim());
  if (cube === null) throw new Error('cube.txt names no cube');
  const moves = parseMoves(outputs['solution.txt']);
  if (moves === null) return { points: 0, valid: false, detail: 'solution.txt holds a token that is no move (U, U2, U\', R, ... B\')' };
  if (!cube.apply(moves).isSolved()) return { points: 0, valid: true, detail: `${moves.length} moves leave the cube unsolved` };
  const share = moves.length === 0 ? 1 : Math.min(1, key.par / moves.length);
  return { points: SOLVED_POINTS + LENGTH_POINTS * share * share, valid: true, detail: `solved in ${moves.length} moves; par is ${key.par}, the scramble's length ${key.L}` };
}
