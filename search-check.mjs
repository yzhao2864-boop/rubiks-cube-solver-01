// Regression checks for the reverse tables and for pausing inside a suffix.
import assert from 'node:assert/strict';
import { Cube } from './cube.mjs';
import { createSearchState, resetSearchState, rootLowerBounds, searchDepth } from './twophase.mjs';
import { buildPrefixes, buildRightMaps, loadPrefix, unpackPrefix } from './prefixes.mjs';
import { invertMoves } from './transforms.mjs';

const g1Moves = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];
const state = createSearchState(new Cube());
let seed = 718041;
const draw = n => ((seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0) / 2 ** 32 * n) | 0;

// Start in diverse G1 permutations. Reversing the walk is a certificate
// that its distance to G1 is at most d, irrespective of its corner distance.
for (let sample = 0; sample < 2500; sample++) {
  const cube = new Cube().apply(Array.from({ length: 10 }, () => g1Moves[draw(10)]));
  for (let d = 0; d <= 8; d++) {
    assert.ok(rootLowerBounds(resetSearchState(state, cube)).d1Root <= d);
    cube.turn(draw(18));
  }
}

function runDepth(cube, d1, maxLength, chunk) {
  const best = { len: maxLength + 1, moves: null };
  resetSearchState(state, cube);
  let used = 0;
  while (true) {
    const result = searchDepth(state, d1, best, chunk, 18);
    used += result.nodesUsed;
    assert.ok(used < 5_000_000);
    if (result.finished) break;
    assert.equal(result.nodesUsed, chunk);
  }
  assert.ok(best.moves && cube.clone().apply(best.moves).isSolved());
  return { moves: best.moves, used };
}

// Independent phase-two distances: intersect radius-four balls using full
// facelet strings, with no pruning tables or coordinate arithmetic.
function ball(start) {
  const dist = new Map([[start.toFacelets(), 0]]);
  let layer = [start];
  for (let d = 1; d <= 4; d++) {
    const next = [];
    for (const cube of layer) for (const m of g1Moves) {
      const child = cube.clone().turn(m), key = child.toFacelets();
      if (dist.has(key)) continue;
      dist.set(key, d);
      next.push(child);
    }
    layer = next;
  }
  return dist;
}
const solvedBall = ball(new Cube());
const checked = new Set();
for (let sample = 0; sample < 300 && checked.size < 3; sample++) {
  const length = 6 + sample % 3;
  const cube = new Cube().apply(Array.from({ length }, () => g1Moves[draw(10)]));
  const distances = ball(cube);
  let optimal = Infinity;
  for (const [key, d] of distances) optimal = Math.min(optimal, d + (solvedBall.get(key) ?? Infinity));
  assert.equal(runDepth(cube, 0, length, 1).moves.length, optimal);
  if (optimal >= 6) checked.add(optimal);
}
assert.deepEqual([...checked].sort(), [6, 7, 8]);
assert.deepEqual(runDepth(new Cube(), 0, 0, 1).moves, []);

// A canonical first phase ending outside G1, followed by a G1 suffix.
// The known solution witnesses the length cap. Require identical search
// results AND charged work with single-node, small and unbounded slices.
const firstPhase = [3, 9, 6, 14, 2, 15, 5, 8];
for (const d1 of [6, 7, 8]) {
  const path = [...firstPhase.slice(0, d1), 0, 4, 7, 10, 13, 16, 2, 4];
  const cube = new Cube().apply(invertMoves(path));
  const full = runDepth(cube, d1, path.length, Infinity);
  for (const chunk of [1, 17]) assert.deepEqual(runDepth(cube, d1, path.length, chunk), full);
}
console.log('G1 distance witnesses, radius-7 boundary, replay and chunked resume passed.');

const child = createSearchState(new Cube());
const cols = ['twist0', 'flip0', 'slice0', 'cperm0', 'frtobr0', 'uEdges0', 'dEdges0'];
const solution = Array.from({ length: 17 }, () => draw(18));
const maps = buildRightMaps(solution);
for (const k of [1, 2, 3, 4]) {
  const bank = buildPrefixes(k);
  for (let sample = 0; sample < 120; sample++) {
    const i = draw(bank.paths.length);
    const word = unpackPrefix(bank, i);
    loadPrefix(state, bank, i, maps);
    resetSearchState(child, new Cube().apply(invertMoves(word)).apply(solution));
    for (const name of cols) assert.equal(state[name], child[name]);
  }
}

console.log('Prefix coordinate composition passed for all four offset depths.');
