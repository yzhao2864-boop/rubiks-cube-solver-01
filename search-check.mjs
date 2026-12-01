// Regression checks for D4h G1 bands, reverse tables, grouped prefix banks, and move-table window mapping.
import assert from 'node:assert/strict';
import { Cube } from './cube.mjs';
import {
  T,
  createSearchState,
  g1Band,
  joinShortMiddle,
  resetSearchState,
  rootLowerBounds,
  searchDepth,
} from './twophase.mjs';
import {
  buildFrameCache,
  buildPrefixes,
  buildRightMaps,
  groupFives,
  groupSixes,
  loadGroupedPrefix,
  loadPrefix,
  nearBand,
  prefixCornerCheck,
  unpackPrefix,
  visitNearGrouped,
} from './prefixes.mjs';
import { ROTATIONS, computeFaceMap, inverseCube, invertMoves, rotateFacelets } from './transforms.mjs';

const g1Moves = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];
const state = createSearchState(new Cube());
let seed = 718041;
const draw = n => ((seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0) / 2 ** 32 * n) | 0;

// 1. G1 distance witnesses.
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

// 2. Independent phase-two distances via facelet BFS + chunked pause/resume.
function ball(start) {
  const dist = new Map([[start.toFacelets(), 0]]);
  let layer = [start];
  for (let d = 1; d <= 4; d++) {
    const next = [];
    for (const cube of layer) {
      for (const m of g1Moves) {
        const child = cube.clone().turn(m), key = child.toFacelets();
        if (dist.has(key)) continue;
        dist.set(key, d);
        next.push(child);
      }
    }
    layer = next;
  }
  return dist;
}
const solvedBall = ball(new Cube());
const checked = new Set();
for (let sample = 0; sample < 300 && checked.size < 3; sample++) {
  const length = 6 + (sample % 3);
  const cube = new Cube().apply(Array.from({ length }, () => g1Moves[draw(10)]));
  const distances = ball(cube);
  let optimal = Infinity;
  for (const [key, d] of distances) optimal = Math.min(optimal, d + (solvedBall.get(key) ?? Infinity));
  assert.equal(runDepth(cube, 0, length, 1).moves.length, optimal);
  if (optimal >= 6) checked.add(optimal);
}
assert.deepEqual([...checked].sort(), [6, 7, 8]);
assert.deepEqual(runDepth(new Cube(), 0, 0, 1).moves, []);

const firstPhase = [3, 9, 6, 14, 2, 15, 5, 8];
for (const d1 of [6, 7, 8]) {
  const path = [...firstPhase.slice(0, d1), 0, 4, 7, 10, 13, 16, 2, 4];
  const cube = new Cube().apply(invertMoves(path));
  const full = runDepth(cube, d1, path.length, Infinity);
  for (const chunk of [1, 17]) assert.deepEqual(runDepth(cube, d1, path.length, chunk), full);
}
console.log('G1 distance witnesses, radius-7 boundary, replay and chunked resume passed.');

// 3. Prefix banks k = 1..4 + prefixCornerCheck vs cubie simulation.
const child = createSearchState(new Cube());
const cols = ['twist0', 'flip0', 'slice0', 'cperm0', 'frtobr0', 'uEdges0', 'dEdges0'];
const solution = Array.from({ length: 17 }, () => draw(18));
const maps = buildRightMaps(solution);
const cache = buildFrameCache(maps);

for (const k of [1, 2, 3, 4]) {
  const bank = buildPrefixes(k);
  for (let sample = 0; sample < 120; sample++) {
    const i = draw(bank.paths.length);
    const word = unpackPrefix(bank, i);
    loadPrefix(state, bank, i, maps);
    resetSearchState(child, new Cube().apply(invertMoves(word)).apply(solution));
    for (const name of cols) assert.equal(state[name], child[name]);
    const cornerRoot = rootLowerBounds(child).cornerRoot;
    assert.equal(prefixCornerCheck(bank, i, maps, cornerRoot), true);
    if (cornerRoot > 0) assert.equal(prefixCornerCheck(bank, i, maps, cornerRoot - 1), false);
    if (k === 4) assert.equal(!!nearBand(bank, i, maps), g1Band(child.twist0, child.flip0, child.slice0) !== 0 && g1Band(child.twist0, child.flip0, child.slice0) <= 3);
  }
}

// 4. Grouped fives (maxBand = 3) and sixes (maxBand = 2) verification against cubie simulation.
const identity = createSearchState(new Cube());
for (const [bank, maxBand, expectedMaxD1] of [
  [groupFives(), 3, 8],
  [groupSixes(), 2, 7],
]) {
  for (let sample = 0; sample < 1000; sample++) {
    const g = draw(bank.group.length);
    const first = g ? bank.stop[g - 1] : 0;
    const i = first + draw(bank.stop[g] - first);
    const fs = bank.group[g];
    const moves = unpackPrefix(bank, i);
    const inverse = new Cube().apply(invertMoves(moves));
    resetSearchState(child, inverse);
    assert.equal(fs, child.flip0 * 495 + child.slice0);
    assert.equal(bank.twist[i], child.twist0);

    const mappedCube = inverse.clone().apply(solution);
    resetSearchState(child, mappedCube);
    const loaded = loadGroupedPrefix(
      state,
      bank.paths[i],
      bank.depth,
      bank.twist[i],
      maps[1][child.flip0 === maps[1][Math.floor(fs / 495)] ? Math.floor(fs / 495) : (fs / 495) | 0],
      maps,
      identity,
      99
    );
    assert.equal(loaded, true);
    for (const name of cols) assert.equal(state[name], child[name]);

    const cRoot = rootLowerBounds(child).cornerRoot;
    if (cRoot > 0) {
      const fl = (fs / 495) | 0;
      assert.equal(
        loadGroupedPrefix(state, bank.paths[i], bank.depth, bank.twist[i], maps[1][fl], maps, identity, cRoot - 1),
        false
      );
    }
  }

  let witnessed = 0;
  const budgetRef = { credit: 1_000_000 };
  visitNearGrouped(bank, maps, cache, maxBand, budgetRef, (i, tw, mappedFl, band) => {
    assert.ok(band >= 1 && band <= maxBand);
    const cubie = new Cube().apply(invertMoves(unpackPrefix(bank, i))).apply(solution);
    resetSearchState(child, cubie);
    assert.equal(maps[0][tw], child.twist0);
    assert.equal(mappedFl, child.flip0);
    assert.equal(g1Band(child.twist0, child.flip0, child.slice0), band);
    assert.ok(rootLowerBounds(child).d1Root <= expectedMaxD1);
    const ok = loadGroupedPrefix(state, bank.paths[i], bank.depth, tw, mappedFl, maps, identity, 99);
    assert.equal(ok, true);
    for (const name of cols) assert.equal(state[name], child[name]);
    return ++witnessed < 64;
  });
  assert.equal(witnessed, 64);
}
console.log('Grouped fives & sixes prefix mapping, cornerPrun pre-check, and band filtering passed.');

// 5. Zero-allocation window mapping (invFaceMap) vs facelet rotation + inverseCube across 3 axis reps.
const groups = new Map();
for (const rot of ROTATIONS) {
  computeFaceMap(rot);
  const pair = [rot.faceMap[0], rot.faceMap[3]].sort().join('-');
  if (!groups.has(pair)) groups.set(pair, []);
  groups.get(pair).push(rot);
}
const reps = [...groups.values()].map(g => g[0]);
for (const rot of reps) {
  const invFaceMap = new Array(6);
  for (let g = 0; g < 6; g++) invFaceMap[rot.faceMap[g]] = g;
  const w = Array.from({ length: 14 }, () => draw(18));
  const facelets = new Cube().apply(invertMoves(w)).toFacelets();
  const rotated = Cube.fromFacelets(rotateFacelets(facelets, rot));
  for (const inv of [false, true]) {
    resetSearchState(child, inv ? inverseCube(rotated) : rotated);
    let tw = 0, fl = 0, cp = 0, fr = 0, ue = identity.uEdges0, de = identity.dEdges0;
    if (!inv) {
      for (let idx = w.length - 1; idx >= 0; idx--) {
        const m = w[idx];
        const rm = invFaceMap[(m / 3) | 0] * 3 + (2 - (m % 3));
        tw = T.twistMove[tw * 18 + rm];
        fl = T.flipMove[fl * 18 + rm];
        cp = T.cpermMove[cp * 18 + rm];
        fr = T.frtobrMove[fr * 18 + rm];
        ue = T.uEdgesMove[ue * 18 + rm];
        de = T.dEdgesMove[de * 18 + rm];
      }
    } else {
      for (let idx = 0; idx < w.length; idx++) {
        const m = w[idx];
        const rm = invFaceMap[(m / 3) | 0] * 3 + (m % 3);
        tw = T.twistMove[tw * 18 + rm];
        fl = T.flipMove[fl * 18 + rm];
        cp = T.cpermMove[cp * 18 + rm];
        fr = T.frtobrMove[fr * 18 + rm];
        ue = T.uEdgesMove[ue * 18 + rm];
        de = T.dEdgesMove[de * 18 + rm];
      }
    }
    assert.equal(tw, child.twist0);
    assert.equal(fl, child.flip0);
    assert.equal(cp, child.cperm0);
    assert.equal(fr, child.frtobr0);
    assert.equal(ue, child.uEdges0);
    assert.equal(de, child.dEdges0);
  }
}
console.log('Zero-alloc window coordinate mapping passed.');

// 6. joinShortMiddle agreement with searchDepth across depths 6..11.
for (let depth = 6; depth <= 11; depth++) {
  const outside = [3, 6, 12, 15];
  for (let sample = 0; sample < 5; sample++) {
    const prefix = [];
    for (let k = 0; k < depth; k++) {
      let m, last = prefix.length ? Math.floor(prefix.at(-1) / 3) : 6;
      do {
        m = k + 1 === depth ? outside[draw(4)] : draw(18);
      } while (last !== 6 && (Math.floor(m / 3) === last || Math.floor(m / 3) === last - 3));
      prefix.push(m);
    }
    const path = [...prefix, ...Array.from({ length: 4 }, () => g1Moves[draw(10)])];
    const cube = new Cube().apply(invertMoves(path));
    const expected = runDepth(cube, depth, path.length, Infinity);
    resetSearchState(state, cube);
    const best = { len: path.length + 1, moves: null };
    joinShortMiddle(state, depth, best, Infinity);
    assert.equal(best.len, expected.moves.length);
    assert.ok(best.moves && cube.clone().apply(best.moves).isSolved());
  }
}
console.log('Six-turn joins agree with general solver at phase-one depths 6 through 11.');
