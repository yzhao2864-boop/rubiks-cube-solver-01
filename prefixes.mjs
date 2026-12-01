import { Cube } from './cube.mjs';
import { T, createSearchState, setSearchCoordinates } from './twophase.mjs';

// For a prefix P and cube C, the search starts at inverse(C P) = P^-1 C^-1.
// Each coordinate has its own right action. Precompute P^-1 once across all
// cubes, then apply the map for C^-1 with one lookup per coordinate.
function coordinateTables() {
  return [T.twistMove, T.flipMove, T.cpermMove, T.frtobrMove, T.uEdgesMove, T.dEdgesMove];
}

export function buildRightMaps(solution) {
  return coordinateTables().map(moves => {
    const map = Uint16Array.from({ length: moves.length / 18 }, (_, i) => i);
    for (const m of solution) {
      for (let i = 0; i < map.length; i++) map[i] = moves[map[i] * 18 + m];
    }
    return map;
  });
}

export function buildPrefixes(depth) {
  const words = [];
  function visit(packed, last, remaining) {
    for (let m = 0; m < 18; m++) {
      const f = (m / 3) | 0;
      if (last !== 6 && (f === last || f === last - 3)) continue;
      const word = packed * 32 + m;
      if (remaining > 1) visit(word, f, remaining - 1);
      else if (f !== 0 && f !== 3 && m % 3 !== 1) words.push(word);
    }
  }
  visit(0, 6, depth);
  const paths = Uint32Array.from(words);
  const root = createSearchState(new Cube());
  const solved = [root.twist0, root.flip0, root.cperm0, root.frtobr0, root.uEdges0, root.dEdges0];
  const cols = coordinateTables().map((moves, j) => {
    const values = new Uint16Array(paths.length);
    for (let i = 0; i < paths.length; i++) {
      let x = solved[j], word = paths[i];
      for (let d = 0; d < depth; d++) {
        const m = word & 31;
        x = moves[x * 18 + m + 2 - 2 * (m % 3)];
        word >>>= 5;
      }
      values[i] = x;
    }
    return values;
  });
  return { depth, paths, cols };
}

export function loadPrefix(state, { cols }, i, map) {
  return setSearchCoordinates(state, map[0][cols[0][i]], map[1][cols[1][i]],
    map[2][cols[2][i]], map[3][cols[3][i]], map[4][cols[4][i]], map[5][cols[5][i]]);
}

export function unpackPrefix(bank, i) {
  let word = bank.paths[i];
  const moves = new Array(bank.depth);
  for (let k = moves.length - 1; k >= 0; k--) {
    moves[k] = word & 31;
    word >>>= 5;
  }
  return moves;
}

// The reverse six-step table already contains every six-move prefix and its
// inverse G1 coordinates. Group by twist and flip so thousands of candidate
// membership tests reuse the same symmetry frame and nearby band bytes.
export function groupSixes() {
  const tails = T.tails, pairs = 2187 * 2048;
  const ends = new Uint32Array(pairs);
  for (let i = 1; i < tails.key.length; i++) ends[(tails.key[i] / 495) | 0]++;
  let total = 0, count = 0;
  for (let j = 0; j < pairs; j++) {
    const n = ends[j];
    if (n) count++;
    ends[j] = total;
    total += n;
  }
  const slice = new Uint16Array(total), paths = new Uint32Array(total);
  for (let i = 1; i < tails.key.length; i++) {
    const key = tails.key[i], pos = ends[(key / 495) | 0]++;
    slice[pos] = key % 495;
    // Tails pack the first forward move in the low bits. Prefix banks
    // pack the last move there so the inverse is traversed in order.
    let from = tails.path[i], word = 0;
    for (let d = 0; d < 6; d++) {
      word = word * 32 + (from & 31);
      from >>>= 5;
    }
    paths[pos] = word;
  }
  const group = new Uint32Array(count), stop = new Uint32Array(count);
  let g = 0;
  for (let i = 0; i < pairs; i++) {
    if (!ends[i] || (i > 0 && ends[i] === ends[i - 1])) continue;
    group[g] = i;
    stop[g++] = ends[i];
  }
  return { group, stop, slice, paths, depth: 6 };
}

export function visitNearSixes(bank, map, visit) {
  const slMap = new Uint16Array(16 * 495);
  for (let s = 0; s < 16; s++) for (let sl = 0; sl < 495; sl++) {
    slMap[s * 495 + sl] = T.sliceConj[((map[3][sl * 24] / 24) | 0) * 16 + s];
  }
  let i = 0;
  for (let g = 0; g < bank.group.length; g++) {
    const pair = bank.group[g], tw = map[0][pair >>> 11], fl = map[1][pair & 2047];
    const code = T.twistToSym8[tw], sym = code & 15;
    const base = ((code >>> 4) * 2048 + T.flipConj8[fl * 16 + sym]) * 495;
    const off = sym * 495;
    for (const end = bank.stop[g]; i < end; i++) {
      const idx = base + slMap[off + bank.slice[i]];
      const band = (T.g1Bands[idx >>> 2] >>> ((idx & 3) * 2)) & 3;
      if ((band === 1 || band === 2) && !visit(i, tw, fl)) return;
    }
  }
}

export function loadSix(state, word, tw, fl, map, solved) {
  let cp = 0, fr = 0, ue = solved.uEdges0, de = solved.dEdges0;
  for (let d = 0; d < 6; d++) {
    const m = word & 31, inv = m + 2 - 2 * (m % 3);
    cp = T.cpermMove[cp * 18 + inv];
    fr = T.frtobrMove[fr * 18 + inv];
    ue = T.uEdgesMove[ue * 18 + inv];
    de = T.dEdgesMove[de * 18 + inv];
    word >>>= 5;
  }
  setSearchCoordinates(state, tw, fl, map[2][cp], map[3][fr], map[4][ue], map[5][de]);
}

export function nearBand(bank, i, map) {
  const tw = map[0][bank.cols[0][i]], fl = map[1][bank.cols[1][i]];
  const sl = (map[3][bank.cols[3][i]] / 24) | 0;
  const code = T.twistToSym8[tw], sym = code & 15;
  const idx = ((code >>> 4) * 2048 + T.flipConj8[fl * 16 + sym]) * 495 + T.sliceConj[sl * 16 + sym];
  return (T.g1Bands[idx >>> 2] >>> ((idx & 3) * 2)) & 3;
}
