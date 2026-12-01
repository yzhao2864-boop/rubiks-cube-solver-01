import { Cube } from './cube.mjs';
import { T, createSearchState, setSearchCoordinates, g1Band } from './twophase.mjs';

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

export function prefixCornerCheck(bank, i, map, remTarget) {
  const tw = map[0][bank.cols[0][i]];
  const cp = map[2][bank.cols[2][i]];
  const cs = T.cpermToSym[cp];
  return T.cornerPrun[(cs >>> 4) * 2187 + T.twistConj[tw * 16 + (cs & 15)]] <= remTarget;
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

// Group 6-move prefixes from T.tails by (flip, slice) so D4h symmetry lookups
// happen once per (flip, slice) pair instead of once per prefix.
export function groupSixes() {
  const tails = T.tails;
  const nFS = 2048 * 495;
  const ends = new Uint32Array(nFS);
  for (let i = 1; i < tails.key.length; i++) {
    const k = tails.key[i];
    const fs = (k % (2048 * 495));
    ends[fs]++;
  }
  let total = 0, count = 0;
  for (let j = 0; j < nFS; j++) {
    const n = ends[j];
    if (n) count++;
    ends[j] = total;
    total += n;
  }
  const twist = new Uint16Array(total), paths = new Uint32Array(total);
  for (let i = 1; i < tails.key.length; i++) {
    const k = tails.key[i];
    const tw = (k / nFS) | 0;
    const fs = k - tw * nFS;
    const pos = ends[fs]++;
    twist[pos] = tw;
    let from = tails.path[i], word = 0;
    for (let d = 0; d < 6; d++) {
      word = word * 32 + (from & 31);
      from >>>= 5;
    }
    paths[pos] = word;
  }
  const group = new Uint32Array(count), stop = new Uint32Array(count);
  let g = 0;
  for (let j = 0; j < nFS; j++) {
    if (!ends[j] || (j > 0 && ends[j] === ends[j - 1])) continue;
    group[g] = j;
    stop[g++] = ends[j];
  }
  return { group, stop, twist, paths, depth: 6 };
}

// Group 5-move canonical non-G1 prefixes by (flip, slice) directly without storing 6 columns.
export function groupFives() {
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
  visit(0, 6, 5);

  const nFS = 2048 * 495;
  const ends = new Uint32Array(nFS);
  const wTwist = new Uint16Array(words.length);
  const wFS = new Uint32Array(words.length);
  const twistMove = T.twistMove, flipMove = T.flipMove, sliceMove = T.sliceMove;
  for (let i = 0; i < words.length; i++) {
    let tw = 0, fl = 0, sl = 0, word = words[i];
    for (let d = 0; d < 5; d++) {
      const m = word & 31, inv = m + 2 - 2 * (m % 3);
      tw = twistMove[tw * 18 + inv];
      fl = flipMove[fl * 18 + inv];
      sl = sliceMove[sl * 18 + inv];
      word >>>= 5;
    }
    const fs = fl * 495 + sl;
    wTwist[i] = tw;
    wFS[i] = fs;
    ends[fs]++;
  }
  let total = 0, count = 0;
  for (let j = 0; j < nFS; j++) {
    const n = ends[j];
    if (n) count++;
    ends[j] = total;
    total += n;
  }
  const twist = new Uint16Array(total), paths = new Uint32Array(total);
  for (let i = 0; i < words.length; i++) {
    const pos = ends[wFS[i]]++;
    twist[pos] = wTwist[i];
    paths[pos] = words[i];
  }
  const group = new Uint32Array(count), stop = new Uint32Array(count);
  let g = 0;
  for (let j = 0; j < nFS; j++) {
    if (!ends[j] || (j > 0 && ends[j] === ends[j - 1])) continue;
    group[g] = j;
    stop[g++] = ends[j];
  }
  return { group, stop, twist, paths, depth: 5 };
}

export function buildFrameCache(map) {
  const twConj = new Uint16Array(16 * 2187);
  const twistConj = T.twistConj, twMap = map[0];
  for (let tw = 0; tw < 2187; tw++) {
    const off = twMap[tw] * 16;
    for (let s = 0; s < 16; s++) twConj[s * 2187 + tw] = twistConj[off + s];
  }
  const slMap = new Uint16Array(495);
  const frMap = map[3];
  for (let sl = 0; sl < 495; sl++) slMap[sl] = (frMap[sl * 24] / 24) | 0;
  return { twConj, slMap };
}

// Visit all entries in a (flip, slice)-grouped bank matching band in [1..maxBand],
// checking deterministic group scan budget every 64 groups.
export function visitNearGrouped(bank, map, cache, maxBand, budgetRef, visit) {
  const { twConj, slMap } = cache;
  const flMap = map[1];
  const fsToSym = T.fsToSym, g1Bands = T.g1Bands;
  const twistArr = bank.twist, group = bank.group, stop = bank.stop;
  let i = 0;
  for (let g = 0; g < group.length; g++) {
    if ((g & 63) === 0 && --budgetRef.credit <= 0) return;
    const fs = group[g];
    const fl = (fs / 495) | 0;
    const sl = fs - fl * 495;
    const mappedFl = flMap[fl];
    const code = fsToSym[mappedFl * 495 + slMap[sl]];
    const base = (code >>> 4) * 2187;
    const twOff = (code & 15) * 2187;
    const end = stop[g];
    for (; i < end; i++) {
      const idx = base + twConj[twOff + twistArr[i]];
      const band = (g1Bands[idx >>> 2] >>> ((idx & 3) * 2)) & 3;
      if (band !== 0 && band <= maxBand) {
        if (!visit(i, twistArr[i], mappedFl, band)) return;
      }
    }
  }
}

export function loadGroupedPrefix(state, word, depth, rawTw, mappedFl, map, solved, remTarget) {
  // Check cornerPrun BEFORE computing fr, ue, de!
  let cp = 0;
  let w = word;
  const cpermMove = T.cpermMove;
  for (let d = 0; d < depth; d++) {
    const m = w & 31;
    cp = cpermMove[cp * 18 + m + 2 - 2 * (m % 3)];
    w >>>= 5;
  }
  const mappedCp = map[2][cp];
  const mappedTw = map[0][rawTw];
  const cs = T.cpermToSym[mappedCp];
  if (T.cornerPrun[(cs >>> 4) * 2187 + T.twistConj[mappedTw * 16 + (cs & 15)]] > remTarget) {
    return false;
  }

  let fr = 0, ue = solved.uEdges0, de = solved.dEdges0;
  w = word;
  const frtobrMove = T.frtobrMove, uEdgesMove = T.uEdgesMove, dEdgesMove = T.dEdgesMove;
  for (let d = 0; d < depth; d++) {
    const m = w & 31, inv = m + 2 - 2 * (m % 3);
    fr = frtobrMove[fr * 18 + inv];
    ue = uEdgesMove[ue * 18 + inv];
    de = dEdgesMove[de * 18 + inv];
    w >>>= 5;
  }
  setSearchCoordinates(state, mappedTw, mappedFl, mappedCp, map[3][fr], map[4][ue], map[5][de]);
  return true;
}

export function nearBand(bank, i, map) {
  const tw = map[0][bank.cols[0][i]], fl = map[1][bank.cols[1][i]];
  const sl = (map[3][bank.cols[3][i]] / 24) | 0;
  return g1Band(tw, fl, sl);
}
