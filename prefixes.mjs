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
