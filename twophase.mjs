// Optimized Kociemba Two-Phase solver with 16-fold D4h symmetry reduction,
// exact 8-corner HTM PDB (cornerPrun), incremental valid1 Phase-2 coordinate tracking,
// fully iterative lossless-resumable Phase-1 & Phase-2 search, and lockstep multi-variant support.
// 100% deterministic (node-budgeted, never wall-clock).

import { BASIC, Cube } from './cube.mjs';

// ---------------------------------------------------------------- permutation helpers

const Cnk = (n, k) => {
  if (n < k) return 0;
  if (k > n / 2) k = n - k;
  let s = 1;
  for (let i = n, j = 1; i !== n - k; i--, j++) {
    s = (s * i) / j;
  }
  return s;
};

const factorial = (n) => {
  let r = 1;
  for (let i = 2; i <= n; i++) r *= i;
  return r;
};

const rotateLeft = (a, l, r) => {
  const t = a[l];
  for (let i = l; i < r; i++) a[i] = a[i + 1];
  a[r] = t;
};

const rotateRight = (a, l, r) => {
  const t = a[r];
  for (let i = r; i > l; i--) a[i] = a[i - 1];
  a[l] = t;
};

function get8Perm(arr) {
  let idx = 0;
  for (let i = 1; i <= 7; i++) {
    let k = 0;
    const v = arr[i];
    for (let j = 0; j < i; j++) if (arr[j] > v) k++;
    idx = idx * (i + 1) + k;
  }
  return idx;
}

const _avail8 = new Int8Array(8);
function set8Perm(arr, idx) {
  for (let i = 0; i < 8; i++) _avail8[i] = i;
  for (let i = 7; i >= 1; i--) {
    const k = idx % (i + 1);
    idx = (idx / (i + 1)) | 0;
    const pos = i - k;
    arr[i] = _avail8[pos];
    for (let j = pos; j < i; j++) _avail8[j] = _avail8[j + 1];
  }
  arr[0] = _avail8[0];
}

function permutationIndex(start, end, fromEnd = false) {
  const maxOur = end - start;
  const maxB = factorial(maxOur + 1);
  const maxAll = 11;
  const our = new Int8Array(maxOur + 1);
  return {
    set(cube, index) {
      for (let i = 0; i <= maxOur; i++) our[i] = i + start;
      let b = index % maxB;
      let a = (index / maxB) | 0;
      const perm = cube.ep;
      for (let i = 0; i <= maxAll; i++) perm[i] = -1;
      for (let j = 1; j <= maxOur; j++) {
        let k = b % (j + 1);
        b = (b / (j + 1)) | 0;
        while (k > 0) {
          rotateRight(our, 0, j);
          k--;
        }
      }
      let x = maxOur;
      if (fromEnd) {
        for (let j = 0; j <= maxAll; j++) {
          const c = Cnk(maxAll - j, x + 1);
          if (a - c >= 0) {
            perm[j] = our[maxOur - x];
            a -= c;
            x--;
          }
        }
      } else {
        for (let j = maxAll; j >= 0; j--) {
          const c = Cnk(j, x + 1);
          if (a - c >= 0) {
            perm[j] = our[x];
            a -= c;
            x--;
          }
        }
      }
      return cube;
    },
    get(cube) {
      const perm = cube.ep;
      for (let i = 0; i <= maxOur; i++) our[i] = -1;
      let a = 0;
      let b = 0;
      let x = 0;
      if (fromEnd) {
        for (let j = maxAll; j >= 0; j--) {
          if (start <= perm[j] && perm[j] <= end) {
            a += Cnk(maxAll - j, x + 1);
            our[maxOur - x] = perm[j];
            x++;
          }
        }
      } else {
        for (let j = 0; j <= maxAll; j++) {
          if (start <= perm[j] && perm[j] <= end) {
            a += Cnk(j, x + 1);
            our[x] = perm[j];
            x++;
          }
        }
      }
      for (let j = maxOur; j >= 0; j--) {
        let k = 0;
        while (our[j] !== start + j) {
          rotateLeft(our, 0, j);
          k++;
        }
        b = (j + 1) * b + k;
      }
      return a * maxB + b;
    },
  };
}

const COORD = {
  twist: {
    set(cube, twist) {
      let parity = 0;
      for (let i = 6; i >= 0; i--) {
        const ori = twist % 3;
        twist = (twist / 3) | 0;
        cube.co[i] = ori;
        parity += ori;
      }
      cube.co[7] = (3 - (parity % 3)) % 3;
      return cube;
    },
    get(cube) {
      let v = 0;
      for (let i = 0; i <= 6; i++) v = 3 * v + cube.co[i];
      return v;
    },
  },
  flip: {
    set(cube, flip) {
      let parity = 0;
      for (let i = 10; i >= 0; i--) {
        const ori = flip % 2;
        flip = (flip / 2) | 0;
        cube.eo[i] = ori;
        parity += ori;
      }
      cube.eo[11] = (2 - (parity % 2)) % 2;
      return cube;
    },
    get(cube) {
      let v = 0;
      for (let i = 0; i <= 10; i++) v = 2 * v + cube.eo[i];
      return v;
    },
  },
  cperm: {
    set(cube, idx) {
      set8Perm(cube.cp, idx);
      return cube;
    },
    get(cube) {
      return get8Perm(cube.cp);
    },
  },
  eperm: {
    set(cube, idx) {
      set8Perm(cube.ep, idx);
      return cube;
    },
    get(cube) {
      return get8Perm(cube.ep);
    },
  },
  FRtoBR: permutationIndex(8, 11, true),
  URtoDB: permutationIndex(0, 3, false),
  DFtoDB: permutationIndex(4, 7, false),
};

// ---------------------------------------------------------------- constants & move tables

const N_TWIST = 2187;
const N_FLIP = 2048;
const N_SLICE = 495;
const N_SLICE2 = 24;
const N_FRtoBR = 11880;
const N_PERM = 40320;

const MOVES2 = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];
const IN_MOVES2 = new Uint8Array(18);
for (const m of MOVES2) IN_MOVES2[m] = 1;

const MOVE_FACE = new Int8Array(18);
for (let m = 0; m < 18; m++) MOVE_FACE[m] = (m / 3) | 0;
const MOVE2_FACE = Int8Array.from(MOVES2, (m) => (m / 3) | 0);

const NEXT1 = Array.from({ length: 7 }, (_, last) => {
  const out = [];
  for (let face = 0; face < 6; face++) {
    if (last === 6 || (face !== last && face !== last - 3)) {
      for (let p = 0; p < 3; p++) out.push(face * 3 + p);
    }
  }
  return Int8Array.from(out);
});

const NEXT2 = Array.from({ length: 7 }, (_, last) => {
  const out = [];
  for (let k = 0; k < 10; k++) {
    const face = MOVE2_FACE[k];
    if (last === 6 || (face !== last && face !== last - 3)) out.push(k);
  }
  return Int8Array.from(out);
});

// ---------------------------------------------------------------- D4h symmetry group

const GEN_U4 = {
  cp: [3, 0, 1, 2, 7, 4, 5, 6],
  co: [0, 0, 0, 0, 0, 0, 0, 0],
  ep: [3, 0, 1, 2, 7, 4, 5, 6, 11, 8, 9, 10],
  eo: [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1],
};
const GEN_F2 = {
  cp: [5, 4, 7, 6, 1, 0, 3, 2],
  co: [0, 0, 0, 0, 0, 0, 0, 0],
  ep: [6, 5, 4, 7, 2, 1, 0, 3, 9, 8, 11, 10],
  eo: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
};
const GEN_LR2 = {
  cp: [1, 0, 3, 2, 5, 4, 7, 6],
  co: [3, 3, 3, 3, 3, 3, 3, 3],
  ep: [2, 1, 0, 3, 6, 5, 4, 7, 9, 8, 11, 10],
  eo: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
};

function symCompose(a, b) {
  const res = new Cube();
  for (let i = 0; i < 8; i++) {
    res.cp[i] = a.cp[b.cp[i]];
    const oriA = a.co[b.cp[i]];
    const oriB = b.co[i];
    let ori;
    if (oriA < 3) {
      ori = oriA + oriB;
      if (oriB < 3) {
        if (ori >= 3) ori -= 3;
      } else if (ori >= 6) {
        ori -= 3;
      }
    } else if (oriB < 3) {
      ori = oriA - oriB;
      if (ori < 3) ori += 3;
    } else {
      ori = oriA - oriB;
      if (ori < 0) ori += 3;
    }
    res.co[i] = ori;
  }
  for (let i = 0; i < 12; i++) {
    res.ep[i] = a.ep[b.ep[i]];
    res.eo[i] = (a.eo[b.ep[i]] + b.eo[i]) % 2;
  }
  return res;
}

export const T = {};

function buildSymTables() {
  const symCube = new Array(16);
  let curF2 = new Cube();
  for (let f2 = 0; f2 < 2; f2++) {
    let curU4 = curF2;
    for (let u4 = 0; u4 < 4; u4++) {
      let curLR2 = curU4;
      for (let lr2 = 0; lr2 < 2; lr2++) {
        symCube[(f2 << 3) | (u4 << 1) | lr2] = curLR2;
        curLR2 = symCompose(curLR2, GEN_LR2);
      }
      curU4 = symCompose(curU4, GEN_U4);
    }
    curF2 = symCompose(curF2, GEN_F2);
  }

  const keyOf = (c) => c.cp.join(',') + '|' + c.co.join(',') + '|' + c.ep.join(',') + '|' + c.eo.join(',');
  const idxByKey = new Map(symCube.map((c, i) => [keyOf(c), i]));
  const symInv = new Uint8Array(16);
  for (let i = 0; i < 16; i++) {
    for (let j = 0; j < 16; j++) {
      if (idxByKey.get(keyOf(symCompose(symCube[i], symCube[j]))) === 0) {
        symInv[i] = j;
        break;
      }
    }
  }
  const symMove = new Int8Array(16 * 18);
  for (let s = 0; s < 16; s++) {
    for (let m = 0; m < 18; m++) {
      const target = symCompose(symCompose(symCube[s], new Cube().turn(m)), symCube[symInv[s]]).toFacelets();
      for (let m2 = 0; m2 < 18; m2++) {
        if (new Cube().turn(m2).toFacelets() === target) {
          symMove[s * 18 + m] = m2;
          break;
        }
      }
    }
  }
  T.symCube = symCube;
  T.symInv = symInv;
  T.symMove = symMove;
}

// Zero-allocation in-place cubie mutators for table generation
const _tmp8a = new Int8Array(8);
const _tmp8b = new Int8Array(8);
const _tmp12a = new Int8Array(12);
const _tmp12b = new Int8Array(12);

function cornerMultInPlace(cp, co, m) {
  const mcp = m.cp;
  const mco = m.co;
  for (let i = 0; i < 8; i++) {
    const f = mcp[i];
    _tmp8a[i] = cp[f];
    _tmp8b[i] = (co[f] + mco[i]) % 3;
  }
  cp.set(_tmp8a);
  co.set(_tmp8b);
}

function edgeMultInPlace(ep, eo, m) {
  const mep = m.ep;
  const meo = m.eo;
  for (let i = 0; i < 12; i++) {
    const f = mep[i];
    _tmp12a[i] = ep[f];
    _tmp12b[i] = (eo[f] + meo[i]) & 1;
  }
  ep.set(_tmp12a);
  eo.set(_tmp12b);
}

function buildMoveTable(kind, coord, size) {
  const table = new Uint16Array(size * 18);
  const cube = {
    cp: new Int8Array(8),
    co: new Int8Array(8),
    ep: new Int8Array(12),
    eo: new Int8Array(12),
  };
  const getter = COORD[coord].get;
  const setter = COORD[coord].set;
  if (kind === 'c') {
    for (let i = 0; i < size; i++) {
      setter(cube, i);
      const base = i * 18;
      for (let j = 0; j < 6; j++) {
        const b = BASIC[j];
        for (let k = 0; k < 3; k++) {
          cornerMultInPlace(cube.cp, cube.co, b);
          table[base + j * 3 + k] = getter(cube);
        }
        cornerMultInPlace(cube.cp, cube.co, b);
      }
    }
  } else {
    for (let i = 0; i < size; i++) {
      setter(cube, i);
      const base = i * 18;
      for (let j = 0; j < 6; j++) {
        const b = BASIC[j];
        for (let k = 0; k < 3; k++) {
          edgeMultInPlace(cube.ep, cube.eo, b);
          table[base + j * 3 + k] = getter(cube);
        }
        edgeMultInPlace(cube.ep, cube.eo, b);
      }
    }
  }
  return table;
}

function buildMergeUD() {
  const uArr = new Int8Array(1680 * 8);
  const dArr = new Int8Array(1680 * 8);
  const c = { ep: new Int8Array(12) };
  for (let i = 0; i < 1680; i++) {
    COORD.URtoDB.set(c, i);
    for (let k = 0; k < 8; k++) uArr[i * 8 + k] = c.ep[k];
    COORD.DFtoDB.set(c, i);
    for (let k = 0; k < 8; k++) dArr[i * 8 + k] = c.ep[k];
  }
  T.uArr = uArr;
  T.dArr = dArr;
}

const _epTmp = new Int8Array(8);
function mergeUDEdges(uEdges, dEdges) {
  const uOff = uEdges * 8;
  const dOff = dEdges * 8;
  const uArr = T.uArr;
  const dArr = T.dArr;
  for (let i = 0; i < 8; i++) {
    const u = uArr[uOff + i];
    _epTmp[i] = u !== -1 ? u : dArr[dOff + i];
  }
  return get8Perm(_epTmp);
}

// Zero-alloc conjugation for corner coordinates (cperm or twist) and edge coordinates
const _cCube = { cp: new Int8Array(8), co: new Int8Array(8), ep: new Int8Array(12), eo: new Int8Array(12) };
const _tCp = new Int8Array(8);
const _tCo = new Int8Array(8);
const _tEp = new Int8Array(12);
const _tEo = new Int8Array(12);

function conjCornerInPlace(srcCp, srcCo, s) {
  const sa = T.symCube[s];
  const sb = T.symCube[T.symInv[s]];
  const sacp = sa.cp, saco = sa.co;
  const sbcp = sb.cp, sbco = sb.co;
  // _t = sa * src
  for (let i = 0; i < 8; i++) {
    const f = srcCp[i];
    _tCp[i] = sacp[f];
    const oriA = saco[f];
    const oriB = srcCo[i];
    _tCo[i] = oriA < 3 ? (oriA + oriB) % 3 : (oriA - oriB + 3) % 3 + 3; // note: if oriA >=3, oriA in 3..5, oriA-oriB in 1..5 -> (oriA-oriB+3)%3 + 3
  }
  // res = _t * sb -> _cCube
  for (let i = 0; i < 8; i++) {
    const f = sbcp[i];
    _cCube.cp[i] = _tCp[f];
    const oriA = _tCo[f];
    const oriB = sbco[i];
    let ori;
    if (oriA < 3) {
      ori = oriA + oriB;
      if (oriB < 3) {
        if (ori >= 3) ori -= 3;
      } else if (ori >= 6) {
        ori -= 3;
      }
    } else if (oriB < 3) {
      ori = oriA - oriB;
      if (ori < 3) ori += 3;
    } else {
      ori = oriA - oriB;
      if (ori < 0) ori += 3;
    }
    _cCube.co[i] = ori;
  }
}

function conjEdgeInPlace(srcEp, srcEo, s) {
  const sa = T.symCube[s];
  const sb = T.symCube[T.symInv[s]];
  const saep = sa.ep, saeo = sa.eo;
  const sbep = sb.ep, sbeo = sb.eo;
  for (let i = 0; i < 12; i++) {
    const f = srcEp[i];
    _tEp[i] = saep[f];
    _tEo[i] = (saeo[f] + srcEo[i]) & 1;
  }
  for (let i = 0; i < 12; i++) {
    const f = sbep[i];
    _cCube.ep[i] = _tEp[f];
    _cCube.eo[i] = (_tEo[f] + sbeo[i]) & 1;
  }
}

function buildSymClassSubset(coord, isCorner, size, symIndices) {
  const conj = new Uint16Array(size * 16);
  const toSym = new Uint16Array(size).fill(0xffff);
  const repArr = [];
  const selfSymArr = [];
  const src = { cp: new Int8Array(8), co: new Int8Array(8), ep: new Int8Array(12), eo: new Int8Array(12) };
  for (let i = 0; i < 8; i++) src.cp[i] = i;
  for (let i = 0; i < 12; i++) src.ep[i] = i;
  const setter = COORD[coord].set;
  const getter = COORD[coord].get;

  for (let i = 0; i < size; i++) {
    setter(src, i);
    for (let k = 0; k < symIndices.length; k++) {
      const s = symIndices[k];
      if (isCorner) conjCornerInPlace(src.cp, src.co, s);
      else conjEdgeInPlace(src.ep, src.eo, s);
      conj[i * 16 + s] = getter(_cCube);
    }
  }
  let cls = 0;
  for (let i = 0; i < size; i++) {
    if (toSym[i] !== 0xffff) continue;
    repArr.push(i);
    let mask = 0;
    for (let k = 0; k < symIndices.length; k++) {
      const s = symIndices[k];
      const j = conj[i * 16 + s];
      if (j === i) mask |= 1 << s;
      if (toSym[j] === 0xffff) toSym[j] = (cls << 4) | T.symInv[s];
    }
    selfSymArr.push(mask);
    cls++;
  }
  return { conj, toSym, rep: Uint16Array.from(repArr), selfSym: Uint16Array.from(selfSymArr), nSym: cls };
}

function buildSymClass(coord, isCorner, size) {
  return buildSymClassSubset(coord, isCorner, size, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]);
}

function buildFlipConj8(symIndices) {
  const conj = new Uint16Array(N_FLIP * 16);
  const src = { ep: new Int8Array(12), eo: new Int8Array(12) };
  for (let i = 0; i < 12; i++) src.ep[i] = i;
  for (let i = 0; i < N_FLIP; i++) {
    COORD.flip.set(src, i);
    for (let k = 0; k < symIndices.length; k++) {
      const s = symIndices[k];
      conjEdgeInPlace(src.ep, src.eo, s);
      conj[i * 16 + s] = COORD.flip.get(_cCube);
    }
  }
  return conj;
}

function buildSliceConjTables() {
  const sliceConj = new Uint16Array(N_SLICE * 16);
  const slicePermConj = new Uint8Array(N_SLICE2 * 16);
  const src = { ep: new Int8Array(12), eo: new Int8Array(12) };
  // For slice, fill remaining -1 slots with dummy distinct non-slice values 0..7 so conjEdge works cleanly
  for (let s = 0; s < N_SLICE; s++) {
    COORD.FRtoBR.set(src, s * 24);
    let dummy = 0;
    for (let i = 0; i < 12; i++) if (src.ep[i] === -1) src.ep[i] = dummy++;
    for (let sym = 0; sym < 16; sym++) {
      conjEdgeInPlace(src.ep, src.eo, sym);
      sliceConj[s * 16 + sym] = (COORD.FRtoBR.get(_cCube) / 24) | 0;
    }
  }
  for (let sp = 0; sp < N_SLICE2; sp++) {
    COORD.FRtoBR.set(src, sp);
    for (let i = 0; i < 8; i++) src.ep[i] = i;
    for (let sym = 0; sym < 16; sym++) {
      conjEdgeInPlace(src.ep, src.eo, sym);
      slicePermConj[sp * 16 + sym] = COORD.FRtoBR.get(_cCube);
    }
  }
  T.sliceConj = sliceConj;
  T.slicePermConj = slicePermConj;
}

// Fast 2D sym-reduced pruning table builder:
// 1) frontier queue for sparse depths 0..min(5, fwdCutoff),
// 2) zero-alloc forward scan up to fwdCutoff,
// 3) hoisted-row backward BFS for remaining dense levels.
function buildSymPruningTable(nRow, nCol, rowRep, rowSelfSym, rowToSym, rowMove, colMove, colConj, nMoves, rowStride, colStride, fwdCutoff) {
  const total = nRow * nCol;
  const table = new Uint8Array(total).fill(255);
  table[0] = 0;
  let done = 1;

  const nrOffTable = new Int32Array(nRow * nMoves);
  const sTable = new Uint8Array(nRow * nMoves);
  const selfMaskTable = new Uint16Array(nRow * nMoves);
  for (let r = 0; r < nRow; r++) {
    const rMoveOff = rowRep[r] * rowStride;
    const base = r * nMoves;
    for (let k = 0; k < nMoves; k++) {
      const symCode = rowToSym[rowMove[rMoveOff + k]];
      const nr = symCode >>> 4;
      nrOffTable[base + k] = nr * nCol;
      sTable[base + k] = symCode & 15;
      selfMaskTable[base + k] = rowSelfSym[nr];
    }
  }

  const queueLimit = Math.min(fwdCutoff, 5);
  let frontier = new Int32Array(1);
  frontier[0] = 0;
  let fLen = 1;
  let depth = 0;
  let nextQueue = new Int32Array(Math.min(total, 256));

  for (; depth <= queueLimit && fLen > 0 && done < total; depth++) {
    let nextLen = 0;
    const nd = depth + 1;
    for (let fi = 0; fi < fLen; fi++) {
      const idx = frontier[fi];
      const r = (idx / nCol) | 0;
      const c = idx - r * nCol;
      const rBase = r * nMoves;
      const cMoveOff = c * colStride;
      for (let k = 0; k < nMoves; k++) {
        const nrOff = nrOffTable[rBase + k];
        const s = sTable[rBase + k];
        const ncCanon = colConj[colMove[cMoveOff + k] * 16 + s];
        const nIdx = nrOff + ncCanon;
        if (table[nIdx] === 255) {
          table[nIdx] = nd;
          if (nextLen === nextQueue.length) {
            const grown = new Int32Array(Math.min(total, nextQueue.length * 2));
            grown.set(nextQueue);
            nextQueue = grown;
          }
          nextQueue[nextLen++] = nIdx;
          done++;
          const mask = selfMaskTable[rBase + k];
          if ((mask & (mask - 1)) !== 0) {
            for (let ss = 1; ss < 16; ss++) {
              if ((mask >>> ss) & 1) {
                const nIdx2 = nrOff + colConj[ncCanon * 16 + ss];
                if (table[nIdx2] === 255) {
                  table[nIdx2] = nd;
                  if (nextLen === nextQueue.length) {
                    const grown = new Int32Array(Math.min(total, nextQueue.length * 2));
                    grown.set(nextQueue);
                    nextQueue = grown;
                  }
                  nextQueue[nextLen++] = nIdx2;
                  done++;
                }
              }
            }
          }
        }
      }
    }
    frontier = nextQueue.subarray(0, nextLen);
    fLen = nextLen;
    if (nextLen > 0 && depth < queueLimit) {
      nextQueue = new Int32Array(Math.min(total, Math.max(256, nextLen * 4)));
    }
  }

  for (; depth <= fwdCutoff && done < total; depth++) {
    let added = 0;
    const nd = depth + 1;
    for (let r = 0; r < nRow; r++) {
      const rOff = r * nCol;
      const rBase = r * nMoves;
      for (let c = 0; c < nCol; c++) {
        if (table[rOff + c] !== depth) continue;
        const cMoveOff = c * colStride;
        for (let k = 0; k < nMoves; k++) {
          const nrOff = nrOffTable[rBase + k];
          const s = sTable[rBase + k];
          const ncCanon = colConj[colMove[cMoveOff + k] * 16 + s];
          if (table[nrOff + ncCanon] === 255) {
            table[nrOff + ncCanon] = nd;
            added++;
            const mask = selfMaskTable[rBase + k];
            if ((mask & (mask - 1)) !== 0) {
              for (let ss = 1; ss < 16; ss++) {
                if ((mask >>> ss) & 1) {
                  const nIdx2 = nrOff + colConj[ncCanon * 16 + ss];
                  if (table[nIdx2] === 255) {
                    table[nIdx2] = nd;
                    added++;
                  }
                }
              }
            }
          }
        }
      }
    }
    done += added;
    if (added === 0) break;
  }

  for (; done < total; depth++) {
    let added = 0;
    const nd = depth + 1;
    for (let r = 0; r < nRow; r++) {
      const rOff = r * nCol;
      const rBase = r * nMoves;
      for (let c = 0; c < nCol; c++) {
        if (table[rOff + c] !== 255) continue;
        const cMoveOff = c * colStride;
        for (let k = 0; k < nMoves; k++) {
          const nc = colConj[colMove[cMoveOff + k] * 16 + sTable[rBase + k]];
          if (table[nrOffTable[rBase + k] + nc] === depth) {
            table[rOff + c] = nd;
            added++;
            break;
          }
        }
      }
    }
    done += added;
    if (added === 0) break;
  }
  return table;
}

function buildSliceFlipPrun() {
  const total = N_SLICE * N_FLIP;
  const table = new Uint8Array(total).fill(255);
  const sliceMove = T.sliceMove;
  const flipMove = T.flipMove;
  table[0] = 0;
  let done = 1;
  let depth = 0;
  for (; depth <= 5 && done < total; depth++) {
    const nd = depth + 1;
    for (let s = 0; s < N_SLICE; s++) {
      const sOff = s * N_FLIP;
      const smOff = s * 18;
      for (let f = 0; f < N_FLIP; f++) {
        if (table[sOff + f] !== depth) continue;
        const fmOff = f * 18;
        for (let m = 0; m < 18; m++) {
          const idx = sliceMove[smOff + m] * N_FLIP + flipMove[fmOff + m];
          if (table[idx] === 255) {
            table[idx] = nd;
            done++;
          }
        }
      }
    }
  }
  for (; done < total; depth++) {
    let added = 0;
    const nd = depth + 1;
    for (let s = 0; s < N_SLICE; s++) {
      const sOff = s * N_FLIP;
      const smOff = s * 18;
      for (let f = 0; f < N_FLIP; f++) {
        if (table[sOff + f] !== 255) continue;
        const fmOff = f * 18;
        for (let m = 0; m < 18; m++) {
          if (table[sliceMove[smOff + m] * N_FLIP + flipMove[fmOff + m]] === depth) {
            table[sOff + f] = nd;
            added++;
            break;
          }
        }
      }
    }
    done += added;
    if (added === 0) break;
  }
  return table;
}

/** Builds all coordinate, symmetry, and pruning tables once. */
export function initTables() {
  if (T.ready) return;

  buildSymTables();

  T.twistMove = buildMoveTable('c', 'twist', N_TWIST);
  T.flipMove = buildMoveTable('e', 'flip', N_FLIP);
  T.frtobrMove = buildMoveTable('e', 'FRtoBR', N_FRtoBR);
  T.sliceMove = new Uint16Array(N_SLICE * 18);
  for (let s = 0; s < N_SLICE; s++) {
    const srcOff = s * 24 * 18;
    const dstOff = s * 18;
    for (let m = 0; m < 18; m++) T.sliceMove[dstOff + m] = (T.frtobrMove[srcOff + m] / 24) | 0;
  }

  T.cpermMove = buildMoveTable('c', 'cperm', N_PERM);
  T.uEdgesMove = buildMoveTable('e', 'URtoDB', N_FRtoBR);
  T.dEdgesMove = buildMoveTable('e', 'DFtoDB', N_FRtoBR);
  buildMergeUD();

  T.cpermMove2 = new Uint16Array(N_PERM * 10);
  for (let i = 0; i < N_PERM; i++) {
    const src = i * 18;
    const dst = i * 10;
    for (let k = 0; k < 10; k++) T.cpermMove2[dst + k] = T.cpermMove[src + MOVES2[k]];
  }
  T.epermMove2 = new Uint16Array(N_PERM * 10);
  {
    const ep = new Int8Array(12);
    const eo = new Int8Array(12);
    const tmp = { ep };
    for (let i = 0; i < N_PERM; i++) {
      COORD.eperm.set(tmp, i);
      for (let e = 8; e < 12; e++) ep[e] = e;
      const dst = i * 10;
      for (let k = 0; k < 10; k++) {
        const m = MOVES2[k];
        const b = BASIC[MOVE2_FACE[k]];
        const pow = m % 3;
        for (let p = 0; p <= pow; p++) edgeMultInPlace(ep, eo, b);
        T.epermMove2[dst + k] = get8Perm(ep);
        for (let p = 0; p < 3 - pow; p++) edgeMultInPlace(ep, eo, b);
      }
    }
  }
  T.slicePermMove2 = new Uint8Array(N_SLICE2 * 10);
  for (let i = 0; i < N_SLICE2; i++) {
    const src = i * 18;
    const dst = i * 10;
    for (let k = 0; k < 10; k++) T.slicePermMove2[dst + k] = T.frtobrMove[src + MOVES2[k]];
  }

  const H8 = [0, 1, 4, 5, 8, 9, 12, 13];
  const twSym = buildSymClass('twist', true, N_TWIST);
  T.twistConj = twSym.conj;
  T.twistToSym = twSym.toSym;
  T.twistRep = twSym.rep;
  T.twistSelfSym = twSym.selfSym;
  T.nTwistSym = twSym.nSym;

  const twSym8 = buildSymClassSubset('twist', true, N_TWIST, H8);
  T.twistToSym8 = twSym8.toSym;
  T.twistRep8 = twSym8.rep;
  T.twistSelfSym8 = twSym8.selfSym;
  T.nTwistSym8 = twSym8.nSym;

  const cpSym = buildSymClass('cperm', true, N_PERM);
  T.cpermConj = cpSym.conj;
  T.cpermToSym = cpSym.toSym;
  T.cpermRep = cpSym.rep;
  T.cpermSelfSym = cpSym.selfSym;
  T.nCpermSym = cpSym.nSym;

  const epSym = buildSymClass('eperm', false, N_PERM);
  T.epermConj = epSym.conj;
  T.epermToSym = epSym.toSym;
  T.epermRep = epSym.rep;
  T.epermSelfSym = epSym.selfSym;
  T.nEpermSym = epSym.nSym;

  T.flipConj8 = buildFlipConj8(H8);
  buildSliceConjTables();

  T.twistFlipPrun = buildSymPruningTable(
    T.nTwistSym8, N_FLIP, T.twistRep8, T.twistSelfSym8, T.twistToSym8,
    T.twistMove, T.flipMove, T.flipConj8, 18, 18, 18, 6
  );
  T.twistSlicePrun = buildSymPruningTable(
    T.nTwistSym, N_SLICE, T.twistRep, T.twistSelfSym, T.twistToSym,
    T.twistMove, T.sliceMove, T.sliceConj, 18, 18, 18, 5
  );
  T.sliceFlipPrun = buildSliceFlipPrun();

  T.cpermSlicePrun = buildSymPruningTable(
    T.nCpermSym, N_SLICE2, T.cpermRep, T.cpermSelfSym, T.cpermToSym,
    T.cpermMove2, T.slicePermMove2, T.slicePermConj, 10, 10, 10, 7
  );
  T.epermSlicePrun = buildSymPruningTable(
    T.nEpermSym, N_SLICE2, T.epermRep, T.epermSelfSym, T.epermToSym,
    T.epermMove2, T.slicePermMove2, T.slicePermConj, 10, 10, 10, 7
  );
  T.cornerPrun = buildSymPruningTable(
    T.nCpermSym, N_TWIST, T.cpermRep, T.cpermSelfSym, T.cpermToSym,
    T.cpermMove, T.twistMove, T.twistConj, 18, 18, 18, 7
  );

  T.ready = true;
}

// ---------------------------------------------------------------- iterative lossless-resumable search

/** Re-populates an existing SearchState from `cube` with zero allocations. */
export function resetSearchState(state, cube) {
  const frtobr0 = COORD.FRtoBR.get(cube);
  state.twist0 = COORD.twist.get(cube);
  state.flip0 = COORD.flip.get(cube);
  state.slice0 = (frtobr0 / 24) | 0;
  state.cperm0 = COORD.cperm.get(cube);
  state.frtobr0 = frtobr0;
  state.uEdges0 = COORD.URtoDB.get(cube);
  state.dEdges0 = COORD.DFtoDB.get(cube);
  state.frtobrStack[0] = frtobr0;
  state.uEdgesStack[0] = state.uEdges0;
  state.dEdgesStack[0] = state.dEdges0;
  state.valid1 = 0;
  state.activeD1 = -1;
  state.depth = 0;
  state.doneDepth = false;
  state.inPhase2 = false;
  state.p2D2 = 0;
  state.p2Depth = 0;
  return state;
}

/** O(1) Phase-1 and exact 8-corner lower bounds for `state`. */
export function rootLowerBounds(state) {
  const tSym = T.twistToSym[state.twist0];
  const tSym8 = T.twistToSym8[state.twist0];
  const d1Root = Math.max(
    T.twistFlipPrun[(tSym8 >>> 4) * N_FLIP + T.flipConj8[state.flip0 * 16 + (tSym8 & 15)]],
    T.twistSlicePrun[(tSym >>> 4) * N_SLICE + T.sliceConj[state.slice0 * 16 + (tSym & 15)]],
    T.sliceFlipPrun[state.slice0 * N_FLIP + state.flip0]
  );
  const cSym = T.cpermToSym[state.cperm0];
  const cornerRoot = T.cornerPrun[(cSym >>> 4) * N_TWIST + T.twistConj[state.twist0 * 16 + (cSym & 15)]];
  return { d1Root, cornerRoot };
}

export function createSearchState(cube) {
  initTables();
  const state = {
    twist0: 0,
    flip0: 0,
    slice0: 0,
    cperm0: 0,
    frtobr0: 0,
    uEdges0: 0,
    dEdges0: 0,

    path: new Int8Array(64),
    stTwist: new Int32Array(32),
    stFlip: new Int32Array(32),
    stSlice: new Int32Array(32),
    stCperm: new Int32Array(32),
    stLast: new Int8Array(32),
    stNextIdx: new Int8Array(32),

    frtobrStack: new Int32Array(32),
    uEdgesStack: new Int32Array(32),
    dEdgesStack: new Int32Array(32),
    valid1: 0,

    activeD1: -1,
    depth: 0,
    doneDepth: false,

    inPhase2: false,
    p2D2: 0,
    p2Depth: 0,
    p2RootLast: 6,
    p2Cp: new Int32Array(28),
    p2Ep: new Int32Array(28),
    p2Sp: new Uint8Array(28),
    p2Last: new Int8Array(28),
    p2NextIdx: new Int8Array(28),
  };
  return resetSearchState(state, cube);
}

/**
 * Advances Phase-1 depth `d1` on `state` up to `nodeLimit` nodes, sharing `sharedBest = { len, moves }`.
 * Fully iterative in BOTH Phase 1 and Phase 2: pauses and resumes losslessly at any node limit.
 * Returns `{ nodesUsed, finished }` where `finished` is true iff depth `d1` is complete (or pruned by `sharedBest.len`).
 */
export function searchDepth(state, d1, sharedBest, nodeLimit = Infinity, maxD2 = 11) {
  initTables();
  if (d1 >= sharedBest.len) {
    state.inPhase2 = false;
    state.doneDepth = true;
    return { nodesUsed: 0, finished: true };
  }
  const p2MaxLenCap = d1 <= 6 ? 99 : d1 === 7 ? Math.max(maxD2, 12) : maxD2;

  const twistMove = T.twistMove;
  const flipMove = T.flipMove;
  const sliceMove = T.sliceMove;
  const cpermMove = T.cpermMove;
  const frtobrMove = T.frtobrMove;
  const uEdgesMove = T.uEdgesMove;
  const dEdgesMove = T.dEdgesMove;

  const cpermMove2 = T.cpermMove2;
  const epermMove2 = T.epermMove2;
  const slicePermMove2 = T.slicePermMove2;

  const twistToSym = T.twistToSym;
  const twistToSym8 = T.twistToSym8;
  const flipConj8 = T.flipConj8;
  const sliceConj = T.sliceConj;
  const cpermToSym = T.cpermToSym;
  const epermToSym = T.epermToSym;
  const twistConj = T.twistConj;
  const slicePermConj = T.slicePermConj;

  const twistFlipPrun = T.twistFlipPrun;
  const twistSlicePrun = T.twistSlicePrun;
  const sliceFlipPrun = T.sliceFlipPrun;
  const cornerPrun = T.cornerPrun;
  const cpermSlicePrun = T.cpermSlicePrun;
  const epermSlicePrun = T.epermSlicePrun;

  const path = state.path;
  const stTwist = state.stTwist;
  const stFlip = state.stFlip;
  const stSlice = state.stSlice;
  const stCperm = state.stCperm;
  const stLast = state.stLast;
  const stNextIdx = state.stNextIdx;
  const frtobrStack = state.frtobrStack;
  const uEdgesStack = state.uEdgesStack;
  const dEdgesStack = state.dEdgesStack;

  const p2Cp = state.p2Cp;
  const p2Ep = state.p2Ep;
  const p2Sp = state.p2Sp;
  const p2Last = state.p2Last;
  const p2NextIdx = state.p2NextIdx;

  if (state.activeD1 !== d1) {
    state.activeD1 = d1;
    state.depth = 0;
    state.doneDepth = false;
    state.inPhase2 = false;
    state.valid1 = 0;
    stTwist[0] = state.twist0;
    stFlip[0] = state.flip0;
    stSlice[0] = state.slice0;
    stCperm[0] = state.cperm0;
    stLast[0] = 6;
    stNextIdx[0] = 0;

    const tSym = twistToSym[state.twist0];
    const tSym8 = twistToSym8[state.twist0];
    const d1Root = Math.max(
      twistFlipPrun[(tSym8 >>> 4) * N_FLIP + flipConj8[state.flip0 * 16 + (tSym8 & 15)]],
      twistSlicePrun[(tSym >>> 4) * N_SLICE + sliceConj[state.slice0 * 16 + (tSym & 15)]],
      sliceFlipPrun[state.slice0 * N_FLIP + state.flip0]
    );
    if (d1Root > d1 || (d1 === 1 && d1Root === 0)) {
      state.doneDepth = true;
      return { nodesUsed: 1, finished: true };
    }
  } else if (state.doneDepth) {
    return { nodesUsed: 0, finished: true };
  }

  let spent = 0;
  let stop = false;
  let depth = state.depth;

  while (d1 < sharedBest.len) {
    const p2LenLimit = Math.min(sharedBest.len, d1 + p2MaxLenCap + 1);
    if (depth === d1) {
      if (!state.inPhase2) {
        let fr = frtobrStack[state.valid1];
        for (let i = state.valid1; i < d1; i++) {
          fr = frtobrMove[fr * 18 + path[i]];
          frtobrStack[i + 1] = fr;
        }
        const cp = stCperm[d1];
        const cSym = cpermToSym[cp];
        const d2c = cpermSlicePrun[(cSym >>> 4) * N_SLICE2 + slicePermConj[fr * 16 + (cSym & 15)]];
        if (d1 + d2c >= p2LenLimit) {
          if (depth === 0) {
            state.doneDepth = true;
            break;
          }
          depth--;
          continue;
        }

        let ue = uEdgesStack[state.valid1];
        let de = dEdgesStack[state.valid1];
        for (let i = state.valid1; i < d1; i++) {
          const m = path[i];
          ue = uEdgesMove[ue * 18 + m];
          de = dEdgesMove[de * 18 + m];
          uEdgesStack[i + 1] = ue;
          dEdgesStack[i + 1] = de;
        }
        state.valid1 = d1;

        const ep = mergeUDEdges(ue, de);
        const eSym = epermToSym[ep];
        const d2e = epermSlicePrun[(eSym >>> 4) * N_SLICE2 + slicePermConj[fr * 16 + (eSym & 15)]];
        const d2min = d2c > d2e ? d2c : d2e;
        if (d1 + d2min >= p2LenLimit) {
          if (depth === 0) {
            state.doneDepth = true;
            break;
          }
          depth--;
          continue;
        }

        const last1 = d1 === 0 ? 6 : MOVE_FACE[path[d1 - 1]];
        state.inPhase2 = true;
        state.p2D2 = d2min;
        state.p2Depth = 0;
        state.p2RootLast = last1;
        p2Cp[0] = cp;
        p2Ep[0] = ep;
        p2Sp[0] = fr;
        p2Last[0] = last1;
        p2NextIdx[0] = 0;
      }

      if (state.inPhase2 && d1 + state.p2D2 >= p2LenLimit) {
        state.inPhase2 = false;
      }

      while (state.inPhase2) {
        const curLimit = Math.min(sharedBest.len, d1 + p2MaxLenCap + 1);
        const p2D = state.p2Depth;
        const p2Target = state.p2D2;
        if (p2D === p2Target) {
          if (p2Cp[p2D] === 0 && p2Ep[p2D] === 0 && p2Sp[p2D] === 0) {
            sharedBest.len = d1 + p2Target;
            sharedBest.moves = Array.from(path.subarray(0, d1 + p2Target));
            state.inPhase2 = false;
            break;
          }
          if (p2D === 0) {
            state.p2D2++;
            if (d1 + state.p2D2 >= curLimit) {
              state.inPhase2 = false;
              break;
            }
            p2Last[0] = state.p2RootLast;
            p2NextIdx[0] = 0;
            continue;
          }
          state.p2Depth = p2D - 1;
          continue;
        }

        const next2 = NEXT2[p2Last[p2D]];
        const k2 = p2NextIdx[p2D];
        if (k2 >= next2.length) {
          if (p2D === 0) {
            state.p2D2++;
            if (d1 + state.p2D2 >= curLimit) {
              state.inPhase2 = false;
              break;
            }
            p2Last[0] = state.p2RootLast;
            p2NextIdx[0] = 0;
            state.p2Depth = 0;
            continue;
          }
          state.p2Depth = p2D - 1;
          continue;
        }
        p2NextIdx[p2D] = k2 + 1;

        if (++spent > nodeLimit) {
          p2NextIdx[p2D] = k2;
          stop = true;
          break;
        }

        const mk = next2[k2];
        const togo2 = p2Target - p2D - 1;
        const ncp = cpermMove2[p2Cp[p2D] * 10 + mk];
        const nsp = slicePermMove2[p2Sp[p2D] * 10 + mk];
        const cSym = cpermToSym[ncp];
        if (cpermSlicePrun[(cSym >>> 4) * N_SLICE2 + slicePermConj[nsp * 16 + (cSym & 15)]] > togo2) continue;

        const nep = epermMove2[p2Ep[p2D] * 10 + mk];
        const eSym = epermToSym[nep];
        if (epermSlicePrun[(eSym >>> 4) * N_SLICE2 + slicePermConj[nsp * 16 + (eSym & 15)]] > togo2) continue;

        path[d1 + p2D] = MOVES2[mk];
        const nd2 = p2D + 1;
        p2Cp[nd2] = ncp;
        p2Ep[nd2] = nep;
        p2Sp[nd2] = nsp;
        p2Last[nd2] = MOVE2_FACE[mk];
        p2NextIdx[nd2] = 0;
        state.p2Depth = nd2;
      }

      if (stop) break;
      if (depth === 0) {
        state.doneDepth = true;
        break;
      }
      depth--;
      continue;
    }

    const next = NEXT1[stLast[depth]];
    const k = stNextIdx[depth];
    if (k >= next.length) {
      if (depth === 0) {
        state.doneDepth = true;
        break;
      }
      depth--;
      continue;
    }
    stNextIdx[depth] = k + 1;

    if (++spent > nodeLimit) {
      stNextIdx[depth] = k;
      stop = true;
      break;
    }

    const m = next[k];
    const togoChild = d1 - depth - 1;
    const remTotal = sharedBest.len - 1 - (depth + 1);
    if (remTotal < 0) continue;

    if (togoChild === 0 && IN_MOVES2[m]) continue;

    const nt = twistMove[stTwist[depth] * 18 + m];
    const nf = flipMove[stFlip[depth] * 18 + m];
    const ns = sliceMove[stSlice[depth] * 18 + m];

    const tSym8 = twistToSym8[nt];
    let d1lb = twistFlipPrun[(tSym8 >>> 4) * N_FLIP + flipConj8[nf * 16 + (tSym8 & 15)]];
    if (d1lb > togoChild) continue;
    const tSym = twistToSym[nt];
    const d1ts = twistSlicePrun[(tSym >>> 4) * N_SLICE + sliceConj[ns * 16 + (tSym & 15)]];
    if (d1ts > togoChild) continue;
    if (d1ts > d1lb) d1lb = d1ts;
    const d1sf = sliceFlipPrun[ns * N_FLIP + nf];
    if (d1sf > togoChild) continue;
    if (d1sf > d1lb) d1lb = d1sf;

    if (togoChild === 1 && d1lb === 0) continue;
    if (togoChild === 0 && d1lb !== 0) continue;

    const nc = cpermMove[stCperm[depth] * 18 + m];
    if (remTotal <= 10) {
      const cSym = cpermToSym[nc];
      if (cornerPrun[(cSym >>> 4) * N_TWIST + twistConj[nt * 16 + (cSym & 15)]] > remTotal) continue;
    }

    path[depth] = m;
    if (depth < state.valid1) state.valid1 = depth;
    const nd = depth + 1;
    stTwist[nd] = nt;
    stFlip[nd] = nf;
    stSlice[nd] = ns;
    stCperm[nd] = nc;
    stLast[nd] = MOVE_FACE[m];
    stNextIdx[nd] = 0;
    depth = nd;
  }

  state.depth = depth;
  if (d1 >= sharedBest.len) {
    state.inPhase2 = false;
    state.doneDepth = true;
  }
  return { nodesUsed: Math.min(spent, nodeLimit), finished: state.doneDepth };
}

/** Searches Phase-1 depths up to `maxD1` with O(1) root lower-bound pruning. Returns nodes used. */
export function searchUpTo(state, maxD1, sharedBest, nodeLimit, maxD2 = 11) {
  const { d1Root, cornerRoot } = rootLowerBounds(state);
  if (d1Root > maxD1 || cornerRoot >= sharedBest.len) return 0;
  let totalSpent = 0;
  const startD1 = d1Root === 0 ? 0 : d1Root;
  for (let d1 = startD1; d1 <= maxD1 && d1 < sharedBest.len && totalSpent < nodeLimit; d1++) {
    if (d1 === 1 && d1Root === 0) continue;
    const r = searchDepth(state, d1, sharedBest, nodeLimit - totalSpent, maxD2);
    totalSpent += r.nodesUsed;
  }
  return totalSpent;
}

/** Convenience wrapper compatible with single-cube solving. */
export function solve(cube, { maxLength = 22, nodes = 10_000_000, first = false, maxD2 = 11 } = {}) {
  initTables();
  const state = createSearchState(cube);
  const sharedBest = { len: maxLength + 1, moves: null };
  let totalSpent = 0;
  for (let d1 = 0; d1 < sharedBest.len && totalSpent < nodes; d1++) {
    const r = searchDepth(state, d1, sharedBest, nodes - totalSpent, first ? 10 : maxD2);
    totalSpent += r.nodesUsed;
    if (first && sharedBest.moves) break;
  }
  return { moves: sharedBest.moves, nodes: totalSpent };
}
