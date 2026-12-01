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

// Index exact-length suffixes that enter G1. A move acts on the three
// phase-one coordinates independently of the permutation inside G1.
// Walking backwards from (0,0,0) therefore identifies every starting coset
// from which that suffix works. Distinct suffixes can yield different phase-two
// permutations, so keep all of them, even when their starting cosets coincide.
const TAIL_DEPTH = 6;
const TAIL_HASH_BITS = 22;
const phase1Key = (twist, flip, slice) => (twist * N_FLIP + flip) * N_SLICE + slice;
const tailBucket = key => (Math.imul(key ^ (key >>> 16), 0x9e3779b1) >>> (32 - TAIL_HASH_BITS));

function buildG1Tails() {
  // Reverse traversal uses the reverse of NEXT1's opposite-face ordering.
  const choices = Array.from({ length: 7 }, (_, nextFace) =>
    Array.from({ length: 18 }, (_, m) => m).filter(m => nextFace === 6
      ? !IN_MOVES2[m] : MOVE_FACE[m] !== nextFace && MOVE_FACE[m] !== nextFace + 3));
  let counts = Array(7).fill(1);
  for (let i = 0; i < TAIL_DEPTH; i++) {
    counts = choices.map(moves => moves.reduce((n, m) => n + counts[MOVE_FACE[m]], 0));
  }
  const head = new Uint32Array(1 << TAIL_HASH_BITS);
  const key = new Uint32Array(counts[6] + 1);
  const path = new Uint32Array(key.length);
  const next = new Uint32Array(key.length);
  let count = 0; // index 0 terminates a chain
  function walk(depth, nextFace, tw, fl, sl, packed) {
    if (depth === TAIL_DEPTH) {
      const i = ++count;
      key[i] = phase1Key(tw, fl, sl);
      path[i] = packed;
      const bucket = tailBucket(key[i]);
      next[i] = head[bucket];
      head[bucket] = i;
      return;
    }
    for (const m of choices[nextFace]) {
      const inv = MOVE_FACE[m] * 3 + 2 - m % 3;
      walk(depth + 1, MOVE_FACE[m], T.twistMove[tw * 18 + inv],
        T.flipMove[fl * 18 + inv], T.sliceMove[sl * 18 + inv], (packed << 5) | m);
    }
  }
  walk(0, 6, 0, 0, 0, 0);
  return { head, key, path, next };
}

// A truncated exact BFS on 16-fold D4h (flipSliceSym x twist):
// 64,430 flipSlice sym-classes x 2,187 twists = 140.9M states (33.6 MB at 2 bits).
// Two bits distinguish distances <=6, 7, 8, and >=9.
function buildFlipSliceSym() {
  const N_FS = N_FLIP * N_SLICE;
  const cnk = Array.from({ length: 13 }, () => new Int32Array(5));
  for (let n = 0; n <= 12; n++) {
    cnk[n][0] = 1;
    for (let k = 1; k <= 4; k++) cnk[n][k] = k > n ? 0 : cnk[n - 1][k - 1] + cnk[n - 1][k];
  }
  const scEp = new Int8Array(12), scEo = new Int8Array(12);
  const tEp = new Int8Array(12), tEo = new Int8Array(12);
  const rEp = new Int8Array(12), rEo = new Int8Array(12);
  const symEp = T.symCube.map((c) => Int8Array.from(c.ep));
  const symEo = T.symCube.map((c) => Int8Array.from(c.eo));
  const symInv = T.symInv;

  function setFS(fl, sl) {
    let a = sl, x = 3, p = 0;
    for (let j = 0; j <= 11; j++) {
      const c = cnk[11 - j][x + 1];
      if (a >= c) { scEp[j] = 8 + (3 - x); a -= c; x--; }
      else scEp[j] = p++;
    }
    let par = 0, f = fl;
    for (let i = 10; i >= 0; i--) { const o = f & 1; f >>>= 1; scEo[i] = o; par ^= o; }
    scEo[11] = par;
  }
  function getFS(ep, eo) {
    let a = 0, x = 0;
    for (let j = 11; j >= 0; j--) if (ep[j] >= 8) { a += cnk[11 - j][x + 1]; x++; }
    let fl = 0;
    for (let i = 0; i <= 10; i++) fl = (fl << 1) | eo[i];
    return fl * N_SLICE + a;
  }

  const fsToSym = new Int32Array(N_FS).fill(-1);
  const fsRep = [];
  const fsSelfSym = [];
  for (let idx = 0; idx < N_FS; idx++) {
    if (fsToSym[idx] !== -1) continue;
    const cls = fsRep.length;
    fsRep.push(idx);
    const fl = (idx / N_SLICE) | 0;
    setFS(fl, idx - fl * N_SLICE);
    let mask = 0;
    for (let s = 0; s < 16; s++) {
      const saep = symEp[s], saeo = symEo[s], sbep = symEp[symInv[s]], sbeo = symEo[symInv[s]];
      for (let i = 0; i < 12; i++) { const f = scEp[i]; tEp[i] = saep[f]; tEo[i] = (saeo[f] + scEo[i]) & 1; }
      for (let i = 0; i < 12; i++) { const f = sbep[i]; rEp[i] = tEp[f]; rEo[i] = (tEo[f] + sbeo[i]) & 1; }
      const j = getFS(rEp, rEo);
      if (j === idx) mask |= 1 << s;
      if (fsToSym[j] === -1) fsToSym[j] = (cls << 4) | symInv[s];
    }
    fsSelfSym.push(mask);
  }
  T.fsToSym = fsToSym;
  return { fsRep: Uint32Array.from(fsRep), fsSelfSym: Uint16Array.from(fsSelfSym) };
}

function buildG1Bands() {
  const { fsRep, fsSelfSym } = buildFlipSliceSym();
  const nFS = fsRep.length;
  const bands = new Uint8Array(Math.ceil((nFS * N_TWIST) / 4));
  bands[0] = 1;
  const flipMove = T.flipMove, sliceMove = T.sliceMove, twistMove = T.twistMove, twistConj = T.twistConj;
  const fsToSym = T.fsToSym;

  const fsNextCls = new Uint16Array(nFS * 18);
  const fsNextSym = new Uint8Array(nFS * 18);
  for (let cls = 0; cls < nFS; cls++) {
    const raw = fsRep[cls], fl = (raw / N_SLICE) | 0, sl = raw - fl * N_SLICE;
    const fOff = fl * 18, sOff = sl * 18, base = cls * 18;
    for (let m = 0; m < 18; m++) {
      const code = fsToSym[flipMove[fOff + m] * N_SLICE + sliceMove[sOff + m]];
      fsNextCls[base + m] = code >>> 4;
      fsNextSym[base + m] = code & 15;
    }
  }

  let frontier = Uint32Array.of(0);
  for (let d = 1; d <= 8; d++) {
    const tag = Math.max(1, d - 5);
    let queue = new Uint32Array(d === 8 ? 0 : frontier.length * 4 + 16);
    let count = 0;
    function mark(idx) {
      const shift = (idx & 3) * 2;
      if ((bands[idx >>> 2] >>> shift) & 3) return false;
      bands[idx >>> 2] |= tag << shift;
      if (d < 8) {
        if (count === queue.length) {
          const grown = new Uint32Array(count * 2);
          grown.set(queue);
          queue = grown;
        }
        queue[count++] = idx;
      }
      return true;
    }
    for (let fi = 0; fi < frontier.length; fi++) {
      const idx = frontier[fi];
      const fsCls = (idx / N_TWIST) | 0, tw = idx - fsCls * N_TWIST;
      const fsOff = fsCls * 18, tOff = tw * 18;
      for (let m = 0; m < 18; m++) {
        const nCls = fsNextCls[fsOff + m], sym = fsNextSym[fsOff + m];
        const nTw = twistConj[twistMove[tOff + m] * 16 + sym];
        if (!mark(nCls * N_TWIST + nTw)) continue;
        let mask = fsSelfSym[nCls] & ~1;
        while (mask) {
          const s = 31 - Math.clz32(mask & -mask);
          mark(nCls * N_TWIST + twistConj[nTw * 16 + s]);
          mask &= mask - 1;
        }
      }
    }
    frontier = queue.subarray(0, count);
  }
  return bands;
}

const BAND_MIN_DISTANCE = [9, 0, 7, 8];

export function g1Band(tw, fl, sl) {
  const code = T.fsToSym[fl * N_SLICE + sl];
  const idx = (code >>> 4) * N_TWIST + T.twistConj[tw * 16 + (code & 15)];
  return (T.g1Bands[idx >>> 2] >>> ((idx & 3) * 2)) & 3;
}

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
  // In G1 the four D-edge positions complement the U-edge positions.
  // Only their order (the low base-24 digit) is needed to recover eperm.
  const cube = new Cube();
  T.mergeUD = new Uint16Array(N_PERM);
  for (let ep = 0; ep < N_PERM; ep++) {
    COORD.eperm.set(cube, ep);
    T.mergeUD[COORD.URtoDB.get(cube) * 24 + COORD.DFtoDB.get(cube) % 24] = ep;
  }
}

function mergeUDEdges(uEdges, dEdges) {
  return T.mergeUD[uEdges * 24 + dEdges % 24];
}

// Full G1 states within seven moves of solved. BFS stores one shortest
// suffix, four bits per move with a leading 1 to preserve zero-valued turns.
const P2_RADIUS = 7;
const P2_HASH_BITS = 21;
function p2Slot(table, cp, ep, sp) {
  const pair = cp * N_PERM + ep + 1;
  const mask = table.pair.length - 1;
  let s = Math.imul(pair ^ (pair >>> 16) ^ Math.imul(sp, 0x85ebca6b), 0x9e3779b1) >>> (32 - P2_HASH_BITS);
  while (table.pair[s] && (table.pair[s] !== pair || table.slice[s] !== sp)) s = (s + 1) & mask;
  return s;
}

function buildP2Tails() {
  const size = 1 << P2_HASH_BITS;
  const table = { pair: new Uint32Array(size), slice: new Uint8Array(size), path: new Uint32Array(size) };
  const queue = new Uint32Array(size);
  const root = p2Slot(table, 0, 0, 0);
  table.pair[root] = table.path[root] = 1;
  queue[0] = root;
  const inverse = MOVES2.map(m => MOVES2.indexOf(MOVE_FACE[m] * 3 + 2 - m % 3));
  let first = 0, end = 1;
  for (let d = 0; d < P2_RADIUS; d++) {
    const layerEnd = end;
    while (first < layerEnd) {
      const slot = queue[first++];
      const pair = table.pair[slot] - 1;
      const cp = (pair / N_PERM) | 0, ep = pair % N_PERM, sp = table.slice[slot];
      for (let k = 0; k < 10; k++) {
        const c = T.cpermMove2[cp * 10 + k], e = T.epermMove2[ep * 10 + k];
        const s = T.slicePermMove2[sp * 10 + k];
        const dst = p2Slot(table, c, e, s);
        if (table.pair[dst]) continue;
        table.pair[dst] = c * N_PERM + e + 1;
        table.slice[dst] = s;
        table.path[dst] = table.path[slot] * 16 + inverse[k];
        queue[end++] = dst;
      }
    }
  }
  return table;
}

function acceptP2Tail(path, depth, packed, limit, best) {
  const len = depth + ((31 - Math.clz32(packed)) >>> 2);
  if (len >= limit) return;
  while (packed > 1) {
    path[depth++] = MOVES2[packed & 15];
    packed >>>= 4;
  }
  best.len = len;
  best.moves = Array.from(path.subarray(0, len));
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

  T.tails = buildG1Tails();
  T.p2Tails = buildP2Tails();
  T.g1Bands = buildG1Bands();
  T.ready = true;
}

// ---------------------------------------------------------------- iterative lossless-resumable search

/** Re-populates an existing SearchState from `cube` with zero allocations. */
export function resetSearchState(state, cube) {
  return setSearchCoordinates(state, COORD.twist.get(cube), COORD.flip.get(cube),
    COORD.cperm.get(cube), COORD.FRtoBR.get(cube), COORD.URtoDB.get(cube), COORD.DFtoDB.get(cube));
}

export function setSearchCoordinates(state, twist, flip, cp, fr, ue, de) {
  state.twist0 = twist;
  state.flip0 = flip;
  state.slice0 = (fr / 24) | 0;
  state.cperm0 = cp;
  state.frtobr0 = fr;
  state.uEdges0 = ue;
  state.dEdges0 = de;
  state.frtobrStack[0] = fr;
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
    BAND_MIN_DISTANCE[g1Band(state.twist0, state.flip0, state.slice0)],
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
    tailCursor: 0,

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
  const fsToSym = T.fsToSym;
  const g1Bands = T.g1Bands;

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
    const fsCode0 = fsToSym[state.flip0 * N_SLICE + state.slice0];
    const g1Idx0 = (fsCode0 >>> 4) * N_TWIST + twistConj[state.twist0 * 16 + (fsCode0 & 15)];
    const d1Root = Math.max(
      BAND_MIN_DISTANCE[(g1Bands[g1Idx0 >>> 2] >>> ((g1Idx0 & 3) * 2)) & 3],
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
  const tailDepth = d1 - TAIL_DEPTH;
  const afterLeaf = tailDepth >= 0 ? tailDepth : d1 - 1;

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
          depth = afterLeaf;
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
        let d2min = Math.max(d2c, d2e);
        if (d2min <= P2_RADIUS && d1 + d2min < p2LenLimit) {
          const packed = T.p2Tails.path[p2Slot(T.p2Tails, cp, ep, fr)];
          if (packed) {
            acceptP2Tail(path, d1, packed, p2LenLimit, sharedBest);
            // No shorter completion exists for this phase-one path.
            if (depth === 0) { state.doneDepth = true; break; }
            depth = afterLeaf;
            continue;
          }
          d2min = P2_RADIUS + 1;
        }
        if (d1 + d2min >= p2LenLimit) {
          if (depth === 0) {
            state.doneDepth = true;
            break;
          }
          depth = afterLeaf;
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
        if (p2D > 0 && p2Target - p2D === P2_RADIUS) {
          const packed = T.p2Tails.path[p2Slot(T.p2Tails, p2Cp[p2D], p2Ep[p2D], p2Sp[p2D])];
          if (packed) {
            acceptP2Tail(path, d1 + p2D, packed, curLimit, sharedBest);
            state.inPhase2 = false;
            break;
          }
          state.p2Depth--;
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
      depth = afterLeaf;
      continue;
    }

    if (depth === tailDepth) {
      const tails = T.tails;
      const key = phase1Key(stTwist[depth], stFlip[depth], stSlice[depth]);
      if (!stNextIdx[depth]) {
        if (++spent > nodeLimit) break;
        state.tailCursor = tails.head[tailBucket(key)];
        stNextIdx[depth] = 1;
      }
      const i = state.tailCursor;
      if (!i) {
        if (depth === 0) { state.doneDepth = true; break; }
        depth--;
        continue;
      }
      if (++spent > nodeLimit) break;
      state.tailCursor = tails.next[i];
      if (tails.key[i] !== key) continue;
      let packed = tails.path[i];
      const first = MOVE_FACE[packed & 31], last = stLast[depth];
      if (last !== 6 && (first === last || first === last - 3)) continue;
      state.valid1 = Math.min(state.valid1, depth);
      let cp = stCperm[depth];
      for (let j = depth; j < d1; j++) {
        const m = packed & 31;
        packed >>>= 5;
        path[j] = m;
        cp = cpermMove[cp * 18 + m];
      }
      stCperm[d1] = cp;
      depth = d1;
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

    if (togoChild >= TAIL_DEPTH && togoChild <= 8) {
      const fsCode = fsToSym[nf * N_SLICE + ns];
      const g1Idx = (fsCode >>> 4) * N_TWIST + twistConj[nt * 16 + (fsCode & 15)];
      const band = (g1Bands[g1Idx >>> 2] >>> ((g1Idx & 3) * 2)) & 3;
      if (!band || band > togoChild - 5) continue;
    } else {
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
    }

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

// Join a short forward walk with every exact six-turn G1 suffix. For these
// offsets the remaining middle word fits in the exact phase-two reverse ball.
// Optimized with cornerPrun pruning in the forward walk and lazy edge/slice updates.
export function joinShortMiddle(state, depth, best, budget) {
  const tails = T.tails, route = state.path;
  const start = depth - TAIL_DEPTH;
  const twistMove = T.twistMove, flipMove = T.flipMove, sliceMove = T.sliceMove, cpermMove = T.cpermMove;
  const frtobrMove = T.frtobrMove, uEdgesMove = T.uEdgesMove, dEdgesMove = T.dEdgesMove;
  const fsToSym = T.fsToSym, twistConj = T.twistConj, g1Bands = T.g1Bands;
  const cpermToSym = T.cpermToSym, cornerPrun = T.cornerPrun;
  const cpermSlicePrun = T.cpermSlicePrun, slicePermConj = T.slicePermConj;
  const p2Tails = T.p2Tails;
  const head = tails.head, keyArr = tails.key, pathArr = tails.path, nextArr = tails.next;
  let visits = 0;

  function walk(level, last, tw, fl, sl, cp) {
    if (++visits > budget || depth >= best.len) return;
    if (level === start) {
      const key = phase1Key(tw, fl, sl);
      let chainHead = head[tailBucket(key)];
      if (!chainHead) return;
      // Compute fr at `start` once only when bucket is non-empty
      let frStart = state.frtobr0;
      for (let j = 0; j < start; j++) frStart = frtobrMove[frStart * 18 + route[j]];
      for (let i = chainHead; i; i = nextArr[i]) {
        if (++visits > budget) return;
        if (keyArr[i] !== key) continue;
        let word = pathArr[i];
        const first = MOVE_FACE[word & 31];
        if (last !== 6 && (first === last || first === last - 3)) continue;
        let c = cp, f = frStart;
        for (let j = level; j < depth; j++) {
          const m = word & 31;
          word >>>= 5;
          route[j] = m;
          c = cpermMove[c * 18 + m];
          f = frtobrMove[f * 18 + m];
        }
        const sym = cpermToSym[c];
        if (depth + cpermSlicePrun[(sym >>> 4) * 24 + slicePermConj[f * 16 + (sym & 15)]] >= best.len) continue;
        let u = state.uEdges0, d = state.dEdges0;
        for (let j = 0; j < depth; j++) {
          const m = route[j];
          u = uEdgesMove[u * 18 + m];
          d = dEdgesMove[d * 18 + m];
        }
        const packed = p2Tails.path[p2Slot(p2Tails, c, mergeUDEdges(u, d), f)];
        if (packed) acceptP2Tail(route, depth, packed, best.len, best);
      }
      return;
    }
    const remaining = depth - level - 1;
    const remTotal = best.len - 1 - (level + 1);
    if (remTotal < 0) return;
    const nextMoves = NEXT1[last];
    for (let idx = 0; idx < nextMoves.length; idx++) {
      const m = nextMoves[idx];
      const t = twistMove[tw * 18 + m], e = flipMove[fl * 18 + m], slice = sliceMove[sl * 18 + m];
      if (remaining <= 8) {
        const fsCode = fsToSym[e * N_SLICE + slice];
        const g1Idx = (fsCode >>> 4) * N_TWIST + twistConj[t * 16 + (fsCode & 15)];
        const band = (g1Bands[g1Idx >>> 2] >>> ((g1Idx & 3) * 2)) & 3;
        if (!band || band > remaining - 5) continue;
      }
      const ncp = cpermMove[cp * 18 + m];
      if (remTotal <= 10) {
        const cs = cpermToSym[ncp];
        if (cornerPrun[(cs >>> 4) * N_TWIST + twistConj[t * 16 + (cs & 15)]] > remTotal) continue;
      }
      route[level] = m;
      walk(level + 1, MOVE_FACE[m], t, e, slice, ncp);
      if (visits >= budget || depth >= best.len) return;
    }
  }
  walk(0, 6, state.twist0, state.flip0, state.slice0, state.cperm0);
  return visits;
}
