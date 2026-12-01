// Rubik's Cube solver for make.fun's rubiks-cube-solver-01:
// 16-fold D4h symmetry-reduced Kociemba Two-Phase + exact 8-corner HTM PDB,
// Mid-G1 Offset-k Two-Phase (k=0..4 canonical non-G1 prefix/postfix sweeps)
// driven by a global deterministic node-metered portfolio scheduler.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { initTables, createSearchState, resetSearchState, rootLowerBounds, searchDepth, searchUpTo } from './twophase.mjs';
import { ROTATIONS, rotateFacelets, unmapMoves, inverseCube, invertMoves, computeFaceMap } from './transforms.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

// Hard global deterministic budget across all 10 cubes (nodes + prefix setup cost).
const TOTAL_NODES = 460_000_000;
const PREFIX_COST = 25;
const BATCH_NODES = 2_000_000;

// 3 U/D axis representatives.
const groups = new Map<string, any[]>();
for (const rot of ROTATIONS) {
  computeFaceMap(rot);
  const pair = [rot.faceMap[0], rot.faceMap[3]].sort().join('-');
  if (!groups.has(pair)) groups.set(pair, []);
  groups.get(pair)!.push(rot);
}
const reps: any[] = [];
for (const g of groups.values()) reps.push(g[0]);

// Non-G1 quarter turns in canonical U/D frame: R, R', F, F', L, L', B, B'.
const NON_G1 = [3, 5, 6, 8, 12, 14, 15, 17];
const MOVE_CUBES = Array.from({ length: 18 }, (_, m) => new Cube().turn(m));

// Zero-allocation cubie arithmetic & reusable search state for k>=1 probes.
const sc1 = new Cube();
const sc2 = new Cube();
const sc3 = new Cube();
const sc4 = new Cube();
const scInv = new Cube();
let scratchState: any = null;

function mulCubeInto(out: Cube, a: Cube, b: Cube): void {
  const ocp = out.cp, oco = out.co, oep = out.ep, oeo = out.eo;
  const acp = a.cp, aco = a.co, aep = a.ep, aeo = a.eo;
  const bcp = b.cp, bco = b.co, bep = b.ep, beo = b.eo;
  for (let i = 0; i < 8; i++) {
    const f = bcp[i];
    ocp[i] = acp[f];
    oco[i] = (aco[f] + bco[i]) % 3;
  }
  for (let i = 0; i < 12; i++) {
    const f = bep[i];
    oep[i] = aep[f];
    oeo[i] = (aeo[f] + beo[i]) & 1;
  }
}

function invCubeInto(out: Cube, c: Cube): void {
  const ocp = out.cp, oco = out.co, oep = out.ep, oeo = out.eo;
  const ccp = c.cp, cco = c.co, cep = c.ep, ceo = c.eo;
  for (let i = 0; i < 8; i++) {
    const p = ccp[i];
    ocp[p] = i;
    oco[p] = (3 - cco[i]) % 3;
  }
  for (let i = 0; i < 12; i++) {
    const p = cep[i];
    oep[p] = i;
    oeo[p] = ceo[i];
  }
}

function simplifyMoves(moves: number[]): number[] {
  const out = moves.slice();
  let changed = true;
  while (changed) {
    changed = false;
    for (let i = 0; i + 1 < out.length; i++) {
      const f1 = (out[i] / 3) | 0;
      const f2 = (out[i + 1] / 3) | 0;
      if (f1 === f2) {
        const p = ((out[i] % 3) + 1 + (out[i + 1] % 3) + 1) % 4;
        if (p === 0) out.splice(i, 2);
        else out.splice(i, 2, f1 * 3 + (p - 1));
        changed = true;
        break;
      }
      if (i + 2 < out.length && Math.abs(f1 - f2) === 3 && ((out[i + 2] / 3) | 0) === f1) {
        const tmp = out[i + 1];
        out[i + 1] = out[i + 2];
        out[i + 2] = tmp;
        changed = true;
        break;
      }
    }
  }
  return out;
}

// Canonical next-move lists (no same face twice, opposite faces only in U->D, R->L, F->B order).
const CANON_ALL = Array.from({ length: 7 }, (_, last) => {
  const arr: number[] = [];
  for (let m = 0; m < 18; m++) {
    const f = (m / 3) | 0;
    if (last === 6 || (f !== last && f !== last - 3)) arr.push(m);
  }
  return arr;
});
const CANON_NONG1 = Array.from({ length: 7 }, (_, last) =>
  NON_G1.filter((m) => {
    const f = (m / 3) | 0;
    return last === 6 || (f !== last && f !== last - 3);
  })
);

// Build k=1, k=2, k=3 prefix move sequences once.
const P1: number[][] = NON_G1.map((m) => [m]);
const P2: number[][] = [];
for (const m1 of CANON_ALL[6]) {
  for (const m2 of CANON_NONG1[(m1 / 3) | 0]) P2.push([m1, m2]);
}
const P3: number[][] = [];
for (const m1 of CANON_ALL[6]) {
  for (const m2 of CANON_ALL[(m1 / 3) | 0]) {
    for (const m3 of CANON_NONG1[(m2 / 3) | 0]) P3.push([m1, m2, m3]);
  }
}

type Axis6 = {
  cube: Cube;
  rot: any;
  isPost: boolean;
  state0: any;
  done0AtD1: boolean;
};

type TierSpec = {
  k: number; // 0..4
  maxD1: number;
  nodeCap: number;
};

const TIERS: TierSpec[] = [
  { k: 0, maxD1: 11, nodeCap: 350_000 },   // Tier 0: direct lockstep d1=11
  { k: 1, maxD1: 10, nodeCap: 250_000 },   // Tier 1: k=1 (48)
  { k: 2, maxD1: 9, nodeCap: 60_000 },     // Tier 2: k=2 (648)
  { k: 3, maxD1: 8, nodeCap: 15_000 },     // Tier 3: k=3 (8,640)
  { k: 3, maxD1: 9, nodeCap: 30_000 },     // Tier 4: deep k=3
  { k: 2, maxD1: 10, nodeCap: 120_000 },   // Tier 5: deep k=2
  { k: 0, maxD1: 12, nodeCap: 1_200_000 }, // Tier 6: direct lockstep d1=12
  { k: 1, maxD1: 11, nodeCap: 400_000 },   // Tier 7: deep k=1
  { k: 4, maxD1: 8, nodeCap: 5_000 },      // Tier 8: k=4 (~115,200)
];

type Job = {
  id: string;
  base: Cube;
  axes: Axis6[];
  shared0: { len: number; moves: number[] | null };
  d1_0: number;
  var0Cursor: number;
  best: number[] | null;
  tierIdx: number;
  axIdx: number;
  pIdx: number;
  // k=4 streaming cursor
  k4i1: number;
  k4i2: number;
  k4i3: number;
  k4i4: number;
  nodesSpent: number;
  exhausted: boolean;
};

let globalSpent = 0;

function acceptCandidate(job: Job, ax: Axis6, preMoves: number[], solInInv: number[]): void {
  const fullRot = preMoves.length === 0 ? solInInv : [...preMoves, ...invertMoves(solInInv)];
  const raw = ax.isPost ? invertMoves(fullRot) : fullRot;
  const full = simplifyMoves(unmapMoves(raw, ax.rot));
  if (job.base.clone().apply(full).isSolved()) {
    if (!job.best || full.length < job.best.length) {
      job.best = full;
      if (job.shared0.len > full.length) job.shared0.len = full.length;
    }
  }
}

function advanceTier0Step(job: Job, maxD1: number, chunk: number, maxD2: number): boolean {
  if (job.d1_0 > maxD1 || job.d1_0 >= job.shared0.len) return true;
  const nVar = job.axes.length;
  let vIdx = -1;
  for (let off = 0; off < nVar; off++) {
    const idx = (job.var0Cursor + off) % nVar;
    if (!job.axes[idx].done0AtD1) {
      vIdx = idx;
      break;
    }
  }
  if (vIdx === -1) {
    job.d1_0++;
    if (job.d1_0 > maxD1 || job.d1_0 >= job.shared0.len) return true;
    for (let i = 0; i < nVar; i++) job.axes[i].done0AtD1 = false;
    job.var0Cursor = 0;
    vIdx = 0;
  }

  const ax = job.axes[vIdx];
  const budget = Math.min(chunk, TOTAL_NODES - globalSpent);
  if (budget <= 0) return false;
  const prev = job.shared0.moves;
  const { nodesUsed, finished } = searchDepth(ax.state0, job.d1_0, job.shared0, budget, maxD2);
  globalSpent += nodesUsed;
  job.nodesSpent += nodesUsed;

  if (job.shared0.moves !== prev && job.shared0.moves !== null) {
    acceptCandidate(job, ax, [], job.shared0.moves);
  }

  if (finished) ax.done0AtD1 = true;
  job.var0Cursor = (vIdx + 1) % nVar;

  if (job.axes.every((x) => x.done0AtD1)) {
    job.d1_0++;
    for (let i = 0; i < nVar; i++) job.axes[i].done0AtD1 = false;
    job.var0Cursor = 0;
  }
  return job.d1_0 > maxD1 || job.d1_0 >= job.shared0.len;
}

function probePrefix(job: Job, ax: Axis6, preMoves: number[], targetCube: Cube, maxD1: number, nodeCap: number): void {
  if (!job.best || job.best.length <= 14 || globalSpent >= TOTAL_NODES) return;
  const remTarget = job.best.length - 1 - preMoves.length;
  if (remTarget <= 0) return;

  invCubeInto(scInv, targetCube);
  resetSearchState(scratchState, scInv);
  globalSpent += PREFIX_COST;
  job.nodesSpent += PREFIX_COST;

  const { d1Root, cornerRoot } = rootLowerBounds(scratchState);
  if (d1Root > maxD1 || cornerRoot > remTarget) return;

  const budget = Math.min(nodeCap, TOTAL_NODES - globalSpent);
  if (budget <= 0) return;

  const shared = { len: remTarget + 1, moves: null as number[] | null };
  const used = searchUpTo(scratchState, maxD1, shared, budget, 11);
  globalSpent += used;
  job.nodesSpent += used;

  if (shared.moves !== null) {
    acceptCandidate(job, ax, preMoves, shared.moves);
  }
}

function advanceTierBatch(job: Job): void {
  if (job.exhausted || !job.best || job.best.length <= 14 || globalSpent >= TOTAL_NODES) return;
  if (job.tierIdx >= TIERS.length) {
    job.exhausted = true;
    return;
  }

  const tier = TIERS[job.tierIdx];
  let batchSpent = 0;

  if (tier.k === 0) {
    while (batchSpent < BATCH_NODES && globalSpent < TOTAL_NODES && job.best.length > 14) {
      const before = job.nodesSpent;
      const done = advanceTier0Step(job, tier.maxD1, tier.nodeCap, 11);
      batchSpent += job.nodesSpent - before;
      if (done) {
        job.tierIdx++;
        job.axIdx = 0;
        job.pIdx = 0;
        break;
      }
    }
    return;
  }

  if (tier.k === 1 || tier.k === 2 || tier.k === 3) {
    const list = tier.k === 1 ? P1 : tier.k === 2 ? P2 : P3;
    while (batchSpent < BATCH_NODES && globalSpent < TOTAL_NODES && job.best.length > 14) {
      if (job.axIdx >= job.axes.length) {
        job.tierIdx++;
        job.axIdx = 0;
        job.pIdx = 0;
        break;
      }
      const ax = job.axes[job.axIdx];
      const pm = list[job.pIdx];
      let target: Cube;
      if (tier.k === 1) {
        mulCubeInto(sc1, ax.cube, MOVE_CUBES[pm[0]]);
        target = sc1;
      } else if (tier.k === 2) {
        mulCubeInto(sc1, ax.cube, MOVE_CUBES[pm[0]]);
        mulCubeInto(sc2, sc1, MOVE_CUBES[pm[1]]);
        target = sc2;
      } else {
        mulCubeInto(sc1, ax.cube, MOVE_CUBES[pm[0]]);
        mulCubeInto(sc2, sc1, MOVE_CUBES[pm[1]]);
        mulCubeInto(sc3, sc2, MOVE_CUBES[pm[2]]);
        target = sc3;
      }
      const before = job.nodesSpent;
      probePrefix(job, ax, pm, target, tier.maxD1, tier.nodeCap);
      batchSpent += job.nodesSpent - before;

      job.pIdx++;
      if (job.pIdx >= list.length) {
        job.pIdx = 0;
        job.axIdx++;
      }
    }
    return;
  }

  // tier.k === 4: stream 4-move prefixes with incremental cubie multiplication
  const l1 = CANON_ALL[6];
  while (batchSpent < BATCH_NODES && globalSpent < TOTAL_NODES && job.best.length > 14) {
    if (job.axIdx >= job.axes.length) {
      job.tierIdx++;
      job.exhausted = true;
      break;
    }
    const ax = job.axes[job.axIdx];
    const m1 = l1[job.k4i1];
    const l2 = CANON_ALL[(m1 / 3) | 0];
    const m2 = l2[job.k4i2];
    const l3 = CANON_ALL[(m2 / 3) | 0];
    const m3 = l3[job.k4i3];
    const l4 = CANON_NONG1[(m3 / 3) | 0];
    const m4 = l4[job.k4i4];

    mulCubeInto(sc1, ax.cube, MOVE_CUBES[m1]);
    mulCubeInto(sc2, sc1, MOVE_CUBES[m2]);
    mulCubeInto(sc3, sc2, MOVE_CUBES[m3]);
    mulCubeInto(sc4, sc3, MOVE_CUBES[m4]);

    const before = job.nodesSpent;
    probePrefix(job, ax, [m1, m2, m3, m4], sc4, tier.maxD1, tier.nodeCap);
    batchSpent += job.nodesSpent - before;

    job.k4i4++;
    if (job.k4i4 >= l4.length) {
      job.k4i4 = 0;
      job.k4i3++;
      if (job.k4i3 >= l3.length) {
        job.k4i3 = 0;
        job.k4i2++;
        if (job.k4i2 >= l2.length) {
          job.k4i2 = 0;
          job.k4i1++;
          if (job.k4i1 >= l1.length) {
            job.k4i1 = 0;
            job.axIdx++;
          }
        }
      }
    }
  }
}

initTables();
scratchState = createSearchState(new Cube());

const jobs: Job[] = [];
for (const id of readdirSync(I).sort()) {
  const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
  const base = Cube.fromFacelets(facelets);
  if (base === null) continue;
  const axes: Axis6[] = [];
  for (const rot of reps) {
    const rc = Cube.fromFacelets(rotateFacelets(facelets, rot));
    if (rc === null) continue;
    axes.push({ cube: rc, rot, isPost: false, state0: createSearchState(rc), done0AtD1: false });
    const inv = inverseCube(rc);
    axes.push({ cube: inv, rot, isPost: true, state0: createSearchState(inv), done0AtD1: false });
  }
  jobs.push({
    id,
    base,
    axes,
    shared0: { len: 26, moves: null },
    d1_0: 0,
    var0Cursor: 0,
    best: null,
    tierIdx: 0,
    axIdx: 0,
    pIdx: 0,
    k4i1: 0,
    k4i2: 0,
    k4i3: 0,
    k4i4: 0,
    nodesSpent: 0,
    exhausted: false,
  });
}

// Stage 1: fast k=0 lockstep init up to d1=10 (or until solved with fallback maxD2=14).
for (const job of jobs) {
  while (globalSpent < TOTAL_NODES && (!job.best || job.d1_0 <= 10)) {
    const maxD2 = !job.best ? (job.d1_0 >= 11 ? 14 : 10) : 11;
    const done = advanceTier0Step(job, 12, 100_000, maxD2);
    if (done || (job.best && job.best.length <= 14)) break;
  }
  if (job.best && job.best.length <= 14) job.exhausted = true;
}

// Stage 2: dynamic global portfolio scheduler across Tiers 0..7.
function priorityOf(job: Job): number {
  if (job.exhausted || job.tierIdx >= TIERS.length || !job.best || job.best.length <= 14) return -1e9;
  const len = job.best.length;
  const lenWeight =
    len >= 20 ? 80 :
    len === 19 ? 62 :
    len === 18 ? 45 :
    len === 17 ? 30 :
    len === 16 ? 16 : 2;
  return lenWeight - job.tierIdx * 10 - job.nodesSpent / 15_000_000;
}

while (globalSpent < TOTAL_NODES) {
  let bestJob: Job | null = null;
  let bestPri = -1e8;
  for (const job of jobs) {
    const p = priorityOf(job);
    if (p > bestPri) {
      bestPri = p;
      bestJob = job;
    }
  }
  if (!bestJob) break;
  advanceTierBatch(bestJob);
}

for (const job of jobs) {
  mkdirSync(join(O, job.id), { recursive: true });
  writeFileSync(join(O, job.id, 'solution.txt'), (job.best ?? []).map(moveName).join(' ') + '\n');
}
