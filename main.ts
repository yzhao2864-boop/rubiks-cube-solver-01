// Rubik's Cube solver for make.fun's rubiks-cube-solver-01:
// 16-fold D4h symmetry-reduced Kociemba Two-Phase + exact 8-corner HTM PDB,
// Mid-G1 two-phase search with canonical offsets through six turns
// driven by a global deterministic node-metered portfolio scheduler.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { initTables, createSearchState, joinShortMiddle, searchDepth, searchUpTo } from './twophase.mjs';
import { ROTATIONS, rotateFacelets, unmapMoves, inverseCube, invertMoves, computeFaceMap } from './transforms.mjs';

import { buildPrefixes, buildRightMaps, nearBand, groupSixes, visitNearSixes, loadSix, loadPrefix, unpackPrefix } from './prefixes.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

// Hard global deterministic budget across all 10 cubes (nodes + prefix setup cost).
const TOTAL_NODES = 145_000_000;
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

type Axis6 = {
  maps?: Uint16Array[];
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
  { k: 0, maxD1: 13, nodeCap: 350_000 },
  { k: 1, maxD1: 12, nodeCap: 250_000 },
  { k: 3, maxD1: 10, nodeCap: 60_000 },
  { k: 4, maxD1: 9, nodeCap: 15_000 },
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

// Any verified solution gives the same map for a fixed rotated cube.
function mapsFor(job: Job, ax: Axis6): Uint16Array[] {
  if (!ax.maps) {
    const path = job.best!.map(m => ax.rot.faceMap.indexOf((m / 3) | 0) * 3 + m % 3);
    ax.maps = buildRightMaps(ax.isPost ? invertMoves(path) : path);
  }
  return ax.maps!;
}

function probe(job: Job, ax: Axis6, bank: ReturnType<typeof buildPrefixes>, index: number,
               maxD1: number, budget: number): number {
  loadPrefix(scratchState, bank, index, mapsFor(job, ax));
  const shared = { len: job.best!.length - bank.depth, moves: null as number[] | null };
  const used = searchUpTo(scratchState, maxD1, shared, budget, 11);
  if (shared.moves) acceptCandidate(job, ax, unpackPrefix(bank, index), shared.moves);
  return used;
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

  const bank = banks[tier.k - 1];
  while (batchSpent < BATCH_NODES && globalSpent < TOTAL_NODES && job.best.length > 14) {
    if (job.axIdx >= job.axes.length) {
      job.tierIdx++;
      job.axIdx = 0;
      job.pIdx = 0;
      job.exhausted = job.tierIdx >= TIERS.length;
      break;
    }
    const setup = Math.min(PREFIX_COST, TOTAL_NODES - globalSpent);
    const budget = Math.min(tier.nodeCap, TOTAL_NODES - globalSpent - setup);
    const spent = setup + (budget ? probe(job, job.axes[job.axIdx], bank, job.pIdx, tier.maxD1, budget) : 0);
    batchSpent += spent;
    globalSpent += spent;
    job.nodesSpent += spent;
    if (++job.pIdx === bank.paths.length) {
      job.pIdx = 0;
      job.axIdx++;
    }
  }
}

initTables();
const scratchState = createSearchState(new Cube());
const banks = [1, 2, 3, 4].map(buildPrefixes);

const jobs: Job[] = [];
for (const id of readdirSync(I).sort()) {
  const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
  const base = Cube.fromFacelets(facelets);
  if (base === null) continue;
  const axes: Axis6[] = [];
  for (const rot of reps) {
    const rc = Cube.fromFacelets(rotateFacelets(facelets, rot));
    if (rc === null) continue;
    axes.push({ rot, isPost: false, state0: createSearchState(rc), done0AtD1: false });
    const inv = inverseCube(rc);
    axes.push({ rot, isPost: true, state0: createSearchState(inv), done0AtD1: false });
  }
  jobs.push({
    id,
    base,
    axes,
    shared0: { len: 31, moves: null },
    d1_0: 0,
    var0Cursor: 0,
    best: null,
    tierIdx: 0,
    axIdx: 0,
    pIdx: 0,
    nodesSpent: 0,
    exhausted: false,
  });
}

// Give every unanswered cube a turn before spending the pool on shortening
// answers. Allow up to 12 + 18 moves to get the first verified solution.
while (globalSpent < TOTAL_NODES) {
  let pending = false;
  for (const job of jobs) {
    if (job.best || job.exhausted || globalSpent >= TOTAL_NODES) continue;
    const done = advanceTier0Step(job, 12, 100_000, 18);
    if (done && !job.best) job.exhausted = true;
    if (!job.best && !job.exhausted) pending = true;
  }
  if (!pending) break;
}
for (const job of jobs) {
  while (globalSpent < TOTAL_NODES && job.best && job.best.length > 14 && job.d1_0 <= 10) {
    if (advanceTier0Step(job, 10, 100_000, 11)) break;
  }
  if (job.best && job.best.length <= 14) job.exhausted = true;
}

// Stage 2: allocate shortening work across depths, offsets and cubes.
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

// A shorter solution for the cube represented by any contiguous subword
// replaces that subword, even if the full-cube search never visits this path.
function shortenWindows(job: Job): void {
  if (!job.best || job.best.length <= 14) return;
  const original = job.best;
  let remaining = 1_000_000;
  for (const trim of [2, 3, 4, 1, 5]) {
    for (let start = 0; start <= trim; start++) {
      const end = original.length - trim + start;
      const window = original.slice(start, end);
      const facelets = new Cube().apply(invertMoves(window)).toFacelets();
      for (const rot of reps) {
        const rotated = Cube.fromFacelets(rotateFacelets(facelets, rot))!;
        for (const inverse of [false, true]) {
          const best = { len: job.best.length - trim, moves: null as number[] | null };
          const state = createSearchState(inverse ? inverseCube(rotated) : rotated);
          remaining -= searchUpTo(state, Math.min(12, best.len - 1), best, Math.min(36_000, remaining), 11);
          if (best.moves) {
            const replacement = unmapMoves(inverse ? invertMoves(best.moves) : best.moves, rot);
            const path = simplifyMoves([...original.slice(0, start), ...replacement, ...original.slice(end)]);
            if (path.length < job.best.length && job.base.clone().apply(path).isSolved()) job.best = path;
          }
          if (remaining <= 0 || job.best.length <= 14) return;
        }
      }
    }
  }
}
// Expand previously uncovered prefix/depth pairs after preserving the first
// portfolio's output. Charge every inspected prefix and every DFS node.
const active = jobs.filter(j => j.best && j.best.length > 14);
const totalWeight = active.reduce((sum, j) => sum + Math.max(1, j.best!.length - 15), 0);
for (const job of active) {
  let credit = Math.floor(24_000_000 * Math.max(1, job.best!.length - 15) / totalWeight);
  for (const [k, depth] of [[2, 11], [3, 10]]) {
    const bank = banks[k - 1];
    for (let i = 0; i < bank.paths.length && credit > 0; i++) {
      for (const ax of job.axes) {
        if (credit <= 0 || job.best!.length <= 14) break;
        loadPrefix(scratchState, bank, i, mapsFor(job, ax));
        const best = { len: job.best!.length - k, moves: null as number[] | null };
        const budget = Math.min(15_000, --credit);
        if (!budget) break;
        credit -= searchDepth(scratchState, depth, best, budget, 11).nodesUsed;
        if (best.moves) acceptCandidate(job, ax, unpackPrefix(bank, i), best.moves);
      }
      if (job.best!.length <= 14) break;
    }
  }
}
for (const job of jobs) shortenWindows(job);

function refineLongOffsets(jobs: Job[]): void {
  const sixes = groupSixes();
  const identity = createSearchState(new Cube());
  const fives = buildPrefixes(5);
  // Visit every physical axis before taking a second direction on one.
  // Rotate the direction and the extra frame across cubes deterministically.
  // The cap includes all DFS nodes spent on matching offsets within a frame.
  for (const [index, job] of jobs.entries()) {
    const first = index % 3, flip = index % 2;
    const frames = [0, 1, 2, 3].map(step => {
      const axis = (first + step) % 3;
      const inverse = (flip + step) % 2;
      return job.axes[axis * 2 + inverse];
    });
    for (const ax of frames) {
      if (job.best!.length <= 15) break;
      const map = mapsFor(job, ax);
      let credit = 1_000_000;
      visitNearSixes(sixes, map, (i: number, tw: number, fl: number) => {
        loadSix(scratchState, sixes.paths[i], tw, fl, map, identity);
        const best = { len: job.best!.length - 6, moves: null as number[] | null };
        credit -= 1 + searchUpTo(scratchState, 7, best, Math.min(1500, credit));
        if (best.moves) acceptCandidate(job, ax, unpackPrefix(sixes, i), best.moves);
        return job.best!.length > 15 && credit > 0;
      });
    }

    for (const ax of frames) {
      if (job.best!.length <= 15) break;
      const map = mapsFor(job, ax);
      let credit = 1_000_000;
      for (let i = 0; i < fives.paths.length && credit > 0 && job.best!.length > 15; i++) {
        if (!nearBand(fives, i, map)) continue;
        loadPrefix(scratchState, fives, i, map);
        const best = { len: job.best!.length - 5, moves: null as number[] | null };
        credit -= 1 + searchUpTo(scratchState, 8, best, Math.min(2000, credit));
        if (best.moves) acceptCandidate(job, ax, unpackPrefix(fives, i), best.moves);
      }
    }

    // A rotating stride distributes a fixed sample across move words and
    // frames. Concentrate these deeper joins on answers still at 17+ turns.
    const stride = 17;
    for (const [offset, depth] of [[4, 9], [3, 10], [2, 11]]) {
      const bank = banks[offset - 1];
      for (let frame = 0; frame < frames.length && job.best!.length > 16; frame++) {
        const ax = frames[frame];
        const map = mapsFor(job, ax);
        for (let i = frame % stride; i < bank.paths.length && job.best!.length > 16; i += stride) {
          loadPrefix(scratchState, bank, i, map);
          const best = { len: job.best!.length - offset, moves: null as number[] | null };
          joinShortMiddle(scratchState, depth, best, 10_000);
          if (best.moves) acceptCandidate(job, ax, unpackPrefix(bank, i), best.moves);
        }
      }
    }
  }
}

const remainingJobs = jobs.filter(job => job.best && job.best.length > 15);
if (remainingJobs.length) refineLongOffsets(remainingJobs);

for (const job of jobs) {
  mkdirSync(join(O, job.id), { recursive: true });
  writeFileSync(join(O, job.id, 'solution.txt'), (job.best ?? []).map(moveName).join(' ') + '\n');
}
