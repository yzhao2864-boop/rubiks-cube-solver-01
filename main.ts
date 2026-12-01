// Rubik's Cube solver for make.fun's rubiks-cube-solver-01:
// 16-fold D4h + 8-fold H8 symmetry-reduced Kociemba Two-Phase + exact 8-corner HTM PDB,
// 140.9M-state D4h truncated G1 bands + radius-7 Phase-2 exact reverse table,
// zero-allocation window trimming, and 6-frame metered Mid-G1 + tail-join portfolio.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import {
  T,
  createSearchState,
  initTables,
  joinShortMiddle,
  searchDepth,
  searchUpTo,
  setSearchCoordinates,
} from './twophase.mjs';
import { ROTATIONS, rotateFacelets, unmapMoves, inverseCube, invertMoves, computeFaceMap } from './transforms.mjs';
import {
  buildFrameCache,
  buildPrefixes,
  buildRightMaps,
  groupFives,
  groupSixes,
  loadGroupedPrefix,
  loadPrefix,
  prefixCornerCheck,
  unpackPrefix,
  visitNearGrouped,
} from './prefixes.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

// Deterministic global work budgets (purely node/visit/scan metered; never wall-clock branched).
const TOTAL_NODES = 145_000_000;
const PREFIX_COST = 25;
const BATCH_NODES = 2_000_000;
const WINDOW_BUDGET = 900_000;
const JOIN_POOL = 11_000_000;
const LONG_POOL = 32_000_000;

type RepFrame = {
  rot: any;
  invFaceMap: number[];
};

// 3 U/D axis representatives.
const groups = new Map<string, any[]>();
for (const rot of ROTATIONS) {
  computeFaceMap(rot);
  const pair = [rot.faceMap[0], rot.faceMap[3]].sort().join('-');
  if (!groups.has(pair)) groups.set(pair, []);
  groups.get(pair)!.push(rot);
}
const reps: RepFrame[] = [];
for (const g of groups.values()) {
  const rot = g[0];
  const invFaceMap = new Array<number>(6);
  for (let face = 0; face < 6; face++) invFaceMap[rot.faceMap[face]] = face;
  reps.push({ rot, invFaceMap });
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

type Axis6 = {
  maps?: Uint16Array[];
  frameCache?: ReturnType<typeof buildFrameCache>;
  rot: any;
  invFaceMap: number[];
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
  { k: 1, maxD1: 10, nodeCap: 250_000 },   // Tier 1: k=1 (8)
  { k: 2, maxD1: 9, nodeCap: 60_000 },     // Tier 2: k=2 (108)
  { k: 3, maxD1: 8, nodeCap: 15_000 },     // Tier 3: k=3 (1,440)
  { k: 3, maxD1: 9, nodeCap: 30_000 },     // Tier 4: deep k=3
  { k: 2, maxD1: 10, nodeCap: 120_000 },   // Tier 5: deep k=2
  { k: 0, maxD1: 12, nodeCap: 1_200_000 }, // Tier 6: direct lockstep d1=12
  { k: 1, maxD1: 11, nodeCap: 400_000 },   // Tier 7: deep k=1
  { k: 4, maxD1: 8, nodeCap: 5_000 },      // Tier 8: k=4 (19,224)
  { k: 0, maxD1: 13, nodeCap: 350_000 },   // Tier 9: direct lockstep d1=13
  { k: 1, maxD1: 12, nodeCap: 250_000 },   // Tier 10: deep k=1 d1=12
  { k: 3, maxD1: 10, nodeCap: 60_000 },    // Tier 11: deep k=3 d1=10
  { k: 4, maxD1: 9, nodeCap: 15_000 },     // Tier 12: deep k=4 d1=9
];

type Job = {
  id: string;
  cubeIdx: number;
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
  preStageCLen: number;
};

let globalSpent = 0;

function acceptCandidate(job: Job, ax: Axis6, preMoves: number[], solInInv: number[]): void {
  const fullRot = preMoves.length === 0 ? solInInv : [...preMoves, ...invertMoves(solInInv)];
  const raw = ax.isPost ? invertMoves(fullRot) : fullRot;
  const full = simplifyMoves(unmapMoves(raw, ax.rot));
  if (job.best && full.length >= job.best.length) return;
  if (job.base.clone().apply(full).isSolved()) {
    job.best = full;
    if (job.shared0.len > full.length) job.shared0.len = full.length;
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
    const path = job.best!.map(m => ax.rot.faceMap.indexOf((m / 3) | 0) * 3 + (m % 3));
    ax.maps = buildRightMaps(ax.isPost ? invertMoves(path) : path);
  }
  return ax.maps!;
}

function frameCacheFor(job: Job, ax: Axis6): ReturnType<typeof buildFrameCache> {
  if (!ax.frameCache) {
    ax.frameCache = buildFrameCache(mapsFor(job, ax));
  }
  return ax.frameCache;
}

function orderedFrames(job: Job): Axis6[] {
  const first = job.cubeIdx % 3;
  const flip = job.cubeIdx % 2;
  return [0, 1, 2, 3, 4, 5].map(step => job.axes[((first + step) % 3) * 2 + ((flip + step) % 2)]);
}

function probe(
  job: Job,
  ax: Axis6,
  bank: ReturnType<typeof buildPrefixes>,
  index: number,
  maxD1: number,
  budget: number,
): number {
  const map = mapsFor(job, ax);
  const remTarget = job.best!.length - 1 - bank.depth;
  if (remTarget <= 10 && !prefixCornerCheck(bank, index, map, remTarget)) return 0;
  loadPrefix(scratchState, bank, index, map);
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

// Zero-allocation move-table coordinate loader for a contiguous subword moves[start..end).
function loadWindowState(
  state: any,
  moves: number[],
  start: number,
  end: number,
  invFaceMap: number[],
  inverse: boolean,
): void {
  let tw = 0, fl = 0, cp = 0, fr = 0;
  let ue = identityState.uEdges0, de = identityState.dEdges0;
  const twistMove = T.twistMove, flipMove = T.flipMove, cpermMove = T.cpermMove;
  const frtobrMove = T.frtobrMove, uEdgesMove = T.uEdgesMove, dEdgesMove = T.dEdgesMove;

  if (!inverse) {
    for (let idx = end - 1; idx >= start; idx--) {
      const m = moves[idx];
      const rm = invFaceMap[(m / 3) | 0] * 3 + (2 - (m % 3));
      tw = twistMove[tw * 18 + rm];
      fl = flipMove[fl * 18 + rm];
      cp = cpermMove[cp * 18 + rm];
      fr = frtobrMove[fr * 18 + rm];
      ue = uEdgesMove[ue * 18 + rm];
      de = dEdgesMove[de * 18 + rm];
    }
  } else {
    for (let idx = start; idx < end; idx++) {
      const m = moves[idx];
      const rm = invFaceMap[(m / 3) | 0] * 3 + (m % 3);
      tw = twistMove[tw * 18 + rm];
      fl = flipMove[fl * 18 + rm];
      cp = cpermMove[cp * 18 + rm];
      fr = frtobrMove[fr * 18 + rm];
      ue = uEdgesMove[ue * 18 + rm];
      de = dEdgesMove[de * 18 + rm];
    }
  }
  setSearchCoordinates(state, tw, fl, cp, fr, ue, de);
}

// Replace any contiguous subword with a strictly shorter equivalent via zero-alloc move walks.
function shortenWindows(job: Job, totalBudget: number): void {
  if (!job.best || job.best.length <= 14) return;
  let remaining = totalBudget;
  for (const trim of [2, 3, 4, 1, 5]) {
    let original = job.best;
    if (original.length - trim < 2) continue;
    for (let start = 0; start <= trim; start++) {
      original = job.best;
      const end = original.length - trim + start;
      if (end - start < 2) continue;
      for (const { rot, invFaceMap } of reps) {
        for (const inverse of [false, true]) {
          loadWindowState(scratchState, original, start, end, invFaceMap, inverse);
          const maxLen = job.best.length - (original.length - (end - start));
          if (maxLen <= 1) continue;
          const best = { len: maxLen, moves: null as number[] | null };
          const budget = Math.min(24_000, remaining);
          if (budget <= 0) return;
          remaining -= 1 + searchUpTo(scratchState, Math.min(12, best.len - 1), best, budget, 11);
          if (best.moves) {
            const replacement = unmapMoves(inverse ? invertMoves(best.moves) : best.moves, rot);
            const path = simplifyMoves([...original.slice(0, start), ...replacement, ...original.slice(end)]);
            if (path.length < job.best.length && job.base.clone().apply(path).isSolved()) {
              job.best = path;
              if (job.shared0.len > path.length) job.shared0.len = path.length;
            }
          }
          if (remaining <= 0 || job.best.length <= 14) return;
        }
      }
    }
  }
}

initTables();
const identityState = createSearchState(new Cube());
const scratchState = createSearchState(new Cube());
const banks = [1, 2, 3, 4].map(buildPrefixes);

const jobs: Job[] = [];
for (const id of readdirSync(I).sort()) {
  const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
  const base = Cube.fromFacelets(facelets);
  if (base === null) continue;
  const axes: Axis6[] = [];
  for (const { rot, invFaceMap } of reps) {
    const rc = Cube.fromFacelets(rotateFacelets(facelets, rot));
    if (rc === null) continue;
    axes.push({ rot, invFaceMap, isPost: false, state0: createSearchState(rc), done0AtD1: false });
    const inv = inverseCube(rc);
    axes.push({ rot, invFaceMap, isPost: true, state0: createSearchState(inv), done0AtD1: false });
  }
  jobs.push({
    id,
    cubeIdx: jobs.length,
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
    preStageCLen: 99,
  });
}

// Stage A1: guarantee every cube gets a valid first solution before shortening.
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

// Stage A2: priority-scheduled k=0..4 Mid-G1 portfolio.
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

// Stage B: zero-alloc initial window shortening.
for (const job of jobs) shortenWindows(job, WINDOW_BUDGET);
for (const job of jobs) {
  if (job.best) job.preStageCLen = job.best.length;
}

// Stage C1: Fast all-6-frame joinShortMiddle sweep across (3,10) and 100% of (4,9) (~0.5s/cube).
function runJoinSlice(
  job: Job,
  offset: number,
  depth: number,
  perCap: number,
  stride: number,
  pass: number,
  minLen: number,
  budgetRef: { credit: number },
): void {
  const bank = banks[offset - 1];
  const frames = orderedFrames(job);
  const pathsLen = bank.paths.length;
  for (let f = 0; f < frames.length && budgetRef.credit > 0 && job.best!.length >= minLen; f++) {
    const ax = frames[f];
    const map = mapsFor(job, ax);
    const startIdx = stride === 1 ? 0 : (pass + f) % stride;
    for (let i = startIdx; i < pathsLen && budgetRef.credit > 0 && job.best!.length >= minLen; i += stride) {
      const remTarget = job.best!.length - 1 - offset;
      if (remTarget <= 10 && !prefixCornerCheck(bank, i, map, remTarget)) {
        budgetRef.credit--;
        continue;
      }
      loadPrefix(scratchState, bank, i, map);
      const best = { len: job.best!.length - offset, moves: null as number[] | null };
      const cap = Math.min(perCap, budgetRef.credit);
      budgetRef.credit -= 1 + joinShortMiddle(scratchState, depth, best, cap);
      if (best.moves) acceptCandidate(job, ax, unpackPrefix(bank, i), best.moves);
    }
  }
}

function runJoinPortfolio(targetJobs: Job[]): void {
  if (targetJobs.length === 0) return;
  const budgetRef = { credit: JOIN_POOL };
  const sorted = targetJobs.slice().sort((a, b) => b.best!.length - a.best!.length || a.cubeIdx - b.cubeIdx);

  // Pass 1: 17+ move cubes first across all 6 frames (never starved by 16-move cubes).
  for (const job of sorted) {
    if (budgetRef.credit <= 0 || job.best!.length < 17) continue;
    if (job.best!.length >= 18) runJoinSlice(job, 1, 12, 3_000, 1, 0, 18, budgetRef);
    if (budgetRef.credit > 0 && job.best!.length >= 17) runJoinSlice(job, 2, 11, 2_500, 1, 0, 17, budgetRef);
    if (budgetRef.credit > 0 && job.best!.length >= 17) runJoinSlice(job, 3, 10, 3_000, 1, 0, 17, budgetRef);
    if (budgetRef.credit > 0 && job.best!.length >= 17) runJoinSlice(job, 4, 9, 3_000, 1, 0, 17, budgetRef);
  }

  // Pass 2: 16-move cubes with leftover JOIN_POOL budget.
  for (const job of sorted) {
    if (budgetRef.credit <= 0 || job.best!.length !== 16) continue;
    runJoinSlice(job, 2, 11, 2_500, 1, 0, 16, budgetRef);
    if (budgetRef.credit > 0 && job.best!.length === 16) runJoinSlice(job, 3, 10, 2_500, 1, 0, 16, budgetRef);
    if (budgetRef.credit > 0 && job.best!.length === 16) runJoinSlice(job, 4, 9, 2_500, 1, 0, 16, budgetRef);
  }
}

// Stage C2: All-6-frame fairly-distributed (flip, slice)-grouped fives (k=5, d1<=8) and sixes (k=6, d1<=7).
function runGroupedPortfolio(targetJobs: Job[]): void {
  let poolLeft = LONG_POOL;
  if (poolLeft <= 0 || targetJobs.length === 0) return;

  const weightOf = (len: number) => (len >= 18 ? 4 : len === 17 ? 2.5 : 1);

  const active5 = targetJobs.filter(j => j.best!.length > 15).sort((a, b) => b.best!.length - a.best!.length || a.cubeIdx - b.cubeIdx);
  if (active5.length > 0 && poolLeft > 0) {
    const fives = groupFives();
    let remWeight = active5.reduce((s, j) => s + weightOf(j.best!.length), 0);
    let fivesPool = Math.floor(poolLeft * 0.40);
    poolLeft -= fivesPool;

    for (const job of active5) {
      const w = weightOf(job.best!.length);
      const alloc = Math.min(fivesPool, Math.floor((fivesPool * w) / remWeight));
      remWeight -= w;
      if (alloc <= 0 || job.best!.length <= 15) continue;

      let cubeCredit = alloc;
      const frames = orderedFrames(job);
      for (let f = 0; f < frames.length && job.best!.length > 15 && cubeCredit > 0; f++) {
        const ax = frames[f];
        const frameCredit = Math.floor(cubeCredit / (frames.length - f));
        if (frameCredit <= 0) continue;
        const budgetRef = { credit: frameCredit };
        const map = mapsFor(job, ax);
        const cache = frameCacheFor(job, ax);
        visitNearGrouped(fives, map, cache, 3, budgetRef, (i: number, tw: number, mappedFl: number, band: number) => {
          if (job.best!.length <= 15 || budgetRef.credit <= 0) return false;
          if (!loadGroupedPrefix(scratchState, fives.paths[i], 5, tw, mappedFl, map, identityState, job.best!.length - 6)) {
            budgetRef.credit--;
            return budgetRef.credit > 0;
          }
          const best = { len: job.best!.length - 5, moves: null as number[] | null };
          const cap = Math.min(2_000, budgetRef.credit);
          const used = band === 3 && job.best!.length <= 21
            ? joinShortMiddle(scratchState, 8, best, cap)
            : searchUpTo(scratchState, 8, best, cap);
          budgetRef.credit -= 1 + used;
          if (best.moves) acceptCandidate(job, ax, unpackPrefix(fives, i), best.moves);
          return job.best!.length > 15 && budgetRef.credit > 0;
        });
        const spent = frameCredit - Math.max(0, budgetRef.credit);
        cubeCredit -= spent;
        fivesPool -= spent;
      }
    }
    poolLeft += fivesPool;
  }

  const active6 = targetJobs.filter(j => j.best!.length > 15).sort((a, b) => b.best!.length - a.best!.length || a.cubeIdx - b.cubeIdx);
  if (active6.length > 0 && poolLeft > 0) {
    const sixes = groupSixes();
    let remWeight = active6.reduce((s, j) => s + weightOf(j.best!.length), 0);

    for (const job of active6) {
      const w = weightOf(job.best!.length);
      const alloc = Math.min(poolLeft, Math.floor((poolLeft * w) / remWeight));
      remWeight -= w;
      if (alloc <= 0 || job.best!.length <= 15) continue;

      let cubeCredit = alloc;
      const frames = orderedFrames(job);
      for (let f = 0; f < frames.length && job.best!.length > 15 && cubeCredit > 0; f++) {
        const ax = frames[f];
        const frameCredit = Math.floor(cubeCredit / (frames.length - f));
        if (frameCredit <= 0) continue;
        const budgetRef = { credit: frameCredit };
        const map = mapsFor(job, ax);
        const cache = frameCacheFor(job, ax);
        visitNearGrouped(sixes, map, cache, 2, budgetRef, (i: number, tw: number, mappedFl: number, band: number) => {
          if (job.best!.length <= 15 || budgetRef.credit <= 0) return false;
          if (!loadGroupedPrefix(scratchState, sixes.paths[i], 6, tw, mappedFl, map, identityState, job.best!.length - 7)) {
            budgetRef.credit--;
            return budgetRef.credit > 0;
          }
          const best = { len: job.best!.length - 6, moves: null as number[] | null };
          const cap = Math.min(1_500, budgetRef.credit);
          const used = band === 2 && job.best!.length <= 21
            ? joinShortMiddle(scratchState, 7, best, cap)
            : searchUpTo(scratchState, 7, best, cap);
          budgetRef.credit -= 1 + used;
          if (best.moves) acceptCandidate(job, ax, unpackPrefix(sixes, i), best.moves);
          return job.best!.length > 15 && budgetRef.credit > 0;
        });
        const spent = frameCredit - Math.max(0, budgetRef.credit);
        cubeCredit -= spent;
        poolLeft -= spent;
      }
    }
  }
}

const stageCJobs = jobs.filter(job => job.best && job.best.length > 15);
if (stageCJobs.length > 0) {
  runJoinPortfolio(stageCJobs);
  const stillLong = stageCJobs.filter(job => job.best && job.best.length > 15);
  if (stillLong.length > 0) runGroupedPortfolio(stillLong);
}

// Stage D: Final window polish on cubes improved in Stage C.
for (const job of jobs) {
  if (job.best && job.best.length > 14 && job.best.length < job.preStageCLen) {
    shortenWindows(job, WINDOW_BUDGET);
  }
}

for (const job of jobs) {
  mkdirSync(join(O, job.id), { recursive: true });
  writeFileSync(join(O, job.id, 'solution.txt'), (job.best ?? []).map(moveName).join(' ') + '\n');
}
