// Rubik's Cube solver for make.fun's rubiks-cube-solver-01: Kociemba's two-phase
// algorithm (cubejs-derived tables and search, see NOTICE) driven harder than the
// house baseline in three ways, all deterministic (node budgets, never the clock):
//   1. every cube is attacked from all three U/D axis orientations and as its own
//      inverse (6 variants), each probed for a first solution, then the promising
//      variants get large single improvement budgets aimed at best-1;
//   2. cubes that stay long get premove sweeps: solve C*m for each of the 18 moves
//      m and prepend m, which changes the two-phase decomposition entirely;
//   3. budgets are spent in a few large calls, because every search restarts its
//      phase-1 sweep from depth 0 -- small chunks would re-pay that cost.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { initTables, solve } from './twophase.mjs';
import { ROTATIONS, rotateFacelets, unmapMoves, inverseCube, invertMoves, computeFaceMap } from './transforms.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
const POOL = 22000000; // stage-1 improvement nodes per cube
const PRE_NODES = 1500000; // premove-sweep nodes per call, cubes at 20+ moves
const PRE_NODES19 = 700000; // premove-sweep nodes per call, cubes at 19 moves

// One representative rotation per U/D axis class (same-axis rotations search identically).
const groups = new Map<string, any[]>();
for (const rot of ROTATIONS) {
  computeFaceMap(rot);
  const pair = [rot.faceMap[0], rot.faceMap[3]].sort().join('-');
  if (!groups.has(pair)) groups.set(pair, []);
  groups.get(pair)!.push(rot);
}
const reps: any[] = [];
for (const g of groups.values()) reps.push(g[0]);

type Variant = { cube: Cube; mapBack: (moves: number[]) => number[] };
function variantsOf(facelets: string): Variant[] {
  const out: Variant[] = [];
  for (const rot of reps) {
    const rc = Cube.fromFacelets(rotateFacelets(facelets, rot));
    if (rc === null) continue;
    out.push({ cube: rc, mapBack: (mv) => unmapMoves(mv, rot) });
    out.push({ cube: inverseCube(rc), mapBack: (mv) => unmapMoves(invertMoves(mv), rot) });
  }
  return out;
}

type Job = { id: string; facelets: string; probed: Variant[]; best: number[] | null };
const SHARES = [0.45, 0.25, 0.15, 0.08, 0.04, 0.03];
function improve(job: Job, pool: number) {
  for (let i = 0; i < job.probed.length && job.best && job.best.length > 14; i++) {
    const share = Math.floor(pool * (SHARES[i] ?? 0.02));
    if (share <= 0) continue;
    const { moves } = solve(job.probed[i].cube, { maxLength: job.best.length - 1, nodes: share, first: false });
    if (moves) {
      const mapped = job.probed[i].mapBack(moves);
      if (mapped.length < job.best.length) job.best = mapped;
    }
  }
}

/** One premove sweep: for each of the 18 moves m, solve C*m and prepend m. Early exit on improvement. */
function premoveSweep(job: Job, nodesPerCall: number): boolean {
  if (!job.best) return false;
  const base = Cube.fromFacelets(job.facelets);
  if (base === null) return false;
  const target = job.best.length - 1;
  for (let pm = 0; pm < 18; pm++) {
    const pre = base.clone().turn(pm);
    for (const v of variantsOf(pre.toFacelets())) {
      const { moves } = solve(v.cube, { maxLength: target - 1, nodes: nodesPerCall, first: false });
      if (moves) {
        const full = [pm, ...v.mapBack(moves)];
        if (full.length === target && base.clone().apply(full).isSolved()) {
          job.best = full;
          return true;
        }
      }
    }
  }
  return false;
}

initTables();
const jobs: Job[] = [];
for (const id of readdirSync(I).sort()) {
  const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
  const job: Job = { id, facelets, probed: [], best: null };
  const scored: { v: Variant; len: number }[] = [];
  for (const v of variantsOf(facelets)) {
    const { moves } = solve(v.cube, { maxLength: 22, first: true });
    if (moves) {
      const mapped = v.mapBack(moves);
      scored.push({ v, len: mapped.length });
      if (!job.best || mapped.length < job.best.length) job.best = mapped;
    }
  }
  scored.sort((a, b) => a.len - b.len);
  job.probed = scored.map((s) => s.v);
  improve(job, POOL);
  jobs.push(job);
}
// Stage 2: premove sweeps for the longest cubes first.
const byLen = jobs.slice().sort((a, b) => (b.best?.length ?? 99) - (a.best?.length ?? 99));
let swept20 = 0;
for (const job of byLen) {
  if (job.best && job.best.length >= 20 && swept20 < 3) { premoveSweep(job, PRE_NODES); swept20++; }
}
let swept19 = 0;
for (const job of byLen) {
  if (job.best && job.best.length === 19 && swept19 < 2) { premoveSweep(job, PRE_NODES19); swept19++; }
}

for (const job of jobs) {
  mkdirSync(join(O, job.id), { recursive: true });
  writeFileSync(join(O, job.id, 'solution.txt'), (job.best ?? []).map(moveName).join(' ') + '\n');
}
