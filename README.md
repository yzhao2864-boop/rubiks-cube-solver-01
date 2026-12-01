# Rubik's Cube solver (make.fun rubiks-cube-solver-01) — optimization brief

Entry point: `main.ts` (run by Node 22 as `node main.ts`, reads MAKEFUN_INPUT_DIR, writes MAKEFUN_OUTPUT_DIR).
Supporting modules: `cube.mjs`, `twophase.mjs` (Kociemba two-phase, cubejs-derived, MIT — see NOTICE), `transforms.mjs`.

## Scoring (per set of 10 cubes)
Each cube is a random 16–18 move scramble (never shown). par = scramble length − 2.
Solved in m half-turn moves: 200 + 800 × min(1, par/m)^2 points. Set score = 1000 × mean(points/1000)... i.e. total = 1000 × mean of per-cube points where per-cube max is 1000. Unsolved/invalid = 0.

## Hard constraints
- 60 s wall clock total for all 10 cubes, 1 CPU, 512 MB, Node 22, no network, nothing installed.
- The program is run TWICE and outputs must match byte-for-byte: fully deterministic. Budget search by NODE COUNT, never by wall clock.
- Source only (JS/TS), repo ≤ 1 MiB. No WASM/compressed payloads.

## Current verified results (this exact code)
- Official practice set: 729,553 (baseline two-phase as shipped: 564,967). Run: `MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts` then `MAKEFUN_OUTPUT_DIR=out MAKEFUN_REFERENCE_DIR=practice/reference MAKEFUN_SCORES_DIR=scores node scorer/score.ts`.
- Five self-generated fresh sets (same generator rules, `node gen-sets.mjs <seed>`): 747,907 / 764,836 / 750,056 / 748,040 / 748,749 (mean 751,918). Score a set with `node score-set.mjs <seed> <outdir>` (needs `sets/<seed>` present; seeds 101/202/303/404/505 included).
- Local wall time per set: 22–30 s. Keep worst case ≤ 40 s locally: the grader CPU speed is unknown and a timeout scores 0.

## What has already been tried (don't repeat)
- Multi-variant search (3 U/D axes × cube/inverse), probe + weighted improvement budgets: this is the current design.
- Premove sweeps (solve C*m, prepend m) crack most 20→19 and some 19→18. A second premove round adds only ~+0.17% mean but pushes wall time to 40–59 s — rejected as too risky.
- Micro-optimizing the search hot loop gained only ~+9.5% nodes/s.

## Goal
Beat 729,553 on the practice set AND raise the fresh-set mean above 751,918, with worst-case local wall ≤ 40 s and byte-identical repeat runs. Optimizing only for the practice set is useless: the final set is a fresh random draw.
