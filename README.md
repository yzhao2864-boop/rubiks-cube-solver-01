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
- **Architecture**: 16-fold $D_{4h}$ + 8-fold $H_8$ symmetry-reduced Kociemba two-phase with an exact 8-corner HTM pruning table (`cornerPrun`, 6.05 MB), full 8-corner/8-edge Phase-2 symmetry tables, lossless iterative Phase-1/Phase-2 resume, and a global deterministic `460M`-node portfolio scheduler over Mid-$G_1$ Offset-$k$ ($k=0..4$ canonical non-$G_1$ prefix/postfix) tiers.
- **Official practice set**: **798,217** (`passed=1`, `10/10`, `22.56 s`, `100.0 MB` RSS; up from `729,553` prior / `564,967` shipped baseline). Run: `MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts` then `MAKEFUN_OUTPUT_DIR=out MAKEFUN_REFERENCE_DIR=practice/reference MAKEFUN_SCORES_DIR=scores node scorer/score.ts`.
- **Dev 5 sets (`101..505`)**: `771,416 / 802,658 / 779,512 / 816,170 / 839,207` (mean **801,793**, up from `751,918`; `mean_m = 17.36`, `20+` moves: `0`).
- **200-cube blind held-out sets (`1001..1020`, generated with `gen-sets.mjs` rules)**: mean **781,402** (up from `723,944`, paired `+57,459 ± 9,851` 95% CI, `mean_m = 17.58`).
- **Stress & hard constraints**: `all18` **827,973** (`21.23 s`), `deep25` **794,175** (`20.61 s`), worst-case local uncontended wall time **22.56 s** (mean `21.37 s`), peak RSS **104.3 MB**, repeat-run byte-identical determinism verified, repo size `< 100 KiB`.

## What has already been tried (don't repeat)
- Multi-variant search (3 U/D axes × cube/inverse), probe + weighted improvement budgets: this is the current design.
- Premove sweeps (solve C*m, prepend m) crack most 20→19 and some 19→18. A second premove round adds only ~+0.17% mean but pushes wall time to 40–59 s — rejected as too risky.
- Micro-optimizing the search hot loop gained only ~+9.5% nodes/s.

## Goal
Beat 729,553 on the practice set AND raise the fresh-set mean above 751,918, with worst-case local wall ≤ 40 s and byte-identical repeat runs. Optimizing only for the practice set is useless: the final set is a fresh random draw.
