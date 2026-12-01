# Rubik's Cube solver (make.fun rubiks-cube-solver-01) — optimization brief

Entry point: `main.ts` (run by Node 22 as `node main.ts`, reads MAKEFUN_INPUT_DIR, writes MAKEFUN_OUTPUT_DIR).
Supporting modules: `cube.mjs`, `twophase.mjs` (Kociemba two-phase, cubejs-derived, MIT — see NOTICE), `transforms.mjs`, `prefixes.mjs`.

## Scoring (per set of 10 cubes)
Each cube is a random 16–18 move scramble (never shown). par = scramble length − 2.
Solved in m half-turn moves: 200 + 800 × min(1, par/m)^2 points (1000 for a solved cube with zero moves). Set score is 1000 times the mean cube points, rounded to the nearest integer, out of 1,000,000. Unsolved/invalid = 0. A legal sequence that leaves the cube unsolved counts as answered for the scorer's format gate.

## Hard constraints
- 60 s wall clock total for all 10 cubes, 1 CPU, 512 MB, Node 22, no network, nothing installed.
- The program is run TWICE and outputs must match byte-for-byte: fully deterministic. Budget search by NODE COUNT, never by wall clock.
- Source only (JS/TS), repo ≤ 1 MiB. No WASM/compressed payloads.

## Incumbent-preserving refinement

The first portfolio keeps the previous depth limits, traversal order and node accounting. It precomputes the six coordinates of each inverse prefix once. For a cube C and premove word P, the root is inverse(P) times inverse(C). A verified solution for C supplies the right multiplication map for every coordinate, across every prefix in the same frame.

After the first portfolio, up to 24 million additional work units per set probe two-move offsets at phase-one depth 11 and three-move offsets at depth 10. Each cube can spend up to one million more nodes shortening contiguous subwords. It retains the incumbent unless replaying a shorter candidate solves the original cube. All limits are deterministic. The extra passes also contribute to wall time.

On the eight fresh ten-cube sets 88481–88488, the previous entry averaged 819,948 and this entry averaged 824,953 under the same checker. Both solved 80/80. The practice scorer returned 835,615 for both versions.

## First optimization round

The entry builds all tables at startup. The first phase indexes every canonical six-move suffix ending outside the ten G1 moves. A reverse breadth-first search on twist, flip and slice stores exact distance bands through depth eight. The second phase indexes full G1 states within seven moves of solved. Hash lookups check the full coordinate key. A six-move lookup preserves alternative suffixes that reach different phase-two permutations.

The scheduler gives each unanswered cube a turn before shortening solutions. It can now search first-phase depth 13 and deeper offset tiers with a shared cap of 145 million work units. A work unit can be a forward move, a reverse-table probe or part of prefix setup. Wall times include all table builds.

The repository practice scorer gave 835,615 (ten solved) versus 798,217 on cb86638. On twelve new ten-cube sets (seeds 73101–73112), the mean was 819,408 versus 791,103 for cb86638 on the same draws. Both solved 120/120. The candidate shortened 39 answers, tied 81 and lengthened none. Practice and the three stress profiles are excluded from that mean. These seeds now constitute a published benchmark; reserve new draws for future tuning comparisons.

Run `node search-check.mjs` for distance, replay and one-node resume checks. Use Node 22.18+ in the 22.x series for direct TypeScript execution. Node 22.16 can use `NODE_OPTIONS=--experimental-strip-types`.

The official practice scorer verifies the original reference bytes. Fresh checkouts use LF for these files. If applying the patch to an existing Windows checkout leaves them as CRLF, use `git archive --format=zip --output=practice-reference.zip cb86638 practice/reference`, extract it and point `MAKEFUN_REFERENCE_DIR` to the extracted `practice/reference`. Keep the original manifest hashes.

For a local comparison, run `node gen-sets.mjs 73101 73102`, then `node bench.mjs main.ts practice sets/73101 sets/73102`. Run the same benchmark with the baseline entry as its first argument. Each JSON line includes replayed outcomes, elapsed wall time and a digest of the ordered output bytes. The harness enforces a 60-second timeout. Supply the CPU and memory limits in the host environment. The generator also accepts `--profile=all16`, `--profile=all18` or `--profile=unordered` and writes these to separately named directories.

## Historical results reported by opt-mid-g1 (cb86638)
- **Architecture**: 16-fold $D_{4h}$ + 8-fold $H_8$ symmetry-reduced Kociemba two-phase with an exact 8-corner HTM pruning table (`cornerPrun`, 6.05 MB), full 8-corner/8-edge Phase-2 symmetry tables, lossless iterative Phase-1/Phase-2 resume, and a global deterministic `460M`-node portfolio scheduler over Mid-$G_1$ Offset-$k$ ($k=0..4$ canonical non-$G_1$ prefix/postfix) tiers.
- **Official practice set**: **798,217** (`passed=1`, `10/10`, `22.56 s`, `100.0 MB` RSS; up from `729,553` prior / `564,967` shipped baseline). Run: `MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts` then `MAKEFUN_OUTPUT_DIR=out MAKEFUN_REFERENCE_DIR=practice/reference MAKEFUN_SCORES_DIR=scores node scorer/score.ts`.
- **Dev 5 sets (`101..505`)**: `771,416 / 802,658 / 779,512 / 816,170 / 839,207` (mean **801,793**, up from `751,918`; `mean_m = 17.36`, `20+` moves: `0`).
- **200-cube blind held-out sets (`1001..1020`, generated with `gen-sets.mjs` rules)**: mean **781,402** (up from `723,944`, paired `+57,459 ± 9,851` 95% CI, `mean_m = 17.58`).
- **Stress & hard constraints**: `all18` **827,973** (`21.23 s`), `deep25` **794,175** (`20.61 s`), worst-case local uncontended wall time **22.56 s** (mean `21.37 s`), peak RSS **104.3 MB**, repeat-run byte-identical determinism verified, repo size `< 100 KiB`.

## Earlier design experiments
- Multi-variant search (3 U/D axes × cube/inverse), probe + weighted improvement budgets.
- Premove sweeps (solve C*m, prepend m) crack most 20→19 and some 19→18. A second premove round adds only ~+0.17% mean but pushes wall time to 40–59 s — rejected as too risky.
- Micro-optimizing the search hot loop gained only ~+9.5% nodes/s.

## Original optimization target
Beat 729,553 on the practice set AND raise the fresh-set mean above 751,918, with worst-case local wall ≤ 40 s and byte-identical repeat runs. Optimizing only for the practice set is useless: the final set is a fresh random draw.
