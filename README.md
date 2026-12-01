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

## Latest optimization update (16-fold D4h G1 bands + all-6-frame metered join/grouped refinement)

- **16-fold $D_{4h}$ `(flipSliceSym × twist)` `g1Bands` (`twophase.mjs`)**: Compresses the truncated $d \le 8$ $G_1$ band table from 8-fold $H_8$ (`328.5M` states / `82.1 MB`) to 16-fold $D_{4h}$ (`64,430 × 2,187 = 140.9M` states / **`33.6 MB`**), cutting `initTables()` startup time from `~3.62 s` to `~2.56 s` and peak process RSS from `304.6 MB` down to **`260.2 MB`** (`-44.4 MB`).
- **Corner-pruned, lazy-edge `joinShortMiddle` (`twophase.mjs`)**: Drops eager slice/U/D-edge tracking from the forward walk, prunes forward prefixes with `cornerPrun`, computes `frtobr` at the join boundary only on non-empty hash buckets, updates `uEdges`/`dEdges` only after `cpermSlicePrun` passes, and strictly meters hash-chain probes.
- **`(flip, slice)`-grouped 5- & 6-move prefix banks (`prefixes.mjs`)**: Groups both `groupFives()` (256,608 prefixes) and `groupSixes()` (3,425,328 prefixes) by `(flip, slice)` symmetry classes with per-frame precomputed `twistConj`/`sliceMap` caches (`buildFrameCache`), deterministic group-scan metering (`visitNearGrouped`), and `cornerPrun`-first loading (`loadGroupedPrefix`).
- **6-frame strict-superset scheduler & zero-alloc window trimming (`main.ts`)**: Preserves the full `145M` Phase-1/Mid-$G_1$ portfolio (`TIERS 0..12` with `prefixCornerCheck`), replaces `cube.toFacelets()` window rotations with zero-allocation coordinate walks (`loadWindowState`), sweeps **100%** of all **6 frames** on `(2,11)`, `(3,10)`, and `(4,9)` via `joinShortMiddle` (`17+` cubes first, then `16`), and fairly allocates `(5,8)` (`fives`) and `(6,7)` (`sixes`) budgets across all 6 frames.

### Four-way head-to-head benchmark (same hardware & harness, Node v26.13.1)

| Suite | Original (`2903b43`) | Round 1 (`cb86638`) | Codex (`3632b6f`) | **Current (this commit)** |
|---|---:|---:|---:|---:|
| **Practice** (10 cubes, `scorer/score.ts`) | `729,553` (22.18 s) | `798,217` (22.56 s) | `835,615` (36.26 s) | **`835,615`** (`passed=1`, 36.46 s) |
| **Dev (`101..505`, 50 cubes, `--jobs=1`)** | `751,917` | `801,793` | `830,024` (`mean_m=16.920`) | **`834,040`** (`+4,015`, `mean_m=16.860`) |
| **Held-out (`1001..1020`, 200 cubes)** | `723,944` (`20+: 31`) | `781,402` (`20+: 3`) | `826,613` (`mean_m=16.865`) | **`826,854`** (`+240`, `mean_m=16.860`) |
| **Final100 (`3001..3010`, 100 cubes)** | — | — | `843,897` (`mean_m=16.850`) | **`843,897`** (`+0`, `mean_m=16.850`) |
| **Stress `all18` (`--jobs=1`)** | `812,663` (17.74 s) | `827,973` (21.23 s) | `870,375` (30.99 s) | **`878,030`** (`+7,655`, **34.22 s**) |
| **Stress `deep25` (`--jobs=1`)** | `757,198` (18.08 s) | `794,175` (20.61 s) | `820,318` (32.82 s) | **`826,797`** (`+6,479`, **34.70 s**) |
| **Uncontended `--jobs=1` wall time (8 sets)** | max `22.18 s` | mean `21.37 s` / max `22.56 s` | mean `33.54 s` / max `36.63 s` | **mean `34.60 s` / max `36.46 s`** |
| **Peak RSS (`--jobs=1`)** | `93.2 MB` | `104.3 MB` | `304.6 MB` | **`260.2 MB`** (`-44.4 MB`) |
| **Determinism / Repo size / Erasable TS** | — | Pass | Pass | **SHA-256 identical / 142.4 KiB / Pass** |

## Long-offset search and independent validation

The release keeps the previous entry's verified solutions, then enumerates five-turn offsets and groups 3,425,328 six-turn offsets by corner twist and edge flip. A compact distance table rejects offset roots too far from G1. The five-turn pass probes through phase-one depth eight and the six-turn pass through depth seven. Converting a reverse suffix to a forward prefix explicitly reverses its packed turn order. The tests compare grouped coordinates against direct cubie simulation. Only a shorter solution that replays on the input cube replaces the incumbent.

Each eligible cube visits four frames covering all three physical axes. Each frame gets at most one million DFS nodes for each offset size. Answers still taking 17 or more moves receive a strided sample of offset/depth pairs (4,9), (3,10) and (2,11). These searches join a short forward walk to the six-turn index and recover the middle from the exact G1 reverse table. Every work limit and frame choice is deterministic.

| Frozen release check | Previous entry | Current entry |
|---|---:|---:|
| Official practice score | 835,615 | 835,615 |
| Mean score on 16 fresh ten-cube draws | 823,543.8 | 827,377.8 |
| Mean solution length in HTM | 17.0375 | 16.9812 |
| Mean cold seconds per ten cubes | 19.81 | 28.90 |

Both entries solved 160/160. The release shortened 9 answers and tied 151. The mean paired gain was 3,834.0 points per draw. A 20,000-draw bootstrap over ten-cube sets gave a descriptive 95% interval of 1,781 to 6,040. Seeds 219401–219416 were generated after freezing the solver. Their input states had zero overlap with 750 previously generated or practice states. The two versions alternated execution order within the same logical CPU per pair. These scores use the repository generator and checker. The competition's hidden draw remains unmeasured.

The earlier six-frame candidate timed out on a slower pinned CPU. On that input the released version solved 10/10 in 46.67 s. The longest final holdout draw took 33.55 s. Across all reported final checks, the largest elapsed time was 48.02 s and peak process commit was 289.1 MiB under a 512 MiB limit. These local measurements include startup. Some checks exceeded the historical 40 s engineering target. The contest cutoff is 60 s. Output hashes matched across Node 22.16 and 22.18 on practice and two fresh draws. A separate ten-cube sample drawn directly from legal cubie permutations and orientations solved 10/10 in 25.55 s, with lengths from 17 to 19 HTM.

On the first four fresh draws, the original optimization branch at cb86638 averaged 776,348 points and the release averaged 836,557.

A four-draw control increased the previous main search budget from 145M to 285M. It averaged 832,930 points in 33.61 s, against 831,861 in 27.99 s for the release on those draws. The four draws came from the earlier evaluation. They are outside the fresh 16-draw mean.

Per-cube results and output hashes are in [the paired run log](benchmarks/v3-pairs.jsonl). Aggregate scores, the control and stress results are in [the validation summary](benchmarks/v3-validation.json).

Reproduce a fresh-set comparison from the repository root with Node 22.18. Use the parent commit in a separate checkout for the previous solver.

```sh
node search-check.mjs
node gen-sets.mjs 219401 219402
node bench.mjs main.ts sets/219401 sets/219402
git archive --format=zip --output=solver-entry.zip HEAD -- main.ts cube.mjs twophase.mjs transforms.mjs prefixes.mjs LICENSE NOTICE
```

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
