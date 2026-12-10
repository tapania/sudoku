# External scientific audit — 2026-12-10

**Research status: SUSPENDED.** Do not continue recursive algorithm optimization or advertise a state-of-the-art capability. Preserve earlier source and proofs. This is a read-only audit of the algorithms, with new documentation only.

## Reproduced external comparisons

- Sudoku: 2,907 development-exposed puzzles, six implementations, nine interleaved repetitions and checked K=2 witnesses/counts. Mean per-puzzle median solve+validation: previous C 39.4704 us, learned policy 29.0580 us, fixed policy 29.0426 us, same-wrapper old policy 29.5474 us, Tdoku 18.8664 us, modified Tdoku fastpath 18.5718 us. Full fastdoku (Rust) and RKCR7 not reproduced. The learned policy does not beat the fixed one.
- Eight T&E(3) ablation, with common preprocessing and reconstruction included: affine-only 0/8, 0.241 s; quadratic without probing 0/8, 0.382 s; single-factor probing 8/8, 0.838 s; two-factor probing 8/8, 0.825 s. Tdoku same eight 0.00021227 s. This does not isolate all conventional probing alternatives. No case for continued standalone algebraic Sudoku optimization.
- Ordinary 12 public CNF starter cases, 2 s solver-process cap: Kissat 11/12, CaDiCaL 11/12, CryptoMiniSat 12/12, archived Satsuma+Kissat 12/12. SAT XVII ten-case SATLIB ablation: syzygy-only 6/10, probe-only 10/10, combined 10/10; median wall 1.566, 0.744, 0.744 s. Probing explains the four extra solved cases, not syzygy projection.
- Exact Ganak 2.10.1 versus XII: both complete 11/12, all 11 counts agree, median process 9.399 ms versus 671.218 ms. Peak child RSS 32228 versus 98664 KiB. Small public starter corpus, not model-counting competition replication.
- XNF archived native X: 60/60 versus available CMS 5.18.1 default 14/60, tuned 16/60 at one-second solver-process cap, encoding and checking separately charged. Twenty random, twenty planted, twenty ASCON r2. Affine-only X 0/20 ASCON. Four longer ASCON runs: both CMS configurations 0/4 at five seconds. All SAT witnesses validated; not all UNSAT proofs checked. All data previously exposed. No Xorcle/Xorricane/2-Xornado runs yet. Specialist XNF closure is the only lead retained for priority external baseline work, not a SOTA claim.
- Natural-coordinate rectangle benchmark: Ganak exact count 8589934591 in 0.561 s, Kissat SAT in 0.0166 s; not identical to the densely mixed input. Synthetic easy or structured cases are correctness/stress tests only, not performance evidence.

Machine AMD EPYC 9V74. Raw logs and harness in companion audit archive. Archived tools do not represent the complete current competition portfolio. No full independent proof-check or peak aggregate memory implementation yet.

## Prior art / dispositions

Integer saturation (lattice saturation), template/all-different matching, degree-two exact-one matching, affine branching, trellis/DP/character sums, Macaulay/polynomial calculus (Sudoku Groebner representations published in 2010), failed-literal/pair probing, holographic affine signatures/stabilizers, Gauss sums, Galois closure/rectangles, modular inclusion-exclusion, greedy matroid bases and weighted representative sets all have established antecedents. Specific combinations may be original, but no priority or new computational capability established. Twelve's signed-grid backend is a published-construction reference, not a new general asymptotic result; no practical certified schedule activated. Ouroboros standalone product-span membership is not general SAT or automatic algorithm invention; its internal synthetic speed ratios are not external performance evidence.

Archive all currently noncompetitive standalone directions. Do not remove historical source or use successful local Lean lemmas as evidence of algorithm novelty.

## Holdout and gates

768 candidate standard Sudoku puzzles drawn without solver execution, 256 each from Tdoku unbiased, hardest_1905_11+, serg; 3368 known exact normalized prior records excluded. Not isomorphism-deduplicated or independently secured. Private archive SHA256 761fde5e4aef422e1d24caa14c063a19a5c79678bf5083cee7f928c672aa988a. Source data.zip SHA256 9be0601c721ac4e702e3fe097576f025fcb99b216aabfe9dbea37cac43e6bc4f. Seed and indices withheld from Git. User must transfer archive to independent custodian; do not inspect or run it in development. Other tracks not frozen yet.

Mandatory baseline reproduction before resuming: full fastdoku, RKCR7; optimized CP/SAT/exact-cover on generalized public Sudoku; recent CMS and specialist Xorcle, Xorricane, 2-Xornado; current industrial SAT competition configs and datasets; BooleanSolve/F4/F5/Bosphorus as appropriate for MQ; d4, Ganak, TiDiDi, Cara, gpmc on competition exact-count tracks. Ouroboros membership requires task-equivalent M4RI/packed GF2, BDD/AIG, SAT-backed equivalence and certificate baselines, not SAT decision timing alone.

Optimize against a fixed-budget realizable external portfolio and an identical host solver with/without plugin. External virtual best is diagnostic only. Account for parsing, input construction, all preprocessing, transformations, arithmetic, reconstruction, verification, memory and timeout. No synthetic headline benchmarks, no same-project-only speedups. Keep development family-disjoint from independently evaluated holdouts. Proposed preregistered gates (subject to approval): >=10% PAR-2 improvement or >=5 newly verified real hard solved instances across >=2 families without material regression, then independent evaluation once. Two adequately powered independent negative development evaluations retire a direction. Missing baseline means BLOCKED, never PASS. No new algorithm work until baseline and custody requirements are met.

Offline direct downloads, missing Rust toolchain and missing specialist binaries/competition data prevented full replication. This is a partial audit, not a completed frontier comparison. No solver code changed.
