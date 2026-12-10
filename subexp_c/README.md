# Shtuka native exact-cover / canonical-container solver

## Scope

Native C11 port of the top-K canonical packing container front end (`../subexp/subexp.py`), with practical exponential backends. Generalized Sudoku is reduced after clues to 4b requirements, at most b*min(n^2,b) placements. Supports exact capped counts and actual distinct witnesses; K=2 distinguishes zero, unique, and multiple. No promise of uniqueness. The published subexponential sparse-CSP backend and compact block-rank encoder from `../subexp/` are not ported. **This executable does not have the mathematical subexponential guarantee.** The signed container preprocessing is the same construction but resource caps and exponential practical backends remain. No literature priority/SOTA claim.

## Algorithms

* `dlx`: array dancing-links on reduced four-partite exact cover, generic box side n.
* `container`: streaming canonical packing containers, practical capped MRV membership and DLX backend. `container-ie`: same but exact signed inclusion-exclusion using GMP for residual targets with >8 elements; smaller targets use exact capped enumeration. The default theoretical d is chosen using exact binomial and power arithmetic (clamped at M+1 only when the one-container test is already satisfied). Optional `tight=1` computes actual small-family cardinality; expensive and not default. Containers overlap; deduplicate actual grids, never add counts. A negative result indicates LIMIT, not UNSAT. Finite implementation bounds include box side <=32, K<=10000, 32-bit row/node indices, uint64 small-family enumeration counter, and available memory/stack. Overflow of the small-family counter is reported as LIMIT. Allocation failure exits nonzero. No guarantee that a given large input completes in practice.
* `fast`: direct 9x9 support-mask exact-cover backend. One 9-bit mask per constraint; selected constraints are tagged DONE. Choosing a row removes all competing rows from their other supports. Zero support is contradiction; singleton support forces a row. At fixed point branch on a minimum-size constraint. Branches are disjoint and exhaust all completions. No external solver fallback.
* `triad`: adds exact digit/band capacity closure. For each of 3 boxes in a horizontal band, project possible positions for a fixed digit onto the three local rows. Valid solutions induce a permutation of the three rows across these boxes. Enumerate six permutations via a 512-entry table; remove placements on unsupported projected rows. Repeat symmetrically for vertical stacks/columns. Dirty band-digit groups are tracked in one 54-bit word. This is equivalent to supported-edge filtering for a 3x3 bipartite matching; an exact extension of the earlier capacity certificate. Related to established Tdoku/JCZ band and triad inference, not a novelty claim. It is an upper relaxation, not the full global solver. `perm` additionally branches on a whole band permutation when its domain is no larger than the minimum exact-cover support.
* `vector`, `vector-triad`, `vector-perm`: AVX-512BW builds can apply precomputed competing-row elimination masks in parallel. On other builds they use scalar equivalents. Not consistently faster; no runtime ISA dispatch. Do not execute an ISA-specific binary on unsupported hardware. Scalar modes need no vector-mask preparation.
* `container-fast`: container front end plus the scalar triad backend restricted to container placements (ordinary 9x9 only).

Canonical small packings are enumerated one at a time; each accepted/rejected fingerprint follows the hereditary top-K argument from `../subexp/README.md`. The reference test explicitly enumerates all containers (without early stop), and checks preservation of lex-first K full packings. Signed membership computes exact sums, then caps only the final nonnegative count. The general DLX and 9x9 backends are complete in the uncapped-resource mathematical sense. The exact support masks and matching table have independent computational tests, not fully verified C code. The earlier Lean top-K proof is unchanged.

## Reproduction

Requires C compiler, GMP development headers/library, Python 3. `make all`, `make test`, `make sanitize`, `make bench`. No GitHub Actions. Input is name TAB puzzle per line, 81 chars of digits/dots/zeros for n=3; for n>3 use space-separated integer digits, 0 blank. Example:

```
./cover ../puzzles.tsv 3 2 triad 30
./cover ../puzzles.tsv 3 2 container-fast 30
./cover ../puzzles.tsv 3 2 container-ie 1
```

Arguments after filename: box side, K, mode, repetitions (default 1), ell (default asymptotic cutoff), tight (default 0). Benchmark times exclude parsing, CSV writing, post-timing witness validation and reusable table initialization (printed separately); include per-puzzle state setup and result copying. The native solver returns each found grid, not just a scalar count.

## Same-machine benchmark

AMD EPYC 9V74 x86-64 VM, GCC 14.2.0, -O3 -march=native, one logical CPU via taskset -c 0. Exactly 27 original plus 100 T&E(3) puzzles from the repo. Original file SHA matches Git object 49dd40a4ed452c1e4fbfc2bc6c47bc5bb0b449c7. All 127 established unique; all measured witnesses independently validated. 30 repetitions per puzzle in each of 3 process runs for new solver and adapted Kudoku; prior Shtuka solvers one solve per puzzle per process. Report median corpus total; details are from median aggregate run. No selection of different mode per puzzle. See benchmark_summary.csv and benchmark_details.csv. No cold-cache claim. These are small, selected hard corpora, not comprehensive standard benchmarks.

| mode | K1 total ms | K2 total ms |
|---|---:|---:|
| fast | 3.491 | 6.787 |
| triad | 3.092 | 6.514 |
| perm | 4.172 | 10.742 |
| vector | 3.558 | 7.712 |
| vector-triad | 3.577 | 7.461 |
| vector-perm | 5.189 | 11.997 |
| dlx | 15.332 | 29.704 |
| container | 16.482 | 29.444 |
| container-fast | 3.970 | 7.310 |
| container-ie | 15.532 | 30.258 |
| Kudoku-adapted | 7.807 | 16.231 |
| prior-parity (not uniqueness) | 107.013 | — |
| prior-dual | — | 111.535 |
| prior-implicit | — | 184.207 |

Totals are sums of the two corpus medians. `triad` is 24.3 us first-witness and 51.3 us uniqueness on average, 17.1x faster than prior-dual and 2.49x faster than adapted Kudoku for K2. Reusable scalar tables ~14 us. Every ordinary input fits one conservative container, so container construction does not explain speedup. It adds modest overhead to fast backend. The K2 original 27 triad mean is 67.9 us; TE3 100 mean 46.8 us. Scalar `fast` wins TE3 alone (41.0 us), but triad wins aggregate. `kudoku_ref.c` is a compact adaptation of Attractive Chaos's 2011 MIT-licensed code (https://github.com/attractivechaos/plb/blob/master/sudoku/sudoku_v1.c), using the capped solver interface in https://github.com/t-dillon/tdoku/tree/master/other/kudoku. Retrieved source had a missing multi-statement loop brace; repaired plus signed-shift UB, clue validation, and timing wrapper. Not a byte-identical upstream benchmark, not SOTA.

## External frontier and missing benchmark

Tdoku is an established strong hard-puzzle baseline; its benchmark documentation also shows FSSS2 and rust_sudoku strength on easy puzzles. See https://github.com/t-dillon/tdoku/tree/master/benchmarks. More recent fastdoku reports beating Tdoku and rust_sudoku on all eight measured x86 corpora, with 16.90/19.79/29.80 us per first witness on hardest_1905/11+/1106, vs Tdoku 21.24/25.71/40.88 us (Zen3 Ryzen 5700X, Windows, author-reported, https://github.com/rocketbombs/fastdoku). Another recent contender is https://github.com/Rkcr7/autoresearch-sudoku. These are different corpora, hardware, and toolchains; ratios to our local benchmarks are not meaningful. We are in the same broad microsecond range on these selected hard puzzles but cannot establish near-SOTA or SOTA ranking.

Direct VM GitHub clone/raw/tarball downloads failed DNS resolution; source inspection through GitHub connector succeeded but it does not materialize complete source archives into this VM. Rust toolchain is also absent. Thus no local Tdoku, fastdoku, FSSS2 or RKCR7 performance measurement. `tdoku_bench.c` is an unexecuted adapter to Tdoku's public header; K1 SolveSudoku, K2 Enumerate with witness callback (rather than count-only). On a networked machine clone/build upstream Tdoku (pin commit af426180dc53aef89b82868e7b3fdfcf42165654 or record the current commit), then:

```
make tdoku TDOKU_DIR=/absolute/path/to/tdoku
TDOKU_BENCH="$PWD/tdoku_bench" python3 bench.py ..
```

For frontier claims, additionally run on the full standard corpus suite (unbiased, 17-clue, top1465, hard 11+, hard 1106, invalid and multiple) with same host/compiler/count/witness requirements, randomized order and multiple rounds. No extrapolation to large-board asymptotic performance from these timings.

## Tests

512 exact matching table checks; 120 signed inclusion-exclusion comparisons over 12-element residual universe; true 81-row four-partite branching example with 56/50/36 containers and max 26/32/46 rows for K=1/2/5 respectively, all first K preserved. 8296 independent reference count/witness comparisons across 4x4, 9x9, 16x16, 25x25, including blank grids, contradictions and multiple solutions. All C tests and randomized suite pass UBSan. No Lean change in this round (existing hereditary theorem already checked); implementation correctness is computationally tested, not kernel-certified. Source, logs, benchmarks and test seeds are retained. GitHub Actions disabled.
