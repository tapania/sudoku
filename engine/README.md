# Solver and benchmark guide

The [main README](../README.md) contains the M3 MacBook Air comparison.
[Raw timings](m3.csv) include every measured round for the published engines.

## Reproduce the comparison

Run from the repository root with Python 3.9+, Git, Clang, Cargo and Rust.
The first run downloads the corpus, the pinned solver sources and Cargo
dependencies. Keep the computer on power and close other CPU-intensive jobs
when possible. The full comparison can take over an hour.

```sh
python3 engine/tdoku.py --prepare
python3 engine/tdoku.py --native --rounds 3 > results.csv
python3 engine/tdoku_report.py < results.csv
```

For a quick check, add `--sets 6`. To reproduce the published tables
without running any solvers, use `python3 engine/tdoku_report.py < engine/m3.csv`.
The report checks record totals, timings and round coverage. It computes
each engine's median elapsed seconds for each set and task, then sums those
medians. Throughput divides the total number of records by that time. A
weighted time uses the inverse ratio. Each column uses one fixed engine
throughout the corpus.

The [driver](tdoku.py) verifies the archive SHA-256
`9be0601c721ac4e702e3fe097576f025fcb99b216aabfe9dbea37cac43e6bc4f`
and all nine record counts. It keeps downloads in the ignored
`data/tdoku/` directory and builds in `engine/build/`. Repeated grids and
overlaps between sets retain their original positions. The prepared files
contain 81 digits or dots per record and one newline.

### Engines

| Engine | Source | Configuration on Apple M3 |
|---|---|---|
| Packed C | [sudoku.c](sudoku.c) | C17, native ARM64 |
| FD Triad | [fastdoku](https://github.com/rocketbombs/fastdoku/tree/93250e411ae862cded2a21f8ebd397882485458b) | Native NEON |
| FD JCZ | Same revision | Scalar JCZ |
| FD Auto | Same revision | Upstream JCZ gate and guess budget, then Triad on deferral |
| rust_sudoku | [sudoku](https://github.com/Emerentius/sudoku/tree/b3f8f46945fe3ac78e49d32162e8ef7ed12a99c6) | `unchecked_indexing` enabled |
| RKCR7 | [autoresearch-sudoku](https://github.com/Rkcr7/autoresearch-sudoku/tree/6572d08a00a1fb6938b0cc493d22772f8f903fed) | Native Rust, first solution only |
| Tdoku | [Tdoku and data](https://github.com/t-dillon/tdoku/tree/af426180dc53aef89b82868e7b3fdfcf42165654) | C++17 DPLL Triad SIMD, SSE4.2 via [sse2neon](https://github.com/DLTcollab/sse2neon/tree/2272251cc3ad9cba8b8c47c4065811cfb396b802) |

The published run used [solver revision 6715506](https://github.com/tapania/sudoku/commit/6715506)
and [benchmark revision d640e39](https://github.com/tapania/sudoku/commit/d640e39).
Set order was p4, p5, p1, p0, p2, p3, p6, p7, p8. A separate control
build participated in the rotation for regression checks. The published
CSV contains only the current solver and external engines.

The machine ran macOS 26.5.2 on a 16 GB M3 MacBook Air. Apple Clang
21 used `-O3 -march=native -flto`, plus `-DNDEBUG` for C++. Rust 1.93 used
optimization level 3, `target-cpu=native`, fat LTO, one codegen unit and
`panic=abort`. [native.sh](native.sh) checks the source revisions and builds
the [Rust adapters](native.rs). The `--native` option enables these competitors
and link-time optimization. Without it, the two-engine check only needs
Python and the C and C++ compilers.

### What the clock covers

* One engine runs at a time. The driver rotates the order between consecutive
  blocks of up to 65,536 grids and reverses it between tasks and rounds.
  Every solver processes the same grids in the same order.
* The [C runner](tdoku_bench.c) warms each invocation with 64 calls and sums
  monotonic wall time for batches of up to 4,096. Input decoding, I/O and
  validation are outside the timer. API calls, initialization, propagation,
  branching and state copies are inside. The Rust calls cross a C ABI.
* Limit 1 includes constructing one grid whenever a solution exists. The
  runner checks every returned grid against the clues and all 27 units.
  Limit 2 counts up to two without requesting witnesses.
* The driver checks every result byte across engines and rounds. It also
  checks that limit 1 agrees with limit 2 on existence. In the CSV, the
  `one` column at limit 1 means solvable. At limit 2 it means unique.

## Solver design

A digit in a band maps its three boxes to three distinct local rows.
A stack gives the same constraint for columns. Each of six 64-bit words
records the six possible permutations for all nine digits. Nine boxes
store candidates in 10-bit lanes. The recursive state occupies 160 bytes
on ARM64.

Clues in a box contribute forbidden lines together. Propagation visits
groups of three boxes that share neither a band nor a stack. Each changed
box applies naked and hidden singles and updates both perpendicular
permutation domains. Three digits confined to one local line fill its
three cells.

At a branch point, the solver looks for digits whose row choices also
restrict columns, or vice versa. For example, if a digit occurs in several
rows but at most once in each column, eliminating a row eliminates every
column it occupied. The score rewards this interaction in up to two boxes.
It also considers unresolved digits, permutation counts and the difference
between the two largest open-digit counts. The score affects only the
order of search.

A permutation and its complement partition the solutions. Once all six
domains are fixed, every digit has both coordinates in every box. If two
digits are absent from the clues, exchanging them in a completed grid
yields a second witness.

## Verification and profiling

```sh
make test
make sanitize
make profile PUZZLES=data/tdoku/p6 LIMIT=2 SECONDS_TO_SAMPLE=10
```

[Packed tests](packed_test.c) cover all 512³ lane triples, all 512 single-digit
box patterns, projections and queue merging. [Exact cover](test.c) checks
both limits with and without witnesses, including contradictory, unique and
multiple-solution cases. The profiler counts operations in a separate build
and samples optimized code with SIGPROF. Inlining makes line attribution
approximate.

A separate [generator](holdout.c) creates 2,048 puzzles without calling the
production solver. It fills random grids and removes clues while preserving
uniqueness with independent exact cover. Every eighth puzzle loses one
more clue, and the next receives a locally legal wrong clue. The set was
frozen before tuning and has now been used for verification.

```sh
make sanitize
cc -std=c17 -O3 engine/holdout.c engine/sudoku.c -o engine/build/generate
engine/build/generate > engine/build/holdout
shasum -a 256 engine/build/holdout
engine/build/sanitize engine/build/holdout
```

Expected SHA-256 is `ed2507fd5c9b6fdfcf1ec1d57f9f3bb832caae507c16433e2c959cfe6e5b8ce6`.
The sanitizer executable also runs its built-in cases.
