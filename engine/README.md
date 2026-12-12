# Solver and benchmark guide

The [overview](../README.md) compares Apple M3 and AMD Ryzen AI 9 HX 370.
The [full results](benchmarks.md) include all solvers, times for each
dataset and the raw measurements.

## Reproduce the comparison

Run from the repository root with Python 3.9+, Git, a C/C++ toolchain
with LTO, Cargo and Rust. The first run downloads the corpus, the pinned
sources and Cargo dependencies. A full comparison can take over an hour.
For a quick check, use `--sets 6`. Run one timed job per machine.

On the M3, use the system Apple Clang toolchain. On Linux, we used
Clang for Tdoku and GCC for Packed C. We pinned the runs to logical
CPU 1. Select an available core on your own machine. Set `RUSTC` if
the desired Rust compiler is outside your default Cargo toolchain.

```sh
# Apple M3
python3 engine/tdoku.py --native --rounds 5 --sets 5 6 > hard.csv
python3 engine/tdoku.py --native --rounds 3 --sets 0 1 2 3 5 6 7 8 4 > results.csv
```

```sh
# AMD Ryzen AI 9 HX 370
export CC=clang CXX=clang++ PACKED_CC=gcc
taskset -c 1 python3 engine/tdoku.py --native --rounds 5 --sets 5 6 > hard.csv

# Include the previous solver in the full run, as in the measurements here.
BASELINE=fbff060 sh engine/previous.sh
BASELINE_CC=clang BASELINE_CFLAGS=-mno-avx512f \
  taskset -c 1 python3 engine/tdoku.py --native --rounds 3 --sets 0 1 2 3 5 6 7 8 4 \
    --baseline engine/build/previous/sudoku.c > results.csv
```

Use `python3 engine/tdoku_report.py < results.csv` to check the totals,
timings and round coverage and print Markdown tables. The same command
works with any of the checked-in CSV files. The full AMD run has two
views of the same timings, [the current comparison](amd.csv) and
[the two C revisions](paired.csv). To time only the two C builds,
replace `--native` with `--paired` in the last command.

Run `python3 engine/tdoku_report.py --overview` to rebuild the three
tables in the main README. As in [fastdoku's cross-platform comparison](https://github.com/rocketbombs/fastdoku/tree/93250e411ae862cded2a21f8ebd397882485458b#does-it-hold-up-off-the-development-machine),
each dataset's speedup uses the fastest other solver on that machine.
For throughput we sum the median pass times for each engine across all
sets, then compare Packed C with the lowest total among the alternatives.
This keeps the same engine on all nine datasets.

The [driver](tdoku.py) verifies the archive SHA-256
`9be0601c721ac4e702e3fe097576f025fcb99b216aabfe9dbea37cac43e6bc4f`
and all nine record counts. It keeps downloads in the ignored
`data/tdoku/` directory and builds in `engine/build/`. Repeated grids
and overlaps between sets retain their original positions.

### Engines

| Engine | Source | Configuration |
|---|---|---|
| Packed C | [sudoku.c](sudoku.c) | C17, native CPU |
| FD Triad | [fastdoku](https://github.com/rocketbombs/fastdoku/tree/93250e411ae862cded2a21f8ebd397882485458b) | NEON on M3, AVX2 on Ryzen |
| FD JCZ | Same revision | BMI2 on Ryzen and [NEON band updates and grid extraction](https://github.com/rocketbombs/fastdoku/blob/93250e411ae862cded2a21f8ebd397882485458b/src/jcz.rs) |
| FD Auto | Same revision | Upstream JCZ gate and guess budget, then Triad on deferral |
| rust_sudoku | [sudoku](https://github.com/Emerentius/sudoku/tree/b3f8f46945fe3ac78e49d32162e8ef7ed12a99c6) | `unchecked_indexing` enabled |
| RKCR7 | [autoresearch-sudoku](https://github.com/Rkcr7/autoresearch-sudoku/tree/6572d08a00a1fb6938b0cc493d22772f8f903fed) | Native Rust, first solution only |
| Tdoku | [Tdoku and data](https://github.com/t-dillon/tdoku/tree/af426180dc53aef89b82868e7b3fdfcf42165654) | C++17 DPLL Triad SIMD, native on Ryzen and SSE4.2 on M3 via [sse2neon](https://github.com/DLTcollab/sse2neon/tree/2272251cc3ad9cba8b8c47c4065811cfb396b802) |

### Hardware and compilers

| | Apple M3 | AMD Ryzen AI 9 HX 370 |
|---|---|---|
| System | MacBook Air, 16 GB, macOS 26.5.2 | Linux x86-64, kernel 7.0.0-38, 12 cores / 24 threads |
| Packed C | Apple Clang 21, NEON | GCC 15.2, AVX-512 |
| Tdoku | Apple Clang 21, SSE4.2 via sse2neon | Clang 21.1.8, native AVX-512 |
| Rust | rustc 1.93, native ARM64 | rustc 1.93.1, native x86-64 |
| Scheduling | macOS scheduler | CPU 1, boost on, SMT sibling 13, balanced performance |

C17 and C++17 builds used `-O3 -march=native -flto`, plus `-DNDEBUG`
for C++. The [Rust adapters](native.rs) used optimization level 3,
`target-cpu=native`, fat LTO, one codegen unit and `panic=abort`.
[native.sh](native.sh) checks the source revisions. The C wrappers for
Rust used the system `cc`. We did not train any engine with PGO.
Without `--native`, the default two-engine check needs only Python
and the C and C++ compilers and omits LTO.

On the Ryzen, the CPU reported AVX2, BMI1/2, POPCNT and AVX-512
including BW, CD, VL, VBMI, BITALG and VPOPCNTDQ. GCC identified it as
`znver5`. The previous [C revision](https://github.com/tapania/sudoku/tree/fbff060)
ran fastest in our preliminary comparison with Clang and
`-mno-avx512f`. We kept that build in the timed comparison. Tdoku was
faster with AVX-512 enabled. The current C solver was faster with GCC.
We kept a single build per engine across all sets and both tasks.
The AMD before/after comparison therefore measures both source and
compiler changes. The [independent checks](#independent-checks) use GCC
for both C revisions to isolate the source change.

In the [paired Ryzen run](paired.csv), full-corpus throughput rose
8.4% for each task. The current build reduced median time on all
nine sets. The table shows time saved on the hard sets relative to the
previous build in the same three rounds.

| Set | Find one | Count to two |
|---|---:|---:|
| p4 | 7.6% | 7.7% |
| p5 | 7.5% | 7.5% |
| p6 | 5.9% | 6.9% |

### What the clock covers

* One engine runs at a time. The driver varies engine order by task, round
  and block of up to 65,536 grids. Every solver processes the same grids
  in the same order.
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

A band is a horizontal group of three 3×3 boxes. The top band covers
rows 1–3. Each digit occurs once per box and once per row. From left to
right, the rows containing a given digit must therefore be a permutation
of those three rows. There are six possibilities. A stack imposes the
same constraint on columns. The solver uses one 64-bit word for each
of the three bands and three stacks. Each word stores six 9-bit digit
masks, one per permutation. Nine boxes store cell candidates in 10-bit
lanes. The recursive state occupies 160 bytes on both tested machines.

[Tdoku](https://github.com/t-dillon/tdoku/blob/af426180dc53aef89b82868e7b3fdfcf42165654/src/solver_dpll_triad_simd.cc#L38-L61)
also uses six configurations per digit and
[branches on a configuration](https://github.com/t-dillon/tdoku/blob/af426180dc53aef89b82868e7b3fdfcf42165654/src/solver_dpll_triad_simd.cc#L540-L558).
Here the 64-bit layout lets the solver update the nine digits together
and use the same search code across architectures.

Clues in a box contribute forbidden lines together. Propagation visits
groups of three boxes that share neither a band nor a stack. Each changed
box applies naked and hidden singles and updates both perpendicular
permutation domains. Three digits confined to one local line fill its
three cells. Each remaining line mask is a subset of its projection.
Losing any projected bit rules out at least one permutation that
supported it. Comparing these masks tells the solver which neighbors
need revisiting before it finishes updating the 64-bit words.

### Where AVX-512 helps

The [x86 implementation](avx512.h) uses wide vectors in three places.

* The initializer gathers the same cell from all nine boxes. It packs
  three rows per box and combines the constraints from all the clues
  before storing the six band words.
* The branch selector computes nine box hints and scores six bands in
  parallel. The two unused lanes and resolved bands receive costs above
  every legal score. An unsigned minimum with position preserves the
  scalar tie order.
* When a grid is requested, the decoder rearranges packed cells into
  row order. A singleton's bit length gives its digit.

Scalar code still processes the recursive queue. The AVX-512 path is
selected at compile time when the target provides VBMI, VPOPCNTDQ, VL,
BW and CD and the compiler supports vector shuffles. Use `-march=native`
on the machine that will run the binary. For a portable build choose an
appropriate target. `-DSUDOKU_SCALAR` disables the explicit SIMD paths.

### Where NEON helps

All nine boxes need a first visit. On AArch64, [initial propagation](initial_neon.h)
uses three lanes of a four-lane vector to process independent boxes at
once. Lane `i` holds the box in band `i` and stack `(i + g) mod 3` for
group `g`. Rotating the permutation masks once on entry makes later
shifts uniform across lanes. The fourth lane stays unconstrained.
A lane whose projection did not change skips singles, even when a
neighbor changes. This preserves the scalar fixed point.

After initial propagation, the solver copies the candidates into the
usual box layout. A guess typically changes only part of a group, so
the recursive queue handles individual boxes. The temporary vector
storage never enters a recursive copy. Build with `-DSUDOKU_SCALAR`
to use this queue from the start. This is also the fallback on targets
without AArch64 NEON and the required vector shuffle.

### Choosing a split

In an open position, the solver favors two-way choices within a band.
If a digit occurs in several rows but at most once per column in a box,
eliminating a row removes all its columns for that digit. Even one column
with a single supporting cell can help. For a two-permutation choice, an
odd number of supports in a column means exactly one. For wider choices
it can also mean three. The same test applies with rows and columns
exchanged. The score combines these hints with the number of remaining
permutations in each band.

Below 80 permutations across the six bands, the solver skips the hints
and picks the narrowest unresolved band. When only one more solution is
needed, at least 128 permutations remain overall and at least 16 remain
in the chosen band, it tries the less supported side of a binary choice
first. It counts supporting cells in the three affected boxes. These
thresholds are empirical. The hints can change which witness appears
first and never remove a solution.

At each split, one branch fixes a digit to one permutation. The other
branch excludes it. These cases are disjoint and cover every solution.
Once each digit has one permutation in each band and stack, it has both
coordinates in every box. The solver checks that each cell has a single
digit. If two digits are absent from the clues, swapping them in a
completed grid gives a second valid solution.

## Verification and profiling

```sh
make test
make sanitize
make profile PUZZLES=data/tdoku/p6 LIMIT=2 SECONDS_TO_SAMPLE=10
```

The sanitizer target keeps the native ISA flags and uses `-Og` for
both the solver and packed tests. On this Ryzen, GCC 15.2 at `-O1`
emitted an aligned 64-byte store to a misaligned ASan fake-stack slot.
GCC and Clang passed at `-Og` with stack-use-after-return checks enabled.
Clang also passed at `-O1`. The timed release binary uses unaligned stores.

[Packed tests](packed_test.c) cover all 512³ lane triples, all 512 single-digit
box patterns, projections, queue merging and both orientations of each
pair of permutations. On AArch64 the tests also compare NEON with
scalar propagation on 8,192 randomized states, checking for identical
contradiction results or equality of every box and band. On AVX-512
they check all clue positions and digits, masked input and output
boundaries, and 8,192 randomized comparisons of hints, selected bands
and permutations against the scalar code. [Exact cover](test.c) checks
both limits with and without witnesses, including contradictory, unique and
multiple-solution cases. The profiler counts operations in a separate build
and samples optimized code with SIGPROF. Inlining makes line attribution
approximate.

On the M3, counting to two on p6 averaged 77.11 branches, 155.22 nodes and
2,136.46 box visits. Of those visits, 817.81 left the box unchanged.
Box projection accounted for 36.8% of 3,569 samples and local singles
for 25.0%. On the Ryzen, the AVX-512 and scalar builds both averaged
77.11 branches, 155.22 nodes and 2,133.29 box visits. Local singles took
33.3% of 10,094 samples in the AVX-512 build, followed by band feedback
at 24.3%. The profiler uses the default Makefile flags and requests
witnesses at both limits. Use the benchmark runners for wall times.

The event build records how many boxes changed in each completed
group, excluding groups with no changes and those cut short by a
contradiction. Divide `THREE_CHANGED` by the sum of `ONE_CHANGED`,
`TWO_CHANGED` and `THREE_CHANGED`. All three boxes changed in 68.0%
of these groups on p0 and 9.8% on p6 at limit 2. On p6, just one box
changed in 57.1% of them. Run `make events PUZZLES=data/tdoku/p0`
and repeat with p6 to check these figures.

### What changing the order can save

For a unique puzzle, the path to the solution is fixed once the splits
are fixed. Trying the correct child first at every split would leave
just that path. The following M3 diagnostic counts work along the path
without changing which child the solver actually tries.

| First solution | All nodes | Path nodes | All box visits | Path visits |
|---|---:|---:|---:|---:|
| p5 | 41.98 | 6.98 | 609.90 | 110.72 |
| p6 | 69.30 | 7.89 | 968.76 | 118.13 |

To reproduce the diagnostic in a limit-1 event build, keep a second pair
of node and visit counters. Save that pair just before the first recursive
call in `search`. Restore it when that call returns zero. This removes
the entire failed subtree, including nested failures, exactly once. Both
sets contain only unique puzzles. Their count-to-two searches visit both
children of every split regardless of order. A reduction in visits alone
does not predict the same reduction in elapsed time.

### Independent checks

The [generator](holdout.c) creates 2,048 puzzles without calling the
production solver. It fills random grids and removes clues while preserving
uniqueness with independent exact cover. Every eighth puzzle loses one
more clue, and the next receives a locally legal wrong clue. Each mixed
set has 1,536 unique, 256 multiple and 256 unsatisfiable puzzles.

We froze a new mixed set and a related sample of 384 unique cases
before the AVX-512 experiments. [The selector](harden.c) takes the first
384 unique puzzles and tries 4,096 random exchanges of one to three clues
per puzzle. It accepts a swap if the puzzle stays unique and Tdoku needs
at least as many guesses to count to two. The selected puzzles are still
much easier for Packed C than p6. Both sets are now exposed.

After building the native engines as above, run these commands to recreate
the inputs and compare to the baseline. The [small-set runner](bench.c)
checks witnesses before timing, warms up for one round, then alternates
the two builds for nine rounds with at least 2,048 solves per round.

```sh
dir=engine/build
td=$dir/tdoku
cc -std=c17 -O3 -DHOLDOUT_SEED=0xab512e31u engine/holdout.c engine/sudoku.c -o "$dir/gen"
"$dir/gen" > "$dir/mixed"
cc -std=c17 -O3 -I"$td/include" -c engine/harden.c -o "$dir/harden.o"
"${CXX:-c++}" -O3 -flto "$dir/harden.o" "$td/td.o" "$td/util.o" -o "$dir/harden"
"$dir/harden" < "$dir/mixed" > "$dir/selected"
shasum -a 256 "$dir/mixed" "$dir/selected"
make sanitize
"$dir/sanitize" "$dir/mixed" "$dir/selected" data/tdoku/p6
BASELINE=fbff060 make bench CC=gcc PUZZLES=data/tdoku/p6 CFLAGS="-O3 -march=native -flto"
"$dir/bench" "$dir/mixed" "$dir/selected"
```

| Input | SHA-256 |
|---|---|
| Mixed | `7602bf2b356d5f310eccb85eaaeb8c8a9c1e232a738be4858598b2426aeb5603` |
| Tdoku-selected | `13c15f54ce2e24ea355daa78da63f7fdfead6adb8c6c5a868d2ee4485f18d0b1` |

Both generated sets agreed with independent exact cover and all
external solvers at their supported limits, puzzle by puzzle.
The medians below are in µs per puzzle on the Ryzen. Both builds
used GCC 15.2 with native LTO. The mixed and selected sets were held
back from tuning. The p6 row is a development-set check with the same
runner. The first task returns a grid and the second counts without
returning grids.

| Input | First, baseline | First, current | Count, baseline | Count, current |
|---|---:|---:|---:|---:|
| Mixed | 0.948 | 0.828 | 1.020 | 0.895 |
| Tdoku-selected | 1.708 | 1.471 | 2.270 | 2.006 |
| p6 | 13.725 | 12.884 | 29.802 | 28.072 |
