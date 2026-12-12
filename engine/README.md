# Solver and benchmark guide

The [overview](../README.md) summarizes the case for this solver.
The [M3 MacBook Air results](benchmarks.md) include all tested engines,
timings by dataset and links to the raw data.

## Reproduce the comparison

Run from the repository root with Python 3.9+, Git, Clang, Cargo and Rust.
The first run downloads the corpus, the pinned solver sources and Cargo
dependencies. Keep the computer on power and close other CPU-intensive jobs
when possible. The full comparison can take over an hour.

For the [direct comparison](benchmarks.md#direct-comparison-on-the-hard-sets)
in the main README, run both hard sets. Use just `--sets 6` for a quick check.

```sh
python3 engine/tdoku.py --native --rounds 5 --sets 5 6 > results.csv
python3 engine/tdoku_report.py < results.csv
```

For a new full-corpus comparison in one session, use
`python3 engine/tdoku.py --native --rounds 3 > results.csv`.
The published full-corpus table combines two sessions as described below.
To regenerate either table from the checked-in data, run

```sh
python3 engine/tdoku_report.py < engine/m3-hard.csv
python3 engine/tdoku_report.py < engine/m3.csv
```

The report checks totals, timings and round coverage. Each throughput
figure uses one fixed engine across all the sets in that run.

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
| FD JCZ | Same revision | [NEON band updates and grid extraction](https://github.com/rocketbombs/fastdoku/blob/93250e411ae862cded2a21f8ebd397882485458b/src/jcz.rs) |
| FD Auto | Same revision | Upstream JCZ gate and guess budget, then Triad on deferral |
| rust_sudoku | [sudoku](https://github.com/Emerentius/sudoku/tree/b3f8f46945fe3ac78e49d32162e8ef7ed12a99c6) | `unchecked_indexing` enabled |
| RKCR7 | [autoresearch-sudoku](https://github.com/Rkcr7/autoresearch-sudoku/tree/6572d08a00a1fb6938b0cc493d22772f8f903fed) | Native Rust, first solution only |
| Tdoku | [Tdoku and data](https://github.com/t-dillon/tdoku/tree/af426180dc53aef89b82868e7b3fdfcf42165654) | C++17 DPLL Triad SIMD, SSE4.2 via [sse2neon](https://github.com/DLTcollab/sse2neon/tree/2272251cc3ad9cba8b8c47c4065811cfb396b802) |

The [full comparison](m3.csv) combines two sessions on the same laptop.
Packed C ran alongside its baseline in the [paired run](paired.csv).
The external rows come from the [pinned comparison](https://github.com/tapania/sudoku/blob/76b184d/engine/m3.csv)
with [benchmark revision d640e39](https://github.com/tapania/sudoku/commit/d640e39).
Both sessions used the set order p4, p5, p1, p0, p2, p3, p6, p7, p8.
Clock speed and system activity can differ between sessions. The
[direct p5 and p6 comparison](m3-hard.csv) measures all current builds
together in a third session.

The machine ran macOS 26.5.2 on a 16 GB M3 MacBook Air. Apple Clang
21 used `-O3 -march=native -flto`, plus `-DNDEBUG` for C++. Rust 1.93 used
optimization level 3, `target-cpu=native`, fat LTO, one codegen unit and
`panic=abort`. [native.sh](native.sh) checks the source revisions and builds
the [Rust adapters](native.rs). The `--native` option enables these competitors
and link-time optimization. Without it, the two-engine check only needs
Python and the C and C++ compilers.

### Compare two solver revisions

The [paired measurements](paired.csv) use the same flags and runner for
both C builds. The [baseline](https://github.com/tapania/sudoku/tree/a9dcfaa)
predates the NEON initialization and scalar queue changes. The driver
alternates which build runs first by block, task and round. It checks
every result against the other build.

```sh
BASELINE=a9dcfaa sh engine/previous.sh
python3 engine/tdoku.py --paired --baseline engine/build/previous/sudoku.c \
    --rounds 3 --sets 4 5 1 0 2 3 6 7 8 > engine/build/paired.csv
python3 engine/tdoku_report.py < engine/build/paired.csv
```

Relative to the baseline in these same runs, throughput rose 1.3% for
first solutions and 1.8% for counting. On p0, p1 and p2 the median time
per puzzle fell 5.6–10.4%. On p8 it rose 0.5% for first solutions and
0.2% for counting. Those increases are less than one nanosecond per grid.

| Set | First solution, time saved | Count to two, time saved |
|---|---:|---:|
| p4 | 0.9% | 1.7% |
| p5 | 2.2% | 0.9% |
| p6 | 1.2% | 1.2% |

These are ratios of median times. The new build finished ahead in
all three rounds of both tasks on p4 and p5. A p6 first-solution pass
lasted under 5 ms, and the two builds traded places in one round.
The [nine-round check](#independent-checks) also found little change
on p6. Compare builds within a session when interpreting small gains.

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
lanes. The recursive state occupies 160 bytes on ARM64.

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

[Packed tests](packed_test.c) cover all 512³ lane triples, all 512 single-digit
box patterns, projections, queue merging and both orientations of each
pair of permutations. On AArch64 the tests also compare NEON with
scalar propagation on 8,192 randomized states, checking for identical
contradiction results or equality of every box and band. [Exact cover](test.c) checks
both limits with and without witnesses, including contradictory, unique and
multiple-solution cases. The profiler counts operations in a separate build
and samples optimized code with SIGPROF. Inlining makes line attribution
approximate.

On p6, counting to two averaged 77.11 branches, 155.22 nodes and
2,136.46 box visits. Of those visits, 817.81 left the box unchanged.
Box projection accounted for 36.8% of 3,569 samples and local singles
for 25.0%. The profile uses the default Makefile flags and requests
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
just that path. The following diagnostic counts work along the path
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
before testing the SIMD changes. [The selector](harden.c) takes the first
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
cc -std=c17 -O3 -DHOLDOUT_SEED=0x613bd92fu engine/holdout.c engine/sudoku.c -o "$dir/gen"
"$dir/gen" > "$dir/mixed"
cc -std=c17 -O3 -I"$td/include" -c engine/harden.c -o "$dir/harden.o"
c++ -O3 -flto "$dir/harden.o" "$td/td.o" "$td/util.o" -o "$dir/harden"
"$dir/harden" < "$dir/mixed" > "$dir/selected"
shasum -a 256 "$dir/mixed" "$dir/selected"
make sanitize
"$dir/sanitize" "$dir/mixed" "$dir/selected" data/tdoku/p6
BASELINE=a9dcfaa make bench PUZZLES=data/tdoku/p6 CFLAGS="-O3 -march=native -flto"
"$dir/bench" "$dir/mixed" "$dir/selected"
```

| Input | SHA-256 |
|---|---|
| Mixed | `e98d7f53513339fabf9be9b45597b2bc952e48ef1791563abe99e99b8c020639` |
| Tdoku-selected | `ab8d9605260bdc7d8a89f99923e66a8952dc95ecd43747ce8a1a43f288cc5fa1` |

Both generated sets agreed with independent exact cover and all
external solvers at their supported limits, puzzle by puzzle.
The medians below are in µs per puzzle on this M3. The first task
returns a grid and the second counts without returning grids.
The biggest improvement came on the mixed set. The small differences
on the selected puzzles and on p6 are sensitive to run-to-run noise.

| Input | First, baseline | First, current | Count, baseline | Count, current |
|---|---:|---:|---:|---:|
| Mixed | 0.721 | 0.683 | 0.824 | 0.741 |
| Tdoku-selected | 1.143 | 1.132 | 1.564 | 1.535 |
| p6 | 11.877 | 11.857 | 27.348 | 26.962 |
