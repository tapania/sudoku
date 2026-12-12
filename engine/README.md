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
[Packed C at 975e12e](https://github.com/tapania/sudoku/commit/975e12e)
ran alongside its baseline in the [paired run](paired.csv) below.
The external rows come from the [pinned comparison](https://github.com/tapania/sudoku/blob/76b184d/engine/m3.csv)
with that same baseline and [benchmark revision d640e39](https://github.com/tapania/sudoku/commit/d640e39).
External set order was p4, p5, p1, p0, p2, p3, p6, p7, p8. Clock speed
and other system activity can differ between sessions.

The machine ran macOS 26.5.2 on a 16 GB M3 MacBook Air. Apple Clang
21 used `-O3 -march=native -flto`, plus `-DNDEBUG` for C++. Rust 1.93 used
optimization level 3, `target-cpu=native`, fat LTO, one codegen unit and
`panic=abort`. [native.sh](native.sh) checks the source revisions and builds
the [Rust adapters](native.rs). The `--native` option enables these competitors
and link-time optimization. Without it, the two-engine check only needs
Python and the C and C++ compilers.

### Compare two solver revisions

The [paired measurements](paired.csv) use the same flags and runner for
both C builds. The baseline at `76b184d` has the same solver source as
Packed C in the external run. The driver alternates which build runs first
by block, task and round. It checks every result against the other build.

```sh
BASELINE=76b184d sh engine/previous.sh
python3 engine/tdoku.py --paired --baseline engine/build/previous/sudoku.c \
    --rounds 3 --sets 3 6 5 4 1 0 2 7 8 > engine/build/paired.csv
python3 engine/tdoku_report.py < engine/build/paired.csv
```

The paired run measured 11.0% higher throughput for first solutions
and 3.2% higher throughput for counting. The primary gains came from
finding the first solution sooner. On p4, p5 and p6 this reduced time
by 10.5%, 11.5% and 16.5% respectively. Counting still has to rule out
every other solution on these unique puzzles. Its time fell by 3.3%,
1.4% and 1.2%. On p0, p1 and p8 both tasks slowed by 0.3–1.4%.
The three short p3 passes gave a 4.9% first-solution slowdown, while
the nine-round in-memory check gave a 5.4% reduction. The direction
of the p3 change is uncertain.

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

Clues in a box contribute forbidden lines together. Propagation visits
groups of three boxes that share neither a band nor a stack. Each changed
box applies naked and hidden singles and updates both perpendicular
permutation domains. Three digits confined to one local line fill its
three cells.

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
pair of permutations. [Exact cover](test.c) checks
both limits with and without witnesses, including contradictory, unique and
multiple-solution cases. The profiler counts operations in a separate build
and samples optimized code with SIGPROF. Inlining makes line attribution
approximate.

On p6, counting to two averaged 77.11 branches, 155.22 nodes and
2,133.29 box visits. Of those visits, 814.64 left the box unchanged.
Local singles and projection each accounted for about 25% of 1,421
samples. This profile uses the default Makefile flags and requests
witnesses at both limits. Use the benchmark runners for wall times.

### What changing the order can save

For a unique puzzle, the path to the solution is fixed once the splits
are fixed. Trying the correct child first at every split would leave
just that path. The following diagnostic counts work along the path
without changing which child the solver actually tries.

| First solution | All nodes | Path nodes | All box visits | Path visits |
|---|---:|---:|---:|---:|
| p5 | 41.98 | 6.98 | 606.60 | 107.41 |
| p6 | 69.30 | 7.89 | 965.59 | 114.95 |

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

The first mixed set and a related sample of 384 unique cases were frozen
before the branch experiments. [The selector](harden.c) takes the first
384 unique puzzles and tries 4,096 random exchanges of one to three clues
per puzzle. It accepts a swap if the puzzle stays unique and Tdoku needs
at least as many guesses to count to two. These cases are much easier for
Packed C than p6. The second mixed set was frozen before the last change
to the child ordering rule. All three are now exposed.

After building the native engines as above, run these commands to recreate
the inputs and compare to the baseline. The [small-set runner](bench.c)
checks witnesses before timing, warms up for one round, then alternates
the two builds for nine rounds with at least 2,048 solves per round.

```sh
dir=engine/build
td=$dir/tdoku
cc -std=c17 -O3 -DHOLDOUT_SEED=0xf142c6a9u engine/holdout.c engine/sudoku.c -o "$dir/gen"
"$dir/gen" > "$dir/mixed"
cc -std=c17 -O3 -DHOLDOUT_SEED=0xb345f283u engine/holdout.c engine/sudoku.c -o "$dir/gen"
"$dir/gen" > "$dir/mixed2"
cc -std=c17 -O3 -I"$td/include" -c engine/harden.c -o "$dir/harden.o"
c++ -O3 -flto "$dir/harden.o" "$td/td.o" "$td/util.o" -o "$dir/harden"
"$dir/harden" < "$dir/mixed" > "$dir/selected"
shasum -a 256 "$dir/mixed" "$dir/mixed2" "$dir/selected"
make sanitize
"$dir/sanitize" "$dir/selected" "$dir/mixed" "$dir/mixed2" data/tdoku/p6
BASELINE=76b184d make bench PUZZLES=data/tdoku/p6 CFLAGS="-O3 -march=native -flto"
"$dir/bench" "$dir/selected" "$dir/mixed" "$dir/mixed2"
```

| Input | SHA-256 |
|---|---|
| Mixed | `f1e2aabecaabbb71b0e90f241f57dfc12a5826385964bcb1e7e3caf2ff423bf3` |
| Mixed 2 | `a8a5135c3a8d7a1e03b6924140b59c808d80663d8aa4d4d03e40c80b25ab3788` |
| Tdoku-selected | `787e66195cae4cc90055002976f2d6aa80d07ddf738359bdc9a9359a315912a4` |

The table gives median µs per puzzle on this M3, including first-solution
reconstruction and counting without grids. The mixed checks show a cost
on easier inputs. Each supported external engine also agreed on the
per-puzzle counts for all three generated sets.

| Input | First, baseline | First, current | Count, baseline | Count, current |
|---|---:|---:|---:|---:|
| Mixed | 0.736 | 0.741 | 0.756 | 0.800 |
| Mixed 2 | 0.734 | 0.744 | 0.791 | 0.810 |
| Tdoku-selected | 1.169 | 1.138 | 1.580 | 1.573 |
| p6 | 14.765 | 12.098 | 27.864 | 27.499 |

For a separate correctness check after the solver was frozen, we also
ran the generator with `-DHOLDOUT_SEED=0xee14c390u`. All 2,048 cases
agreed with exact cover and the external engines at their supported
limits. This set contributed no timings to the comparison. Its SHA-256
is `50b46caabb0a373d69f0b09bf99a30b6e4b65e6d8a59f256ec69074f608330a9`.
