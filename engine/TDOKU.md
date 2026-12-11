# Full Tdoku benchmark

On this ARM64 Mac the solver processed **167,968 grids/s** for first
solutions and **95,688 grids/s** for counts capped at two. Relative to
[64777f2](https://github.com/tapania/sudoku/commit/64777f23609cdff15bde3b2bf2aff9d3bd8280eb)
that is 3.7% and 8.0% higher throughput. The biggest regression was
Top1465, which took about 2% longer for both tasks.

The full [Tdoku archive](https://github.com/t-dillon/tdoku/tree/af426180dc53aef89b82868e7b3fdfcf42165654)
contains 3,845,135 records. Repeated records and overlaps between sets count
each time. Both versions matched Tdoku record by record at both limits.
There were 486,451 unsatisfiable, 3,335,898 unique and 22,786 multiple
records. Every returned first solution passed the clue and Sudoku checks.

## Time per grid

Median µs/grid, lower is better. The last row sums median batch times
and divides by the total record count. [Raw runs](tdoku-arm64.csv) include
outliers. Each engine ran once on p4, three times on p1 and p5, and nine
times on each other set. **p4 dominates the total**, so the aggregate
speedup is an estimate. See the repeated paired test below for confirmation.

| Dataset | Records | First before | First now | First Tdoku | Count before | Count now | Count Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|
| p0 Kaggle | 100,000 | 0.520 | 0.256 | 1.251 | 0.502 | 0.239 | 1.228 |
| p1 Unbiased | 1,000,000 | 1.089 | 0.892 | 3.350 | 1.188 | 0.993 | 3.707 |
| p2 17 clues | 49,158 | 1.075 | 0.986 | 3.744 | 1.166 | 1.075 | 3.889 |
| p3 Top1465 | 1,465 | 2.772 | 2.829 | 7.233 | 4.316 | 4.416 | 10.883 |
| p4 Forum 1905 | 2,135,371 | 10.189 | 9.964 | 27.841 | 19.110 | 17.781 | 52.808 |
| p5 Forum 1905 11+ | 48,766 | 12.186 | 11.683 | 32.768 | 22.655 | 21.625 | 61.908 |
| p6 Forum 1106 | 375 | 18.547 | 16.320 | 53.315 | 34.579 | 30.016 | 98.381 |
| p7 Serg | 10,000 | 1.034 | 0.935 | 2.296 | 1.168 | 1.064 | 2.614 |
| p8 Generation | 500,000 | 0.338 | 0.121 | 0.358 | 0.343 | 0.123 | 0.365 |
| **Weighted** | **3,845,135** | **6.173** | **5.954** | **16.889** | **11.290** | **10.451** | **31.225** |

Apple Clang 21, `-O3 -march=native`, one solver thread, native input for
each API, 64 warm-up calls, batches of up to 4,096. Timing covers solver
initialization, search and first-grid construction. Count mode omits
witnesses. Parsing, file I/O and independent checks are outside the timer.
The first full pass measured the old engine and Tdoku before tuning, then
the new engine afterwards. Subsequent runs alternated order. Other work
could run on the machine. Tdoku used SSE4.2 via
[sse2neon](https://github.com/DLTcollab/sse2neon/tree/2272251cc3ad9cba8b8c47c4065811cfb396b802).
These ratios do not predict performance on AVX2 or AVX-512.

## What changed

The baseline spent 27% of 1,618 CPU samples on local singles, 25% on
box projection and 21% on the queue and recursion on the 300 grids with
the most box visits in the development sample. About 38% of visits did
nothing. Avoiding redundant revisits cost as much time as it saved.

Instead, the singles pass now records how many digits remain open in
each box. Two permutations differ in at least two boxes. When choosing a
band to split, the solver adds twice the sum of its two smallest open
counts to the number of unresolved digits. The factor two is empirical.
A stale estimate changes branch order only. The permutation and its
complement still partition the search space. The 300 selected grids fell
from 3,849 to 3,191 visits per grid, but selecting by baseline cost favors
a change of search order. The full sets give a better measure of the gain.

| Full set, limit 2 | Branches before | Branches now | Box visits before | Box visits now |
|---|---:|---:|---:|---:|
| p4 | 54.36 | 52.87 | 1,440.53 | 1,393.28 |
| p5 | 63.94 | 61.89 | 1,732.80 | 1,661.00 |
| p6 | 104.48 | 89.52 | 2,705.88 | 2,346.68 |

The other improvement groups clues by box. A given excludes its digit
from the two other local lines. Combining these exclusions with OR before
mapping to permutations preserves every exclusion and takes just two
mappings per box. This helped most on p0 and p8 where little search occurs.

For a separate paired check, Python's `random.Random(277+i).sample(range(n),
min(n, 18000))` chose zero-based indices for each of p4, p5 and p6.
The first 2,000 indices per 2019 set and 200 on p6 were used to tune.
On the remaining 16,000, 16,000 and 175 indices, five alternating rounds
of [bench.c](bench.c) with witnesses gave median limit-two speedups of
1.038×, 1.039× and 1.203× respectively. These are public, related grids
and the sets can overlap. They are not a blind benchmark.

## Native ARM cross-check

Five shuffled rounds with [the existing comparison harness](README.md#replay)
and Rust 1.93. Each 2019 sample uses the first 2,000 reserved indices.
The last column pair shows the fastest external median per task.
[Raw runs](tdoku-native.csv) include all engines. In that older harness
`Previous` is a8afed6, which predates the baseline above.

| Set | Our first | Our count | Best external first | Best external count |
|---|---:|---:|---:|---:|
| p4 sample | 9.961 | 18.446 | 19.601 fastdoku triad | 36.514 fastdoku triad |
| p5 sample | 12.235 | 22.178 | 23.318 fastdoku triad | 43.470 fastdoku triad |
| p6 full | 16.447 | 30.122 | 32.684 rust_sudoku | 68.622 fastdoku triad |

## Replay

Run from the repository root with Python 3, a C17 compiler and a C++17
compiler. The first run downloads pinned sources and checks the archive
SHA-256 and all nine record counts. The ignored `data/tdoku/` cache
survives `make clean`. The CSV goes to stdout. A discrepancy exits nonzero.

```sh
python3 engine/tdoku.py --prepare
make profile PUZZLES=data/tdoku/p6 LIMIT=2 SECONDS_TO_SAMPLE=6
python3 engine/tdoku.py > results.csv
python3 engine/tdoku.py --sets 5 6 --rounds 3 > hard.csv
python3 engine/summary.py < engine/tdoku-native.csv
```

To add a third engine, pass `--baseline path/to/previous/sudoku.c` with
its matching headers alongside. The pre-change solver has Git blob
`eb7cf39a96be07022e0bb81d96b6fdb362d6bf08`.
