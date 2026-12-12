# Sudoku

A single-threaded C17 solver for 9×9 Sudoku. It finds a solution or
classifies a puzzle as unsatisfiable, unique or multiple. For a puzzle
with multiple solutions it can return two distinct completed grids.

## Run

```sh
make
./sudoku data/puzzles.tsv
./sudoku --first data/te3.tsv
```

Pass a file or pipe puzzles to standard input. Each line contains 81
digits or dots, optionally preceded by a name and a tab. Use `0` or `.`
for blanks. The first output field is `UNSAT`, `UNIQUE` or `MULTIPLE`.
With `--first` it is `SOLVED` or `UNSAT`.

The [C API](engine/sudoku.h) accepts an 81-byte grid, a limit of 1 or 2
and an optional output buffer. The [solver](engine/sudoku.c) tracks six
possible permutations per digit in each band and stack. When search is
needed, it favors choices that narrow both rows and columns.

## M3 MacBook Air benchmark

The [Tdoku corpus](https://github.com/t-dillon/tdoku/tree/af426180dc53aef89b82868e7b3fdfcf42165654)
contains 3,845,135 records across nine sets. **First solution** includes
returning a completed grid when one exists. **Count to two** distinguishes
zero, one and multiple solutions without returning grids.

Packed C processed **259,061 puzzles/s** for first solutions and
**136,702 puzzles/s** for counts. It had the lowest median time on
each set for both tasks. Fastdoku Triad led the external engines overall,
with Fastdoku Auto within 1% on both tasks.

In a [five-round comparison on p5 and p6](engine/m3-hard.csv) with all
engines interleaved, Packed C took **13.26 µs** per first solution on p6
and **28.99 µs** to count to two. The fastest external times were
32.42 µs for rust_sudoku and 68.10 µs for fastdoku Triad, respectively.

The full-corpus tables below use three complete passes per task on the
same laptop. Packed C and the external columns were timed in separate
sessions, so clock speed and background load can affect the gaps.
Throughput uses the sum of the median wall times per set and includes
every record, including repeats.
**FD** denotes fastdoku. RKCR7 supports first solutions only. Tdoku used
SSE4.2 via sse2neon on ARM64. These results apply to the tested builds
and machine. The public sets were also used for tuning.

### Throughput in puzzles per second

| Solver | First solution | Count to two |
|---|---:|---:|
| Packed C | 259,061 | 136,702 |
| FD Triad | 86,318 | 47,953 |
| FD Auto | 86,302 | 47,706 |
| FD JCZ | 67,957 | 34,961 |
| rust_sudoku | 77,167 | 40,554 |
| RKCR7 | 72,843 | — |
| Tdoku | 62,545 | 34,547 |

### First solution in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | RKCR7 | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p0 Kaggle | 100,000 | 0.249 | 0.849 | 0.606 | 0.609 | 0.786 | 0.711 | 1.218 |
| p1 Unbiased | 1,000,000 | 0.830 | 2.157 | 1.670 | 1.627 | 1.603 | 1.569 | 3.351 |
| p2 17 clues | 49,158 | 0.911 | 2.319 | 1.722 | 1.795 | 1.669 | 1.705 | 3.625 |
| p3 Top1465 | 1,465 | 3.037 | 4.988 | 5.504 | 5.902 | 5.472 | 5.517 | 6.872 |
| p4 Forum 1905 | 2,135,371 | 6.311 | 19.142 | 19.426 | 24.920 | 21.797 | 23.188 | 26.249 |
| p5 Forum 1905 11+ | 48,766 | 7.937 | 23.162 | 23.331 | 30.388 | 27.282 | 28.345 | 31.820 |
| p6 Forum 1106 | 375 | 12.317 | 34.549 | 34.784 | 36.797 | 32.400 | 33.453 | 50.819 |
| p7 Serg | 10,000 | 0.981 | 1.530 | 1.399 | 1.387 | 1.363 | 1.372 | 2.183 |
| p8 Generation | 500,000 | 0.122 | 0.299 | 0.170 | 0.150 | 0.313 | 0.264 | 0.346 |
| Weighted | 3,845,135 | 3.860 | 11.585 | 11.587 | 14.715 | 12.959 | 13.728 | 15.988 |

### Count to two in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|
| p0 Kaggle | 100,000 | 0.232 | 0.818 | 0.606 | 0.611 | 0.734 | 1.190 |
| p1 Unbiased | 1,000,000 | 0.888 | 2.405 | 2.012 | 1.965 | 1.851 | 3.617 |
| p2 17 clues | 49,158 | 0.931 | 2.399 | 1.853 | 2.103 | 1.853 | 3.723 |
| p3 Top1465 | 1,465 | 3.565 | 7.418 | 7.967 | 10.051 | 8.979 | 10.515 |
| p4 Forum 1905 | 2,135,371 | 12.316 | 35.246 | 35.663 | 49.055 | 42.124 | 48.802 |
| p5 Forum 1905 11+ | 48,766 | 16.050 | 43.359 | 43.949 | 60.593 | 53.962 | 59.918 |
| p6 Forum 1106 | 375 | 26.597 | 67.592 | 70.083 | 109.936 | 96.256 | 93.251 |
| p7 Serg | 10,000 | 1.100 | 1.782 | 1.605 | 1.617 | 1.470 | 2.445 |
| p8 Generation | 500,000 | 0.125 | 0.301 | 0.174 | 0.154 | 0.310 | 0.351 |
| Weighted | 3,845,135 | 7.315 | 20.854 | 20.962 | 28.603 | 24.658 | 28.946 |

### Validation and variability

Packed C and Tdoku agreed record by record in a fresh full-corpus check
at both limits. Both timing sessions also agreed with the same reference
solver. The corpus contained 486,451 unsatisfiable, 3,335,898 unique and
22,786 multiple-solution records. Every returned first solution passed
the clue, row, column and box checks.

The p4 set accounts for 56% of the records. Across the three passes,
Packed C took **6.30–6.32 µs** per first solution and **12.26–12.33 µs**
per count. Shorter sets varied more, especially p3 at 2.28–5.15 µs per
first solution. [Raw measurements](engine/m3.csv) include all rounds.

## Reproduce locally

```sh
make test
make sanitize
python3 engine/tdoku.py --native --rounds 3 > results.csv
python3 engine/tdoku_report.py < results.csv
```

The benchmark requires Python, Git, C and C++ compilers, Cargo and Rust.
Add `--sets 6` for a short run. The [engine guide](engine/README.md)
covers the pinned revisions, compiler flags, validation and profiling.

[Generalized Sudoku](research/general-sudoku.md) · [Research notes](HISTORY.md)
