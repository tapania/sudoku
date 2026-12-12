# 9×9 Sudoku benchmarks on an M3 MacBook Air

[Solver overview](../README.md) · [Reproduction steps and pinned builds](README.md)

**Packed C** is this repository's solver. **FD** means fastdoku. The
three FD columns are configurations of one project. RKCR7 supports only
the first task. Tdoku used sse2neon to run its x86 SIMD code on ARM64.
The other solvers ran natively.

* **First solution** includes returning a completed grid if one exists.
* **Count to two** distinguishes zero, one and multiple solutions without
  returning grids. On the two hard sets every puzzle has a unique solution,
  so this measures the time to prove uniqueness.

Each time is the median elapsed time for a complete pass divided by the
number of records. Lower is better. Throughput divides the total record
count by the sum of the median pass times. Higher is better. The timer
includes solving and any required grid construction. It excludes file
I/O, parsing and validation.

## Direct comparison on the hard sets

[Five rounds per solver and task](m3-hard.csv) · [Reproduce this run](README.md#reproduce-the-comparison)

These runs used the same puzzles in the same order, one engine at a
time, with the engine order rotated. The [overview](../README.md#how-fast-is-it)
compares Packed C to the fastest other median for each task and set.
Speedups use unrounded times. The 375 puzzles in p6 make each pass
short, so the results on the much larger p5 set are especially useful.

### Throughput in puzzles per second

| Solver | First solution | Count to two |
|---|---:|---:|
| Packed C | 121,188 | 60,305 |
| FD Triad | 44,207 | 23,475 |
| FD Auto | 43,508 | 23,231 |
| FD JCZ | 33,420 | 16,635 |
| rust_sudoku | 37,818 | 19,074 |
| RKCR7 | 36,124 | — |
| Tdoku | 31,865 | 17,095 |

### First solution in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | RKCR7 | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p5 Forum 1905 11+ | 48,766 | 8.213 | 22.528 | 22.891 | 29.868 | 26.397 | 27.634 | 31.231 |
| p6 Forum 1106 | 375 | 13.259 | 34.771 | 35.040 | 36.968 | 32.424 | 33.955 | 51.045 |
| Weighted | 49,141 | 8.252 | 22.621 | 22.984 | 29.922 | 26.443 | 27.682 | 31.382 |

### Count to two in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|
| p5 Forum 1905 11+ | 48,766 | 16.487 | 42.402 | 42.849 | 59.720 | 52.094 | 58.222 |
| p6 Forum 1106 | 375 | 28.987 | 68.099 | 68.549 | 111.323 | 95.757 | 94.243 |
| Weighted | 49,141 | 16.582 | 42.598 | 43.045 | 60.114 | 52.428 | 58.497 |

## Full corpus

[Three rounds per solver and task](m3.csv) · [Paired C measurements](paired.csv)

The full comparison combines two sessions on the same laptop. Packed C
ran against a fixed baseline. The external solvers ran in a separate
session that included the same baseline. Clock speed and background
load can change between sessions. This is why the p5 and p6 numbers
here differ from the direct comparison above.

The 3,845,135 records include repeats. For example, every grid in p5
also appears in p4. The p4 set accounts for 56% of the records. Packed C
took 6.30–6.32 µs per first solution and 12.26–12.33 µs per count on p4.
Shorter runs varied more, especially p3 at 2.28–5.15 µs per first solution.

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

## Correctness checks

Packed C and Tdoku agreed record by record at both limits on the full
corpus. The counts were 486,451 unsatisfiable, 3,335,898 unique and
22,786 multiple-solution records. The runner checked every first solution
against all clues, rows, columns and boxes. It compared counts across
engines because a puzzle with several solutions can have different valid
first grids.

The public Tdoku sets guided optimization. The [independent checks](README.md#independent-checks)
include generated puzzles with all three outcomes and a separate exact-cover
implementation. They test correctness and the effect of changes on easier
inputs. Independent measurements on new hard puzzles would strengthen
the performance claim.
