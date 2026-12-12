# Single-threaded 9×9 Sudoku benchmarks

[Overview](../README.md) · [Builds, source revisions and reproduction](README.md#reproduce-the-comparison)

Every solver ran on the same puzzles in the same order within each
comparison. The runner rotated engine order. Each time is the median
wall time for a complete pass divided by the number of records. Lower
is better. Throughput divides the total record count by the sum of an
engine's median pass times. Higher is better.

* **First solution** includes returning a completed grid whenever one exists.
* **Count to two** distinguishes zero, one and multiple solutions. The
  runner requests counts only. On unique puzzles this proves uniqueness.
* **Packed C** is this repository's solver. **FD** means fastdoku. Triad,
  Auto and JCZ are configurations of the same project. RKCR7 supports
  first solutions only.

The AMD runs used native x86-64 code, including AVX-512 for Packed C and
Tdoku. The Mac used native ARM64 builds except for Tdoku's SSE intrinsics,
which went through sse2neon. Speedups compare solvers within a machine.
All measurements are local to the two machines.

## Direct comparison on the hard sets

Five rounds per solver and task. Each pass covers all 48,766 p5 puzzles
or all 375 p6 puzzles. All are unique. A p6 first-solution pass for
Packed C takes about 5 ms, so small differences on that set deserve
caution. The larger p5 set makes the more stable timing reference.

### Apple M3 MacBook Air

[Raw measurements](m3-hard.csv)

#### Throughput in puzzles per second

| Solver | First solution | Count to two |
|---|---:|---:|
| Packed C | 122,995 | 61,117 |
| FD Triad | 44,292 | 23,523 |
| FD Auto | 43,553 | 23,285 |
| FD JCZ | 33,369 | 16,628 |
| rust_sudoku | 37,911 | 19,104 |
| RKCR7 | 36,189 | — |
| Tdoku | 31,896 | 17,114 |

#### First solution in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | RKCR7 | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p5 Forum 1905 11+ | 48,766 | 8.094 | 22.490 | 22.872 | 29.919 | 26.335 | 27.588 | 31.207 |
| p6 Forum 1106 | 375 | 12.805 | 34.003 | 34.483 | 36.392 | 31.917 | 33.456 | 50.195 |
| Weighted | 49,141 | 8.130 | 22.578 | 22.960 | 29.968 | 26.377 | 27.633 | 31.351 |

#### Count to two in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|
| p5 Forum 1905 11+ | 48,766 | 16.272 | 42.323 | 42.758 | 59.759 | 52.021 | 58.168 |
| p6 Forum 1106 | 375 | 28.107 | 67.048 | 67.560 | 109.835 | 94.277 | 92.843 |
| Weighted | 49,141 | 16.362 | 42.512 | 42.947 | 60.141 | 52.344 | 58.433 |

### AMD Ryzen AI 9 HX 370

[Raw measurements](amd-hard.csv)

#### Throughput in puzzles per second

| Solver | First solution | Count to two |
|---|---:|---:|
| Packed C | 122,121 | 60,647 |
| FD Triad | 52,637 | 28,069 |
| FD Auto | 51,717 | 27,787 |
| FD JCZ | 47,735 | 23,816 |
| rust_sudoku | 42,684 | 21,538 |
| RKCR7 | 38,693 | — |
| Tdoku | 51,028 | 27,361 |

#### First solution in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | RKCR7 | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p5 Forum 1905 11+ | 48,766 | 8.151 | 18.922 | 19.260 | 20.909 | 23.388 | 25.799 | 19.503 |
| p6 Forum 1106 | 375 | 13.074 | 28.948 | 29.233 | 26.137 | 28.690 | 31.736 | 31.772 |
| Weighted | 49,141 | 8.189 | 18.998 | 19.336 | 20.949 | 23.428 | 25.845 | 19.597 |

#### Count to two in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|
| p5 Forum 1905 11+ | 48,766 | 16.395 | 35.464 | 35.828 | 41.711 | 46.139 | 36.380 |
| p6 Forum 1106 | 375 | 28.656 | 56.675 | 56.848 | 78.000 | 84.173 | 58.349 |
| Weighted | 49,141 | 16.489 | 35.626 | 35.988 | 41.988 | 46.429 | 36.548 |

## Full corpus

Three rounds per solver and task, covering all nine sets. These are
separate passes from the five focused rounds above. Repeated inputs
and overlaps retain their positions. In particular every p5 record
also occurs in p4. The 2,135,371 p4 records make up 56% of the corpus
and dominate elapsed time.

### Apple M3 MacBook Air

[Raw measurements](m3.csv)

#### Throughput in puzzles per second

| Solver | First solution | Count to two |
|---|---:|---:|
| Packed C | 256,441 | 135,012 |
| FD Triad | 86,564 | 48,240 |
| FD Auto | 86,129 | 47,589 |
| FD JCZ | 67,996 | 35,115 |
| rust_sudoku | 77,442 | 40,627 |
| RKCR7 | 74,038 | — |
| Tdoku | 62,422 | 34,633 |

#### First solution in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | RKCR7 | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p0 Kaggle | 100,000 | 0.213 | 0.805 | 0.565 | 0.568 | 0.723 | 0.671 | 1.157 |
| p1 Unbiased | 1,000,000 | 0.765 | 2.083 | 1.603 | 1.552 | 1.536 | 1.490 | 3.220 |
| p2 17 clues | 49,158 | 0.846 | 2.301 | 1.683 | 1.788 | 1.631 | 1.633 | 3.561 |
| p3 Top1465 | 1,465 | 2.050 | 4.924 | 5.361 | 5.851 | 5.358 | 5.511 | 6.865 |
| p4 Forum 1905 | 2,135,371 | 6.412 | 19.134 | 19.511 | 24.946 | 21.770 | 22.846 | 26.381 |
| p5 Forum 1905 11+ | 48,766 | 8.099 | 22.609 | 22.971 | 30.215 | 26.460 | 27.659 | 31.449 |
| p6 Forum 1106 | 375 | 13.008 | 34.101 | 34.717 | 36.437 | 31.995 | 33.408 | 50.328 |
| p7 Serg | 10,000 | 1.001 | 1.526 | 1.385 | 1.383 | 1.347 | 1.335 | 2.165 |
| p8 Generation | 500,000 | 0.123 | 0.294 | 0.167 | 0.147 | 0.308 | 0.261 | 0.341 |
| Weighted | 3,845,135 | 3.900 | 11.552 | 11.610 | 14.707 | 12.913 | 13.507 | 16.020 |

#### Count to two in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|
| p0 Kaggle | 100,000 | 0.197 | 0.773 | 0.565 | 0.563 | 0.664 | 1.119 |
| p1 Unbiased | 1,000,000 | 0.822 | 2.340 | 1.926 | 1.887 | 1.786 | 3.512 |
| p2 17 clues | 49,158 | 0.858 | 2.381 | 1.809 | 2.083 | 1.841 | 3.683 |
| p3 Top1465 | 1,465 | 3.091 | 7.453 | 7.853 | 9.853 | 8.840 | 10.345 |
| p4 Forum 1905 | 2,135,371 | 12.510 | 35.076 | 35.824 | 48.890 | 42.120 | 48.761 |
| p5 Forum 1905 11+ | 48,766 | 16.268 | 42.455 | 42.909 | 59.649 | 52.189 | 58.433 |
| p6 Forum 1106 | 375 | 27.469 | 67.213 | 67.875 | 110.523 | 94.400 | 93.024 |
| p7 Serg | 10,000 | 1.111 | 1.731 | 1.592 | 1.589 | 1.459 | 2.448 |
| p8 Generation | 500,000 | 0.126 | 0.297 | 0.171 | 0.151 | 0.304 | 0.346 |
| Weighted | 3,845,135 | 7.407 | 20.730 | 21.013 | 28.478 | 24.614 | 28.874 |

### AMD Ryzen AI 9 HX 370

[Raw measurements](amd.csv)

#### Throughput in puzzles per second

| Solver | First solution | Count to two |
|---|---:|---:|
| Packed C | 250,625 | 133,269 |
| FD Triad | 102,972 | 57,134 |
| FD Auto | 102,648 | 56,919 |
| FD JCZ | 96,122 | 49,650 |
| rust_sudoku | 85,721 | 45,215 |
| RKCR7 | 77,875 | — |
| Tdoku | 100,024 | 55,237 |

#### First solution in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | RKCR7 | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p0 Kaggle | 100,000 | 0.230 | 0.668 | 0.408 | 0.407 | 0.895 | 0.743 | 0.802 |
| p1 Unbiased | 1,000,000 | 0.866 | 1.757 | 1.166 | 1.114 | 1.553 | 1.505 | 2.094 |
| p2 17 clues | 49,158 | 0.930 | 1.892 | 1.228 | 1.270 | 1.570 | 1.545 | 2.188 |
| p3 Top1465 | 1,465 | 2.350 | 4.202 | 4.532 | 4.195 | 4.952 | 5.292 | 4.433 |
| p4 Forum 1905 | 2,135,371 | 6.525 | 16.089 | 16.454 | 17.636 | 19.541 | 21.666 | 16.417 |
| p5 Forum 1905 11+ | 48,766 | 8.243 | 19.004 | 19.354 | 21.016 | 23.526 | 25.931 | 19.585 |
| p6 Forum 1106 | 375 | 13.279 | 29.209 | 29.315 | 26.210 | 28.694 | 31.800 | 32.118 |
| p7 Serg | 10,000 | 0.899 | 1.240 | 1.048 | 1.052 | 1.381 | 1.261 | 1.321 |
| p8 Generation | 500,000 | 0.112 | 0.227 | 0.172 | 0.151 | 0.461 | 0.316 | 0.234 |
| Weighted | 3,845,135 | 3.990 | 9.711 | 9.742 | 10.403 | 11.666 | 12.841 | 9.998 |

#### Count to two in µs per puzzle

| Set | Records | Packed C | FD Triad | FD Auto | FD JCZ | rust_sudoku | Tdoku |
|---|---:|---:|---:|---:|---:|---:|---:|
| p0 Kaggle | 100,000 | 0.225 | 0.636 | 0.406 | 0.408 | 0.854 | 0.759 |
| p1 Unbiased | 1,000,000 | 0.943 | 1.970 | 1.389 | 1.329 | 1.780 | 2.254 |
| p2 17 clues | 49,158 | 0.968 | 1.984 | 1.322 | 1.473 | 1.757 | 2.267 |
| p3 Top1465 | 1,465 | 3.377 | 6.299 | 6.666 | 7.007 | 8.051 | 6.559 |
| p4 Forum 1905 | 2,135,371 | 12.622 | 29.628 | 30.053 | 34.574 | 37.716 | 30.543 |
| p5 Forum 1905 11+ | 48,766 | 16.487 | 35.737 | 36.021 | 41.937 | 46.410 | 36.615 |
| p6 Forum 1106 | 375 | 28.483 | 56.650 | 57.206 | 78.850 | 84.072 | 58.393 |
| p7 Serg | 10,000 | 1.021 | 1.424 | 1.191 | 1.195 | 1.493 | 1.504 |
| p8 Generation | 500,000 | 0.113 | 0.229 | 0.174 | 0.153 | 0.461 | 0.236 |
| Weighted | 3,845,135 | 7.504 | 17.503 | 17.569 | 20.141 | 22.117 | 18.104 |

## Correctness and scope

The engines agreed record by record on all 3,845,135 inputs at each
supported limit. There were 486,451 unsatisfiable, 3,335,898 unique
and 22,786 multiple-solution records. Every first solution passed an
independent check of all clues, rows, columns and boxes. A puzzle with
several solutions can yield different valid first grids.

The public sets have guided development. The [independent checks](README.md#independent-checks)
include fresh generated puzzles with all three outcomes and a separate
exact-cover implementation. The results describe these versions and
compiler settings. Other workloads, CPUs and builds can change the ranking.
