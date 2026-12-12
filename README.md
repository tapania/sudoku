# A fast 9×9 Sudoku solver in C

This single-threaded C17 solver had the **fastest median time in all
36 comparisons** we ran across nine Tdoku datasets, two tasks and
two CPUs. We measured both finding one solution and counting up to two
on an Apple M3 MacBook Air and an AMD Ryzen AI 9 HX 370.

On the largest hard set, with 2.14 million puzzles, it found a solution
in **6.41 µs on the M3** and **6.52 µs on the Ryzen**. That was 2.98×
and 2.47× as fast as the closest competitor on each machine.

## Benchmark results

We tested [fastdoku](https://github.com/rocketbombs/fastdoku) in three
configurations (FD Triad, FD Auto and FD JCZ), [Tdoku](https://github.com/t-dillon/tdoku),
[rust_sudoku](https://github.com/Emerentius/sudoku) and, for first
solutions, [RKCR7](https://github.com/Rkcr7/autoresearch-sudoku).
We ran one solver at a time, rotating the solver order and keeping
the puzzle order fixed.

### Throughput in puzzles per second

| CPU | First | Best other | Speedup | Count | Best other | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| Apple M3 | **256,441** | 86,564 · FD Triad | 2.96× | **135,012** | 48,240 · FD Triad | 2.80× |
| Ryzen AI 9 HX 370 | **250,625** | 102,972 · FD Triad | 2.43× | **133,269** | 57,134 · FD Triad | 2.33× |

Across all 3,845,135 records, **First** includes returning a completed
grid whenever one exists. **Count** classifies each puzzle as having
zero, one or multiple solutions. Each rate uses one fixed solver over
all nine sets. Higher is better.

### Hard sets in µs per puzzle

| Task | M3 | Best other | Speedup | Ryzen | Best other | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| p5 · First | **8.09** | 22.49 · FD Triad | 2.78× | **8.15** | 18.92 · FD Triad | 2.32× |
| p5 · Unique | **16.27** | 42.32 · FD Triad | 2.60× | **16.40** | 35.46 · FD Triad | 2.16× |
| p6 · First | **12.81** | 31.92 · rust_sudoku | 2.49× | **13.07** | 26.14 · FD JCZ | 2.00× |
| p6 · Unique | **28.11** | 67.05 · FD Triad | 2.39× | **28.66** | 56.68 · FD Triad | 1.98× |

Every puzzle in p5 and p6 has one solution. **Unique** measures the
time to rule out a second solution. The table shows medians of five
complete passes per solver and task. Lower times are better. Speedups
use unrounded times.

### Speedup over the fastest alternative on each set

| Set | Puzzles | M3 first | Ryzen first | M3 count | Ryzen count |
|---|---:|---:|---:|---:|---:|
| p0 Kaggle | 100,000 | 2.65× | 1.77× | 2.86× | 1.80× |
| p1 Unbiased | 1,000,000 | 1.95× | 1.29× | 2.17× | 1.41× |
| p2 17 clues | 49,158 | 1.93× | 1.32× | 2.11× | 1.37× |
| p3 Top1465 | 1,465 | 2.40× | 1.79× | 2.41× | 1.87× |
| p4 Forum 1905 | 2,135,371 | 2.98× | 2.47× | 2.80× | 2.35× |
| p5 Forum 1905 11+ | 48,766 | 2.79× | 2.31× | 2.61× | 2.17× |
| p6 Forum 1106 | 375 | 2.46× | 1.97× | 2.45× | 1.99× |
| p7 Serg | 10,000 | 1.33× | 1.17× | 1.31× | 1.17× |
| p8 Generation | 500,000 | 1.20× | 1.36× | 1.20× | 1.36× |

These ratios use three complete passes per solver and task in a
separate run. A value of 2× means this solver took half as long as
the fastest alternative for that particular set, task and CPU.

The smallest lead was **1.17× on p7** on the Ryzen. All solvers agreed
on every classification at their supported limits. We checked every
returned first solution against the clues and Sudoku rules.

**Scope of the results.** The nine public sets overlap and helped guide
optimization. Tdoku used native AVX-512 on AMD and sse2neon on the Mac.
The ranking applies to these builds and machines. Independent runs on
unseen puzzles and other CPUs would test how broadly it holds.

[All solver timings and raw data](engine/benchmarks.md) · [Reproduce the benchmarks](engine/README.md)

## How it works

[Open Sudoku Lab](index.html) by downloading the file and opening it
in a browser. It runs offline. Play the C solver in slow motion, click
a cell to inspect its candidates, or try crossing out the six patterns
by hand. You can also generate a unique puzzle, enter your own or
print a worksheet. [Browser build and tests](web/README.md)

Consider the three boxes across the top of a grid. Each needs a 7,
and the three 7s must occupy different rows. There are only six ways
to assign those rows. Put a 7 anywhere in the top left box and just
two assignments remain.

The solver tracks those choices for every digit in both directions
using six 64-bit words. Ruling out a row assignment can eliminate
cells and narrow the column choices. When a guess is needed, the
solver favors decisions that constrain both directions. Each
recursive state fits in 160 bytes, including candidates for all
81 cells.

On Apple silicon, NEON processes three independent boxes at once
while applying the clues. On compatible x86 CPUs, AVX-512 loads
clues across nine boxes, scores six possible branching bands together
and decodes the final grid. After a guess the solver updates individual
boxes, since only a few usually change.

## Try it

With Make and a C17 compiler, run the included puzzles. The default
build targets the local CPU. We used GCC 15 on the Ryzen and Apple
Clang 21 on the Mac.

```sh
make
./sudoku data/puzzles.tsv
./sudoku --first data/te3.tsv
```

Pass a file or pipe puzzles to standard input. Each line contains 81
digits or dots. Use `0` or `.` for blanks. An optional name and a tab
can precede the grid.

By default, the solver prints `UNSAT`, `UNIQUE` or `MULTIPLE`, followed
by up to two distinct solutions. With `--first` it prints `SOLVED` and
one grid, or `UNSAT`.

[C API](engine/sudoku.h) · [Source](engine/sudoku.c) · [Generalized Sudoku](research/general-sudoku.md) · [Research notes](HISTORY.md)
