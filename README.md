# A fast 9×9 Sudoku solver in C

This single-threaded C17 solver is a **candidate for the state of the art
on Apple silicon**. On an M3 MacBook Air, it was **2.37× to 2.82× as fast**
as the best alternative tested for each task on two hard Sudoku sets.

## How fast is it?

Every puzzle in these two sets has one solution. Finding it lets the
solver stop at the first valid grid. Proving uniqueness requires ruling
out every other solution.

We tested against fastdoku, rust_sudoku, Tdoku and, for first solutions,
RKCR7. We rotated the order of the solvers and kept the puzzle order
fixed. This solver finished first in **all five rounds** of each test.
The table shows median times per puzzle.

| [Tdoku set](https://github.com/t-dillon/tdoku) | Task | This solver | Fastest alternative | Speedup |
|---|---|---:|---|---:|
| p5 · 48,766 puzzles | Find a solution | **8.12 µs** | 22.89 µs · fastdoku Triad | 2.82× |
| p5 | Prove uniqueness | **16.40 µs** | 43.21 µs · fastdoku Triad | 2.63× |
| p6 · 375 puzzles | Find a solution | **12.85 µs** | 32.02 µs · rust_sudoku | 2.49× |
| p6 | Prove uniqueness | **28.29 µs** | 67.05 µs · fastdoku Triad | 2.37× |

Across all nine Tdoku sets, it processed **256,407 puzzles/s** searching
for one solution and **134,275 puzzles/s** classifying puzzles as having
zero, one or multiple solutions. It agreed with Tdoku on all 3,845,135
records for both tasks. Every returned first solution passed independent
checks against the clues and Sudoku rules.

**How far does the claim go?** The direct comparison above is the strongest
evidence. The full-corpus timings came from separate sessions on the same
Mac. We also used the public sets for tuning. Establishing a broader lead
would take independent runs on unseen hard puzzles and other CPUs.

[All results and raw data](engine/benchmarks.md) · [Benchmark method and solver design](engine/README.md)

## How it works

Consider the three boxes across the top of a grid. Each needs a 7, and
those three 7s must occupy different rows. There are only six ways to
assign the rows. Put a 7 anywhere in the top left box and just two
assignments remain.

The solver tracks those choices for every digit, horizontally and
vertically, in six 64-bit words. When a clue rules out a row assignment,
it can also eliminate cells and narrow the column choices. If a guess
is needed, the solver favors decisions that constrain both directions.

On Apple silicon, NEON instructions process three independent boxes at
once while applying the clues. After a guess, fewer boxes usually need
work. The solver updates them individually and keeps each recursive
state, including all 81 cells, to 160 bytes.

## Try it

With Make and a C17 compiler, run the included puzzles.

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
