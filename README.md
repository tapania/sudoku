# Sudoku

A C17 solver for standard 9×9 Sudoku. It finds a solution, proves uniqueness,
or returns two different solutions when a puzzle has more than one.

```sh
make sudoku                         # Clang or GCC
./sudoku puzzles.tsv                # classify each puzzle
./sudoku --first discovery/te3.tsv   # stop at the first solution
```

Read from a file or stdin. Each line contains 81 digits or dots, optionally
preceded by a name and a tab. Use `0` or `.` for blanks. Output is `UNSAT`,
`UNIQUE`, `MULTIPLE`, or `SOLVED` in first-solution mode, followed by any grids.

The [solver](engine/sudoku.c) tracks six ways a digit can cross three boxes.
It rules out impossible placements with bit operations and searches the
remaining choices. See the [C API](engine/sudoku.h) and [benchmarks](engine/README.md).

```sh
make test                           # compare with independent exact cover
make sanitize                       # run with ASan and UBSan
make profile PUZZLES=puzzles.tsv    # count operations and sample CPU time
make ablate                         # time one local pass vs repeated passes
```

The other directories preserve earlier experiments. See the [research audit](AUDIT.md)
for their results and limitations. The historical template solver builds with `make solver`.
