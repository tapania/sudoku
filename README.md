# Sudoku

A C17 solver for 9×9 Sudoku. It reports whether a puzzle has zero, one or
multiple solutions and prints up to two completed grids.

```sh
make                              # Clang or GCC
./sudoku data/puzzles.tsv         # classify each puzzle
./sudoku --first data/te3.tsv     # stop at the first solution
```

Pass a file or pipe puzzles to stdin. Each line contains 81 digits or dots,
optionally preceded by a name and a tab. Use `0` or `.` for blanks.

The [solver](engine/sudoku.c) tracks six ways a digit can cross three boxes.
It processes independent boxes together and searches the remaining choices.

```sh
make test       # packed operations and independent exact cover
make sanitize   # ASan and UBSan
make bench      # compare against a8afed6 or BASELINE=<revision>
make profile    # operation counts and sampled CPU time
make ablate     # compare one local pass with repeated passes
python3 engine/tdoku.py > results.csv  # full Tdoku comparison
```

[Tdoku results](engine/TDOKU.md) cover all nine datasets, including
the 2,135,371 records in the largest forum collection.

[C API](engine/sudoku.h) · [Benchmarks and profiling](engine/README.md) · [Generalized Sudoku](research/general-sudoku.md) · [Research history](HISTORY.md)
