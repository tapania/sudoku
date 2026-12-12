# Generalized Sudoku experiments

From the repository root, build the research executable separately from
the production solver. It accepts one flat puzzle per line, with dots
for blanks and symbols taken in order from
`123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ0`. Zero is the last symbol on
36×36. The valid widths are 1, 4, 9, 16, 25 and 36.

```sh
c++ -O3 -std=c++17 -Wall -Wextra research/general/solve.cpp -o /tmp/general-sudoku
printf '%s\n' '................' '11..............' | /tmp/general-sudoku 2 3000
```

Arguments are the mode and the time budget in milliseconds per board.
Output fields are elapsed ms, class, search iterations, conflicts analyzed,
total literals learned, then zero to two witnesses. Classes 0, 1 and 2 mean
unsatisfiable, unique and multiple. The clock is checked periodically.
`unknown` with a witness proves existence only.

| Mode | Locked candidates | Resolve earlier peer eliminations |
|---|---|---|
| 0 | Off | Off |
| 1 | On | Off |
| 2 | Off | On |
| 3 | On | On |

## What changes during learning

Each possible placement belongs to four exactly-one groups. Each group
has a bit mask. Deleting a candidate updates all four. An empty group is
a conflict. A singleton forces its last placement. Locked candidates
propagate when the remaining positions for a digit in one unit all lie
inside another unit. The solver records which alternatives had to vanish
to justify each inference.

The baseline uses conflict-driven clause learning with a first unique
implication point, activity branching, restarts and two watched literals.
The experiment changes the treatment of earlier decision levels.
Suppose placing a 7 at A removed the 7s at B, C and D. If a conflict
depends on all three deletions, it is sound to use the placement at A
as a single premise. A implies each deletion by an exactly-one group.
This is binary resolution followed by duplicate removal. Even a single
deletion can be replaced, which can **weaken** the resulting clause.
Resolving only earlier levels keeps the current-level asserting literal
intact. The replacement affects activity scores as well as clause length.

After the first solution, the solver blocks its selected placements
together. Root assignments can be omitted because they are already
forced. A second solution must differ in at least one of the others.
The blocking clause survives database pruning. If all selections were
forced at the root, uniqueness follows immediately.

## Exact counting and checks

The exact counters accept flat integer grids with zero for blank, supporting
arbitrary square-box sizes. All can take exponential time.

| Python module | Approach |
|---|---|
| [row_count](row_count.md) | Condition one row and sum sign orbits. This gives the best uniform bound here. |
| [count](counting.md) | Sum digit placements by parity, eliminating eligible affine digits. |
| [lift](lift.md) | Use joint affine coordinates, quadratic equations and small tables. Dense matrices can grow large. |
| [pairs](pairs.md) | Apply binary exclusions before splitting large residuals. |

The first three modules also accept space-separated grids on stdin.
The examples return 288, 288 and 3.

```sh
echo '0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0' | python3 research/general/count.py
echo '0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0' | python3 research/general/row_count.py
echo '0 0 0 4 0 4 0 2 0 0 4 3 4 3 2 1' | python3 research/general/lift.py
python3 -m unittest discover -s research/general
make
python3 research/general/check.py /tmp/general-sudoku ./sudoku
```

Python 3.10+ suffices. The last argument to the check is optional.
All four counters are checked on 67,594 grids. The two optional affine
filters are also tested in both settings. The suite includes all
65,536 subsets of one 4×4 completion, 2,000 seeded mixtures and 58
controls through 36×36. The 4×4 oracle enumerates all 288 completions
from independent row permutations. The optional 9×9 executable adds
135 classification comparisons from the repository. Every returned
witness is checked for clue preservation, unit validity and distinctness.

## Replay the measurements

The [affine experiments](lift.md#measurements-and-checks) use a constructed
family and a fresh sample of public puzzles. The first command needs only
Python. The second requires Z3 on the path and the public checkout at
`a8596ccaa29587c821c1ccf29225a66a7b4d5a13`. It checks input hashes and
the supplied solutions. Blank CSV fields mark unmeasured cases.

```sh
python3 research/general/lift_bench.py
python3 research/general/lift_bench.py /path/to/scaled-sudoku-instances
```

The [binary exclusion comparison](pairs.md#held-out-measurements) uses
chunk 0004 from the same revision and the C++ executable built above.
The output includes three timings per method and separate count checks
through 16×16.

```sh
python3 research/general/pair_bench.py /tmp/general-sudoku /path/to/scaled-sudoku-instances
```

### Classification

Use a checkout of [scaled-sudoku-instances](https://github.com/zayenz/scaled-sudoku-instances)
and the Z3 command-line executable. The script checks the puzzle sample
hashes and the sidecar solutions. It also accepts a directory containing
the same twenty flat puzzles and solutions per side in paired files
`base9`, `sol9`, …, `base36`, `sol36`.

```sh
python3 research/general/bench.py /tmp/general-sudoku /path/to/scaled-sudoku-instances
python3 research/general/bench.py /tmp/general-sudoku /path/to/scaled-sudoku-instances --extended
```

The standard run rotates the five modes across puzzles. The extended
run replays the 36×36 follow-up with 12 seconds per board. Use indices
11–20 in [extended.csv](extended.csv) for that comparison. The last ten
rows contain a separate mode 3 run on development boards 1–10. Results and
limitations are in the [research notes](../general-sudoku.md).
