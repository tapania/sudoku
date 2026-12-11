# Solver performance

See [the full Tdoku comparison](TDOKU.md) for the latest timings,
the hard-puzzle profiles and the native ARM cross-check.

## How it works

Each digit maps the three boxes of a band to three different rows. The
same rule holds for columns in a stack. Six 9-bit masks in one word store
the possible permutations. The 168-byte state on ARM64 holds six words,
nine boxes and a one-byte estimate per box. Initialization combines clues
within a box before updating its two bands.

Each sweep processes three groups of three boxes. Boxes in a group share
neither a band nor a stack. They can apply singles, update their two
permutation sets and merge all pending flags once. Three digits confined
to one local line fill its three cells and exclude every other digit.

Search scores a band by its unresolved digit count plus twice the sum of
the two smallest open-digit estimates among its boxes. The singles pass
updates these estimates. They can lag behind propagation and affect only
the order of search. Within a band, digits with two options come first.
A permutation and its complement partition the solutions. Every branch
removes at least one option. Once all six sets are fixed, both coordinates
of each digit in each box are fixed. Normally a second leaf proves
multiplicity. If two digits are absent from the clues, exchanging them
in the first solution provides a second witness immediately. The
`SYMMETRY` counter records how often this shortcut succeeds.

## Profile and verify

Run `make profile PUZZLES=data/te3.tsv LIMIT=2 SECONDS_TO_SAMPLE=5`.
Use `LIMIT=1` for first solutions. `make events` counts exact operations.
The separate optimized build uses SIGPROF and debug symbols to estimate
CPU share by stage and source line. Tested on macOS ARM64 with atos.
Linux support uses addr2line. Line attribution is approximate after inlining.

On Tdoku p6, local singles took 28% of 1,116 CPU samples, box projection
25%, queue handling and recursion 19%, and band updates 17%.
`make ablate` compares one local pass with repeated passes, including CLI
startup, parsing and output. `make bench` times both limits with witnesses
against Git revision `a8afed6`. Set `BASELINE` to another compatible commit.
Both targets accept `PUZZLES=path`. The benchmark requires Git history.

`make test` checks queue merging, single-digit permutations, all 512³
packed triples and both limits against independent exact cover. The
ASan and UBSan run on the bundled tests passed 1,006 unsatisfiable, 1,146
unique and 1,823 multiple records, including transformations and duplicates.

## Earlier ARM64 comparison

Baseline before the [digit symmetry change](../research/general-sudoku.md#transfer-to-99).
Median µs/grid, macOS ARM64, Apple Clang 21 and Rust 1.93, native CPU,
one thread. Nine shuffled batch rounds after warm-up. First includes
grid construction. Counting stops at two and omits witnesses. Parsing
and independent validation are outside the timer. External is the best
external median per corpus and task. RKCR7 supports first only.

| Corpus | Task | Packed | a8afed6 | External |
|---|---|---:|---:|---:|
| T&E(3), 400 additional grids | First | 6.385 | 8.169 | 9.657 rust_sudoku |
| | Count | 11.989 | 14.832 | 21.560 rust_sudoku |
| Top1465, last 1,065 | First | 2.527 | 3.332 | 4.672 fastdoku triad |
| | Count | 3.830 | 4.953 | 6.667 fastdoku triad |
| 17 clues, 1,000 grids | First | 1.086 | 1.526 | 1.734 RKCR7 |
| | Count | 1.165 | 1.618 | 1.945 rust_sudoku |

The 100 included T&E(3) puzzles are every fifth grid starting with the
first in [Berthier’s Sample500](https://github.com/denis-berthier/Sudoku-classif/blob/main/mith-158276-TE3/Sample500/puzzles.txt).
The remaining 400 were first timed after selecting the new solver.
These are public, related puzzles. Other sets were previously exposed.
[Raw measurements](arm64.csv) include all rounds, variants and outliers.

## Replay

Run the summary with Python alone. For a fresh comparison set the shell
variables below to local checkouts. The harness requires Cargo and Rust.

| Argument | Repository | Revision |
|---|---|---|
| FD | [fastdoku](https://github.com/rocketbombs/fastdoku) | 93250e411ae862cded2a21f8ebd397882485458b |
| RK | [autoresearch-sudoku](https://github.com/Rkcr7/autoresearch-sudoku) | 6572d08a00a1fb6938b0cc493d22772f8f903fed |
| RS | [rust_sudoku](https://github.com/Emerentius/sudoku) | b3f8f46945fe3ac78e49d32162e8ef7ed12a99c6 |
| RALLI | [Top1465](https://github.com/ralli/sudoku) | 7ebf82d4a1748797c4eeb610da35f2e5c4b7d36d |
| TOUNAISHOUTA | [17 clues](https://github.com/tounaishouta/Sudoku) | 9a7d3d6deead5ca1a4a0c987b789556b7797a579 |
| DIMITRI | [Top95 and Easy50](https://github.com/dimitri/sudoku) | f71352458f1491482d69cc2799edc7d02e1e2e52 |
| PLB | [PLB](https://github.com/attractivechaos/plb) | ca35a7dfb2a235fa00fce58f7d1d426d69c6123a |
| CLASSIF | [T&E(3)](https://github.com/denis-berthier/Sudoku-classif) | Sample500 file blob d3fd2387f1096822a421bb75b45777cdf19023c2 |

```sh
python3 engine/summary.py < engine/arm64.csv
python3 engine/corpora.py "$RALLI" "$TOUNAISHOUTA" "$DIMITRI" "$PLB" "$CLASSIF"
d=engine/build/data
sh engine/compare.sh "$FD" "$RK" "$RS" "$d/extra400" "$d/confirm" "$d/17" \
    "$d/top95" "$d/plb" "$d/dev" "$d/orig" "$d/te3" "$d/easy" \
    "$d/confirm_iso" "$d/17_iso" "$d/te3_iso" > engine/build/local.csv
python3 engine/summary.py < engine/build/local.csv
make sanitize
engine/build/sanitize "$d"/* data/edges.tsv
```
