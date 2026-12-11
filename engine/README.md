# Solver performance

## How it works

Each digit maps the three boxes of a band to three different rows. The
same rule holds for columns in a stack. Six 9-bit masks in one word store
the possible permutations. A 160-byte state holds six words and nine boxes.

A changed box applies naked and hidden singles once, then updates its two
permutation sets. Each local line must hold three different digits. Three
confined digits exclude the rest, and three available digits are mandatory.
Changed sets reschedule their boxes.

Search favors bands with few unresolved digits, then digits with two options.
A permutation and its complement partition the solutions. Every branch
removes at least one option. Once all six sets are fixed, both coordinates
of each digit in each box are fixed. The second distinct leaf proves
multiplicity. Skipping further deductions can increase search without
losing solutions.

## Profile and verify

Run `make profile PUZZLES=discovery/te3.tsv LIMIT=2 SECONDS_TO_SAMPLE=5`.
Use `LIMIT=1` for first solutions. `make events` counts exact operations.
The separate optimized build uses SIGPROF and debug symbols to estimate
CPU share by stage and source line. Tested on macOS ARM64 with atos.
Linux support uses addr2line. Line attribution is approximate after inlining.

In 1,551 T&E(3) samples, updating permutation sets took 34%, local singles
21%, projecting into boxes 20%, and copying 1%. On 1,065 Top1465 grids,
one local pass reduced passes per grid from 262 to 166. Search nodes rose
from 16.9 to 17.3 but counting time fell from 4.89 to 4.67 µs.
`make ablate` compares the two builds including CLI startup, parsing and output.

`make test` checks all 512³ packed triples against scalar rules and compares
both solve modes with an independent exact-cover solver. The extended ASan
and UBSan run passed 680 unsatisfiable, 5,931 unique and 1,315 multiple
records, including transformed puzzles and duplicates.

## ARM64 comparison

Median µs/grid on macOS ARM64, Apple Clang 21 and Rust 1.93, native CPU
optimization, one thread. Nine shuffled batch rounds after warm-up.
First includes grid construction. Counting stops at two. Parsing and
independent validation are outside the timer. Round VIII always constructs
witnesses. Each external entry is the fastest external median for that row
and task. Triad is fastdoku’s triad engine. RKCR7 supports first only.

| Corpus | Records | First | Fastest external first | Count to 2 | Fastest external count | Round VIII count |
|---|---:|---:|---|---:|---|---:|
| Top1465 last 1,065 | 1,065 | 3.097 | 4.600 triad | 4.670 | 6.599 triad | 17.266 |
| 17 clues | 1,000 | 1.425 | 1.714 RKCR7 | 1.515 | 1.904 rust_sudoku | 6.268 |
| Top1465 transformed | 1,065 | 3.283 | 4.424 triad | 4.690 | 6.578 triad | 16.995 |
| 17 clues transformed | 1,000 | 1.544 | 1.651 RKCR7 | 1.684 | 1.983 rust_sudoku | 6.539 |
| Repo T&E(3), development | 100 | 6.146 | 8.102 rust_sudoku | 11.839 | 19.049 rust_sudoku | 64.174 |


The first 400 Top1465 grids were used for development. Transformed grids
permute digits, rows and columns and may transpose the grid. These public
sets overlap prior research. The private holdout was untouched. Results
are machine-specific. See [all timings](arm64.csv) for variation and outliers.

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

```sh
python3 engine/summary.py < engine/arm64.csv
python3 engine/corpora.py "$RALLI" "$TOUNAISHOUTA" "$DIMITRI" "$PLB"
d=engine/build/data
sh engine/compare.sh "$FD" "$RK" "$RS" "$d/confirm" "$d/17" "$d/top95" \
    "$d/plb" "$d/dev" "$d/orig" "$d/te3" "$d/easy" > engine/build/local.csv
engine/build/compare "$d/confirm_iso" "$d/17_iso" "$d/te3_iso" > engine/build/iso.csv
python3 engine/summary.py < engine/build/local.csv
make sanitize
engine/build/sanitize "$d"/*
```
