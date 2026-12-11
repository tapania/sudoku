# Generalized Sudoku

The [C solver](../engine/sudoku.c) targets 9×9. Two ideas survive larger
boards. Matching gives exact local permutation support in polynomial time.
Partitioning the digits that cross a cut gives an exact counting algorithm,
although the number of partitions can still be prohibitive.

Write `n` for the box side, `s = n²` for the grid width, `N = n⁴` for
the cell count and `b` for the blanks. All asymptotics concern growing
boards. The measurements below come from separate exploratory prototypes.

## Keep the edges of possible permutations

In a horizontal band each digit maps the n boxes bijectively to the n
local rows. Connect a box to a row if at least one candidate cell supports
that digit there. Every legal assignment in this projection is a perfect
matching. Do the same for columns in each vertical stack.

1. Find a perfect matching. Failure rules out this branch.
2. Contract its matched pairs and direct remaining edges from the box
   side to the row side. Keep a remaining edge exactly when its endpoints
   lie in the same strongly connected component.
3. Remove cell candidates on unsupported lines. Revisit affected graphs.

An edge survives precisely when it belongs to the chosen matching or an
alternating cycle that can be flipped. This is the balanced case of
[Régin's AllDifferent filtering](https://mlanthology.org/aaai/1994/regin1994aaai-filtering/).
Different digits can still compete for the same cell.

| Cost | Explicit permutation list | Matching graph |
|---|---:|---:|
| Possibilities or edges per digit and band | n! | ≤ n² |
| Test all supports in one graph | O(n · n!) | $O(n^{5/2})$ |
| Sweep all 2n³ graphs | O(n⁴ · n!) | $O(n^{11/2})$ |

The graph bound uses Hopcroft–Karp and linear-time component detection.
Building projections from dense cell candidates can itself touch Θ(n⁶)
bits. A sweep can enable more sweeps. Neither bound includes search.

Two other rules scale directly. A local line with n cells must reserve them
all when n digits are confined there. More than n is a contradiction.
For scheduling, group boxes (i, (i + j) mod n) for fixed j. Each group
touches each band and stack once, so its n visits have independent inputs.

## Counting by cutting between boxes

Give each rectangle the exact sets of digits required in each row and
column segment. Initially every set contains every digit. Split the stacks
as evenly as possible. For each row, choose which of its required digits
go left, respecting the width and givens. The rest go right. All boxes and
columns lie on one side, so the two subproblems are independent once those
sets are fixed. Within one stack, split bands using column sets instead.

Every completion chooses exactly one partition σ. Conversely any pair of
child completions for that partition joins to a legal parent. Hence

$$
Z(P)=\sum_{\sigma} Z(L_\sigma) Z(R_\sigma).
$$

In a single box each cell must be the unique intersection of its row and
column sets. Check that the digits are distinct and agree with the clues.
For classification, cap sums and products at two.

A rectangle of area A has at most 2ᴬ partitions. For power-of-two n, along
a path the areas sum to less than 2N. Exploring both children contributes
only a polynomial factor in the depth-O(log N) tree of geometric cuts.
This gives $O^*(4^N)$ time, where $O^*$ hides polynomial factors. For other n,
rounding a cut to whole boxes adds at most O(n³) area per level relative
to halving. The bound becomes $2^{2N + O(n^3 \log n)}$. A depth-first
implementation that streams choices uses polynomial space. The prototype
materialized some choice lists.

More usefully, let W be the maximum path sum of the numbers of ambiguous
row-digit or column-digit decisions at cuts after sound pruning. With
polynomial work per partition and balanced cuts the bound is $O^*(2^W)$.
There is no evidence here that W is sublinear in general.

## What survived measurement

Twenty public [base puzzles](https://github.com/zayenz/scaled-sudoku-instances)
per size. For 9, 16 and 25 use files 1–20 in chunk 0001. For 36 use files
1–10 in each of chunks 0001 and 0002. Each column adds a rule and iterates
to a fixed point. Entries sum the remaining candidates beyond one per cell
across the 20 boards. The final column counts solved boards.

| Grid | Naked and hidden singles | + locked candidates | + matching | + line capacity | Solved |
|---|---:|---:|---:|---:|---:|
| 9×9 | 1,265 | 1,020 | 1,020 | 977 | 8 |
| 16×16 | 11,085 | 10,319 | 10,312 | 9,958 | 0 |
| 25×25 | 31,436 | 29,862 | 29,826 | 29,725 | 0 |
| 36×36 | 51,746 | 49,374 | 49,329 | 48,874 | 0 |

All reference solutions survived. Locked candidates did most of the work.
The extra matching pass alone removed just 7 candidates on 16×16.
These counts do not measure throughput.

For a first cut, a row with u digits possible on both sides and k open
places on the left contributes at most binomial(u, k) choices. Sum the
base-two logs over rows and take the cheaper of the horizontal and
vertical cuts. After all rules, the median estimates were 6.8, 73.1,
191.1 and 332.1 bits respectively. They ignore compatibility across rows.
Even the 16×16 estimate discourages unconditional partition enumeration.

The matching filter agreed with explicit enumeration on all graphs through
4×4 and 2,000 sampled 5×5 and 6×6 graphs. The split counter agreed with
independent counts on 65,536 clue subsets of one 4×4 solution and 10,000
random 4×4 boards. With propagation it also passed 240 mostly filled or
contradictory controls through 36×36. The unfiltered run was stopped at
25×25. These checks cover correctness on samples, not scaling.

## Decision versus counting

After checking the clues, every legal placement covers four requirements
(cell, row-digit, column-digit and box-digit). There are 4b requirements.
A cover with at most b placements must cover each exactly once. Applying
the [Koana–Kumabe–Nederlof preprint](https://arxiv.org/abs/2612.05927)
for set size four would give decision time

$$
2^{O(b\log\log b/\sqrt{\log b})}\,\mathrm{poly}(N).
$$

A polynomial number of decision calls recovers a witness and checks for
another by excluding each chosen placement in turn. This argument gives
no such bound for unrestricted counting. The C engine does not implement
the preprint's algorithm. The split bound improves on enumerating all
permutations independently, with no claim of a new complexity record.

## Transfer to 9×9

[Chen, Mao and Zhang](https://arxiv.org/abs/2612.05587) and
[Kundu et al.](https://arxiv.org/abs/2612.10660) use canonical choices to
retain a representative solution. Choosing one representative alone can
break a uniqueness test. A simple Sudoku symmetry lets us recover the
second witness exactly.

If m ≥ 2 digits never occur in the givens, permuting them preserves every
clue. Each completed grid contains every symbol, so its orbit has m!
distinct solutions. First establish existence. Then a single transposition
gives the second witness. This elementary symmetry argument applies at
any size. It does not require the papers' sparsification algorithms.

The [9×9 implementation](../engine/sudoku.c) uses this only when asked
for up to two solutions. A uniquely solvable puzzle can never trigger it.
The choice of second witness may differ from ordinary depth-first search.

### Timing and replay

Compared with [ecc98d4](https://github.com/tapania/sudoku/tree/ecc98d4)
on ARM64 with Apple Clang 21. The new build also detects repeated
permutation offsets with packed bit operations. The table shows median
µs per classification including both witnesses, across four link orders
with 13 alternating timed batches each. Parsing and checks were untimed.

| Input | Grids | Before | After |
|---|---:|---:|---:|
| Remove two symbols from T&E(3) puzzles | 3,600 | 2.580 | 2.406 |
| Remove two symbols from completed grids | 3,600 | 0.778 | 0.652 |
| Unmodified additional T&E(3) puzzles | 400 | 11.908 | 11.880 |

The first two rows deliberately trigger the symmetry rule. The last row
does not. On separate single-build first-solution runs, 49,151 17-clue
puzzles took 1.101 → 1.102 µs and 1,465 MagicTour puzzles took
2.709 → 2.647 µs. Small differences varied with binary layout.

To regenerate the two constructed sets from the repo root, use a checkout
with the baseline commit in its history. The standard bench runs nine
rounds in one link order.

```sh
make
python3 - <<'PY'
from itertools import combinations
from pathlib import Path
from subprocess import check_output

Path("engine/build").mkdir(exist_ok=True)

source = "data/te3.tsv"
solved = check_output(["./sudoku", "--first", source], text=True)
for name, text in [("stripped", Path(source).read_text()), ("completed", solved)]:
    with open("engine/build/" + name + ".txt", "w") as out:
        for record in text.splitlines():
            grid = record.split()[-1]
            for pair in combinations("123456789", 2):
                print("".join("." if d in pair else d for d in grid), file=out)
PY
make bench BASELINE=ecc98d4 PUZZLES=engine/build/stripped.txt
make bench BASELINE=ecc98d4 PUZZLES=engine/build/completed.txt
```

Other trials did not justify changes. The minimum-degree rule from
[container construction](https://arxiv.org/abs/2612.05927) motivated
breaking ties by how many bands still had a choice for each digit. This
proxy gave no consistent gain. Skipping unchanged projections cut visits
from 196,878 to 168,845 on 400 hard first solutions but left time flat.
The converse capacity rule (three possible digits for three cells)
also cost more than it saved. The matching criterion for
[partial Sudoku rectangles](https://arxiv.org/abs/1107.2634) assumes a
specific clue geometry, so it cannot certify arbitrary partial boards.
