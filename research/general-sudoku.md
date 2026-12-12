# Generalized Sudoku

The [production solver](../engine/sudoku.c) targets 9×9. The
[generalized experiments](general/README.md) cover three different goals.
Search classifies puzzles through 36×36, parity gives a tighter bound for
exact counting, and matching filters locally impossible placements.

Write `n` for the box side, `s = n²` for the grid width, `N = n⁴` for
the cell count and `b` for the blanks. All asymptotics concern growing
boards.

## Classification with conflict learning

The [research solver](general/README.md) maintains four exactly-one groups
per placement. It can replace several earlier candidate eliminations in a
conflict with the placement that implied them. For example, choosing a 7
in a row excludes every other 7 there. Citing that single choice instead
of three exclusions saves space but can weaken the learned constraint.
This is standard resolution. The experiment asks whether doing it eagerly
pays for itself in Sudoku.

We used the same twenty public puzzles per size described below. The first
ten were development inputs. The last ten were reserved for this comparison,
although all twenty appeared in the earlier propagation study. The task
was to classify each board and return up to two witnesses. Every returned
grid matched its public solution and passed an independent Sudoku check.

[Three-second run](general/confirmation.csv), ten boards per size. The
first two columns are median milliseconds to finish. For the larger
boards the entries are **finished classifications / boards with a witness**.
A timeout with one witness leaves uniqueness open.

| Configuration | 9×9 ms | 16×16 ms | 25×25 | 36×36 |
|---|---:|---:|---:|---:|
| 0 · conflict learning | 0.048 | 2.40 | 1 / 1 | 0 / 0 |
| 1 · add locked candidates | 0.062 | 2.14 | 1 / 1 | 0 / 1 |
| 2 · resolve peer eliminations | 0.048 | 1.40 | 4 / 5 | 2 / 2 |
| 3 · both changes | 0.060 | 1.39 | 3 / 5 | 1 / 2 |
| Z3, pairwise SAT encoding | 9.85 | 29.14 | 1 / 5 | 0 / 5 |

On 25×25 the mean number of learned literals per analyzed conflict fell
from 63.9 to 20.9 between modes 0 and 2, pooling all conflicts including
timeouts. On 36×36 it fell from 62.0 to 20.5. The change also affects
branching activity. The ablation measures their combined effect. Adding
locked candidates to mode 2 produced no convincing further gain.

The three-second limit censored most large runs. We extended it **after**
seeing those results. In the [12-second follow-up](general/extended.csv)
on the same ten 36×36 boards, all three configurations proved uniqueness
on the same nine. Median times over all ten, charging the limit for timeouts,
were 4.69 s for mode 2, 6.61 s for mode 3 and 8.48 s for Z3. Mode 2 and
Z3 found witnesses on all ten. A separate mode 2 rerun of board 18 with
60 seconds available proved uniqueness in 12.06 s after 243,658 conflicts.
The original timeout stays in the table. On development boards 1–10,
mode 3 separately finished all ten in 2.97–8.80 s.

Apple ARM64, Apple Clang 21, C++17 with `-O3`, Z3 4.15.4. One trial per
board and configuration. C++ timing starts after reading a line and
includes initialization, search and witness reconstruction. The independent
[Z3 check](general/z3check.py) includes Python encoding and process startup
and uses a fresh process for the blocking query. C++ reuses learned clauses.
The Z3 numbers measure that particular workflow, especially on small boards.
Verification is outside both timers. Other jobs overlapped parts of the
runs, including the three concurrent follow-up processes. The replay script
runs them sequentially. This small, previously exposed sample cannot
establish a solver ranking. A useful next test would compare against
incremental SAT and a constraint solver on fresh puzzles, timing first
witness and uniqueness separately.

## Counting without enumerating cuts

The [row-conditioned counter](general/row_count.md) gives a polynomial-space
bound of $O^*(2^{N-4s+4n})$ for all box sides. It combines assignments of
one row in a permanent and groups equivalent sign patterns on completely
blank rows. This improves the [two-parity bound](general/counting.md)
of $O^*(2^{N-2s+2n-1})$ in this repository. Both remain exponential.

The two methods enforce odd coverage on only
the free blank coordinates of the unit incidence matrix. The total
number of placements is exactly the number of blanks, so every odd
coverage is one. A second parity check reduces each digit's contribution
to permanents of matrices of order at most $n$. The two-parity implementation
can also eliminate digits with at most two possible positions in every
missing unit by binary linear algebra. If all digits qualify, its count
takes polynomial time.

These are reference implementations for checking the mathematics,
separate from the timed search above.

## Counting with joint affine coordinates

The [joint counter and proof](general/lift.md) enforce all four families
of parity equations at once. Quadratic constraints eliminate impossible
combinations of placements. A change of basis also reveals small tables
of interacting choices on a [family of overlapping switches](general/lift.md#linked-switches).
The implementation counts that family in polynomial time.

On ten new 9×9 puzzles, the quadratic reduction settled seven before
branching, including four solved by singles. On ten 16×16 puzzles it
settled none. The [measurements](general/lift.md#measurements-and-checks)
distinguish those public samples from the deliberately sparse examples.

The [binary exclusion experiment](general/pairs.md) then tested all
positive candidate assumptions together on a separate sample. Exchanging
conflicts between probes left zero free bits on ten of ten 16×16 boards,
compared with four for probes alone. Independent C++ classification
confirmed all ten answers. Neither method resolved any of the twenty
larger boards in this sample.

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
