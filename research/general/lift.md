# Joint parity and quadratic characters

[`lift.py`](lift.py) counts every completion of a square-box Sudoku.
It has two useful features. Quadratic equations can force values left
open by parity. A change of coordinates can expose small interactions even
when many choices are linked. The [linked switches](#linked-switches)
below give a family where the latter leads to polynomial time.

This is an experimental alternative to [`count.py`](count.py).
See also the [row-conditioned bound](row_count.md) and the
[binary exclusion experiments](pairs.md). This approach uses finite
binary character sums inspired by quadratic phases. It makes no claim
about a theta correspondence, novelty or a general complexity improvement.

## From Sudoku to a binary affine space

Remove clue conflicts, propagate all singleton groups and reject an empty
group. Each remaining placement has a binary variable. There are four
families of exactly-one groups, for cells and for each missing digit in a
row, column or box. Each family has one group per remaining blank, and
each placement occurs exactly once in each family.

Require each group sum to equal one in $\mathbb F_2$. Elimination either
proves inconsistency or expresses all candidates as affine forms $f_i(z)$
on $D$ free bits. This parameterization is bijective onto the parity
solutions. It may still allow three or more selections from a group.

Two reductions preserve all Sudoku completions.

* **Local test.** To select a form $f$, impose $f=1$ and set every peer
  of every occurrence of $f$ to zero. If these affine equations are
  inconsistent, impose $f=0$. Two occurrences in the same group make
  $f$ its own peer. This test uses no quadratic matrix.
* **Quadratic lift.** Require $f_i f_j=0$ within each group. It suffices
  to use all pairs except those involving the last member. If the others
  contain at most one selection, odd parity determines the last member
  correctly. Expand with $z_i^2=z_i$ and eliminate the degree-two
  monomials first. Each remaining affine row holds on every completion.
  A constant one equated to zero proves impossibility.

Substitute the new affine equations and repeat until the dimension stops
falling. A consistent lifted matrix alone does **not** certify existence.
The formal pair variables might fail to equal the products of the bits.
The counter always enforces the actual products or the original groups.

## Evaluating the residual

**Small tables.** Count occurrences of each nonzero linear part of the
candidate forms, grouping complementary forms together. Greedily take
independent directions in descending frequency. They span all $D$ bits
because the parameterization is injective. Express every form in this
new basis, retaining its constant. This invertible change preserves counts.

For each group, tabulate its exactly-one indicator on its support. Groups
of size at most two are already exact by parity. To remove a bit, multiply
all tables containing it and sum the product over both bit values. Other
tables factor out of the sum. A free bit contributes two. The final scalar
is the count by repeated distributivity. The code only tries this shortcut
above six bits with at most four entries per group, before building the
quadratic matrix. It abandons the attempt if an initial table needs more
than three bits or no bit can be removed within that limit. The original
system remains available.

**Quadratic phases.** After quadratic reduction, it suffices to enforce
exactness in any one family. That fixes the total number of selected
placements to the number of blanks. Each other family partitions the same
selections into that many positive odd counts, so every count is one.

For three or four candidates, the parity of the number of selected pairs
distinguishes weight one from weight three. Pairs involving the last member
contribute zero in total because the other members have even sum whenever
the last is selected. Thus a single XOR of the remaining products suffices.
Larger groups retain individual products. Take the smallest row basis
among the four resulting systems, with polynomials $q_1,\ldots,q_r$ on $d$
remaining bits. The exact count is

$$
2^{-r}\sum_{\lambda\in\mathbb F_2^r}
\sum_{z\in\mathbb F_2^d}(-1)^{\sum_j\lambda_j q_j(z)}.
$$

For a fixed $z$ with a nonzero equation, toggling its coefficient cancels
the contributions in pairs. A satisfying $z$ contributes $2^r$ before
normalization. For each phase containing $xy$, write the exponent as
$xy+xA+yB+C$, where $A,B$ are affine and $A,B,C$ omit $x,y$. Summing
over $x$ forces $y=A$ and gives $2(-1)^{AB+C}$. The new exponent is
still quadratic. A final nonconstant linear phase sums to zero. A constant
phase contributes its sign times the remaining cube size. All arithmetic
is exact. Intermediate sums can be negative.

For example, the 4×4 grid `...4 / .4.2 / ..43 / 4321` has two parity
bits and one independent quadratic equation. The two phase sums are
4 and 2, yielding three completions.

**Fallback.** The implementation evaluates phases for $r\le\min(6,d)$.
Otherwise it fixes one nonconstant candidate to zero or one and adds the
two counts. Each child has at most $d-1$ bits. The split is exhaustive
and disjoint. Thus the time is $O^*(2^D)$ and the space is polynomial,
with potentially expensive quadratic matrices and recursive calls. Here
$D$ counts free **placement** bits and can exceed the number of blanks.
Use the C++ solver for routine classification.

## Linked switches

This construction tests the coordinate change against an independent
recurrence. It deliberately gives the solver a sparse problem. No part
of the solver checks for this construction.

Let the box side $n\ge4$ be a power of two, with grid width $s=n^2$.
Use zero-based indices written as pairs in base $n$. In row $(a,b)$ and
column $(c,d)$ put the symbol $(b\oplus c,a\oplus d)$, where $\oplus$
is bitwise XOR. Varying the row, column or the two within-box indices
runs through all symbols once. Write $\tau(a,b)=(b,a)$. The cell
$(v,\tau(v))$ has symbol zero and lies in the box indexed by $v$.

Set $m=3n/4$. For each band $a=0,\ldots,n-1$, append these $m$ distinct
row vertices to a path in order of increasing $i=0,\ldots,m-1$.

$$
k=(i-a)\bmod m,\qquad v=(a,4\lfloor k/3\rfloor+(k\bmod 3)).
$$

For each consecutive pair $u,v$, erase the four intersections of rows
$u,v$ and columns $\tau(u),\tau(v)$. The path has $L=nm$ vertices and
$3L-2$ blanks. Consecutive rectangles share one diagonal cell.

* Within a band only the second row index changes. Between bands only
  the first changes, since the next band starts at the preceding band's
  last within-band index. Each rectangle meets just the two endpoint
  boxes. Each box contains one diagonal and one off-diagonal cell of
  that rectangle.
* The off-diagonal cells of an edge have the same nonzero symbol,
  its label. Within a band the low two bits of the changing index cycle
  through 0, 1, 2. Consecutive XOR differences cycle through 1, 3, 2.
  The rotation preserves this cycle across the intervening band step.
  Band steps change the other symbol coordinate and are at least three
  edges apart. Thus labels one or two edges apart always differ.
* At a vertex, the missing symbols of its row, corresponding column and
  box are zero and the incident labels. For an off-diagonal cell the row
  and column lists intersect in exactly zero and its own edge label.
  Each label must either stay in both off-diagonal cells or move to both
  diagonals of its edge. Both orientations respect the boxes. Adjacent
  moves compete for their shared diagonal. Every set of nonadjacent moves
  fills all remaining holes with zero in exactly one way.

Consequently $T_L=T_{L-1}+T_{L-2}$ by leaving the first vertex alone or
pairing it with the second, with $T_0=T_1=1$. The answer is $F_{L+1}$.

**Why the code finds the path.** The two possible positions for each
incident label in its row and column force the same switch bit $x_e$ at
both ends even under parity alone. Zero is determined by the cell
equations. Its diagonal form at an interior vertex is
$1+x_{e-1}+x_e$. All zero-symbol group parities then hold automatically.
Hence $D=L-1$. Each edge direction occurs in both off-diagonal cells
twice per cell and on both diagonals. A sum of two adjacent directions
occurs on just one diagonal. Each placement is counted in four groups,
so the frequency rule selects the independent edge directions first.
The only nonlinear constraints left are $x_{e-1}x_e=0$. Every table
involves at most two neighboring bits, and eliminating any bit in a path
leaves a shorter path or disjoint paths. The implementation therefore
finishes in polynomial time on this family.

The earlier permanent counter has to process the zero symbol because
interior rows have three possible positions for it. Even in the first
sign term it computes a permanent of order $m$ in each band, looping over
$2^{m-1}$ sign choices for each. This comparison concerns the two
implementations here. The path also admits elementary direct dynamic
programming once its structure is known.

## Measurements and checks

[Raw timings](linked.csv) on an M3 MacBook Air with Python 3.13.12.
The numbers are median milliseconds for one board per size after one
warmup and six timed calls, alternating method order where both ran.
Each call includes validation, construction and exact counting. Input
generation and the recurrence check are outside the timer.

| Width | Blanks | Exact answer | Permanent counter | New counter |
|---:|---:|---:|---:|---:|
| 16 | 34 | 233 | 0.535 | 0.512 |
| 64 | 142 | 7,778,742,049 | 248.38 | 3.92 |
| 256 | 574 | $F_{193}$ | unmeasured | 43.95 |
| 1,024 | 2,302 | $F_{769}$ | unmeasured | 646.60 |

On this 64×64 board the new counter was about 63 times as fast.
The 16×16 difference was small. The larger two cases have no timing
comparison. All four used tables without branching or phase sums.

**Held-out puzzles.** Before tuning, we reserved files 1–10 of `chunk-0003`
per side from [scaled-sudoku-instances at a8596cc](https://github.com/zayenz/scaled-sudoku-instances/tree/a8596ccaa29587c821c1ccf29225a66a7b4d5a13/base).
These differ from the earlier twenty puzzles per size. The
[per-puzzle results](reductions.csv) report free binary dimensions.
Both reductions start independently from joint parity after singles.
The last two columns give medians after each reduction reaches a fixed
point. A free dimension measures an affine relaxation. It does not
measure search time or the logarithm of the true solution count.

| Width | Median blanks after singles | Parity | Local test | Quadratic lift |
|---:|---:|---:|---:|---:|
| 9 | 42 | 35.5 | 15.5 | 0 |
| 16 | 148.5 | 264 | 249.5 | 231 |
| 25 | 326 | 835.5 | 792.5 | unmeasured |
| 36 | 577.5 | 1,448 | 1,389 | unmeasured |

Every tested affine space retained its supplied solution. On 9×9,
singles finished four puzzles, the local test five and the full lift
seven. The other three required branching. All ten exact answers were
one, independently checked by Z3 4.15.4. No 9×9 holdout used the
phase-sum or table shortcut. On 16×16 even the smallest remaining
dimension was 100. We stopped a full count on the first **development**
16×16 after about 25 seconds. The larger holdouts were only used for
reductions. Quadratic matrices were omitted on 25×25 and 36×36 to
limit memory. No general search speedup follows from these results.

[Tests](test_lift.py) check products and quadratic sums by direct
enumeration, invertible changes of coordinates, and seven nonempty
9×9 [edge cases](../../data/edges.tsv) by independent exact cover.
The cases with 36, 66 and 1,248 completions exercised both branching
and quadratic sums. The [broader checks](check.py) compare both
initial-filter settings with the same 67,594 reference counts.

A next experiment would store only quadratic monomials shared by nearby
groups and measure the affine consequences recovered per unit of time.
The 16×16 gap between the local and full reductions gives a concrete test.
