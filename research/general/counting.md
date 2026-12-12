# Exact counting with two parity checks

The [row-conditioned variant](row_count.md) improves the uniform
bound below. This version retains a useful shortcut for affine digits.

Let the box side be $n$, the width $s=n^2$, the cell count $N=n^4$
and the number of blanks $b$. The [reference implementation](count.py)
counts **all** completions, with polynomial space and time

$$
O^*\!\left(2^{b-r_{RB}+k-1}\right)
\ \subseteq\ O^*\!\left(2^{N-2s+2n-1}\right).
$$

Here $r_{RB}$ is the binary rank of the row and box incidence vectors
restricted to blanks. For a nonempty residual, $k\le n$ is the largest
number of rows missing one digit in one band. A complete grid needs only
validation. $O^*$ suppresses polynomial factors in the input size.

This sharpens the [geometric split bound](../general-sudoku.md#counting-by-cutting-between-boxes)
in this repository. It still costs $2^{N-o(N)}$ on empty boards by this
estimate. No novelty or optimality claim is needed. The ingredients are
binary elimination, character orthogonality and a permanent formula.

## First check, across digits

Reject duplicate clues. Index coordinates by blank cells. Let $A$ have
one binary row per Sudoku unit (row, box or column), indicating its blanks.
For digit $d$, the vector $h_d$ has a one for each unit missing $d$.
A legal placement $x_d$ of that digit covers those units once and the
others zero times. Until the last step, placements of different digits
may overlap.

Let $F$ be the nonpivot coordinates of $A$ over $\mathbb F_2$, with
$|F|=b-r$ for $r=\operatorname{rank} A$. Define
$y=\sum_d x_d-\mathbf 1$ using **integer** multiplicities. Then $Ay=0$
because every unit misses as many digits as it has blanks. Thus if $y$
is even on $F$, it is even everywhere. Equivalently, every blank has an
odd number of placements. There are exactly $b$ placements in total,
so every blank has exactly one. This last step is essential. On its own,
a parity constraint permits triples.

For a set $T$ of cells define $P_d(T)$ as the sum over legal placements of
$d$ of $(-1)^{|T\cap x_d|}$, identifying a bit vector with its support.
The exact answer is

$$
Z=2^{-|F|}\sum_{T\subseteq F}(-1)^{|T|}\prod_d P_d(T).
$$

Expand the product. Every tuple with a parity error at a free coordinate
cancels by toggling that coordinate in $T$. Every other tuple contributes
one after division. Intermediate sums are signed and **cannot be capped
at two**.

## Second check, within a digit

Enumerating all placements for each $P_d$ would still be expensive.

1. Process the rows and boxes of $A$ first. Extend their basis with a set
   $C$ of $r-r_{RB}$ independent column equations. Carry all right-hand
   sides through elimination. A zero row with a nonzero right-hand side
   certifies impossibility.
2. Forbid cells in columns already containing $d$. Match each row missing
   $d$ to one box missing $d$ in its band. Choose one allowed blank at
   each matched intersection. There are equally many missing rows and
   missing boxes in a band since every given $d$ occupies one of each.
3. Enforce odd parity on the columns in $C$ missing $d$ by another sign
   average. The other columns in $C$ already have zero placements.
   Consistency and the basis imply every column parity. The total number
   of placements of $d$ equals the number of missing columns, so each
   missing column has exactly one.

In detail, let $C_d$ be the missing columns in $C$ and $U(J)$ the blanks
of columns in $J$. For each band $a$, form $M_{a,d}(S)$ with rows and
boxes as in step 2. Each entry sums $-1$ for allowed cells in $S$ and
$+1$ for the other allowed cells in the intersection. Then

$$
P_d(T)=2^{-|C_d|}\sum_{J\subseteq C_d}(-1)^{|J|}
\prod_a \operatorname{per} M_{a,d}(T\mathbin{\triangle}U(J)).
$$

The permanent sums all matchings with their cell weights. Symmetric
difference composes the two signs. The second average runs independently
for each digit, so their costs **add**.

## Time and space

For a nonempty $q\times q$ matrix use
[Glynn's formula](https://arxiv.org/abs/2607.09949). Assign signs to the
columns, multiply the signed row sums and the product of column signs,
then average. Terms using any column an even number of times cancel.
The remaining terms are permutations. Negating all signs leaves the
summand unchanged, so one sign can be fixed. This costs $O^*(2^{q-1})$.
The empty permanent is one.

The three nested costs therefore have exponent at most

$$
(b-r)+(r-r_{RB})+(k-1)=b-r_{RB}+k-1.
$$

There are at least $k$ disjoint nonempty row vectors, so this is at most
$b-1$. On an empty board, each band gives $2n$ incidence vectors with one
dependency. The sum of its row vectors equals the sum of its box vectors.
There are no others because every row meets every box in that band.
Hence $r_{RB}=2s-n$. Removing a blank deletes one matrix column and
reduces rank by at most one. Thus $b-r_{RB}$ can never exceed its value
$N-2s+n$ on the empty board. This proves the uniform bound for all $n$.

The implementation streams both subsets and permanent signs. Integers
need only polynomially many bits since each sum has at most exponentially
many terms of polynomial bit length and there are polynomially many
factors. No floating point arithmetic or table of digit placements is
required.

## Scale check

For an empty 4×4 board, $r=8$, $r_{RB}=6$ and $k=2$. There are 256 outer
signs, at most four inner signs per digit and two permanent signs per
band. The answer is 288. On empty 9×9 the uniform exponent is already
68 before polynomial factors. This is a worst-case counting result.
Use the [search solver](solve.cpp) for ordinary classification.

## Eliminate digits with at most two positions per missing unit

The default counter also handles some factors without permanents. Restrict
a digit to blanks whose row, column and box all lack it. If each missing
unit has at most two such positions, odd parity is equivalent to exactly
one. Solve this digit's binary system by elimination. Inconsistency makes
the whole count zero. Otherwise the placements form an affine space
$p_d+V_d$. This test applies independently to each digit.

Project the basis vectors of these spaces onto $F$. Let $D$ be the
**number** of projected vectors, including dependent ones, and $t$ their
**rank**. For an outer sign $T$, toggling a basis vector that has odd
intersection with $T$ pairs terms of opposite sign. Therefore only the
$2^{|F|-t}$ signs orthogonal to every projected vector need visiting.
For those signs the eliminated digits contribute a factor of $2^D$ and
shift the all-ones parity target by the XOR of their projected points.
The original denominator stays $2^{|F|}$.

If all digits qualify, the shifted target must be in the span of the
projected vectors. Test it against a basis of the orthogonal complement.
The answer is zero on failure and $2^{D-t}$ otherwise. This case is
polynomial even if there are exponentially many completions. A unit with
three choices can satisfy odd parity by taking all three, so the code
retains the permanent calculation for any digit that fails the test.

For a reproducible example, use the cyclic grid with zero-based symbol
$(nr+\lfloor r/n\rfloor+c)\bmod s$ at $(r,c)$ and erase symbols 0 and
$n$. Each band has a single alternating cycle on its own set of columns.
The two orientations both respect the boxes. This gives $2^n$ completions,
including 64 on 36×36. The [checks](check.py) compare both counting paths
with this construction and with independent small-grid counts. This
deliberate example says nothing about typical large-grid running times.
