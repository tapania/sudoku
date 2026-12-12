# Summing one row before the outer signs

For box side $n$, put $s=n^2$ and $N=s^2$. The
[reference program](row_count.py) counts completions in polynomial space
and time

$$
O^*\!\left(2^{N-4s+4n}\right).
$$

This improves the [previous uniform bound in this repository](counting.md)
of $O^*(2^{N-2s+2n-1})$. Both remain $2^{N-o(N)}$. The improvement comes
from changing the order of summation and identifying equivalent sign
patterns. This is a bound on these algorithms, with no assertion of a
literature record or a comparable wall-time ratio.

## Condition one row

Reject repeated clues and handle a complete grid directly. Choose a row
$R$ with the most blanks. Write $H$ for its blank cells and $D$ for its
missing digits, both of size $h$. Let $B$ be the set of blank cells
**outside** $R$. Form $A_B$ over $\mathbb F_2$ with columns for $B$ and
rows for all Sudoku rows, boxes and columns, indicating incidence.
Let $F$ be its nonpivot columns and $f=|F|$.

A placement of digit $d$ covers exactly once every unit missing $d$ and
avoids units already containing $d$. It uses only blank cells. For
$T\subseteq F$ weight a placement $x$ by $(-1)^{|T\cap x|}$.

* For $d\notin D$, let $P_d(T)$ sum these weights over all placements.
* For $d\in D$ and $i\in H$, let $M_{di}(T)$ sum them over placements
  containing $i$. Use zero when that assignment conflicts with a clue.

Then the exact count is

$$
Z=2^{-f}\sum_{T\subseteq F}(-1)^{|T|}
  \operatorname{per}M(T)\prod_{d\notin D}P_d(T).
$$

**Proof.** Expand the permanent. Each term fixes a bijection from $D$
to $H$, so the chosen placements cover each blank in $R$ exactly once.
Consider an arbitrary tuple of placements in this expansion, allowing
overlaps outside $R$. Let $y$ on $B$ be the integer coverage minus one.
In each unit the total number of placements equals the number of blanks.
The cells of $R$ already have zero excess. Hence $A_B y=0$, including
after reduction modulo two. The sign average vanishes unless $y$ is
even on $F$, by toggling any offending sign. In that case the pivot
coordinates are even as well. Coverage is therefore positive and odd
everywhere, with total $|B|$ on $B$. Each cell has coverage one. Each
completion yields exactly one tuple and row bijection, proving the claim.

The important cost detail is that the $h^2$ entries are computed **once**
per $T$. The permanent combines them without enumerating the $h!$
bijections or recomputing digit sums inside each permanent sign term.

## Cost per outer sign

For an entry with $i$ fixed, remove the row, column and box containing
$i$ from that digit's requirements. Forbid all cells in those units and
all units already containing the digit. The remaining counts of required
rows, boxes and columns agree. In each band the counts of required rows
and boxes agree as well. These statements also hold for an unconditioned
digit.

Reject empty requirements. On the allowed cells, process the binary
incidence equations for rows and boxes first, then columns, with right
hand side one for required units. Check dependent equations for
consistency. At most $s-n$ column equations can increase the rank.
Within each stack, the sum of its column indicators equals the sum of
its box indicators, even after restricting to the allowed cells.

Use the [inner character sum](counting.md#second-check-within-a-digit)
on just the independent column equations. A band permanent matches its
required rows and boxes, weighting each intersection by the signed sum
of legal cells. The column signs enforce odd coverage, which is exact
because the total equals the number of required columns. Each band has
order at most $n$. Thus the cost of one entry is at most
$O^*(2^{s-n}2^{n-1})=O^*(2^{s-1})$. If all requirements in one family
have at most two available cells, parity alone is exact in that family,
hence in all three by the same total argument. The code can evaluate
that entry by linear algebra.

With the entries already known, the numeric permanent costs at most
$O^*(2^{h-1})$. These two costs **add**. The resulting bound before
symmetry is $O^*(2^{f+s-1})$.

## Fewer signs by permuting empty rows

In each band keep the first completely blank row outside $R$ as an
anchor, if one exists. Suppose there are $k$ further completely blank
rows there. These $k$ rows can be permuted without changing any clue or
the conditioned row.

Eliminate in row-major cell order, taking the leftmost possible pivots.
In each of the $k$ rows, column zero is a pivot because no earlier cell
has that row incidence. Every other cell is free. Its incidence vector
is the XOR of three earlier vectors, for column zero of this row and
the two corresponding cells of the anchor. The four corners have even
intersection with every unit.

Thus each movable row carries a sign word from the same alphabet of
size $M=2^{s-1}$. Permuting the rows preserves $F$, the sign parity and
every weighted digit sum by the induced bijection of placements. Use
one sorted tuple per orbit and multiply by $k!/\prod_j m_j!$, where
$m_j$ counts repetitions of a word. Normalization remains $2^{-f}$.
For $k\ge1$ the fraction of sign tuples visited is

$$
\frac{\binom{M+k-1}{k}}{M^k}
=\prod_{j=0}^{k-1}\frac{1+j/M}{1+j}
\le \left(\frac{1+1/M}{2}\right)^{k-1}.
$$

The inequality holds factor by factor for $j\ge1$. Over all bands
$(1+1/M)^s$ is bounded by an absolute constant. Put
$p=\sum_{\rm bands}\max(0,k-1)$, using $k=0$ for bands without an anchor.
The number of outer iterations is $O(2^{f-p})$. The code increments a
sorted tuple directly, without allocating an alphabet of size $M$.

## Uniform bound for every clue pattern

Assume $n\ge2$. The full cell incidence matrix has rank
$r_0=3s-2n$. Row and box equations contribute $2n-1$ per band, since
every row meets every box in that band. A sum of column indicators in
their span must be constant within each row-box intersection, so the
selected columns are a union of stacks. Conversely every stack indicator
is a sum of boxes. This gives another $s-n$ independent columns.

Let $L$ be the number of clues outside $R$. Deleting $q=s+L$ cells
from the full board gives $B$. The rank loss is at most $q r_0/N$.
To see this, fix a basis of cell vectors. Permutations of bands, rows
within bands, stacks and columns within stacks preserve independence
and act transitively on cells. Under a uniform random such symmetry
each cell belongs to the moved basis with probability $r_0/N$. Some
image loses at most the expected $q r_0/N$ basis members. Its survivors
are still independent. This averaging argument requires no randomization
in the algorithm.

Set $U=N-r_0$. Since $r_0/N\le3/s$,

$$
f=|B|-\operatorname{rank}A_B\le U-q(1-3/s).
$$

* If $L\ge s$, this gives $f\le U-2s+6$.
* Otherwise $f\le U-s-L+6$. At least $s-1-L$ rows outside $R$ are
  completely blank. Allowing one anchor and one further row per band
  without savings gives $p\ge s-1-L-2n$. Thus
  $f-p\le U-2s+2n+7$.

Adding $s-1$ for each outer iteration bounds the exponent by
$N-4s+4n+6$. The constant six is absorbed in $O^*$. The $n=1$ grid
is immediate. Sign masks, matrices, tuple indices and recursion depth
have polynomial size. The integer sums also have polynomial bit length
since even the expanded signed sums contain at most $2^{\mathrm{poly}(N)}$
terms of polynomial bit length.

## Checks and limitations

[The differential suite](check.py) includes 67,594 boards. The 4×4
cases cannot exercise a permutation of two rows after keeping an anchor.
[Additional tests](test_reductions.py) check all 65,536 sign masks on a
9×9 example against 32,896 weighted representatives, and signed numeric
permanents against permutation enumeration.

For a separate end-to-end orbit check, erase rows 0, 3, 4 and 5 of the
cyclic 9×9 solution. Both modes and independent exact cover return 3,000.

```sh
cd research/general
python3 - <<'PY'
from row_count import count
from test_reductions import cover_count, pattern
g = pattern([0, 3, 4, 5])
print(count(g), count(g, symmetry=False), cover_count(g))
PY
```

Direct exact cover was faster on this example. The uniform estimate
concerns scaling with box side. Large instances can still be completely
impractical, and the [earlier counter](counting.md) can be preferable
when many digits admit affine elimination.
