# Propagating binary exclusions

[`pairs.py`](pairs.py) tests every remaining placement as a positive
assumption at the same time. On ten reserved 16×16 puzzles the resulting
exclusions and parity equations left zero free bits on **all ten**. The
[dense quadratic reduction](lift.md) left at least 152 free bits on each.
The larger puzzles remain open to this reduction. The counts and timings
below describe a small public sample.

## Implications and exclusions

Start after singleton propagation. Each placement $i$ has two bitsets.
A bit indexed by assumption $a$ means one of the following.

* $a\in Y_i$ means that selecting $a$ requires $i$.
* $a\in N_i$ means that selecting $a$ excludes $i$.

Equivalently, on every solution these relations assert $ai=a$ and $ai=0$
for the binary placement indicators. Initially $Y_i$ contains $i$, and
$N_i$ contains the other members of each exactly-one group containing $i$.

**Probes.** For a group $G$, every assumption in
$\bigcap_{i\in G}N_i$ would empty the group. Reject each such assumption
$a$ by setting $N_a$ to the full mask. This removes $a$ in all probes.
For each candidate $i$, the intersection over $G\setminus\{i\}$ contains
assumptions that force $i$, since the other options are gone. Add those
assumptions to $Y_i$ and to the negative masks of its peers. Prefix and
suffix intersections compute these leave-one-out intersections in
$O(|G|)$ bitset operations. Revisit groups whose negative masks change.

**Additional pair rules.** After the queue drains, apply these implications.

1. If $a$ requires $i$, then every assumption incompatible with $i$ is
   incompatible with $a$. Copy those exclusions to $N_a$.
2. Incompatibility is symmetric. Reverse newly derived exclusions.
3. Split a group's remaining candidates into disjoint sets $S,T$.
   If $a$ excludes every member of $S$ and $b$ excludes every member
   of $T$, the pair $a,b$ cannot both hold. Otherwise the group would
   have no selection. Insert all such exclusions using intersections of
   negative masks. For example, in a four-option group a pair can block
   two options each even when neither assumption forces a single option.

Process the first two rules and the queue to stability before trying
the third. The third uses groups of size four through seven with at least
two options on each side. The size limit controls work. Omitting a split
can lose deductions but cannot remove a solution.

Each rule preserves every real completion by the arguments above.
All masks only grow. With $m$ placements there are at most $2m^2$
positive and negative bits to set. The test uses quadratic bit storage
for the relations, plus group indices. Bounding the split size keeps
the fixed-point procedure polynomial. It stores pair facts and applies
logical implications directly. It does **not** compute the row span
of the full quadratic lift. Neither the timing nor the sample establishes
a general dominance relation between the two methods.

## When does this give an exact count?

The benchmark measures the dimension of the [joint parity space](lift.md)
after deleting failed assumptions. A positive dimension can include
invalid assignments. With dimension zero there is at most one completion.
A validated witness in that space then proves uniqueness.

The optional `pairs.count(grid)` performs uncapped counting. After pruning
it hands small residuals (at most 24 free bits) or groups of size at most
two to the existing counter. It also tries the small-table method on
larger systems with at most four options per group. Otherwise it chooses
a smallest unresolved group and removes all but one of its members
everywhere, once per possible survivor. Every completion belongs to
exactly one branch. The candidate count decreases strictly. This fallback
can still take exponential time.

## Held-out measurements

Before tuning we reserved puzzles 1–10 of `chunk-0004` for each width from
[scaled-sudoku-instances at a8596cc](https://github.com/zayenz/scaled-sudoku-instances/tree/a8596ccaa29587c821c1ccf29225a66a7b4d5a13/base).
The input strings were checked for overlap with the earlier samples.
All forty supplied witnesses were validated and remained in each tested
space. The [replay script](pair_bench.py) checks the input digests.

[Raw results](pairs.csv) from an M3 MacBook Air with Python 3.13.12.
The first number is the median remaining dimension and the second is
the median time in milliseconds. Each method starts from the same
integer grid. Timings include group construction, singles, parity
elimination and the specified reduction. One warmup per board precedes
three timed runs with rotating method order. Take the median per board
and then the median over the ten boards. Witness checks and separate
uncapped counts are outside the timer.

| Width | Local affine test | Quadratic lift | Probes | Probes + pair rules |
|---:|---:|---:|---:|---:|
| 9 | 0 / 1.77 | 0 / 3.17 | 0 / 1.22 | 0 / 1.63 |
| 16 | 263.5 / 23.72 | 233.5 / 177.96 | 206.5 / 17.87 | 0 / 88.94 |
| 25 | 780.5 / 97.68 | unmeasured | 753 / 31.32 | 725.5 / 304.53 |
| 36 | 1,276 / 352.51 | unmeasured | 1,248.5 / 67.09 | 1,242.5 / 801.66 |

On 9×9, the methods in table order reduced 7, 9, 10 and 10 boards to
dimension zero. On 16×16 the respective counts were 0, 0, 4 and 10.
All groups were already singletons after the pair rules on each of
these twenty boards. The separate exact counter returned one solution
in one node each. The replay script checks the answers with the C++
classifier in mode 2. A separate [Z3 check](z3check.py) also confirmed
uniqueness and the supplied solution on all twenty. The timing
comparison is between the Python reductions. Use the C++ solver for
ordinary classification.

No 25×25 or 36×36 board was resolved by the measured reductions.
We omitted dense lifting there because of its matrix size. We did not
attempt full counts on those boards. The additional pair rules took
about twelve times the probe time on 36×36 for a difference of six
between median dimensions. The next practical question is whether
processing only changed group splits can reduce that overhead.

[Direct tests](test_reductions.py) also check 500 seeded exactly-one
systems with up to eleven variables by enumerating every bit assignment.
They verify that every member used in any solution survives pruning.
The [differential checks](check.py) exercise the exact counter on 67,594
grids, including inconsistent and multiple-solution cases.
