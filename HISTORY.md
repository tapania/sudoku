# Research notes

The [archived research tree](https://github.com/tapania/sudoku/tree/a8afed6eb2f3618d35b7fbadead021968dddae84)
contains the retired implementations, proofs and experiment logs.
The [solver guide](engine/README.md) describes the current implementation.

## AVX-512 on the Ryzen AI 9 HX 370

The [AVX-512 path](engine/avx512.h) handles three operations with ample
independent work. It reads clues across nine boxes, scores six possible
branching bands and converts solved candidates back to row order. It
keeps the existing search order, 160-byte recursive state and scalar
propagation queue.

* A five-round screen on 2,048 p4 puzzles favored Clang 21 with AVX-512
  disabled for the previous C source. Enabling it took about 14% longer
  on that build. Tdoku benefited from native AVX-512. For both solvers,
  explicitly preferring 512-bit vectors gave the same machine code as
  the compiler's native default.
* Updating all three rows of a box using masked SIMD loads and stores
  lost to scalar visits on the hard sets. Padding each box to 16 bytes
  made that variant substantially slower. Combining the three unchanged
  tests into one branch helped the GCC build on this CPU.
* GCC 15 generated the fastest code for the new path. With GCC on both
  revisions, p6 took about 6% less time for both tasks in nine interleaved
  rounds. On the independent mixed puzzles, time fell by about 12%.
  The [full comparison](engine/paired.csv) includes the stronger
  Clang build of the previous revision as a separate control.

## Vectorizing the 9×9 solver on the M3

Grouping three independent boxes works best at the start of a puzzle.
The [NEON implementation](engine/initial_neon.h) keeps three rows of
vectors during initial propagation, then restores the 160-byte scalar
state for search. The scalar queue now compares the surviving line masks
with their projections before lifting them back to permutations.

* Keeping NEON through the search took 10–15% longer on p6 and samples
  of p4 and p5, even after skipping unchanged groups. During p6 counting,
  all three boxes changed in only about 10% of completed groups with
  any change. Most had just one changed box.
* Changing the recursive layout to separate row arrays, adding padding
  or forcing 16-, 32- or 64-byte alignment gave no consistent advantage.
  Apple Clang already used interleaved loads for branch hints and one
  conditional branch for the three equality tests. Combining the tests
  with XOR and OR made little difference.
* Moving the entire visit out of line cost about 31% on p6. Moving
  only the work after the unchanged check cost about 7%. Replacing
  the three-way broadcast with shifts, removing the final singleton
  check and changing CPU tuning flags gave no repeatable win. The
  two-way broadcast in `lift` uses a shift and OR.

## Experiments that did not pay off

* Suppressing self-rescheduling and combining both capacity calculations
  in one word added work without a consistent wall-time gain.
* Repeating singles to closure cost more than it saved. Dropping naked
  singles, hidden singles or line capacity increased search.
* Choosing permutations that differ in the two tightest boxes often
  increased the size of the remaining search. Digit priorities, paired
  guesses and simple conflict counters were also unreliable.
* Estimating the work below alternative splits on development puzzles
  identified useful interactions between rows and columns. Maintaining
  those hints during every box visit made easy grids slower. Computing
  them only at branch points avoids that cost.
* Strongly favoring those interactions alone led to long searches on
  sparse contradictions. The current score also penalizes bands with
  many remaining permutations.
* Basic profile-guided compilation did not produce a repeatable advantage.
* Packing two rows into one 64-bit word and using NEON for local singles
  did not beat the scalar lanes. More precise checks for changes in
  sibling boxes saved visits but added projection work.
* In a band let `f[i]` and `r[j]` count digits using each forward and
  reverse permutation. Each pair meets in one box on one line. Those
  three cells must contain exactly the digits using either permutation,
  so `f[i] + r[j] = 3` for every pair. Thus all forward counts equal some
  `k` and all reverse counts equal `3-k`. Testing all four values and
  checking Hall's condition on subsets of permutations reduced p6
  count-to-two decisions from 77 to 65 per grid in a prototype. Testing
  the subsets was too expensive. Cheaper packed checks for empty and
  nearly forced permutations lost most of that reduction.

All public Tdoku sets are development data. Use a fresh independent set
for future confirmation.

## Generalized Sudoku

* Following equivalences through two-candidate groups shortened some
  learned clauses in a small development run. Neither that change nor
  saving decision phases gave a consistent improvement in classifications.
* [Joint quadratic reduction](research/general/lift.md) left at least
  100 free bits on each of ten held-out 16×16 boards. The phase-sum
  shortcut never fired on the ten held-out 9×9 puzzles. The gains on
  constructed paths came from changing coordinates and summing small
  tables.
* [Binary exclusions](research/general/pairs.md) resolved the new
  16×16 sample. On 36×36, exchanging conflicts across probes cost about
  twelve times as much as probes alone and left every puzzle open.
