# Research notes

The [archived research tree](https://github.com/tapania/sudoku/tree/a8afed6eb2f3618d35b7fbadead021968dddae84)
contains the retired implementations, proofs and experiment logs.
The [solver guide](engine/README.md) describes the current implementation.

## Experiments that did not pay off

* Suppressing self-rescheduling, checking projected masks before scheduling
  and combining both capacity calculations in one word added work without
  a consistent wall-time gain.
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
