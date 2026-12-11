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
