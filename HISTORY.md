# Sudoku research history

The [last full research snapshot](https://github.com/tapania/sudoku/tree/a8afed6eb2f3618d35b7fbadead021968dddae84)
contains the retired code, Lean proofs, logs and benchmark data. Use
`git show a8afed6:path/to/file` to inspect a file without changing the checkout.

| Stage | What we tried | What we learned |
|---|---|---|
| Templates and consistency, `5d2008e`–`b96fceb` | Enumerate 46,656 legal placements per digit. Remove incompatible pairs using triangle support, residual coverage and parity. | With four digits left, three disjoint placements force the complement. This explains the 4×4 result. For 9×9, relations could grow large or stall. Even simple backtracking was faster on the original 27 puzzles. |
| Algebraic counting, `e61db3e`–`5833dc5` | Cut-rank dynamic programming, multiplicity jets, Frobenius elimination, phase sums, affine quotients and shared circuits. | Exact identities helped structured instances. Building the representations and handling nonlinear residuals dominated ordinary Sudoku. |
| Tensor and rank methods, `354bf9d`–`e49b5ea` | Box tensors, interface contractions, rank representatives, exchange sampling and implicit observable programs. | Small ranks need not make computing supports cheap. Preserving a span alone does not preserve counts. |
| Exact search, `2c3cac0`–`0cc3d28` | Canonical containers, exact cover, affine branching, syndrome counting, digit templates and native band configurations. | Direct clue initialization and branching on six permutations per band were useful. Generalized-grid arguments did not establish a speed advantage for fixed 9×9. |
| Rounds IV–VIII, `316042f`–`60c8953` | Fourier contraction, polynomial descent, conditional probing, quadratic gluing, weighted representatives and learned schedules. | The strongest deductions solved selected hard roots but cost far more than search. Fewer terms and lower dimension did not reliably reduce time. The learned schedule tied the fixed policy. |
| [Audit](https://github.com/tapania/sudoku/blob/08e782b/AUDIT.md), `08e782b` | Compared external solvers and isolated probing. | Tdoku took 18.87 µs against 29.04 µs for the fixed policy on an exposed AMD corpus. No independent record was established. The private 768-puzzle candidate holdout remains outside development. |
| Packed C solver, `a8afed6` | Fit six permutation masks into each band word. Propagate singles once per changed box and completely search remaining choices. | Time per solve became the primary metric. Reducing local passes helped even with slightly more search nodes. Avoiding unchanged visits with extra tests cost more than it saved. |

The old Lean files establish individual mathematical statements. They do
not certify the production C solver. Its checks are in `make test` and
`make sanitize`. Public samples and their symmetries are development data.
