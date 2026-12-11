# How to optimize code

**Find the most expensive repeated work. Ask what would make it unnecessary,
how often that condition holds, and what it costs to recognize.** Keep a
change only when the complete task improves under the original requirements.

## Run this loop

1. **Define success.** Pick one primary measure such as time per request,
   sustained throughput, energy per sample or peak memory. Write down the
   required outputs, precision, side effects, resource limits and acceptable
   regressions. Build an independent correctness check. Where several
   outputs are valid, check their properties.
2. **Establish the baseline.** Measure the production path and a strong
   alternative on equivalent tasks. Separate common, expensive, invalid
   and boundary inputs. Preserve their real frequencies for the aggregate.
   Reserve fresh inputs before tuning. Keep related variants together.
3. **Locate the cost.** Sample an optimized build. Count operations in a
   separate run to distinguish frequent work from expensive work. For a
   service, trace waits and queues. For firmware, measure on the target.
   Profile slow outliers separately and replay them alongside typical cases.
4. **Predict a gain.** Name the work that should disappear, the overhead
   introduced and the inputs likely to regress. Estimate the best possible
   gain before investing in a rewrite. Try the cheapest experiment that
   could disprove the idea.
5. **Isolate the cause.** Compare the same implementation with the change
   enabled and disabled. For two interacting changes, test all four
   combinations. Check the predicted counters and the primary measure.
   Save the smallest failing input as a regression test.
6. **Confirm or discard.** Interleave repeated runs on identical inputs.
   Include setup, conversions, data movement and required output construction.
   Report absolute results, variability, tails, memory and timeouts. Freeze
   the finalist before confirmation. If the gain disappears in noise or
   violates a limit, keep the simpler version. Re-profile after a win.

## Choose the intervention from the evidence

| Observed cost | First experiment |
|---|---|
| Work grows rapidly with input size | Change the algorithm or representation. Exploit invariants, symmetry, independence or a smaller sufficient state. |
| A frequent step rarely changes the result | Remove it, defer it until its result is consumed, or run it only on affected inputs. |
| The same computation or failure recurs | Cache the smallest reusable result or cause. Charge for lookups, invalidation and memory. |
| Setup dominates short calls | Batch independent inputs, combine updates before conversion or reuse initialized state. Measure cold and warm calls. |
| Rare inputs dominate total time | Find an early decision that avoids downstream work. Test a cheap dispatch rule with a correct fallback. |
| Copies, cache misses or bandwidth dominate | Shrink the working set, improve locality, fuse passes or avoid materializing intermediates. |
| A compute kernel still dominates | Test vectorization, specialization and compiler options. Parallelize independent work when synchronization and bandwidth permit. |

## Two calculations worth doing first

For elapsed time, if a step accounts for fraction $f$ of the critical
path and gets $s$ times faster, the predicted overall speedup is
$1/(1-f+f/s)$ with other costs unchanged. Making a 5% step ten times
faster saves only 4.5% of total time.

A shortcut that saves $S$ per hit, costs $C$ to check on every call
and requires setup $B$ over $N$ calls pays off when
$pS > C + B/N$, where $p$ is the hit rate and misses otherwise cost
the same. A 2 µs check saving 50 µs per hit needs more than 4% hits with
zero setup. Use the same accounting for energy. Measure tail latency and
peak memory directly.

## What the Sudoku work taught us

- [Branch hints](../HISTORY.md) helped at decisions and hurt when maintained
  on every update. Moving a computation can beat making it faster.
- [Conflict learning](general-sudoku.md#classification-with-conflict-learning)
  reduced the average 25×25 explanation from 63.9 to 20.9 literals.
  The useful outcome was finishing four of ten classifications within
  three seconds, up from one. The small sample limits the claim.
- [The earlier audit](https://github.com/tapania/sudoku/blob/08e782b/AUDIT.md)
  found that conventional probing already solved the eight test cases
  credited to a more elaborate method. Always test the simplest competing
  explanation for a gain.

**Record each experiment in one sentence.** “On ___, we expect ___ to
remove ___ at a cost of ___. We will keep it if ___ improves by ___ while
___ stays within ___.” Fill in the blanks before timing the change.
