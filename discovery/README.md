# Discovery round: exact affine quotients and Sudoku completeness

## Status

The previous root Shtuka.lean and native solver passed GitHub Actions run 48463637249. This round adds Discovery.lean (proof scripts, pending CI) and experimental C/Python code. No claim of P=NP, general 9x9 completeness or literature novelty is made. The C exhaustive checker has not been verified in Lean.

## Exhaustive 4x4 Sudoku

Run make discover4 && ./discover4. Enumerate all 288 completions, 12 after normalizing the first row by the unique digit permutation. For each of the 12 completions enumerate all 65,536 clue subsets. A subset is ambiguous iff it is contained in the agreement mask with any other completion. Exhaustively test path consistency on the unique subsets. 565,820 canonical unique instances, i.e. 13,579,680 labeled unique puzzles, zero failures. Digit relabeling commutes with the template and relation definitions. This is a finite exhaustive computational finding. Generalizing from 4x4 to 9x9 is not justified.

## 9x9 adversarial mutation

Run make mutate && ./mutate. Generate random mutations of 27 earlier difficult puzzles by inserting a solution-consistent clue and deleting two random clues; independently count solutions up to two using cell MRV. Fixed seed 71321, up to 1500 attempts and 13 seconds. Recorded 576 uniqueness-checked non-parent instances, no path stalls or memory limits. Mutations may repeat. Runtime cutoff makes the number of cases machine-dependent. This is a biased local search, not an exhaustive theorem.

## Exact parity representation

Let D_i be finite domains of binary occupancy vectors. Suppose each choice tuple has fixed total Hamming weight equal to the weight of the binary target r. Then sum over integers = r iff XOR = r. Necessity is obvious. For sufficiency, each target-one coordinate has odd positive count, each target-zero coordinate has even nonnegative count. Counts dominate r coordinatewise, with equal sum, hence equal r coordinatewise. This includes all Sudoku digit templates and other partitioned exact-cover instances with fixed total weight.

## Exact affine quotient theorem

For a nonempty finite domain D in F2^n, H(D) = {h : D xor h = D} is a linear subspace. Let H = sum_i H(D_i), pi be the quotient by H. The multi-choice XOR instance is feasible iff the projected instance with domains pi(D_i) and target pi(r) is feasible.

Proof: forward by homomorphism. Reverse: choose any representatives x_i of the projected solution; the discrepancy r xor XOR_i x_i belongs to H. Decompose it into h_i in H(D_i). Replace x_i by x_i xor h_i, preserving each exact domain and correcting the target. Repeat on the quotient because projected domains can acquire new stabilizers. A successful witness is lifted through the saved bases in reverse order. A nonzero translation acts freely in pairs, so an odd-sized domain has no nonzero stabilizer.

Corollary: if every domain is an affine coset, exact feasibility reduces to Gaussian elimination, not enumeration of joint assignments. More generally, repeated quotient reductions can remove all nonlinearity. For explicit finite domains, a stabilizer basis can be found by testing each candidate x xor x0 against the domain using hash lookup, O(|D|^2) membership operations; each nonzero quotient reduces ambient dimension by at least one. This is polynomial preprocessing in explicit input size, not in the Sudoku side length when templates are enumerated.

Counting refinement: for a fixed feasible quotient tuple, let F_i be its preimage fiber in D_i. The product of translation groups acts on the Cartesian product of F_i, and the sum of those translations is surjective onto H. Every possible sum in the target coset therefore has equally many preimages. Exactly product_i |F_i| / |H| original solution tuples lift the quotient tuple. In particular a satisfiable instance with sum of stabilizer dimensions greater than dim H cannot have a unique solution. This is a mathematical counting argument, not yet formalized in Lean.

The prototype quotient.py exhaustively cross-checks results on 10,000 seeded small XOR-domain instances: 982 SOLVED, 1541 UNSAT, 7477 STALL, no incorrect completed answers. A nonaffine-domain cascade example is included. On 27 Sudoku instances after unary propagation it solves 1 (already singleton) and stalls on 26; some domains shrink. No general solving success is claimed. The discovery prototype is Python; the native C experiments are separately included.

## An explicit bridge to P vs NP, and a barrier

Reduce 3-SAT with three distinct variables per clause to constant-weight partitioned exact cover. Introduce two cells for each literal occurrence. Each variable has two templates, one per truth assignment, occupying one of the two cells at each of its occurrences. Each clause has seven templates, one per satisfying local truth assignment, occupying the complementary cell for each of its three occurrences. An occurrence's two cells are exactly covered iff the variable and clause agree (formalized in occurrence_exact). Every template has fixed weight for its group. All selections together have total weight equal to the number of cells. Thus parity conservation is exact; the reduction is linear in literal occurrences.

The representation is NP-complete under this reduction. An algorithm solving all such explicitly represented instances in polynomial time would prove P=NP.

But the independent-domain quotient algorithm cannot be complete, absent such a breakthrough. Duplicate every clause once so that each variable occurs in more than one clause. First eliminate the independent binary variable directions. Those directions have disjoint support across variables; each nonzero combination has support outside any one clause whose variables participate. Thus the quotient is injective on the differences of each individual clause domain: a difference supported on one clause cannot be a nonzero sum of variable directions. Every projected clause domain still has exactly seven elements. All are odd cardinality, hence have trivial translation stabilizer. The nonlinear residual remains SAT-equivalent. This proves an explicit barrier, not a complexity lower bound against all quotient algorithms. To break it, investigate conditional and fused stabilizers of sums of domains; the open question is whether exact compression of those sumsets can avoid exponential growth.

## Fused conditional affine projection

A separate native C experiment retains residual digit-pair compatibility before taking an affine hull, instead of treating all remaining digit domains independently. For a bipartite graph with vertex labels f and g, edge labels f(a)+g(b), every additive affine invariant of the edges holds iff it holds on any spanning forest of the graph. Along an alternating odd path from a to b, the alternating sum of edge labels telescopes to f(a)+g(b). Coefficients sum to 1. Thus the affine hull of the forest equals the affine hull of all edges, over any field (indeed over the integers for integer affine hull). This does not preserve exact edge membership. Fused partitions are necessary relaxations, not full global consistency.

On 26 nontrivial initial Sudoku graphs, frozen ablation: 2,401,401 initial pairs; 1,449,564 path rejections, 464,463 additional coverage rejections, 137,546 additional independent-affine rejections, 117,920 additional fused-affine rejections. Golden Nugget alone: 3,188 additional fused rejections. All 27 solved in the full fused solver, total 1.222 s (one measured run per puzzle; do not compare this as an optimized speedup). Native fusion code and recorded data included. Forest compression theorem has a mathematical proof here but no new kernel check yet. No novelty claim without broader literature review.

## Next experiments

- Kernel-check the new theorem scripts. They formalize the count/parity core, quotient equivalence under explicit additive homomorphism/kernel-decomposition hypotheses, and the local SAT gadget. They do not prove the correctness of the whole C/Python programs or the full SAT reduction.
- Convert the exhaustive 4x4 result to a compact formal certificate or prove path completeness structurally.
- Search a large independent T&E(3) corpus for 9x9 counterexamples (public dataset access was blocked in the local environment).
- Discover conditional/fused quotient symmetries that survive odd-domain SAT cores. Measure exact compression and adversarial lower bounds.
- Distinguish polynomial complexity in explicit template list size from the factorial growth of generalized Sudoku templates.

## Structural completeness theorem (four residual digits)

The exhaustive 4x4 finding has a direct mathematical explanation and does not require trusting the C enumerator. In every house there are exactly four residual cells. Three pairwise-disjoint one-per-house templates occupy exactly three of them; the complement is therefore a fourth one-per-house template. Since each template agrees with every clue, the complement automatically respects the fourth digit's clues. This applies to any collection of four-cell houses, including ordinary 4x4 Sudoku and any larger Sudoku with all but four digit placements fixed.

For an initially clue-compatible disjoint pair, existence of a compatible template for just one of the two remaining digits is equivalent to extension to a complete solution. Hence a single frozen triangle-support pass gives the exact pair projections, including for nonunique and infeasible instances. Under uniqueness, every surviving pair is forced. No enumeration of joint full-board assignments is required. FourResidual.lean formalizes the cell-count, clue, completion, pair-projection and unique-pair theorems. Generalizing to m digits by using m-1 templates is immediate, but its enumeration complexity grows; no general 9x9 or polynomial-time result follows. A true solution is preserved under prior sound pruning, but the theorem is stated for original exact clue-filtered domains.

## External adversarial corpus, independent of the original 27 puzzles

Source: Denis Berthier's Sudoku-classif, mith-158276-TE3/Sample500/puzzles.txt (https://github.com/denis-berthier/Sudoku-classif/blob/main/mith-158276-TE3/Sample500/puzzles.txt, Git blob d3fd2387f1096822a421bb75b45777cdf19023c2). Deterministic sample: rows 1, 6, 11, ..., 496. All 100 puzzles independently verified unique by verify_unique.c. Path closure solved 100/100, all matched MRV. Path elapsed total 0.112854442 s; MRV 0.007911611 s, single repetitions, precomputation excluded. This independent corpus did not falsify the 9x9 conjecture but still does not prove it. Recorded timings and input sample in te3 files.

Reproduce from discovery/: make fusion_solver; cc -O3 -march=native -Wall -Wextra -Werror verify_unique.c -o verify_unique; ./verify_unique te3.tsv; ./fusion_solver te3.tsv path 1; ./fusion_solver te3.tsv mrv 1.
