# Gaussian–Frobenius transport and 2-adic phase oracles

## Scope and motivation

The goal is an amplitude oracle that does **not** first compile the entire solution circuit. Inspired by the local-modification, slope, multiplicity and determinant themes in the account of Alpöge's 7 December 2026 statements (https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/). The proposed absolute-shtuka definition and proofs are not in the released statements; no actual transfer of those conjectural results is claimed. Quadratic Gauss sums, alternating-form elimination, inclusion–exclusion, Boolean moments and valuation arguments have established mathematical antecedents. The combined phase transport, sharp modular visibility bound, and explicit rank-filtered oracle family are project results; no literature priority claim.

## 1. Exact phase transport through affine fibers

Suppose S is parameterized injectively as a+Lu+By, u in F2^f and y in T, a subset of F2^d. Pull an arbitrary quadratic binary phase Q back to (u,y). If two free variables have a nonzero mutual coefficient, write the phase as uv+uA+vB+C, where A,B are affine functions of the remaining coordinates and C is quadratic. Then

    sum_{u,v} (-1)^(uv+uA+vB+C) = 2 (-1)^(AB+C).

Eliminate both variables, updating the quadratic form, including its diagonal (linear) terms. If no pair remains, each residual free variable has a coefficient L(y) independent of the other free variables. Its sum is 2 if L(y)=0 and zero otherwise. If the restriction to the free block has rank 2p and radical dimension r, f=2p+r, the exact identity is

    A_Q(S) = 2^(p+r) sum_{y in T, H y = t} (-1)^Q_eff(y).

The equations can be inconsistent or dependent; solve them exactly over F2. With a dense bit matrix, polynomial cost (e.g. O((f+d)^3) elementary bit operations for naive elimination). Pullback of a supplied dense phase by an arbitrary affine map is also polynomial. No Fourier expansion over the free variables is necessary. A zero amplitude is not a proof of empty S.

For explicit multi-choice XOR domains D_i with each distinct local bit mask serving as its label, find an exact subgroup H_i of translation periods of D_i (complete search for small domains; zero subgroup allowed). Canonical representatives D'_i index D_i/H_i. The joint period space H=direct sum H_i has disjoint label supports. Let occupancy L be XOR of local masks. The fiber K=ker(L|H) is common to every feasible quotient tuple. For each quotient tuple, choose a linear section of the occupancy map on H to lift it into the original exact solution space. Every feasible quotient tuple then has exactly 2^dim(K) original choices. All label maps are affine-linear on the relaxed quotient hull. `transport.py` implements the section, finds the affine hull of the quotient tuples satisfying projected occupancy, pulls back Q, integrates K in one shot, solves the radical equations and enumerates only the remaining quotient parameters while checking actual nonlinear membership. If the quotient affine hull has dimension d and radical equations have rank rho, the residual enumeration is O(2^(d-rho)*poly(input size)); period extraction uses at most O(|D_i|^2) hash membership operations per small domain. The limit on parameter enumeration returns None, not UNSAT. The code avoids a full solution DAG but may still have exponentially many quotient parameters. For an exact unique-solution instance K must be zero; genuine affine fiber symmetries cannot explain away the unique core. A synthetic large-fiber experiment gives f symbolically and does NOT enumerate an exponentially long input domain list.

### Distributional transport: controlled radical hashing

Condition on any fixed free-block alternating matrix of rank f-r. Randomize all free linear coefficients, cross coefficients and all quotient quadratic and linear coefficients independently uniformly. A fixed symplectic basis change preserves uniformity of the free/ cross coefficient arrays. The r radical equations are therefore a uniformly random affine hash H y=t (independent rows; rank not guaranteed). The effective quotient phase is uniformly random quadratic/linear conditional on those equations, since its original coefficients are uniform and the correction adds a fixed vector given the free and cross coefficients. The possible constant shift does not affect even moments. Let M=|T|>0, m=2^f M, and q=2^r. The random bucket size B has E B=M/q and E B^2=M/q+M(M-1)/q^2 by pairwise independence. By the previous Sidon/phase fourth-moment theorem for the bucket, E[A^2]=m and

    E[A^4] = 2^(2f) (q M + 3 M(M-1)),
    Var(A^2)/m^2 = 2 + (q-3)/M.

Thus choose a free-block rank with r approximately log2 M (if there are enough intrinsic free dimensions and f-r is even): the bucket has constant expected size, and the relative variance stays constant. The same random amplitude both isolates a small quotient bucket and integrates all affine lifts. This is exact distributional transport, not an assumption that the nonlinear bucket can be solved cheaply. Adding unconstrained dummy variables can reproduce a hash constraint but cannot itself solve it; counting/approximation benefits come from discovering intrinsic affine fibers or cheap evaluation of the resulting quotient. If one samples quotient labels uniformly, sampling the free fiber uniformly gives uniform original solutions. Approximation error in the quotient law is unchanged by that lift.

## 2. Arithmetic filtration: rank versus precision

For an affine subspace with dimension D=2p+r, its quadratic signed sum is either zero or ±2^(p+r). In particular it is divisible by 2^ceil(D/2). Therefore its contribution is zero modulo 2^k whenever D>=2k-1. More generally, if any exact solution family is a union of cosets of a common affine period kernel of dimension D, the same divisibility holds for its whole signed amplitude. This is a safe coefficient pruning rule, not an UNSAT rule. Signed sums and counts must be distinguished. For independently known unique instances, even parity excludes a candidate; for arbitrary instances it does not.

For a dense domain inside its affine hull A, decompose its exact indicator as 1_A - 1_(A\D). A product of such punctured domains expands into a signed sum of affine or partially nonlinear problems, without preserving solution identity termwise. `puncture.py` chooses the hull-minus-holes expansion only when the holes are fewer than the original domain, otherwise bisects a domain by a Boolean coordinate. Affine projection pruning is sound on each term; exact affine domains remain affine after this pruning. The number and total cardinality of nonaffine domains strictly decrease down each branch. The code memoizes exact domain tuples, detects shared affine periods and discards terms at requested 2-adic precision. Exact mode keeps signs and computes Gauss sums at all-affine leaves. `fiber.py` is the split-only exact oracle baseline. Neither is polynomial in general.

A useful rank formula for families of affine punctures: let A_i be affine, B_i an affine hole contained in A_i, choose the all-hole product variation space V0 and choose complementary directions W_i in each enlarged block. In a signed term enlarging the set J of blocks, its variation space is V0 direct-sum (direct-sum_{i in J} W_i). If the affine intersection with occupancy constraints is nonempty, its dimension is

    D(J) = dim ker(L|V0) + sum_{i in J} dim W_i - rank(projected L(W_i), i in J),

where projection is modulo L(V0). This is a monotone nullity parameter. If D(J)>=2k-1 all supersets of J also have zero modular amplitude (empty terms zero too), so prune the whole upper cone before enumerating its terms. A simple sufficient condition is each added block contributes at least one private occupancy-invisible direction, giving D(J)>=|J|. Only subsets of at most 2k-2 enlarged blocks survive at precision k. Thus for fixed k and bounded-size local blocks the resulting modular amplitude oracle is polynomial in the number of blocks even with a fully dense quadratic phase and arbitrary cross-block linear occupancy relations. This condition is restrictive and is not guaranteed for general SAT or Sudoku.

### Native example

`modoracle.c`: m blocks with two bits (x_i,y_i), allowed local choices 01,10,11, i.e. full F2^2 minus the zero point. Occupancy map uses arbitrary 64-bit column a_i times x_i; y_i is invisible. Any signed expansion term with J enlarged blocks has at least |J| independent invisible directions. Modulo 4, every term with |J|>=3 vanishes. Evaluate exactly the empty, singleton and pair terms (each ≤16 assignments), including a fully dense arbitrary quadratic phase across all 2m label bits. The algorithm costs O(m^2) word operations with supplied 64-bit occupancy columns and random-access phase coefficients. Generating/storing dense phase is O(m^2) bits, separate from the timed oracle; if occupancy bit width grows, include its word cost. It works for all phases and targets in this family, not just random draws. For a nonzero occupancy target the all-puncture term is zero, so parity is zero; a nonzero mod-4 result proves a nonempty even solution set. 240/1000 random reference cross-checks exhibited such a nonzero-target detection. No claim that finding one solution on this particular family is hard: occupancy feasibility is linear. This measures exact modular amplitude evaluation, not a speedup over the best SAT solver.

## 3. General phase truncation and sharp visibility theorem

Let S be a finite set of distinct binary labels, with b label coordinates. A phase Q is XOR of selected singleton and pair monomials m_j(x). Then exactly over integers

    (-1)^Q(x) = product_j (1-2 m_j(x)).

Modulo 2^k only products of fewer than k monomials survive. Put N_I=number of solutions with every label in I equal to 1. Summing yields

    A_Q mod 2^k = sum_{J subset phase terms, |J|<k} (-2)^|J| N_(union of variables in J) mod 2^k.

Each count only needs precision k-|J| and degree <=2(k-1). Group equal union masks. A dense phase with O(b^2) terms needs at most sum_{j<k} binom(O(b^2),j) conditioned modular count queries before merging; at fixed k this is polynomial oracle-query overhead. In particular mod4 requires only the root count modulo4 and first/second label moments modulo2. This replaces exponential rank-one Fourier expansions with bounded-order arithmetic moments at low precision. The count oracle itself is not assumed cheap; the Python test computes counts from small explicit sets as a reference.

**Sharp visibility theorem.** For k>=1, any nonempty distinct-label solution set S of size m<2^(2k-1) has at least one quadratic phase with nonzero amplitude modulo 2^k. For independently uniform binary coefficients of every linear and quadratic monomial, success probability is at least 2^(-(k-1)).

Proof: the earlier Lean-verified moment-support theorem guarantees an odd positive-coordinate moment N_I with |I|<=2k-2 (including I empty). Partition I into at most k-1 pairs/singletons; the coefficient of the associated product of phase seed bits in the integer polynomial A(Q) is (-2)^j N_I and has 2-adic valuation j<k. More explicitly write the amplitude as a multilinear polynomial in the random phase seed bits, with coefficients (-2)^|J| N_union(J). Let v be the minimum 2-adic valuation of nonzero coefficients; v<=k-1. Divide the polynomial by 2^v and reduce mod2. It is a nonzero multilinear Boolean polynomial of degree at most v, because the coefficient of every higher-degree term is divisible by a higher power of 2. A nonzero multilinear polynomial of degree d has nonzero values on at least fraction 2^-d: choose a monomial of maximal degree, fix all other seed bits arbitrarily (no strict superset monomial), then the remaining polynomial is nonzero and has some nonzero Boolean evaluation by finite-difference coefficient recovery. Thus the original amplitude is nonzero mod2^k with probability at least 2^-v. Sharpness: for the full affine cube of dimension 2k-1, all quadratic Gauss sums are divisible by 2^k, so m=2^(2k-1) can be invisible under *every* such phase.

In particular mod4 is a complete randomized nonemptiness detector on the promise of at most seven distinct solutions, with at least 1/2 success per independent ideal probe. This is not a complete detector on unrestricted instances. Mod2 is the uniqueness case. `Transport.lean` formally derives the mod4 threshold from the earlier moment theorem using only the zero, singleton and pair phase probes. The full arbitrary-k probability/threshold proof above and Gauss elimination algorithm are not fully formalized in Lean.

### Approximate counting from modular amplitudes

The previous fourth-moment theorem also gives a precision tradeoff without the bounded-count promise if a suitable size bound is known. Let A be the random quadratic signed amplitude, m>0, and let R be the centered residue of A modulo q=2^k (choose the half-open interval [-q/2,q/2)). Since |R|<=|A| and R=A for |A|<q/2,

    0 <= m - E[R^2] <= E[A^2 1_{|A|>=q/2}] <= 4 E[A^4]/q^2 <= 12 m^2/q^2.

Thus q>=sqrt(12m/eps) gives relative bias at most eps, while E[R^4]<=3m^2. Median-of-means gives a relative-error estimate using O(eps^-2 log(1/delta)) independent oracle calls (use eps/2 bias and eps/2 sampling error). The modulus needs about half the log2 count plus O(log(1/eps)) bits. A known upper bound on m can be used; without one, selecting q is an additional problem. After exact affine fiber normalization one applies this to the quotient count rather than the exponentially larger full count. Nonzero modular residue is unconditional evidence of satisfiability; zero is inconclusive. This is a mathematical observation, not an end-to-end implemented sampling/counting speedup.

## 4. Experiments and limits

- `fiber.py`: 1,500 random signed multi-choice XOR oracles and 550 direct Gauss-sum checks matched enumeration. Single affine cube dimension 128 integrated in about 0.016 s, with dense full random quadratic phase; no claim of efficient generation of an arbitrary cube's explicit list.
- `transport.py`: 1,000 symbolic phase integrations checked for *every* small boundary assignment; 2,000 exact joint fiber transports checked against signed enumeration, also modulo 8; 4,131 free dimensions integrated cumulatively and 409 modular prunes. Synthetic symbolic f=256, 12 nonlinear coordinates, 729 allowed nonlinear quotient points; integration plus quotient enumeration ~0.00785 s after phase pullback. This is a constructed favorable family, not a Sudoku runtime. `transport.txt` records the runs.
- `puncture.py`: 6,400 exact/residue comparisons on 1,600 small random instances (exact, mod2, mod4, mod8); 5,223 valuation prunes. Original 27 difficult uniquely solvable Sudokus with 250 recursive calls per puzzle: split-only 8/27 completed, 8 valuation prunes; puncture 7/27 completed, 29 valuation prunes. Aggregate times 26.69 and 23.06 s including LIMIT cases, respectively; all completed scalar results matched independent unique solutions. The new direct amplitude representation is worse than previous native path/MRV solvers on these puzzles. No TE3 evaluation this round; this Python exploration was already too slow. The exact split oracle was also tested on the first five original instances, all matched signed reference, recorded in `exact_first5.csv`; larger exploratory run was interrupted and is not a complete benchmark. No phase terms were integrated at nonzero-dimensional final leaves of unique Sudoku (as mathematically required). Further work should use earlier relational constraints and localized defects instead of only affine projection.
- `phase_residue.py`: 1,600 truncated-residue checks; all 255 nonempty subsets of the 3-dimensional Boolean cube and all 64 linear/quadratic phase choices at k=1,2,3 (765 set/precision cases). Only full size-eight cube is invisible modulo4. Sharp examples through k=4; exact phase distribution moments checked over 5,120 seeds for three small fixed-rank free blocks. The threshold is proved mathematically above; the exhaustive checks do not prove the general result.
- `modoracle.c`: 1,000 independent direct-enumeration cross-checks, 240 nonzero-target even-count nonzero residues. UBSan clean. At 14 blocks, 106 signed terms vs 3^14 original choices, local runtime 0.0000033 s vs 0.1184 s for unoptimized direct enumeration; 4,096 blocks, 8,390,657 terms, ~0.223 s (no brute-force baseline). Timings are single local runs, exclude instance generation and dense phase generation, and compare only against the specified direct reference. They do not establish superiority to optimized solvers for this family. See `modoracle.csv`.

## 5. Formalization and reproduction

From repository root:

```
python3 fiber/fiber.py
python3 fiber/transport.py
python3 fiber/puncture.py
python3 fiber/phase_residue.py
cc -O3 -march=native -Wall -Wextra -Werror fiber/modoracle.c -o /tmp/modoracle
/tmp/modoracle
python3 fiber/puncture.py puzzles.tsv results/mrv.csv 250 puncture
python3 fiber/puncture.py puzzles.tsv results/mrv.csv 250 split
lean -o completion/Completion.olean completion/Completion.lean
LEAN_PATH=completion lean -DwarningAsError=true fiber/Transport.lean
```

Lean file proves the exact pair and radical integrals, arithmetic divisibility cutoff, amplitude-vs-moment identities, signed puncture identity, translation involution and the mod4 threshold using the prior Completion theorem. Check CI for actual kernel verification. Full random-variable distribution, arbitrary-k probability bound, matrix transport correctness, and native/Python implementations are mathematically argued and tested but not certified in Lean. No custom axioms or sorry intended.

Next research target: find a compact signed-affine representation whose *low-nullity terms* are polynomially bounded on genuine SAT instances. The key is the rank/valuation filtration, not merely a low-rank phase or many dummy variables. If we could evaluate low-order conditioned counts and their 2-adic carries cheaply for all isolated instances, a randomized complexity collapse (NP=RP via isolation) would follow. Nothing here proves that or P=NP.
