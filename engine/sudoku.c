#include "sudoku.h"
#include "events.h"

// Optional observation points for the browser build. Native builds
// discard the calls and their arguments before compilation.
#ifndef SUDOKU_TRACE
#define SUDOKU_TRACE(...) ((void)0)
#endif

// Each band (three rows, or three columns) contains three boxes. For
// each digit, box i must map to a distinct local line. Its six possible
// permutations are j+i and j-i mod 3, with j=0,1,2. Store one 9-bit
// digit set per permutation, in six 10-bit lanes of a single word.
typedef uint32_t Triple;
typedef uint64_t Band;
enum { ALL = 511, ONE = 1 + (1<<10) + (1<<20), FULL = ALL * ONE };
#define BOTH (UINT64_C(1) + (UINT64_C(1)<<30))
typedef struct { Triple row[3]; } Box;
typedef struct {
    Band band[6];
    Box box[9];
} State;

#if defined(__AVX512VBMI__) && defined(__AVX512VPOPCNTDQ__) && defined(__AVX512VL__) && \
    defined(__AVX512BW__) && defined(__AVX512CD__) && defined(__has_builtin)
#if __has_builtin(__builtin_shufflevector) && !defined(SUDOKU_SCALAR) && !defined(SUDOKU_CLOSURE)
#define SUDOKU_AVX512
#include "avx512.h"
#endif
#endif

static inline Triple other_lines(Triple x) {
    return ((x >> 10) | (x << 10) | (x >> 20) | (x << 20)) & FULL;
}

static inline Triple project(Band b, unsigned i) {
    Triple f = b & FULL, r = b >> 30;
    if (i == 0) return f | r;
    // Opposite cyclic shifts. Mask once after combining the two directions.
    if (i == 2) return ((f>>10) | (f<<20) | (r>>20) | (r<<10)) & FULL;
    return ((f>>20) | (f<<10) | (r>>10) | (r<<20)) & FULL;
}

static inline Band lift(Triple x, unsigned i) {
    // The second copy supplies the wraparound bits for both rotations.
    Band p = ((Band)x << 30) | x;
    if (i == 0) return p;
    unsigned shift = i * 10;
    return ((p >> shift) & FULL) | ((p << shift) & ((Band)FULL << 30));
}

static inline unsigned fold(Triple x) {
    return (x | (x >> 10) | (x >> 20)) & ALL;
}

// The extra bit in each lane catches the carry if and only if nonzero.
static inline Triple present(Triple x) {
    return (x + FULL) & (ONE << 9);
}

// Adding 511 subtracts one modulo 512 in each lane. AND with the
// original removes one set bit. An empty lane stays empty.
static inline Triple singles(Triple x) {
    Triple many = x & (x + FULL);
    Triple flags = present(many);
    return x & ~(flags - (flags >> 9));
}

// @step Band feedback
// A line has three cells. Once three digits can occur only there,
// remove every other digit from that line. With four or more confined
// digits there is no solution, so this restriction remains sound.
static inline Triple capacity(Triple x) {
    Triple others = other_lines(x);
    Triple only = x & ~others;
    Triple remaining = only & (only + FULL);
    remaining &= remaining + FULL;
    Triple flags = present(remaining);
    Triple saturated = flags - (flags >> 9);
    return x & ~(others & saturated);
}

// @step Box projection
static __attribute__((always_inline)) inline int visit(State *s, unsigned k, unsigned *pending) {
    COUNT(VISITS);
    SUDOKU_TRACE(VISIT, s, k, 0, 0, 0);
    unsigned i = k/3, j = k%3;
    Band h = s->band[i], v = s->band[3+j];
    Triple rows = project(h,j), cols = project(v,i);
    Box *box = &s->box[k];
    Triple a = box->row[0] & cols & ((rows & ALL)*ONE);
    Triple b = box->row[1] & cols & (((rows >> 10) & ALL)*ONE);
    Triple c = box->row[2] & cols & ((rows >> 20)*ONE);
#ifdef SUDOKU_AVX512
    // Combine all differences before branching on x86.
    if (((a ^ box->row[0]) | (b ^ box->row[1]) | (c ^ box->row[2])) == 0) {
#else
    if (a == box->row[0] && b == box->row[1] && c == box->row[2]) {
#endif
        COUNT(UNCHANGED);
        return 1;
    }
    // @step Local singles
    SUDOKU_TRACE(PROJECT, s, k, a, b, c);
    Triple u;
    // One pass is enough for soundness. A later change in either
    // projection can trigger another. Keep closure for the ablation.
    do {
        COUNT(LOCAL_PASSES);
        u = a | b | c;
        // A bit is repeated if present in a different column or in
        // multiple cells of this column. The remaining bits are hidden
        // singles. Conflicting assertions cannot pass the leaf check.
        Triple repeated = (a & b) | ((a | b) & c) | other_lines(u);
        Triple x = singles(a) | (a & ~repeated);
        Triple y = singles(b) | (b & ~repeated);
        Triple z = singles(c) | (c & ~repeated);
        Triple forced = x | y | z;
        Triple keep = ~(fold(forced) * ONE);
        Triple fx = present(x), fy = present(y), fz = present(z);
        Triple na = x | (a & keep & ~(fx - (fx >> 9)));
        Triple nb = y | (b & keep & ~(fy - (fy >> 9)));
        Triple nc = z | (c & keep & ~(fz - (fz >> 9)));
#ifdef SUDOKU_CLOSURE
        if (na == a && nb == b && nc == c) break;
#endif
        a = na; b = nb; c = nc;
        u = a | b | c;
#ifndef SUDOKU_CLOSURE
        break;
#endif
    } while (1);
    SUDOKU_TRACE(SINGLES, s, k, a, b, c);
    if ((present(a) & present(b) & present(c)) != (ONE << 9) || fold(u) != ALL) {
        SUDOKU_TRACE(FAILED, s, k, a, b, c);
        COUNT(CONTRADICTIONS);
        return 0;
    }
    // @step Band feedback
    box->row[0] = a; box->row[1] = b; box->row[2] = c;
    Triple t = fold(a) | (fold(b)<<10) | (fold(c)<<20);
    Triple rh = capacity(t), cv = capacity(u);
    // Each surviving line is a subset of its projection. Removing a
    // projected bit eliminates at least one supporting permutation, so
    // the queue can be computed without waiting for the two lifts.
    if (rh != rows) COUNT(BAND_UPDATES);
    if (cv != cols) COUNT(BAND_UPDATES);
    s->band[i] = h & lift(rh,j);
    s->band[3+j] = v & lift(cv,i);
    *pending = (rh != rows ? 7u << (3*i) : 0) | (cv != cols ? 73u << j : 0);
    SUDOKU_TRACE(FEEDBACK, s, k, *pending, 0, 0);
    return 1;
}

// @step Queue and recursion
// The three boxes must occupy different bands AND different stacks.
// No visit can change a sibling's inputs or schedule that sibling.
// Clear all three flags together, then merge their independent updates.
// Keep self-rescheduling when a line has just become saturated.
static __attribute__((always_inline)) inline int visit_group(
        State *s, unsigned *pending, unsigned a, unsigned b, unsigned c) {
    unsigned queue = *pending;
    unsigned ma = 0, mb = 0, mc = 0;
#ifdef SUDOKU_EVENTS
    uint64_t before = events[VISITS] - events[UNCHANGED];
#endif
    if ((queue & (1u << a)) && !visit(s, a, &ma)) return 0;
    if ((queue & (1u << b)) && !visit(s, b, &mb)) return 0;
    if ((queue & (1u << c)) && !visit(s, c, &mc)) return 0;
#ifdef SUDOKU_EVENTS
    record_group(events[VISITS] - events[UNCHANGED] - before);
#endif
    unsigned group = (1u << a) | (1u << b) | (1u << c);
    *pending = (queue & ~group) | ma | mb | mc;
    return 1;
}

// @step Branch selection
static inline unsigned unresolved(Band v) {
    Triple f = v & FULL, r = v >> 30;
    // A digit repeats at the same offset in opposite directions,
    // or at two different offsets in either direction.
    Triple u = f | r;
    return fold((f & r) | (u & (u >> 10)) | (u & (u >> 20)));
}

// Mark the earlier lane of every pair sharing a digit. Fold to get a digit set.
static inline Triple repeated_lanes(Triple x) {
    return x & ((x >> 10) | (x >> 20));
}

static inline unsigned majority(unsigned a, unsigned b, unsigned c) {
    return (a & b) | ((a | b) & c);
}

// A horizontal decision is especially useful when the digit spans rows
// and each candidate column supports only one row. Removing a row then
// removes its columns too. Transpose the test for vertical decisions.
// Compute these hints only at branch points, never inside propagation.
static inline void branch_hints(const Box boxes[9], unsigned link[18]) {
#if defined(__clang__) && !defined(SUDOKU_SANITIZE)
#pragma clang loop vectorize_width(4) interleave_count(1)
#endif
    for (unsigned k=0; k<9; k++) {
        Triple a = boxes[k].row[0], b = boxes[k].row[1], c = boxes[k].row[2];
        unsigned rows = majority(fold(a), fold(b), fold(c));
        unsigned cols = fold(repeated_lanes(a | b | c));
        unsigned same_col = fold(majority(a, b, c));
        unsigned same_row = fold(repeated_lanes(a) | repeated_lanes(b) | repeated_lanes(c));
        // For a two-permutation choice the digit spans at most two
        // rows. Odd column support therefore means just one cell.
        // On wider choices it is only a hint, as three is also odd.
        unsigned odd_col = fold(a ^ b ^ c);
        unsigned odd_row = ((a ^ (a >> 10) ^ (a >> 20)) |
                             (b ^ (b >> 10) ^ (b >> 20)) |
                             (c ^ (c >> 10) ^ (c >> 20))) & ALL;
        unsigned span = rows & cols;
        link[k] = (rows & ~same_col) | ((span & odd_col) << 9);
        link[k+9] = (cols & ~same_row) | ((span & odd_row) << 9);
    }
}

enum { HINT_THRESHOLD = 80 };

static inline unsigned choose(const State *s, unsigned total, Band *options) {
    // When few alternatives remain, computing links costs more than
    // it saves. Each resolved band has exactly nine set bits.
    if (total < HINT_THRESHOLD) {
        unsigned best = 0, narrow = 55;
        for (unsigned i=0; i<6; i++) {
            unsigned width = __builtin_popcountll(s->band[i]);
            if (width > 9 && width < narrow) {
                narrow = width;
                best = i;
            }
        }
        Band v = s->band[best];
        unsigned d = unresolved(v);
        *options = v & ((d & -d) * (BOTH * ONE));
        return best;
    }

    unsigned link[18];
    branch_hints(s->box, link);
    unsigned best = 0, digits = 0;
    int score = 100;
#ifdef __clang__
#pragma clang loop unroll(full)
#endif
    for (unsigned i=0; i<6; i++) {
        Band v = s->band[i];
        unsigned choices = unresolved(v);

        // Prefer a two-way split within each band. A third permutation
        // needs three offsets or a repeated offset plus another offset.
        Triple f = v & FULL, r = v >> 30, u = f | r;
        unsigned a = u & ALL, b = (u >> 10) & ALL, c = u >> 20;
        unsigned more = (a & b & c) | (fold(f & r) & majority(a,b,c));
        if (choices & ~more) choices &= ~more;

        unsigned k = i < 3 ? 3*i : i+6, step = i < 3 ? 1 : 3;
        unsigned p = link[k], q = link[k+step], t = link[k+2*step];
        unsigned eligible = choices | (choices << 9);
        unsigned pair = eligible & majority(p, q, t);
        unsigned one = choices & (p | q | t);
        unsigned two = pair & ALL, partial = pair >> 9;
        unsigned mixed = one & partial;

        // Prefer narrow domains. Credit full links in one and two
        // boxes, partial links in two, and a digit with both kinds.
        int links = (one != 0) + (two != 0) + (partial != 0) + (mixed != 0);
        int cost = __builtin_popcountll(v) - 16*links;
        if (!choices) cost = 100;
        if (cost < score) {
            best = i;
            score = cost;
            digits = two ? two : mixed ? mixed : one ? one : partial ? partial : choices;
        }
    }
    *options = s->band[best] & ((digits & -digits) * (BOTH * ONE));
    return best;
}

// For a binary split, try the permutation with fewer supporting cells
// first. This only reorders the children and cannot prune a solution.
static inline Band prefer(const State *s, unsigned best, Band opts, Band bit) {
    Band rest = opts ^ bit;
    if (rest & (rest - 1)) return bit;
    int delta = 0;
    for (unsigned j=0; j<3; j++) {
        Triple left = project(bit, j), right = project(rest, j);
        unsigned k = best < 3 ? 3*best+j : best-3+3*j;
        for (unsigned r=0; r<3; r++) {
            Triple cells = s->box[k].row[r];
            Triple a = best < 3 ? ((left >> (10*r)) & ALL)*ONE : left;
            Triple b = best < 3 ? ((right >> (10*r)) & ALL)*ONE : right;
            delta += __builtin_popcount(cells & a) - __builtin_popcount(cells & b);
        }
    }
    return delta > 0 ? rest : bit;
}

// @step Queue and recursion
static int search(State *s, unsigned pending, int limit, uint8_t *out) {
    COUNT(NODES);
    SUDOKU_TRACE(NODE, s, pending, 0, 0, 0);

    while (pending) {
        COUNT(SWEEPS);
        if (!visit_group(s, &pending, 0, 4, 8) ||
            !visit_group(s, &pending, 1, 5, 6) ||
            !visit_group(s, &pending, 2, 3, 7)) return 0;
    }
    // @step Solution extraction
    // At a fixed point every digit has at least one permutation per band.
    unsigned total = 0;
    for (unsigned i=0; i<6; i++) total += __builtin_popcountll(s->band[i]);
    if (total == 54) {
#ifdef SUDOKU_AVX512
        if (!extract_avx512(s, out)) return 0;
#else
        // Both coordinates of every digit are fixed. Every box must
        // still cover all nine digits and have exactly one per cell.
        for (unsigned k=0; k<9; k++) {
            for (unsigned i=0; i<3; i++) {
                Triple x = s->box[k].row[i];
                if (singles(x) != x) {
                    SUDOKU_TRACE(FAILED, s, k, s->box[k].row[0], s->box[k].row[1], s->box[k].row[2]);
                    return 0;
                }
                if (out) for (unsigned j=0; j<3; j++)
                    out[k/3*27+k%3*3+i*9+j] = 1 + __builtin_ctz((x >> (j*10)) & ALL);
            }
        }
#endif
        SUDOKU_TRACE(SOLVED, s, 0, 0, 0, 0);
        COUNT(SOLUTIONS);
        return 1;
    }
    // @step Branch selection
    COUNT(BRANCHES);
    Band opts;
#ifdef SUDOKU_AVX512
    unsigned best = total >= HINT_THRESHOLD ? choose_avx512(s, &opts) : choose(s, total, &opts);
#else
    unsigned best = choose(s, total, &opts);
#endif
    Band bit = opts & -opts;
    // Ordering children pays off when both the board and the selected
    // band are still open. On tight bands it can prolong a failed guess.
    if (limit == 1 && total >= 128 && __builtin_popcountll(s->band[best]) >= 16)
        bit = prefer(s, best, opts, bit);
    // @step Branch setup
    unsigned dirty = best < 3 ? 7u << (best*3) : 73u << (best-3);
    // @step State copy
    // Split on one permutation versus all remaining permutations.
    State copy = *s;
    copy.band[best] ^= opts ^ bit;
    SUDOKU_TRACE(SPLIT, s, best, __builtin_ctzll(bit), 0, 0);
    // @step Queue and recursion
    int n = search(&copy, dirty, limit, out);
    if (n == limit) return n;
    COUNT(SECOND_CHILDREN);
    SUDOKU_TRACE(RETRY, s, best, __builtin_ctzll(bit), 0, 0);
    s->band[best] ^= bit;
    return n + search(s, dirty, limit-n, out ? out+81*n : 0);
}

#if defined(__aarch64__) && defined(__ARM_NEON) && defined(__has_builtin)
#if __has_builtin(__builtin_shufflevector) && !defined(SUDOKU_SCALAR) && !defined(SUDOKU_CLOSURE)
#define SUDOKU_NEON
#include "initial_neon.h"
#endif
#endif

// @step Initialization
int sudoku_solve(const uint8_t p[81], int limit, uint8_t *out) {
    if (limit != 1 && limit != 2) return -1;
    COUNT(PUZZLES);
#ifdef SUDOKU_AVX512
    State s;
    if (!initialize_avx512(&s, p)) return -1;
#else
    unsigned invalid = 0;
    for (unsigned k=0; k<81; k++) invalid |= p[k] > 9;
    if (invalid) return -1;

    State s;
#ifdef SUDOKU_NEON
    InitialBoxes boxes;
    for (unsigned r=0; r<3; r++)
        boxes.row[r][3] = boxes.row[r][7] = boxes.row[r][11] = FULL;
#endif
    for (unsigned i=0; i<6; i++) s.band[i] = BOTH * FULL;
    // Aggregate the forbidden lines of all clues in a box. A clue in
    // line r rules out the other two lines, even for duplicate clues.
    // Lift distributes over OR, so only two lifts per box are needed.
#ifdef __clang__
#pragma clang loop unroll(full)
#endif
    for (unsigned k=0; k<9; k++) {
        unsigned i = k/3, j = k%3;
        const uint8_t *q = p + 27*i + 3*j;
        Box box;
        Triple rows = 0, cols = 0;
        for (unsigned r=0; r<3; r++) {
            Triple clues = 0;
            for (unsigned c=0; c<3; c++) {
                unsigned d = (1u << q[9*r+c]) >> 1;  // zero for blank
                clues |= d << (10*c);
            }
            Triple flags = present(clues);
            box.row[r] = clues | (FULL ^ (flags - (flags >> 9)));
            cols |= clues;
            rows |= fold(clues) << (10*r);
        }
        // Force a first visit even for a fully clued box.
        box.row[0] |= 0x80000000u;
#ifdef SUDOKU_NEON
        for (unsigned r=0; r<3; r++) boxes.row[r][initial_index(k)] = box.row[r];
#else
        s.box[k] = box;
#endif
        s.band[i] &= ~lift(other_lines(rows), j);
        s.band[3+j] &= ~lift(other_lines(cols), i);
    }
#endif
    // @step Digit symmetry
    // A clue in a band allows just one forward offset for its digit.
    // Two distinct forward offsets surviving in all three horizontal
    // bands therefore identify exactly the digits absent from the clues.
    Band common = s.band[0] & s.band[1] & s.band[2];
    unsigned absent = common & (common >> 10) & ALL;
    unsigned rest = absent & (absent - 1);
    unsigned pending = 511;
#ifdef SUDOKU_NEON
    // @step Initial propagation
    if (!initial_propagate(&s, &boxes)) {
        COUNT(NODES);
        COUNT(CONTRADICTIONS);
        return 0;
    }
    pending = 0;
#endif
    // @step Digit symmetry
    if (limit == 2 && rest) {
        // Swapping two absent digits preserves the clues. Establish
        // existence first, since the puzzle may still be inconsistent.
        if (!search(&s, pending, 1, out)) return 0;
        if (out) {
            unsigned a = 1 + __builtin_ctz(absent), b = 1 + __builtin_ctz(rest);
            for (unsigned i = 0; i < 81; i++)
                out[81+i] = out[i] == a ? b : out[i] == b ? a : out[i];
        }
        COUNT(SYMMETRY);
        COUNT(SOLUTIONS);
        return 2;
    }
    return search(&s, pending, limit, out);
}
