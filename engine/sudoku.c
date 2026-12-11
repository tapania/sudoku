#include "sudoku.h"
#include "events.h"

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
    uint8_t open[9];  // branch estimates only, never used for elimination
} State;

static inline Triple rotate(Triple x) {
    return (x >> 10) | ((x & ALL) << 20);
}

static inline Triple project(Band b, unsigned i) {
    Triple f = b & FULL, r = b >> 30;
    if (i == 0) return f | r;
    if (i == 2) return rotate(f) | rotate(rotate(r));
    return rotate(rotate(f)) | rotate(r);
}

static inline Band lift(Triple x, unsigned i) {
    if (i == 0) return BOTH * x;
    Triple a = rotate(x), b = rotate(a);
    if (i == 2) return b | ((Band)a << 30);
    return a | ((Band)b << 30);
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
    Triple others = rotate(x) | rotate(rotate(x));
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
    unsigned i = k/3, j = k%3;
    Band h = s->band[i], v = s->band[3+j];
    Triple rows = project(h,j), cols = project(v,i);
    Box *box = &s->box[k];
    Triple a = box->row[0] & cols & ((rows & ALL)*ONE);
    Triple b = box->row[1] & cols & (((rows >> 10) & ALL)*ONE);
    Triple c = box->row[2] & cols & ((rows >> 20)*ONE);
    if (a == box->row[0] && b == box->row[1] && c == box->row[2]) {
        COUNT(UNCHANGED);
        return 1;
    }
    // @step Local singles
    Triple u;
    // One pass is enough for soundness. A later change in either
    // projection can trigger another. Keep closure for the ablation.
    do {
        COUNT(LOCAL_PASSES);
        u = a | b | c;
        // A bit is repeated if present in a different column or in
        // multiple cells of this column. The remaining bits are hidden
        // singles. Conflicting assertions cannot pass the leaf check.
        Triple repeated = (a & b) | ((a | b) & c) | rotate(u) | rotate(rotate(u));
        Triple x = singles(a) | (a & ~repeated);
        Triple y = singles(b) | (b & ~repeated);
        Triple z = singles(c) | (c & ~repeated);
        Triple forced = x | y | z;
        // Reuse the singles pass. New singles created by this pass
        // need not be reflected in the estimate until the next visit.
        s->open[k] = 9 - __builtin_popcount(fold(forced));
        Triple keep = ~(forced | rotate(forced) | rotate(rotate(forced)));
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
    if ((present(a) & present(b) & present(c)) != (ONE << 9) || fold(u) != ALL) {
        COUNT(CONTRADICTIONS);
        return 0;
    }
    // @step Band feedback
    box->row[0] = a; box->row[1] = b; box->row[2] = c;
    Triple t = fold(a) | (fold(b)<<10) | (fold(c)<<20);
    Band nh = h & lift(capacity(t),j), nv = v & lift(capacity(u),i);
    // The projected masks often change independently. Store both and
    // use conditional masks to schedule exactly the affected boxes.
    if (nh != h) COUNT(BAND_UPDATES);
    if (nv != v) COUNT(BAND_UPDATES);
    s->band[i] = nh;
    s->band[3+j] = nv;
    *pending = (nh != h ? 7u << (3*i) : 0) | (nv != v ? 73u << j : 0);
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
    if ((queue & (1u << a)) && !visit(s, a, &ma)) return 0;
    if ((queue & (1u << b)) && !visit(s, b, &mb)) return 0;
    if ((queue & (1u << c)) && !visit(s, c, &mc)) return 0;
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

// @step Queue and recursion
static int search(State *s, unsigned pending, int limit, uint8_t *out) {
    COUNT(NODES);

    while (pending) {
        COUNT(SWEEPS);
        if (!visit_group(s, &pending, 0, 4, 8) ||
            !visit_group(s, &pending, 1, 5, 6) ||
            !visit_group(s, &pending, 2, 3, 7)) return 0;
    }
    // @step Branch selection
    // Two distinct permutations differ in at least two boxes. Favor
    // bands where even the two tightest boxes have few open digits.
    // The score is at most 9 + 2*(9+9). It only changes search order.
    unsigned best = 6, score = 46, digits = 0;
    for (unsigned i=0; i<6; i++) {
        Band v = s->band[i];
        if (__builtin_popcountll(v) <= 9) continue;
        unsigned two = unresolved(v);
        unsigned first = i < 3 ? 3*i : i-3, step = i < 3 ? 1 : 3;
        unsigned a = s->open[first], b = s->open[first+step], c = s->open[first+2*step];
        unsigned largest = a > b ? a : b;
        if (c > largest) largest = c;
        unsigned cost = __builtin_popcount(two) + 2*(a+b+c-largest);
        if (cost < score) { best=i; score=cost; digits=two; }
    }
    // @step Solution extraction
    if (best == 6) {
        // Both coordinates of every digit are fixed. Every box must
        // still cover all nine digits and have exactly one per cell.
        for (unsigned k=0; k<9; k++) {
            for (unsigned i=0; i<3; i++) {
                Triple x = s->box[k].row[i];
                if (singles(x) != x) return 0;
                if (out) for (unsigned j=0; j<3; j++)
                    out[k/3*27+k%3*3+i*9+j] = 1 + __builtin_ctz((x >> (j*10)) & ALL);
            }
        }
        COUNT(SOLUTIONS);
        return 1;
    }
    // @step Branch setup
    COUNT(BRANCHES);
    Band band = s->band[best];
    // Prefer a two-way choice. Three or more options require either
    // three distinct offsets or a repeated offset plus another offset.
    Triple f = band & FULL, r = band >> 30, u = f | r;
    unsigned a=u&ALL, b=(u>>10)&ALL, c=u>>20;
    unsigned more = (a & b & c) | (fold(f & r) & ((a&b)|((a|b)&c)));
    if (digits & ~more) digits &= ~more;
    Band opts = band & ((digits & -digits) * (BOTH * ONE));
    Band bit = opts & -opts;
    unsigned dirty = best < 3 ? 7u << (best*3) : 73u << (best-3);
    // @step State copy
    // Split on one permutation versus all remaining permutations.
    State copy = *s;
    copy.band[best] ^= opts ^ bit;
    // @step Queue and recursion
    int n = search(&copy, dirty, limit, out);
    if (n == limit) return n;
    COUNT(SECOND_CHILDREN);
    s->band[best] ^= bit;
    return n + search(s, dirty, limit-n, out ? out+81*n : 0);
}

// @step Initialization
int sudoku_solve(const uint8_t p[81], int limit, uint8_t *out) {
    if (limit != 1 && limit != 2) return -1;
    COUNT(PUZZLES);
    unsigned invalid = 0;
    for (unsigned k=0; k<81; k++) invalid |= p[k] > 9;
    if (invalid) return -1;

    State s;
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
        Triple rows = 0, cols = 0;
        for (unsigned r=0; r<3; r++) {
            Triple clues = 0;
            for (unsigned c=0; c<3; c++) {
                unsigned d = (1u << q[9*r+c]) >> 1;  // zero for blank
                clues |= d << (10*c);
            }
            Triple flags = present(clues);
            s.box[k].row[r] = clues | (FULL ^ (flags - (flags >> 9)));
            cols |= clues;
            rows |= fold(clues) << (10*r);
        }
        // Force a first visit even for a fully clued box.
        s.box[k].row[0] |= 0x80000000u;
        s.band[i] &= ~lift(rotate(rows) | rotate(rotate(rows)), j);
        s.band[3+j] &= ~lift(rotate(cols) | rotate(rotate(cols)), i);
    }
    // @step Digit symmetry
    // A clue in a band allows just one forward offset for its digit.
    // Two distinct forward offsets surviving in all three horizontal
    // bands therefore identify exactly the digits absent from the clues.
    Band common = s.band[0] & s.band[1] & s.band[2];
    unsigned absent = common & (common >> 10) & ALL;
    unsigned rest = absent & (absent - 1);
    if (limit == 2 && rest) {
        // Swapping two absent digits preserves the clues. Establish
        // existence first, since the puzzle may still be inconsistent.
        if (!search(&s, 511, 1, out)) return 0;
        if (out) {
            unsigned a = 1 + __builtin_ctz(absent), b = 1 + __builtin_ctz(rest);
            for (unsigned i = 0; i < 81; i++)
                out[81+i] = out[i] == a ? b : out[i] == b ? a : out[i];
        }
        COUNT(SYMMETRY);
        COUNT(SOLUTIONS);
        return 2;
    }
    return search(&s, 511, limit, out);
}
