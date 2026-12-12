// Access the production bit operations directly in this test translation unit.
#include "sudoku.c"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Compare each packed projection with the six explicit permutations.
static void test_permutations(void) {
    static const unsigned perm[6][3] = {
        {0,1,2}, {1,2,0}, {2,0,1}, {0,2,1}, {1,0,2}, {2,1,0}
    };
    for (unsigned i = 0; i < 3; i++) {
        for (unsigned mask = 0; mask < 64; mask++) {
            Band b = 0;
            Triple lines = 0;
            for (unsigned j = 0; j < 6; j++) if (mask & (1u << j)) {
                b |= (Band)ALL << (10*j);
                lines |= (Triple)ALL << (10*perm[j][i]);
            }
            if (project(b,i) != lines) abort();
            if (unresolved(b) != (__builtin_popcount(mask) >= 2 ? ALL : 0)) abort();
        }
        for (unsigned mask = 0; mask < 8; mask++) {
            Band b = 0;
            Triple lines = 0;
            for (unsigned j = 0; j < 3; j++)
                if (mask & (1u << j)) lines |= (Triple)ALL << (10*j);
            for (unsigned j = 0; j < 6; j++)
                if (mask & (1u << perm[j][i])) b |= (Band)ALL << (10*j);
            if (lift(lines,i) != b) abort();
        }
    }
}

static unsigned one[512], full[512];

static unsigned filter(unsigned a, unsigned b, unsigned c) {
    unsigned exclusive = a & ~(b | c);
    return full[exclusive] ? exclusive : a;
}

static Triple pack(unsigned a, unsigned b, unsigned c) {
    return a | (b << 10) | (c << 20);
}

// Every incoming queue, including queues with a box that schedules
// itself. Compare merging once per group with serial flag updates.
static void test_queue(void) {
    const unsigned groups[3][3] = {{0,4,8}, {1,5,6}, {2,3,7}};
    State start = {0};
    for (unsigned k = 0; k < 6; k++) start.band[k] = BOTH * FULL;
    for (unsigned k = 0; k < 9; k++)
        start.box[k] = (Box){{pack(1,2,4) | 0x80000000u, FULL, FULL}};
    for (unsigned i = 0; i < 3; i++) {
        const unsigned *g = groups[i];
        for (unsigned mask = 0; mask < 512; mask++) {
            State batched = start, serial = start;
            unsigned queue = mask, expected = mask;
            if (!visit_group(&batched, &queue, g[0], g[1], g[2])) abort();
            for (unsigned j = 0; j < 3; j++) {
                unsigned bit = 1u << g[j], updates = 0;
                if (!(expected & bit)) continue;
                State before = serial;
                if (!visit(&serial, g[j], &updates)) abort();
                unsigned h = g[j]/3, v = g[j]%3;
                unsigned dirty = (before.band[h] != serial.band[h] ? 7u << (3*h) : 0) |
                    (before.band[v+3] != serial.band[v+3] ? 73u << v : 0);
                if (updates != dirty) abort();
                expected = (expected & ~bit) | updates;
            }
            if (queue != expected ||
                memcmp(batched.band, serial.band, sizeof serial.band) ||
                memcmp(batched.box, serial.box, sizeof serial.box)) abort();
        }
    }
}

// Every possible pattern for one digit, independently counted by line.
static void test_hints(void) {
    for (unsigned mask=0; mask<512; mask++) {
        Box boxes[9] = {0};
        unsigned rows[3] = {0}, cols[3] = {0}, link[18];
        for (unsigned i=0; i<9; i++) if (mask & (1u<<i)) {
            rows[i/3]++;
            cols[i%3]++;
            for (unsigned k=0; k<9; k++)
                boxes[k].row[i/3] |= (1u<<k) << (10*(i%3));
        }
        branch_hints(boxes, link);
        int nr = !!rows[0] + !!rows[1] + !!rows[2];
        int nc = !!cols[0] + !!cols[1] + !!cols[2];
        int n = __builtin_popcount(mask);
        int span = nr > 1 && nc > 1;
        int odd_row = (rows[0] | rows[1] | rows[2]) & 1;
        int odd_col = (cols[0] | cols[1] | cols[2]) & 1;
        for (unsigned k=0; k<9; k++) {
            unsigned h = (nr > 1 && nc == n) | ((span && odd_col) << 9);
            unsigned v = (nc > 1 && nr == n) | ((span && odd_row) << 9);
            if (link[k] != h << k || link[k+9] != v << k) abort();
        }
    }
}

// Count supporting cells directly for both orientations of each line.
static void test_order(void) {
    State s = {0};
    for (unsigned i=0; i<6; i++)
        for (unsigned d=1; d<=ALL; d<<=1)
            for (unsigned pattern=0; pattern<512; pattern++) {
                unsigned supports[6] = {0};
                for (unsigned j=0; j<3; j++) {
                    unsigned k = i < 3 ? 3*i+j : i-3+3*j;
                    s.box[k] = (Box){0};
                    for (unsigned r=0; r<3; r++)
                        for (unsigned c=0; c<3; c++) {
                            if (!(pattern & (1u << ((3*r+c+j)%9)))) continue;
                            s.box[k].row[r] |= d << (10*c);
                            for (unsigned p=0; p<6; p++) {
                                unsigned line = (p+(p<3 ? j : 3-j))%3;
                                supports[p] += (i < 3 ? r : c) == line;
                            }
                        }
                }
                for (unsigned p=0; p<6; p++)
                    for (unsigned q=p+1; q<6; q++) {
                        Band a = (Band)d << (10*p), b = (Band)d << (10*q);
                        Band expected = supports[p] <= supports[q] ? a : b;
                        if (prefer(&s, i, a|b, a) != expected) abort();
                    }
            }
}

#if defined(SUDOKU_NEON) || defined(SUDOKU_AVX512)
static unsigned random_bits(void) {
    static uint32_t x = 0xc13e1775u;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    return x;
}
#endif

#ifdef SUDOKU_AVX512
// Check every byte position, including the boundary between the two
// input loads. A one-clue grid determines exactly two of the six bands.
static void test_avx512_io(void) {
    uint8_t p[81] = {0}, out[83] = {0};
    State s;
    for (unsigned cell=0; cell<81; cell++) {
        unsigned i = cell/27, j = cell%9/3;
        unsigned r = cell/9%3, c = cell%3;
        for (unsigned d=1; d<=9; d++) {
            unsigned bit = 1u << (d-1);
            p[cell] = d;
            if (!initialize_avx512(&s, p)) abort();
            for (unsigned k=0; k<6; k++) {
                Band expected = BOTH * FULL;
                if (k == i) expected &= ~lift(other_lines(bit << (10*r)), j);
                if (k == j+3) expected &= ~lift(other_lines(bit << (10*c)), i);
                if (s.band[k] != expected) abort();
            }
            for (unsigned k=0; k<9; k++)
                for (unsigned row=0; row<3; row++) {
                    Triple expected = FULL | (row == 0 ? 0x80000000u : 0);
                    if (k == 3*i+j && row == r) expected ^= (ALL ^ bit) << (10*c);
                    if (s.box[k].row[row] != expected) abort();
                }
        }
        p[cell] = 10;
        if (initialize_avx512(&s, p)) abort();
        p[cell] = 0;
    }

    // Independent singletons distinguish every position of the output
    // shuffles. Sentinels catch writes past the 81-byte destination.
    for (unsigned trial=0; trial<256; trial++) {
        for (unsigned cell=0; cell<81; cell++) {
            p[cell] = 1 + random_bits()%9;
            Triple *row = &s.box[cell/27*3+cell%9/3].row[cell/9%3];
            if (cell%3 == 0) *row = 0;
            *row |= 1u << (10*(cell%3)+p[cell]-1);
        }
        out[0] = out[82] = 255;
        if (!extract_avx512(&s, out+1) || memcmp(out+1,p,81) ||
            out[0] != 255 || out[82] != 255) abort();
        s.box[trial%9].row[trial/9%3] |= 3u << (10*(trial/27%3));
        if (extract_avx512(&s, NULL)) abort();
    }
}

static void test_avx512_choices(void) {
    for (unsigned trial=0; trial<8192; trial++) {
        State s;
        for (unsigned i=0; i<6; i++) {
            Band v = random_bits();
            v |= (Band)random_bits() << 32;
            s.band[i] = v & (BOTH * FULL);
            if (trial % 8 == 0) s.band[i] = BOTH * FULL; // ties
            if (trial % 8 == 1 && i != trial/8%6) s.band[i] = ALL;
        }
        s.band[trial/8%6] |= BOTH; // at least one choice
        for (unsigned k=0; k<9; k++)
            for (unsigned r=0; r<3; r++) s.box[k].row[r] = random_bits() & FULL;
        unsigned link[18];
        branch_hints(s.box,link);
        BoxGroups g = hints_avx512(s.box);
        for (unsigned i=0; i<6; i++) {
            unsigned k = i < 3 ? 3*i : i+6, step = i < 3 ? 1 : 3;
            if (g.first[i] != link[k] || g.middle[i] != link[k+step] ||
                g.last[i] != link[k+2*step]) abort();
        }
        Band expected, actual;
        if (choose(&s, HINT_THRESHOLD, &expected) != choose_avx512(&s, &actual) ||
            expected != actual) abort();
    }
}
#endif

#ifdef SUDOKU_NEON
// Vary the candidates around a known completion. Include contradictory
// boxes and random restrictions on both orientations of the bands.
// Compare all 54 domains and 81 cells, even on unsolved fixed points.
static void test_initial(void) {
    for (unsigned trial=0; trial<8192; trial++) {
        State s = {0};
        InitialBoxes boxes;
        for (unsigned r=0; r<3; r++)
            for (unsigned j=3; j<12; j+=4) boxes.row[r][j] = FULL;
        for (unsigned i=0; i<6; i++) {
            s.band[i] = BOTH * FULL;
            if (trial % 4 == 1) {
                Triple f = random_bits() & random_bits() & random_bits() & FULL;
                Triple r = random_bits() & random_bits() & random_bits() & FULL;
                s.band[i] &= ~(f | ((Band)r << 30));
            }
        }
        for (unsigned k=0; k<9; k++)
            for (unsigned r=0; r<3; r++) {
                Triple x = random_bits() & FULL;
                if (trial & 2) x &= random_bits();
                for (unsigned c=0; c<3; c++) {
                    unsigned digit = (k/3 + 3*r + 3*(k%3) + c)%9;
                    x |= 1u << (10*c + digit);
                }
                if (trial % 8 == 3 && k == trial%9) x &= ~ALL;
                if (r == 0) x |= 0x80000000u;
                boxes.row[r][initial_index(k)] = s.box[k].row[r] = x;
            }
        State vector = s;
        int ok = initial_propagate(&vector, &boxes);
        unsigned pending = 511;
        int scalar_ok = 1;
        while (pending && scalar_ok)
            scalar_ok = visit_group(&s, &pending, 0,4,8) &&
                        visit_group(&s, &pending, 1,5,6) &&
                        visit_group(&s, &pending, 2,3,7);
        if (ok != scalar_ok) abort();
        if (ok && (memcmp(s.band, vector.band, sizeof s.band) ||
                   memcmp(s.box, vector.box, sizeof s.box))) abort();
    }
}
#endif

int main(void) {
#ifdef SUDOKU_AVX512
    test_avx512_io();
    test_avx512_choices();
    puts("Passed AVX-512 input, output and 8192 scalar branch comparisons");
#endif
#ifdef SUDOKU_NEON
    test_initial();
    puts("Passed 8192 NEON vs scalar propagation checks");
#endif
    test_order();
    test_hints();
    test_queue();
    test_permutations();
    for (unsigned i = 0; i < 512; i++) {
        int n = __builtin_popcount(i);
        one[i] = n == 1 ? i : 0;
        full[i] = n >= 3;
    }
    for (unsigned a = 0; a < 512; a++)
        for (unsigned b = 0; b < 512; b++)
            for (unsigned c = 0; c < 512; c++) {
                Triple x = pack(a,b,c);
                if (singles(x) != pack(one[a],one[b],one[c]) ||
                    capacity(x) != pack(filter(a,b,c),filter(b,c,a),filter(c,a,b))) {
                    fprintf(stderr, "Lane mismatch %u %u %u\n", a,b,c);
                    return 1;
                }
            }
    puts("Passed queue merge checks, 134217728 lane triples and all single-digit projections");
}
