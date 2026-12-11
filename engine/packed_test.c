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
                if (!visit(&serial, g[j], &updates)) abort();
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
        unsigned rows[3] = {0}, cols[3] = {0}, link[18], open[9];
        for (unsigned i=0; i<9; i++) if (mask & (1u<<i)) {
            rows[i/3]++;
            cols[i%3]++;
            for (unsigned k=0; k<9; k++)
                boxes[k].row[i/3] |= (1u<<k) << (10*(i%3));
        }
        branch_hints(boxes, link, open);
        int nr = !!rows[0] + !!rows[1] + !!rows[2];
        int nc = !!cols[0] + !!cols[1] + !!cols[2];
        int n = __builtin_popcount(mask);
        for (unsigned k=0; k<9; k++) {
            if (open[k] != (n>1) ||
                link[k] != (nr>1 && nc==n ? 1u<<k : 0) ||
                link[k+9] != (nc>1 && nr==n ? 1u<<k : 0)) abort();
        }
    }
}

int main(void) {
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
