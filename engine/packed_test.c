// Access the production bit operations directly in this test translation unit.
#include "sudoku.c"
#include <stdio.h>
#include <stdlib.h>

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

static unsigned one[512], small[512], full[512];

static unsigned filter(unsigned a, unsigned b, unsigned c) {
    unsigned exclusive = a & ~(b | c);
    return (full[exclusive] ? exclusive : a) & ~(small[b] | small[c]);
}

static Triple pack(unsigned a, unsigned b, unsigned c) {
    return a | (b << 10) | (c << 20);
}

int main(void) {
    test_permutations();
    for (unsigned i = 0; i < 512; i++) {
        int n = __builtin_popcount(i);
        one[i] = n == 1 ? i : 0;
        small[i] = n <= 3 ? i : 0;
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
    puts("Passed all 134217728 lane triples and all single-digit projections");
}
