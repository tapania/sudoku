// Reuse only the independent exact cover and constraint checks in test.c.
// No production calls during generation.
#define main test_main
#include "test.c"
#undef main

#ifndef HOLDOUT_SEED
#define HOLDOUT_SEED 0x8c39bd72u
#endif
static uint32_t seed = HOLDOUT_SEED;

static unsigned draw(unsigned n) {
    seed ^= seed << 13;
    seed ^= seed >> 17;
    seed ^= seed << 5;
    return seed % n;
}

static int fill(Reference *s) {
    unsigned best = 10, choices = 0;
    int cell = -1;
    for (int i = 0; i < 81; i++) {
        if (s->grid[i]) continue;
        unsigned digits = 511 & ~(s->used[i/9] | s->used[9+i%9] | s->used[18+i/27*3+i%9/3]);
        unsigned n = __builtin_popcount(digits);
        if (!n) return 0;
        if (n < best) {
            best = n;
            choices = digits;
            cell = i;
        }
    }
    if (cell < 0) return 1;
    while (choices) {
        unsigned mask = choices;
        for (unsigned j = draw(best--); j; j--) mask &= mask-1;
        int d = __builtin_ctz(mask);
        choices ^= 1u << d;
        Reference child = *s;
        if (put(&child, cell, d) && fill(&child)) {
            *s = child;
            return 1;
        }
    }
    return 0;
}

int main(void) {
    for (int n = 0; n < 2048; n++) {
        Reference s = {0};
        if (!fill(&s)) abort();
        uint8_t *p = s.grid, solution[81];
        memcpy(solution, p, 81);
        int order[81];
        for (int i = 0; i < 81; i++) {
            int j = draw(i+1);
            if (i != j) order[i] = order[j];
            order[j] = i;
        }
        // Greedy deletion leaves a minimal unique puzzle.
        int last = -1;
        for (int t = 0; t < 81; t++) {
            int i = order[t];
            p[i] = 0;
            if (reference(p) > 1) {
                p[i] = solution[i];
                last = i;
            }
        }
        if (n%8 == 0) p[last] = 0;
        if (n%8 == 1) {
            // Add a wrong but locally legal clue to a unique puzzle.
            Reference given = {0};
            for (int i = 0; i < 81; i++)
                if (p[i] && !put(&given, i, p[i]-1)) abort();
            for (;;) {
                int i = draw(81), d = draw(9);
                if (!p[i] && d+1 != solution[i] && put(&given, i, d)) {
                    p[i] = d+1;
                    break;
                }
            }
        }
        for (int i = 0; i < 81; i++) putchar(p[i] ? '0'+p[i] : '.');
        putchar('\n');
    }
    return ferror(stdout);
}
