#include "input.h"
#include "sudoku.h"
#include <stdio.h>
#include <stdlib.h>

// Independent exact cover. Rebuild all 324 columns at every decision
// and branch on the shortest uncovered column. No band machinery.
typedef struct {
    unsigned used[27];
    uint8_t grid[81];
} Reference;

static int put(Reference *s, int i, int d) {
    unsigned bit = 1u << d;
    int r = i/9, c = 9+i%9, b = 18+i/27*3+i%9/3;
    if ((s->used[r] | s->used[c] | s->used[b]) & bit) return 0;
    s->used[r] |= bit;
    s->used[c] |= bit;
    s->used[b] |= bit;
    s->grid[i] = d+1;
    return 1;
}

static int count(Reference s, int limit) {
    unsigned size[324] = {0}, options[324][9];
    int best = -1;
    for (int i = 0; i < 81; i++) {
        if (s.grid[i]) continue;
        int units[] = {i/9, 9+i%9, 18+i/27*3+i%9/3};
        unsigned blocked = s.used[units[0]] | s.used[units[1]] | s.used[units[2]];
        for (int d = 0; d < 9; d++) {
            if (blocked & (1u << d)) continue;
            unsigned placement = 9*i+d;
            options[i][size[i]++] = placement;
            for (int j = 0; j < 3; j++) {
                int col = 81 + units[j]*9+d;
                options[col][size[col]++] = placement;
            }
        }
        if (!size[i]) return 0;
        if (best < 0 || size[i] < size[best]) best = i;
    }
    if (best < 0) return 1;
    for (int j = 81; j < 324; j++) {
        if (s.used[(j-81)/9] & (1u << (j%9))) continue;
        if (!size[j]) return 0;
        if (size[j] < size[best]) best = j;
    }
    int total = 0;
    for (unsigned j = 0; j < size[best] && total < limit; j++) {
        unsigned p = options[best][j];
        Reference child = s;
        if (!put(&child, p/9, p%9)) abort();
        total += count(child, limit-total);
    }
    return total;
}

static int reference(const uint8_t *p) {
    Reference s = {0};
    for (int i = 0; i < 81; i++)
        if (p[i] && !put(&s, i, p[i]-1)) return 0;
    return count(s, 2);
}

static unsigned cases[3];

static void check(const uint8_t *p) {
    int expected = reference(p);
    for (int limit = 1; limit <= 2; limit++) {
        uint8_t out[163];
        memset(out, 255, sizeof out);
        int n = sudoku_solve(p, limit, out);
        if (n != (expected < limit ? expected : limit) ||
            n != sudoku_solve(p, limit, NULL) || out[81*limit] != 255 ||
            (n == 2 && !memcmp(out, out+81, 81))) goto fail;
        for (int j = 0; j < n; j++) {
            Reference s = {0};
            for (int i = 0; i < 81; i++) {
                int d = out[j*81+i];
                if (d < 1 || d > 9 || (p[i] && p[i] != d) || !put(&s, i, d-1)) goto fail;
            }
        }
    }
    cases[expected]++;
    return;
fail:
    fprintf(stderr, "Expected count (cap 2) %d on ", expected);
    for (int i = 0; i < 81; i++) fputc('0'+p[i], stderr);
    fputc('\n', stderr);
    exit(1);
}

static uint32_t next(void) {
    static uint32_t seed = 93751;
    seed ^= seed << 13;
    seed ^= seed >> 17;
    seed ^= seed << 5;
    return seed;
}

int main(int argc, char **argv) {
    uint8_t p[81] = {0}, solved[81];
    check(p);
    // The box initializer must validate before shifting by a clue value.
    for (int i = 0; i < 81; i++) {
        p[i] = 10;
        if (sudoku_solve(p, 1, NULL) != -1) return 1;
        p[i] = 255;
        if (sudoku_solve(p, 2, NULL) != -1) return 1;
        p[i] = 0;
    }
    // OR-ing clues by local line must preserve contradictions even
    // when the same digit occurs twice in one local row or column.
    for (int k = 0; k < 9; k++) {
        int base = k/3*27 + k%3*3;
        for (int a = 0; a < 9; a++) {
            for (int b = 0; b < a; b++) {
                int i = base + a/3*9 + a%3, j = base + b/3*9 + b%3;
                p[i] = p[j] = k+1;
                check(p);
                p[i] = p[j] = 0;
            }
        }
    }
    if (sudoku_solve(p, 0, NULL) != -1 || sudoku_solve(p, 3, NULL) != -1) return 1;
    for (int i = 0; i < 81; i++) solved[i] = (i/9*3+i/27+i%9)%9+1;
    check(solved);
    // Exercise every set of absent digits, including the one-digit boundary.
    for (unsigned mask = 1; mask < 512; mask++) {
        for (int i = 0; i < 81; i++)
            p[i] = mask & (1u << (solved[i]-1)) ? 0 : solved[i];
        check(p);
    }
    // 8 and 9 are interchangeable, but 1 has no place in the first row.
    memset(p, 0, sizeof p);
    for (int i = 0; i < 6; i++) p[i] = i+2;
    p[15] = 1;
    check(p);
    memset(p, 1, sizeof p);
    check(p);
    // Duplicate-free contradiction. The last cell of row one needs 9.
    memset(p, 0, sizeof p);
    for (int i = 0; i < 8; i++) p[i] = i+1;
    p[17] = 9;
    check(p);
    for (int a = 1; a < argc; a++) {
        FILE *f = fopen(argv[a], "r");
        if (!f) return 2;
        char line[512];
        while (fgets(line, sizeof line, f)) {
            if (!parse_puzzle(line, p)) return 2;
            check(p);
        }
        if (ferror(f)) return 2;
        fclose(f);
    }
    for (int trial = 0; trial < 3000; trial++) {
        uint8_t digits[10] = {0,1,2,3,4,5,6,7,8,9};
        for (int i = 9; i > 1; i--) {
            int j = 1 + next()%i;
            uint8_t tmp = digits[j];
            digits[j] = digits[i];
            digits[i] = tmp;
        }
        unsigned clues = next()%82;
        for (int i = 0; i < 81; i++) {
            int k = trial & 1 ? i%9*9+i/9 : i;
            p[i] = next()%81 < clues ? digits[solved[k]] : 0;
        }
        if (trial%3 == 0) p[next()%81] = 1+next()%9;
        check(p);
    }
    printf("Passed %u unsatisfiable, %u unique, %u multiple\n", cases[0], cases[1], cases[2]);
    return 0;
}
