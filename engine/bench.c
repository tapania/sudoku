// Alternate complete in-memory batches against a frozen revision.
// No counters, parsing, I/O or independent checks in the timed loop.
#define _POSIX_C_SOURCE 200809L
#include "sudoku.h"
#include "input.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

int previous_solve(const uint8_t *, int, uint8_t *);
typedef int (*Solve)(const uint8_t *, int, uint8_t *);
typedef uint8_t Grid[81];

static double now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return t.tv_sec + t.tv_nsec * 1e-9;
}

static int order(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static int valid(const Grid p, const Grid g) {
    unsigned used[27] = {0};
    for (int i = 0; i < 81; i++) {
        if (g[i] < 1 || g[i] > 9 || (p[i] && g[i] != p[i])) return 0;
        unsigned d = 1u << g[i];
        int r = i/9, c = 9+i%9, b = 18+i/27*3+i%9/3;
        if ((used[r] | used[c] | used[b]) & d) return 0;
        used[r] |= d;
        used[c] |= d;
        used[b] |= d;
    }
    return 1;
}

static int compare(const char *file) {
    FILE *f = fopen(file, "r");
    if (!f) { perror(file); return 1; }
    Grid *p = NULL;
    size_t n = 0, cap = 0;
    char line[512];
    Solve solve[] = {previous_solve, sudoku_solve};
    while (fgets(line, sizeof line, f)) {
        if (n == cap) {
            cap = cap ? cap*2 : 256;
            p = realloc(p, cap * sizeof *p);
            if (!p) abort();
        }
        if (!parse_puzzle(line, p[n])) {
            fprintf(stderr, "Invalid puzzle at %s line %zu\n", file, n+1);
            return 2;
        }
        int expected = -1;
        for (int k = 2; k >= 1; k--) {
            for (int e = 0; e < 2; e++) {
                uint8_t out[162];
                int found = solve[e](p[n], k, out);
                if (expected < 0) expected = found;
                if (found < 0 || found > k || found != (expected < k ? expected : k) ||
                    (found && !valid(p[n], out)) ||
                    (found == 2 && (!valid(p[n], out+81) || !memcmp(out, out+81, 81)))) {
                    fprintf(stderr, "Mismatch at %s line %zu, K%d engine %d\n", file, n+1, k, e);
                    return 1;
                }
            }
        }
        n++;
    }
    if (ferror(f) || !n) return 2;
    fclose(f);
#ifndef ROUNDS
#define ROUNDS 9
#endif
    size_t reps = (2048+n-1)/n;
    for (int k = 1; k <= 2; k++) {
        double times[2][ROUNDS];
        unsigned long long sum = 0;
        for (int round = -1; round < ROUNDS; round++) {
            for (int j = 0; j < 2; j++) {
                int e = j ^ ((round+1)&1);
                uint8_t out[162];
                double start = now();
                for (size_t r = 0; r < reps; r++)
                    for (size_t i = 0; i < n; i++) {
                        int count = solve[e](p[i], k, k == 1 ? out : NULL);
                        sum += count + (k == 1 && count ? out[80] : 0);
                    }
                double elapsed = now() - start;
                if (round >= 0) times[e][round] = elapsed * 1e6 / (n*reps);
            }
        }
        for (int e = 0; e < 2; e++) qsort(times[e], ROUNDS, sizeof(double), order);
        double prev = times[0][ROUNDS/2], cur = times[1][ROUNDS/2];
        printf("%s K%d %zu grids: %.3f -> %.3f us/grid  %.3fx  range %.3f-%.3f  checksum %llu\n",
               file, k, n, prev, cur, prev/cur, times[1][0], times[1][ROUNDS-1], sum);
    }
    free(p);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) return 2;
    for (int a = 1; a < argc; a++) {
        int status = compare(argv[a]);
        if (status) return status;
    }
    return 0;
}
