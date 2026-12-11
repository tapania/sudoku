// One complete pass per invocation. Compare the resulting count files byte for byte.
#define _POSIX_C_SOURCE 200809L
#include "input.h"
#include "sudoku.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#ifdef USE_TDOKU
#include <tdoku.h>
#endif

enum { BATCH = 4096 };
typedef uint8_t Grid[81];
static Grid grid[BATCH], solution[BATCH];
static char ascii[BATCH][96];
static int result[BATCH];

static double now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return t.tv_sec + t.tv_nsec * 1e-9;
}

static int valid(const Grid p, const Grid g) {
    unsigned used[27] = {0};
    for (int i = 0; i < 81; i++) {
        int d = g[i];
#ifdef USE_TDOKU
        d -= '0';
#endif
        if (d < 1 || d > 9 || (p[i] && d != p[i])) return 0;
        unsigned bit = 1u << d;
        int r = i/9, c = 9+i%9, b = 18+i/27*3+i%9/3;
        if ((used[r] | used[c] | used[b]) & bit) return 0;
        used[r] |= bit;
        used[c] |= bit;
        used[b] |= bit;
    }
    return 1;
}

static void solve(int i, int k) {
#ifdef USE_TDOKU
    size_t guesses;
    result[i] = SolveSudoku(ascii[i], k, 0, (char *)solution[i], &guesses);
#else
    result[i] = sudoku_solve(grid[i], k, k == 1 ? solution[i] : NULL);
#endif
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    int k = atoi(argv[1]);
    if (k != 1 && k != 2) return 2;
    FILE *f = fopen(argv[2], "r"), *out = fopen(argv[3], "wb");
    if (!f || !out) { perror("open"); return 2; }
    size_t total = 0, counts[3] = {0};
    double elapsed = 0;
    for (;;) {
        int n = 0;
        char line[512];
        while (n < BATCH && fgets(line, sizeof line, f)) {
            if (!parse_puzzle(line, grid[n])) return 2;
            for (int j = 0; j < 81; j++)
                ascii[n][j] = grid[n][j] ? '0' + grid[n][j] : '.';
            n++;
        }
        if (!n) break;
        if (!total) for (int i = 0; i < 64; i++) solve(i%n, k);
        double start = now();
        for (int i = 0; i < n; i++) solve(i, k);
        elapsed += now() - start;
        for (int i = 0; i < n; i++) {
            int r = result[i];
            if (r < 0 || r > k || (k == 1 && r && !valid(grid[i], solution[i]))) {
                fprintf(stderr, "Invalid result at %s line %zu\n", argv[2], total+i+1);
                return 1;
            }
            counts[r]++;
            if (fputc(r, out) == EOF) return 2;
        }
        total += n;
    }
    if (ferror(f) || !total || fclose(out) || fclose(f)) return 2;
    printf("%s,%s,%d,%zu,%.9f,%.6f,%zu,%zu,%zu\n", argv[0], argv[2], k, total,
           elapsed, elapsed * 1e6 / total, counts[0], counts[1], counts[2]);
    return 0;
}
