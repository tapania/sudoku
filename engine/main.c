#include "input.h"
#include "sudoku.h"
#include <stdio.h>

int main(int argc, char **argv) {
    int first = argc > 1 && strcmp(argv[1], "--first") == 0;
    const char *path = argc > first + 1 ? argv[first + 1] : "-";
    if (argc > first + 2 || (path[0] == '-' && path[1])) {
        fprintf(stderr, "usage: %s [--first] [file|-]\n", argv[0]);
        return 2;
    }
    FILE *f = strcmp(path, "-") ? fopen(path, "r") : stdin;
    if (!f) { perror(path); return 2; }
    char line[512];
    unsigned long number = 0;
    while (fgets(line, sizeof line, f)) {
        uint8_t p[81], out[162];
        number++;
        if ((!strchr(line, '\n') && !feof(f)) || !parse_puzzle(line, p)) {
            fprintf(stderr, "%s line %lu needs 81 digits or dots\n", path, number);
            return 2;
        }
        int n = sudoku_solve(p, first ? 1 : 2, out);
        fputs(!n ? "UNSAT" : first ? "SOLVED" : n == 1 ? "UNIQUE" : "MULTIPLE", stdout);
        for (int i = 0; i < n * 81; i++) {
            if (i % 81 == 0) putchar('\t');
            putchar('0' + out[i]);
        }
        putchar('\n');
    }
    if (ferror(f) || fflush(stdout) == EOF) return 1;
    return fclose(f) != 0;
}
