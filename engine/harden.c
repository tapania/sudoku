// Select for difficulty using only Tdoku, independently of the packed
// solver. Feed this the output of holdout.c. See engine/README.md.
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <tdoku.h>

static uint32_t seed = 0x9fe48c56u;

static unsigned draw(unsigned n) {
    seed ^= seed << 13;
    seed ^= seed >> 17;
    seed ^= seed << 5;
    return seed % n;
}

static int unique(const char *p, size_t *guesses) {
    char out[96];
    return SolveSudoku(p, 2, 0, out, guesses) == 1;
}

int main(void) {
    char p[96] = {0}, solution[96], trial[96];
    for (unsigned i = 0; i < 384; i++) {
        size_t score, guesses;
        do {
            if (!fgets(p, sizeof p, stdin) || strspn(p, ".123456789") != 81 ||
                p[81] != '\n') return 1;
        } while (!unique(p, &score));
        unsigned blanks = 0;
        for (unsigned j = 0; j < 81; j++) blanks += p[j] == '.';
        if (blanks < 3 || blanks > 78 ||
            SolveSudoku(p, 1, 0, solution, &guesses) != 1) return 1;

        // Each swap preserves the same completion and the clue count.
        // Accept ties so the walk can move across plateaus.
        for (unsigned t = 0; t < 4096; t++) {
            memcpy(trial, p, sizeof p);
            unsigned k = 1 + draw(3), j;
            for (unsigned a = 0; a < k; a++) {
                do { j = draw(81); } while (trial[j] != '.');
                trial[j] = solution[j];
            }
            for (unsigned a = 0; a < k; a++) {
                do { j = draw(81); } while (trial[j] == '.' || p[j] == '.');
                trial[j] = '.';
            }
            if (unique(trial, &guesses) && guesses >= score) {
                score = guesses;
                memcpy(p, trial, sizeof p);
            }
        }
        if (fputs(p, stdout) == EOF) return 1;
    }
    return ferror(stdout);
}
