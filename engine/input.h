#ifndef SUDOKU_INPUT_H
#define SUDOKU_INPUT_H
#include <stdint.h>
#include <string.h>

// Accept a plain grid or the repository's name<TAB>grid format.
static inline int parse_puzzle(char *line, uint8_t p[81]) {
    char *tab = strchr(line, '\t');
    char *grid = tab ? tab + 1 : line;
    grid[strcspn(grid, "\r\n")] = 0;
    if (strlen(grid) != 81) return 0;
    for (int i = 0; i < 81; i++) {
        if (grid[i] == '.') p[i] = 0;
        else if (grid[i] >= '0' && grid[i] <= '9') p[i] = grid[i]-'0';
        else return 0;
    }
    return 1;
}
#endif
