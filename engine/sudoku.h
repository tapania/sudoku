#ifndef SUDOKU_H
#define SUDOKU_H

#include <stdint.h>

// 81 row-major bytes, 0 for blank. Return min(number of solutions, limit).
// limit must be 1 or 2. Invalid digits or limits return -1. If non-null,
// out must have room for 81 * limit bytes, one grid per solution found.
int sudoku_solve(const uint8_t puzzle[81], int limit, uint8_t *out);

#endif
