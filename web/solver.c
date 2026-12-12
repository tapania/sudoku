// Freestanding browser build. Only this translation unit enables snapshots.
#include <stdint.h>
enum { NODE, VISIT, PROJECT, SINGLES, FEEDBACK, SPLIT, RETRY, FAILED, SOLVED };
static int recording;
extern void frame(int event, const void *state, int index, unsigned a, unsigned b, unsigned c);
#define SUDOKU_TRACE(event, state, index, a, b, c) \
    do { if (recording) frame(event, state, index, a, b, c); } while (0)
#include "../engine/sudoku.c"

_Static_assert(sizeof(State) == 160 && __builtin_offsetof(State, box) == 48 &&
               sizeof(Box) == 12, "update the browser's state decoder");

static uint8_t input[81], output[162];

uint8_t *puzzle(void) { return input; }
uint8_t *solutions(void) { return output; }

int run(int limit, int trace) {
    recording = trace;
    return sudoku_solve(input, limit, output);
}
