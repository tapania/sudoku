#ifndef SUDOKU_EVENTS_H
#define SUDOKU_EVENTS_H
#define EVENT_LIST(X) X(PUZZLES) X(NODES) X(SWEEPS) X(VISITS) X(UNCHANGED) X(LOCAL_PASSES) \
                      X(CONTRADICTIONS) X(BAND_UPDATES) X(BRANCHES) X(SECOND_CHILDREN) \
                      X(SYMMETRY) X(SOLUTIONS) X(ONE_CHANGED) X(TWO_CHANGED) X(THREE_CHANGED)
#ifdef SUDOKU_EVENTS
#define ENUMERATE(name) name,
enum { EVENT_LIST(ENUMERATE) EVENT_COUNT };
extern uint64_t events[EVENT_COUNT];
#define COUNT(event) (++events[event])
// Only completed groups with at least one changed box contribute.
static inline void record_group(unsigned changed) {
    if (changed == 1) COUNT(ONE_CHANGED);
    if (changed == 2) COUNT(TWO_CHANGED);
    if (changed == 3) COUNT(THREE_CHANGED);
}
#else
#define COUNT(event) ((void)0)
#endif
#endif
