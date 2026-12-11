#ifndef SUDOKU_EVENTS_H
#define SUDOKU_EVENTS_H
#define EVENT_LIST(X) X(PUZZLES) X(NODES) X(SWEEPS) X(VISITS) X(UNCHANGED) X(LOCAL_PASSES) \
                      X(CONTRADICTIONS) X(BAND_UPDATES) X(BRANCHES) X(SECOND_CHILDREN) \
                      X(SYMMETRY) X(SOLUTIONS)
#ifdef SUDOKU_EVENTS
#define ENUMERATE(name) name,
enum { EVENT_LIST(ENUMERATE) EVENT_COUNT };
extern uint64_t events[EVENT_COUNT];
#define COUNT(event) (++events[event])
#else
#define COUNT(event) ((void)0)
#endif
#endif
