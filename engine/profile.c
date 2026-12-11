// Sample optimized code without inserting timers into nanosecond operations.
// Build a second time with SUDOKU_EVENTS for exact operation counts.
#define _GNU_SOURCE
#include "sudoku.h"
#include "input.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef SUDOKU_EVENTS
#include "events.h"
uint64_t events[EVENT_COUNT];
#else
#include <signal.h>
#include <sys/time.h>
#ifdef __APPLE__
#include <sys/ucontext.h>
#else
#include <ucontext.h>
#endif

enum { MAX_SAMPLES = 100000 };
static volatile sig_atomic_t taken;
static volatile sig_atomic_t offsets[MAX_SAMPLES];

static void sample(int sig, siginfo_t *info, void *ctx) {
    (void)sig;
    (void)info;
    ucontext_t *uc = ctx;
#if defined(__APPLE__) && defined(__aarch64__)
    uintptr_t pc = uc->uc_mcontext->__ss.__pc;
#elif defined(__APPLE__) && defined(__x86_64__)
    uintptr_t pc = uc->uc_mcontext->__ss.__rip;
#elif defined(__linux__) && defined(__aarch64__)
    uintptr_t pc = uc->uc_mcontext.pc;
#elif defined(__linux__) && defined(__x86_64__)
    uintptr_t pc = uc->uc_mcontext.gregs[REG_RIP];
#else
#error "PC sampling supports Linux and macOS on x86-64 or AArch64. Use the event build on other targets."
#endif
    intptr_t delta = (intptr_t)pc - (intptr_t)sudoku_solve;
    if (taken < MAX_SAMPLES)
        offsets[taken++] = (delta >= INT32_MIN && delta <= INT32_MAX) ? (int)delta : INT32_MAX;
}
#endif

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    int limit = atoi(argv[2]);
    double seconds = atof(argv[3]);
    if ((limit != 1 && limit != 2) || !(seconds > 0 && seconds <= 60)) return 2;
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 2; }
    uint8_t (*puzzles)[81] = NULL;
    size_t count = 0, capacity = 0;
    char line[512];
    while (fgets(line, sizeof line, f)) {
        if (count == capacity) {
            capacity = capacity ? capacity * 2 : 256;
            puzzles = realloc(puzzles, capacity * sizeof *puzzles);
            if (!puzzles) return 2;
        }
        if (!parse_puzzle(line, puzzles[count])) return 2;
        count++;
    }
    if (!count || ferror(f)) return 2;
    fclose(f);
    unsigned long long checksum = 0;
    size_t runs = 0;
    uint8_t out[162];
#ifndef SUDOKU_EVENTS
    struct sigaction action = {.sa_sigaction = sample, .sa_flags = SA_SIGINFO};
    sigemptyset(&action.sa_mask);
    struct itimerval timer = {{0, 997}, {0, 997}};
    if (sigaction(SIGPROF, &action, NULL) || setitimer(ITIMER_PROF, &timer, NULL)) {
        perror("SIGPROF"); return 1;
    }
    clock_t start = clock();
    do {
#endif
        for (size_t i = 0; i < count; i++) {
            int n = sudoku_solve(puzzles[i], limit, out);
            checksum += n + (n ? out[n*81-1] : 0);
        }
        runs += count;
#ifndef SUDOKU_EVENTS
        if (runs % (count * (8192 / count + 1)) == 0 &&
            (clock()-start) >= seconds*CLOCKS_PER_SEC) break;
    } while (taken < MAX_SAMPLES);
    timer = (struct itimerval){0};
    setitimer(ITIMER_PROF, &timer, NULL);
    for (int i = 0; i < taken; i++) printf("%d\n", offsets[i]);
    if (!taken) { fprintf(stderr, "No PC samples received\n"); return 1; }
#else
#define SHOW(name) printf("%-20s %12llu %12.2f\n", #name, (unsigned long long)events[name], (double)events[name]/count);
    printf("%-20s %12s %12s\n", "Operation", "Total", "Per puzzle");
    EVENT_LIST(SHOW)
#endif
    fprintf(stderr, "%zu solves, checksum %llu\n", runs, checksum);
    free(puzzles);
}
