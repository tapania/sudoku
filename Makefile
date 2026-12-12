CC ?= gcc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
.PHONY: all clean
all: sudoku
clean:
	rm -f sudoku
	rm -rf engine/build

ENGINE = engine/sudoku.c
HEADERS = engine/sudoku.h engine/avx512.h engine/initial_neon.h engine/events.h engine/input.h
PUZZLES ?= data/te3.tsv
LIMIT ?= 2
SECONDS_TO_SAMPLE ?= 5

sudoku: engine/main.c $(ENGINE) $(HEADERS)
	$(CC) $(CFLAGS) -std=c17 $(ENGINE) $< -o $@

engine/build:
	mkdir -p $@

engine/build/events: engine/profile.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 -DSUDOKU_EVENTS $(ENGINE) $< -o $@

engine/build/sample: engine/profile.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 -g $(ENGINE) $< -o $@

.PHONY: profile events
events: engine/build/events
	$< "$(PUZZLES)" "$(LIMIT)" 1

profile: events engine/build/sample
	python3 engine/report.py engine/build/sample "$(PUZZLES)" "$(LIMIT)" "$(SECONDS_TO_SAMPLE)"

.PHONY: test sanitize
engine/build/test: engine/test.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 $(ENGINE) $< -o $@

test: sudoku engine/build/test engine/build/packed-test
	engine/build/packed-test
	engine/build/test data/puzzles.tsv data/te3.tsv data/edges.tsv
	./sudoku data/puzzles.tsv >/dev/null
	./sudoku --first data/te3.tsv >/dev/null
	@printf 'bad\n' | ./sudoku 2>/dev/null; test $$? = 2

# Keep the native SIMD path under test. GCC 15 at -O1 can emit aligned
# AVX-512 stores to misaligned ASan fake-stack slots on x86-64.
SANFLAGS = $(CFLAGS) -std=c17 -Og -g -DSUDOKU_SANITIZE -fsanitize=address,undefined -fno-sanitize-recover=all
sanitize: | engine/build
	$(CC) $(SANFLAGS) $(ENGINE) engine/test.c -o engine/build/sanitize
	engine/build/sanitize data/puzzles.tsv data/te3.tsv data/edges.tsv
	$(CC) $(SANFLAGS) engine/packed_test.c -o engine/build/sanitize-packed
	engine/build/sanitize-packed

engine/build/scalar: engine/main.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 -DSUDOKU_SCALAR $(ENGINE) $< -o $@

engine/build/scalar-events: engine/profile.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 -DSUDOKU_SCALAR -DSUDOKU_EVENTS $(ENGINE) $< -o $@

engine/build/closure: engine/main.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 -DSUDOKU_CLOSURE $(ENGINE) $< -o $@

engine/build/closure-events: engine/profile.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 -DSUDOKU_CLOSURE -DSUDOKU_EVENTS $(ENGINE) $< -o $@

.PHONY: ablate
ablate: engine/build/scalar engine/build/scalar-events engine/build/closure engine/build/closure-events
	engine/build/scalar-events "$(PUZZLES)" "$(LIMIT)" 1
	engine/build/closure-events "$(PUZZLES)" "$(LIMIT)" 1
	python3 engine/ablate.py engine/build/scalar engine/build/closure "$(PUZZLES)" "$(LIMIT)"

engine/build/packed-test: engine/packed_test.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 $< -o $@

.PHONY: bench
bench: engine/bench.c $(ENGINE) $(HEADERS) | engine/build
	CC="$(CC)" CFLAGS="$(CFLAGS)" sh engine/previous.sh
	$(CC) $(CFLAGS) -std=c17 $(ENGINE) $< engine/build/previous.o -o engine/build/bench
	engine/build/bench "$(PUZZLES)"
