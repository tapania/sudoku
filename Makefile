CC ?= gcc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
.PHONY: all bench proof clean
all: solver sudoku
solver: solver.c
	$(CC) $(CFLAGS) $< -o $@
bench: solver
	@mkdir -p results
	@for m in pair path cover affine mrv; do ./solver puzzles.tsv $$m 3 > results/$$m.csv || exit 1; done
proof:
	lean Shtuka.lean
clean:
	rm -f solver sudoku
	rm -rf engine/build

ENGINE = engine/sudoku.c
HEADERS = engine/sudoku.h engine/events.h engine/input.h
PUZZLES ?= discovery/te3.tsv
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
	engine/build/test puzzles.tsv discovery/te3.tsv
	./sudoku puzzles.tsv >/dev/null
	./sudoku --first discovery/te3.tsv >/dev/null
	@printf 'bad\n' | ./sudoku 2>/dev/null; test $$? = 2

sanitize: | engine/build
	$(CC) -std=c17 -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all $(ENGINE) engine/test.c -o engine/build/sanitize
	engine/build/sanitize puzzles.tsv discovery/te3.tsv

engine/build/closure: engine/main.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 -DSUDOKU_CLOSURE $(ENGINE) $< -o $@

engine/build/closure-events: engine/profile.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 -DSUDOKU_CLOSURE -DSUDOKU_EVENTS $(ENGINE) $< -o $@

.PHONY: ablate
ablate: sudoku events engine/build/closure engine/build/closure-events
	engine/build/closure-events "$(PUZZLES)" "$(LIMIT)" 1
	python3 engine/ablate.py ./sudoku engine/build/closure "$(PUZZLES)" "$(LIMIT)"

engine/build/packed-test: engine/packed_test.c $(ENGINE) $(HEADERS) | engine/build
	$(CC) $(CFLAGS) -std=c17 $< -o $@
