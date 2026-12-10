CC ?= gcc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
.PHONY: all bench proof clean
all: solver
solver: solver.c
	$(CC) $(CFLAGS) $< -o $@
bench: solver
	@mkdir -p results
	@for m in pair path cover affine mrv; do ./solver puzzles.tsv $$m 3 > results/$$m.csv || exit 1; done
proof:
	lean Shtuka.lean
clean:
	rm -f solver
