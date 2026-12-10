CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
shared: shared.c
	$(CC) $(CFLAGS) $< -o $@
.PHONY: bench test clean
bench: shared
	for mode in tree or and random; do ./shared ../puzzles.tsv $$mode > original_$$mode.csv; ./shared ../discovery/te3.tsv $$mode > te3_$$mode.csv; done
	./shared edges.tsv and > edge_and.csv
test: bench
	python3 check.py
	python3 shared.py
	python3 weighted.py
clean:
	rm -f shared shared_ubsan
