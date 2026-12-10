CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
.PHONY: bench test proof clean
native: native.c ../native_frontier/native_box.c
	$(CC) $(CFLAGS) native.c -lm -o native
bench: native
	for m in 0 1 2 3 4 5 6; do ./native ../puzzles.tsv 2 $$m > original_$$m.csv; ./native ../discovery/te3.tsv 2 $$m > te3_$$m.csv; ./native ../sampler/edges.tsv 5 $$m > edges_$$m.csv; ./native ../sampler/many.tsv 64 $$m > many_$$m.csv; done
test: bench
	python3 dual.py
	python3 compiler.py
	python3 powers.py
	python3 upper.py
	python3 check_native.py
proof:
	@set -e; d=$$(mktemp -d); trap 'rm -rf "$$d"' EXIT; cp ../layers/Layers.lean Dual.lean "$$d"; cd "$$d"; lean --trust=0 -DwarningAsError=true -o Layers.olean Layers.lean; LEAN_PATH="$$PWD" lean --trust=0 -DwarningAsError=true -o Dual.olean Dual.lean; LEAN_PATH="$$PWD" leanchecker --fresh --verbose Dual
clean:
	rm -f native native_ubsan *.olean
