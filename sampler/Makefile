CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
NATIVE := ../native_frontier/native_box.c
ifeq ($(wildcard $(NATIVE)),)
NATIVE := ../shtuka_next/native_box.c
endif
.PHONY: all test bench proof clean
all: sample tree_sampler
sample: sample.c $(NATIVE)
	$(CC) $(CFLAGS) $< -lgmp -o $@
tree_sampler: tree_sampler.c sample.c $(NATIVE)
	$(CC) $(CFLAGS) -Wno-unused-function -Wno-unused-variable $< -lgmp -o $@
test: all
	python3 check_sampler.py
	python3 cube.py
	$(CC) -O1 -g -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra -Werror sample.c -lgmp -o sample_ubsan
	./sample_ubsan edges.tsv 2 8 >/dev/null
	./sample_ubsan many.tsv 2 4 >/dev/null
	$(CC) -O1 -g -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra -Werror -Wno-unused-function -Wno-unused-variable tree_sampler.c -lgmp -o tree_ubsan
	./tree_ubsan many.tsv 5 100 >/dev/null
bench: all
	./sample ../puzzles.tsv 1 1 > original.csv
	./sample ../discovery/te3.tsv 1 1 > te3.csv
	./sample edges.tsv 200 1 > edge_samples.csv
	./sample edges.tsv 200 8 > edge_samples8.csv
	./sample many.tsv 20 4 > many_samples.csv
	./tree_sampler ../puzzles.tsv 0 1 > tree_original.csv
	./tree_sampler ../discovery/te3.tsv 0 1 > tree_te3.csv
	./tree_sampler many.tsv 200 100 > tree_many.csv
proof:
	lean --trust=0 -DwarningAsError=true -o OracleGeometry.olean OracleGeometry.lean
	LEAN_PATH="$$PWD$${LEAN_PATH:+:$$LEAN_PATH}" leanchecker --fresh --verbose OracleGeometry
clean:
	rm -f sample tree_sampler sample_ubsan tree_ubsan *.olean
