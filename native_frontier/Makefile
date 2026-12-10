CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
.PHONY: all test bench proof clean
all: native_box pair_phase
native_box: native_box.c
	$(CC) $(CFLAGS) $< -o $@
pair_phase: pair_phase.c native_box.c
	$(CC) $(CFLAGS) $< -o $@
bench: all
	@for m in parity gac gac-triangle gac-cycle gac-cycle-triangle weighted-gac signed-gac phase-gac field-gac; do ./native_box ../puzzles.tsv $$m > original_$$m.csv && ./native_box ../discovery/te3.tsv $$m > te3_$$m.csv || exit 1; done
	./pair_phase ../puzzles.tsv > pair_original.csv
	./pair_phase ../discovery/te3.tsv > pair_te3.csv

test: all
	./native_box --selftest parity
	./native_box --selftest signed
	./native_box --selftest phase
	python3 check_native.py ../frontier/edges.tsv
	python3 check_pair.py ../frontier/edges.tsv
proof:
	lean -DwarningAsError=true NativeTransport.lean
clean:
	rm -f native_box pair_phase native_ubsan pair_ubsan *.olean
