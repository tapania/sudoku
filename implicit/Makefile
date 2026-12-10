CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
LAYERS := ../layers
NATIVE := ../native_frontier
SAMPLER := ../sampler
PUZZLES := ../puzzles.tsv
TE3 := ../discovery/te3.tsv
ifeq ($(wildcard $(LAYERS)/layers.c),)
LAYERS := ../shtuka_layers
NATIVE := ../shtuka_next
SAMPLER := ../shtuka_sampler
PUZZLES := ../shtuka_native/puzzles.tsv
TE3 := ../shtuka_discovery/te3.tsv
endif
.PHONY: all bench test proof clean
all: implicit
implicit: implicit.c $(LAYERS)/layers.c $(LAYERS)/closure.inc $(NATIVE)/native_box.c
	$(CC) $(CFLAGS) -I $(LAYERS) -I $(NATIVE) implicit.c -lm -o $@
bench: implicit
	$(MAKE) -C $(LAYERS) layers
	$(LAYERS)/layers $(PUZZLES) 2 > dense_original.csv
	$(LAYERS)/layers $(TE3) 2 > dense_te3.csv
	@for m in base cycle observable tree compile; do p=$${m}_; if [ $$m = base ]; then p=; fi; ./implicit $(PUZZLES) 2 $$m > $${p}original.csv || exit 1; ./implicit $(TE3) 2 $$m > $${p}te3.csv || exit 1; done
	@for m in base observable tree compile opt; do p=$${m}_; if [ $$m = base ]; then p=; fi; ./implicit $(SAMPLER)/edges.tsv 5 $$m > $${p}edges.csv || exit 1; ./implicit $(SAMPLER)/many.tsv 64 $$m > $${p}many.csv || exit 1; done
	@for m in base observable tree compile; do p=$${m}_; if [ $$m = base ]; then p=; fi; ./implicit $(LAYERS)/blank.tsv 2 $$m > $${p}blank.csv || exit 1; done
test: bench
	python3 check_implicit.py
	python3 matrix_free.py
	python3 compiler.py
	$(CC) -O1 -g -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra -Werror -I $(LAYERS) -I $(NATIVE) implicit.c -lm -o implicit_ubsan
	@for m in base cycle observable tree compile opt; do ./implicit_ubsan $(SAMPLER)/edges.tsv 5 $$m >/dev/null || exit 1; done
	@for m in base observable tree compile; do ./implicit_ubsan $(PUZZLES) 2 $$m >/dev/null || exit 1; done
proof:
	cd $(LAYERS) && lean --trust=0 -DwarningAsError=true -o Layers.olean Layers.lean && LEAN_PATH="$$PWD" leanchecker --fresh Layers
	LEAN_PATH="$(abspath $(LAYERS))" lean --trust=0 -DwarningAsError=true -o Implicit.olean Implicit.lean
	LEAN_PATH="$$PWD:$(abspath $(LAYERS))" leanchecker --fresh --verbose Implicit
clean:
	rm -f implicit implicit_ubsan *.olean
