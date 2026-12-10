CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
NATIVE := ../native_frontier/native_box.c
ifeq ($(wildcard $(NATIVE)),)
NATIVE := ../shtuka_next/native_box.c
endif
SAMPLER := ../sampler
ifeq ($(wildcard $(SAMPLER)/edges.tsv),)
SAMPLER := ../shtuka_sampler
endif
PUZZLES := ../puzzles.tsv
ifeq ($(wildcard $(PUZZLES)),)
PUZZLES := ../shtuka_native/puzzles.tsv
endif
TE3 := ../discovery/te3.tsv
ifeq ($(wildcard $(TE3)),)
TE3 := ../shtuka_discovery/te3.tsv
endif
.PHONY: all test bench proof clean
all: layers
layers: layers.c closure.inc $(NATIVE)
	$(CC) $(CFLAGS) -I $(dir $(NATIVE)) layers.c -lm -o $@
bench: layers
	./layers $(PUZZLES) 2 > original.csv
	./layers $(TE3) 2 > te3.csv
	./layers $(PUZZLES) 2 cycle > cycle_original.csv
	./layers $(TE3) 2 cycle > cycle_te3.csv
	./layers $(SAMPLER)/edges.tsv 5 > edges.csv
	./layers $(SAMPLER)/many.tsv 64 > many.csv
	./layers blank.tsv 2 > blank.csv
	./layers $(PUZZLES) 2 local > local_original.csv
	./layers $(TE3) 2 local > local_te3.csv
	./layers $(PUZZLES) 2 pair > pair_original.csv
	./layers $(TE3) 2 pair > pair_te3.csv
test: layers
	python3 check_layers.py
	python3 linear_oracle.py
	python3 extensions.py
	$(CC) -O1 -g -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra -Werror -I $(dir $(NATIVE)) layers.c -lm -o layers_ubsan
	./layers_ubsan $(PUZZLES) 2 >/dev/null
	./layers_ubsan $(SAMPLER)/edges.tsv 5 pair >/dev/null
	./layers_ubsan $(SAMPLER)/many.tsv 64 local >/dev/null
proof:
	lean --trust=0 -DwarningAsError=true -o Layers.olean Layers.lean
	LEAN_PATH="$$PWD" leanchecker --fresh --verbose Layers
clean:
	rm -f layers layers_ubsan *.olean
