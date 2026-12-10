CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
DISC ?= ../discovery
.PHONY: all test proof clean
all: balanced prepare
balanced: balanced.c $(DISC)/fusion_solver.c $(DISC)/fusion.h
	$(CC) $(CFLAGS) -I$(DISC) balanced.c -lm -o $@
prepare: prepare.c $(DISC)/fusion_solver.c $(DISC)/fusion.h
	$(CC) $(CFLAGS) -I$(DISC) prepare.c -o $@
test: all
	python3 generalized.py
	python3 signed.py
	python3 bound.py > /tmp/shtuka-bound.csv
	diff bound.csv /tmp/shtuka-bound.csv
	./balanced ../puzzles.tsv rank > /tmp/shtuka-balanced-original.csv
	./balanced ../discovery/te3.tsv rank > /tmp/shtuka-balanced-te3.csv
	python3 check.py /tmp/shtuka-balanced-original.csv /tmp/shtuka-balanced-te3.csv
	$(CC) -O1 -g -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra -Werror -I$(DISC) balanced.c -lm -o /tmp/shtuka-balanced-ubsan
	/tmp/shtuka-balanced-ubsan edges_signed.tsv complete rank
	python3 signed.py edges_signed.tsv count signed 0
	python3 signed.py two_hard.tsv count signed 0
proof:
	lean -DwarningAsError=true Incidence.lean
clean:
	rm -f balanced prepare
