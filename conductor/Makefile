CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
conductor: conductor.c ../discovery/fusion_solver.c ../discovery/fusion.h
	$(CC) $(CFLAGS) -I../discovery conductor.c -o conductor
.PHONY: test clean
test: conductor
	./conductor ../discovery/te3.tsv
	python3 conductor.py
clean:
	rm -f conductor

jets: jets.c ../discovery/fusion_solver.c ../discovery/fusion.h
	$(CC) $(CFLAGS) -I../discovery jets.c -o jets
