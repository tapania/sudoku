CC ?= gcc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
.PHONY: all check clean
all: discover4 mutate fusion_solver
%: %.c
	$(CC) $(CFLAGS) $< -o $@
mutate fusion_solver: fusion.h
mutate: fusion_solver.c
check: all
	./discover4
	./mutate
	python3 quotient.py
clean:
	rm -f discover4 mutate fusion_solver
