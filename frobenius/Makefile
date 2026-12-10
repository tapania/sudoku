CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
native: native.c ../discovery/fusion_solver.c ../discovery/fusion.h
	$(CC) $(CFLAGS) -I../discovery native.c -o native
.PHONY: clean
clean:
	rm -f native native_ubsan
