CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror
FROB ?= ../frobenius
DISC ?= ../discovery
complete: complete.c native.h $(DISC)/fusion_solver.c $(DISC)/fusion.h
	$(CC) $(CFLAGS) -I$(DISC) complete.c -o complete
native.h: $(FROB)/native.c
	sed 's/^int main(int argc,char \*\*argv)/int frobenius_main(int argc,char **argv)/' $< > $@
.PHONY: clean
clean:
	rm -f complete native.h
.PHONY: bench
bench: complete
	for mode in frob parity positive moments; do ./complete ../puzzles.tsv $$mode > original_$$mode.csv; ./complete ../discovery/te3.tsv $$mode > te3_$$mode.csv; ./complete edge_cases.tsv $$mode > edges_$$mode.csv; done
