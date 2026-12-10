CC = clang
CFLAGS = -O3 -march=native -Wall -Wextra
PYTHON ?= python3
.PHONY: test proof clean
macaulay_kernel.so: macaulay_kernel.c
	$(CC) $(CFLAGS) -shared -fPIC $< -o $@
test: macaulay_kernel.so
	$(PYTHON) implicit.py
	$(PYTHON) hullsearch.py
	$(PYTHON) moments.py
	$(PYTHON) macaulay.py
	$(PYTHON) fiber_poly.py
	$(PYTHON) sparse_chart.py
	$(PYTHON) satpoly.py
	$(PYTHON) native_poly.py
proof:
	lean --trust=0 -DwarningAsError=true -o Polynomial.olean Polynomial.lean
	leanchecker --fresh --verbose Polynomial
clean:
	rm -f macaulay_kernel.so Polynomial.olean
