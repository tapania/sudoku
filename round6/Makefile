CC = clang
CFLAGS = -O3 -march=native -Wall -Wextra
PYTHON ?= python3
.PHONY: test proof clean
staircase_kernel.so: staircase.c
	$(CC) $(CFLAGS) -shared -fPIC $< -o $@
fiber_kernel.so: fiber_kernel.c
	$(CC) $(CFLAGS) -shared -fPIC $< -o $@
../round5/macaulay_kernel.so:
	$(MAKE) -C ../round5 macaulay_kernel.so
test: staircase_kernel.so fiber_kernel.so ../round5/macaulay_kernel.so
	$(PYTHON) staircase.py
	$(PYTHON) slicing.py
	$(PYTHON) quotient.py
	$(PYTHON) native_slice.py
	$(PYTHON) pair_slice.py
	$(PYTHON) components.py
proof:
	lean --trust=0 -DwarningAsError=true -o FiberGlue.olean FiberGlue.lean
	leanchecker --fresh --verbose FiberGlue
clean:
	rm -f staircase_kernel.so fiber_kernel.so FiberGlue.olean
