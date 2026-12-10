CC = clang
CFLAGS = -O3 -march=native -Wall -Wextra
PYTHON ?= python3
.PHONY: test proof san clean
all: gauss64.so
gauss64.so: gauss64.c
	$(CC) $(CFLAGS) -shared -fPIC $< -o $@
../round5/macaulay_kernel.so:
	$(MAKE) -C ../round5 macaulay_kernel.so
../round6/fiber_kernel.so:
	$(MAKE) -C ../round6 fiber_kernel.so
../round6/staircase_kernel.so:
	$(MAKE) -C ../round6 staircase_kernel.so
test: gauss64.so ../round5/macaulay_kernel.so ../round6/fiber_kernel.so ../round6/staircase_kernel.so
	$(PYTHON) theta.py
	$(PYTHON) separator.py
	$(PYTHON) rectangles.py
	$(PYTHON) colon.py
	$(PYTHON) rect_glue.py
	$(PYTHON) arithmetic.py
	$(PYTHON) native_gauss.py
	$(PYTHON) gauss3.py
	$(PYTHON) crossing_bridge.py
	$(PYTHON) certificate.py hidden64_certificate.json
proof:
	lean --trust=0 -DwarningAsError=true -o Theta.olean Theta.lean
	leanchecker --fresh --verbose Theta
san:
	$(CC) -O1 -g -fsanitize=address,undefined gauss64.c gauss_test.c -o gauss_san
	./gauss_san
clean:
	rm -f gauss64.so gauss_san Theta.olean
