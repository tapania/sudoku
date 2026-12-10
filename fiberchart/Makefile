PYTHON ?= python3
CC = clang
CXX = clang++
CFLAGS = -O3 -march=native
TDOKU ?= ../headtohead/tdoku-master
SAMPLE ?= ../headtohead/sample
BASE ?= ../headtohead/fast9_direct.c
.PHONY: test proof bench clean
test:
	$(PYTHON) check.py
	$(PYTHON) check_increment.py
	$(PYTHON) conditional_demo.py
	$(PYTHON) random_fiber.py
proof:
	lean --trust=0 -DwarningAsError=true -o Fiber.olean Fiber.lean
	LEAN_PATH="$$PWD" leanchecker --fresh --verbose Fiber
fiber.o: fast9_fiber.c affine9.inc chart9.inc shared9.inc overlap9.inc
	$(CC) $(CFLAGS) -c fast9_fiber.c -o $@
baseline.o: $(BASE)
	$(CC) $(CFLAGS) -Dfast9=fast9_baseline -Dfast9_old=fast9_old_baseline -c "$<" -o $@
tdoku.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/solver_dpll_triad_simd.cc" -o $@
util.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/util.cc" -o $@
compare: compare.cc fiber.o baseline.o tdoku.o util.o
	$(CXX) $(CFLAGS) -fuse-ld=lld -std=c++17 -I"$(TDOKU)/include" $^ -o $@
native_test: native_test.cc fiber.o tdoku.o util.o
	$(CXX) $(CFLAGS) -fuse-ld=lld -std=c++17 -I"$(TDOKU)/include" $^ -o $@
bench: compare native_test
	@set -e; printf 'corpus,solver,limit,puzzles,zero,one,two,median_us,min_us,max_us,nodes,checksum\n' > repro.csv; for f in original te3 puzzles6_forum_hardest_1106; do ./native_test "$(SAMPLE)/$$f"; ./compare "$(SAMPLE)/$$f" 3 2 | sed "s/^/$$f,/" >> repro.csv; done
clean:
	rm -f *.o *.olean compare native_test native_ubsan
