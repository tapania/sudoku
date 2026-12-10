PYTHON ?= python3
CC = clang
CXX = clang++
CFLAGS = -O3 -march=native -flto
TDOKU ?= ../headtohead/tdoku-master
SAMPLE ?= ../headtohead/sample
BASE ?= ../headtohead/fast9_direct.c
CPU ?= 2
.PHONY: test proof bench clean
test:
	$(PYTHON) check.py
	$(PYTHON) separator.py
proof:
	lean --trust=0 -DwarningAsError=true -o Chart.olean Chart.lean
	LEAN_PATH="$$PWD" leanchecker --fresh --verbose Chart
chart.o: fast9_chart.c affine9.inc chart9.inc shared9.inc
	$(CC) $(CFLAGS) -c fast9_chart.c -o $@
baseline.o: $(BASE)
	$(CC) $(CFLAGS) -Dfast9=fast9_baseline -Dfast9_old=fast9_old_baseline -c "$<" -o $@
tdoku.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/solver_dpll_triad_simd.cc" -o $@
util.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/util.cc" -o $@
compare: compare.cc chart.o baseline.o tdoku.o util.o
	$(CXX) $(CFLAGS) -fuse-ld=lld -std=c++17 -I"$(TDOKU)/include" $^ -o $@
native_test: native_test.cc chart.o tdoku.o util.o
	$(CXX) $(CFLAGS) -fuse-ld=lld -std=c++17 -I"$(TDOKU)/include" $^ -o $@
bench: compare
	@set -e; printf 'corpus,solver,limit,puzzles,zero,one,two,median_us,min_us,max_us,nodes,checksum\n' > repro.csv; for f in original te3 puzzles6_forum_hardest_1106; do for k in 1 2; do taskset -c "$(CPU)" ./compare "$(SAMPLE)/$$f" 3 $$k | sed "s/^/$$f,/" >> repro.csv; done; done
clean:
	rm -f *.o *.olean compare native_test
