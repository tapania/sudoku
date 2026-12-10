CC = clang
CXX = clang++
CFLAGS = -O3 -march=native
TDOKU ?= ../headtohead/tdoku-master
SAMPLE ?= ../headtohead/sample
PYTHON ?= python3
.PHONY: test proof clean profile-run train evaluate
# The Round VI kernel is reused unchanged.
../round6/fiber_kernel.so:
	$(MAKE) -C ../round6 fiber_kernel.so
../round6/staircase_kernel.so:
	$(MAKE) -C ../round6 staircase_kernel.so
../round5/macaulay_kernel.so:
	$(MAKE) -C ../round5 macaulay_kernel.so
test: ../round6/fiber_kernel.so ../round6/staircase_kernel.so ../round5/macaulay_kernel.so
	$(PYTHON) meta.py
	$(PYTHON) basis_meta.py
	$(PYTHON) graded.py
	$(PYTHON) weighted.py
	$(PYTHON) learn.py
proof:
	lean --trust=0 -DwarningAsError=true -o Meta.olean Meta.lean
	LEAN_PATH="$$LEAN_PATH:$$PWD" leanchecker --fresh --verbose Meta
generated.c: build_native.py ../round3/fast9_fiber.c
	$(PYTHON) build_native.py
meta.o: generated.c policy.inc
	$(CC) $(CFLAGS) -I../round3 -c generated.c -o $@
previous.o: ../round3/fast9_fiber.c
	$(CC) $(CFLAGS) -Dfast9=previous9 -Dfast9_old=previous9_old -Djoint9_stats=previous9_stats -c $< -o $@
tdoku.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/solver_dpll_triad_simd.cc" -o $@
util.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/util.cc" -o $@
profile: profile.cc meta.o tdoku.o util.o
	$(CXX) $(CFLAGS) -std=c++17 -I"$(TDOKU)/include" $^ -o $@
eval: eval.cc meta.o previous.o tdoku.o util.o
	$(CXX) $(CFLAGS) -std=c++17 -I"$(TDOKU)/include" $^ -o $@
profile-run: profile
	./profile $(foreach f,original te3 puzzles6_forum_hardest_1106 hard11 17clue magictour controls,"$(SAMPLE)/$(f)") > profile.csv
train:
	$(PYTHON) optimize.py "$(SAMPLE)"
evaluate: eval
	$(PYTHON) symmetries.py
	./eval heldout/* > eval5_original.csv
	./eval symhold/* > eval5_sym.csv
clean:
	rm -f *.o *.olean generated.c profile eval
