PYTHON ?= python3
CC = clang
CXX = clang++
CFLAGS = -O3 -march=native -flto
TDOKU ?= ../headtohead/tdoku-master
SAMPLE ?= ../headtohead/sample
BASE ?= ../headtohead/fast9_direct.c
CPU ?= 2
.PHONY: test proof bench general clean
test:
	$(PYTHON) check_joint.py
	$(PYTHON) check_solver.py
	$(PYTHON) larger.py
proof:
	@set -e; d=$$(mktemp -d); trap 'rm -rf "$$d"' EXIT; cp Joint.lean "$$d/"; cd "$$d"; lean --trust=0 -DwarningAsError=true -o Joint.olean Joint.lean; LEAN_PATH="$$d" leanchecker --fresh --verbose Joint
general:
	SHTUKA_SAMPLE="$(SAMPLE)" $(PYTHON) check_joint.py --bench
	SHTUKA_SAMPLE="$(SAMPLE)" $(PYTHON) affine_check.py
	SHTUKA_SAMPLE="$(SAMPLE)" $(PYTHON) check_quadratic.py
	SHTUKA_SAMPLE="$(SAMPLE)" $(PYTHON) check_conditional.py
	SHTUKA_SAMPLE="$(SAMPLE)" $(PYTHON) check_solver.py --bench
joint.o: fast9_joint.c affine9.inc
	$(CC) $(CFLAGS) -c fast9_joint.c -o $@
baseline.o: $(BASE)
	$(CC) $(CFLAGS) -Dfast9=fast9_baseline -Dfast9_old=fast9_old_baseline -c "$<" -o $@
tdoku.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/solver_dpll_triad_simd.cc" -o $@
util.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/util.cc" -o $@
compare_final compare_auto compare_affine: %: %.cc joint.o baseline.o tdoku.o util.o
	$(CXX) $(CFLAGS) -fuse-ld=lld -std=c++17 -I"$(TDOKU)/include" $^ -o $@
native_test: native_test.cc joint.o tdoku.o util.o
	$(CXX) $(CFLAGS) -fuse-ld=lld -std=c++17 -I"$(TDOKU)/include" $^ -o $@
bench: compare_final compare_auto compare_affine
	@set -e; for engine in final auto affine; do printf 'corpus,solver,limit,puzzles,zero,one,two,median_us,min_us,max_us,nodes,checksum\n' > "repro_$$engine.csv"; for f in "$(SAMPLE)"/*; do for k in 1 2; do taskset -c "$(CPU)" ./compare_$$engine "$$f" 3 $$k | sed "s/^/$$(basename "$$f"),/" >>"repro_$$engine.csv"; done; done; done
clean:
	rm -f *.o *.olean compare_final compare_auto compare_affine native_test
