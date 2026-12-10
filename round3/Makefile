CC = clang
CXX = clang++
CFLAGS = -O3 -march=native
TDOKU ?= ../headtohead/tdoku-master
BASE ?= ../headtohead/fast9_direct.c
PREV ?= ../native_round/fast9_fiber.c
DEPS = affine9.inc chart9.inc shared9.inc overlap9.inc unary9.inc template9.inc digit9.inc bucket9.inc plane9.inc
.PHONY: clean
native.o: fast9_fiber.c $(DEPS)
	$(CC) $(CFLAGS) -c $< -o $@
old.o: $(PREV)
	$(CC) $(CFLAGS) -Dfast9=previous9 -Dfast9_old=previous9_old -Djoint9_stats=previous9_stats -c $< -o $@
baseline.o: $(BASE)
	$(CC) $(CFLAGS) -Dfast9=fast9_baseline -Dfast9_old=fast9_old_baseline -c $< -o $@
tdoku.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/solver_dpll_triad_simd.cc" -o $@
util.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/util.cc" -o $@
compare: compare.cc native.o old.o baseline.o tdoku.o util.o
	$(CXX) $(CFLAGS) -std=c++17 -I"$(TDOKU)/include" $^ -o $@
native_test: native_test.cc native.o tdoku.o util.o
	$(CXX) $(CFLAGS) -std=c++17 -I"$(TDOKU)/include" $^ -o $@
clean:
	rm -f *.o *.olean compare native_test native_san
