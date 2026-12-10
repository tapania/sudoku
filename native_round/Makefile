CC = clang
CXX = clang++
CFLAGS = -O3 -march=native
TDOKU ?= ../headtohead/tdoku-master
BASE ?= ../headtohead/fast9_direct.c
.PHONY: test clean
test: template_test
	./template_test
template_test: template_test.c fast9_fiber.c affine9.inc template9.inc unary9.inc chart9.inc shared9.inc overlap9.inc
	$(CC) $(CFLAGS) $< -o $@
native.o: fast9_fiber.c affine9.inc template9.inc unary9.inc chart9.inc shared9.inc overlap9.inc
	$(CC) $(CFLAGS) -c $< -o $@
baseline.o: $(BASE)
	$(CC) $(CFLAGS) -Dfast9=fast9_baseline -Dfast9_old=fast9_old_baseline -c "$<" -o $@
tdoku.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/solver_dpll_triad_simd.cc" -o $@
util.o:
	$(CXX) $(CFLAGS) -std=c++17 -DNDEBUG -I"$(TDOKU)/src" -c "$(TDOKU)/src/util.cc" -o $@
compare: compare.cc native.o baseline.o tdoku.o util.o
	$(CXX) $(CFLAGS) -std=c++17 -I"$(TDOKU)/include" $^ -o $@
native_test: native_test.cc native.o tdoku.o util.o
	$(CXX) $(CFLAGS) -std=c++17 -I"$(TDOKU)/include" $^ -o $@
clean:
	rm -f *.o template_test compare native_test
