CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra -Werror -Wno-misleading-indentation
TDOKU_DIR ?= ../../tdoku
.PHONY: all test bench sanitize clean tdoku
all: cover kudoku_ref test_cover
cover: cover.c fast9.c
	$(CC) $(CFLAGS) $< -lgmp -o $@
kudoku_ref: kudoku_ref.c
	$(CC) $(CFLAGS) $< -o $@
test_cover: test_cover.c cover.c fast9.c
	$(CC) $(CFLAGS) $< -lgmp -o $@
test: all
	./test_cover
	python3 check_native.py ./cover
bench: all
	python3 bench.py ..
sanitize:
	$(CC) -O1 -g -march=native -fsanitize=undefined -fno-sanitize-recover=all -Wno-misleading-indentation cover.c -lgmp -o cover_ubsan
	$(CC) -O1 -g -march=native -fsanitize=undefined -fno-sanitize-recover=all -Wno-misleading-indentation test_cover.c -lgmp -o test_cover_ubsan
	./test_cover_ubsan
	python3 check_native.py ./cover_ubsan
tdoku: tdoku_bench.c
	$(CC) $(CFLAGS) -I$(TDOKU_DIR)/include $< $(TDOKU_DIR)/build/libtdoku_static.a -lstdc++ -lm -o tdoku_bench
clean:
	rm -f cover kudoku_ref test_cover cover_ubsan test_cover_ubsan dual implicit native_box tdoku_bench
