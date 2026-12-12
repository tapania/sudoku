#!/bin/sh
# Compile the previous engine as a separate object without touching the checkout.
set -eu
rev=${BASELINE:-fbff0604653a8da4d62e6dcb77667c995d1bdaf2}
dest=engine/build/previous
mkdir -p "$dest"
for file in sudoku.c sudoku.h events.h; do
    git show "$rev:engine/$file" > "$dest/$file"
done
for file in initial_neon.h avx512.h; do
    if git cat-file -e "$rev:engine/$file" 2>/dev/null; then
        git show "$rev:engine/$file" > "$dest/$file"
    fi
done
${CC:-cc} ${CFLAGS:--O3 -march=native} -std=c17 -Dsudoku_solve=previous_solve \
    -c "$dest/sudoku.c" -o engine/build/previous.o
