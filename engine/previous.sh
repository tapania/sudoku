#!/bin/sh
# Compile the previous engine as a separate object without touching the checkout.
set -eu
rev=${BASELINE:-a8afed6eb2f3618d35b7fbadead021968dddae84}
dest=engine/build/previous
mkdir -p "$dest"
for file in sudoku.c sudoku.h events.h; do
    git show "$rev:engine/$file" > "$dest/$file"
done
${CC:-cc} ${CFLAGS:--O3 -march=native} -std=c17 -Dsudoku_solve=previous_solve \
    -c "$dest/sudoku.c" -o engine/build/previous.o
