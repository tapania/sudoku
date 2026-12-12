#!/bin/sh
# Compile the previous engine as a separate object without touching the checkout.
set -eu
rev=${BASELINE:-a9dcfaa2f6533232aaf9bca1651650065c0ff0b0}
dest=engine/build/previous
mkdir -p "$dest"
for file in sudoku.c sudoku.h events.h; do
    git show "$rev:engine/$file" > "$dest/$file"
done
if git cat-file -e "$rev:engine/initial_neon.h" 2>/dev/null; then
    git show "$rev:engine/initial_neon.h" > "$dest/initial_neon.h"
fi
${CC:-cc} ${CFLAGS:--O3 -march=native} -std=c17 -Dsudoku_solve=previous_solve \
    -c "$dest/sudoku.c" -o engine/build/previous.o
