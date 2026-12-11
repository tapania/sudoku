#!/bin/sh
# Usage from repo root: sh engine/compare.sh path/to/fastdoku path/to/autoresearch-sudoku path/to/sudoku grids...
set -eu
fd=$(cd "$1" && pwd)
rk=$(cd "$2" && pwd)
rs=$(cd "$3" && pwd)
shift 3
build=engine/build
mkdir -p "$build"
export RUSTFLAGS="-C target-cpu=native -C panic=abort -C embed-bitcode=yes"
cargo build --manifest-path "$fd/Cargo.toml" --profile fast --lib >&2
cargo build --manifest-path "$rs/Cargo.toml" --release --features unchecked_indexing --lib >&2
cc -std=c17 -O3 -march=native -c engine/sudoku.c -o "$build/packed.o"
cc -std=c17 -O3 -march=native -DSUDOKU_CLOSURE -Dsudoku_solve=closure_solve -c engine/sudoku.c -o "$build/closure.o"
python3 round8/build_native.py "$build/meta.c"
cc -O3 -march=native -Iround3 -Iround8 -c "$build/meta.c" -o "$build/meta.o"
RK_SOURCE="$rk/src/solver.rs" rustc --edition 2021 -C opt-level=3 -C target-cpu=native -C panic=abort -C lto=fat -C codegen-units=1 \
    --extern fastdoku="$fd/target/fast/libfastdoku.rlib" \
    --extern sudoku="$rs/target/release/libsudoku.rlib" -L "dependency=$rs/target/release/deps" \
    -C link-arg="$build/meta.o" -C link-arg="$build/packed.o" -C link-arg="$build/closure.o" \
    engine/compare.rs -o "$build/compare"
"$build/compare" "$@"
