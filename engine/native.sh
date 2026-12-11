#!/bin/sh
# Build the pinned Rust engines with the same streaming runner as tdoku.py.
set -eu
build="$PWD/engine/build"
mkdir -p "$build/native"
checkout() {
    dest="$build/native/${1#*/}"
    if ! test -d "$dest/.git"; then
        git init -q "$dest"
        git -C "$dest" fetch --depth 1 "https://github.com/$1" "$2"
        git -C "$dest" checkout -q FETCH_HEAD
    fi
    test "$(git -C "$dest" rev-parse HEAD)" = "$2" || exit 1
    git -C "$dest" diff --quiet HEAD || exit 1
    echo "$dest"
}
fd=$(checkout rocketbombs/fastdoku 93250e411ae862cded2a21f8ebd397882485458b)
rk=$(checkout Rkcr7/autoresearch-sudoku 6572d08a00a1fb6938b0cc493d22772f8f903fed)
rs=$(checkout Emerentius/sudoku b3f8f46945fe3ac78e49d32162e8ef7ed12a99c6)
cpu=${BENCH_CPU:-native}
export RUSTFLAGS="-C target-cpu=$cpu -C panic=abort -C embed-bitcode=yes"
cargo build --locked --manifest-path "$fd/Cargo.toml" --profile fast --lib
cargo build --locked --manifest-path "$rs/Cargo.toml" --release --features unchecked_indexing --lib
mkdir -p "$build/tdoku"
lib="$build/native/libengines.so"
RK_SOURCE="$rk/src/solver.rs" rustc --edition 2021 --crate-type cdylib -C opt-level=3 \
    -C target-cpu="$cpu" -C panic=abort -C lto=fat -C codegen-units=1 \
    --extern fastdoku="$fd/target/fast/libfastdoku.rlib" \
    --extern sudoku="$rs/target/release/libsudoku.rlib" -L "dependency=$rs/target/release/deps" \
    engine/native.rs -o "$lib"
for engine in triad auto_fd jcz rust_sudoku rkcr7; do
    cc -std=c17 -O3 -march="$cpu" -Dsudoku_solve="$engine" engine/tdoku_bench.c "$lib" -o "$build/tdoku/$engine"
done
