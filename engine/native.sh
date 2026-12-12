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
cpu=native
export RUSTFLAGS="-C target-cpu=$cpu -C panic=abort -C embed-bitcode=yes"
# Let Cargo resolve the whole graph. Recent Cargo versions may emit
# dependency metadata separately from rlibs, which breaks direct rustc links.
adapter="$build/native/adapter"
mkdir -p "$adapter" "$build/tdoku"
cat > "$adapter/Cargo.toml" <<TOML
[package]
name = "engines"
version = "0.1.0"
edition = "2021"
[lib]
crate-type = ["cdylib"]
path = "$PWD/engine/native.rs"
[dependencies]
fastdoku = { path = "$fd" }
sudoku = { path = "$rs", features = ["unchecked_indexing"] }
[profile.release]
opt-level = 3
panic = "abort"
lto = "fat"
codegen-units = 1
TOML
cp "$rs/Cargo.lock" "$adapter/Cargo.lock"
RK_SOURCE="$rk/src/solver.rs" cargo build --manifest-path "$adapter/Cargo.toml" --release --lib
lib="$adapter/target/release/libengines"
set --
case $(uname -s) in
    Darwin) lib="$lib.dylib" ;;
    Linux)
        # Some rustc builds give the shared object a SONAME. In that case
        # the loader needs a search path even when linked by absolute path.
        lib="$lib.so"
        set -- '-Wl,-rpath,$ORIGIN/../native/adapter/target/release'
        ;;
    *) lib="$lib.so" ;;
esac
for engine in triad auto_fd jcz rust_sudoku rkcr7; do
    cc -std=c17 -O3 -flto -march="$cpu" -Dsudoku_solve="$engine" engine/tdoku_bench.c "$lib" "$@" -o "$build/tdoku/$engine"
done
