"""Reproduce the full single-threaded Tdoku comparison from the repository root."""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import urllib.request
import zipfile

TDOKU = "t-dillon/tdoku/af426180dc53aef89b82868e7b3fdfcf42165654"
NEON = "DLTcollab/sse2neon/2272251cc3ad9cba8b8c47c4065811cfb396b802"
ARCHIVE = "9be0601c721ac4e702e3fe097576f025fcb99b216aabfe9dbea37cac43e6bc4f"
COUNTS = [100000, 1000000, 49158, 1465, 2135371, 48766, 375, 10000, 500000]
DATA = Path("data/tdoku")
BUILD = Path("engine/build/tdoku")


def download(repo, path, dest):
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(f"https://raw.githubusercontent.com/{repo}/{path}") as r:
            raw = r.read()
        dest.write_bytes(raw)


def prepare():
    archive = DATA / "data.zip"
    download(TDOKU, "data.zip", archive)
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError(f"Unexpected SHA-256 for {archive}")
    with zipfile.ZipFile(archive) as z:
        names = sorted(n for n in z.namelist() if n.startswith("data/puzzles"))
        if len(names) != len(COUNTS):
            raise ValueError(names)
        for i, name in enumerate(names):
            # Preserve file order and repeated records. Top1465 has a blank line.
            raw = z.read(name).replace(b"\r", b"")
            body = re.sub(rb"(?m)^(?:#[^\n]*)?\n", b"", raw).rstrip(b"\n") + b"\n"
            if (len(body) != 82 * COUNTS[i] or body.count(b"\n") != COUNTS[i]
                    or re.search(rb"(?m)^(?![.1-9]{81}$).", body)):
                raise ValueError(name)
            (DATA / f"p{i}").write_bytes(body)


def source(repo, path, target):
    cached = DATA / repo.split("/")[-1] / path
    download(repo, path, cached)
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(cached, target)


def build(baseline):
    for path in ["include/tdoku.h", "src/solver_dpll_triad_simd.cc", "src/bitutil.h",
                 "src/simd_vectors.h", "src/util.cc", "src/util.h"]:
        source(TDOKU, path, BUILD / path)
    flags = ["-O3", "-march=" + os.getenv("BENCH_CPU", "native")]
    if os.getenv("BENCH_LTO") == "1":
        flags.append("-flto")
    simd = []
    if platform.machine().lower() in ("arm64", "aarch64"):
        source(NEON, "sse2neon.h", BUILD / "include/sse2neon.h")
        (BUILD / "include/immintrin.h").write_text('#include "sse2neon.h"\n')
        simd = ["-D__SSSE3__", "-D__SSE4_1__", "-D__SSE4_2__", "-D__SSE2__"]
    cxx = ["c++", "-std=c++17", *flags, "-DNDEBUG", "-Iinclude"]
    cc = ["cc", "-std=c17", *flags]
    commands = [
        [*cxx, *simd, "-c", "src/solver_dpll_triad_simd.cc", "-o", "td.o"],
        [*cxx, "-c", "src/util.cc", "-o", "util.o"],
        [*cc, "-DUSE_TDOKU", "-Iinclude", "-c", "../../tdoku_bench.c", "-o", "runner.o"],
        ["c++", *flags, "runner.o", "td.o", "util.o", "-o", "tdoku"],
        [*cc, "../../sudoku.c", "../../tdoku_bench.c", "-o", "packed"],
    ]
    if baseline:
        commands.append([*cc, baseline.resolve(), "../../tdoku_bench.c", "-o", "before"])
    for cmd in commands:
        subprocess.run(cmd, cwd=BUILD, check=True)


def compare(rounds, sets, baseline):
    print("engine,corpus,limit,records,seconds,us_per_grid,zero,one,two,round", flush=True)
    for i in sets:
        size = COUNTS[i]
        puzzle = DATA / f"p{i}"
        expected = {}
        for r in range(rounds):
            for k in (1, 2):
                order = ["packed", "tdoku"]
                if baseline:
                    order.insert(0, "before")
                if (r + k) % 2:
                    order.reverse()
                for engine in order:
                    output = BUILD / f"{engine}.bin"
                    row = subprocess.check_output([BUILD / engine, str(k), puzzle, output], text=True)
                    counts = output.read_bytes()
                    if len(counts) != size or counts != expected.setdefault(k, counts):
                        raise ValueError(f"Count mismatch for {puzzle}, limit {k}, {engine}")
                    print(f"{engine},p{i}," + row.strip().split(",", 2)[2] + f",{r+1}", flush=True)
        if expected[1] != expected[2].replace(b"\x02", b"\x01"):
            raise ValueError(f"Inconsistent limits for {puzzle}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true", help="only download and extract puzzles")
    parser.add_argument("--build-only", action="store_true", help="use prepared data and build runners only")
    parser.add_argument("--rounds", default=1, type=int)
    parser.add_argument("--sets", type=int, nargs="+", choices=range(9), default=range(9))
    parser.add_argument("--baseline", type=Path, help="previous sudoku.c with its headers nearby")
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("rounds must be positive")
    if not args.build_only:
        prepare()
    if not args.prepare:
        build(args.baseline)
        if not args.build_only:
            compare(args.rounds, args.sets, args.baseline)
