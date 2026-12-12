"""Reproduce the full single-threaded Tdoku comparison from the repository root."""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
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


def build_tdoku(flags):
    for path in ["include/tdoku.h", "src/solver_dpll_triad_simd.cc", "src/bitutil.h",
                 "src/simd_vectors.h", "src/util.cc", "src/util.h"]:
        source(TDOKU, path, BUILD / path)
    simd = []
    if platform.machine().lower() in ("arm64", "aarch64"):
        source(NEON, "sse2neon.h", BUILD / "include/sse2neon.h")
        (BUILD / "include/immintrin.h").write_text('#include "sse2neon.h"\n')
        simd = ["-D__SSSE3__", "-D__SSE4_1__", "-D__SSE4_2__", "-D__SSE2__"]
    cxx = [os.environ.get("CXX", "c++"), "-std=c++17", *flags, "-DNDEBUG", "-Iinclude"]
    cc = [os.environ.get("CC", "cc"), "-std=c17", *flags]
    commands = [
        [*cxx, *simd, "-c", "src/solver_dpll_triad_simd.cc", "-o", "td.o"],
        [*cxx, "-c", "src/util.cc", "-o", "util.o"],
        [*cc, "-DUSE_TDOKU", "-Iinclude", "-c", "../../tdoku_bench.c", "-o", "runner.o"],
        [cxx[0], *flags, "runner.o", "td.o", "util.o", "-o", "tdoku"],
    ]
    for cmd in commands:
        subprocess.run(cmd, cwd=BUILD, check=True)


def build(baseline, native, paired=False):
    BUILD.mkdir(parents=True, exist_ok=True)
    flags = ["-O3", "-march=native"]
    if native or paired:
        flags.append("-flto")
    if not paired:
        build_tdoku(flags)
    compiler = os.environ.get("PACKED_CC", os.environ.get("CC", "cc"))
    for name, path in [("packed", Path("engine/sudoku.c")), ("before", baseline)]:
        if path:
            cc, extra = compiler, []
            if name == "before":
                # The fastest previous binary can require a different ISA
                # or compiler. Leave the other solvers' flags untouched.
                cc = os.environ.get("BASELINE_CC", compiler)
                extra = shlex.split(os.environ.get("BASELINE_CFLAGS", ""))
            subprocess.run([cc, "-std=c17", *flags, *extra, path, "engine/tdoku_bench.c",
                            "-o", BUILD / name], check=True)
    if native:
        subprocess.run(["sh", "engine/native.sh"], check=True, stdout=sys.stderr)


# Rotate the engines between contiguous blocks so clock drift is shared.
# The same record order is preserved within every complete engine pass.
BLOCK = 65536
RUST = ["triad", "auto_fd", "jcz", "rust_sudoku", "rkcr7"]


def measure(engine, limit, puzzle, output):
    cmd = [BUILD / engine, str(limit), puzzle, output]
    row = subprocess.check_output(cmd, text=True).strip().rsplit(",", 7)
    return float(row[3]), output.read_bytes()


def compare(rounds, sets, baseline, native, paired=False):
    engines = ["packed"] if paired else ["packed", "tdoku"]
    if native:
        engines += RUST
    if baseline:
        engines.append("before")
    print("engine,corpus,limit,records,seconds,us_per_grid,zero,one,two,round", flush=True)
    with TemporaryDirectory(dir=BUILD) as tmp:
        puzzle, output = Path(tmp) / "grids", Path(tmp) / "counts"
        for i in sets:
            size = COUNTS[i]
            expected = {}
            for r in range(rounds):
                for k in (1, 2):
                    order = [e for e in engines if k == 1 or e != "rkcr7"]
                    seconds = dict.fromkeys(order, 0.0)
                    # Two engines already exchange places on every round
                    # via offset below. Reversing as well cancels that swap.
                    if (k + (r if len(order) > 2 else 0)) % 2:
                        order.reverse()
                    with (DATA / f"p{i}").open("rb") as source:
                        for start in range(0, size, BLOCK):
                            n = min(size - start, BLOCK)
                            puzzle.write_bytes(source.read(82*n))
                            offset = (start // BLOCK + r) % len(order)
                            for engine in order[offset:] + order[:offset]:
                                elapsed, counts = measure(engine, k, puzzle, output)
                                key = (k, start)
                                if len(counts) != n or counts != expected.setdefault(key, counts):
                                    raise ValueError(f"Mismatch on p{i} limit {k}, {engine}, block {start}")
                                seconds[engine] += elapsed
                            if k == 2 and expected[1, start] != counts.replace(b"\x02", b"\x01"):
                                raise ValueError(f"Inconsistent limits on p{i}, block {start}")
                            if size > BLOCK:
                                print(f"p{i} round {r+1} limit {k} checked {start+n}/{size}",
                                      file=sys.stderr, flush=True)
                    counts = b"".join(expected[k, j] for j in range(0, size, BLOCK))
                    tally = ",".join(str(counts.count(c)) for c in range(3))
                    for engine, elapsed in seconds.items():
                        print(f"{engine},p{i},{k},{size},{elapsed:.9f},{elapsed*1e6/size:.6f},"
                              f"{tally},{r+1}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true", help="only download and extract puzzles")
    parser.add_argument("--native", action="store_true", help="add pinned native Rust solvers and enable LTO")
    parser.add_argument("--rounds", default=1, type=int)
    parser.add_argument("--sets", type=int, nargs="+", choices=range(9), default=range(9))
    parser.add_argument("--baseline", type=Path,
                        help="previous sudoku.c with its headers nearby (optional BASELINE_CC and BASELINE_CFLAGS)")
    parser.add_argument("--paired", action="store_true",
                        help="benchmark just the C solver and --baseline, both with native LTO")
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("rounds must be positive")
    if args.paired and (args.native or not args.baseline):
        parser.error("--paired requires --baseline and excludes --native")
    prepare()
    if not args.prepare:
        build(args.baseline, args.native, args.paired)
        compare(args.rounds, args.sets, args.baseline, args.native, args.paired)
