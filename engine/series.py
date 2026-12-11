"""Time already-built streaming runners on complete sets, comparing every count."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from tdoku import BUILD, DATA, COUNTS

ENGINES = ["packed", "triad", "rust_sudoku", "auto_fd", "rkcr7", "jcz", "tdoku"]


def measure(directory, name, puzzle, limit):
    output = Path(directory) / name
    row = subprocess.check_output([BUILD / name, str(limit), puzzle, output], text=True)
    return row.strip().split(",", 2)[2], output.read_bytes()


def series(args):
    print("engine,corpus,limit,records,seconds,us_per_grid,zero,one,two,round", flush=True)
    with TemporaryDirectory() as tmp, ThreadPoolExecutor(args.jobs) as pool:
        for i in args.sets:
            puzzle = DATA / f"p{i}"
            expected = {}
            for r in range(args.rounds):
                for k in (1, 2):
                    order = [e for e in args.engines if k == 1 or e != "rkcr7"]
                    if (r+k) % 2:
                        order.reverse()
                    pending = [(e, pool.submit(measure, tmp, e, puzzle, k)) for e in order]
                    for e, future in pending:
                        row, counts = future.result()
                        if len(counts) != COUNTS[i] or counts != expected.setdefault(k, counts):
                            raise ValueError(f"Count mismatch for {puzzle}, limit {k}, {e}")
                        print(f"{e},p{i},{row},{r+1}", flush=True)
                if expected[1] != expected[2].replace(b"\x02", b"\x01"):
                    raise ValueError(f"Inconsistent limits for {puzzle}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds", default=3, type=int)
    parser.add_argument("--jobs", default=1, type=int, help="concurrent single-thread engines")
    parser.add_argument("--sets", type=int, nargs="+", choices=range(9), default=range(9))
    parser.add_argument("--engines", nargs="+", choices=ENGINES+["before"], default=ENGINES)
    args = parser.parse_args()
    if args.rounds < 1 or len(set(args.engines)) != len(args.engines) or len(args.engines) < 2:
        parser.error("use positive rounds and at least two distinct engines")
    series(args)
