"""Compare scalar one-pass and local-closure builds, including parsing and output."""
import pathlib
import statistics
import subprocess
import sys
import time

normal, closure, path, limit = sys.argv[1:]
if limit not in ("1", "2"):
    sys.exit("LIMIT must be 1 or 2")
grids = pathlib.Path(path).read_bytes().splitlines()
if not grids:
    sys.exit("Empty corpus")
payload = (b"\n".join(grids) + b"\n") * max(1, (4096 + len(grids)-1)//len(grids))
size = payload.count(b"\n")
times = [[], []]
reference = None
for rep in range(10):
    for index in (rep % 2, 1 - rep % 2):
        command = [[normal, closure][index]]
        if limit == "1":
            command.append("--first")
        start = time.perf_counter_ns()
        output = subprocess.check_output(command, input=payload)
        elapsed = time.perf_counter_ns() - start
        # Branch order can change witnesses on a multi-solution puzzle.
        statuses = [line.partition(b"\t")[0] for line in output.splitlines()]
        if reference is None:
            reference = statuses
        if reference != statuses or len(statuses) != size:
            sys.exit("Output status mismatch")
        if rep:
            times[index].append(elapsed/size/1000)
print(f"CLI wall time in us/grid, {size} grids per run, nine alternating pairs")
for label, samples in zip(("Packed", "Closure"), times):
    print(f"{label:8} {statistics.median(samples):8.3f} median, range {min(samples):.3f} to {max(samples):.3f}")
