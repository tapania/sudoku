"""Render current solver comparisons from the streaming benchmark CSV."""
import csv
from math import isclose, isfinite
from statistics import median
import sys

from tdoku import COUNTS, RUST

DATASETS = ["Kaggle", "Unbiased", "17 clues", "Top1465", "Forum 1905",
            "Forum 1905 11+", "Forum 1106", "Serg", "Generation"]
LABEL = {"packed": "Packed C", "triad": "FD Triad", "auto_fd": "FD Auto",
         "jcz": "FD JCZ", "rust_sudoku": "rust_sudoku", "rkcr7": "RKCR7",
         "tdoku": "Tdoku", "before": "Baseline"}


def load(stream):
    times, totals = {}, {}
    sets, engines, rounds = set(), set(), set()
    for row in csv.DictReader(stream):
        engine = row["engine"]
        name = row["corpus"]
        i = int(name.removeprefix("p"))
        k, r = int(row["limit"]), int(row["round"])
        n = int(row["records"])
        elapsed = float(row["seconds"])
        counts = tuple(int(row[c]) for c in ("zero", "one", "two"))
        key = (i, k, engine, r)
        if (engine not in LABEL or not 0 <= i < len(COUNTS) or n != COUNTS[i]
                or name != f"p{i}" or k not in (1, 2) or r < 1 or key in times
                or (engine == "rkcr7" and k == 2) or min(counts) < 0 or sum(counts) != n
                or counts != totals.setdefault((i, k), counts) or (k == 1 and counts[2])
                or not isfinite(elapsed) or elapsed <= 0
                or not isclose(elapsed*1e6/n, float(row["us_per_grid"]), abs_tol=0.000002)):
            raise ValueError(f"Invalid or inconsistent measurement {row}")
        times[key] = elapsed
        sets.add(i)
        rounds.add(r)
        engines.add(engine)
    required = {"packed", "before"}
    if "tdoku" in engines:
        required = {"packed", "tdoku"}
        if engines.intersection(RUST):
            required.update(RUST)
        if "before" in engines:
            required.add("before")
    if not sets or engines != required or rounds != set(range(1, max(rounds)+1)):
        raise ValueError("Missing sets, engines or rounds")
    for i in sets:
        if totals[i, 1][0] != totals[i, 2][0]:
            raise ValueError(f"Inconsistent feasibility on p{i}")
    medians = {}
    for i in sets:
        for k in (1, 2):
            for e in engines:
                if k == 2 and e == "rkcr7":
                    continue
                medians[i, k, e] = median(times[i, k, e, r] for r in rounds)
    return sorted(sets), [e for e in LABEL if e in engines], medians


def table(title, header, rows):
    print(f"### {title}\n")
    print("| " + " | ".join(header) + " |")
    print("|---|" + "---:|" * (len(header)-1))
    for row in rows:
        print("| " + " | ".join(row) + " |")
    print()


def report(stream):
    sets, engines, times = load(stream)
    n = sum(COUNTS[i] for i in sets)

    def seconds(k, e):
        return sum(times[i, k, e] for i in sets)

    rows = []
    for e in engines:
        first = f"{n/seconds(1, e):,.0f}"
        count = "—" if e == "rkcr7" else f"{n/seconds(2, e):,.0f}"
        rows.append([LABEL[e], first, count])
    table("Throughput in puzzles per second", ["Solver", "First solution", "Count to two"], rows)

    for k, task in [(1, "First solution"), (2, "Count to two")]:
        order = [e for e in engines if k == 1 or e != "rkcr7"]
        rows = []
        for i in sets:
            values = [times[i, k, e] * 1e6 / COUNTS[i] for e in order]
            rows.append([f"p{i} {DATASETS[i]}", f"{COUNTS[i]:,}"] + [f"{v:.3f}" for v in values])
        rows.append(["Weighted", f"{n:,}"] + [f"{seconds(k, e)*1e6/n:.3f}" for e in order])
        table(f"{task} in µs per puzzle", ["Set", "Records"] + [LABEL[e] for e in order], rows)


if __name__ == "__main__":
    report(sys.stdin)
