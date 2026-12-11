"""Median microseconds per puzzle by corpus and task."""
import csv
import statistics
import sys
from collections import defaultdict

rows = defaultdict(lambda: defaultdict(list))
for record in csv.DictReader(sys.stdin):
    task = (record["corpus"], record["k"])
    rows[task][record["engine"]].append(int(record["ns"]) / int(record["grids"]) / 1000)
names = ["Packed", "Closure", "Previous", "Auto", "Triad", "Jcz", "RustSudoku", "Rkcr7"]
print("corpus       K", *(f"{name:>10}" for name in names), "     Packed range")
for (corpus, k), engines in rows.items():
    values = [f"{statistics.median(engines[e]):10.3f}" if e in engines else "         -" for e in names]
    packed = engines["Packed"]
    print(f"{corpus:12} {k}", *values, f" {min(packed):7.3f}-{max(packed):.3f}")
