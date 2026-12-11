"""Prepare the public comparison files in engine/build/data from local checkouts."""
import hashlib
import itertools
from pathlib import Path
import random
import sys

if len(sys.argv) not in (5, 6):
    sys.exit("usage: python3 engine/corpora.py RALLI TOUNAISHOUTA DIMITRI PLB [CLASSIF]")

ralli, tounaishouta, dimitri, plb = map(Path, sys.argv[1:5])
out = Path("engine/build/data")
out.mkdir(parents=True, exist_ok=True)

def read(path):
    return [s.split()[0] for s in path.read_text().splitlines()]

magic = read(ralli / "data/top1465.txt")
groups = {
    "confirm": magic[400:],
    "17": read(tounaishouta / "sudoku17.1000.txt"),
    "top95": read(dimitri / "top95.txt"),
    "plb": read(plb / "sudoku/sudoku.txt"),
    "dev": magic[:400],
    "orig": [s.split("\t")[1] for s in Path("data/puzzles.tsv").read_text().splitlines()],
    "te3": [s.split("\t")[1] for s in Path("data/te3.tsv").read_text().splitlines()],
    "easy": read(dimitri / "easy50.txt"),
}

if len(sys.argv) == 6:
    sample = read(Path(sys.argv[5]) / "mith-158276-TE3/Sample500/puzzles.txt")
    if len(sample) != 500 or sample[::5] != groups["te3"]:
        sys.exit("Unexpected T&E(3) sample or training split")
    extra = [s for i, s in enumerate(sample) if i % 5]
    digest = hashlib.sha256("".join(s+"\n" for s in extra).encode()).hexdigest()
    if digest != "dd5855ec6f98b2fc38669957ef17f06541655eae10ab1da4268096816440a16c":
        sys.exit("Unexpected T&E(3) confirmation grids")
    groups["extra400"] = extra

# Preserve all solutions while disrupting both the digit and position order.
rng = random.Random(203871)
def axis():
    return [3*i+j for i in rng.sample(range(3), 3) for j in rng.sample(range(3), 3)]

def transform(s):
    rows, cols = axis(), axis()
    transpose = rng.randrange(2)
    perm = str.maketrans("123456789", "".join(rng.sample("123456789", 9)))
    return "".join(s[9*c+r if transpose else 9*r+c]
                   for r, c in itertools.product(rows, cols)).translate(perm)

for name in ("confirm", "17", "te3"):
    groups[name + "_iso"] = [transform(s) for s in groups[name]]
for name, grids in groups.items():
    if not all(len(s) == 81 and set(s) <= set(".0123456789") for s in grids):
        sys.exit(f"Invalid grid in {name}")
    (out / name).write_text("".join(s+"\n" for s in grids))
