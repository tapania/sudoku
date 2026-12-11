"""Resolve sampled PCs, assigning shared inlined helpers to their callers."""
import collections
import pathlib
import re
import subprocess
import sys

binary, puzzles, limit, seconds = sys.argv[1:]
source = pathlib.Path(__file__).with_name("sudoku.c")
steps = {}
current = None
for i, line in enumerate(source.read_text().splitlines(), 1):
    if "// @step " in line:
        current = line.split("// @step ")[1]
    steps[i] = current

def read(*args):
    return subprocess.check_output(args, text=True)

symbols = read("nm", "-n", binary)
base = int(re.search(r"^([0-9a-fA-F]+) . _?sudoku_solve$", symbols, re.M)[1], 16)
samples = collections.Counter(map(int, read(binary, puzzles, limit, seconds).split()))
addresses = [hex(base + offset) for offset in samples]
if sys.platform == "darwin":
    frames = read("atos", "-i", "-d", "|", "-o", binary, *addresses).split("|")[:-1]
else:
    output = read("addr2line", "-ai", "-e", binary, *addresses)
    frames = re.split(r"^0x[0-9a-fA-F]+\s*$", output, flags=re.M)[1:]
if len(frames) != len(addresses):
    sys.exit("Symbolization failed. Rebuild with debug information.")
totals = collections.Counter()
lines = collections.Counter()
for stack, hits in zip(frames, samples.values()):
    for match in re.finditer(r"\bsudoku\.c:(\d+)", stack):
        line = int(match[1])
        if steps.get(line):
            totals[steps[line]] += hits
            lines[line] += hits
            break
    else:
        totals["Unattributed or driver"] += hits
n = sum(totals.values())
print(f"\nCPU samples ({n} total, limit {limit})")
for name, hits in totals.most_common():
    print(f"{name:25} {hits:6d} {100*hits/n:6.2f}%")
print("\nHottest attributed source lines")
code = source.read_text().splitlines()
for line, hits in lines.most_common(10):
    print(f"{100*hits/n:5.1f}%  {source.name}:{line:<4} {code[line-1].strip()}")
