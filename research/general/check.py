"""Differential checks against an independent enumeration of all order-4 grids."""
from itertools import permutations, product
from math import isqrt
from pathlib import Path
import random
import subprocess
import sys

from count import count
import lift
import pairs
import row_count
from z3check import SYMBOLS


def valid(grid, model):
    s = isqrt(len(grid))
    n = isqrt(s)
    if len(model) != len(grid) or any(x != '.' and x != y for x, y in zip(grid, model)):
        return False
    rows = [model[i:i+s] for i in range(0, len(grid), s)]
    boxes = [[rows[r+i][c+j] for i in range(n) for j in range(n)]
             for r in range(0, s, n) for c in range(0, s, n)]
    return all(set(unit) == set(SYMBOLS[:s]) for unit in [*rows, *zip(*rows), *boxes])


def cases():
    rng = random.Random(90123)
    models = [''.join(rows) for rows in product(map(''.join, permutations('1234')), repeat=4)
              if valid('.'*16, ''.join(rows))]
    assert len(models) == 288
    # Subset zeta transform. How many solutions disagree only in blank cells?
    counts = [0]*65536
    for m in models:
        counts[sum((a != b) << i for i, (a, b) in enumerate(zip(m, models[0])))] += 1
    for i in range(16):
        for j in range(65536):
            if j & (1 << i):
                counts[j] += counts[j ^ (1 << i)]
    for j, expected in enumerate(counts):
        yield ''.join('.' if j & (1 << i) else v for i, v in enumerate(models[0])), expected
    for _ in range(2000):
        m = rng.choice(models)
        p = ''.join(v if rng.random() < .4 else rng.choice('....1234') for v in m)
        yield p, sum(all(x == '.' or x == y for x, y in zip(p, m)) for m in models)
    for n in range(3, 7):
        s = n*n
        grid = ''.join(SYMBOLS[(n*r+r//n+c) % s] for r in range(s) for c in range(s))
        yield grid, 1
        yield '11'+grid[2:], 0
        # Two symbols a distance n apart induce a single alternating
        # row-column cycle in this band. Either orientation fills the boxes.
        yield ''.join('.' if i < n*s and v in (SYMBOLS[0], SYMBOLS[n]) else v
                      for i, v in enumerate(grid)), 2
        # One such cycle per band, using disjoint column sets.
        yield ''.join('.' if v in (SYMBOLS[0], SYMBOLS[n]) else v for v in grid), 2**n
        # The four corners of an intercalate, within two boxes.
        for a in range(1, s):
            for b in range(1, s):
                if (a<n) == (b<n):
                    continue
                if grid[0]==grid[a*s+b] and grid[a*s]==grid[b]:
                    yield ''.join('.' if i in (0,b,a*s,a*s+b) else v
                                  for i,v in enumerate(grid)), 2
        for _ in range(10):
            # One blank per row, forced by the row.
            holes = {r*s+rng.randrange(s) for r in range(s)}
            yield ''.join('.' if i in holes else v for i,v in enumerate(grid)), 1


def main():
    data = list(cases())
    for grid, expected in data:
        values = [0 if v == '.' else SYMBOLS.index(v)+1 for v in grid]
        for affine in (False, True):
            actual = count(values, affine=affine)
            assert actual == expected, (grid, expected, actual, affine)
        for local in (False, True):
            actual = lift.count(values, local=local)
            assert actual == expected, (grid, expected, actual, 'lift', local)
        for counter in (row_count, pairs):
            actual = counter.count(values)
            assert actual == expected, (grid, expected, actual, counter.__name__)
    print('Exact counts checked:', len(data), flush=True)
    if len(sys.argv) > 2:
        for name in ('edges', 'puzzles', 'te3'):
            file = Path(__file__).resolve().parents[2] / 'data' / (name+'.tsv')
            grids = [line.split()[-1].replace('0', '.') for line in file.read_text().splitlines()]
            out = subprocess.check_output([sys.argv[2], str(file)], text=True)
            labels = {'UNSAT': 0, 'UNIQUE': 1, 'MULTIPLE': 2}
            for grid, line in zip(grids, out.splitlines(), strict=True):
                data.append((grid, labels[line.split()[0]]))
    for mode in range(4):
        out = subprocess.check_output([sys.argv[1], str(mode), '2000'], text=True,
                                      input=''.join(g+'\n' for g, _ in data))
        for (grid, expected), line in zip(data, out.splitlines(), strict=True):
            fields = line.split()
            models = fields[5:]
            assert fields[1] == str(min(expected, 2)), (grid, expected, line)
            assert len(models) == len(set(models)) == int(fields[1])
            assert all(valid(grid, m) for m in models), (grid, line)
        print('Mode', mode, 'checked:', len(data), flush=True)


if __name__ == '__main__':
    main()
