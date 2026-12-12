"""Reproduce the affine reduction measurements and the linked-switch comparison."""
import csv
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import sys
from time import perf_counter

from check import valid
from count import count as permanent_count
import lift
import z3check
from z3check import SYMBOLS


DIGEST = {
    9: 'feb28e1e2cb683cb7f506adbfef696f560b79b5406e2c0a834374e58b1f0d5b9',
    16: '5f7af16c1d90b7746c1ffe3ef60cfa784773a407b71e08d6147bc6c78ee6e924',
    25: '275789ea6cc9e1c02bdf061f19c48fcc4a4838c69b76feb62c5e0993b75fae6d',
    36: '165d47c6a38d38a04bc329dfebc01c8f743025b6c94b8f7f8d92ca5eec110399',
}


def sample(root, s, *, chunk=3, digests=DIGEST):
    if (root / f'fresh{s}').exists():
        grids = (root / f'fresh{s}').read_text().splitlines()
        models = (root / f'answer{s}').read_text().splitlines()
    else:
        folder = root / 'base' / f'{s}x{s}' / f'chunk-{chunk:04d}'
        grids, models = [], []
        for i in range(1, 11):
            file = folder / f'puzzle-{i:06}.sdk.txt'
            grids.append(''.join(file.read_text().splitlines()[1:]))
            sol = json.loads(file.with_suffix('.json').read_text())['solution_grid']
            models.append(''.join(SYMBOLS[x-1] for x in sol))
    if sha256(''.join(g+'\n' for g in grids).encode()).hexdigest() != digests[s]:
        raise ValueError(f'wrong public puzzle sample for side {s}')
    return zip(grids, models, strict=True)


def values(grid):
    return [0 if x == '.' else SYMBOLS.index(x)+1 for x in grid]


def verify(system, original, labels, model):
    # All reductions keep the order of the candidates within each group.
    dim, groups = system
    equations = []
    for (family, ids), (f, forms) in zip(original, groups, strict=True):
        assert family == f
        if family == 0:
            for i, x in zip(sorted(ids), forms, strict=True):
                cell, digit = labels[i]
                equations.append(x ^ int(model[cell] == digit))
    pivots = lift.echelon(equations)
    assert pivots is not None and len(pivots) == dim


def public(root):
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['side', 'index', 'blanks_after_singles', 'parity_dim', 'local_dim',
                  'lift_dim', 'count', 'nodes', 'phases', 'tables'])
    for s in DIGEST:
        for i, (grid, model) in enumerate(sample(root, s), 1):
            assert valid(grid, model)
            labels = {}
            groups = lift.residual(values(grid), labels=labels)
            system = lift.parity(groups)
            local = lift.reduce_system(*system, local=True)
            verify(local, groups, labels, values(model))
            row = [s, i, len(groups)//4, system[0], local[0]]
            if s <= 16:
                full = lift.reduce_system(*system)
                verify(full, groups, labels, values(model))
                row.append(full[0])
            else:
                row.append('')
            if s == 9:
                stats = lift.Stats()
                answer = lift.count(values(grid), stats=stats)
                assert z3check.solve(grid, 10) == ['1', model] and answer == 1
                row.extend([answer, stats.nodes, stats.phases, stats.tables])
            else:
                row.extend(['']*4)
            out.writerow(row)
            sys.stdout.flush()


def linked(n):
    """XOR Sudoku with a path of overlapping 2x2 switches. See lift.md."""
    assert n >= 4 and n & (n-1) == 0
    s, m = n*n, 3*n//4
    grid = [1 + (r%n ^ c//n)*n + (r//n ^ c%n) for r in range(s) for c in range(s)]
    vertices = []
    for band in range(n):
        for i in range(m):
            k = (i-band) % m
            vertices.append(band*n + 4*(k//3) + k%3)
    for a, b in zip(vertices, vertices[1:]):
        for r in (a, b):
            for v in (a, b):
                grid[r*s + v%n*n + v//n] = 0
    x, y = 1, 1
    for _ in vertices:
        x, y = y, x+y
    return grid, x


def paths():
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['side', 'method', 'count', 'median_ms', *[f'ms{i+1}' for i in range(6)]])
    for n in (4, 8, 16, 32):
        grid, expected = linked(n)
        methods = {'lift': lift.count}
        if n <= 8:
            methods['permanent'] = permanent_count
        times = {key: [] for key in methods}
        for run in range(-1, 6):
            order = list(methods)
            if run % 2:
                order.reverse()
            for key in order:
                start = perf_counter()
                count = methods[key](grid)
                elapsed = 1000*(perf_counter()-start)
                assert count == expected
                if run >= 0:
                    times[key].append(round(elapsed, 4))
        for key, ms in times.items():
            out.writerow([n*n, key, expected, round(median(ms), 4), *ms])


if __name__ == '__main__':
    if len(sys.argv) == 1:
        paths()
    else:
        public(Path(sys.argv[1]))
