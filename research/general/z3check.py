"""Independent SAT reference. Pass compact puzzles, one per line on stdin."""
from itertools import combinations
from math import isqrt
import subprocess
import sys
import time

SYMBOLS = '123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ0'


def encode(grid):
    s = isqrt(len(grid))
    n = isqrt(s)
    assert n*n == s and s*s == len(grid)
    groups = [[] for _ in range(4*s*s)]
    placements = []
    units = [(i//s, i%s, i//s//n*n + i%s//n) for i in range(len(grid))]
    used = [set() for _ in range(3*s)]
    for v, (r, c, b) in zip(grid, units):
        if v != '.':
            for j in (r, s+c, 2*s+b):
                used[j].add(v)
    for i, (r, c, b) in enumerate(units):
        forbidden = used[r] | used[s+c] | used[2*s+b]
        for k, v in enumerate(SYMBOLS[:s]):
            if grid[i] == v or (grid[i] == '.' and v not in forbidden):
                placements.append((i, v))
                for g in (i, (s+r)*s+k, (2*s+c)*s+k, (3*s+b)*s+k):
                    groups[g].append(len(placements))
    clauses = [' '.join(map(str, g)) + ' 0' for g in groups]
    clauses.extend(f'-{i} -{j} 0' for g in groups for i, j in combinations(g, 2))
    return placements, clauses


def solve(grid, timeout):
    start = time.perf_counter()
    placements, clauses = encode(grid)
    models = []
    while len(models) < 2:
        cnf = f'p cnf {len(placements)} {len(clauses)}\n' + '\n'.join(clauses) + '\n'
        try:
            proc = subprocess.run(['z3', '-dimacs', '-in'], input=cnf, text=True,
                                  capture_output=True, timeout=timeout-(time.perf_counter()-start))
        except subprocess.TimeoutExpired:
            return ['unknown', *models]
        lines = proc.stdout.splitlines()
        if 's UNSATISFIABLE' in lines:
            break
        if 's SATISFIABLE' not in lines:
            raise RuntimeError(proc.stderr or proc.stdout)
        chosen = [int(x) for line in lines if line.startswith('v ') for x in line.split()[1:] if int(x)>0]
        model = ['.'] * len(grid)
        for j in chosen:
            i, v = placements[j-1]
            model[i] = v
        assert '.' not in model
        models.append(''.join(model))
        clauses.append(' '.join(str(-x) for x in chosen) + ' 0')
    return [str(len(models)), *models]


if __name__ == '__main__':
    for line in sys.stdin:
        t = time.perf_counter()
        result = solve(line.strip(), float(sys.argv[1]))
        print(round(1000*(time.perf_counter()-t), 3), *result, flush=True)
