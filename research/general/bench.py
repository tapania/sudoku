"""Replay the second half of the 20-board samples in general-sudoku.md."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import time

from check import valid
from z3check import solve, SYMBOLS


DIGEST = {
    9: '7d0af55b7594cb9ed3358fe7eaf3bc1ca0f525d05a44c725a862bee3b6ae7b3b',
    16: '8fe5380bd7d3656de571bebd417e4d4cac758d54686c31f717e46f9e9edaa89a',
    25: '753ee6127289a3b5f232f99bf282190a578d2c8c64ac44b8107cbea18211a5a9',
    36: 'f0d29710ee528d5c728c60a66f2979274e7acc5617e60f270f15b0b1ec8bb96c',
}


def data(root, s):
    if (root / f'base{s}').exists():
        inputs = (root / f'base{s}').read_text().splitlines()
        models = (root / f'sol{s}').read_text().splitlines()
    else:
        folder = root / 'base' / f'{s}x{s}'
        inputs, models = [], []
        for j in range(2 if s == 36 else 1):
            chunk = folder / f'chunk-{j+1:04d}'
            for file in sorted(chunk.glob('*.sdk.txt'))[:10 if s == 36 else 20]:
                inputs.append(''.join(file.read_text().splitlines()[1:]))
                sol = json.loads(file.with_suffix('.json').read_text())['solution_grid']
                models.append(''.join(SYMBOLS[x-1] for x in sol))
    if sha256(''.join(p+'\n' for p in inputs).encode()).hexdigest() != DIGEST[s]:
        raise ValueError(f'wrong public puzzle sample for side {s}')
    return list(zip(inputs, models, strict=True))


def main():
    binary, root, *args = sys.argv[1:]
    if args and args != ['--extended']:
        raise SystemExit('usage: bench.py SOLVER CORPUS [--extended]')
    seconds = 12 if args else 3
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['side', 'index', 'mode', 'ms', 'class', 'witnesses', 'iterations',
                  'conflicts', 'learned_literals'])
    for s in ([36] if args else DIGEST):
        for index, (grid, expected) in enumerate(data(Path(root), s)[10:], 11):
            assert valid(grid, expected)
            order = ['2', '3', 'z3'] if args else ['0', '1', '2', '3', 'z3']
            shift = index % len(order)
            for mode in order[shift:]+order[:shift]:
                if mode == 'z3':
                    start = time.perf_counter()
                    status, *models = solve(grid, seconds)
                    elapsed = round(1000*(time.perf_counter()-start), 3)
                    stats = ['', '', '']
                else:
                    line = subprocess.check_output([binary, mode, str(seconds*1000)], input=grid+'\n', text=True)
                    elapsed, status, *rest = line.split()
                    stats, models = rest[:3], rest[3:]
                assert status in ('unknown', '1') and len(models) <= 1
                assert status != '1' or models
                assert all(m == expected and valid(grid, m) for m in models)
                out.writerow([s, index, mode, elapsed, status, len(models), *stats])
                sys.stdout.flush()


if __name__ == '__main__':
    main()
