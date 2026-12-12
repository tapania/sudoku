"""Measure root reductions on a separate public sample, then check small counts."""
import csv
from pathlib import Path
import subprocess
import sys
from time import perf_counter

from check import valid
import lift
from lift_bench import sample, values, verify
import pairs


DIGEST = {
    9: '91020385bafc04309eb273ee08a88fbbca8d9db74ac1219a30733dfabd8492bb',
    16: '07bb1d37dee05e69ebdaa37c153caf881b3c31a33dfd97fa1f86567751774870',
    25: '505c33469e486c9b6410e3272489d223363ee66947486fd5155beed9f0554158',
    36: '62223d5b68ed6e7480ec333c0c6364eda0130fb192d722b498cac3a83879b390',
}


def measure(grid, model, method):
    start = perf_counter()
    labels = {}
    groups = lift.residual(grid, labels=labels)
    if method in ('probe', 'pairs'):
        groups = pairs.prune(groups, pairs=method == 'pairs')
    system = lift.parity(groups)
    if method in ('local', 'lift'):
        system = lift.reduce_system(*system, local=method == 'local')
    ms = 1000*(perf_counter()-start)
    verify(system, groups, labels, model)
    return system[0], round(ms, 3)


def main():
    binary, root = sys.argv[1:]
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['side', 'index', 'method', 'dim', 'ms1', 'ms2', 'ms3', 'count', 'nodes'])
    for s in DIGEST:
        data = sample(Path(root), s, chunk=4, digests=DIGEST)
        for i, (grid, model) in enumerate(data, 1):
            assert valid(grid, model)
            puzzle, solution = values(grid), values(model)
            methods = ['local', 'probe', 'pairs']
            if s <= 16:
                methods.append('lift')
            results = {key: [] for key in methods}
            for run in range(-1, 3):
                shift = (i+run) % len(methods)
                for key in methods[shift:]+methods[:shift]:
                    d, t = measure(puzzle, solution, key)
                    if run >= 0:
                        results[key].append((d, t))
            answer = ['', '']
            if s <= 16:
                stats = lift.Stats()
                value = pairs.count(puzzle, stats=stats)
                ref = subprocess.check_output([binary, '2', '3000'], input=grid+'\n', text=True)
                fields = ref.split()
                assert value == 1 and fields[1] == '1' and fields[5:] == [model]
                answer = [value, stats.nodes]
            for key, runs in results.items():
                dimensions, times = zip(*runs)
                assert len(set(dimensions)) == 1
                extra = answer if key == 'pairs' else ['', '']
                out.writerow([s, i, key, dimensions[0], *times, *extra])
            sys.stdout.flush()


if __name__ == '__main__':
    main()
