"""Small independent checks for row signs, orbit weights and pair pruning."""
from itertools import permutations
from math import prod
import random
import unittest

from count import incidence, subsets
from lift import Stats, indices, residual
import pairs
import row_count
from test_lift import cover_count


def pattern(holes):
    return [0 if r in holes else (3*r+r//3+c) % 9 + 1
            for r in range(9) for c in range(9)]


class RowTest(unittest.TestCase):
    def test_numeric_permanent(self):
        rng = random.Random(427)
        for k in range(7):
            for _ in range(25):
                m = [[rng.randrange(-5, 6) for _ in range(k)] for _ in range(k)]
                direct = sum(prod(row[j] for row, j in zip(m, order))
                             for order in permutations(range(k)))
                self.assertEqual(row_count.signed_permanent(m), direct)

    def test_orbits(self):
        n, s, units, _, blank = incidence(pattern([0, 3, 4, 5]))
        free, blocks = row_count.sign_space(n, s, units, blank, 0)
        self.assertEqual(blocks, [[4, 5]])
        actual = dict(row_count.orbits(free, blocks, s))
        self.assertEqual(len(actual), 32896)
        for mask in subsets(free):
            a, b = mask >> 36 & 511, mask >> 45 & 511
            key = (min(a, b) << 36) | (max(a, b) << 45)
            self.assertEqual(actual[key], 1 if a == b else 2)

    def test_outer_sum(self):
        for grid in (pattern([0, 1, 2]), [0 if d <= 3 else d for d in pattern([])]):
            self.assertEqual(row_count.count(grid), cover_count(grid))

    def test_inconsistent_columns(self):
        # The third mask is the XOR of the other two. Three odd right
        # hand sides are inconsistent even though no mask is empty.
        self.assertIsNone(row_count.pivots([3, 6, 5], odd=True))


class PairTest(unittest.TestCase):
    def test_arbitrary_groups(self):
        rng = random.Random(726)
        for trial in range(500):
            n = rng.randint(4, 11)
            witness = rng.randint(1, (1 << n)-1)
            masks = set()
            for _ in range(16):
                m = rng.randint(1, (1 << n)-1)
                if trial % 2:
                    m = (m & ~witness) | (1 << rng.choice(list(indices(witness))))
                masks.add(m)
            supported = 0
            for state in range(1 << n):
                if all((state & m).bit_count() == 1 for m in masks):
                    supported |= state
            groups = [(0, set(indices(m))) for m in masks]
            for use_pairs in (False, True):
                kept = pairs.prune(groups, pairs=use_pairs)
                if kept is None:
                    self.assertEqual(supported, 0)
                else:
                    for m, (_, g) in zip(masks, kept, strict=True):
                        self.assertTrue(set(indices(m & supported)) <= g <= set(indices(m)))

    def test_multiple_solutions(self):
        grid = pattern([0, 1, 2])
        self.assertEqual(pairs.count(grid), cover_count(grid))

    def test_large_split(self):
        # 25 free bits, including a five-way choice outside the table shortcut.
        parts = [set(range(1, 6))] + [{i, i+1} for i in range(6, 48, 2)]
        groups = [(f, g) for f in range(4) for g in parts]
        stats = Stats()
        self.assertEqual(pairs.search(groups, stats), 5 * 2**21)
        self.assertGreater(stats.nodes, 1)

    def test_unsatisfiable(self):
        self.assertIsNone(pairs.prune([(0, {1}), (1, {2}), (2, {1, 2})]))
        self.assertIsNone(pairs.prune([(0, set())]))
        self.assertEqual(pairs.prune(residual([1])), [])


if __name__ == '__main__':
    unittest.main()
