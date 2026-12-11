"""Small direct oracles for the algebra and the linked-switch family."""
from pathlib import Path
import random
import unittest

import lift
from lift_bench import linked, values


def monomials(z, dim):
    # Constant, then singles, then all pairs ordered by their larger index.
    bits = [(z >> i) & 1 for i in range(dim)]
    terms = [1, *bits, *(bits[i]*bits[j] for j in range(dim) for i in range(j))]
    return sum(value << k for k, value in enumerate(terms))


def cover_count(grid):
    """Direct 9x9 exact cover with one bit per requirement, including givens."""
    rows = []
    for cell, given in enumerate(grid):
        r, c = divmod(cell, 9)
        box = 3*(r//3) + c//3
        for d in range(9):
            if not given or given == d+1:
                rows.append((1 << cell) | (1 << (81+9*r+d)) |
                            (1 << (162+9*c+d)) | (1 << (243+9*box+d)))
    choices = [[row for row in rows if row & (1 << i)] for i in range(324)]

    def search(used):
        if used.bit_count() == 324:
            return 1
        options = None
        for i, group in enumerate(choices):
            if used & (1 << i):
                continue
            possible = [row for row in group if not row & used]
            if options is None or len(possible) < len(options):
                options = possible
                if len(options) <= 1:
                    break
        return sum(search(used | row) for row in options)

    return search(0)


class LiftTest(unittest.TestCase):
    def test_product(self):
        for d in range(5):
            for a in range(2 << d):
                for b in range(2 << d):
                    q = lift.multiply(a, b, d)
                    for z in range(1 << d):
                        mask = 1 | (z << 1)
                        want = (a & mask).bit_count() * (b & mask).bit_count() % 2
                        self.assertEqual((q & monomials(z, d)).bit_count() % 2, want)

    def test_gauss(self):
        rng = random.Random(4201)
        for d in range(11):
            points = [monomials(z, d) for z in range(1 << d)]
            width = points[-1].bit_length()
            phases = (range(1 << width) if d <= 4 else
                      [rng.getrandbits(width) for _ in range(128)])
            for q in phases:
                want = sum((-1)**((q & x).bit_count() % 2) for x in points)
                self.assertEqual(lift.gauss(q, d), want)

    def test_three_completions(self):
        stats = lift.Stats()
        grid = [int(x) for x in '0004040200434321']
        self.assertEqual(lift.count(grid, stats=stats), 3)
        self.assertEqual((stats.nodes, stats.phases), (1, 2))

    def test_exact_cover(self):
        file = Path(__file__).resolve().parents[2] / 'data' / 'edges.tsv'
        for line in file.read_text().splitlines():
            name, puzzle = line.split()
            if name == 'empty':
                continue
            grid = values(puzzle)
            self.assertEqual(lift.count(grid), cover_count(grid), name)

    def test_repeated_form(self):
        # The same affine candidate occurs twice. Selecting it is impossible.
        groups = [(0, [2, 2, 1])]
        for local in (True, False):
            self.assertEqual(lift.reduce_system(1, groups, local=local),
                             (0, [(0, [0, 0, 1])]))

    def test_rebase(self):
        rng = random.Random(970)
        for d in range(2, 16):
            # Apply invertible affine coordinate changes to a path of conflicts.
            forms = [2 << i for i in range(d)]
            for _ in range(8*d):
                i, j = rng.sample(range(d), 2)
                forms[i] ^= forms[j] ^ rng.getrandbits(1)
            groups = [(0, [x, x ^ 1]) for x in forms]
            groups += [(0, [a, b, 1 ^ a ^ b]) for a, b in zip(forms, forms[1:])]
            x, y = 1, 2
            for _ in forms:
                x, y = y, x+y
            self.assertEqual(lift.narrow_count(d, lift.rebase(groups)), x)

    def test_linked(self):
        for n in (4, 8, 16):
            grid, want = linked(n)
            d, groups = lift.parity(lift.residual(grid))
            self.assertEqual(d, 3*n*n//4-1)
            self.assertEqual(len(lift.phase_basis(d, groups)), d-1)
            self.assertIsNone(lift.narrow_count(d, [g for _, g in groups]))
            stats = lift.Stats()
            self.assertEqual(lift.count(grid, stats=stats), want)
            self.assertEqual((stats.nodes, stats.tables), (1, 1))


if __name__ == '__main__':
    unittest.main()
