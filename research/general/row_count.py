"""Exact counting by conditioning one row and summing orbits of signs."""
from itertools import groupby
from math import factorial, prod
import sys

from count import incidence, linear_solutions, permanent, sign, subsets


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def pivots(masks, *, odd=False):
    """Return pivot cells and units, or None for inconsistent parities."""
    basis = {}
    independent = []
    for u, row in enumerate(masks):
        rhs = int(odd and row != 0)
        while row:
            p = row & -row
            if p not in basis:
                basis[p] = row, rhs
                independent.append((p, u))
                break
            mask, value = basis[p]
            row ^= mask
            rhs ^= value
        if not row and rhs:
            return None
    return independent


def sign_space(n, s, units, blank, row):
    free = blank ^ units[row]
    outside = [m & free for m in units]
    for p, _ in pivots(outside):
        free ^= p

    # Keep one empty row in each band as an anchor. The remaining
    # empty rows have identical free columns, all except column zero.
    blocks = []
    for start in range(0, s, n):
        empty = [r for r in range(start, start+n) if outside[r].bit_count() == s]
        if len(empty) >= 3:
            blocks.append(empty[1:])
    return free, blocks


def multisets(limit, k):
    """Stream ordered representatives with repetition, without storing the alphabet."""
    values = [0]*k
    size = factorial(k)
    while True:
        repeats = prod(factorial(sum(1 for _ in g)) for _, g in groupby(values))
        yield tuple(values), size // repeats
        j = k-1
        while j >= 0 and values[j] == limit-1:
            j -= 1
        if j < 0:
            return
        values[j:] = [values[j]+1]*(k-j)


def orbits(free, blocks, s):
    if not blocks:
        for mask in subsets(free):
            yield mask, 1
        return
    rows = blocks[-1]
    block = sum(((1 << s)-2) << (s*r) for r in rows)
    assert free & block == block
    for other, weight in orbits(free ^ block, blocks[:-1], s):
        for values, times in multisets(1 << (s-1), len(rows)):
            mask = sum(v << (s*r+1) for r, v in zip(rows, values))
            yield other | mask, weight*times


def factor(data, digit, fixed=0):
    """Signed sum over a digit's placements, optionally fixing its row position."""
    n, s, units, missing, allowed = data
    needed = []
    for u, cells in enumerate(units):
        if not missing[u] & digit or cells & fixed:
            allowed &= ~cells
        else:
            needed.append(u)
    masks = [cells & allowed for cells in units]
    if any(not masks[u] for u in needed):
        return lambda _: 0

    # All three families have equal size. Exactness in just one suffices.
    if any(all(m.bit_count() <= 2 for m in masks[i:i+s]) for i in range(0, 3*s, s)):
        space = linear_solutions(((masks[u], 1) for u in needed), allowed)
        if space is None:
            return lambda _: 0
        point, moves = space

        def affine(negative):
            if any(sign(m & negative) < 0 for m in moves):
                return 0
            return sign(point & negative) << len(moves)

        return affine

    # Carry the right hand sides as well. A dependent column can be
    # omitted only if its parity agrees with the independent equations.
    independent = pivots(masks, odd=True)
    if independent is None:
        return lambda _: 0
    columns = [masks[u] for _, u in independent if u >= 2*s]
    bands = []
    for start in range(0, s, n):
        rows = [r for r in masks[start:start+n] if r]
        boxes = [b for b in masks[s+start:s+start+n] if b]
        if rows:
            bands.append([[r & b for b in boxes] for r in rows])

    def weighted(negative):
        total = 0
        for flags in range(1 << len(columns)):
            flip = sum(m for j, m in enumerate(columns) if flags & (1 << j))
            total += sign(flags) * prod(permanent(b, negative ^ flip) for b in bands)
        return total >> len(columns)

    return weighted


def signed_permanent(matrix):
    """Numeric permanent for the assignments of missing digits to the chosen row."""
    if not matrix:
        return 1
    if any(not any(row) for row in matrix):
        return 0
    # Glynn signs in Gray order. Only one column changes at each step.
    sums = list(map(sum, matrix))
    total = prod(sums)
    flags = 0
    for i in range(1, 1 << (len(matrix)-1)):
        bit = i & -i
        flags ^= bit
        j = bit.bit_length()-1
        delta = -2 if flags & bit else 2
        for r, row in enumerate(matrix):
            sums[r] += delta*row[j]
        total += -prod(sums) if i & 1 else prod(sums)
    return total >> (len(matrix)-1)


def count(grid, *, symmetry=True):
    data = incidence(grid)
    if data is None:
        return 0
    n, s, units, missing, blank = data
    if not blank:
        return 1
    row = max(range(s), key=lambda r: units[r].bit_count())
    free, blocks = sign_space(n, s, units, blank, row)
    constant, matrix = [], []
    for d in bits((1 << s)-1):
        if not missing[row] & d:
            if any(m & d for m in missing):
                constant.append(factor(data, d))
            continue
        forbidden = 0
        for cells, ds in zip(units, missing):
            if not ds & d:
                forbidden |= cells
        matrix.append([None if cell & forbidden else factor(data, d, cell)
                       for cell in bits(units[row])])

    total = 0
    for outer, multiplicity in orbits(free, blocks if symmetry else [], s):
        term = sign(outer) * multiplicity
        for f in constant:
            term *= f(outer)
            if not term:
                break
        if term:
            weights = [[f(outer) if f else 0 for f in row] for row in matrix]
            total += term * signed_permanent(weights)
    return total >> free.bit_count()


if __name__ == '__main__':
    for line in sys.stdin:
        print(count(list(map(int, line.split()))), flush=True)
