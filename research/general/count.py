"""Polynomial-space, uncapped exact count. Exponential even on many 9x9s."""
from math import isqrt, prod
import sys


def subsets(mask):
    sub = mask
    while True:
        yield sub
        if not sub:
            return
        sub = (sub - 1) & mask


def sign(mask):
    return -1 if mask.bit_count() & 1 else 1


def permanent(matrix, negative):
    """Glynn's formula. Entries are cell masks with weights +1 or -1."""
    k = len(matrix)
    if not k:
        return 1
    total = 0
    for flags in range(1 << (k - 1)):
        term = sign(flags)
        for row in matrix:
            term *= sum(sign(flags & (1 << j)) *
                        (cells.bit_count() - 2 * (cells & negative).bit_count())
                        for j, cells in enumerate(row))
        total += term
    return total // (1 << (k - 1))


def linear_solutions(equations, variables):
    """Return one point and a basis for differences, or None if inconsistent."""
    pivots = {}
    for mask, rhs in equations:
        while mask:
            p = mask & -mask
            if p not in pivots:
                pivots[p] = mask, rhs
                variables ^= p
                break
            a, b = pivots[p]
            mask ^= a
            rhs ^= b
        if not mask and rhs:
            return None

    order = sorted(pivots, reverse=True)

    def complete(x, homogeneous):
        for p in order:
            mask, rhs = pivots[p]
            if ((mask & x).bit_count() & 1) ^ (0 if homogeneous else rhs):
                x |= p
        return x

    directions = []
    while variables:
        p = variables & -variables
        directions.append(complete(p, True))
        variables ^= p
    return complete(0, False), directions


def combinations_of(basis):
    # Gray order toggles one basis vector at a time.
    value = 0
    yield value
    for i in range(1, 1 << len(basis)):
        value ^= basis[(i & -i).bit_length()-1]
        yield value


def incidence(grid):
    """Blank-cell and missing-digit masks in row, box, column order."""
    s = isqrt(len(grid))
    n = isqrt(s)
    if not n or n*n != s or s*s != len(grid) or any(not 0 <= v <= s for v in grid):
        raise ValueError('invalid grid')
    missing = [(1 << s) - 1] * (3*s)
    units = [0] * (3*s)
    blank = 0
    for i, v in enumerate(grid):
        r, c = divmod(i, s)
        for u in (r, s+r//n*n+c//n, 2*s+c):
            if v:
                d = 1 << (v-1)
                if not missing[u] & d:
                    return None
                missing[u] ^= d
            else:
                units[u] |= 1 << i
                blank |= 1 << i

    return n, s, units, missing, blank


def count(grid, *, affine=True):
    """Count all completions of a flat integer grid. Zero denotes a blank."""
    data = incidence(grid)
    if data is None:
        return 0
    n, s, units, missing, blank = data
    # Simultaneously eliminate the RHS for every digit (one bit per digit).
    basis = {}
    free = blank
    columns = 0
    for u, (mask, rhs) in enumerate(zip(units, missing)):
        while mask:
            p = mask & -mask
            if p not in basis:
                basis[p] = mask, rhs
                free ^= p
                if u >= 2*s:
                    columns |= 1 << (u-2*s)
                break
            a, b = basis[p]
            mask ^= a
            rhs ^= b
        if not mask and rhs:
            return 0

    factors = []
    target = free
    directions = []
    for k in range(s):
        d = 1 << k
        need = sum(1 << c for c in range(s) if missing[2*s+c] & d)
        allowed = sum(units[2*s+c] for c in range(s) if need & (1 << c))
        if not need:
            continue
        if affine:
            # At most two positions per missing unit makes odd parity exact.
            for u, cells in enumerate(units):
                if not missing[u] & d:
                    allowed &= ~cells
            equations = [(cells & allowed, 1) for u, cells in enumerate(units) if missing[u] & d]
            if all(m.bit_count() <= 2 for m, _ in equations):
                space = linear_solutions(equations, allowed)
                if space is None:
                    return 0
                point, moves = space
                target ^= point & free
                directions.extend(m & free for m in moves)
                continue
        bands = []
        for start in range(0, s, n):
            group = range(start, start+n)
            rows = [units[i] for i in group if missing[i] & d]
            boxes = [units[s+i] for i in group if missing[s+i] & d]
            if rows:
                bands.append([[r & b & allowed for b in boxes] for r in rows])
        if bands:
            factors.append((need, bands))

    # Summing an affine digit cancels all outer signs that are not
    # orthogonal to its moves. Its constant term shifts the target.
    _, signs = linear_solutions(((m, 0) for m in directions), free)
    if not factors:
        if any(sign(target & m) < 0 for m in signs):
            return 0
        return 1 << (len(directions) + len(signs) - free.bit_count())
    total = 0
    for outer in combinations_of(signs):
        term = sign(outer & target)
        for need, bands in factors:
            inner = 0
            active = columns & need
            for subset in subsets(active):
                neg = outer
                for c in range(s):
                    if subset & (1 << c):
                        neg ^= units[2*s+c]
                inner += sign(subset) * prod(permanent(m, neg) for m in bands)
            term *= inner // (1 << active.bit_count())
            if not term:
                break
        total += term
    return (total << len(directions)) // (1 << free.bit_count())


if __name__ == '__main__':
    for line in sys.stdin:
        print(count(list(map(int, line.split()))), flush=True)
