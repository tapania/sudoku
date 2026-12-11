"""Experimental exact counting by affine elimination and quadratic characters."""
from collections import Counter
from dataclasses import dataclass
from itertools import combinations
from math import isqrt, prod
import sys

from count import combinations_of, subsets


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def residual(grid, *, labels=None):
    """Return four families of exactly-one groups after singleton propagation."""
    s = isqrt(len(grid))
    n = isqrt(s)
    if not n or n*n != s or s*s != len(grid) or any(not 0 <= v <= s for v in grid):
        raise ValueError('invalid grid')

    def units(i):
        r, c = divmod(i, s)
        return r, s+c, 2*s+r//n*n+c//n

    missing = [(2 << s) - 2] * (3*s)
    for i, d in enumerate(grid):
        if d:
            bit = 1 << d
            for u in units(i):
                if not missing[u] & bit:
                    return None
                missing[u] ^= bit

    cells = {i: set() for i, d in enumerate(grid) if not d}
    sites = {(u, d): set() for u, ds in enumerate(missing) for d in indices(ds)}
    candidate = 0
    for i, g in cells.items():
        us = units(i)
        a, b, c = us
        for d in indices(missing[a] & missing[b] & missing[c]):
            candidate += 1
            if labels is not None:
                labels[candidate] = (i, d)
            g.add(candidate)
            for u in us:
                sites[u, d].add(candidate)
    groups = [(0, g) for g in cells.values()]
    groups.extend((1+u//s, g) for (u, _), g in sites.items())
    while True:
        if any(not g for _, g in groups):
            return None
        forced = set().union(*(g for _, g in groups if len(g) == 1))
        if not forced:
            return groups
        remove = set()
        left = []
        for family, g in groups:
            if g.isdisjoint(forced):
                left.append((family, g))
            elif len(g & forced) > 1:
                return None
            else:
                remove.update(g)
        groups = [(family, g - remove) for family, g in left]


def echelon(rows):
    """Each integer encodes one polynomial equal to zero. Bit 0 is constant."""
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i == 0:
                return None
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return pivots


def compose(forms, mask):
    result = 0
    for i in indices(mask):
        result ^= forms[i]
    return result


def coordinates(variables, pivots):
    """Back substitute, introducing a fresh coordinate for each free variable."""
    forms = {0: 1}
    dim = 0
    for i in sorted(variables):
        if i in pivots:
            forms[i] = compose(forms, pivots[i] ^ (1 << i))
        else:
            dim += 1
            forms[i] = 1 << dim
    return dim, forms


def parity(groups):
    """Encode candidate i as bit i. Bit zero always denotes the constant."""
    pivots = echelon(1 + sum(1 << x for x in g) for _, g in groups)
    if pivots is None:
        return None
    dim, forms = coordinates(set().union(*(g for _, g in groups)), pivots)
    return dim, [(f, [forms[i] for i in sorted(g)]) for f, g in groups]


def offset(dim, j):
    # Coefficient of z_i z_j is at offset(dim, j) + i for 1 <= i < j.
    return dim + (j-1)*(j-2)//2


def multiply(a, b, dim):
    """Square-free product of two affine forms, using z_i squared = z_i."""
    q = a & b
    if a & 1:
        q ^= b
    if b & 1:
        q ^= a
    both = (a | b) & ~3
    while both:
        j = both.bit_length() - 1
        bit = 1 << j
        row = (a if b & bit else 0) ^ (b if a & bit else 0)
        q ^= (row & (bit-2)) << offset(dim, j)
        both ^= bit
    return q


def conflicts(g, dim):
    g = [x for x in g if x]
    # Odd parity determines the last entry. The others must be mutually exclusive.
    for a, b in combinations(g[:-1], 2):
        yield multiply(a, b, dim)


def gauss(q, dim):
    """Sum (-1)^q over the entire binary cube by eliminating pairs of variables."""
    scale = 1 << dim
    j = dim
    while q.bit_length() > dim+1:
        high = q.bit_length()-1
        while offset(dim, j) >= high:
            j -= 1
        i = high - offset(dim, j)
        # q = z_i z_j + z_i a + z_j b + c
        a, b = (q >> i) & 1, (q >> j) & 1
        q &= ~((1 << i) | (1 << j))
        b ^= (q >> offset(dim, j)) & ((1 << i)-2)
        q &= (1 << (offset(dim, j)+1)) - 1
        for k in range(1, j):
            if k == i:
                continue
            bit = 1 << (offset(dim, max(k, i)) + min(k, i))
            if q & bit:
                a ^= 1 << k
                q ^= bit
        q ^= multiply(a, b, dim)
        scale //= 2
    return 0 if q > 1 else (-scale if q else scale)


def restrict(dim, groups, pivots):
    dim, forms = coordinates(range(1, dim+1), pivots)
    return dim, [(f, [compose(forms, x) for x in g]) for f, g in groups]


def exclusions(groups):
    """Test x = 1 together with every peer of every occurrence of x set to 0."""
    peers = {}
    for _, g in groups:
        live = [x for x in g if x]
        for i, x in enumerate(live):
            other = peers.setdefault(x, set())
            other.update(live[:i])
            other.update(live[i+1:])
    for x, other in peers.items():
        # A repeated form in the same group is its own peer.
        if echelon([x ^ 1, *other]) is None:
            yield x


def reduce_system(dim, groups, *, local=False):
    """Iterate necessary affine consequences without losing any solutions."""
    while True:
        if local:
            pivots = echelon(exclusions(groups))
        else:
            pivots = echelon(q for _, g in groups for q in conflicts(g, dim))
        if pivots is None:
            return None
        linear = {i: row for i, row in pivots.items() if i <= dim}
        if not linear:
            return dim, groups
        dim, groups = restrict(dim, groups, linear)


def rebase(groups):
    """Use frequently occurring candidate directions as new coordinates."""
    frequency = Counter(x & ~1 for _, g in groups for x in g if x > 1)
    pivots = {}
    images = {0: 0}
    for direction, _ in frequency.most_common():
        row, value = direction, 0
        while row:
            i = row.bit_length() - 1
            if i not in pivots:
                bit = 1 << (len(pivots)+1)
                pivots[i] = row, value ^ bit
                value = bit
                break
            a, b = pivots[i]
            row ^= a
            value ^= b
        images[direction] = value
    return [[images[x & ~1] ^ (x & 1) for x in g] for _, g in groups]


def narrow_count(dim, constraints):
    """Try exact variable elimination with at most three bits in each table."""
    tables = {}
    buckets = {i: set() for i in range(1, dim+1)}

    def add(scope, table):
        if scope in tables:
            for z, value in table.items():
                tables[scope][z] *= value
        else:
            tables[scope] = table
            for i in indices(scope):
                buckets[i].add(scope)

    for g in constraints:
        if len(g) <= 2:
            continue
        scope = 0
        for x in g:
            scope |= x & ~1
        if scope.bit_count() > 3:
            return None
        table = {z: int(sum(((z | 1) & x).bit_count() % 2 for x in g) == 1)
                 for z in subsets(scope)}
        add(scope, table)

    pending = set(buckets)
    while pending:
        i = pending.pop()
        bit = 1 << i
        scope = 0
        for s in buckets[i]:
            scope |= s & ~bit
        if scope.bit_count() > 2:
            continue
        active = [(s, tables.pop(s)) for s in buckets.pop(i)]
        for s, _ in active:
            for j in indices(s ^ bit):
                buckets[j].remove(s)
        table = {z: sum(prod(t[a & s] for s, t in active) for a in (z, z | bit))
                 for z in subsets(scope)}
        add(scope, table)
        pending.update(indices(scope))
    if buckets:
        return None
    return tables.get(0, {0: 1})[0]


def phase_basis(dim, groups):
    """After closure, find a sufficient system using one of the four families."""
    best = None
    for family in range(4):
        rows = []
        for f, g in groups:
            if f == family and len(g) > 2:
                if len(g) <= 4:
                    # Odd weight is 1 or 3. Pair parity distinguishes them.
                    q = 0
                    for term in conflicts(g, dim):
                        q ^= term
                    rows.append(q)
                else:
                    rows.extend(conflicts(g, dim))
        basis = list(echelon(rows).values())
        if best is None or len(basis) < len(best):
            best = basis
    return best


@dataclass
class Stats:
    nodes: int = 0
    tables: int = 0
    phases: int = 0


def solve(dim, groups, stats):
    stats.nodes += 1
    # Try sparse interactions first, before allocating any quadratic rows.
    if dim > 6 and all(len(g) <= 4 for _, g in groups):
        answer = narrow_count(dim, rebase(groups))
        if answer is not None:
            stats.tables += 1
            return answer
    reduced = reduce_system(dim, groups)
    if reduced is None:
        return 0
    dim, groups = reduced
    if not dim:
        return 1
    groups = [(f, [x for x in g if x]) for f, g in groups]
    basis = phase_basis(dim, groups)
    if not basis:
        return 1 << dim
    if len(basis) <= min(6, dim):
        stats.phases += 1 << len(basis)
        return sum(gauss(q, dim) for q in combinations_of(basis)) >> len(basis)
    # A nonconstant candidate splits the affine space into two disjoint halves.
    group = min((g for _, g in groups if len(g) > 2), key=len)
    x = next(x for x in group if x > 1)
    pivot = x.bit_length() - 1
    return sum(solve(*restrict(dim, groups, {pivot: x ^ value}), stats)
               for value in (0, 1))


def count(grid, *, local=False, stats=None):
    """Uncapped exact count. Optionally run affine peer tests before the lift."""
    groups = residual(grid)
    if groups is None:
        return 0
    system = parity(groups)
    if local and system is not None:
        system = reduce_system(*system, local=True)
    if system is None:
        return 0
    return solve(*system, stats or Stats())


if __name__ == '__main__':
    for line in sys.stdin:
        print(count(list(map(int, line.split()))), flush=True)
