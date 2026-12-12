"""Simultaneous positive probes and binary exclusions for exactly-one groups."""
from itertools import combinations

from lift import Stats, indices, narrow_count, parity, rebase, residual, solve


def covers(live, no, active):
    """Infer incompatible pairs from complementary subsets of a small group."""
    if not 4 <= len(live) <= 7:
        return
    # Both sides have at least two members. Singleton sides are handled by
    # implications. Keep the first candidate on the left to avoid duplicates.
    first, *rest = live
    for k in range(1, len(rest)-1):
        for left in combinations(rest, k):
            a = no[first] & active
            for i in left:
                a &= no[i]
            if not a:
                continue
            b = active
            for i in rest:
                if i not in left:
                    b &= no[i]
            if b:
                yield a, b


def prune(groups, *, pairs=True):
    """Return the groups minus proved-impossible placements, or None on conflict.

    Bit a of no[i] means assuming placement a rules out i. The same bit of
    yes[i] means it forces i. Both masks grow monotonically. A failed
    assumption can be removed from every group, even in the other probes.
    """
    ids = sorted(set().union(*(g for _, g in groups)))
    index = {x: i for i, x in enumerate(ids)}
    members = [[index[x] for x in sorted(g)] for _, g in groups]
    belongs = [[] for _ in ids]
    peers = [set() for _ in ids]
    for k, g in enumerate(members):
        if not g:
            return None
        for i in g:
            belongs[i].append(k)
            peers[i].update(g)
    for i, others in enumerate(peers):
        others.remove(i)

    bits = [1 << i for i in range(len(ids))]
    top = (1 << len(ids)) - 1
    no = [sum(bits[j] for j in others) for others in peers]
    yes = bits.copy()
    reversed_to = no.copy()
    failed = 0
    work = set(range(len(groups)))

    def exclude(i, mask):
        if mask & ~no[i]:
            no[i] |= mask
            work.update(belongs[i])

    while True:
        while work:
            g = members[work.pop()]
            # Prefix and suffix intersections find every last remaining option
            # under every assumption in a linear number of mask operations.
            prefix = []
            all_gone = top
            for i in g:
                prefix.append(all_gone)
                all_gone &= no[i]
            for i in indices(all_gone & ~failed):
                exclude(i, top)
            failed |= all_gone
            if failed == top:
                return None

            suffix = top
            for i, before in zip(reversed(g), reversed(prefix)):
                new = before & suffix & ~(failed | yes[i])
                suffix &= no[i]
                if new:
                    yes[i] |= new
                    for j in peers[i]:
                        exclude(j, new)

        if not pairs:
            break

        active = top ^ failed
        # If selecting a forces i, anything incompatible with i excludes a.
        for i in indices(active):
            for a in indices(yes[i] & active & ~bits[i]):
                exclude(a, no[i] & active)

        # A binary exclusion is symmetric. Reverse only newly learned edges.
        for i in indices(active):
            delta = no[i] & ~reversed_to[i] & active
            reversed_to[i] = no[i]
            for a in indices(delta):
                exclude(a, bits[i])

        if work:
            continue
        for g in members:
            live = [i for i in g if bits[i] & active]
            for left, right in covers(live, no, active):
                for i in indices(left):
                    exclude(i, right)
        if not work:
            break

    dead = {ids[i] for i in indices(failed)}
    return [(f, g-dead) for f, g in groups]


def search(groups, stats):
    """Split only while the residual is too large for the dense counter."""
    groups = prune(groups)
    system = parity(groups) if groups is not None else None
    if system is None:
        stats.nodes += 1
        return 0
    dim, forms = system
    if dim <= 24 or all(len(g) <= 2 for _, g in groups):
        return solve(dim, forms, stats)
    if all(len(g) <= 4 for _, g in groups):
        small = narrow_count(dim, rebase(forms))
        if small is not None:
            stats.tables += 1
            stats.nodes += 1
            return small

    stats.nodes += 1
    options = min((g for _, g in groups if len(g) > 1), key=len)
    total = 0
    for x in sorted(options):
        remove = options - {x}
        total += search([(f, g-remove) for f, g in groups], stats)
    return total


def count(grid, *, stats=None):
    """Uncapped count with binary exclusion propagation before each large split."""
    groups = residual(grid)
    return 0 if groups is None else search(groups, stats or Stats())
