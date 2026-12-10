"""Exact rank-cut counting DP, including 3-SAT occurrence-space encoding."""
from collections import defaultdict
from itertools import product, combinations
from random import Random
from time import perf_counter
from math import comb


def insert(b, x):
    while x:
        h = x.bit_length() - 1
        if h not in b:
            b[h] = x
            return
        x ^= b[h]


def reduce(b, x):
    for h in sorted(b, reverse=True):
        if x >> h & 1:
            x ^= b[h]
    return x


def exact_count(domains, target=0, cap=1 << 20):
    """Returns count or None (resource limit), max rank cut, observed max states."""
    if any(not d for d in domains):
        return 0, 0, 0
    ds = []
    for d in domains:
        base = d[0]
        target ^= base
        ds.append([x ^ base for x in d])
    n = len(ds)
    suffix = [{} for _ in range(n + 1)]
    for i in reversed(range(n)):
        b = suffix[i + 1].copy()
        for x in ds[i]:
            insert(b, x)
        suffix[i] = b
    prefix = {}
    ranks = [0]
    for i, d in enumerate(ds):
        for x in d:
            insert(prefix, x)
        ranks.append(len(prefix) + len(suffix[i + 1]) - len(suffix[0]))
    width = max(ranks)
    if reduce(suffix[0], target):
        return 0, width, 0
    states = {0: 1}
    peak = 1
    for i, d in enumerate(ds):
        b = suffix[i + 1]
        groups = defaultdict(list)
        for x in d:
            groups[reduce(b, x)].append(x)
        nxt = defaultdict(int)
        for s, count in states.items():
            for x in groups.get(reduce(b, target ^ s), ()):
                nxt[s ^ x] += count
                if len(nxt) > cap:
                    return None, width, max(peak, len(nxt))
        states = nxt
        peak = max(peak, len(states))
        assert len(states) <= 1 << ranks[i + 1]
    return states.get(target, 0), width, peak


def parity_sum(xs):
    v = 0
    for x in xs:
        v ^= x
    return v


def sat_domains(n, clauses):
    """One bit per occurrence. Each variable agrees with its clause occurrence.
    Literals are signed 1-based variable IDs. Three distinct variables per clause.
    Process each clause immediately after its last variable is introduced.
    """
    vm = [0] * n
    local = []
    for j, c in enumerate(clauses):
        assert len(c) == 3 and len(set(map(abs, c))) == 3
        for k, lit in enumerate(c):
            vm[abs(lit) - 1] |= 1 << (3 * j + k)
        domain = [a << (3*j) for a in range(8)
                  if any(bool(a >> k & 1) == (lit > 0) for k, lit in enumerate(c))]
        local.append(domain)
    ds, order = [], []
    for v in range(n):
        # If variable has no occurrences, two identical 0 entries represent
        # two different assignments; counting deliberately retains multiplicity.
        ds.append([0, vm[v]])
        order.append(('v', v))
        for j, c in enumerate(clauses):
            if max(map(abs, c)) == v + 1:
                ds.append(local[j]); order.append(('c', j))
    return ds, order


def crossing_width(n, clauses, order):
    """For this encoding cut rank equals number of crossing variables."""
    inc = [set() for _ in range(n)]
    for j, c in enumerate(clauses):
        for lit in c:
            inc[abs(lit)-1].add(j)
    pv, pc, width = set(), set(), 0
    for kind, j in order:
        (pv if kind == 'v' else pc).add(j)
        width = max(width, sum(bool((inc[v] - pc) if v in pv else (inc[v] & pc))
                               for v in range(n)))
    return width


def sat_count_ref(n, clauses):
    return sum(all(any(bool(a >> (abs(l)-1) & 1) == (l > 0) for l in c)
                   for c in clauses) for a in range(1 << n))


def chain_reference(n, clauses):
    # Independent order-two Markov DP on actual truth values.
    states = {(a,b): 1 for a,b in product(range(2),repeat=2)}
    for c in clauses:
        nxt = defaultdict(int)
        for (a,b), count in states.items():
            for d in range(2):
                if any(bool(x) == (l > 0) for x,l in zip((a,b,d),c)):
                    nxt[b,d] += count
        states = nxt
    return sum(states.values())


def main():
    rng = Random(1072026)
    start = perf_counter()
    for _ in range(5000):
        n = rng.randrange(1,7)
        ds = [rng.sample(range(32),rng.randrange(1,6)) for _ in range(n)]
        r = rng.randrange(32)
        ans, _, _ = exact_count(ds,r)
        ref = sum(parity_sum(xs)==r for xs in product(*ds))
        assert ans==ref
    print('5000 randomized XOR-domain counts matched exhaustive enumeration',flush=True)
    for _ in range(1000):
        n = rng.randrange(3,10)
        cs = [[v*rng.choice([-1,1]) for v in rng.sample(range(1,n+1),3)]
              for _ in range(rng.randrange(1,18))]
        ds, order = sat_domains(n,cs)
        ans,w,_ = exact_count(ds)
        assert ans==sat_count_ref(n,cs)
        assert w==crossing_width(n,cs,order)
    print('1000 randomized 3-SAT counts and cut-rank identities matched',flush=True)
    print('small random tests elapsed seconds:',round(perf_counter()-start,6),flush=True)
    for n in (20,100,500):
        cs = [[v*rng.choice([-1,1]) for v in range(j,j+3)] for j in range(1,n-1)]
        ds,order = sat_domains(n,cs)
        start=perf_counter();ans,w,peak=exact_count(ds);elapsed=perf_counter()-start
        assert ans==chain_reference(n,cs) and w==crossing_width(n,cs,order)
        print(f'chain n={n} clauses={len(cs)} rank={w} peak={peak} count={ans} seconds={elapsed:.6f}',flush=True)
    n=12;cs=list(combinations(range(1,n+1),3));ds,order=sat_domains(n,cs)
    start=perf_counter();ans,w,peak=exact_count(ds);elapsed=perf_counter()-start
    assert ans==1+n+comb(n,2) and w==crossing_width(n,cs,order)
    print(f'dense n={n} clauses={len(cs)} rank={w} peak={peak} count={ans} seconds={elapsed:.6f}',flush=True)


if __name__=='__main__':main()
