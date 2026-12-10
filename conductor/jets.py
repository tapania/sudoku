"""Characteristic-two multiplicity jets for XOR-domain distributions."""
from random import Random
from itertools import combinations
from collections import Counter


def transform(a,n):
    """X^v=(1+Y)^v with Y_j^2=0: superset zeta transform (self-inverse)."""
    a=a[:]
    for i in range(n):
        for s in range(1<<n):
            if not (s>>i&1): a[s]^=a[s|1<<i]
    return a


def multiply(a,b,n):
    c=[0]*(1<<n)
    for s,x in enumerate(a):
        if x:
            free=((1<<n)-1)^s
            t=free
            while True:
                c[s|t]^=b[t]
                if t==0:break
                t=(t-1)&free
    return c


def jet(domain,n):
    a=[0]*(1<<n)
    for d in domain:a[d]^=1
    return transform(a,n)


def order(a,n):return min((i.bit_count() for i,c in enumerate(a) if c),default=n+1)


def stabilizer(D):
    D=set(D); b=next(iter(D))
    return [h for h in (x^b for x in D) if {x^h for x in D}==D]


def count(ds):
    a=Counter({0:1})
    for D in ds:
        c=Counter()
        for x,m in a.items():
            for d in D:c[x^d]+=m
        a=c
    return a


def main():
    rng=Random(20261210); strict=equal=zero=0
    for _ in range(3000):
        n=rng.randrange(1,8);ds=[rng.sample(range(1<<n),rng.randrange(1,min(10,1<<n)+1)) for _ in range(rng.randrange(1,6))]
        js=[jet(d,n) for d in ds];ords=[order(j,n) for j in js];p=[1]+[0]*((1<<n)-1)
        for j in js:p=multiply(p,j,n)
        c=count(ds);parity=[c[x]&1 for x in range(1<<n)]
        assert transform(p,n)==parity
        if sum(ords)>n:assert not any(parity);strict+=1
        if sum(ords)==n:
            equal+=1; q=[1]+[0]*((1<<n)-1)
            for j,o in zip(js,ords):q=multiply(q,[a if i.bit_count()==o else 0 for i,a in enumerate(j)],n)
            assert all(x==q[-1] for x in parity);zero+=not q[-1]
    print('3000 random cases: exact jet transform and XOR convolution agree')
    print(f'order sum > n: {strict}; equality: {equal}; equality with zero top term: {zero}')
    # Discover nonlinear domains with no stabilizers and no vanishing pair product,
    # but a vanishing triple product. All three are full affine rank 4.
    candidates=[]
    for d in combinations(range(16),6):
        j=jet(d,4)
        if order(j,4)==2 and len(stabilizer(d))==1:candidates.append((d,j))
    from conductor import insert
    def rank(d):
        b={}
        for x in d:insert(b,x^d[0])
        return len(b)
    candidates=[(d,j) for d,j in candidates if rank(d)==4]
    for (a,ja),(b,jb),(c,jc) in combinations(candidates,3):
        if all(any(multiply(x,y,4)) for x,y in [(ja,jb),(ja,jc),(jb,jc)]):
            assert not any(multiply(multiply(ja,jb,4),jc,4)); counts=count([a,b,c]);assert all(v%2==0 for v in counts.values())
            print('nonlinear full-rank trivial-stabilizer witness:',a,b,c)
            print('all pair products nonzero; triple parity zero; actual counts:',[counts[i] for i in range(16)])
            break
    else:raise AssertionError('no witness')

if __name__=='__main__':main()
