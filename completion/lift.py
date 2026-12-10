"""2-adic Frobenius correction: exact counts modulo 2**k.
Reference implementation, not a speed claim. Sparse signed integer group algebra.
"""
from collections import defaultdict
from random import Random
from itertools import product

def add(a,b,scale=1):
    r=dict(a)
    for x,c in b.items():r[x]=r.get(x,0)+scale*c
    return {x:c for x,c in r.items() if c}

def mul(a,b):
    r=defaultdict(int)
    for x,c in a.items():
        for y,d in b.items():r[x^y]+=c*d
    return {x:c for x,c in r.items() if c}

def shift(p,h):return {x^h:c for x,c in p.items()}

def coefficient(ps,t,mod):
    p={0:1}
    for q in ps:
        p={x:v%mod for x,v in mul(p,q).items() if v%mod}
    return p.get(t,0)

def gauge_lift(ps,i,j,h,t,k):
    """PQ = P(Q-X^h P) + 2 X^h(P²/2), exact mod 2**k.
    Each correction term uses one less bit of precision. The main term
    still needs exact computation; this routine intentionally exposes it.
    """
    assert i!=j and k>=1
    p,q=ps[i],ps[j];assert sum(p.values())%2==0
    pp=mul(p,p);assert all(v%2==0 for v in pp.values())
    main=list(ps);main[j]=add(q,shift(p,h),-1)
    other=[a for l,a in enumerate(ps) if l not in (i,j)]
    corr=shift({x:v//2 for x,v in pp.items()},h)
    return (coefficient(main,t,1<<k)+2*coefficient(other+[corr],t,1<<(k-1)))%(1<<k)

def tests():
    rng=Random(25501);cases=0
    for _ in range(4000):
        n=rng.randrange(1,7);ps=[]
        for j in range(rng.randrange(2,7)):
            p={x:rng.randrange(-3,4) for x in rng.sample(range(1<<n),rng.randrange(1,min(9,1<<n)+1))}
            ps.append({x:c for x,c in p.items() if c})
        if sum(ps[0].values())%2:ps[0]=add(ps[0],{0:1})
        h,t=rng.randrange(1<<n),rng.randrange(1<<n);k=rng.randrange(1,9)
        assert gauge_lift(ps,0,1,h,t,k)==coefficient(ps,t,1<<k)
        cases+=1
    # Two equal even binary factors have zero parity but positive exact count.
    for k in range(1,7):assert gauge_lift([{0:1,1:1}]*2,0,1,0,0,k)==2%(1<<k)
    print(f'{cases} signed integer gauge-lift trials, moduli 2 through 256: passed')

if __name__=='__main__':tests()
