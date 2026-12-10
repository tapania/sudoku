"""Layered exact support and positive code-sparsifier approximation.
Mathematical probability statements assume ideal independent random bits;
Random seeds here are only reproducibility. No solution enumeration in DP.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from bisect import bisect_right
from itertools import product
from random import Random
from math import ceil
from time import perf_counter


def reduce(v, basis):
    while v:
        h = v.bit_length()-1
        if h not in basis: break
        v ^= basis[h]
    return v


def layer_assign(items, cap=None):
    """items in priority order, (occurrence ID, vector). Nested spans allow
    binary search for first non-spanning layer. Return (ID, layer index)."""
    bases=[]; out=[]
    for i,v in items:
        if not v: continue
        lo,hi=0,len(bases)
        while lo<hi:
            mid=(lo+hi)//2
            if reduce(v,bases[mid])==0:lo=mid+1
            else:hi=mid
        if cap is not None and lo>=cap: continue
        if lo==len(bases):bases.append({})
        x=reduce(v,bases[lo]);assert x
        bases[lo][x.bit_length()-1]=x
        out.append((i,lo+1))
    return out, len(bases[0]) if bases else 0


def sat_rows(rows,K):
    keep,_=layer_assign(((i,v) for i,(v,path) in enumerate(rows)),K)
    return [rows[i] for i,l in keep]


def dot(x,y):return (x&y).bit_count()&1

def apply(v,M):
    out=0
    while v:
        b=v&-v;out^=M[b.bit_length()-1];v^=b
    return out

def adj(q,M):return sum(dot(q,c)<<i for i,c in enumerate(M))

def exact_layers(maps,v0,K):
    rows=[(v0,())];peak=1
    for step in maps:
        rows=sat_rows([(apply(v,M),path+(a,)) for v,path in rows for a,M in enumerate(step)],K)
        peak=max(peak,len(rows))
    return rows,peak


def ceil_log2(q):
    k=max(0,q.numerator.bit_length()-q.denominator.bit_length())
    return k if (1<<k)>=q else k+1

def sparsify(weights,eps,delta,rng):
    """Positive integer relative weights; global rational scale is separate.
    Sort by decreasing weight, use layer sensitivities 1/l. Sample exactly
    from the dyadic-envelope proposal using integer tickets and rejection.
    The theoretical sampler is capped at logarithmically many retries; the
    reproducible prototype retries until acceptance (expected <=2 attempts).
    """
    assert 0<eps<1 and 0<delta<1
    rows=sorted((v for v,w in weights.items() if v and w>0),key=lambda v:(-weights[v],v))
    if not rows:return {},F(1),{'rows':0,'kept':0,'rank':0,'layers':0,'draws':0,'S':0.}
    lay,d=layer_assign(((i,v) for i,v in enumerate(rows)))
    ell=[0]*len(rows)
    for i,l in lay:ell[i]=l
    hist=Counter(ell);S=sum((F(n,l) for l,n in hist.items()),F(0));m=len(rows)
    # ln(2*2^d/delta) <= d + ceil(log2(2/delta)). Conservative integer bound.
    t=ceil(3*S*(d+ceil_log2(F(2)/delta))/(eps*eps))
    stats={'rows':m,'kept':m,'rank':d,'layers':max(ell),'draws':0,'S':float(S)}
    if t>=m:return {v:weights[v] for v in rows},F(1),stats
    B=max(ell).bit_length()-1;tot=0;cdf=[]
    for l in ell:
        tot+=1<<(B-(l.bit_length()-1));cdf.append(tot)
    cnt=Counter()
    for _ in range(t):
        while True:
            i=bisect_right(cdf,rng.randrange(tot));l=ell[i]
            if rng.randrange(l)<1<<(l.bit_length()-1):cnt[i]+=1;break
    out={rows[i]:weights[rows[i]]*ell[i]*n for i,n in cnt.items()}
    stats.update(kept=len(out),draws=t)
    return out,S/t,stats


def compile_oracle(maps,v0,eps,delta,rng):
    tables=[({v0:1},F(1))];stats=[]
    for step in maps:
        a,sc=tables[-1];b=Counter()
        for v,w in a.items():
            for M in step:
                x=apply(v,M)
                if x:b[x]+=w
        out,scale,st=sparsify(b,eps,delta,rng);tables.append((out,sc*scale));stats.append(st)
    return tables,stats


def query(table,q):
    w,s=table
    return s*sum(n for v,n in w.items() if dot(v,q))


def backward_sample(maps,tables,q,rng):
    path=[]
    for i in reversed(range(len(maps))):
        w,sc=tables[i];qs=[adj(q,M) for M in maps[i]]
        vals=[sum(n for v,n in w.items() if dot(v,z)) for z in qs];tot=sum(vals)
        if not tot:return None
        j=rng.randrange(tot)
        for a,n in enumerate(vals):
            if j<n:break
            j-=n
        path.append(a);q=qs[a]
    return tuple(reversed(path))


def evaluate(maps,v,path):
    for step,a in zip(maps,path):v=apply(v,step[a])
    return v


def tests():
    rng=Random(8921);checks=0
    # Include duplicate row vectors and zero, different identities.
    for _ in range(1200):
        d=rng.randrange(1,9);vs=[rng.randrange(1<<d) for j in range(rng.randrange(0,100))];K=rng.randrange(1,7)
        keep,r=layer_assign(enumerate(vs),K);assert len(keep)<=K*r
        for q in range(1<<d):
            assert min(K,sum(dot(v,q) for v in vs))==min(K,sum(dot(vs[i],q) for i,l in keep));checks+=1
    print('1200 layer families;',checks,'all-query saturated comparisons',flush=True)
    checks=0
    for _ in range(1000):
        d=rng.randrange(1,7);n=rng.randrange(1,8);v0=rng.randrange(1<<d);maps=[[tuple(rng.randrange(1<<d) for i in range(d)) for a in range(rng.randrange(2,4))] for j in range(n)]
        paths=list(product(*(range(len(x)) for x in maps)));ref=[(evaluate(maps,v0,p),p) for p in paths];K=rng.randrange(1,5)
        rows,pk=exact_layers(maps,v0,K);assert pk<=K*d
        for q in range(1<<d):
            assert min(K,sum(dot(v,q) for v,p in ref))==min(K,sum(dot(v,q) for v,p in rows));checks+=1
        assert len({p for v,p in rows})==len(rows)
    print('1000 linear branching programs;',checks,'all-query saturated comparisons',flush=True)
    # Exponentially many distinct prefix vectors, no equality-based merging.
    d=101;maps=[]
    for i in range(1,d):
        I=tuple(1<<j for j in range(d));A=list(I);A[0]^=1<<i;maps.append((I,tuple(A)))
    t=perf_counter();rows,pk=exact_layers(maps,1,2)
    assert len(rows)<=2*d
    for _ in range(1000):
        q=rng.randrange(1<<d);expected=0 if q==0 else 2
        assert min(2,sum(dot(v,q) for v,p in rows))==expected
    print('100-bit affine branching:',2**100,'distinct vectors, retained',len(rows),'peak',pk,'seconds',round(perf_counter()-t,4),flush=True)
    # Weighted layer importance bound, all possible queries, exact rationals.
    count=0
    for _ in range(250):
        d=rng.randrange(1,7);w={v:rng.randrange(1,100) for v in rng.sample(range(1,1<<d),rng.randrange(1,1<<d))};rows=sorted(w,key=lambda v:(-w[v],v));ls,_=layer_assign(enumerate(rows));
        for q in range(1<<d):
            Fq=sum(w[v] for v in rows if dot(v,q))
            for i,l in ls:
                if dot(rows[i],q):assert w[rows[i]]*l<=Fq;count+=1
    print('250 weighted families;',count,'sensitivity inequalities',flush=True)
    # Test the complete backward sampler on small exact-enumerable programs.
    for _ in range(100):
        d=rng.randrange(2,6);n=rng.randrange(2,7);v0=rng.randrange(1,1<<d);q=rng.randrange(1<<d);maps=[[tuple(rng.randrange(1<<d) for i in range(d)) for a in range(2)] for j in range(n)]
        S=[p for p in product(range(2),repeat=n) if dot(evaluate(maps,v0,p),q)];tables,st=compile_oracle(maps,v0,F(1,4),F(1,100),rng);assert query(tables[-1],q)==len(S)
        for j in range(20):
            p=backward_sample(maps,tables,q,rng);assert (p in S) if S else p is None
    print('100 full small count/sampling programs; 2000 backward draws verified',flush=True)
    # Force actual sparsification and verify every query via a Walsh transform.
    import numpy as np
    def allcounts(w,d):
        a=np.zeros(1<<d,dtype=np.float64)
        for v,n in w.items():a[v]=float(n)
        m=a.sum();b=a.copy()
        for k in range(d):
            z=b.reshape(-1,2,1<<k);x=z[:,0,:].copy();y=z[:,1,:].copy();z[:,0,:]=x+y;z[:,1,:]=x-y
        return (m-b)/2
    d=16;w={v:rng.randrange(1,5) for v in range(1,1<<d)};t=perf_counter();a,scale,st=sparsify(w,F(1,2),F(1,100),rng);assert st['draws']>0
    exact=allcounts(w,d);est=allcounts(a,d)*float(scale);err=max(abs(est[1:]/exact[1:]-1));assert err<=.5 and est[0]==0
    print('actual weighted sparsifier',st,'all 65536 queries; max relative error',round(float(err),6),'seconds',round(perf_counter()-t,4),flush=True)
if __name__=='__main__':tests()
