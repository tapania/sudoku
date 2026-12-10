"""Generalizations and independent checks of the positive oracle."""
from linear_oracle import *
import numpy as np


def allcounts(w,d):
    a=np.zeros(1<<d,dtype=np.float64)
    for v,n in w.items():a[v]=float(n)
    m=a.sum();b=a.copy()
    for k in range(d):
        z=b.reshape(-1,2,1<<k);x=z[:,0,:].copy();y=z[:,1,:].copy();z[:,0,:]=x+y;z[:,1,:]=x-y
    return (m-b)/2


def dynamic():
    rng=Random(519);d=17;maps=[];I=tuple(1<<j for j in range(d))
    for i in range(1,d):
        a=list(I);a[0]^=1<<i;maps.append((I,tuple(a)))
    # Four additional binary decisions mix the previous affine directions.
    for _ in range(4):
        step=[]
        for a in range(2):
            M=list(I)
            for i in range(3*d):
                j,k=rng.sample(range(d),2);M[j]^=M[k]
            step.append(tuple(M))
        maps.append(tuple(step))
    t=perf_counter();tables,stats=compile_oracle(maps,1,F(1,2),F(1,100),rng);elapsed=perf_counter()-t
    # Independent exact state distribution, with no sparsification.
    w={1:1};errors=[]
    for step,tab in zip(maps,tables[1:]):
        u=Counter()
        for v,c in w.items():
            for M in step:
                x=apply(v,M)
                if x:u[x]+=c
        w=u
        exact=allcounts(w,d);est=allcounts(tab[0],d)*float(tab[1]);pos=exact>0
        assert np.all(np.abs(est[~pos])<1e-8)
        errors.append(float(max(abs(est[pos]/exact[pos]-1))) if np.any(pos) else 0.)
    q=0b11010010110100101;assert query(tables[-1],q)>0
    for _ in range(32):
        p=backward_sample(maps,tables,q,rng);assert p is not None and dot(evaluate(maps,1,p),q)
    print('dynamic width17, 20 binary choices, 2^20 paths; sparse stages',sum(s['draws']>0 for s in stats),'final exact/retained states',len(w),len(tables[-1][0]),'max all-query relative error over all stages',round(max(errors),6),'final error',round(errors[-1],6),'32 valid backward draws; compile seconds',round(elapsed,4),flush=True)
    print('per-stage rows/retained',[(s['rows'],s['kept']) for s in stats],flush=True)


def xor_poly(cl,n):
    """P(x,y) = XOR_i y_i * [clause i false]. Sparse squarefree ANF."""
    out=set()
    for i,c in enumerate(cl):
        g={0}
        for var,positive in c:
            # Positive literal x is false at x=0: factor 1+x.
            f=(0,1<<var) if positive else (1<<var,)
            h=set()
            for a in g:
                for b in f:
                    z=a|b
                    if z in h:h.remove(z)
                    else:h.add(z)
            g=h
        for a in g:
            z=a|(1<<(n+i));out.symmetric_difference_update({z})
    return sorted(out)


def hardness_tests():
    rng=Random(8402)
    for _ in range(300):
        n=rng.randrange(1,7);m=rng.randrange(1,6)
        cl=[[(i,rng.randrange(2)) for i in rng.sample(range(n),rng.randrange(1,min(3,n)+1))] for j in range(m)]
        terms=xor_poly(cl,n);D=len(terms);allv=(1<<D)-1;maps=[]
        for j in range(n+m):
            off=tuple((1<<i) if not t>>j&1 else 0 for i,t in enumerate(terms));on=tuple(1<<i for i in range(D));maps.append((off,on))
        sat=sum(all(any(((x>>i)&1)==p for i,p in c) for c in cl) for x in range(1<<n))
        # Diagonal linear program accepts exactly nonzero parity-polynomial values.
        wt=sum(dot(evaluate(maps,allv,tuple((x>>i)&1 for i in range(n+m))),allv) for x in range(1<<(n+m)))
        assert wt==(1<<(m-1))*((1<<n)-sat)
        assert D<=8*m
    print('300 sparse-polynomial #SAT count reductions verified',flush=True)

if __name__=='__main__':hardness_tests();dynamic()
