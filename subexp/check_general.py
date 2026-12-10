"""Independent generalized row/column/box solver and larger-board tests."""
from subexp import *
from random import Random
from time import perf_counter
from collections import Counter
rng=Random(62012)

def valid(n,g):
    s=n*n;want=set(range(1,s+1))
    return all(set(g[i*s:(i+1)*s])==want and set(g[i::s])==want for i in range(s)) and all(set(g[r*s+c] for r in range(i,i+n) for c in range(j,j+n))==want for i in range(0,s,n) for j in range(0,s,n))

def reference(n,grid,K):
    s=n*n;allv=(1<<s)-1;R=[0]*s;C=[0]*s;B=[0]*s;a=grid.copy();out=[]
    def box(i,j):return (i//n)*n+j//n
    for k,d in enumerate(a):
        if d:
            r,c=divmod(k,s);b=box(r,c);p=1<<(d-1)
            if p&(R[r]|C[c]|B[b]):return []
            R[r]|=p;C[c]|=p;B[b]|=p
    def dfs():
        if len(out)==K:return
        best=None;nb=s+1
        for i,d in enumerate(a):
            if d:continue
            r,c=divmod(i,s);b=box(r,c);mask=allv&~(R[r]|C[c]|B[b]);nn=mask.bit_count()
            if not nn:return
            if nn<nb:
                best=(i,r,c,b,mask);nb=nn
                if nn==1:break
        if best is None:out.append(tuple(a));return
        i,r,c,b,mask=best
        while mask and len(out)<K:
            p=mask&-mask;mask^=p;a[i]=p.bit_length();R[r]|=p;C[c]|=p;B[b]|=p
            dfs();R[r]^=p;C[c]^=p;B[b]^=p;a[i]=0
    dfs();return out

for n in (3,4,5):
    s=n*n;N=s*s;start=perf_counter();count=Counter();mx=0;test=0
    for j in range(40):
        perm=list(range(1,s+1));rng.shuffle(perm);g=[perm[(r*n+r//n+c)%s] for r in range(s) for c in range(s)];assert valid(n,g)
        for k in rng.sample(range(N),rng.randint(2,6 if j<10 else min(N,30))):g[k]=0
        if j%5==0:g[rng.randrange(N)]=rng.randrange(1,s+1)
        ref=reference(n,g,2);got=solve(n,g,2,default_ell(g.count(0)));count[len(ref)]+=1
        assert len(ref)==len(got) and all(valid(n,x) and all(not a or a==b for a,b in zip(g,x)) for x in got)
        if j<10:
            # Most near-complete profiles have no free bits, so test full pipeline.
            out=theorem_pipeline(n,g,2);assert len(ref)==len(out) and all(valid(n,x) and all(not a or a==b for a,b in zip(g,x)) for x in out);test+=1
        obj=sudoku(n,g)
        if obj is not None:
            h,_,_=obj;assert h.u==4*g.count(0) and h.M<=g.count(0)*min(s,g.count(0));mx=max(mx,h.M)
    print(f'{s}x{s}: 40 generalized checks {dict(count)}, {test} full CSP pipeline, max rows {mx}, seconds {perf_counter()-start:.4f}')
