"""Integer saturation at prime 2. Sound at every precision."""
from collections import Counter
from pathlib import Path
import sys

def insert(p,x):
    while x:
        h=x.bit_length()-1
        if h in p:x^=p[h]
        else:p[h]=x;return True
    return False

def rank(xs):
    p={}
    for x in xs:insert(p,x)
    return len(p)

def parity_rows(groups):return [1|sum(1<<(j+1) for j in g) for g in groups]

def lift4(rows):
    piv={};even=[]
    for lo in rows:
        hi=lo&1 # constant -1 = 3 mod4
        while lo:
            h=lo.bit_length()-1
            if h not in piv:piv[h]=(lo,hi);break
            l,r=piv[h]
            hi^=r^((lo&l) if ((hi^r)>>h)&1 else ((~lo)&l));lo^=l
        else:even.append(hi)
    p={}
    for l,h in piv.values():insert(p,l)
    old=len(p)
    for h in even:insert(p,h)
    return list(p.values()),len(p)-old

def saturate(rows,n,bits=64):
    import numpy as np
    assert 1<=bits<=64
    a=np.zeros((len(rows),n+1),dtype=np.uint64)
    for i,r in enumerate(rows):
        a[i,0]=np.uint64(0xffffffffffffffff) if r&1 else 0
        for x in range(1,n+1):
            if r>>x&1:a[i,x]=1
    p={};t=0;levels=Counter()
    if bits<64:a&=np.uint64((1<<bits)-1)
    while len(a) and bits:
        odd=np.argwhere(a&1)
        if not len(odd):
            if not np.any(a):break
            a>>=np.uint64(1);bits-=1;t+=1;continue
        i,j=map(int,odd[0]);v=a[i].copy();c=int(v[j]);v*=np.uint64(pow(c,-1,1<<bits));
        if bits<64:v&=np.uint64((1<<bits)-1)
        x=sum(int(y&np.uint64(1))<<k for k,y in enumerate(v));assert insert(p,x);levels[t]+=1
        a=np.delete(a,i,axis=0);a-=a[:,j,None]*v
        if bits<64:a&=np.uint64((1<<bits)-1)
    return list(p.values()),levels

def exact_saturate(rows,n,bits=None):
    if bits is None:bits=(n+1)*(n+1).bit_length()+1
    mod=1<<bits;mask=mod-1
    a=[[(r>>j)&1 if j else (mask if r&1 else 0) for j in range(n+1)] for r in rows]
    p={};levels=Counter();t=0
    while a and bits:
        ij=next(((i,j) for i,v in enumerate(a) for j,x in enumerate(v) if x&1),None)
        if ij is None:
            if not any(map(any,a)):break
            a=[[x>>1 for x in v] for v in a];bits-=1;t+=1;mod>>=1;mask=mod-1;continue
        i,j=ij;v=a.pop(i);inv=pow(v[j],-1,mod);v=[x*inv&mask for x in v]
        x=sum((y&1)<<k for k,y in enumerate(v));assert insert(p,x);levels[t]+=1
        a=[[(x-u[j]*y)&mask for x,y in zip(u,v)] for u in a]
    return list(p.values()),levels

def valid(word,rows):return all((word&r).bit_count()%2==0 for r in rows)

def selftest():
    import random
    import sympy as sp
    rng=random.Random(9341);improved=contrad=0
    for z in range(1000):
        n=rng.randrange(1,11);gs=[rng.sample(range(n),rng.randrange(1,n+1)) for _ in range(rng.randrange(1,14))];rows=parity_rows(gs)
        p,gain=lift4(rows);full,levels=exact_saturate(rows,n);fast,lev=saturate(rows,n)
        assert rank(p)>=rank(rows) and rank(full)==rank(fast) and rank(full+p)==rank(full)
        if z<120:assert rank(full)==sp.Matrix([[-1]+[int(j in g) for j in range(n)] for g in gs]).rank()
        for w in range(1<<n):
            if all(sum(w>>j&1 for j in g)==1 for g in gs):assert valid((w<<1)|1,full) and valid((w<<1)|1,p)
        improved+=gain>0;contrad+=rank(full+[1])==rank(full)
    print('1000 exact modular comparisons; 120 rational rank checks; all exact witnesses checked; gain4',improved,'constant contradictions',contrad,flush=True)

def projective(q,poly):
    def mul(a,b):
        s=0
        while b:
            if b&1:s^=a
            a<<=1
            if a&q:a^=poly
            b>>=1
        return s
    pts=[(1,a,b) for a in range(q) for b in range(q)]+[(0,1,a) for a in range(q)]+[(0,0,1)]
    return [[i for i,p in enumerate(pts) if not (mul(p[0],l[0])^mul(p[1],l[1])^mul(p[2],l[2]))]+[len(pts)] for l in pts],len(pts)+1

def geometry(paths):
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'joint'))
    from projections import candidates,closure,ALL
    from joint import system
    import time
    for path in paths:
        data=[]
        for s in Path(path).read_text().splitlines():
            if s.startswith('#'):continue
            grid=[int(c) if c not in '.0' else 0 for c in s.strip()];b=grid.count(0);rr=candidates(3,grid)
            if rr is None:continue
            rr=closure(b,rr,ALL)
            if rr is None:continue
            _,gs,_=system(b,rr,False);rows=parity_rows(gs);m=len(rr);r=rank(rows);a,gain=lift4(rows);t=time.perf_counter();p,levels=saturate(rows,m);dt=time.perf_counter()-t
            data.append((m-r,gain,len(p)-r,dt));print(Path(path).name,len(data),data[-1],flush=True)
        print('SUMMARY',Path(path).name,len(data),Counter(x[1] for x in data),Counter(x[2] for x in data),'seconds',sum(x[3] for x in data),flush=True)

if __name__=='__main__':
    selftest()
    for q,poly in [(2,3),(4,7),(8,11),(16,19)]:
        gs,n=projective(q,poly);rs=parity_rows(gs);p,g=lift4(rs);a,levels=saturate(rs,n);print('projective',q,n,'d2',n-rank(rs),'d4',n-len(p),'dsat',n-len(a),'levels',dict(levels),flush=True)
    if len(sys.argv)>1:geometry(sys.argv[1:])
