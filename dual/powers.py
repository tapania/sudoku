"""Frobenius power saturation of observable subspaces and cached component fusion."""
from compiler import *
from math import comb
from functools import lru_cache

def atoms(U,m):
    groups={};rows=list(U)
    for i in range(m):
        t=sum(((x>>i)&1)<<j for j,x in enumerate(rows))
        if t:groups[t]=groups.get(t,0)|(1<<i)
    return Basis(groups.values())

def power(U,t,m):
    if not t:return Basis([(1<<m)-1])
    closure=atoms(U,m);k=(len(closure)+1).bit_length()-1
    if t>=k:return closure
    V=Basis([(1<<m)-1]);B=U
    while t:
        if t&1:V=mul(V,B)
        t>>=1
        if t:B=mul(B,B)
    return V

class Cached:
    def __init__(self):self.cache={}
    def __call__(self,p):
        st=Counter();groups=Counter();spaces={}
        for C in components(p):
            idx={v:i for i,v in enumerate(C)};masks=tuple(tuple(p.masks[v]) for v in C);edges=tuple((idx[u],idx[v],tuple(r)) for u,v,r in p.edges if u in idx and v in idx)
            key=p.m,masks,edges
            if key not in self.cache:
                sub=Problem(p.m,masks,edges);b,_,s=sub.discover(3);self.cache[key]=b.canonical();st.update(s);st['cache_misses']+=1
            else:st['cache_hits']+=1
            canon=self.cache[key];groups[canon]+=1;st['components']+=1
            if canon not in spaces:spaces[canon]=Basis(canon)
        z=Basis([p.all]);st['groups']+=len(groups)
        for key,t in groups.items():
            z=mul(z,power(spaces[key],t,p.m));st['power_fusions']+=1
            if not len(z):break
        # All values are certified in the span of actual signatures, but this
        # fast backend does not attach actual full suffix witnesses to atoms.
        return z,[],dict(st)

def tests():
    rng=Random(13981);checks=0
    for _ in range(1500):
        m=rng.randrange(1,33);U=Basis(rng.getrandbits(m) for _ in range(rng.randrange(0,10)));V=Basis([(1<<m)-1]);C=atoms(U,m);k=(len(C)+1).bit_length()-1
        for t in range(1,9):
            V=mul(V,U);assert V.canonical()==power(U,t,m).canonical();checks+=1
            if t>=k:assert V.canonical()==C.canonical()
    print('random exact subspace power checks',checks,flush=True)
    for r in range(1,9):
        m=(1<<r)-1;U=Basis(sum(((x>>i)&1)<<j for j,x in enumerate(range(1,1<<r))) for i in range(r));V=U
        for k in range(1,r+1):
            assert len(V)==sum(comb(r,d) for d in range(1,k+1));V=mul(V,U)
        print('sharp power bound',r,'nonzero types',m,'stabilization',r,flush=True)
    # Distinct internal constraints may produce the same signature space.
    for _ in range(500):
        n=rng.randrange(1,7);p=random_problem(rng,n,rng.randrange(1,9),2);B,_,_=Cached()(p);assert B.canonical()==p.exact().canonical()
    print('500 exact cached component checks',flush=True)
    for n in (8,32,128,512):
        e=[]
        for i in range(n):e.extend(((2*i,2*i+1,[1,2]),(2*i+1,2*n+i,[1,2]),(2*i,2*n+i,[3,1])))
        g=Problem(1,[[1,1]]*(3*n),e);t=perf_counter();cached=Cached();maps,w,s=compile_direct(g,list(range(3*n)),cached);assert count(maps)==1 and max(w)==1 and s['peak_candidates']<=2
        print('cached unique triangles',n,'old rank >= 2^'+str(n),'width',max(w),'cache misses',s['cache_misses'],'cache hits',s['cache_hits'],'power fusions',s['power_fusions'],'seconds',round(perf_counter()-t,5),flush=True)
    # Many copies of a dense observable subspace with 255 nonzero types.
    r=8;m=(1<<r)-1;U=Basis(sum(((x>>i)&1)<<j for j,x in enumerate(range(1,1<<r))) for i in range(r));t=perf_counter();V=power(U,10**9,m);assert len(V)==m
    print('billion identical independent spaces, rank',r,'->',len(V),'seconds',round(perf_counter()-t,6),flush=True)
if __name__=='__main__':tests()
