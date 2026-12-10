"""Exact rank-budget modular inclusion-exclusion and quadratic Gauss sums.
A residue of zero is not UNSAT unless an independent rigorous upper bound
is below the modulus. All work caps return UNKNOWN (raise Limit).
"""
from separator import *
from math import comb

def aff_insert(p,e):
    v=e>>1;t=e&1
    ok,z=insert(p,v,t)
    return ok or not z

def puncture_mod(flats,d,t,cap=1000000):
    # Count assignments avoiding all affine flats, modulo 2^t.
    # Rank of intersection <= rank(current)+sum remaining ranks.
    # A sharper bound uses combined suffix span. Both ignore RHS safely.
    assert t>=1
    flats=[tuple(f) for f in flats];m=len(flats);threshold=d-t+1;mod=1<<t;st=dict(nodes=0,leaves=0,rank_prunes=0,inconsistent=0)
    suffix=[[] for _ in range(m+1)]
    for i in range(m-1,-1,-1):suffix[i]=basis([e>>1 for e in flats[i]]+suffix[i+1])
    if len(suffix[0])<threshold:return 0,dict(st,rank_prunes=1)
    def go(i,p,sign):
        st['nodes']+=1
        if st['nodes']>cap:raise Limit('arithmetic node cap')
        if len(p)+len(suffix[i])<threshold:st['rank_prunes']+=1;return 0
        if i==m:
            if len(p)<threshold:st['rank_prunes']+=1;return 0
            st['leaves']+=1;return sign*(1<<(d-len(p)))
        # If the combined suffix cannot reach rank threshold, prune.
        if len(p)<threshold and len(p)+len(suffix[i])>=threshold:
            P=dict(p)
            if len(P)+len(suffix[i])-threshold<4:
                for v in suffix[i]:insert(P,v)
                if len(P)<threshold:st['rank_prunes']+=1;return 0
        P=dict(p)
        if all(aff_insert(P,e) for e in flats[i]):a=go(i+1,P,-sign)
        else:st['inconsistent']+=1;a=0
        return (a+go(i+1,p,sign))%mod
    return go(0,{},1)%mod,st

def gauss(q,d):
    """Sum (-1)^q over all 2^d assignments by hyperbolic pair elimination.
    q is a set of monomial masks, possibly constant 0. No enumeration."""
    q=set(q);n=d;scale=0
    while True:
        m=next((m for m in q if m.bit_count()==2),None)
        if m is None:
            if any(q-{0}):return 0
            return (-1 if 0 in q else 1)<<(scale+n)
        x=m&-m;y=m^x;L=set();M=set();Q=set()
        for a in q:
            if a==m:continue
            if a&x:L.add(a^x)
            elif a&y:M.add(a^y)
            else:Q.add(a)
        # sum_{x,y} (-1)^(xy+xL+yM+Q)=2(-1)^(LM+Q)
        q=Q^prod(L,M);scale+=1;n-=2

def polar_rank(q,d):
    rows=[0]*d
    for a in q:
        if a.bit_count()==2:
            x=a&-a;y=a^x;rows[x.bit_length()-1]^=y;rows[y.bit_length()-1]^=x
    return len(basis(rows))

def quadratic_mod(qs,d,t,cap=1000000):
    """Exact character sum modulo 2^t after dividing by 2^rank(qs).
    Low-polar-rank character sums vanish at requested precision. Rank
    subadditivity supplies a cheap safe upper bound before Gauss evaluation."""
    mon=sorted(set().union(*qs)) if qs else [];idx={m:i for i,m in enumerate(mon)};P={}
    orig=[]
    for q in qs:
        if insert(P,sum(1<<idx[m] for m in q))[0]:orig.append(q)
    qs=orig;r=len(qs)
    if 0 in idx and idx[0] in P and P[idx[0]][0]==1<<idx[0]:return 0,dict(rank=r,nodes=0,gauss=0,prunes=0)
    # Keep the original basis when independent: preserves low rank generators.
    # Caller can pass a deliberately low-rank basis, so reduce only dependencies.
    ranks=[polar_rank(q,d)//2 for q in qs];threshold=d-r-t+1;mod=1<<(r+t);suffix=[0]*(r+1)
    for i in range(r-1,-1,-1):suffix[i]=suffix[i+1]+ranks[i]
    st=dict(rank=r,nodes=0,gauss=0,prunes=0)
    def go(i,q,k):
        st['nodes']+=1
        if st['nodes']>cap:raise Limit('quadratic characters')
        if min(d//2,k+suffix[i])<threshold:st['prunes']+=1;return 0
        if i==r:
            if polar_rank(q,d)//2<threshold:st['prunes']+=1;return 0
            st['gauss']+=1;return gauss(q,d)%mod
        return (go(i+1,q^qs[i],k+ranks[i])+go(i+1,q,k))%mod
    num=go(0,set(),0);assert num%(1<<r)==0
    return num>>r,st

def exact_from_bound(residue,t,U):
    assert 0<=residue<1<<t and U>=0
    if U>=1<<t:return None
    if residue>U:raise ValueError('inconsistent certificate')
    return residue

def test():
    R=Random(519264);start=perf_counter();pr=0;gp=0
    for i in range(1200):
        d=R.randrange(1,10);fs=[]
        for _ in range(R.randrange(0,9)):
            b=basis(R.randrange(1<<d) for j in range(R.randrange(1,5)));fs.append(tuple((v<<1)|R.randrange(2) for v in b))
        c=sum(all(not all(parity((e>>1)&w)==e&1 for e in f) for f in fs) for w in range(1<<d));t=R.randrange(1,d+2)
        a,s=puncture_mod(fs,d,t);assert a==c%(1<<t);pr+=s['rank_prunes']
    for i in range(800):
        d=R.randrange(1,10);ms=[m for m in range(1<<d) if m.bit_count()<=2];qs=[{m for m in ms if R.randrange(5)==0} for _ in range(R.randrange(0,7))]
        for q in qs:
            assert gauss(q,d)==sum((-1 if sum((m&w)==m for m in q)&1 else 1) for w in range(1<<d))
            v=gauss(q,d);r=polar_rank(q,d);assert not v or abs(v)==1<<(d-r//2)
        c=sum(all(not (sum((m&w)==m for m in q)&1) for q in qs) for w in range(1<<d));t=R.randrange(1,d+2)
        a,s=quadratic_mod(qs,d,t);assert a==c%(1<<t),(qs,d,t,a,c);gp+=s['prunes']
    print('arithmetic: 1200 punctured and 800 quadratic modular counts; all Gauss sums checked; pruned',pr,gp,'seconds',round(perf_counter()-start,3))
if __name__=='__main__':test()
