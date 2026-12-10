"""Exact signed affine/quadratic packet algebra (real, dyadic coefficients).
A packet is c*1_{Ax=b}*(-1)^q(x); q squarefree Boolean degree <=2.
No approximation. Resource limits raise Limit, never return zero.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from random import Random
from time import perf_counter

class Limit(Exception):
    def __init__(self,msg,stats=None):
        super().__init__(msg);self.stats=stats or {}

def bits(x):
    while x:
        a=x&-x;yield a;x^=a

def parity(x):return x.bit_count()&1

def prod(a,b):
    p=set()
    for x in a:
        for y in b:p.symmetric_difference_update((x|y,))
    return p

def subst(q,x,a):
    # Replace x with affine polynomial a (set of constant/linear monomials).
    p=set()
    for m in q:
        if m&x:
            for v in a:p.symmetric_difference_update(((m^x)|v,))
        else:p.symmetric_difference_update((m,))
    return p

def normalize(eqs,q=(),c=1):
    if not c:return None
    p={}
    for a in eqs:
        while a>1:
            h=a.bit_length()-1
            if h in p:a^=p[h]
            else:p[h]=a;break
        if a==1:return None
    for h in sorted(p):
        a=p[h]
        for j in p:
            if j>h and p[j]>>h&1:p[j]^=a
    q=set(q)
    for h,a in p.items():
        x=1<<(h-1);rhs=(a>>1)^x
        q=subst(q,x,list(bits(rhs))+([0] if a&1 else []))
    if 0 in q:q.remove(0);c=-c
    return (tuple(p[h] for h in sorted(p)),tuple(sorted(q)),c)

def mul(a,b):return normalize(a[0]+b[0],set(a[1])^set(b[1]),a[2]*b[2])

def marginal(a,x):
    E,q,c=a;X=x<<1
    pivot=next((v for v in E if v&X),None)
    if pivot is not None:
        # Unique value of x, no factor of 2. Substitute the solved value.
        z=(pivot>>1)^x;A=list(bits(z))+([0] if pivot&1 else [])
        return normalize([v^pivot if v&X else v for v in E if v!=pivot],subst(q,x,A),c)
    # q=q0+x*l, with l affine. Summing x produces 2*[l=0]*(-1)^q0.
    l=0;q0=[]
    for m in q:
        if m&x:
            v=m^x;l^=(v<<1) if v else 1
        else:q0.append(m)
    return normalize(E+(l,),q0,2*c)

def walsh(a,x,y):
    # Unnormalized Walsh kernel (-1)^(xy); y must be fresh.
    assert x!=y and not any(e&(y<<1) for e in a[0]) and not any(m&y for m in a[1])
    return marginal(normalize(a[0],set(a[1])^{x|y},a[2]),x)

def evaluate(a,w):
    if a is None:return 0
    E,q,c=a
    if any(parity((v>>1)&w)!=(v&1) for v in E):return 0
    return -c if sum((m&w)==m for m in q)&1 else c

def collect(ps):
    D=defaultdict(int)
    for p in ps:
        if p is not None:D[p[:2]]+=p[2]
    return {k:v for k,v in D.items() if v}

def compact(ps,paircap=30000):
    D=collect(ps);work=0;merges=0
    # Same-support phase pair: c*(-1)^q + sign*c*(-1)^(q+l)
    # becomes 2c*(-1)^q [l=0 or 1]. Parallel supports with equal phase
    # and coefficient: the union is one affine coset of larger dimension.
    while True:
        seen=defaultdict(list);found=None
        for k,c in D.items():
            E,q=k;Q=tuple(m for m in q if m.bit_count()==2)
            key=E,Q,abs(c)
            if seen[key]:
                k0=seen[key][0];c0=D[k0];l=0
                for m in set(q)^set(k0[1]):l^=m
                found=(k0,k,normalize(E+((l<<1)|int(c!=c0),),k0[1],2*c0));break
            seen[key].append(k)
        if found is None:
            seen={}
            for k,c in D.items():
                E,q=k;Q=tuple(m for m in q if m.bit_count()==2);key=tuple(e>>1 for e in E),Q,abs(c)
                if key in seen and seen[key][0]!=E:
                    k0=seen[key];e0=k0[0];c0=D[k0];j=next(i for i,e in enumerate(E) if e!=e0[i]);v=E[j]
                    es=[e^v if e!=e0[i] else e for i,e in enumerate(E) if i!=j]
                    # Interpolate two affine phases over the released coset bit.
                    # Their quadratic parts agree, so the interpolation is quadratic.
                    t=set(bits(v>>1));t^=({0} if e0[j]&1 else set())
                    dl=set(q)^set(k0[1]);dl^=({0} if c!=c0 else set())
                    phase=set(k0[1])^prod(t,dl)
                    found=(k0,k,normalize(es,phase,c0));break
                seen[key]=k
        if found is None:break
        k0,k,p=found;del D[k0];del D[k];merges+=1;work+=len(D)+1
        if p is not None:
            D[p[:2]]=D.get(p[:2],0)+p[2]
            if not D[p[:2]]:del D[p[:2]]
        if work>paircap:break
    return [(e,q,c) for (e,q),c in D.items()],merges

def local_form(b,w):
    return sum(parity(v&w)<<i for i,v in enumerate(b))

def delta(b,w,c=1):return normalize([(v<<1)|((w>>i)&1) for i,v in enumerate(b)],(),c)

def expand(b,ws,mode='adaptive'):
    """Competing representations: positive cosets, punctured cosets, Walsh,
    or 2-term quadratic-phase lift. All candidates exact, choose term count.
    Explicit complement/Walsh/ANF limited to local rank <=10."""
    ws=set(ws);k=len(b)
    if not ws:return [],'zero'
    if len(ws)==1<<k:return [normalize(())],'one'
    pos,_=compact(delta(b,w) for w in sorted(ws));cands=[(pos,'positive')]
    if mode=='positive':return cands[0]
    if k<=10:
        bad=[w for w in range(1<<k) if w not in ws]
        neg,_=compact([normalize(())]+[delta(b,w,-1) for w in bad]);cands.append((neg,'punctured'))
        # Boolean ANF of the forbidden indicator. If quadratic, use phase.
        v=[int(w not in ws) for w in range(1<<k)]
        for i in range(k):
            for w in range(1<<k):
                if w>>i&1:v[w]^=v[w^(1<<i)]
        if all(not a or w.bit_count()<=2 for w,a in enumerate(v)):
            q=set()
            for w,a in enumerate(v):
                if not a:continue
                p={0}
                for i in range(k):
                    if w>>i&1:p=prod(p,set(bits(b[i])))
                q^=p
            ph=normalize((),q,Fraction(1,2));cands.append(([normalize((),(),Fraction(1,2)),ph],'quadratic'))
        if k<=8:
            v=[int(w in ws) for w in range(1<<k)]
            for i in range(k):
                for w in range(1<<k):
                    if not w>>i&1:a,z=v[w],v[w^(1<<i)];v[w]=a+z;v[w^(1<<i)]=a-z
            f=[]
            for w,a in enumerate(v):
                if a:
                    l=0
                    for i in range(k):
                        if w>>i&1:l^=b[i]
                    f.append(normalize((),tuple(bits(l)),Fraction(a,1<<k)))
            f,_=compact(f);cands.append((f,'walsh'))
    if mode=='phase':
        for f,n in cands:
            if n=='quadratic':return f,n
    # prefer small number of packets, then total support/phase weight
    return min(cands,key=lambda c:(len(c[0]),sum(sum(x.bit_count() for x in a[0])+sum(x.bit_count() for x in a[1]) for a in c[0])))

def scope(ps):
    m=0
    for E,q,c in ps:
        for e in E:m|=e>>1
        for a in q:m|=a
    return m

def count_factors(fs,d,cap=512,workcap=1000000,mode='adaptive',order='bucket'):
    st=dict(peak=0,work=0,merges=0,modes=defaultdict(int),boundary=0)
    factors=[]
    for b,w in fs:
        p,n=expand(b,w,mode);st['modes'][n]+=1
        if not p:return 0,st
        if len(p)>cap:raise Limit('local')
        factors.append((scope(p),p));st['peak']=max(st['peak'],len(p))
    def combine(a,b):
        st['work']+=len(a)*len(b)
        if st['work']>workcap or len(a)*len(b)>max(4096,cap*16):raise Limit('product work')
        p,m=compact(mul(x,y) for x in a for y in b);st['merges']+=m;st['peak']=max(st['peak'],len(p))
        if len(p)>cap:raise Limit('packet cap')
        return p
    if order=='global':
        a=[normalize(())]
        for _,p in sorted(factors,key=lambda x:len(x[1])):a=combine(a,p)
        factors=[(scope(a),a)]
    for _ in range(d):
        # Min-product bucket heuristic. Every eliminated dimension is counted,
        # including unconstrained dimensions that disappeared through merges.
        live=(1<<d)-1
        for v in st.get('done',[]):live^=v
        def key(x):
            nb=1;sc=0
            for s,p in factors:
                if s&x:nb*=len(p);sc|=s
            return nb,sc.bit_count(),x
        x=min(bits(live),key=key);st.setdefault('done',[]).append(x)
        bucket=[(s,p) for s,p in factors if s&x];factors=[(s,p) for s,p in factors if not s&x]
        if not bucket:factors.append((0,[normalize((),(),2)]));continue
        bucket.sort(key=lambda sp:len(sp[1]));a=bucket[0][1]
        sc=0
        for s,p in bucket:sc|=s
        st['boundary']=max(st['boundary'],sc.bit_count()-1)
        for _,p in bucket[1:]:a=combine(a,p)
        a,m=compact(marginal(p,x) for p in a);st['merges']+=m
        if not a:return 0,st
        factors.append((scope(a),a))
    a=1
    for s,p in factors:
        assert not s;a*=sum(x[2] for x in p)
    assert a>=0 and int(a)==a
    return int(a),st

def test():
    R=Random(519260);n=0;t=perf_counter();merges=0
    for i in range(1500):
        d=R.randrange(1,9);q=[m for m in range(1<<d) if m.bit_count()<=2 and R.randrange(5)==0];E=[R.randrange(1<<(d+1)) for _ in range(R.randrange(5))];c=R.choice([-3,-1,1,2]);a=normalize(E,q,c)
        def ref(w):return c*(-1 if sum((m&w)==m for m in q)&1 else 1) if all(parity((e>>1)&w)==(e&1) for e in E) else 0
        assert all(evaluate(a,w)==ref(w) for w in range(1<<d))
        if a is None:continue
        x=1<<R.randrange(d);y=1<<d;z=marginal(a,x);h=walsh(a,x,y)
        for w in range(1<<d):
            if w&x:continue
            assert evaluate(z,w)==ref(w)+ref(w|x)
            for b in (0,y):assert evaluate(h,w|b)==ref(w)+(-1 if b else 1)*ref(w|x)
        n+=1
    for i in range(1200):
        d=R.randrange(1,9);fs=[]
        for j in range(R.randrange(1,8)):
            b=R.sample([1<<j for j in range(d)],R.randrange(1,min(4,d)+1));w=[v for v in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        ref=sum(all(local_form(b,x) in w for b,w in fs) for x in range(1<<d))
        for mode in ('positive','adaptive','phase'):
            c,st=count_factors(fs,d,mode=mode,cap=2048);assert c==ref,(fs,ref,c,mode);merges+=st['merges']
    # dense mixed local forms and random signed packet compaction
    for i in range(400):
        d=R.randrange(1,9);mix=[(1<<j)|R.getrandbits(j) for j in range(d)];fs=[]
        for j in range(R.randrange(1,7)):
            b=R.sample(mix,R.randrange(1,min(4,d)+1));w=[v for v in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        ref=sum(all(local_form(b,x) in w for b,w in fs) for x in range(1<<d));c,st=count_factors(fs,d,cap=2048);assert c==ref;merges+=st['merges']
    for i in range(400):
        d=5;ps=[normalize([R.randrange(1<<(d+1)) for _ in range(R.randrange(3))],[m for m in range(1<<d) if m.bit_count()<=2 and R.randrange(6)==0],R.choice([-2,-1,1,2])) for j in range(8)]
        p,m=compact(ps);assert all(sum(evaluate(a,w) for a in ps)==sum(evaluate(a,w) for a in p) for w in range(1<<d));merges+=m
    print('packet normalization 1500; marginal/Walsh',n,'nonzero packets; 4000 exact count comparisons; 400 signed compaction; merges',merges,'seconds',round(perf_counter()-t,3))

if __name__=='__main__':test()
