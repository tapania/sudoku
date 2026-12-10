"""Exact shared-fiber indicator lifting for affine exact-one groups."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(root/x) for x in ('fiberchart','chart','joint')]
from chart import insert
from fiberchart import closure,compaction,groups_live,solve_forms,val
from affine_solver import restrict
from joint import affine_forms,system
from projections import candidates,closure as projection_close,ALL
from itertools import combinations
from collections import defaultdict,Counter
from time import perf_counter

def rank(xs):
    p={}
    for x in xs:insert(p,x)
    return len(p)

def xor(xs):
    a=0
    for x in xs:a^=x
    return a

def factor(fs,g):
    # Full support: any k-1 form directions are independent, parity is 1.
    a=tuple(fs[i] for i in g if fs[i]);p={}
    for i,x in enumerate(a[:-1]):assert insert(p,x>>1,1<<i)[0]
    return a,p,sum((v&1)<<i for i,v in enumerate(a[:-1]))

def pair(a,b):
    aa,p,ca=a;bb,_,cb=b;k=len(aa);l=len(bb);p=p.copy();relations=[]
    for j,x in enumerate(bb[:-1]):
        ok,c=insert(p,x>>1,1<<(k+j))
        if not ok:relations.append(c)
    r=len(relations)
    if r<2:return [],r,0,0
    sa=[0]*k;sb=[0]*l;mask=(1<<k)-1
    for t,c in enumerate(relations):
        u,v=c&mask,c>>k;ac=(u&ca).bit_count()&1;bc=(v&cb).bit_count()&1
        for i in range(k):sa[i]|=(((u>>i)&1)^ac)<<t
        for j in range(l):sb[j]|=(((v>>j)&1)^bc)<<t
    A=defaultdict(list);B=defaultdict(list)
    for i,s in enumerate(sa):A[s].append(aa[i])
    for j,s in enumerate(sb):B[s].append(bb[j])
    common=A.keys()&B.keys()
    if not common:return [1],r,1,0
    out=[];bad=0;lift=0
    for s,x in A.items():
        if s not in B:out.extend(x);bad+=len(x)
    for s,y in B.items():
        if s not in A:out.extend(y);bad+=len(y)
    for s in common:
        q=xor(A[s])^xor(B[s])
        if q:out.append(q);lift+=1
    return out,r,bad,lift

def equations(fs,gs):
    factors=[];seen=set()
    for g in groups_live(fs,gs):
        key=tuple(sorted(fs[j] for j in g))
        if key in seen:continue
        seen.add(key);factors.append(factor(fs,g))
    eq=[];st=Counter()
    for a,b in combinations(factors,2):
        q,r,bad,lift=pair(a,b);st['pairs']+=1
        if r>=2:st['overlap2']+=1
        if q:st['productive']+=1;st['bad']+=bad;st['lift']+=lift;eq.extend(q)
    return eq,st

def close(fs,gs,d):
    original=d;info=Counter();rec=[2<<i for i in range(d)]
    while True:
        result,rounds=closure(fs+rec,gs,d)
        info['local_rounds']+=rounds
        if result is None:return None,info
        forms,_,d=result;fs,rec=forms[:len(fs)],forms[len(fs):]
        eq,st=equations(fs,gs);info.update(st);info['rounds']+=1
        if not eq:return (fs,rec,d),info
        new=restrict(fs+rec,eq)
        if new is None:return None,info
        new,ids=compaction(new);d2=len(ids);assert d2<d
        info['gain']+=d-d2;fs,rec=new[:len(fs)],new[len(fs):];d=d2

def selftest():
    import random
    R=random.Random(27464);cnt=Counter()
    for t in range(1200):
        n=R.randrange(1,11);gs=[R.sample(range(n),R.randrange(1,n+1)) for _ in range(R.randrange(1,13))];af=affine_forms(n,gs,[(i,) for i in range(n)])
        expected=[w for w in range(1<<n) if all(sum(w>>j&1 for j in g)==1 for g in gs)]
        if af is None:assert not expected;continue
        f,ids=compaction(af[0]);a,st=close(f,gs,len(ids));cnt.update(st)
        if a is None:assert not expected;continue
        ff,rec,d=a;result=[]
        for w in range(1<<d):
            v=sum(val(x,w)<<j for j,x in enumerate(ff))
            if all(sum(v>>j&1 for j in g)==1 for g in gs):result.append(v)
        assert sorted(result)==expected
    # Explicit rank-two shared boundary with all four signatures.
    # Two four-choice groups whose labels encode two common bits;
    # indicator equality implies individual labels equal, adding one rank.
    f=[0b1000,0b1010,0b1100,0b1111,0b10000,0b10010,0b10100,0b10111]
    # constructed as affine charts below, using independent a,b,c,d.
    a,b,c,d=2,4,8,16
    f=[c,c^a,c^b,c^a^b^1,d,d^a,d^b,d^a^b^1]
    # This particular map has rank 3 per group; signatures need be checked.
    x=pair(factor(f,(0,1,2,3)),factor(f,(4,5,6,7)))
    print('1200 exhaustive exact-one checks',dict(cnt),'explicit pair',x,flush=True)

def geometry(paths):
    for path in paths:
        totals=Counter();n=0;t0=perf_counter();data=[]
        for s in Path(path).read_text().splitlines():
            if s.startswith('#'):continue
            grid=[int(c) if c not in '.0' else 0 for c in s.strip()];b=grid.count(0);rr=candidates(3,grid)
            if rr is None:continue
            rr=projection_close(b,rr,ALL)
            if rr is None:continue
            _,gs,_=system(b,rr,False);af=affine_forms(len(rr),gs,[(i,) for i in range(len(rr))]);assert af
            f,ids=compaction(af[0]);base,_=closure(f,gs,len(ids));assert base
            ff,rec,d=base;t=perf_counter();a,st=close(ff,gs,d);assert a is not None
            *_,dd=a;dt=perf_counter()-t;n+=1;totals.update(st);data.append((d,dd,dt));print(Path(path).name,n,d,dd,dict(st),round(dt,5),flush=True)
        print('SUMMARY',Path(path).name,n,'gain',Counter(d-dd for d,dd,t in data),'seconds',sum(t for d,dd,t in data),'stats',dict(totals),flush=True)
if __name__=='__main__':
    selftest()
    if len(sys.argv)>1:geometry(sys.argv[1:])
