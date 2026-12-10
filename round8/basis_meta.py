"""Optimize the solver's coordinate chart by a weighted binary matroid basis.
For a finite candidate direction pool, greedy is exactly minimum total
Hamming weight. Full nonzero pool gives global optimum, but costs 2^d.
"""
from meta import *
from sparse_chart import sparsify
from itertools import combinations

def columns(fs,d):
    rows=[v for b,w in fs for v in b];C=[0]*d
    for k,v in enumerate(rows):
        while v:
            h=(v&-v).bit_length()-1;v^=1<<h;C[h]|=1<<k
    return C

def pool(C,order=3,full=False):
    d=len(C)
    if full:
        last=0;z=0
        for i in range(1,1<<d):
            v=i^(i>>1);j=(v^last).bit_length()-1;z^=C[j];last=v
            yield z.bit_count(),v
    else:
        for k in range(1,min(d,order)+1):
            for I in combinations(range(d),k):
                yield xor(C[i] for i in I).bit_count(),sum(1<<i for i in I)

def minimum_basis(C,order=3,full=False):
    candidates=sorted(pool(C,order,full));P={};B=[];total=0
    for w,v in candidates:
        if insert(P,v)[0]:B.append(v);total+=w
        if len(B)==len(C):break
    assert len(B)==len(C)
    return B,total,len(candidates)

def change(fs,B):
    d=len(B);assert len(basis(B))==d
    out=[([sig(B,a) for a in b],ws) for b,ws in fs]
    ch=[sig(B,1<<i)<<1 for i in range(d)]
    return out,ch

def optimize_basis(fs,d,order=3,full=False,shear=False):
    C=columns(fs,d);before=sum(v.bit_count() for v in C);charts=[];cost=before;poolsize=0
    if shear:
        fs,ch,_,cost,_=sparsify(fs,d);charts.append(ch)
    B,after,poolsize=minimum_basis(columns(fs,d),order,full)
    fs,ch=change(fs,B);charts.append(ch)
    assert after<=cost and after==sum(v.bit_count() for b,w in fs for v in b)
    return fs,charts,before,after,poolsize

def test():
    from random import Random
    R=Random(519261);n=0;better=0;examples=0
    for k in range(500):
        d=R.randrange(1,9);fs=[]
        for _ in range(R.randrange(1,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        f,ch,pre,post,m=optimize_basis(fs,d,full=True)
        _,_,_,old,_=sparsify(fs,d);assert post<=old;better+=post<old
        for x in range(1<<d):
            y=restore(x,{'charts':ch});assert all(sig(b,x)==sig(a,y) for (a,_),(b,_) in zip(fs,f))
        if d<=4:
            # Independent exhaustive enumeration of unordered bases.
            C=columns(fs,d);w={v:z for z,v in pool(C,full=True)}
            e=min(sum(w[v] for v in B) for B in combinations(range(1,1<<d),d) if len(basis(B))==d)
            assert e==post;examples+=1
        n+=1
    print(n,'exhaustive chart bijections;',examples,'independent exact basis optima;',better,'strictly improved over shear')
if __name__=='__main__':test()
