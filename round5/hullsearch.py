"""Witness-rank search for exact affine hull, without counting/enumerating solutions.
A branch is skipped only if its entire affine relaxation is inside the accumulated hull.
All caps return UNKNOWN; partial hulls are underapproximations, never constraints.
"""
from implicit import *
from time import perf_counter

def chart_compose(old,new):
    return [(v&1)^xor(new[j] for j in range(len(new)) if (v>>(j+1))&1) for v in old]

def chart_hull(chart,d):
    a=sum((x&1)<<j for j,x in enumerate(chart));cols=[0]*d
    for j,x in enumerate(chart):
        x>>=1
        while x:
            h=x.bit_length()-1;cols[h]|=1<<j;x^=1<<h
    return a,cols

def search_hull(fs,d,nodecap=10000,seconds=None):
    # Compress unconstrained directions out: output chart on independent factor span.
    P={};bs=[]
    for b,w in fs:
        for x in b:
            if insert(P,x,1<<len(bs))[0]:bs.append(x)
    fs=[([reduce(P,x) for x in b],w) for b,w in fs]
    rank=len(bs);H=None;st=dict(nodes=0,pruned=0,leaves=0,full=0,linear_steps=0)
    start=perf_counter()
    def visit(fs,d,chart):
        nonlocal H
        st['nodes']+=1
        if st['nodes']>nodecap or (seconds is not None and perf_counter()-start>seconds):raise Limit()
        if H is not None and len(H[1])==rank:st['full']+=1;return
        while True:
            fs,d2,ch=affine_step(fs,d)
            if fs is None:return
            if ch is None:break
            chart=chart_compose(chart,ch);d=d2;st['linear_steps']+=1
        fs=[(b,w) for b,w in fs if len(set(w))!=1<<len(b)]
        a,cols=chart_hull(chart,d)
        if H is not None and reduce(H[1],a^H[0]) is not None and all(reduce(H[1],v) is not None for v in cols):
            st['pruned']+=1;return
        if not fs:
            p={}
            for v in cols:insert(p,v)
            H=hull_union(H,(a,p));st['leaves']+=1;return
        # All surviving factors span their affine hull. Prefer strongest split per label.
        from math import log2
        i=max(range(len(fs)),key=lambda i:(len(fs[i][0])/log2(max(2,len(fs[i][1]))),-len(fs[i][1])))
        b,ws=fs[i];rest=fs[:i]+fs[i+1:]
        for w in ws:
            if H is not None and len(H[1])==rank:st['full']+=1;return
            visit(rest+[(b,[w])],d,chart)
    visit(fs,rank,[2<<j for j in range(rank)])
    return (bs,*H) if H is not None else None,st

def test():
    from random import Random
    R=Random(519238);st0={'nodes':0,'pruned':0,'leaves':0,'full':0,'linear_steps':0};t=perf_counter()
    for k in range(1200):
        d=R.randrange(1,10);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)]
        ans,st=search_hull(fs,d);assert (ans is None)==(not ref)
        if ans is not None:
            bs,a,p=ans;ws=[sig(bs,x) for x in ref];q=basis(x^ws[0] for x in ws)
            assert len(q)==len(p) and reduce(p,a^ws[0]) is not None and all(reduce(p,x^a) is not None for x in ws)
        for key in st0:st0[key]+=st[key]
    print('rank-hull search',1200,'exhaustive comparisons',st0,'seconds',round(perf_counter()-t,3))
if __name__=='__main__':test()
