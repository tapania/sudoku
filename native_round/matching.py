"""Signed degree-two matching residual for unary-origin affine exact-one.
Dependency: networkx. Requires the original parity + unary-fix origin;
not a solver for an arbitrary externally restricted affine subspace.
"""
from collections import defaultdict, Counter
from pathlib import Path
import sys
import networkx as nx
root=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(root/'fiberchart'),str(root/'chart'),str(root/'joint')]
from fiberchart import closure,compaction
from chart import insert,reduce
from joint import affine_forms,system
from projections import candidates,closure as projection_close,ALL


def simplify(groups,fixed):
    fixed=dict(fixed)
    while True:
        out=[]; changed=False
        for g in groups:
            live=[(x,c) for x,c in g if x not in fixed]
            n=sum(fixed[x]^c for x,c in g if x in fixed)
            if n>1 or (not n and not live):return None
            if n or len(live)==1:
                for x,c in live:
                    fixed[x]=c^(not n);changed=True
            else:out.append(live)
        if not changed:return out,fixed
        groups=out


def witness(n,groups,fixed):
    simp=simplify(groups,fixed)
    if simp is None:return None
    gs,fx=simp;occ=defaultdict(list)
    for i,g in enumerate(gs):
        for x,c in g:occ[x].append((i,c))
    assert all(len(a)<=2 for a in occ.values())
    graph=nx.Graph();required=set(range(len(gs)));graph.add_nodes_from(required)
    bits={x:fx.get(x,0) for x in range(n)}
    def edge(u,v,x,b):
        # Parallel edges are alternative variable assignments. One edge is
        # enough for existence; prefix self-reduction recovers multiplicity.
        if not graph.has_edge(u,v):graph.add_edge(u,v,x=x,b=b,weight=int(u in required)+int(v in required))
    for x,a in occ.items():
        u,c=a[0];bits[x]=c
        if len(a)==1:
            edge(u,len(gs)+x,x,1^c)
        else:
            v,d=a[1]
            if c==d:edge(u,v,x,1^c)
            else:
                t=len(gs)+x;required.add(t)
                edge(u,t,x,1^c);edge(v,t,x,1^d)
    match=nx.max_weight_matching(graph)
    if not required.issubset({i for e in match for i in e}):return None
    for u,v in match:
        e=graph[u][v];bits[e['x']]=e['b']
    assert all(sum(bits[x]^c for x,c in g)==1 for g in groups)
    assert all(bits[x]==v for x,v in fixed.items())
    return bits


def capped(n,groups,fixed,K):
    # Decision-to-enumeration: at most O(K*n+n) matching queries.
    out=[]
    def visit(fx,start):
        if len(out)>=K:return
        w=witness(n,groups,fx)
        if w is None:return
        out.append(w)
        # Every other word has a unique first difference from w.
        pref=dict(fx)
        for i in range(start,n):
            if i in fx:continue
            child=dict(pref);child[i]=1^w[i]
            visit(child,i+1)
            if len(out)>=K:return
            pref[i]=w[i]
    if K:visit(dict(fixed),0)
    return out


def quotient(n,groups):
    af=affine_forms(n,groups,[(i,) for i in range(n)])
    if af is None:return None
    fs,ids=compaction(af[0]);r,_=closure(fs,groups,len(ids))
    if r is None:return None
    fs,_,d=r;lines=sorted({f>>1 for f in fs if f>1});index={x:i for i,x in enumerate(lines)}
    gs=[];seen=set()
    for g in groups:
        a=[fs[j] for j in g if fs[j]]
        if len(a)<=2:continue
        assert all(f>1 for f in a)
        t=tuple(sorted((index[f>>1],f&1) for f in a))
        assert len({x for x,c in t})==len(t)
        if t not in seen:gs.append(t);seen.add(t)
    deg=Counter(x for g in gs for x,c in g);high=[x for x in deg if deg[x]>2]
    p={};r=0
    for x in high:
        if insert(p,lines[x],1<<r)[0]:r+=1
    coordinates={x:reduce(p,lines[x]) for x in high}
    return fs,lines,index,gs,coordinates,d,len(high),r


def solve(n,groups,K=2,rankcap=20):
    q=quotient(n,groups)
    if q is None:return [],None
    fs,lines,index,gs,co,d,h,r=q
    info={'d':d,'h':h,'r':r,'classes':len(lines),'active':len(gs)}
    if r>rankcap:return None,info
    out=[]
    for w in range(1<<r):
        fixed={x:(v&w).bit_count()&1 for x,v in co.items()}
        for bits in capped(len(lines),gs,fixed,K-len(out)):
            word=sum(((f&1)^(bits[index[f>>1]] if f>1 else 0))<<i for i,f in enumerate(fs))
            assert all(sum((word>>i)&1 for i in g)==1 for g in groups)
            assert word not in out;out.append(word)
        if len(out)>=K:break
    return out,info


def test():
    from random import Random
    R=Random(519231);nc=0;matched=0
    # Signed groups with degree <=2, parallel edges, opposite signs and free bits.
    for k in range(1500):
        n=R.randrange(1,11);ng=R.randrange(1,7);gs=[[] for _ in range(ng)]
        for x in range(n):
            for i in R.sample(range(ng),R.randrange(min(2,ng)+1)):gs[i].append((x,R.randrange(2)))
        gs=[g for g in gs if g]
        ref=[w for w in range(1<<n) if all(sum(((w>>x)&1)^c for x,c in g)==1 for g in gs)]
        a=capped(n,gs,{},3);got=[sum(v<<x for x,v in b.items()) for b in a]
        assert len(got)==min(3,len(ref)) and len(set(got))==len(got) and set(got)<=set(ref)
        nc+=1
    for k in range(2000):
        n=R.randrange(1,12);gs=[R.sample(range(n),R.randrange(1,min(n,5)+1)) for _ in range(R.randrange(1,9))]
        ref=[w for w in range(1<<n) if all(sum((w>>x)&1 for x in g)==1 for g in gs)]
        a,info=solve(n,gs,3)
        assert len(a)==min(3,len(ref)) and len(set(a))==len(a) and set(a)<=set(ref)
        matched+=int(info is not None and info['h']==0 and info['active']>0);nc+=1
    print(nc,'capped matching comparisons passed; nontrivial pure matching residuals',matched)


def geometry(paths):
    from statistics import median
    for path in paths:
        ds=[];rs=[];hs=[];solved=0
        for line in Path(path).read_text().splitlines():
            grid=[int(c) if c not in '.0' else 0 for c in line.strip()];b=grid.count(0);rr=candidates(3,grid)
            if rr is None:continue
            rr=projection_close(b,rr,ALL)
            if rr is None:continue
            _,gs,_=system(b,rr,False);q=quotient(len(rr),gs)
            if q is None:continue
            *_,d,h,r=q;ds.append(d);hs.append(h);rs.append(r);solved+=r==0
        print(Path(path).name,'N',len(ds),'median d,h,r',median(ds),median(hs),median(rs),'rank zero',solved,'r<d',sum(r<d for r,d in zip(rs,ds)))


if __name__=='__main__':
    test()
    if len(sys.argv)>1:geometry(sys.argv[1:])
