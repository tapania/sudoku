"""Conditional all-different closure and a gated obstruction family.
Uses the preceding exact upper-space solver as an independent baseline.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'dual'))
from upper import *
from itertools import combinations

def gadget(copies,q):
    # selectors first; in the good mode, y_j=j, and in the bad mode,
    # q+1 mutually different variables must fit into q values.
    assert q>=2
    L=q+1;masks=[[1,1] for _ in range(copies)];edges=[];cliques=[]
    for i in range(copies):
        vs=list(range(len(masks),len(masks)+L));cliques.append(vs)
        masks.extend([[1]*L for _ in vs])
        for j,v in enumerate(vs):edges.append((i,v,[1<<j,(1<<q)-1]))
        for u,v in combinations(vs,2):edges.append((u,v,[((1<<L)-1)^(1<<j) for j in range(L)]))
    return Problem(1,masks,edges),cliques

def matching(dom):
    """Maximum bipartite matching by augmenting paths; no enumeration."""
    owner={}
    def augment(i,seen):
        for j in bits(dom[i]):
            if j in seen:continue
            seen.add(j)
            if j not in owner or augment(owner[j],seen):owner[j]=i;return True
        return False
    return all(augment(i,set()) for i in sorted(range(len(dom)),key=lambda i:dom[i].bit_count()))

def clique_valid(p,C):
    # All local labels are integer colors in a common alphabet.
    for u,v in combinations(C,2):
        R=next((r for w,r,_ in p.adj[u] if w==v),None)
        if R is None or any(R[a]>>a&1 for a in range(min(len(R),len(p.masks[v])))):return False
    return True

def hall_filter(p,cliques):
    """Delete an observation only if a verified all-different clique has no matching.
    This is a necessary test even when the binary relations are stronger than !=.
    """
    assert all(clique_valid(p,C) for C in cliques)
    live=p.all
    for C in cliques:
        for i in list(bits(live)):
            ds=[sum(1<<a for a,x in enumerate(p.masks[v]) if x>>i&1) for v in C]
            if not matching(ds):live^=1<<i
    return Problem(p.m,[[x&live for x in d] for d in p.masks],p.edges),live

def residual_cliques(g,remaining,cliques):
    idx={v:i for i,v in enumerate(remaining)}
    return [[idx[v] for v in C if v in idx] for C in cliques if sum(v in idx for v in C)>=2]

def solve(g,order,K,cliques,hall=True,max_front=1<<20):
    front=[{}];ranks=[];peak=1
    for step,v in enumerate(order):
        cand=[p|{v:a} for p in front for a in range(len(g.masks[v])) if compatible(g,p|{v:a})]
        if not cand:return [],ranks,peak
        if len(cand)>max_front:raise RuntimeError('LIMIT')
        remaining=order[step+1:];p=mask_ac(residual(g,cand,remaining))
        if hall and p.n:p,_=hall_filter(p,residual_cliques(g,remaining,cliques))
        U=relax(p,0);ranks.append(len(U));front=[cand[i] for i in layers(U,len(cand),K)];peak=max(peak,len(cand))
    return front,ranks,peak

def test():
    rng=Random(61126);num=0
    for n in range(1,8):
        for _ in range(200):
            L=rng.randrange(1,8);ds=[rng.randrange(1<<L) for _ in range(n)]
            ref=any(len(set(a))==n for a in product(*(list(bits(d)) for d in ds)))
            assert matching(ds)==ref;num+=1
    print('matching vs enumeration',num)
    # Verify both exact span and every proper edge relaxation of one gated clique.
    for q in range(2,7):
        g,C=gadget(1,q);p=residual(g,[{0:0},{0:1}],list(range(1,g.n)))
        assert p.exact().canonical()==(1,)
        assert mask_ac(p).masks==p.masks
        for i in range(len(p.edges)):
            r=Problem(2,p.masks,p.edges[:i]+p.edges[i+1:]);assert r.exact().canonical()==(1,2)
        a,live=hall_filter(p,[list(range(q+1))]);assert live==1 and relax(a,0).canonical()==(1,)
        print('gate q',q,'single-edge deletions checked',len(p.edges),'true rank 1, every deletion rank 2')
    for n in (1,2,4,6,8,10):
        g,C=gadget(n,2);t=perf_counter();ans,r,peak=solve(g,list(range(g.n)),2,C,False);dt=perf_counter()-t
        assert len(ans)==1 and max(r)==1<<n
        print('baseline',n,'rank',max(r),'peak candidates',peak,'seconds',round(dt,6),flush=True)
    for n in (1,2,4,8,16,32,64,128):
        g,C=gadget(n,2);t=perf_counter();ans,r,peak=solve(g,list(range(g.n)),2,C,True);dt=perf_counter()-t
        assert len(ans)==1 and max(r)==1
        print('Hall',n,'rank',max(r),'peak candidates',peak,'seconds',round(dt,6),flush=True)
    # Random list-coloring networks (clique + other inequalities), arbitrary orders.
    for _ in range(300):
        n=rng.randrange(2,7);L=rng.randrange(2,5);c=rng.randrange(2,n+1);C=[list(range(c))]
        es=[(u,v,[((1<<L)-1)^(1<<a) for a in range(L)]) for u,v in combinations(range(n),2) if v<c or rng.random()<.3]
        # Random unary restrictions represented by masks. Prefix-compatible
        # uses local masks only through the residual, so encode unary constraints
        # as relations to a fixed singleton vertex instead.
        masks=[[1]*L for i in range(n)]+[[1]]
        for u in range(n):es.append((u,n,[rng.randrange(2) for a in range(L)]))
        g=Problem(1,masks,es);order=list(range(g.n));rng.shuffle(order)
        ref=[a for a in product(*(range(len(x)) for x in g.masks)) if g.signature(a)]
        for K in (1,2,5):
            ans,r,peak=solve(g,order,K,C,True);ws=[tuple(x[i] for i in range(g.n)) for x in ans]
            assert len(ws)==min(K,len(ref)) and len(set(ws))==len(ws) and set(ws)<=set(ref)
    print('random capped list-color comparisons',900)
if __name__=='__main__':test()
