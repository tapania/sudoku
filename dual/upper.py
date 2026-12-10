"""Exact capped counting using only relaxed future spaces (no exact suffix solve)."""
from compiler import *

def mask_ac(p):
    masks=[list(a) for a in p.masks];changed=True
    while changed:
        changed=False
        for u in range(p.n):
            for v,rows,_ in p.adj[u]:
                for a,x in enumerate(masks[u]):
                    y=0
                    for b in bits(rows[a]):y|=masks[v][b]
                    z=x&y
                    if z!=x:masks[u][a]=z;changed=True
    return Problem(p.m,masks,p.edges)

def relax(p,number):
    U=p.envelope(p.dom,p.all,())
    for f in p.forests(number):U=meet(U,p.envelope(p.dom,p.all,f),p.m)
    return U

def layers(U,m,K):
    avail=(1<<m)-1;keep=0
    for _ in range(K):
        piv={}
        for x in U:
            x&=avail
            while x:
                h=(x&-x).bit_length()-1
                if h in piv:x^=piv[h]
                else:piv[h]=x;break
        a=sum(1<<j for j in piv);keep|=a;avail^=a
        if not a:break
    return list(bits(keep))

def capped(g,order,K,number,arc=False):
    front=[{}];ranks=[]
    for step,v in enumerate(order):
        cand=[p|{v:a} for p in front for a in range(len(g.masks[v])) if compatible(g,p|{v:a})]
        if not cand:return [],ranks
        p=residual(g,cand,order[step+1:]);U=relax(mask_ac(p) if arc else p,number);ranks.append(len(U));front=[cand[i] for i in layers(U,len(cand),K)]
        assert len(front)<=K*len(U)
    return front,ranks

def tests():
    rng=Random(71231);checks=0
    for _ in range(500):
        p=random_problem(rng,rng.randrange(2,7),1,2);g=Problem(1,[[1]*len(x) for x in p.masks],p.edges);sol=[a for a in product(*(range(len(x)) for x in g.masks)) if g.signature(a)];order=list(range(g.n));rng.shuffle(order)
        for K in (1,2,5):
            for number,arc in ((0,False),(1,False),(5,False),(0,True)):
                res,r=capped(g,order,K,number,arc);ws=[tuple(x[i] for i in range(g.n)) for x in res]
                assert len(ws)==min(K,len(sol)) and len(ws)==len(set(ws)) and set(ws)<=set(sol);checks+=1
    print('upper-only capped solving',checks,'independent graph comparisons')
    p=Problem(5,[[31,31,27],[30,23,10],[31,31,31],[26,31,31]],[(0,1,[7,3,6]),(0,2,[5,7,3]),(0,3,[2,7,6]),(1,2,[1,7,0]),(1,3,[1,2,7]),(2,3,[1,2,7])]);truth=p.exact();fs=p.forests(8);bs=[p.envelope(p.dom,p.all,f) for f in fs];u=fullspan(p.m)
    for b in bs:u=meet(u,b,p.m)
    assert u.canonical()==truth.canonical() and all(len(b)>len(truth) for b in bs)
    assert all(any(x>>i&1 for x in truth) for i in range(p.m))
    print('strict example: masks',p.masks,'edges',p.edges,'forest ranks',[len(b) for b in bs],'true basis',truth.canonical(),'annihilator',orth(truth,p.m).canonical())
    for n in (8,32,128):
        e=[]
        for i in range(n):e.extend(((2*i,2*i+1,[1,2]),(2*i+1,2*n+i,[1,2]),(2*i,2*n+i,[3,1])))
        g=Problem(1,[[1,1]]*(3*n),e);t=perf_counter();res,r=capped(g,list(range(3*n)),2,0,True);assert len(res)==1 and max(r)==1
        print('upper-only unique triangles',n,'old suffix rank >= 2^'+str(n),'max upper rank',max(r),'seconds',round(perf_counter()-t,5),flush=True)
if __name__=='__main__':tests()
