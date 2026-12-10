"""Output-sensitive direct compiler. Exact rank via component-wise witness spans.
The CNF backend is a small reference for the universal outside-span query.
No reliance on a one-sided tensor basis; exponential residual search is explicit.
"""
from dual import *
from collections import Counter
from itertools import product

# Component-wise exact span with actual witness provenance. For each component
# retain only actual masks spanning its signature space. Products of those
# bases span all combinations, so no Cartesian product of all models is needed.
def components(p):
    seen=set();out=[]
    for i in range(p.n):
        if i in seen:continue
        q=[i];seen.add(i)
        for u in q:
            for v,_,_ in p.adj[u]:
                if v not in seen:seen.add(v);q.append(v)
        out.append(sorted(q))
    return out

def composed(p,number=3):
    stats=Counter();L=Basis([p.all]);pairs=[(p.all,{})]
    for C in components(p):
        idx={v:i for i,v in enumerate(C)}
        sub=Problem(p.m,[p.masks[v] for v in C],[(idx[u],idx[v],r) for u,v,r in p.edges if u in idx and v in idx])
        b,w,s=sub.discover(number);stats.update(s);stats['components']+=1
        Q=Basis();out=[]
        for x,a in pairs:
            for v in w:
                y=sub.signature(v);z=x&y;stats['fusion_pairs']+=1
                if Q.add(z):out.append((z,a|dict(zip(C,v))))
        pairs=out;L=Q
        if not pairs:break
    if not p.n:return L,[()],dict(stats)
    W=[tuple(a[i] for i in range(p.n)) for x,a in pairs]
    assert all(p.signature(w)==x for w,(x,_) in zip(W,pairs))
    return L,W,dict(stats)

# Compute a signature outside an already discovered span. The exact branch
# search is the reference oracle. A successful query returns an actual suffix;
# no remaining direction can be discarded unless its envelope lies in L.
def outside(p,L,number=3):
    fs=p.forests(number);U=fullspan(p.m);stats=Counter()
    for f in fs:U=meet(U,p.envelope(p.dom,p.all,f),p.m)
    def go(dom,z):
        stats['nodes']+=1
        if not z or L.contains(U):return None
        dom=p.arc(dom,z)
        if dom is None:return None
        for i,d in enumerate(dom):
            if d.bit_count()==1:z&=p.masks[i][d.bit_length()-1]
        if not z:return None
        if all(d.bit_count()==1 for d in dom):
            a=tuple(d.bit_length()-1 for d in dom);return a if L.reduce(p.signature(a)) else None
        B=U
        for f in fs:
            B=meet(B,p.envelope(dom,z,f),p.m)
            if L.contains(B):return None
        u=min((u for u,d in enumerate(dom) if d.bit_count()>1),key=lambda u:(dom[u].bit_count(),-len(p.adj[u])))
        for a in bits(dom[u]):
            d=list(dom);d[u]=1<<a;r=go(tuple(d),z&p.masks[u][a])
            if r is not None:return r
        return None
    return go(p.dom,p.all),stats['nodes']

def cegis(p):
    L=Basis();W=[];calls=nodes=0
    while True:
        a,n=outside(p,L);calls+=1;nodes+=n
        if a is None:return L,W,{'oracle_calls':calls,'nodes':nodes}
        assert L.add(p.signature(a));W.append(a)

class CNF:
    def __init__(self):self.n=0;self.clauses=[]
    def new(self):self.n+=1;return self.n
    def add(self,*l):self.clauses.append(tuple(l))
    def xor(self,a,b):
        c=self.new();self.add(-a,-b,-c);self.add(a,b,-c);self.add(-a,b,c);self.add(a,-b,c);return c
    def dimacs(self):return f'p cnf {self.n} {len(self.clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in self.clauses)

def outside_cnf(p,L):
    c=CNF();X=[[c.new() for a in d] for d in p.masks]
    for xs in X:
        c.add(*xs)
        for i,a in enumerate(xs):
            for b in xs[:i]:c.add(-a,-b)
    for u,v,r in p.edges:
        for a,x in enumerate(X[u]):
            for b,y in enumerate(X[v]):
                if not r[a]>>b&1:c.add(-x,-y)
    S=[]
    for i in range(p.m):
        s=c.new();S.append(s);bad=[x for u,xs in enumerate(X) for a,x in enumerate(xs) if not p.masks[u][a]>>i&1]
        for x in bad:c.add(-s,-x)
        c.add(s,*bad)
    syndrome=[]
    for q in orth(L,p.m):
        xs=[S[i] for i in bits(q)];z=xs[0]
        for x in xs[1:]:z=c.xor(z,x)
        syndrome.append(z)
    c.add(*syndrome)
    return c,X

def dpll(c):
    # Tiny independent SAT oracle only for reference tests. No CDCL claim.
    def go(cs,a):
        while True:
            if not cs:return a
            if any(not x for x in cs):return None
            unit=next((x[0] for x in cs if len(x)==1),None)
            if unit is None:break
            a=a|{abs(unit):unit>0};cs=[tuple(x for x in cl if x!=-unit) for cl in cs if unit not in cl]
        v=min(cs,key=len)[0]
        for s in (v,-v):
            b=go([tuple(x for x in cl if x!=-s) for cl in cs if s not in cl],a|{abs(s):s>0})
            if b is not None:return b
        return None
    return go(c.clauses,{})

def outside_sat(p,L):
    c,X=outside_cnf(p,L);a=dpll(c)
    if a is None:return None,c.n,len(c.clauses)
    word=tuple(next(i for i,x in enumerate(xs) if a.get(x,False)) for xs in X)
    assert L.reduce(p.signature(word));return word,c.n,len(c.clauses)

class Coords:
    def __init__(self):self.b={};self.words=[]
    def put(self,x,word):
        z=0
        while x:
            j=x.bit_length()-1
            if j in self.b:
                a,b=self.b[j];x^=a;z^=b
            else:
                a=1<<len(self.words);self.words.append(word);self.b[j]=(x,z^a);return a
        return z

def apply(x,cols):
    y=0
    for i in bits(x):y^=cols[i]
    return y

def compatible(g,p):
    return all(r[p[u]]>>p[v]&1 for u,v,r in g.edges if u in p and v in p)

def residual(g,prefixes,remaining):
    m=len(prefixes);masks=[];index={v:i for i,v in enumerate(remaining)}
    for v in remaining:
        links=[(u,r) for u,r,_ in g.adj[v] if u in prefixes[0]]
        masks.append([sum(1<<i for i,p in enumerate(prefixes) if all(r[a]>>p[u]&1 for u,r in links)) for a in range(len(g.masks[v]))])
    edges=[(index[u],index[v],r) for u,v,r in g.edges if u in index and v in index]
    return Problem(m,masks,edges)

def compile_direct(g,order,backend=composed):
    # The original problem here is an ordinary binary CSP (m=1, unary masks
    # all one). Prefix basis consists of actual words, not synthetic sums.
    front=[{}];maps=[];widths=[1];stats=Counter()
    for step,v in enumerate(order):
        cand=[];slots=[]
        for a in range(len(g.masks[v])):
            for p in front:
                q=p|{v:a}
                if compatible(g,q):slots.append(len(cand));cand.append(q)
                else:slots.append(-1)
        if not cand:return None,[0]*(len(order)+1),dict(stats)
        P=residual(g,cand,order[step+1:]);B,W,s=backend(P);stats.update(s);stats['peak_candidates']=max(stats['peak_candidates'],len(cand))
        if not len(B):return None,[0]*(len(order)+1),dict(stats)
        # B is a basis of all column signatures. The row on these columns
        # determines the entire residual function. Coordinates are computed
        # without ever constructing the full prefix/suffix matrix.
        cols=list(B);co=Coords();cs=[co.put(sum(((x>>i)&1)<<j for j,x in enumerate(cols)),p) for i,p in enumerate(cand)]
        assert len(co.words)==len(B)
        d=len(front);flat=[cs[s] if s>=0 else 0 for s in slots];maps.append([flat[j:j+d] for j in range(0,len(flat),d)]);front=co.words;widths.append(len(front))
    return maps,widths,dict(stats)

def value(maps,path):
    v=1
    for T,a in zip(maps,path):v=apply(v,T[a])
    return v

def count(maps):
    if maps is None:return 0
    w={1:1}
    for T in maps:
        o=Counter()
        for x,n in w.items():
            for t in T:
                y=apply(x,t)
                if y:o[y]+=n
        w=o
    return w.get(1,0)

def true_width(g,order,sol):
    ranks=[]
    for j in range(len(order)+1):
        qs={};rows={}
        for a in sol:
            u=tuple(a[i] for i in order[:j]);v=tuple(a[i] for i in order[j:]);x=qs.setdefault(v,len(qs));rows[u]=rows.get(u,0)|1<<x
        ranks.append(len(Basis(rows.values())))
    return ranks

def tests():
    rng=Random(82732);ncnf=words=0;peakv=peakc=0
    for _ in range(240):
        p=random_problem(rng,rng.randrange(1,6),rng.randrange(1,7),2);t=p.exact();L=Basis();calls=0
        while True:
            a,n,c=outside_sat(p,L);calls+=1;peakv=max(peakv,n);peakc=max(peakc,c);ncnf+=1
            if a is None:break
            assert L.add(p.signature(a))
        assert L.canonical()==t.canonical() and calls==len(t)+1
        b,w,s=cegis(p);assert b.canonical()==t.canonical() and s['oracle_calls']==len(t)+1
        b,w,s=composed(p);assert b.canonical()==t.canonical()
    print('240 direct span/CEGIS/independent CNF cases;',ncnf,'CNF queries, peak variables',peakv,'clauses',peakc,flush=True)
    for _ in range(500):
        n=rng.randrange(2,7);p=random_problem(rng,n,1,2);g=Problem(1,[[1]*len(x) for x in p.masks],p.edges);sol=[a for a in product(*(range(len(x)) for x in g.masks)) if g.signature(a)];order=list(range(n));rng.shuffle(order)
        for backend in (composed,cegis):
            maps,w,s=compile_direct(g,order,backend);assert w==true_width(g,order,sol) and count(maps)==len(sol)
            for a in product(*(range(len(g.masks[i])) for i in order)):
                q=dict(zip(order,a));assert bool(value(maps,a) if maps else 0)==compatible(g,q);words+=1
    print('1000 direct minimum-width compilations;',words,'all-word acceptance comparisons',flush=True)
    for n in (8,32,128):
        e=[]
        for i in range(n):e.extend(((2*i,2*i+1,[1,2]),(2*i+1,2*n+i,[1,2]),(2*i,2*n+i,[3,1])))
        g=Problem(1,[[1,1]]*(3*n),e);t=perf_counter();maps,w,s=compile_direct(g,list(range(3*n)));assert count(maps)==1 and max(w)==1 and s['peak_candidates']<=2
        print('unique triangles',n,'old one-sided rank >= 2^'+str(n),'new width',max(w),'peak candidates',s['peak_candidates'],'component calls',s['components'],'nodes',s['nodes'],'seconds',round(perf_counter()-t,4),flush=True)

if __name__=='__main__':tests()
