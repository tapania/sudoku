"""Exact observable-span discovery by lower witnesses and intersecting forest envelopes.
Integer bitsets are GF(2) vectors; bitwise AND is Hadamard multiplication.
"""
from itertools import product
from random import Random
from collections import defaultdict
from time import perf_counter

class Basis:
    def __init__(self,rows=()):
        self.p={}
        for x in rows:self.add(x)
    def reduce(self,x):
        for j,y in sorted(self.p.items(),reverse=True):
            if x>>j&1:x^=y
        return x
    def add(self,x):
        x=self.reduce(x)
        if not x:return False
        self.p[x.bit_length()-1]=x;return True
    def __len__(self):return len(self.p)
    def __iter__(self):return iter(self.p.values())
    def contains(self,b):return all(not self.reduce(x) for x in b)
    def canonical(self):
        a=Basis()
        for j in sorted(self.p):a.p[j]=a.reduce(self.p[j])
        return tuple(sorted(a.p.values()))

def orth(b,m):
    # Each nonpivot bit is free. Solve pivot equations in ascending order.
    out=Basis()
    for i in range(m):
        if i in b.p:continue
        x=1<<i
        for j,y in sorted(b.p.items()):
            if (x&y).bit_count()&1:x^=1<<j
        out.add(x)
    return out

def meet(a,b,m):return orth(Basis(list(orth(a,m))+list(orth(b,m))),m)
def mul(a,b):return Basis(x&y for x in a for y in b)

def fullspan(m):return Basis(1<<j for j in range(m))

class Problem:
    def __init__(self,m,masks,edges):
        self.m=m;self.all=(1<<m)-1;self.masks=masks;self.n=len(masks);self.edges=edges
        self.adj=[[] for _ in masks]
        for i,(u,v,rows) in enumerate(edges):
            self.adj[u].append((v,rows,i));self.adj[v].append((u,[sum(1<<x for x,r in enumerate(rows) if r>>y&1) for y in range(len(masks[v]))],i))
        self.dom=tuple((1<<len(x))-1 for x in masks)
    def signature(self,a):
        if any(not (r[a[u]]>>a[v]&1) for u,v,r in self.edges):return 0
        z=self.all
        for i,x in enumerate(a):z&=self.masks[i][x]
        return z
    def exact(self):return Basis(self.signature(a) for a in product(*(range(len(x)) for x in self.masks)))
    def forest(self,order):
        p=list(range(self.n));out=[]
        def root(x):
            while p[x]!=x:x=p[x]
            return x
        for i in order:
            u,v,_=self.edges[i];a,b=root(u),root(v)
            if a!=b:p[a]=b;out.append(i)
        return tuple(sorted(out))
    def forests(self,number):
        rng=Random(871);E=list(range(len(self.edges)));out=[]
        for j in range(number):
            if j==1:E.reverse()
            elif j>1:rng.shuffle(E)
            f=self.forest(E)
            if f not in out:out.append(f)
        return out
    def arc(self,dom,z):
        dom=list(dom)
        # Remove values with no live observation; enforce internal binary AC.
        for i in range(self.n):
            dom[i]&=sum(1<<a for a in bits(dom[i]) if self.masks[i][a]&z)
        changed=True
        while changed:
            changed=False
            for u in range(self.n):
                if not dom[u]:return None
                for v,r,_ in self.adj[u]:
                    new=sum(1<<a for a in bits(dom[u]) if r[a]&dom[v])
                    if new!=dom[u]:dom[u]=new;changed=True
        return tuple(dom) if all(dom) else None
    def envelope(self,dom,z,forest):
        # Exact relaxed signature span on a forest, conditional on domains.
        selected=set(forest);seen=set()
        def tree(u,parent):
            seen.add(u)
            tab={a:Basis([self.masks[u][a]&z]) for a in bits(dom[u])}
            for v,rows,e in self.adj[u]:
                if e not in selected or v==parent:continue
                child=tree(v,u)
                for a in tab:
                    tab[a]=mul(tab[a],Basis(x for b,bs in child.items() if rows[a]>>b&1 for x in bs))
            return tab
        out=Basis([z])
        for u in range(self.n):
            if u not in seen:
                tab=tree(u,-1);out=mul(out,Basis(x for b in tab.values() for x in b))
        return out
    def discover(self,number=3,arc=True,root_only=False,initial=(),cap=1000000):
        fs=self.forests(number);L=Basis();witness=[];stats=defaultdict(int)
        for a in initial:
            if L.add(self.signature(a)):witness.append(tuple(a))
        # Forest upper bound intersects independent relaxations. Optional
        # root-only version skips the additional forest calculations below root.
        U=fullspan(self.m)
        for f in fs:
            U=meet(U,self.envelope(self.dom,self.all,f),self.m)
        stats['root_upper']=len(U);stats['forest_count']=len(fs)
        def go(dom,z,depth):
            stats['nodes']+=1
            if stats['nodes']>cap:raise RuntimeError('LIMIT')
            if not z or L.contains(U):stats['global_prunes']+=1;return
            if arc:
                dom=self.arc(dom,z)
                if dom is None:stats['ac_prunes']+=1;return
            # Project already fixed variables into z and detect incompatibility.
            for u,d in enumerate(dom):
                if not d:return
                if d.bit_count()==1:z&=self.masks[u][d.bit_length()-1]
            if not z:return
            if all(d.bit_count()==1 for d in dom):
                a=tuple(d.bit_length()-1 for d in dom);s=self.signature(a)
                stats['leaves']+=1
                if L.add(s):witness.append(a)
                return
            if not root_only:
                B=U
                for f in fs:
                    B=meet(B,self.envelope(dom,z,f),self.m);stats['envelopes']+=1
                    if L.contains(B):stats['rank_prunes']+=1;return
            # Choose small domain, high degree, then branch in fixed order.
            u=min((u for u,d in enumerate(dom) if d.bit_count()>1),key=lambda u:(dom[u].bit_count(),-len(self.adj[u])))
            for a in bits(dom[u]):
                if L.contains(U):break
                d=list(dom);d[u]=1<<a;go(tuple(d),z&self.masks[u][a],depth+1)
        go(self.dom,self.all,0)
        assert len(witness)==len(L) and U.contains(L)
        return L,witness,dict(stats)

def bits(x):
    while x:
        y=x&-x;yield y.bit_length()-1;x^=y

def random_problem(rng,n,m,L=3):
    masks=[[rng.randrange(1<<m) for _ in range(L)] for u in range(n)]
    edges=[(u,v,[rng.randrange(1<<L) for _ in range(L)]) for u in range(n) for v in range(u+1,n) if rng.random()<.5]
    return Problem(m,masks,edges)

def tests():
    rng=Random(89012);strict=None;checks=0;tot=defaultdict(int)
    for i in range(1200):
        p=random_problem(rng,rng.randrange(2,7),rng.randrange(1,9),rng.randrange(2,4));truth=p.exact();fs=p.forests(5);env=[p.envelope(p.dom,p.all,f) for f in fs];meetall=fullspan(p.m)
        for e in env:assert e.contains(truth);meetall=meet(meetall,e,p.m)
        assert meetall.contains(truth)
        if len(truth)>0 and len(meetall)==len(truth) and len(env)>1 and all(len(e)>len(truth) for e in env) and strict is None and (sum(1<<j for j in range(p.m) if any(x>>j&1 for x in truth))==p.all):
            strict=p;print('strict witness',p.m,p.masks,p.edges,'individual ranks',[len(e) for e in env],'meet rank',len(meetall),'truth',truth.canonical(),flush=True)
        for k in (0,1,5):
            a,w,st=p.discover(k,root_only=(k==0));assert a.canonical()==truth.canonical();assert all(p.signature(x) for x in w);checks+=1;tot[k]+=st['nodes']
    print('random exact span checks',checks,'nodes by mode',dict(tot))
    return strict
if __name__=='__main__':tests()
