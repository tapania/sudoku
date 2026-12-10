"""Construct the exact minimum-width GF2 linear program for a fixed order.
Uses only suffix representative tensors and actual cross-compatibility queries.
No explicit ambient tensors or full prefix/suffix matrix in production.
"""
from matrix_free import Graph, basis, balanced
from itertools import product
from random import Random
from pathlib import Path
from fractions import Fraction as F
import sys
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/('layers' if (root/'layers').exists() else 'shtuka_layers')))
from linear_oracle import apply, exact_layers, compile_oracle, query, backward_sample

class Coordinates:
    def __init__(self):self.piv={};self.states=[]
    def insert(self,v,s):
        c=0
        while v:
            h=(v&-v).bit_length()-1
            if h in self.piv:
                x,z=self.piv[h];v^=x;c^=z
            else:
                z=1<<len(self.states);self.states.append(s);self.piv[h]=(v,c^z);return z
        return c

def compile_graph(g,order):
    # Build true suffix span bases at every proper cut. The empty suffix is 1.
    suffix=[[{}]];S=set()
    for v in order[:0:-1]:
        suffix.append(g.merge(suffix[-1],[{v:x} for x in range(g.domains[v])],S,{v},1));S.add(v)
    front=[{}];maps=[];widths=[1]
    for i,v in enumerate(order):
        co=Coordinates();step=[];qs=suffix[len(order)-1-i]
        for a in range(g.domains[v]):
            mat=[];b={v:a}
            for p in front:
                if not g.cross(p,b):mat.append(0);continue
                x=p|b;signature=sum(int(g.cross(x,q))<<j for j,q in enumerate(qs));mat.append(co.insert(signature,x))
            step.append(tuple(mat))
        front=co.states;widths.append(len(front));maps.append(step)
    # Empty problem can be represented with width zero throughout. Otherwise
    # the initial empty prefix has exactly one nonzero residual function.
    if not front:return None,[0]*(len(order)+1),[len(x) for x in reversed(suffix)]
    return maps,widths,[len(x) for x in reversed(suffix)]

def value(maps,path):
    v=1
    for step,a in zip(maps,path):v=apply(v,step[a])
    return v

def exact_count(maps):
    from collections import Counter
    w={1:1}
    for step in maps:
        out=Counter()
        for v,c in w.items():
            for T in step:
                x=apply(v,T)
                if x:out[x]+=c
        w=out
    return w.get(1,0)

def true_width(g,order,sol):
    # Independent reference, only for small graphs: build entire cut matrix
    # from enumerated solutions, zero rows/cols irrelevant to rank.
    widths=[]
    for i in range(len(order)+1):
        qs={};rows={}
        for x in sol:
            a=tuple(x[j] for j in order[:i]);b=tuple(x[j] for j in order[i:]);j=qs.setdefault(b,len(qs));rows[a]=rows.get(a,0)|(1<<j)
        widths.append(len(basis(rows.values())))
    return widths

def tests():
    rng=Random(8924);nwords=0;maxrank=0;count=0
    for _ in range(500):
        n=rng.randrange(2,8);ds=[rng.randrange(1,4) for i in range(n)];es=[]
        for u in range(n):
            for v in range(u+1,n):
                if rng.randrange(3)==0:es.append((u,v,[rng.randrange(1<<ds[v]) for x in range(ds[u])]))
        g=Graph(ds,es);sol=g.exact();order=list(range(n));rng.shuffle(order);maps,widths,suf=compile_graph(g,order);assert widths==true_width(g,order,sol);maxrank=max(maxrank,max(widths))
        if maps is None:assert not sol;continue
        truth={tuple(x[i] for i in order) for x in sol}
        for p in product(*(range(ds[i]) for i in order)):
            assert bool(value(maps,p))==(p in truth);nwords+=1
        assert exact_count(maps)==len(sol)
        for K in (1,2,5):
            rows,_=exact_layers(maps,1,K);assert len(rows)==min(K,len(sol)) and all(p in truth for v,p in rows)
        tables,stats=compile_oracle(maps,1,F(1,5),F(1,100),rng);assert query(tables[-1],1)==len(sol)
        for _ in range(5):assert backward_sample(maps,tables,1,rng) in truth;count+=1
    print('500 exact minimum-width programs,',nwords,'all-word acceptance checks,',count,'verified backward samples; max rank',maxrank)
    # High ambient but actual observable rank 2; 2^1024 interface.
    n=32;es=[(i,i+1,[1,2]) for i in range(n-1)]+[(i,i+1,[1,2]) for i in range(n,2*n-1)]+[(i,j,[1,2]) for i in range(n) for j in range(n,2*n)]
    g=Graph([2]*(2*n),es);m,w,s=compile_graph(g,list(range(2*n)));assert exact_count(m)==2 and max(w)==2 and max(s)==2
    print('64-node dense correlated family, ambient 2^1024, minimum width',max(w),'suffix span',max(s),'count',exact_count(m))
    # A bad cut ordering has genuinely exponential reachable AND observable
    # rank, despite rank2 local matrices. Every prefix bit needs to match its
    # independent suffix bit. Interleaving cuts width back to two.
    for n in (4,8,10):
        g=Graph([2]*(2*n),[(i,n+i,[1,2]) for i in range(n)])
        m,w,s=compile_graph(g,list(range(2*n)));assert max(w)==max(s)==1<<n and exact_count(m)==1<<n
        h=Graph(g.domains,g.edges);m2,w2,s2=compile_graph(h,[j for i in range(n) for j in (i,i+n)]);assert max(w2)==2 and exact_count(m2)==1<<n
        print('independent matches',n,'bad order width',max(w),'good order width',max(w2),'count',1<<n)
def barrier():
    # Each equality-equality-NAND triangle is uniquely solvable (000), but
    # every value is supported on each individual incident relation.
    # Put the third vertex of every triangle last: the suffix alone has 2^m
    # independent choices, yet the true global indicator has rank one.
    for m in (4,8,10):
        n=3*m;es=[]
        for i in range(m):es.extend(((2*i,2*i+1,[1,2]),(2*i+1,2*m+i,[1,2]),(2*i,2*m+i,[3,1])))
        for u,v,mat in es:assert all(mat) and (mat[0]|mat[1])==3
        g=Graph([2]*n,es);maps,w,s=compile_graph(g,list(range(n)));assert exact_count(maps)==1 and max(w)==1 and max(s)>=1<<m
        print('unique arc-consistent triangles',m,'true width',max(w),'suffix rank',max(s))
if __name__=='__main__':tests();barrier()
