"""Matrix-free exact column spans and compositional representatives over F2.
No ambient tensor expansion in production. Small reference tests only.
"""
from itertools import product
from random import Random
from time import perf_counter
from math import prod

def basis(xs):
    p={}
    for x in xs:
        while x:
            h=(x&-x).bit_length()-1
            if h in p:x^=p[h]
            else:p[h]=x;break
    return p

def columns(rows,dims):
    m=len(rows);b={0:(1<<m)-1} if m else {}
    for j,d in sorted(enumerate(dims),key=lambda p:p[1]):
        c=[0]*d
        for i,v in enumerate(rows):
            x=v[j]
            while x:
                h=(x&-x).bit_length()-1;x^=1<<h;c[h]|=1<<i
        # All full columns are products. Retaining reduced column vectors is safe.
        b=basis(x&y for x in b.values() for y in c)
        if len(b)==m and all(all(v) for v in rows):break
    return list(b.values())

def representatives(rows,dims,k):
    m=len(rows);cols=columns(rows,dims);mask=(1<<m)-1;keep=0
    for _ in range(k):
        p=basis(c&mask for c in cols)
        if not p:break
        z=sum(1<<i for i in p);keep|=z;mask^=z
    return [i for i in range(m) if keep>>i&1]

def explicit(row,dims):
    z=1;w=1
    for x,d in zip(row,dims):
        z=sum(z<<(j*w) for j in range(d) if x>>j&1);w*=d
    return z

def cap_query(rows,q,k):return min(k,sum((r&q).bit_count()%2 for r in rows))

def factor(mat,n):
    # Exact GF2 row factorization; coefficients are on original pivot residuals.
    piv={};bs=[];us=[]
    for x in mat:
        t=0
        while x:
            h=x.bit_length()-1
            if h in piv:
                v,j=piv[h];x^=v;t^=1<<j
            else:
                j=len(bs);piv[h]=(x,j);bs.append(x);t^=1<<j;break
        us.append(t)
    vs=[sum(((x>>j)&1)<<i for i,x in enumerate(bs)) for j in range(n)]
    return us,vs,len(bs)

class Graph:
    def __init__(self,domains,edges):
        self.domains=domains;self.n=len(domains);self.edges=edges
        self.fs=[factor(a,domains[v]) for u,v,a in edges];self.work=0;self.peakrank=0;self.peakraw=1
    def cross(self,a,b):
        return all(mat[a[u]]>>b[v]&1 if u in a and v in b else mat[b[u]]>>a[v]&1 if v in a and u in b else True for u,v,mat in self.edges)
    def compact(self,states,S,k):
        es=[i for i,(u,v,_) in enumerate(self.edges) if (u in S)!=(v in S)]
        dims=[self.fs[i][2] for i in es];self.peakraw=max(self.peakraw,prod(dims));rows=[]
        for a in states:
            rows.append(tuple(self.fs[i][0][a[self.edges[i][0]]] if self.edges[i][0] in S else self.fs[i][1][a[self.edges[i][1]]] for i in es))
        keep=representatives(rows,dims,k);self.peakrank=max(self.peakrank,len(keep));return [states[i] for i in keep]
    def merge(self,A,B,Sa,Sb,k):
        self.work+=len(A)*len(B)
        return self.compact([a|b for a in A for b in B if self.cross(a,b)],Sa|Sb,k)
    def tree(self,t,k):
        if isinstance(t,int):return self.compact([{t:x} for x in range(self.domains[t])],{t},k),{t}
        a,Sa=self.tree(t[0],k);b,Sb=self.tree(t[1],k);return self.merge(a,b,Sa,Sb,k),Sa|Sb
    def suffix(self,order,k):
        # Compile exact suffix feasibility bases; never need K layers here.
        suffix=[[{}]];S=set()
        for v in order[:0:-1]:
            a=self.merge(suffix[-1],[{v:x} for x in range(self.domains[v])],S,{v},1);suffix.append(a);S.add(v)
        front=[{}]
        for i,v in enumerate(order):
            out=[]
            for a in front:
                for x in range(self.domains[v]):
                    b={v:x}
                    if self.cross(a,b) and any(self.cross(a|b,c) for c in suffix[len(order)-1-i]):out.append(a|b)
                    if len(out)==k:break
                if len(out)==k:break
            front=out
        return front
    def exact(self):
        return [dict(enumerate(x)) for x in product(*(range(d) for d in self.domains)) if all(mat[x[u]]>>x[v]&1 for u,v,mat in self.edges)]

def balanced(ns):
    if len(ns)==1:return ns[0]
    m=len(ns)//2;return balanced(ns[:m]),balanced(ns[m:])

def tests():
    rng=Random(7611);checks=0
    for _ in range(1200):
        dims=[rng.randrange(1,4) for _ in range(rng.randrange(0,5))];m=rng.randrange(1,25);rows=[tuple(rng.randrange(1<<d) for d in dims) for _ in range(m)];full=[explicit(a,dims) for a in rows]
        cols=columns(rows,dims);assert len(cols)==len(basis(full));
        for k in (1,2,5):
            keep=representatives(rows,dims,k);ss=[full[i] for i in keep]
            # Greedy row identities exactly match full dense layers.
            mask=list(range(m));ref=[]
            for j in range(k):
                b={};chosen=[]
                for i in mask:
                    x=full[i]
                    while x:
                        h=(x&-x).bit_length()-1
                        if h in b:x^=b[h]
                        else:b[h]=x;chosen.append(i);break
                ref+=chosen;mask=[i for i in mask if i not in chosen]
            assert keep==sorted(ref)
            for j in range(5):
                q=rng.getrandbits(prod(dims));assert cap_query(full,q,k)==cap_query(ss,q,k);checks+=1
    print('1200 implicit/dense rank checks; 3600 exact layer identity comparisons;',checks,'query comparisons')
    for _ in range(500):
        n=rng.randrange(2,8);ds=[rng.randrange(1,4) for i in range(n)];es=[]
        for u in range(n):
            for v in range(u+1,n):
                if rng.randrange(3)==0:es.append((u,v,[rng.randrange(1<<ds[v]) for x in range(ds[u])]))
        g=Graph(ds,es);sol=g.exact();order=list(range(n));rng.shuffle(order)
        for k in (1,2,5):
            for res in (g.tree(balanced(order),k)[0],g.suffix(order,k)):
                assert len(res)==min(k,len(sol)) and len({tuple(a[i] for i in range(n)) for a in res})==len(res) and all(a in sol for a in res)
    print('500 graph instances, 3000 independent tree/suffix count-and-witness tests passed')
    # Explicit high raw boundary, favorable equality structure. The two sides
    # each have only two boundary vectors, but the center cut has n*n bonds.
    for n in (4,8,16,32):
        es=[(i,i+1,[1,2]) for i in range(n-1)]+[(i,i+1,[1,2]) for i in range(n,2*n-1)]+[(i,j,[1,2]) for i in range(n) for j in range(n,2*n)]
        g=Graph([2]*(2*n),es);t=perf_counter();r,_=g.tree((balanced(list(range(n))),balanced(list(range(n,2*n)))),2);assert len(r)==2
        print('dense correlated graph',2*n,'nodes',len(es),'raw log2 dimension',g.peakraw.bit_length()-1,'peak reps',g.peakrank,'pairs tried',g.work,'seconds',round(perf_counter()-t,5))
    # Boundary product with no local global symmetry shortcut needed: arbitrary
    # 128 distinct pure tensors from 64 2-dimensional factors. Full rank often
    # obtained well before consuming all factors; verifies no huge allocation.
    rows=[tuple(1+(rng.randrange(3)) for j in range(64)) for i in range(128)];t=perf_counter();d=len(columns(rows,[2]*64));assert d==128
    print('128 pure tensors, ambient 2^64, exact full rank',d,'seconds',round(perf_counter()-t,5))
if __name__=='__main__':tests()
