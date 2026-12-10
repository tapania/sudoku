"""Quadratic colon-space / double-annihilator lift.
Q is a vector space of degree<=2 Boolean vanishing polynomials, NOT an ideal.
A^perp_Q = {b affine : a*b in Q for all a in A}.
The symmetric bilinear map is multiplication modulo Q. Double perpendicular
is a closure operator. Rectangles generate only consequences; exact rank
coverage ensures every original bilinear equation is still enforced.
"""
from rectangles import *

class Ring:
    def __init__(self,d):
        self.d=d;self.m=[0]+[1<<i for i in range(d)]+[a|b for a,b in combinations([1<<i for i in range(d)],2)];self.idx={x:i for i,x in enumerate(self.m)}
        self.maps=[[self.idx[x|y] for y in self.m[:d+1]] for x in self.m[:d+1]]
    def mul(self,a,b):
        z=0
        for x in bits(a):
            m=self.maps[x.bit_length()-1]
            for y in bits(b):z^=1<<m[y.bit_length()-1]
        return z

def normal(p,mask,x):
    while x&mask:
        h=(x&mask).bit_length()-1;x^=p[h][0]
    return x

class Pencil:
    def __init__(self,d,edges):
        self.R=Ring(d);self.rows=[self.R.mul(a,b) for a,b in edges];self.Q={}
        for q in self.rows:insert(self.Q,q)
        self.mask=sum(1<<h for h in self.Q);self.cache={};self.calls=0
    def colon(self,a):
        if a in self.cache:return self.cache[a]
        P={};out=[];self.calls+=1
        for j in range(self.R.d+1):
            x=normal(self.Q,self.mask,self.R.mul(a,1<<j));ok,t=insert(P,x,1<<j)
            if not ok:out.append(t)
        self.cache[a]=out;return out
    def perp(self,A):
        if not A:return [1<<j for j in range(self.R.d+1)]
        B=self.colon(A[0])
        for a in A[1:]:
            if not B:break
            B=intersect(B,self.colon(a))
        return B
    def close(self,A):
        B=self.perp(A);AA=self.perp(B)
        # B=AA^perp exactly by Galois connection.
        return AA,B
    def products(self,A,B):return [self.R.mul(a,b) for a in A for b in B]

def edges_from(fs):
    edges=set();rest=[]
    for b,w in fs:
        if len(set(w))==1<<len(b):continue
        a=indicator_forms(b,w)
        if a is None:rest.append((b,w));continue
        for x,y in combinations(a,2):edges.add(tuple(sorted((x^1,y^1))))
    return sorted(edges),rest

def compile_lift(fs,d,seedcap=12,paircap=12):
    edges,rest=edges_from(fs);P=Pencil(d,edges);cover={};out=[];ps=[];stats=dict(qrank=len(P.Q),edges=len(edges),rectangles=0,max_gain=0,colon_calls=0,covered=0,rest=len(rest),residual=0,probes=[])
    def add(A,B):
        b=basis(x>>1 for x in A+B);p=tagged(b)
        a=[(coords(p,x>>1)<<1)|((x&1)^1) for x in A];bb=[(coords(p,x>>1)<<1)|((x&1)^1) for x in B]
        out.append((b,[]));ps.append(rectangle(a,bb))
    deg=defaultdict(int)
    for a,b in edges:deg[a]+=1;deg[b]+=1
    seeds=sorted(deg,key=lambda a:(-deg[a],a))[:seedcap]
    # First score pairs by dimension of their common colon space. Pair scoring
    # uses no quadratic expansion. Compute double annihilators for top pairs.
    candidates=[]
    for a,b in combinations(seeds,2):
        B=intersect(P.colon(a),P.colon(b))
        if len(B)>=2:candidates.append((len(B),a,b,B))
    candidates.sort(key=lambda z:(-z[0],z[1],z[2]));seen=set();rects=[]
    for _,a,b,B in candidates[:paircap]:
        A=P.perp(B)
        if len(A)<2:continue
        # All rows are in Q; check and deduplicate by their product span.
        R={}
        for q in P.products(A,B):
            assert normal(P.Q,P.mask,q)==0;insert(R,q)
        # Rank signature canonicalize by pivot elimination.
        rr={h:v for h,(v,t) in R.items()}
        for h in sorted(rr):
            for j in rr:
                if j>h and rr[j]>>h&1:rr[j]^=rr[h]
        key=tuple(rr[h] for h in sorted(rr))
        if key in seen:continue
        seen.add(key)
        if len(R)>=4:rects.append((len(R),A,B,key))
    # Choose maximal rank increment, then retain independent original
    # products not covered. Spanning equality proves equivalence.
    while rects:
        best=None
        for i,(r,A,B,Q) in enumerate(rects):
            C=dict(cover);gain=sum(insert(C,q)[0] for q in Q)
            if best is None or gain>best[0]:best=gain,i,C
        gain,i,C=best
        if gain<4:break
        _,A,B,Q=rects.pop(i);cover=C;add(A,B);stats['probes'].append((A,B,gain));stats['rectangles']+=1;stats['max_gain']=max(stats['max_gain'],gain)
    stats['covered']=len(cover)
    for (a,b),q in zip(edges,P.rows):
        if insert(cover,q)[0]:add([a],[b]);stats['residual']+=1
    assert len(cover)==len(P.Q)
    for b,w in rest:
        p,_=expand([1<<i for i in range(len(b))],w);out.append((b,w));ps.append(p)
    stats['colon_calls']=P.calls;return out,ps,stats

def count_colon(fs,d,seedcap=12,paircap=12,**kw):
    a,p,s=compile_lift(fs,d,seedcap,paircap);c,t=count_sep(a,d,packets=p,**kw);t.update(s);return c,t

def test():
    R=Random(519263);t=perf_counter();mx=0;cover=0
    for i in range(500):
        d=R.randrange(1,9);fs=[]
        for _ in range(R.randrange(0,9)):
            b=basis(R.randrange(1<<d) for j in range(R.randrange(1,5)));k=len(b);a=R.randrange(1<<k);w=[a]+[a^(1<<j) for j in range(k)] if R.randrange(3) else [x for x in range(1<<k) if R.randrange(2)]
            fs.append((b,w))
        ref=sum(all(local_form(b,x) in w for b,w in fs) for x in range(1<<d));c,s=count_colon(fs,d,cap=2048);assert c==ref,(fs,ref,c,s);mx=max(mx,s['max_gain']);cover+=s['covered']
        edges,_=edges_from(fs);p=Pencil(d,edges);A=basis(R.randrange(1<<(d+1)) for _ in range(2));AA,B=p.close(A);assert len(intersect(AA,A))==len(A) and len(intersect(B,p.perp(AA)))==len(B)==len(p.perp(AA))
    print('colon lift: 500 exact count and double-annihilator tests, largest rank gain',mx,'total rectangle rank',cover,'seconds',round(perf_counter()-t,3))
if __name__=='__main__':test()
