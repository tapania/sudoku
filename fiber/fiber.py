"""Exact signed quadratic oracle via affine fiber integration, no solution DAG."""
from random import Random
from itertools import product, permutations
from collections import Counter
from functools import reduce
from time import perf_counter
from pathlib import Path
import sys

def bits(x):
    while x:
        t=x&-x;yield t.bit_length()-1;x^=t

def xor(xs):
    r=0
    for x in xs:r^=x
    return r

def insert(B,x):
    while x:
        k=x.bit_length()-1
        if k not in B:B[k]=x;return True
        x^=B[k]
    return False

def rem(B,x):
    for k in sorted(B,reverse=True):
        if x>>k&1:x^=B[k]
    return x

def hull(D):
    a=D[0];B={}
    for x in D[1:]:insert(B,x^a)
    return a,tuple(B.values())

class Phase:
    def __init__(self,b,rng):
        self.b=b;self.lin=rng.getrandbits(b);self.rows=[rng.getrandbits(b-i-1)<<(i+1) for i in range(b)]
    def q(self,x):return ((self.lin&x).bit_count()+sum((self.rows[i]&x).bit_count() for i in bits(x)))&1
    def polar(self,x,y):return self.q(x^y)^self.q(x)^self.q(y)

def gauss(a,B,Q):
    # Symplectic integration of a quadratic over an affine subspace.
    # Q(a+sum u_i B_i) = c + sum l_i u_i + sum K_ij u_i u_j.
    n=len(B);c=Q.q(a);l=[Q.q(a^x)^c for x in B]
    rows=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            if Q.polar(B[i],B[j]):rows[i]|=1<<j;rows[j]|=1<<i
    live=(1<<n)-1;power=0
    while live:
        i=next((i for i in bits(live) if rows[i]&live),None)
        if i is None:
            if any(l[j] for j in bits(live)):return 0
            power+=live.bit_count();break
        j=next(bits(rows[i]&live));live^=(1<<i)|(1<<j);power+=1
        # sum_{u,v} (-1)^(uv+u A+v B)=2(-1)^(AB).
        c^=l[i]&l[j];ri=rows[i]&live;rj=rows[j]&live
        for k in bits(live):
            x=(ri>>k)&1;y=(rj>>k)&1
            l[k]^=(l[i]&y)^(l[j]&x)^(x&y)
            if x:rows[k]^=rj
            if y:rows[k]^=ri
            rows[k]&=~(1<<k)
    return (-1 if c else 1)*(1<<power)

def fiber(ds,target,width):
    """Affine hull product intersected with XOR conservation; labels are concatenated local masks."""
    H=[hull(d) for d in ds];a=xor(base<<(width*i) for i,(base,_) in enumerate(H));t=target^xor(base for base,_ in H);B={};K=[]
    for i,(_,bs) in enumerate(H):
        for x in bs:
            z=x<<(width*i);v=x
            while v:
                k=v.bit_length()-1
                if k not in B:B[k]=(v,z);break
                y,w=B[k];v^=y;z^=w
            if not v:K.append(z)
    while t:
        k=t.bit_length()-1
        if k not in B:return None
        v,z=B[k];t^=v;a^=z
    return a,K,H

def propagate(ds,target):
    """Exact projection of each affine relaxation, plus exclusive coverage when applicable."""
    while True:
        if any(not d for d in ds):return None
        H=[hull(d) for d in ds];base=xor(a for a,_ in H);r=target^base
        nxt=[]
        for i,d in enumerate(ds):
            B={}
            for j,(_,bs) in enumerate(H):
                if j!=i:
                    for v in bs:insert(B,v)
            t=rem(B,r^H[i][0]);nxt.append(tuple(x for x in d if rem(B,x)==t))
        if any(not d for d in nxt):return None
        if all(len(x)==len(y) for x,y in zip(ds,nxt)):return nxt
        ds=nxt

def split_flat(D):
    # Coordinate split into two disjoint subsets; balanced, low total affine defect.
    a,B=hull(D);best=None
    for k in bits(reduce(int.__or__,B,0)):
        L=tuple(x for x in D if not x>>k&1);R=tuple(x for x in D if x>>k&1)
        if not L or not R:continue
        score=(max(len(L),len(R)),abs(len(L)-len(R)))
        if best is None or score<best[0]:best=(score,L,R)
    assert best is not None
    return best[1:]

def oracle(ds,target,width,Q,cap=20000):
    stats=Counter()
    def go(ds):
        stats['nodes']+=1
        if stats['nodes']>cap:raise OverflowError
        ds=propagate(ds,target)
        if ds is None:stats['contradictions']+=1;return 0
        f=fiber(ds,target,width)
        if f is None:stats['contradictions']+=1;return 0
        a,B,H=f
        stats['max_fiber']=max(stats['max_fiber'],len(B))
        non=[i for i,d in enumerate(ds) if len(d)!=1<<len(H[i][1])]
        if not non:
            stats['gauss']+=1;stats['integrated_dim']+=len(B);stats['max_integrated']=max(stats['max_integrated'],len(B));return gauss(a,B,Q)
        i=min(non,key=lambda j:len(ds[j]));L,R=split_flat(ds[i]);stats['splits']+=1
        return sum(go(ds[:i]+[d]+ds[i+1:]) for d in (L,R))
    try:return go(list(map(tuple,ds))),stats
    except OverflowError:return None,stats

def templates(n):
    s=n*n;P=list(permutations(range(n)))
    return [sum(1<<((b*n+ps[b][t])*s+t*n+ps[n+t][b]) for b in range(n) for t in range(n)) for ps in product(P,repeat=2*n)]

def domains(p,T):
    s=int(len(p)**.5);cl=[sum(1<<i for i,c in enumerate(p) if c==str(d)) for d in range(1,s+1)];used=xor(cl)
    ds=[tuple(t for t in T if t&used==a) for a in cl]
    # Every cell must be covered by exactly one digit; force cells available only in one group.
    allmask=(1<<len(p))-1
    while all(ds):
        unions=[reduce(int.__or__,d,0) for d in ds];new=[]
        for i,d in enumerate(ds):
            must=allmask^reduce(int.__or__,unions[:i]+unions[i+1:],0);new.append(tuple(t for t in d if t&must==must))
        if list(map(len,new))==list(map(len,ds)):break
        ds=new
    return ds

def reference(ds,t,w,Q):
    return sum((-1)**Q.q(xor(x<<(w*i) for i,x in enumerate(xs))) for xs in product(*ds) if xor(xs)==t)

def tests():
    rng=Random(47119)
    for _ in range(1500):
        w=rng.randrange(1,6);m=rng.randrange(1,5);ds=[tuple(rng.sample(range(1<<w),rng.randrange(1,min(6,1<<w)+1))) for _ in range(m)];t=rng.randrange(1<<w);Q=Phase(w*m,rng)
        a,st=oracle(ds,t,w,Q);assert a==reference(ds,t,w,Q),(ds,t,a,st)
    print('1500 signed XOR-domain oracles matched direct enumeration',flush=True)
    for d in range(11):
        for _ in range(50):
            Q=Phase(d+1,rng);a=rng.getrandbits(d+1);B=[1<<i for i in range(d)];assert gauss(a,B,Q)==sum((-1)**Q.q(a^i) for i in range(1<<d))
    print('550 quadratic Gauss sums matched direct enumeration',flush=True)
    # Large joint affine fibers: two independent choices per block, same occupancy; kernel dimension d.
    for d in (16,32,64,128):
        # Use compact one-bit coordinates for the synthetic affine solution itself.
        Q=Phase(d,rng);st=perf_counter();ans=gauss(0,[1<<i for i in range(d)],Q);print('full cube',d,'amplitude',ans,'seconds',perf_counter()-st,flush=True)

def sudoku_test(path,refpath):
    import csv
    rng=Random(3313);T=templates(3);refs={r['name']:r['solution'] for r in csv.DictReader(open(refpath))}
    print('name,status,seconds,nodes,splits,gauss,integrated_dim,max_integrated,max_fiber',flush=True)
    for line in open(path):
        name,p=line.strip().split('\t');ds=domains(p,T);Q=Phase(729,rng);st=perf_counter();a,s=oracle(ds,(1<<81)-1,81,Q,cap=2000);dt=perf_counter()-st
        if a is not None:
            x=sum(1<<(81*(int(c)-1)+j) for j,c in enumerate(refs[name]));assert a==(-1)**Q.q(x),(name,a,s)
        print(name,'OK' if a is not None else 'LIMIT',f'{dt:.6f}',*(s[k] for k in ('nodes','splits','gauss','integrated_dim','max_integrated','max_fiber')),sep=',',flush=True)
if __name__=='__main__':
    if len(sys.argv)==3:sudoku_test(*sys.argv[1:])
    else:tests()
