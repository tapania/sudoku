"""Exact local recombination cubes and Gaussian integer phase integration."""
from random import Random
from itertools import product
from collections import Counter
from functools import reduce
from check_sampler import sudoku_edges,labels,grids4,reference,exchange

# q: c + sum lin_i*x_i + 2 sum adj_ij*x_i*x_j mod 4.
# Represent a polynomial by a dict indexed by square-free bit masks.
def add(q,k,a):
    z=(q.get(k,0)+a)%4
    if z:q[k]=z
    elif k in q:del q[k]
def parity_poly(mask,constant=0):
    bits=[i for i in range(mask.bit_length()) if mask>>i&1];q={0:constant} if constant else {}
    for i in bits:add(q,1<<i,1 if not constant else -1)
    for j,i in enumerate(bits):
        for k in bits[:j]:add(q,(1<<i)|(1<<k),2)
    return q

def evalq(q,x):return sum(c for m,c in q.items() if m&x==m)%4

ROOTS=((1,0),(0,1),(-1,0),(0,-1))
def zmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def zadd(a,b):return (a[0]+b[0],a[1]+b[1])
def gauss(q,d):
    q=dict(q);live=(1<<d)-1;z=(1,0)
    while live:
        i=next((i for i in range(d) if live>>i&1 and q.get(1<<i,0)&1),None)
        if i is not None:
            # Odd coefficient elimination: (1+i^l) i^(-l A), A a binary linear form.
            b=1<<i;l=q.pop(b);A=0
            for m in list(q):
                if m&b:
                    assert m.bit_count()==2 and q[m]==2;A^=m^b;del q[m]
            for m,c in parity_poly(A).items():add(q,m,-l*c)
            z=zmul(z,zadd((1,0),ROOTS[l]));live^=b;continue
        # All coefficients are even except a constant. Eliminate a coupled pair.
        edge=next((m for m in q if m.bit_count()==2),None)
        if edge is None:
            if any(q.get(1<<i)==2 for i in range(d) if live>>i&1):return (0,0)
            return zmul(zmul(z,(1<<live.bit_count(),0)),ROOTS[q.get(0,0)])
        a=edge&-edge;b=edge^a;del q[edge];ca=q.pop(a,0)//2;cb=q.pop(b,0)//2;A=B=0
        for m in list(q):
            if m&a:A^=m^a;del q[m]
            elif m&b:B^=m^b;del q[m]
        # Multiply affine linear forms over F2; x_i^2=x_i.
        am=([0] if ca else [])+[1<<i for i in range(d) if A>>i&1];bm=([0] if cb else [])+[1<<i for i in range(d) if B>>i&1]
        for x in am:
            for y in bm:add(q,x|y,2)
        z=zmul(z,(2,0));live^=edge
    return zmul(z,ROOTS[q.get(0,0)])

# All Gaussian arithmetic in the oracle uses exact pairs of Python ints.
def components(x,y,E):
    D=[i for i in range(len(x)) if x[i]!=y[i]];p=list(range(len(x)))
    def root(i):
        while i!=p[i]:i=p[i]
        return i
    for u,v,t in E:
        if u in D and v in D and (not t(x[u],y[v]) or not t(y[u],x[v])):p[root(u)]=root(v)
    C=sorted({root(i) for i in D});return [C.index(root(i)) if i in D else -1 for i in range(len(x))],len(C)

def cube_phase(x,y,E,phase):
    C,d=components(x,y,E);q={}
    for i,(a,b) in enumerate(zip(x,y)):
        e=phase(i,a);add(q,0,e)
        if C[i]>=0:add(q,1<<C[i],phase(i,b)-e)
    for u,v,t in E:
        a,b=x[u],y[u];c,dv=x[v],y[v];i,j=C[u],C[v]
        z=t(a,c);assert z;add(q,0,2*(z<0))
        if i==j:
            if i>=0:add(q,1<<i,2*((t(b,dv)<0)^(z<0)))
        elif i<0:add(q,1<<j,2*((t(a,dv)<0)^(z<0)))
        elif j<0:add(q,1<<i,2*((t(b,c)<0)^(z<0)))
        else:
            A,B,D=t(b,c),t(a,dv),t(b,dv);assert A and B and D
            add(q,1<<i,2*((A<0)^(z<0)));add(q,1<<j,2*((B<0)^(z<0)));add(q,(1<<i)|(1<<j),2*((z<0)^(A<0)^(B<0)^(D<0)))
    return C,d,q

def rec(x,y,C,b):return tuple(y[i] if j>=0 and b>>j&1 else x[i] for i,j in enumerate(C))

def main():
    rng=Random(6371);N=2000
    for _ in range(N):
        d=rng.randrange(1,11);q={};add(q,0,rng.randrange(4))
        for i in range(d):
            add(q,1<<i,rng.randrange(4))
            for j in range(i):add(q,(1<<i)|(1<<j),2*rng.randrange(2))
        assert gauss(q,d)==reduce(zadd,(ROOTS[evalq(q,x)] for x in range(1<<d)),(0,0))
    print('quaternary Gauss integration',N,'exact checks')
    S=[labels(g,2)[0] for g in grids4()];E=sudoku_edges(2);Sset=set(S);maxc=0
    for _ in range(500):
        x,y=rng.choices(S,k=2);phasevals={(i,a):rng.randrange(4) for i in range(4) for a in (x[i],y[i])};phase=lambda i,a:phasevals[i,a]
        C,d,q=cube_phase(x,y,E,phase);assert 2**d==exchange(x,y,E,set())[0];maxc=max(maxc,d);seen=set();z=(0,0)
        for b in range(1<<d):
            a=rec(x,y,C,b);assert a in Sset and a not in seen;seen.add(a);sign=reduce(int.__mul__,(t(a[u],a[v]) for u,v,t in E),1);w=zmul((sign,0),ROOTS[sum(phase(i,v) for i,v in enumerate(a))%4]);assert w==ROOTS[evalq(q,b)];z=zadd(z,w)
        assert gauss(q,d)==z
    print('Sudoku exchange cubes 500 exact checks; largest sampled cube',1<<maxc)
    # Dense graph with no global affine assumption: a pairwise-compatible binary
    # subcube within each ternary factor, with arbitrary signed cross interactions.
    d=100;E=[]
    for i in range(d):
        for j in range(i+1,d):
            tab=[[rng.choice([-1,1]) for _ in range(2)]+[0] for _ in range(2)]+[[0,0,1]];E.append((i,j,lambda a,b,t=tab:t[a][b]))
    x=(0,)*d;y=(1,)*d;pv=[[rng.randrange(4) for _ in range(2)] for _ in range(d)];C,k,q=cube_phase(x,y,E,lambda i,a:pv[i][a]);assert k==d
    # Exact Gaussian integers, no enumeration of the 2^100 cube.
    z=gauss(q,k);print('dense binary exchange cube dimension',k,'Gaussian amplitude',z)
if __name__=='__main__':main()
