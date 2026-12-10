"""Boolean polynomial linearization, extracting certified affine consequences.
Degree-2 local vanishing relations; optional degree-3 Macaulay prolongation.
No external dependencies. A work limit on prolongation only omits deductions.
"""
from implicit import *
from itertools import combinations
from time import perf_counter

class Ring:
    def __init__(self,d,degree):
        self.d=d;self.degree=degree;self.m=[0];self.m.extend(1<<j for j in range(d));self.m.extend(sum(1<<j for j in c) for k in range(2,degree+1) for c in combinations(range(d),k));self.idx={x:i for i,x in enumerate(self.m)};self.affmask=(1<<(d+1))-1
    def linear(self,v):return v<<1
    def prod(self,a,b):
        out=0
        while a:
            h=(a&-a).bit_length()-1;a^=1<<h;x=self.m[h];c=b
            while c:
                j=(c&-c).bit_length()-1;c^=1<<j
                out^=1<<self.idx[x|self.m[j]]
        return out
    def multiply_var(self,row,j):
        out=0;x=1<<j
        while row:
            i=(row&-row).bit_length()-1;row^=1<<i;out^=1<<self.idx[self.m[i]|x]
        return out

def quadratics(fs,d,ring):
    # All local degree <=2 vanishing functions, expressed in the global ring.
    for b,ws in fs:
        k=len(b);pairs=list(combinations(range(k),2));n=1+k+len(pairs)
        ev=[1|(w<<1)|sum(int(w>>i&1 and w>>j&1)<<(k+1+p) for p,(i,j) in enumerate(pairs)) for w in set(ws)]
        rows=list(nullspace(ev,n))
        if not rows:continue
        f=[1]+[ring.linear(x) for x in b]+[ring.prod(ring.linear(b[i]),ring.linear(b[j])) for i,j in pairs]
        for a in rows:yield xor(f[i] for i in range(n) if a>>i&1)

def cubics(fs,d,ring):
    # Full local degree <=3 vanishing space; only needed for generic factors,
    # e.g. a three-literal clause with no nonzero quadratic vanishing relation.
    for b,ws in fs:
        k=len(b);mon=[0]+[1<<i for i in range(k)]+[sum(1<<i for i in t) for r in (2,3) for t in combinations(range(k),r)]
        ev=[sum(int((w&m)==m)<<j for j,m in enumerate(mon)) for w in set(ws)]
        rows=list(nullspace(ev,len(mon)))
        if not rows:continue
        f=[]
        for m in mon:
            q=1
            for i in range(k):
                if m>>i&1:q=ring.prod(q,ring.linear(b[i]))
            f.append(q)
        for a in rows:yield xor(f[i] for i in range(len(mon)) if a>>i&1)

def poly_equations(fs,d,degree=2,workcap=100000,saturate=False,cubic_seeds=False):
    R=Ring(d,degree);P={};Q={};work=0;base=list(cubics(fs,d,R) if cubic_seeds and degree>=3 else quadratics(fs,d,R));t=perf_counter();contradiction=False
    def add(row):
        while row:
            h=row.bit_length()-1
            if h in P:row^=P[h]
            else:P[h]=row;return
    for a in base:add(a)
    n2=1+d+d*(d-1)//2;qrank=sum(h<n2 for h in P)
    if degree>=3:
        # Multiply a reduced basis of the quadratic relation space by every variable.
        # Include originals; the span is equivalent to prolonging all generators.
        qrows=[row for h,row in P.items() if h<n2];at=0
        # All new degree<=2 pivots from cubic elimination can be prolonged again.
        # An echelon pivot is immutable; each independent low-degree row is
        # queued once. This computes a degree-3 closure under bounded derivations.
        scheduled=set(P)
        while at<len(qrows) and work<workcap:
            row=qrows[at];at+=1
            for j in range(d):
                if work>=workcap:break
                work+=1;add(R.multiply_var(row,j))
            if saturate and at==len(qrows):
                new=[h for h in P if h<n2 and h not in scheduled]
                scheduled.update(new);qrows.extend(P[h] for h in new)
                # Restart in a smaller affine chart as soon as possible.
                if any(h<=d for h in new):break
    for h,row in P.items():
        if h<=d:
            ok,z=insert(Q,row>>1,row&1)
            if not ok and z:contradiction=True;break
    st={'degree':degree,'quadratics':len(base),'qrank':qrank,'rank':len(P),'gain':len(Q),'prolongations':work,'seconds':round(perf_counter()-t,4)}
    return None if contradiction else Q,st

def descend_poly(fs,d,degree=2,rounds=5,workcap=100000,saturate=False,cubic_seeds=False):
    info={'charts':[],'steps':[]}
    for _ in range(rounds):
        if not fs:break
        P,s=poly_equations(fs,d,degree,workcap,saturate,cubic_seeds);info['steps'].append(s)
        if P is None:return None,0,info
        if not P:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in P.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    from random import Random
    R=Random(519240);stats={(2,False):[0,0],(3,False):[0,0],(3,True):[0,0]};t=perf_counter()
    for k in range(600):
        d=R.randrange(1,9);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)]
        for deg,sat in ((2,False),(3,False),(3,True)):
            P,s=poly_equations(fs,d,deg,saturate=sat)
            if P is None:assert not ref;stats[deg,sat][0]+=1
            else:
                assert all(all((v&x).bit_count()%2==b for v,b in P.values()) for x in ref)
                stats[deg,sat][1]+=bool(P)
            f,d2,info=descend_poly(fs,d,deg,saturate=sat)
            actual=0 if f is None else sum(all(sig(b,x) in w for b,w in f) for x in range(1<<d2))
            assert actual==len(ref)
    print('Macaulay',1800,'exhaustive transformed-count comparisons',stats,'seconds',round(perf_counter()-t,3))
if __name__=='__main__':test()
