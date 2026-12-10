"""Integrate quadratic phases across exact affine symmetries before nonlinear search."""
from fiber import Phase,bits,xor,insert,rem,hull,gauss,reference,oracle,templates,domains
from itertools import product
from random import Random
from collections import Counter
from time import perf_counter
from functools import reduce

class Quadratic:
    def __init__(self,n,c,l,rows):self.n=n;self.c=c;self.l=l;self.rows=rows
    def q(self,x):return (self.c+(self.l&x).bit_count()+sum((self.rows[i]&x&~((1<<(i+1))-1)).bit_count() for i in bits(x)))&1
    @classmethod
    def pullback(cls,Q,a,bs):
        c=Q.q(a);l=[Q.q(a^b)^c for b in bs];rows=[0]*len(bs)
        for i,b in enumerate(bs):
            for j in range(i+1,len(bs)):
                if Q.q(a^b^bs[j])^c^l[i]^l[j]:rows[i]|=1<<j;rows[j]|=1<<i
        return cls(len(bs),c,sum(v<<i for i,v in enumerate(l)),rows)
    def integrate(self,f):
        """Sum over first f coordinates, leaving quadratic and affine checks."""
        n=self.n;rows=self.rows[:];l=self.l;c=self.c;live=(1<<n)-1;free=(1<<f)-1;power=0;pairs=0
        while free:
            i=next((i for i in bits(free) if rows[i]&free),None)
            if i is None:break
            j=next(bits(rows[i]&free));free^=(1<<i)|(1<<j);live^=(1<<i)|(1<<j);power+=1;pairs+=1
            ri=rows[i]&live;rj=rows[j]&live;li=l>>i&1;lj=l>>j&1;c^=li&lj
            l^=(rj if li else 0)^(ri if lj else 0)^(ri&rj)
            for k in bits(live):
                if ri>>k&1:rows[k]^=rj
                if rj>>k&1:rows[k]^=ri
                rows[k]&=~(1<<k)
        checks=[(rows[i]>>f,l>>i&1) for i in bits(free)];power+=free.bit_count()
        return Quadratic(n-f,c,l>>f,[rows[i]>>f for i in range(f,n)]),checks,power,pairs

def periods(D,cap=2048):
    """Find exact subgroup of periods; complete if |D| <= cap, else use zero subgroup."""
    a,bs=hull(D)
    if len(D)==1<<len(bs):return {v.bit_length()-1:v for v in bs}
    if len(D)%2 or len(D)>cap:return {}
    S=set(D);B={}
    for v in D[1:]:
        h=a^v
        if rem(B,h) and all(x^h in S for x in D):insert(B,h)
    return B

def build_map(vs):
    """Map occupancy vectors to labels; return kernel in label coordinates."""
    B={};K=[]
    for v,z in vs:
        while v:
            k=v.bit_length()-1
            if k not in B:B[k]=(v,z);break
            x,y=B[k];v^=x;z^=y
        if not v:K.append(z)
    def lift(x):
        z=0
        for k in sorted(B,reverse=True):
            if x>>k&1:v,y=B[k];x^=v;z^=y
        return x,z
    return lift,K

def occupancy(z,w,m):return xor((z>>(w*i))&((1<<w)-1) for i in range(m))

def prepare(ds,t,w,Q):
    if any(not d for d in ds):return None
    m=len(ds);H=[periods(d) for d in ds];D=[tuple(sorted(set(rem(H[i],x) for x in d))) for i,d in enumerate(ds)]
    lift,K=build_map((v,v<<(w*i)) for i,h in enumerate(H) for v in h.values())
    hulls=[hull(d) for d in D];z0=xor(a<<(w*i) for i,(a,_) in enumerate(hulls));r=t^occupancy(z0,w,m)
    proj=lambda x:lift(x)[0]
    qlift,Z=build_map((proj(v),v<<(w*i)) for i,(_,vs) in enumerate(hulls) for v in vs)
    residual,dz=qlift(proj(r))
    if residual:return None
    z0^=dz
    r,adjust=lift(t^occupancy(z0,w,m));assert r==0
    a=z0^adjust
    L=[]
    for z in Z:
        r,h=lift(occupancy(z,w,m));assert r==0;L.append(z^h)
    P=Quadratic.pullback(Q,a,K+L);P,checks,pow2,pairs=P.integrate(len(K))
    return D,z0,Z,P,checks,pow2,len(K),pairs

def transport(ds,t,w,Q,mod=None,cap=1<<20):
    p=prepare(ds,t,w,Q)
    if p is None:return 0,(0,0,0,0)
    D,z0,Z,P,checks,pow2,f,pairs=p;d=len(Z)
    # The entire sum is divisible by 2^pow2; even without enumerating quotient states.
    if mod is not None and (1<<pow2)%mod==0:return 0,(f,d,0,1)
    # Intersect the quotient parameter space with radical equations.
    E={};
    for row,r in checks:
        while row:
            i=row.bit_length()-1
            if i not in E:E[i]=(row,r);break
            x,y=E[i];row^=x;r^=y
        if not row and r:return 0,(f,d,0,0)
    free=[i for i in range(d) if i not in E]
    if 1<<len(free)>cap:return None,(f,len(free),0,0)
    S=list(map(set,D));ans=0;visited=0
    for k in range(1<<len(free)):
        y=sum((k>>j&1)<<i for j,i in enumerate(free))
        for i,(row,r) in sorted(E.items()):
            if ((row&y).bit_count()&1)^r:y|=1<<i
        z=z0^xor(Z[i] for i in bits(y));visited+=1
        if all((z>>(w*i)&((1<<w)-1)) in S[i] for i in range(len(S))):ans+=(-1)**P.q(y)
    ans*=1<<pow2
    return ans if mod is None else ans%mod,(f,len(free),visited,0)

def test():
    rng=Random(3112026);integrated=0;skip=0
    for _ in range(1000):
        f=rng.randrange(0,7);d=rng.randrange(0,6);Q=Phase(f+d,rng);P=Quadratic.pullback(Q,0,[1<<i for i in range(f+d)]);R,C,k,p=P.integrate(f)
        for y in range(1<<d):
            ref=sum((-1)**Q.q(x|(y<<f)) for x in range(1<<f));ans=0 if any((row&y).bit_count()%2!=r for row,r in C) else (1<<k)*(-1)**R.q(y);assert ans==ref
    print('1000 symbolic quadratic integrations, all boundary assignments agree',flush=True)
    for i in range(2000):
        w=rng.randrange(1,6);m=rng.randrange(1,5);ds=[]
        for j in range(m):
            # Deliberately include affine-period nonlinear domains, not only random sets.
            f=rng.randrange(w+1);bases=rng.sample(range(1<<(w-f)),rng.randrange(1,min(4,1<<(w-f))+1));ds.append(tuple((a<<f)|b for a in bases for b in range(1<<f)))
        t=rng.randrange(1<<w);Q=Phase(w*m,rng);a,s=transport(ds,t,w,Q);ref=reference(ds,t,w,Q);assert a==ref,(ds,t,a,ref,s);integrated+=s[0]
        b,st=transport(ds,t,w,Q,mod=8);assert b==ref%8;skip+=st[-1]
    print('2000 exact joint fiber transports agree; integrated dimensions',integrated,'mod8 skips',skip,flush=True)
    # Nonlinear quotient with three choices, while hidden fiber has f free bits.
    # Represent large affine periods symbolically for this scaling test, rather than listing 2^f terms.
    for f in (16,32,64,128,256):
        d=12;Q=Phase(f+d,rng);P=Quadratic.pullback(Q,0,[1<<i for i in range(f+d)]);st=perf_counter();R,C,k,p=P.integrate(f);ans=sum((-1)**R.q(y) for y in range(1<<d) if all((y>>(2*i)&3)!=3 for i in range(d//2)) and all((row&y).bit_count()%2==r for row,r in C))*(1<<k);dt=perf_counter()-st
        print(f'symbolic fiber {f}: quotient_dim={d}, nonlinear_choices={3**(d//2)}, rank={2*p}, radical={len(C)}, amplitude={ans}, integration_and_quotient_seconds={dt:.6f}',flush=True)
if __name__=='__main__':test()
