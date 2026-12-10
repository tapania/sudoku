"""Exact signed affine incidence solver for generalized Sudoku.
No reliance on uniqueness; optional budgets are explicitly inconclusive.
"""
from collections import Counter
from functools import reduce
from itertools import product
from time import perf_counter
from random import Random
import sys

# Equations encoded as (coefficient bits << 1) | rhs. RREF indexed by highest bit.
def add(B,e):
    for r in B:
        if e & (1<<(r.bit_length()-1)): e^=r
    if e<2:return B if e==0 else None
    h=1<<(e.bit_length()-1)
    return tuple(sorted([r^e if r&h else r for r in B]+[e],reverse=True))
def red(B,e):
    for r in B:
        if e & (1<<(r.bit_length()-1)):e^=r
    return e

def rank(xs):
    B={}
    for x in xs:
        while x:
            h=x.bit_length()-1
            if h in B:x^=B[h]
            else:B[h]=x;break
    return len(B)

def bits(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b

def compile_sudoku(p,candidates=None):
    s=int(len(p)**.5);n=int(s**.5);assert s*s==len(p) and n*n==s
    houses=[[r*s+c for c in range(s)] for r in range(s)]+[[r*s+c for r in range(s)] for c in range(s)]+[[(b*n+r)*s+t*n+c for r in range(n) for c in range(n)] for b in range(n) for t in range(n)]
    D=[(1<<(int(c)-1)) if c not in '.0' else (1<<s)-1 for c in p]
    if candidates is not None:D=[x&y for x,y in zip(D,candidates)]
    while True:
        old=D[:]
        for H in houses:
            fixed=0
            for c in H:
                x=D[c]
                if not x:return None
                if not x&(x-1):
                    if fixed&x:return None
                    fixed|=x
            for c in H:
                if D[c]&(D[c]-1):D[c]&=~fixed
            for d in range(s):
                b=1<<d;cells=[c for c in H if D[c]&b]
                if not cells:return None
                if len(cells)==1:D[cells[0]]=b
        if old==D:break
    # One anchor per cell; the remaining one-hot coordinates are independent bits.
    forms=[];constraints=[];V=0
    for d in D:
        a=list(bits(d));f=[0]*s;xs=[]
        if not a:return None
        for k in a[1:]:
            v=1<<(V+1);V+=1;xs.append(v);f[k]=v
        f[a[0]]=1^reduce(int.__xor__,xs,0)
        forms.append(f)
        if len(xs)>1:constraints.append(tuple(xs))
    B=()
    for H in houses:
        for d in range(s):
            B=add(B,1^reduce(int.__xor__,(forms[c][d] for c in H),0))
            if B is None:return None
    # Convert all forms to free parameter coordinates by quotienting pivot variables.
    piv={r.bit_length()-2 for r in B};free=[i for i in range(V) if i not in piv];R=len(free)
    def pack(e):
        e=red(B,e);return (e&1)|sum(1<<(j+1) for j,i in enumerate(free) if e>>(i+1)&1)
    return R,tuple(tuple(pack(e) for e in f) for f in constraints),tuple(tuple(pack(e) for e in f) for f in forms)

def image(fs):
    base=sum((x&1)<<j for j,x in enumerate(fs));cols={}
    for j,e in enumerate(fs):
        for i in bits(e>>1):cols[i]=cols.get(i,0)^(1<<j)
    B={}
    for x in cols.values():
        while x:
            h=x.bit_length()-1
            if h in B:x^=B[h]
            else:B[h]=x;break
    out=[base]
    for x in B.values():out += [v^x for v in out]
    return out

def restrict(B,fs,val):
    for i,e in enumerate(fs):
        B=add(B,e^(val>>i&1))
        if B is None:return None
    return B

class Limit(Exception):pass
class Incidence:
    def __init__(self,R,fs,cap=None,signed=True):
        self.R=R;self.fs=fs;self.cap=cap;self.signed=signed;self.stats=Counter();self.memo={}
    def eval(self,B=(),remaining=None,k=None,jet=False):
        """Zero or exact integer count; k gives residue. jet gives (parity, XOR parameters)."""
        if remaining is None:remaining=tuple(range(len(self.fs)))
        def go(B,rem):
            if B is None:return (0,0) if jet else 0
            self.stats['calls']+=1
            if self.cap is not None and self.stats['calls']>self.cap:raise Limit
            key=(B,rem,k,jet)
            if key in self.memo:self.stats['hits']+=1;return self.memo[key]
            zero=(0,0) if jet else 0
            pending=[];best=None;observable=[]
            for i in rem:
                f=tuple(red(B,e) for e in self.fs[i]);im=image(f);yes=[x for x in im if x.bit_count()<=1]
                if not yes:self.stats['contradictions']+=1;self.memo[key]=zero;return zero
                if len(yes)==len(im):continue
                no=[x for x in im if x.bit_count()>1];neg=self.signed and 1+len(no)<len(yes)
                score=(min(len(yes),1+len(no)) if self.signed else len(yes),len(yes),-len(im))
                pending.append(i);observable.extend(e>>1 for e in f)
                if best is None or score<best[0]:best=(score,i,f,yes,no,neg)
            dim=self.R-len(B)
            # Uniform affine directions not seen by any pending condition. For
            # first label moments >=2 directions kill both scalar and tangent.
            cutoff=2 if jet else k
            if cutoff is not None and dim-rank(observable)>=cutoff:
                self.stats['filtered']+=1;self.memo[key]=zero;return zero
            if best is None:
                self.stats['leaves']+=1
                if jet:
                    if dim>1:out=zero
                    else:
                        # Each pivot variable is rhs XOR remaining free bits.
                        a=sum((r&1)<<(r.bit_length()-2) for r in B)
                        if dim==0:out=(1,a)
                        else:
                            piv={r.bit_length()-2 for r in B};i=next(j for j in range(self.R) if j not in piv);v=(1<<i)|sum(1<<(r.bit_length()-2) for r in B if r>>(i+1)&1);out=(0,v)
                else:out=1<<dim
            else:
                _,i,f,yes,no,neg=best;rest=tuple(j for j in pending if j!=i)
                self.stats['signed' if neg else 'positive']+=1
                branches=([(1,B)]+[(-1,restrict(B,f,x)) for x in no]) if neg else [(1,restrict(B,f,x)) for x in yes]
                if jet:
                    a=z=0
                    for _,b in branches:
                        p,v=go(b,rest);a^=p;z^=v
                    out=(a,z)
                else:out=sum(s*go(b,rest) for s,b in branches)
            if not jet and k is not None:out%=1<<k
            self.memo[key]=out;return out
        return go(B,remaining)

def linear_form(B,x):
    for r in B:
        if x & (1<<(r.bit_length()-1)): x^=r
    return x

def affines(points):
    """Disjoint greedy affine cover: at minimum merge pairs into lines."""
    todo=set(points);out=[]
    while todo:
        a=min(todo);F={a};bs=[]
        # Grow a flat by a whole parallel coset, never by partial overlap.
        for b in sorted(todo-{a}):
            v=a^b
            if b in F:continue
            G={x^v for x in F}
            if G<=todo:F|=G;bs.append(v)
        todo-=F;out.append((a,tuple(bs)))
    return out

def restrict_flat(B,fs,flat):
    a,bs=flat;basis=()
    for x in bs:basis=add(basis,x<<1)
    width=len(fs);r=[red(basis,1<<(j+1))>>1 for j in range(width)];a=red(basis,a<<1)>>1
    for k in range(width):
        if any(x>>k&1 for x in r):
            e=reduce(int.__xor__,(fs[j] for j in range(width) if r[j]>>k&1),a>>k&1)
            B=add(B,e)
            if B is None:return None
    return B

def normalize(fs,R):
    B={};d=0;out=[]
    for f in fs:
        g=[]
        for e in f:
            x=e>>1;z=e&1
            while x:
                h=x.bit_length()-1
                if h not in B:
                    y=1<<(d+1);d+=1;B[h]=(x,z^y);z=y;break
                a,b=B[h];x^=a;z^=b
            g.append(z)
        out.append(tuple(g))
    # Affine section and (if needed) one kernel generator.
    maps=[0]*R;ker=0
    if R-d==1:ker=1<<next(i for i in range(R) if i not in B)
    for h,(x,z) in sorted(B.items()):
        tail=x^(1<<h);maps[h]=reduce(int.__xor__,(maps[j] for j in bits(tail)),z)
        if (tail&ker).bit_count()&1:ker|=1<<h
    return tuple(out),d,maps,ker

def pull(jet,maps):
    p,z=jet
    return p,sum((((e&1)*p)^((e>>1&z).bit_count()&1))<<i for i,e in enumerate(maps))

def param(B,R,fs):
    piv={e.bit_length()-2 for e in B};free=[i for i in range(R) if i not in piv];d=len(free)
    def pack(e):
        e=red(B,e);return (e&1)|sum(1<<(j+1) for j,i in enumerate(free) if e>>(i+1)&1)
    return d,tuple(tuple(pack(e) for e in f) for f in fs),[pack(1<<(i+1)) for i in range(R)]

class Canonical(Incidence):
    """Canonical affine image memoization, private-fiber integration, signed flats."""
    def eval(self,B=(),remaining=None,k=None,jet=False):
        if remaining is None:remaining=tuple(range(len(self.fs)))
        zero=(0,0) if jet else 0
        def go(R,fs,k,jet):
            self.stats['calls']+=1
            if self.cap is not None and self.stats['calls']>self.cap:raise Limit
            pending=[]
            for f in fs:
                im=image(f);yes=[x for x in im if x.bit_count()<=1]
                if not yes:self.stats['contradictions']+=1;return (0,0) if jet else 0
                if len(yes)<len(im):pending.append(f)
            f,d,maps,ker=normalize(pending,R);null=R-d
            if jet:
                if null>=2:self.stats['filtered']+=1;return (0,0)
                if null==1:
                    p=core(d,f,1,False);self.stats['integrated']+=1;return (0,ker if p else 0)
                return pull(core(d,f,None,True),maps)
            if k is not None and null>=k:self.stats['filtered']+=1;return 0
            if null:self.stats['integrated']+=null
            a=core(d,f,None if k is None else k-null,False)<<null
            return a if k is None else a%(1<<k)
        def core(R,fs,k,jet):
            key=(fs,k,jet)
            if key in self.memo:self.stats['hits']+=1;return self.memo[key]
            if not fs:
                self.stats['leaves']+=1;ans=(1,0) if jet else 1
            else:
                best=None
                for i,f in enumerate(fs):
                    im=image(f);yes=[x for x in im if x.bit_count()<=1];no=[x for x in im if x.bit_count()>1]
                    yp=affines(yes);np=affines(no) if self.signed else []
                    neg=self.signed and 1+len(np)<=len(yp)
                    sc=(1+len(np) if neg else len(yp),len(yes),-len(im))
                    if best is None or sc<best[0]:best=(sc,i,f,yp,np,neg)
                _,i,f,yp,np,neg=best;rest=fs[:i]+fs[i+1:]
                self.stats['signed' if neg else 'positive']+=1
                branches=([(1,())]+[(-1,restrict_flat((),f,a)) for a in np]) if neg else [(1,restrict_flat((),f,a)) for a in yp]
                ans=(0,0) if jet else 0
                for sign,B in branches:
                    if B is None:continue
                    d,g,mp=param(B,R,rest);a=go(d,g,k,jet)
                    if jet:
                        p,z=pull(a,mp);ans=(ans[0]^p,ans[1]^z)
                    else:ans+=sign*a
                if not jet and k is not None:ans%=1<<k
            self.memo[key]=ans;return ans
        R,f,mp=param(B,self.R,tuple(self.fs[i] for i in remaining));a=go(R,f,k,jet)
        return pull(a,mp) if jet else a

def grid(forms,x):
    return ''.join(str(next((d+1 for d,e in enumerate(f) if ((e&1)^((e>>1&x).bit_count()&1))),0)) for f in forms)
def valid(p,g):
    s=int(len(p)**.5);n=int(s**.5);want=set(str(i) for i in range(1,s+1))
    return len(g)==len(p) and all(a in '.0' or a==b for a,b in zip(p,g)) and all(set(g[r*s:(r+1)*s])==want for r in range(s)) and all(set(g[c::s])==want for c in range(s)) and all({g[(b*n+r)*s+t*n+c] for r in range(n) for c in range(n)}==want for b in range(n) for t in range(n))

def solve(p,cap=None,signed=True,mode='jet',candidates=None,canonical=True):
    a=compile_sudoku(p,candidates)
    if a is None:return 'UNSAT','',0,0,Counter()
    R,fs,forms=a;c=(Canonical if canonical else Incidence)(R,fs,cap,signed)
    try:
        if mode=='jet':
            par,x=c.eval(jet=True);g=grid(forms,x)
            # Need membership in all local one-hot constraints, not only decoded grid.
            if par and all(sum((e&1)^((e>>1&x).bit_count()&1) for e in f)==1 for f in forms) and valid(p,g):return 'SOLVED',g,-1,R,c.stats
        # Precision R+1 is enough even if all 2^R parameters are solutions.
        count=c.eval(k=R+1)
        if not count:return 'UNSAT','',0,R,c.stats
        B=();x=0
        for i in range(R):
            z=add(B,1<<(i+1));m=c.eval(z,k=R+1)
            if m:B=z
            else:B=add(B,(1<<(i+1))|1);x|=1<<i
        g=grid(forms,x);assert valid(p,g)
        return 'SOLVED',g,count,R,c.stats
    except Limit:return 'LIMIT','',-1,R,c.stats

def test():
    rng=Random(731);st=Counter()
    for _ in range(1000):
        R=rng.randrange(0,8);fs=tuple(tuple(rng.randrange(1<<(R+1)) for _ in range(rng.randrange(1,6))) for j in range(rng.randrange(1,8)))
        S=[x for x in range(1<<R) if all(sum((e&1)^((e>>1&x).bit_count()&1) for e in f)<=1 for f in fs)]
        for typ,signed in product((Incidence,Canonical),(True,False)):
            c=typ(R,fs,signed=signed);assert c.eval()==len(S);assert c.eval(jet=True)==(len(S)%2,reduce(int.__xor__,S,0));assert c.eval(k=2)==len(S)%4;st.update(c.stats)
    print('1000 random systems, signed and positive exact/mod4/jet checks',dict(st))
    for p,m in [('.'*16,288),('11'+'.'*14,0),('1234341221434321',1)]:
        status,g,c,R,s=solve(p,mode='count');assert c==m,(p,c,m);print('4x4',status,c,R,dict(s))

def bench(path,mode,signed,cap):
    print('name,status,seconds,count,rank,calls,hits,filtered,signed,positive,leaves,solution',flush=True)
    for line in open(path):
        name,p,*cs=line.strip().split('\t');t=perf_counter();status,g,count,R,s=solve(p,cap,signed,mode,list(map(int,cs)) if cs else None)
        print(name,status,f'{perf_counter()-t:.8f}',count,R,*(s[k] for k in ('calls','hits','filtered','signed','positive','leaves')),g,sep=',',flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:test()
    else:bench(sys.argv[1],sys.argv[2],sys.argv[3]=='signed',int(sys.argv[4]) or None)
