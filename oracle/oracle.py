"""Random signed amplitudes and affine hash sampling on a shared exact-cover DAG."""
from collections import Counter
from itertools import combinations
from random import Random
from pathlib import Path
from time import perf_counter
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'sharing'))
from shared import Compiler,bits

def sign(x):return 1-2*(x.bit_count()&1)
def lift(x,b):
    z=x;k=b
    for i in range(b):
        for j in range(i+1,b):
            if x>>i&1 and x>>j&1:z|=1<<k
            k+=1
    return z

def energy(S):return sum(v*v for v in Counter(x^y for x in S for y in S).values())
def signed(c,r):
    v=[0,1]
    for prod,es in c.nodes[2:]:
        a=int(prod)
        for i,j in es:a=a*v[j] if prod else a+sign(r&(1<<i))*v[j]
        v.append(a)
    return v[c.root]

def phase(c,r,pairs):
    # Rank-one phase as a sum of four linear characters.
    terms={r:1}
    for a,b in pairs:
        nxt=Counter()
        for x,w in terms.items():
            for t,s in ((0,1),(a,1),(b,1),(a^b,-1)):nxt[x^t]+=w*s
        terms={x:w for x,w in nxt.items() if w}
    z=sum(w*signed(c,x) for x,w in terms.items());assert z%(1<<len(pairs))==0
    return z//(1<<len(pairs))

def cover(c,z):
    if z>>len(c.rows):return False
    u=0
    for i in bits(z):
        if u&c.rows[i]:return False
        u|=c.rows[i]
    return u==(1<<c.n)-1

def models(c):
    # Small reference enumeration, used only in tests.
    v=[[],[0]]
    for prod,es in c.nodes[2:]:
        if prod:
            a=[0]
            for _,j in es:a=[x|y for x in a for y in v[j]]
        else:a=[x|(1<<i) for i,j in es for x in v[j]]
        v.append(a)
    return v[c.root]

def sudoku(n,p):
    s=n*n;N=s*s;rows=[]
    for i in range(N):
        r,c=divmod(i,s);box=(r//n)*n+c//n
        for d in range(s):
            if p[i] not in '.0' and int(p[i])!=d+1:continue
            rows.append((1<<i)|(1<<(N+r*s+d))|(1<<(2*N+c*s+d))|(1<<(3*N+box*s+d)))
    return Compiler(4*N,rows)

def merge(out,h,p,z):
    a,b=out.get(h,(0,0));v=(a^p,b^z)
    if v!=(0,0):out[h]=v
    elif h in out:del out[h]

def tagged_hash(c,cols):
    # Parity and XOR of solution labels. Retain nonzero tangent at scalar zero.
    v=[{}, {0:(1,0)}]
    for prod,es in c.nodes[2:]:
        if prod:
            a={0:(1,0)}
            for _,j in es:
                nxt={}
                for h,(p,z) in a.items():
                    for g,(q,w) in v[j].items():merge(nxt,h^g,p&q,(z if q else 0)^(w if p else 0))
                a=nxt
        else:
            a={}
            for i,j in es:
                for h,(p,z) in v[j].items():merge(a,h^cols[i],p,z^((1<<i) if p else 0))
        v.append(a)
    return v[c.root]

def hash_sample(c,k,rng,max_trials):
    for trial in range(1,max_trials+1):
        cols=[rng.getrandbits(k) for _ in c.rows];target=rng.getrandbits(k)
        p,z=tagged_hash(c,cols).get(target,(0,0))
        if p and cover(c,z):
            h=0
            for i in bits(z):h^=cols[i]
            if h==target:return z,trial
    return None,max_trials

def signed_jet(c,r,mod):
    # Reverse-mode exact signed first moments in the integer residue ring.
    v=[0,1];adj=[0]*len(c.nodes);grad=[0]*len(c.rows)
    w=[sign(r&(1<<i)) for i in range(len(c.rows))]
    for prod,es in c.nodes[2:]:
        a=int(prod)
        for i,j in es:a=(a*v[j] if prod else a+w[i]*v[j])%mod
        v.append(a)
    adj[c.root]=1
    for i in range(len(c.nodes)-1,1,-1):
        prod,es=c.nodes[i];a=adj[i]
        if prod:
            pre=[1]
            for _,j in es:pre.append(pre[-1]*v[j]%mod)
            suf=1
            for k in reversed(range(len(es))):
                j=es[k][1];adj[j]=(adj[j]+a*pre[k]*suf)%mod;suf=suf*v[j]%mod
        else:
            for l,j in es:
                grad[l]=(grad[l]+a*w[l]*v[j])%mod
                adj[j]=(adj[j]+a*w[l])%mod
    return v[c.root],grad

def walsh_target(c,cols,k,target):
    # Exact bucket parity and label XOR via only k+1 bits of precision.
    q=1<<k;mod=2*q;tot=0;z=[0]*len(cols)
    for a in range(q):
        r=sum(((a&h).bit_count()&1)<<i for i,h in enumerate(cols));s=sign(a&target)
        n,g=signed_jet(c,r,mod);tot=(tot+s*n)%mod
        for i,x in enumerate(g):z[i]=(z[i]+s*x)%mod
    assert tot%q==0 and all(x%q==0 for x in z)
    return tot//q,sum((x//q)<<i for i,x in enumerate(z))

def batch_sample(c,k,rng):
    cols=[rng.getrandbits(k) for _ in c.rows];choices=[]
    for h,(p,z) in tagged_hash(c,cols).items():
        if not p or not cover(c,z):continue
        g=0
        for i in bits(z):g^=cols[i]
        if g==h:choices.append(z)
    return rng.choice(choices) if choices else None

def direct_sampler(c):
    # Standard exact uniform sampler once a successful decomposable DAG exists.
    v=[0,1]
    for prod,es in c.nodes[2:]:
        a=int(prod)
        for _,j in es:a=a*v[j] if prod else a+v[j]
        v.append(a)
    def go(i,rng):
        if i==1:return 0
        prod,es=c.nodes[i]
        if prod:
            out=0
            for _,j in es:out|=go(j,rng)
            return out
        k=rng.randrange(v[i])
        for l,j in es:
            if k<v[j]:return (1<<l)|go(j,rng)
            k-=v[j]
        raise AssertionError('no live branch')
    return lambda rng:go(c.root,rng)

def tests():
    rng=Random(170119);cases=0
    for b in range(1,9):
        for _ in range(60):
            S=rng.sample(range(1<<b),rng.randrange(1,min(60,1<<b)+1));L=[lift(x,b) for x in S];m=len(S)
            assert len({x^y for x,y in combinations(L,2)})==m*(m-1)//2
            assert energy(L)==3*m*m-2*m;cases+=1
    print('Sidon/energy checks',cases,flush=True)
    ps=[('blank4',2,'.'*16)]
    edge=Path(__file__).resolve().parent.parent/'completion'/'edge_cases.tsv'
    for line in edge.read_text().splitlines():
        name,p=line.split('\t')
        if name in ('two','four','contradictory','complete'):ps.append((name,3,p))
    for name,n,p in ps:
        c=sudoku(n,p);S=models(c);m=len(S);assert len(set(S))==m==c.count() and all(cover(c,x) for x in S)
        if not m:assert hash_sample(c,1,rng,3)[0] is None;print(name,'UNSAT reference checked');continue
        e=energy(S);base=3*m*m-2*m
        print(name,'models',m,'nodes',len(c.nodes)-2,'relative variances',*[round((base+(e-base)/4**r)/m**2-1,5) for r in (0,1,2)],flush=True)
        B=len(c.rows)
        for _ in range(30):
            r=rng.getrandbits(B);pairs=[(rng.getrandbits(B),rng.getrandbits(B)) for j in range(2)]
            assert phase(c,r,pairs)==sum((-1)**(((r&x).bit_count()+sum(((a&x).bit_count()&1)*((b&x).bit_count()&1) for a,b in pairs))&1) for x in S)
            k=3;cols=[rng.getrandbits(k) for _ in c.rows];ref={}
            for x in S:
                h=0
                for i in bits(x):h^=cols[i]
                merge(ref,h,1,x)
            assert tagged_hash(c,cols)==ref
        k=max(1,(8*m-1).bit_length());N=32 if name=='blank4' else 256;counts=Counter();trials=0;st=perf_counter()
        for _ in range(N):
            z,t=hash_sample(c,k,rng,500);assert z is not None and z in S;counts[z]+=1;trials+=t
        tv=sum(abs(counts[x]/N-1/m) for x in S)/2
        print(f'sample {name}: k={k} draws={N} distinct={len(counts)} trials={trials} empirical_TV={tv:.6f} seconds={perf_counter()-st:.4f}',flush=True)
    for b in (2,4,6,8,10):
        m=1<<b;base=2-2/m
        print('cube',b,m,'linear',m-1,'quadratic',base,'rank1',base+(m-1-base)/4,'rank2',base+(m-1-base)/16)

def tests2():
    rng=Random(71262);c=sudoku(2,'.'*16);S=models(c);m=len(S)
    for _ in range(50):
        k=rng.randrange(1,5);cols=[rng.getrandbits(k) for _ in c.rows];t=rng.getrandbits(k)
        assert walsh_target(c,cols,k,t)==tagged_hash(c,cols).get(t,(0,0))
    print('50 exact Walsh 2-adic target-jet comparisons passed')
    for name,fn in [('batch',lambda r:batch_sample(c,12,r)),('direct',direct_sampler(c))]:
        N=2000;counts=Counter();st=perf_counter()
        for _ in range(N):
            x=fn(rng);assert x is not None and x in S;counts[x]+=1
        tv=sum(abs(counts[x]/N-1/m) for x in S)/2
        chi=sum((counts[x]-N/m)**2/(N/m) for x in S)
        print(f'{name} blank4: draws={N}, distinct={len(counts)}, empirical_TV={tv:.5f}, chi2={chi:.3f}, seconds={perf_counter()-st:.5f}',flush=True)
if __name__=='__main__':tests();tests2()
