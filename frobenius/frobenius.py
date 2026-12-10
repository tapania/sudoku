"""Parity calculus for finite multichoice XOR; no uniqueness premise for parity."""
from collections import Counter
from random import Random
from time import perf_counter

def xor_set(xs):
    z=set()
    for x in xs:
        if x in z: z.remove(x)
        else: z.add(x)
    return z

def conv(a,b):return xor_set(x^y for x in a for y in b)

def insert(B,x):
    while x:
        k=x.bit_length()-1
        if k not in B:B[k]=x;return True
        x^=B[k]
    return False

def reduce(B,x):
    for k in sorted(B,reverse=True):
        if x>>k&1:x^=B[k]
    return x

def affine_basis(D):
    b=min(D);B={}
    for x in D:insert(B,x^b)
    return (b,B) if len(D)==1<<len(B) else None

def descent(domains,target,shift_cap=200000):
    """Affine integration and square-zero row ops; exact preservation of parity."""
    ds=[xor_set(d) for d in domains];ops=quot=cancel=0;before=sum(map(len,ds))
    while True:
        if any(not d for d in ds):return [set()],0,(ops,quot,cancel,before,0)
        done=False
        for i,d in enumerate(ds):
            aff=affine_basis(d)
            if aff is not None:
                b,B=aff;target=reduce(B,target^b)
                ds=[xor_set(reduce(B,x) for x in e) for j,e in enumerate(ds) if i!=j]
                quot+=len(B);done=True;break
        if done:continue
        best=None;gain=0
        for i,a in enumerate(ds):
            for j,b in enumerate(ds):
                if i==j:continue
                if len(a)%2 and (len(a)!=len(b) or i>j):continue
                if len(a)*len(b)<=shift_cap:
                    counts=Counter(x^y for x in a for y in b)
                    h,k=max(counts.items(),key=lambda z:(z[1],-z[0]))
                else:h,k=0,len(a&b)
                if len(a)%2:
                    if k==len(a)==len(b):
                        g=len(a)+len(b)
                        if g>gain:best=(i,j,h,True);gain=g
                else:
                    g=2*k-len(a)
                    if g>gain:best=(i,j,h,False);gain=g
        if best is None:return ds,target,(ops,quot,cancel,before,sum(map(len,ds)))
        i,j,h,odd=best
        if odd:
            ds=[d for k,d in enumerate(ds) if k not in (i,j)];target^=h;cancel+=1
        else:ds[j]^={x^h for x in ds[i]};ops+=1

def subsets(x):
    s=x
    while True:
        yield s
        if not s:break
        s=(s-1)&x

def jet(xs):return xor_set(s for x in xs for s in subsets(x))

def mul_monomial(p,s):return {x|s for x in p if not x&s}

def unit_log(p):
    assert 0 in p
    p=set(p);out=set()
    while len(p)>1:
        s=min(p-{0},key=lambda x:(x.bit_count(),x));out.add(s);p^=mul_monomial(p,s)
    return out

def exp_log(log):
    p={0}
    for s in sorted(log):p^=mul_monomial(p,s)
    return p

def det2(rows):
    a=list(rows);n=len(a)
    for i in range(n):
        k=next((k for k in range(i,n) if a[k]>>i&1),None)
        if k is None:return 0
        a[i],a[k]=a[k],a[i]
        for k in range(i+1,n):
            if a[k]>>i&1:a[k]^=a[i]
    return 1

def quadratic_count(n,low,target,removed=0):
    target^=sum(s for s in low if s.bit_count()==1)&~removed
    vs=[i for i in range(n) if not removed>>i&1];idx={v:i for i,v in enumerate(vs)}
    rows=[0 if target>>v&1 else 1<<i for i,v in enumerate(vs)]
    for s in low:
        if s.bit_count()!=2 or s&removed:continue
        i=(s&-s).bit_length()-1;j=(s^(1<<i)).bit_length()-1
        rows[idx[i]]|=1<<idx[j];rows[idx[j]]|=1<<idx[i]
    return det2(rows)

def log_count(n,log,target,cap=1<<18):
    low={s for s in log if s.bit_count()<=2};high=sorted(log-low);states={0}
    for s in high:
        states^={x|s for x in states if not x&s}
        if len(states)>cap:return None,len(high),len(states)
    answer=0
    for used in states:answer^=quadratic_count(n,low,target&~used,used)
    return answer,len(high),len(states)

def coordinates(ds,target):
    B={};out=[]
    for d in ds:
        b=min(d);target^=b;e={x^b for x in d};out.append(e)
        for x in e:insert(B,x)
    if reduce(B,target):return None,0,0
    def enc(x):
        z=0
        for i,k in enumerate(sorted(B,reverse=True)):
            if x>>k&1:x^=B[k];z|=1<<i
        assert not x
        return z
    return [{enc(x) for x in d} for d in out],enc(target),len(B)

def solve_parity(domains,target,max_rank=12):
    ds,target,st=descent(domains,target)
    if any(not d for d in ds):return 0,st,0,0
    cs,t,n=coordinates(ds,target)
    if cs is None:return 0,st,n,0
    if n>max_rank or any(len(d)%2==0 for d in cs):return None,st,n,0
    L=xor_set(s for d in cs for s in unit_log(jet(d)))
    ans,h,_=log_count(n,L,t)
    return ans,st,n,h

def brute(ds,t):
    p={0}
    for d in ds:p=conv(p,xor_set(d))
    return int(t in p)

def tests():
    rng=Random(17073);solved=rows=quots=cancels=0
    for _ in range(3000):
        n=rng.randrange(1,8);ds=[[rng.randrange(1<<n) for _ in range(rng.randrange(1,13))] for j in range(rng.randrange(1,7))];t=rng.randrange(1<<n)
        reduced,u,st=descent(ds,t);ref=brute(ds,t)
        assert brute(reduced,u)==ref;rows+=st[0];quots+=st[1];cancels+=st[2]
        a,_,_,_=solve_parity(ds,t)
        if a is not None:assert a==ref;solved+=1
    for _ in range(1500):
        n=rng.randrange(1,9);ds=[]
        for j in range(rng.randrange(1,7)):
            d=set(rng.sample(range(1<<n),rng.randrange(1,1<<n,2)));L=unit_log(jet(d));assert exp_log(L)==jet(d);ds.append(d)
        L=xor_set(s for d in ds for s in unit_log(jet(d)));t=rng.randrange(1<<n)
        a,_,_=log_count(n,L,t);assert a==brute(ds,t),(n,L,t,a,brute(ds,t))
    for _ in range(1500):
        n=rng.randrange(1,10);L={s for s in range(1,1<<n) if s.bit_count()<=2 and rng.randrange(2)};t=rng.randrange(1<<n)
        assert quadratic_count(n,L,t)==int(t in jet(exp_log(L)))
    print(f'3000 descent tests, {solved} decided by descent/log, {rows} row ops, {quots} quotient dimensions, {cancels} odd cancellations; 1500 arbitrary odd log tests; 1500 quadratic determinant tests; all matched',flush=True)
    for n in (16,32,64,80):
        ds=[{1<<j for j in range(i+1)}|({0} if i%2==0 else set()) for i in range(n)]
        t=(1<<n)-1;start=perf_counter();a,st,r,h=solve_parity(ds,t);dt=perf_counter()-start;assert a==1
        print(f'nested {n}: parity={a}, row_ops={st[0]}, quotient_rank={st[1]}, residual_rank={r}, time={dt:.6f}',flush=True)
    for n in (20,40,80,160):
        L={(1<<i)|(1<<j) for i in range(n) for j in range(i+1,n) if rng.random()<0.5};t=rng.getrandbits(n);start=perf_counter();a=quadratic_count(n,L,t);dt=perf_counter()-start
        print(f'quadratic n={n}, edges={len(L)}, parity={a}, time={dt:.6f}',flush=True)

if __name__=='__main__':tests()
