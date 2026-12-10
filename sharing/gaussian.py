"""Integrate the clean Gaussian environment of a Frobenius logarithm once.
All high-order defects are supported on W. Symmetric Schur elimination of
clean coordinates is shared by every principal-minor query.
"""
from random import Random
from time import perf_counter
from itertools import combinations
from shared import bits,mul,powf

def det2(rows,keep):
    idx=list(bits(keep));a=[rows[i] for i in idx]
    for i,c in enumerate(idx):
        p=next((j for j in range(i,len(a)) if a[j]>>c&1),None)
        if p is None:return 0
        a[i],a[p]=a[p],a[i]
        for j in range(i+1,len(a)):
            if a[j]>>c&1:a[j]^=a[i]
    return 1

def rank2(a):
    b={}
    for x in a:
        while x:
            k=x.bit_length()-1
            if k not in b:b[k]=x;break
            x^=b[k]
    return len(b)

def clean2(rows,W):
    n=len(rows);a=list(rows);active=(1<<n)-1;clean=active^W;pivots=0
    while clean:
        i=next((i for i in bits(clean) if a[i]>>i&1),None)
        if i is not None:
            active^=1<<i;clean^=1<<i;pivots+=1
            for k in bits(active):
                if a[k]>>i&1:a[k]^=a[i]
            continue
        i=next((i for i in bits(clean) if a[i]&clean),None)
        if i is None:break
        j=next(bits(a[i]&clean));p=(1<<i)|(1<<j)
        active^=p;clean^=p;pivots+=2
        for k in bits(active):
            x=a[k];a[k]=x^((a[i] if x>>j&1 else 0))^((a[j] if x>>i&1 else 0))
    delta=clean.bit_count();bad=delta>W.bit_count() or rank2(a[i]&W for i in bits(clean))<delta
    return a,active,delta,bad,pivots

def states2(high):
    states={0}
    for h in high:states^={s|h for s in states if not s&h}
    return states

def reduce_masks(a,active,W,states):
    idx=list(bits(active));widx=[(i,j) for j,i in enumerate(idx) if W>>i&1]
    out=[sum((a[i]>>j&1)<<k for k,j in enumerate(idx)) for i in idx]
    ss=[sum((s>>i&1)<<j for i,j in widx) for s in states]
    return out,ss

def eval2(rows,high):
    W=0
    for h in high:W|=h
    a,active,d,bad,pivots=clean2(rows,W)
    if bad:return 0,active.bit_count(),d,0,pivots
    states=states2(high);small,ss=reduce_masks(a,active,W,states)
    full=(1<<len(small))-1;ans=0
    for s in ss:
        if W.bit_count()-s.bit_count()>=d:ans^=det2(small,full^s)
    return ans,len(small),d,len(states),pivots

def ref2(rows,high):
    full=(1<<len(rows))-1;ans=0
    for s in states2(high):ans^=det2(rows,full^s)
    return ans

def randmat(n,rng):
    rows=[0]*n
    for i in range(n):
        for j in range(i,n):
            if rng.randrange(2):rows[i]|=1<<j;rows[j]|=1<<i
    return rows

def field_det(a,idx):
    m=[[a[i][j] for j in idx] for i in idx];d=1;n=len(m)
    for i in range(n):
        p=next((j for j in range(i,n) if m[j][i]),None)
        if p is None:return 0
        m[i],m[p]=m[p],m[i];v=m[i][i];d=mul(d,v);iv=powf(v,65534)
        for j in range(i+1,n):
            f=mul(m[j][i],iv)
            if f:
                for k in range(i,n):m[j][k]^=mul(f,m[i][k])
    return d

def field_clean(a,W):
    n=len(a);a=[r[:] for r in a];active=set(range(n));clean=active-set(bits(W));scale=1
    while clean:
        i=next((i for i in clean if a[i][i]),None)
        if i is not None:
            v=a[i][i];scale=mul(scale,v);iv=powf(v,65534);active.remove(i);clean.remove(i)
            for k in active:
                f=mul(a[k][i],iv)
                if f:
                    for l in active:a[k][l]^=mul(f,a[i][l])
            continue
        pair=next(((i,j) for i in clean for j in clean if i!=j and a[i][j]),None)
        if pair is None:break
        i,j=pair;v=a[i][j];iv=powf(v,65534);scale=mul(scale,mul(v,v));active-={i,j};clean-={i,j}
        for k in active:
            f,g=mul(a[k][j],iv),mul(a[k][i],iv)
            for l in active:a[k][l]^=mul(f,a[i][l])^mul(g,a[j][l])
    return a,active,len(clean),scale

def weighted_log(n,L,target):
    # Distinct square-zero generators have coefficients in GF(2^16).
    # Matchings weigh sqrt(c_ij)^2=c_ij. Singleton generators contribute
    # c_i at target bit 1, 1+c_i at target bit 0 if vertex unmatched.
    a=[[0]*n for _ in range(n)];high={};W=0
    for i in range(n):a[i][i]=L.get(1<<i,0)^(0 if target>>i&1 else 1)
    for s,c in L.items():
        if s.bit_count()==2:
            i,j=bits(s);a[i][j]=a[j][i]=powf(c,32768)
        elif s.bit_count()>2:high[s]=c;W|=s
    a,active,d,scale=field_clean(a,W)
    if d>W.bit_count():return 0
    states={0:1}
    for h,c in high.items():
        for s,v in list(states.items()):
            if not s&h:states[s|h]=states.get(s|h,0)^mul(c,v)
    ans=0
    for s,v in states.items():
        if v and W.bit_count()-s.bit_count()>=d:ans^=mul(v,field_det(a,sorted(active-set(bits(s)))))
    return mul(scale,ans)

def weighted_ref(L,target):
    p={0:1}
    for h,c in L.items():
        for s,v in list(p.items()):
            if not s&h:p[s|h]=p.get(s|h,0)^mul(c,v)
    z=0
    for s,v in p.items():
        if s&target==target:z^=v
    return z

def main():
    rng=Random(882211);checks=badcases=0
    for _ in range(3000):
        n=rng.randrange(1,11);a=randmat(n,rng);W=rng.getrandbits(n);b,active,d,bad,_=clean2(a,W);s=W
        while True:
            full=(1<<n)-1
            assert det2(a,full^s)==det2(b,active^s)
            if bad:assert det2(a,full^s)==0
            checks+=1
            if s==0:break
            s=(s-1)&W
        badcases+=bad
        if n>=3:
            hs=rng.sample([h for h in range(1,1<<n) if h.bit_count()>=3],min(8,(1<<n)-1-n-n*(n-1)//2))
            assert eval2(a,hs)[0]==ref2(a,hs)
    print(f'3000 random symmetric matrices: {checks} exact principal-minor comparisons; {badcases} universal rank obstructions',flush=True)
    for _ in range(500):
        n=rng.randrange(1,8);L={s:rng.randrange(1,65536) for s in rng.sample(range(1,1<<n),rng.randrange(1,min(24,1<<n)))};t=rng.getrandbits(n)
        assert weighted_log(n,L,t)==weighted_ref(L,t)
    print('500 weighted logarithms matched exact polynomial expansion in GF(2^16)',flush=True)
    print('n,defect_support,defects,compressed_dim,clean_nullity,states,parity,shared_s,repeated_s,speedup')
    for n in (32,64,128,256,512,1024):
        Wsize=12;hs=[sum(1<<i for i in e) for e in rng.sample(list(combinations(range(Wsize),3)),40)];a=randmat(n,rng)
        st=perf_counter();ans,dim,d,states,piv=eval2(a,hs);dt=perf_counter()-st
        if n<=256:
            st=perf_counter();ref=ref2(a,hs);dr=perf_counter()-st;assert ans==ref
            print(f'{n},{Wsize},{len(hs)},{dim},{d},{states},{ans},{dt:.8f},{dr:.8f},{dr/dt:.4f}',flush=True)
        else:print(f'{n},{Wsize},{len(hs)},{dim},{d},{states},{ans},{dt:.8f},,',flush=True)
if __name__=='__main__':main()
