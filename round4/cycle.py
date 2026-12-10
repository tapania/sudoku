"""Exact signed tree contraction for explicit affine factor tables over GF(2).
A factor is (independent ambient linear forms, allowed local evaluations).
All counts integer, limits explicit. No external dependencies for solver/test.
"""
from collections import defaultdict
from itertools import product
from random import Random
from time import perf_counter

def insert(p,x,tag=0):
    while x:
        h=x.bit_length()-1
        if h in p:
            y,t=p[h];x^=y;tag^=t
        else:p[h]=(x,tag);return True,tag
    return False,tag

def reduce(p,x):
    t=0
    while x:
        h=x.bit_length()-1
        if h not in p:return None
        y,a=p[h];x^=y;t^=a
    return t

def basis(xs):
    p={}
    for x in xs:insert(p,x)
    return [v for v,t in p.values()]

def xor(xs):
    r=0
    for x in xs:r^=x
    return r

def sig(ms,w):return sum(((x&w).bit_count()&1)<<i for i,x in enumerate(ms))

def tagged(bs):
    p={}
    for i,x in enumerate(bs):assert insert(p,x,1<<i)[0]
    return p

def pair(a,b):
    p=tagged(a);n=len(a);out=[]
    for i,x in enumerate(b):
        ok,z=insert(p,x,1<<(n+i))
        if not ok:out.append((z&((1<<n)-1),z>>n))
    return out

def setup(factors,d):
    # Tree via dense Prim, saving only selected edge bases.
    q=len(factors);bs=[list(b) for b,w in factors];ws=[list(dict.fromkeys(w)) for b,w in factors]
    for b,w in zip(bs,ws):
        assert len(basis(b))==len(b) and all(0<=x<1<<d for x in b) and all(0<=x<1<<len(b) for x in w)
    if not q:return dict(q=0,d=d,rank=0,kappa=0,ws=ws)
    par=[-1]*q;best=[-1]*q;best[0]=0;chosen=[None]*q;seen=set();order=[];offs=[0]
    for b in bs:offs.append(offs[-1]+len(b))
    ep={};edge=[None]*q;children=[[] for _ in bs]
    for _ in range(q):
        i=max((j for j in range(q) if j not in seen),key=lambda j:best[j]);seen.add(i);order.append(i)
        if par[i]>=0:
            j=par[i];children[j].append(i);a=chosen[i];edge[i]=([u for u,v in a],[v for u,v in a])
            for u,v in a:assert insert(ep,(u<<offs[j])^(v<<offs[i]))[0]
        for j in range(q):
            if j in seen:continue
            a=pair(bs[i],bs[j])
            if len(a)>best[j]:best[j]=len(a);par[j]=i;chosen[j]=a
    p={};defects=[];er=len(ep)
    for i,b in enumerate(bs):
        for j,x in enumerate(b):
            ok,z=insert(p,x,1<<(offs[i]+j))
            if not ok and insert(ep,z)[0]:defects.append(z)
    kappa=len(defects);rank=len(p);assert kappa==offs[-1]-rank-er
    local=[]
    for i,b in enumerate(bs):
        mask=(1<<len(b))-1;ds=[(z>>offs[i])&mask for z in defects]
        local.append([sig(ds,w) for w in ws[i]])
    keys=[None]*q
    for i in order[1:]:
        a,b=edge[i];keys[i]=([sig(a,w) for w in ws[par[i]]],[sig(b,w) for w in ws[i]])
    return dict(q=q,d=d,rank=rank,kappa=kappa,ws=ws,bs=bs,par=par,children=children,order=order,keys=keys,local=local,tree_rank=er)

# An affine hull is (anchor, pivot dict). Empty is None.
def hull_union(a,b):
    if a is None:return (b[0],dict(b[1])) if b is not None else None
    if b is None:return a
    x,p=a;y,r=b;insert(p,x^y)
    for v,t in r.values():insert(p,v)
    return a

def hull_sum(a,b):
    if a is None or b is None:return None
    x,p=a;y,r=b
    for v,t in r.values():insert(p,v)
    return x^y,p

def hull(s,allowed=None):
    if not s['q']:return (0,{})
    ws=s['ws'];keys=s['keys'];out=[None]*s['q'];local=s['local']
    for i in reversed(s['order']):
        tab={}
        for j,w in enumerate(ws[i]):
            if allowed is not None and j not in allowed[i]:continue
            a=(local[i][j],{})
            for c in s['children'][i]:
                a=hull_sum(a,out[c].get(keys[c][0][j]))
                if a is None:break
            if a is None:continue
            key=keys[i][1][j] if i else 0;tab[key]=hull_union(tab.get(key),a)
        out[i]=tab
    return out[0].get(0)

def count(s,allowed=None,cap=20,use_hull=True):
    if not s['q']:return 1<<s['d'],0
    if use_hull:
        a=hull(s,allowed)
        if a is None:return 0,0
        x,p=a
        if reduce(p,x) is None:return 0,len(p)
        piv=sorted(p);r=len(piv)
    else:r=s['kappa'];piv=range(r)
    if cap is not None and r>cap:return None,r
    ws=s['ws'];keys=s['keys'];local=s['local'];total=0
    mask=[sum(((x>>h)&1)<<i for i,h in enumerate(piv)) for l in local for x in l]
    local2=[];at=0
    for l in local:local2.append(mask[at:at+len(l)]);at+=len(l)
    for u in range(1<<r):
        out=[None]*s['q']
        for i in reversed(s['order']):
            tab=defaultdict(int)
            for j,w in enumerate(ws[i]):
                if allowed is not None and j not in allowed[i]:continue
                a=(-1 if (u&local2[i][j]).bit_count()&1 else 1)
                for c in s['children'][i]:
                    a*=out[c].get(keys[c][0][j],0)
                    if not a:break
                key=keys[i][1][j] if i else 0;tab[key]+=a
            out[i]=tab
        total+=out[0].get(0,0)
    assert total>=0 and total%(1<<r)==0
    return (total>>r)<<(s['d']-s['rank']),r

def witness(s,cap=20):
    c,r=count(s,cap=cap)
    if c is None or c==0:return None
    if not s['q']:return 0
    allowed=[set(range(len(w))) for w in s['ws']]
    for i in range(s['q']):
        for j in sorted(allowed[i]):
            allowed[i]={j};n,_=count(s,allowed,cap=cap)
            assert n is not None # restriction only shrinks defect affine hull
            if n:break
        else:raise AssertionError('no witness')
    p={}
    for i,b in enumerate(s['bs']):
        w=s['ws'][i][next(iter(allowed[i]))]
        for j,x in enumerate(b):
            ok,z=insert(p,x,(w>>j)&1);assert ok or not z
    x=0
    for h,(v,t) in sorted(p.items()):x|=(t^((v&x).bit_count()&1))<<h
    assert all(sig(b,x) in w for b,w in zip(s['bs'],s['ws']))
    return x

def selftest():
    R=Random(519232);compressed=0;bad=0;maxdef=0;t=perf_counter()
    for k in range(1200):
        d=R.randrange(1,9);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        s=setup(fs,d);c,r=count(s,cap=None);e=sum(all(sig(b,x) in w for b,w in fs) for x in range(1<<d))
        assert c==e,(fs,s,c,e);assert count(s,cap=None,use_hull=False)[0]==e
        x=witness(s,cap=None);assert (x is None)==(e==0)
        compressed+=r<s['kappa'];bad+=not e;maxdef=max(maxdef,s['kappa'])
    print('random',1200,'comparisons',2400,'witness/UNSAT',1200,'compressed',compressed,'unsat',bad,'max kappa',maxdef,'seconds',round(perf_counter()-t,3),flush=True)
    # Dense coordinate change of a cycle of binary variables; each edge is a NAND factor.
    # All local pair tables are explicit, with three allowed labels.
    n=256;fs=[([1<<i,1<<((i+1)%n)],[0,1,2]) for i in range(n)]
    # invertible dense triangular map
    mix=[(1<<i)|R.getrandbits(i) for i in range(n)]
    fs=[([xor(mix[j] for j in range(n) if x>>j&1) for x in b],w) for b,w in fs]
    t=perf_counter();s=setup(fs,n);c,r=count(s);a,b=0,1
    for _ in range(n-1):a,b=b,a+b
    # cycle independent sets F_(n-1)+F_(n+1)
    assert c==a+(a+b)
    print('hidden cycle',n,'kappa',s['kappa'],'effective',r,'count',c,'seconds',round(perf_counter()-t,3),flush=True)

if __name__=='__main__':selftest()
