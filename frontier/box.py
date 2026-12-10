"""Sudoku as rank-factorized box incidence tensor network; GF(2^8)."""
from itertools import combinations, permutations
from functools import lru_cache
from random import Random
import numpy as np
import sys,time
ALL=511
P=[]
for a in combinations(range(9),3):
    m=sum(1<<d for d in a)
    for b in combinations([d for d in range(9) if not m>>d&1],3):
        n=sum(1<<d for d in b);P.append((m,n,ALL^m^n))
PI={p:i for i,p in enumerate(P)}
@lru_cache(None)
def triples():
    # 56 partners per partition; the third partition is determined.
    out=[]
    for i,a in enumerate(P):
        opts=[(j,k) for j,b in enumerate(P) if all(not(x&y) for x,y in zip(a,b)) for k in [PI[tuple(ALL^x^y for x,y in zip(a,b))]]]
        out.append(np.asarray(opts,dtype=np.int32).reshape(-1,2))
    return out
@lru_cache(None)
def blank():
    rows=[]
    for a in P:
        val=0
        for x,y,z in __import__('itertools').product(*(list(permutations([d for d in range(9) if m>>d&1])) for m in a)):
            j=PI[tuple((1<<x[c])|(1<<y[c])|(1<<z[c]) for c in range(3))];val|=1<<j
        rows.append(val)
    return rows

@lru_cache(maxsize=256)
def box(clues):
    row=[0]*3;col=[0]*3
    for i,d in enumerate(clues):
        if d in '.0':continue
        row[i//3]|=1<<(int(d)-1);col[i%3]|=1<<(int(d)-1)
    ri=[i for i,p in enumerate(P) if all((a&b)==b for a,b in zip(p,row))]
    ci=[i for i,p in enumerate(P) if all((a&b)==b for a,b in zip(p,col))]
    cm=sum(1<<j for j in ci);basis={};v=[];coeff=[]
    for i in ri:
        a=blank()[i]&cm;x=a;t=0
        while x:
            h=x.bit_length()-1
            if h in basis:
                b,j=basis[h];x^=b;t^=1<<j
            else:
                j=len(v);v.append(x);basis[h]=(x,j);t^=1<<j;break
        coeff.append(t)
    r=len(v)
    U=np.zeros((len(P),r),np.uint8);V=np.zeros_like(U)
    for i,x in zip(ri,coeff):
        for k in range(r):U[i,k]=(x>>k)&1
    for j in ci:
        for k,x in enumerate(v):V[j,k]=(x>>j)&1
    return U,V

# GF(256), AES polynomial x^8+x^4+x^3+x+1. 0/1 operations use fast uint8 dot.
def mul(a,b):
    c=0
    while b:
        if b&1:c^=a
        b>>=1;a=(a<<1)^ (0x11b if a&128 else 0)
    return c
MT=np.array([[mul(a,b) for b in range(256)] for a in range(256)],dtype=np.uint8)
def isring(mode):return type(mode) is int
def dtype(mode):return object if isring(mode) and mode>256 else np.uint8

def mm(a,b,weighted):
    if isring(weighted):
        mask=weighted-1
        if weighted>256:return (a.astype(object)@b.astype(object))&mask
        if a.shape[0]*a.shape[1]*b.shape[1]>=100000 and a.shape[1]*mask*mask<(1<<24):
            return (a.astype(np.float32)@b.astype(np.float32)).astype(np.uint32).astype(np.uint8)&mask
        return (a@b)&mask
    if not weighted:
        # Exact integer dot through FP32 when the sum cannot exceed 2^24.
        if a.shape[0]*a.shape[1]*b.shape[1]>=100000 and a.shape[1]<(1<<24):
            return (a.astype(np.float32)@b.astype(np.float32)).astype(np.uint32).astype(np.uint8)&1
        return (a@b)&1
    c=np.zeros((a.shape[0],b.shape[1]),np.uint8)
    for j in range(a.shape[1]):
        if np.any(a[:,j]) and np.any(b[j]):c^=MT[a[:,j,None],b[j,None,:]]
    return c

def contract(a,ae,b,be,weighted):
    common=[x for x in ae if x in be];al=[x for x in ae if x not in common];bl=[x for x in be if x not in common]
    def shape(x,es,ys):return tuple(x.shape[es.index(y)] for y in ys)
    aa=a.transpose([ae.index(x) for x in al+common]);bb=b.transpose([be.index(x) for x in common+bl]);
    na=int(np.prod(shape(a,ae,al)));nb=int(np.prod(shape(b,be,bl)));nc=int(np.prod(shape(a,ae,common)))
    z=mm(aa.reshape(na,nc),bb.reshape(nc,nb),weighted).reshape(shape(a,ae,al)+shape(b,be,bl))
    return z,al+bl

def tensor(vs,weighted):
    # A band/stack is the sum of outer products over compatible partition triples.
    v,w,z=vs;out=np.zeros((v.shape[1],w.shape[1],z.shape[1]),dtype(weighted));terms=0
    a=np.any(v,axis=1);b=np.any(w,axis=1);c=np.any(z,axis=1)
    for i in np.flatnonzero(a):
        pair=triples()[i];ok=b[pair[:,0]]&c[pair[:,1]];pair=pair[ok];terms+=len(pair)
        if not len(pair):continue
        x=mm(w[pair[:,0]].T,z[pair[:,1]],weighted)
        if isring(weighted):out=(out+v[i,:,None,None]*x[None,:,:])&(weighted-1)
        else:out^=MT[v[i,:,None,None],x[None,:,:]] if weighted else (v[i,:,None,None]*x[None,:,:])
    return out,terms

def outer(vs,weighted):
    a,b,c=vs
    if isring(weighted):return (a[:,None,None]*b[None,:,None]*c[None,None,:])&(weighted-1)
    if weighted:return MT[MT[a[:,None],b[None,:]][:,:,None],c[None,None,:]]
    return a[:,None,None]*b[None,:,None]*c[None,None,:]

ES=[[3*i+j for j in range(3)] for i in range(3)]+[[3*i+j for i in range(3)] for j in range(3)]
# Choose contraction order minimizing maximum product of live + eliminated dimensions.
def plan(ranks,exclude=-1):
    nodes=[i for i in range(6) if i!=exclude];best=None
    for p in permutations(nodes):
        front=set();cost=0;peak=0
        for i in p:
            u=front|set(ES[i]);cost+=__import__('math').prod(ranks[e] for e in u);front^=set(ES[i]);peak=max(peak,__import__('math').prod(ranks[e] for e in front))
        score=(cost,peak,p)
        if best is None or score<best:best=score
    return best

def ringfactor(a,q):
    # Exact rank-channel decomposition mod 2^k. At a minimum-valuation pivot,
    # divide the residual by its common 2^v, eliminate a unit, then scale back.
    a=a.copy();n,m=a.shape;us=[];vs=[];v=0
    while v<q.bit_length()-1 and np.any(a):
        nz=np.flatnonzero(a&1)
        if not len(nz):a>>=1;v+=1;continue
        i,j=divmod(int(nz[0]),m);mask=(q>>v)-1;u=a[:,j].copy();w=(a[i,:]*pow(int(a[i,j]),-1,mask+1))&mask
        a=(a-u[:,None]*w[None,:])&mask;us.append(u<<v);vs.append(w)
    return np.array(us,dtype(q)).reshape(len(us),n).T,np.array(vs,dtype(q)).reshape(len(us),m)

@lru_cache(maxsize=128)
def ringbox(clues,q):
    row=[0]*3;col=[0]*3
    for i,d in enumerate(clues):
        if d not in '.0':row[i//3]|=1<<(int(d)-1);col[i%3]|=1<<(int(d)-1)
    ri=[i for i,p in enumerate(P) if all((a&b)==b for a,b in zip(p,row))]
    ci=[i for i,p in enumerate(P) if all((a&b)==b for a,b in zip(p,col))]
    a=np.array([[(blank()[i]>>j)&1 for j in ci] for i in ri],dtype(q)).reshape(len(ri),len(ci));u,v=ringfactor(a,q);r=v.shape[0]
    U=np.zeros((len(P),r),dtype(q));V=np.zeros_like(U);U[ri]=u;V[ci]=v.T;return U,V

def factor(a,weighted):
    n,m=a.shape
    if isring(weighted):return ringfactor(a,weighted)
    if not weighted:
        basis={};bs=[];co=[]
        for row in np.packbits(a,axis=1,bitorder='little'):
            x=int.from_bytes(row.tobytes(),'little');t=0
            while x:
                h=x.bit_length()-1
                if h in basis:
                    b,j=basis[h];x^=b;t^=1<<j
                else:
                    j=len(bs);bs.append(x);basis[h]=(x,j);t^=1<<j;break
            co.append(t)
        r=len(bs);u=np.array([[(t>>j)&1 for j in range(r)] for t in co],np.uint8).reshape(n,r)
        b=np.unpackbits(np.array([list(x.to_bytes((m+7)//8,'little')) for x in bs],np.uint8).reshape(r,(m+7)//8),axis=1,bitorder='little')[:,:m]
        return u,b
    # Characteristic-two row elimination over GF(256).
    piv=[];bs=[];u=np.zeros((n,n),np.uint8)
    for i,row in enumerate(a):
        x=row.copy()
        for j,h in enumerate(piv):
            t=x[h];u[i,j]=t
            if t:x^=MT[t,bs[j]]
        nz=np.flatnonzero(x)
        if len(nz):
            h=nz[0];t=x[h];u[i,len(bs)]=t;inv=np.flatnonzero(MT[t]==1)[0];bs.append(MT[inv,x]);piv.append(h)
    return u[:,:len(bs)],np.array(bs,np.uint8).reshape(len(bs),m)

def gauge(ts,ranks,weighted,exclude):
    ts=list(ts);ranks=list(ranks);changes=0
    # Safe only for internal bonds of the requested contraction.
    while True:
        changed=False
        for i in range(6):
            if i==exclude:continue
            for a,e in enumerate(ES[i]):
                j=3+e%3 if i<3 else e//3
                if j==exclude:continue
                x=np.moveaxis(ts[i],a,0);d=x.shape[0]
                if d<=1:continue
                u,b=factor(x.reshape(d,-1),weighted);r=b.shape[0]
                if r==d:continue
                if not r:return None,ranks,changes
                ts[i]=np.moveaxis(b.reshape((r,)+x.shape[1:]),0,a)
                ax=ES[j].index(e);y=np.moveaxis(ts[j],ax,0)
                z=mm(u.T,y.reshape(d,-1),weighted).reshape((r,)+y.shape[1:]);ts[j]=np.moveaxis(z,0,ax)
                ranks[e]=r;changes+=1;changed=True
        if not changed:break
    return ts,ranks,changes

class Limit(Exception):pass
MAX_COST=50_000_000
MAX_PEAK=5_000_000

def net(ts,ranks,weighted,exclude=-1):
    old=ranks;ts,ranks,_=gauge(ts,ranks,weighted,exclude)
    if ts is None:return (np.array(0,np.uint8) if exclude<0 else np.zeros(tuple(old[e] for e in ES[exclude]),np.uint8)),0,0
    cost,peak,p=plan(ranks,exclude);a=np.array(1,dtype(weighted));ae=[]
    if (MAX_PEAK is not None and peak>MAX_PEAK) or (MAX_COST is not None and cost>MAX_COST):raise Limit((cost,peak))
    for i in p:a,ae=contract(a,ae,ts[i],ES[i],weighted)
    if exclude>=0:a=a.transpose([ae.index(x) for x in ES[exclude]])
    return a,cost,peak

def solve(p,weighted=False,seed=0):
    if len(p)!=81 or any(x not in '.0123456789' for x in p):raise ValueError('expected 81 Sudoku cells')
    if isring(weighted) and (weighted<2 or weighted&(weighted-1)):raise ValueError('modulus must be a power of two')
    rng=Random(seed);vs=[];ranks=[]
    for i in range(3):
        for j in range(3):
            clue=''.join(p[(3*i+r)*9+3*j+c] for r in range(3) for c in range(3));u,v=ringbox(clue,weighted) if isring(weighted) else box(clue);ranks.append(u.shape[1]);vs.append((u,v))
    if not all(ranks):return 0,'',ranks,0,0,0
    if weighted is True:
        vs=[tuple(MT[a,np.array([rng.randrange(256) for _ in P],np.uint8)[:,None]] for a in z) for z in vs]
    vecs=[[vs[e][i//3] for e in ES[i]] for i in range(6)];tensors=[];terms=0
    for v in vecs:
        t,n=tensor(v,weighted);tensors.append(t);terms+=n
    value,cost,peak=net(tensors,ranks,weighted);value=int(value)
    if not value:return value,'',ranks,cost,peak,terms
    selected=[]
    # Fix one row partition triple with nonzero conditional polynomial value.
    for i in range(3):
        env,_,_=net(tensors,ranks,weighted,i);v,w,z=vecs[i];found=False
        for a in np.flatnonzero(np.any(v,axis=1)):
            # Contract the environment with the first row vector once, reuse.
            q=mm(v[a,None,:],env.reshape(len(v[a]),-1),weighted).reshape(w.shape[1],z.shape[1])
            pairs=triples()[a];b=pairs[:,0];c=pairs[:,1];ok=np.any(w[b],axis=1)&np.any(z[c],axis=1);b=b[ok];c=c[ok]
            if not len(b):continue
            x=mm(w[b],q,weighted)
            if isring(weighted):y=np.sum(x*z[c],axis=1)&(weighted-1)
            elif weighted:y=np.bitwise_xor.reduce(MT[x,z[c]],axis=1)
            else:y=np.sum(x*z[c],axis=1)&1
            good=np.flatnonzero(y)
            if len(good):
                k=good[0];bc=(int(a),int(b[k]),int(c[k]));selected.append(bc);tensors[i]=outer([v[a],w[b[k]],z[c[k]]],weighted);found=True;break
        assert found
    # Row restrictions now disconnect the three stacks. Any compatible column
    # triple in each stack supplies an original solution; weights are irrelevant.
    cols=[]
    for j in range(3):
        rs=[selected[i][j] for i in range(3)];cl=[]
        for i in range(3):
            # Original unweighted matrix restricted by clues.
            clue=''.join(p[(3*i+r)*9+3*j+c] for r in range(3) for c in range(3));u,v=box(clue)
            cl.append((v@u[rs[i]])&1)
        hit=None
        for a in np.flatnonzero(cl[0]):
            b=triples()[a];ok=cl[1][b[:,0]]&cl[2][b[:,1]]
            if np.any(ok):hit=(int(a),*map(int,b[np.flatnonzero(ok)[0]]));break
        assert hit is not None;cols.append(hit)
    g=['?']*81
    for i in range(3):
        for j in range(3):
            a=P[selected[i][j]];b=P[cols[j][i]]
            for r in range(3):
                for c in range(3):
                    x=a[r]&b[c];assert x.bit_count()==1;g[(3*i+r)*9+3*j+c]=str(x.bit_length())
    g=''.join(g);assert valid(p,g);return value,g,ranks,cost,peak,terms

def valid(p,g):
    h=[g[i*9:i*9+9] for i in range(9)]+[g[i::9] for i in range(9)]+[''.join(g[(3*i+r)*9+3*j+c] for r in range(3) for c in range(3)) for i in range(3) for j in range(3)]
    return all(set(x)==set('123456789') for x in h) and all(a in '.0' or a==b for a,b in zip(p,g))
def exact_modulus():
    # Each row is a permutation: the total count is <= (9!)^9.
    return 1<<(__import__('math').factorial(9)**9).bit_length()

if __name__=='__main__':
    if '--unlimited' in sys.argv:MAX_COST=MAX_PEAK=None;sys.argv.remove('--unlimited')
    t=time.perf_counter();print('precompute',len(blank()),sum(map(len,triples())),box('.'*9)[0].shape[1],time.perf_counter()-t,file=sys.stderr)
    print('name,weighted,value,seconds,ranks,cost,peak,localterms,solution',flush=True)
    for line in open(sys.argv[1]):
        name,p=line.strip().split('\t')[:2];st=time.perf_counter();w=(exact_modulus() if sys.argv[2]=='exact' else int(sys.argv[2][3:]) if sys.argv[2].startswith('mod') else sys.argv[2]=='weighted') if len(sys.argv)>2 else False;
        try:a,g,r,c,pk,terms=solve(p,w,737)
        except Limit as e:a,g,r,c,pk,terms=-1,'',[],*e.args[0],0
        print(name,int(w),a,round(time.perf_counter()-st,6),':'.join(map(str,r)),c,pk,terms,g,sep=',',flush=True)
