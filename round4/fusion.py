"""Bounded explicit cluster fusion; tree defect never increases.
Each merge preserves exactly the joint allowed local evaluations.
"""
from cycle import pair,insert,reduce,tagged,sig,setup,hull,basis

def merge(a,b,cap):
    A,xs=a;B,ys=b;n=len(A);p=tagged(A);C=list(A);added=[]
    for i,x in enumerate(B):
        if insert(p,x,1<<len(C))[0]:C.append(x);added.append(i)
    bm=[reduce(p,x) for x in B];assert all(x is not None for x in bm)
    extra=[sum(((y>>j)&1)<<i for i,j in enumerate(added))<<n for y in ys]
    out=[]
    for x in xs:
        for y,z in zip(ys,extra):
            v=x|z
            if sig(bm,v)==y:
                out.append(v)
                if len(out)>cap:return None
    return C,out

def fusion(fs,d,cap=64,maxmerges=None):
    s=setup(fs,d);before=s['kappa'];n=len(fs)
    if n<2:return fs,{'before':before,'after':before,'merges':0,'labels':sum(len(w) for b,w in fs)}
    f=dict(enumerate(fs));adj={i:set() for i in f};weights={}
    def key(i,j):return (min(i,j),max(i,j))
    for i in s['order'][1:]:
        j=s['par'][i];adj[i].add(j);adj[j].add(i);weights[key(i,j)]=len(pair(f[i][0],f[j][0]))
    kappa=before;merges=0;cache={}
    while len(f)>1 and (maxmerges is None or merges<maxmerges):
        best=None
        for i,j in list(weights):
            if (i,j) not in cache:
                a=merge(f[i],f[j],cap)
                if a is None:cache[i,j]=None
                else:
                    w={v:len(pair(a[0],f[v][0])) for v in (adj[i]|adj[j])-{i,j}}
                    gain=sum(w[v]-weights[key(i if v in adj[i] else j,v)] for v in w)
                    cache[i,j]=(gain,a,w)
            z=cache[i,j]
            if z is None:continue
            gain,a,w=z
            # Prefer real defect reductions, then narrow local tables.
            score=(gain,-len(a[1]),-len(a[0]))
            if best is None or score>best[0]:best=(score,i,j,a,w)
        if best is None:break
        (gain,*_),i,j,a,w=best
        assert gain>=0;kappa-=gain;merges+=1
        if not a[1]:return [a],{'before':before,'after':0,'merges':merges,'labels':0}
        affected=adj[i]|adj[j]|{i,j};
        for v in adj[i]:weights.pop(key(i,v),None);adj[v].discard(i)
        for v in adj[j]:weights.pop(key(j,v),None);adj[v].discard(j)
        adj[i]=set(w);del adj[j];f[i]=a;del f[j]
        for v in w:adj[v].add(i);weights[key(i,v)]=w[v]
        cache={k:v for k,v in cache.items() if not (set(k)&affected)}
    out=list(f.values());t=setup(out,d);assert t['kappa']<=kappa<=before
    return out,{'before':before,'after':t['kappa'],'merges':merges,'labels':sum(len(w) for b,w in out)}

def test():
    from cycle import count,selftest
    from random import Random
    R=Random(519234);gains=0
    for k in range(500):
        d=R.randrange(1,9);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        expect=count(setup(fs,d),cap=None)[0]
        out,info=fusion(fs,d,cap=8);actual=count(setup(out,d),cap=None)[0]
        assert expect==actual;gains+=info['after']<info['before']
    print('fusion comparisons',500,'defect decreases',gains)

if __name__=='__main__':test()
