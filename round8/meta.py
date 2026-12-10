"""Meta-level conditional fiber reuse and rank-certified probe selection.
A conditional relaxation is an affine equation space, not a witness set.
Within a fixed quadratic quotient, cache only sound conditional consequences.
"""
from pathlib import Path
import sys
for sub in ('round4','round5','round6'):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/sub))
from pair_slice import *
from collections import Counter

def canon(rows):
    p={}
    for r in rows:
        h=add(p,r)
        if h==0:return None
    # reduced echelon: erase all lower pivots from higher rows
    for h in sorted(p):
        x=p[h]
        for k in p:
            if k>h and p[k]>>h&1:p[k]^=x
    return tuple(p[h] for h in sorted(p))

def join(a,b):
    return None if a is None or b is None else canon(a+b)

def meet(a,b):
    if a is None:return b
    if b is None:return a
    return canon(intersection(a,b))

def conditions(b,w):return tuple((a<<1)|((w>>i)&1) for i,a in enumerate(b))

class Meta:
    def __init__(self,Q):
        self.Q=Q;self.cache={};self.calls=0;self.hits=0;self.refutes=0;self.probes=0;self.pairs=0;self.fast=0
    def close(self,a):
        if a is None:return None
        if a in self.cache:self.hits+=1;return self.cache[a]
        r=self.Q.fiber(a);self.calls+=1
        z=None if r is None else canon(r)
        if z is None:self.refutes+=1
        self.cache[a]=z
        if z is not None:self.cache[z]=z # fixed point of affine-prolongation closure
        return z
    def cover(self,rows,already=False):
        self.probes+=1;z=None
        for a in rows:
            r=a if already else self.close(a)
            z=meet(z,r)
            if z==():break
        return z

def meta_equations(fs,d,cap=64,maxpairs=2000,order='rank',mode='reuse',cls=NativeQuotient):
    start=perf_counter();Q=cls(fs,d);m=Meta(Q)
    def finish(r):
        return (None if r is None else {v.bit_length()-2:(v>>1,v&1) for v in r}),dict(seconds=perf_counter()-start,calls=m.calls,hits=m.hits,probes=m.probes,pairs=m.pairs,refutes=m.refutes,fast=m.fast,width=getattr(Q,'width',0))
    if Q.bad:return finish(None)
    if Q.aff:return finish(Q.aff)
    cnt=Counter(a for b,w in fs for a in b);cnt.update(a for b,w in fs for a in group_forms(b,w) if a)
    forms=sorted(set(cnt)|{1<<j for j in range(d)},key=lambda a:(-cnt[a],a.bit_count(),a))
    ids=sorted(range(len(fs)),key=lambda i:(len(fs[i][1]),-sum(cnt[a] for a in fs[i][0]),len(fs[i][0])))
    local={}
    def labels(i):
        if i not in local:
            b,ws=fs[i];local[i]={w:m.close(canon(conditions(b,w))) for w in ws}
        return local[i]
    if order=='groups':
        for i in ids:
            z=m.cover(labels(i).values(),True)
            if z!=():return finish(z)
    for a in forms:
        z=m.cover(((a<<1,),((a<<1)|1,)))
        if z!=():return finish(z)
    if order!='groups':
        for i in ids:
            z=m.cover(labels(i).values(),True)
            if z!=():return finish(z)
    pairs=[]
    for i,j in combinations(range(len(fs)),2):
        r=len(pair(fs[i][0],fs[j][0]))
        if r:pairs.append((-r,len(fs[i][1])*len(fs[j][1]),i,j))
    pairs.sort()
    # The pair of local labels need not be explicitly merged: their exact
    # joint guard is just the union of affine equations. Combine cached
    # overapproximations before calling expensive quadratic closure.
    if mode=='rank':
        # Static exact meta-score: estimate surviving fibers from conditional
        # affine compatibility; evaluate only the best few at a time.
        scored=[]
        for _,_,i,j in pairs[:maxpairs]:
            a,b=labels(i),labels(j);rows=[];z=None
            for u in a.values():
                for v in b.values():
                    k=join(u,v)
                    if k is not None:rows.append(k);z=meet(z,k)
            if z!=():m.fast+=1;return finish(z)
            rows=tuple(dict.fromkeys(rows))
            if len(rows)>cap:continue
            # prioritize few remaining distinct fibers, large average rank
            scored.append((len(rows),-sum(map(len,rows))/max(1,len(rows)),i,j,rows))
        scored.sort(key=lambda t:t[:4])
        for _,_,i,j,rows in scored:
            m.pairs+=1;z=m.cover(rows)
            if z!=():return finish(z)
    else:
        for _,_,i,j in pairs[:maxpairs]:
            a,b=labels(i),labels(j);rows=[];z=None
            for u in a.values():
                for v in b.values():
                    k=join(u,v)
                    if k is not None:rows.append(k);z=meet(z,k)
            if z!=():m.fast+=1;return finish(z)
            rows=tuple(dict.fromkeys(rows))
            if len(rows)>cap:continue
            m.pairs+=1;z=m.cover(rows)
            if z!=():return finish(z)
    return finish(())

def descend_meta(fs,d,**kw):
    info={'charts':[],'steps':[]}
    while fs:
        Q,s=meta_equations(fs,d,**kw);info['steps'].append(s)
        if Q is None:return None,0,info
        if not Q:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in Q.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    from random import Random
    R=Random(519260);n=0;t=perf_counter()
    for k in range(600):
        d=R.randrange(1,11);fs=[]
        for _ in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)]
        for mode in ('reuse','rank'):
            f,dd,info=descend_meta(fs,d,mode=mode)
            sol=[] if f is None else [restore(x,info) for x in range(1<<dd) if all(sig(b,x) in w for b,w in f)]
            assert sorted(sol)==ref,(mode,fs,ref,sol);n+=1
    print(n,'exhaustive transformed-solution-set comparisons passed',perf_counter()-t)
if __name__=='__main__':test()
