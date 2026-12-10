"""Quadratic quotient contraction and multiway affine gluing.
The immutable base row space is eliminated once. Each probe operates only
on the quotient coordinates, which have constant/linear columns first.
"""
from slicing import *
from collections import Counter

class Quotient:
    def __init__(self,fs,d):
        self.d=d;R=Ring(d,2);P={}
        for row in quadratics(fs,d,R):add(P,row)
        self.P=P;self.R=R;self.rank=len(P)
        self.aff=affine(P,d);self.bad=0 in P
        if self.aff:return
        ns=[];n=0
        for i in range(len(R.m)):
            if i not in P:ns.append(1<<n);n+=1
            else:
                x=P[i]^(1<<i);v=0
                while x:
                    j=(x&-x).bit_length()-1;x^=1<<j;v^=ns[j]
                ns.append(v)
        self.width=n
        self.mul=[[ns[R.idx[(1<<j)|((1<<k) if k>=0 else 0)]] for k in range(-1,d)] for j in range(d)]
        self.cache={}
    def products(self,a):
        v=self.cache.get(a)
        if v is not None:return v
        ids=[];x=a
        while x:
            h=(x&-x).bit_length()-1;x^=1<<h;ids.append(h)
        v=[xor(row[h] for h in ids) for row in self.mul]
        if len(self.cache)<2048:self.cache[a]=v
        return v
    def fiber(self,rows):
        P={};q=[]
        for row in rows:
            h=add(P,row)
            if h==0:return None
            if h>0:q.append(h)
        at=0
        while at<len(q):
            h=q[at];at+=1
            for row in self.products(P[h]):
                k=add(P,row)
                if k==0:return None
                if 0<k<=self.d:q.append(k)
        return affine(P,self.d)

def group_forms(b,w):
    # Recover affine local indicator functions if allowed evaluations are independent.
    P={}
    for i,x in enumerate(w):
        if not insert(P,1|(x<<1),1<<i)[0]:return []
    if len(P)!=len(b)+1:return []
    m=[reduce(P,1<<i) for i in range(len(b)+1)]
    return [xor(v for j,v in enumerate(b) if m[j+1]>>i&1) for i in range(len(w))]

def eq_quotient(fs,d,mode='binary',limit=0,cls=Quotient):
    t=perf_counter();Q=cls(fs,d);st={'probes':0,'fibers':0,'failed':0,'rank':Q.rank,'width':getattr(Q,'width',0),'seconds':0.0}
    def finish(rows):
        st['seconds']=perf_counter()-t
        return (None if rows is None else {v.bit_length()-2:(v>>1,v&1) for v in rows}),st
    if Q.bad:return finish(None)
    if Q.aff:return finish(Q.aff)
    cnt=Counter(a for b,w in fs for a in b);cnt.update(a for b,w in fs for a in group_forms(b,w) if a)
    forms=sorted(set(cnt)|{1<<j for j in range(d)},key=lambda a:(-cnt[a],a.bit_count(),a))
    # Each probe is an exhaustive partition by its local observable(s). For
    # factor labels only, excluded signatures are already impossible by input.
    probes=[]
    if mode in ('binary','hybrid'):
        probes.extend([[(a<<1)|bit] for bit in (0,1)] for a in forms)
    if mode in ('groups','hybrid'):
        ordered=sorted(fs,key=lambda f:(len(f[1]),-sum(cnt[a] for a in f[0]),len(f[0])))
        probes.extend([[(a<<1)|((w>>i)&1) for i,a in enumerate(b)] for w in ws] for b,ws in ordered)
    if limit:probes=probes[:limit]
    for probe in probes:
        st['probes']+=1;rows=None;alive=0
        for branch in probe:
            st['fibers']+=1;r=Q.fiber(branch)
            if r is None:st['failed']+=1;continue
            alive+=1
            rows=r if rows is None else intersection(rows,r)
            if not rows:break # remaining intersections cannot enlarge
        if not alive:return finish(None)
        if rows:return finish(rows)
    return finish([])

def descend_q(fs,d,mode='hybrid',limit=0,rounds=100,cls=Quotient):
    info={'charts':[],'steps':[]}
    for _ in range(rounds):
        if not fs:break
        Q,s=eq_quotient(fs,d,mode,limit,cls);info['steps'].append(s)
        if Q is None:return None,0,info
        if not Q:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in Q.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    from random import Random
    R=Random(519248);n=0;t=perf_counter()
    for k in range(600):
        d=R.randrange(1,11);fs=[]
        for _ in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        e=sum(all(sig(b,x) in w for b,w in fs) for x in range(1<<d))
        for mode in ('binary','groups','hybrid'):
            f,dd,info=descend_q(fs,d,mode);actual=0 if f is None else sum(all(sig(b,x) in w for b,w in f) for x in range(1<<dd))
            assert actual==e,(mode,fs,e,actual)
            if actual:
                x=next(x for x in range(1<<dd) if all(sig(b,x) in w for b,w in f));y=restore(x,info);assert all(sig(b,y) in w for b,w in fs)
            n+=1
    print('quotient',n,'exhaustive transformed-count comparisons passed',round(perf_counter()-t,3),'seconds')
if __name__=='__main__':test()
