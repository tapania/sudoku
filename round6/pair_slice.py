"""Bounded two-factor local lookahead, no recursive solution enumeration."""
from native_slice import *
from fusion import merge
from cycle import pair
from itertools import combinations

def pair_equations(fs,d,cap=64,maxpairs=2000,cls=NativeQuotient):
    t=perf_counter();Q=cls(fs,d);st={'probes':0,'fibers':0,'failed':0,'rank':Q.rank,'width':getattr(Q,'width',0),'seconds':0.0}
    def finish(rows):
        st['seconds']=perf_counter()-t
        return (None if rows is None else {v.bit_length()-2:(v>>1,v&1) for v in rows}),st
    if Q.bad:return finish(None)
    if Q.aff:return finish(Q.aff)
    pairs=[]
    for i,j in combinations(range(len(fs)),2):
        r=len(pair(fs[i][0],fs[j][0]))
        if r:pairs.append((-(r),len(fs[i][1])*len(fs[j][1]),i,j))
    pairs.sort()
    for _,_,i,j in pairs[:maxpairs]:
        f=merge(fs[i],fs[j],cap)
        if f is None:continue
        b,ws=f;rows=None;alive=0;st['probes']+=1
        for w in ws:
            st['fibers']+=1;r=Q.fiber([(a<<1)|((w>>i)&1) for i,a in enumerate(b)])
            if r is None:st['failed']+=1;continue
            alive+=1;rows=r if rows is None else intersection(rows,r)
            if not rows:break
        if not alive:return finish(None)
        if rows:return finish(rows)
    return finish([])

def descend_pair(fs,d,cap=64,maxpairs=2000,rounds=100,cls=NativeQuotient):
    info={'charts':[],'steps':[]}
    for _ in range(rounds):
        if not fs:break
        Q,s=eq_quotient(fs,d,'hybrid',cls=cls);s['method']='single';info['steps'].append(s)
        if Q is None:return None,0,info
        if not Q:
            Q,s=pair_equations(fs,d,cap,maxpairs,cls);s['method']='pair';info['steps'].append(s)
            if Q is None:return None,0,info
            if not Q:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in Q.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    from random import Random
    R=Random(519250);n=0;t=perf_counter()
    for k in range(600):
        d=R.randrange(1,11);fs=[]
        for _ in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)]
        a,st=pair_equations(fs,d)
        if a is None:assert not ref
        else:assert all(all((v&x).bit_count()%2==t for v,t in a.values()) for x in ref)
        f,dd,info=descend_pair(fs,d);actual=0 if f is None else sum(all(sig(b,x) in w for b,w in f) for x in range(1<<dd))
        assert actual==len(ref)
        n+=1
    print('pair slice',n,'exhaustive transformed-count and direct equation comparisons passed')
if __name__=='__main__':test()
