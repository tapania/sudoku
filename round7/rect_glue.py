"""Use a certified product cover as two conditional quadratic fibers.
The covers overlap; safe for common entailments, not for summing counts.
"""
from colon import compile_lift,basis,intersect,local_form
from theta import Limit
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
for p in ('round4','round5','round6'):sys.path.insert(0,str(root/p))
from native_slice import NativeQuotient,intersection
from descent import affine_step,restore
from time import perf_counter
from random import Random

def rect_equations(fs,d,seedcap=12,paircap=12):
    start=perf_counter();Q=NativeQuotient(fs,d);st={'probes':0,'fibers':0,'failed':0,'rank':Q.rank,'colon_calls':0,'covered':0,'max_gain':0}
    def finish(rows):
        st['seconds']=perf_counter()-start
        return None if rows is None else {v.bit_length()-2:(v>>1,v&1) for v in rows},st
    if Q.bad:return finish(None)
    if Q.aff:return finish(Q.aff)
    _,_,s=compile_lift(fs,d,seedcap,paircap)
    for key in ('colon_calls','covered','max_gain'):st[key]=s[key]
    for A,B,gain in s['probes']:
        st['probes']+=1;st['fibers']+=2;x=Q.fiber(A);y=Q.fiber(B);st['failed']+=int(x is None)+int(y is None)
        if x is None and y is None:return finish(None)
        eq=y if x is None else x if y is None else intersection(x,y)
        if eq:return finish(eq)
    return finish([])

def descend_rect(fs,d,rounds=10,seedcap=12,paircap=12):
    info={'charts':[],'steps':[]}
    for _ in range(rounds):
        if not fs:break
        P,s=rect_equations(fs,d,seedcap,paircap);info['steps'].append(s)
        if P is None:return None,0,info
        if not P:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in P.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    R=Random(519267);t=perf_counter();gains=0
    for k in range(500):
        d=R.randrange(1,10);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for j in range(R.randrange(1,5)));a=R.randrange(1<<len(b));ws=[a]+[a^(1<<j) for j in range(len(b))] if R.randrange(3) else [x for x in range(1<<len(b)) if R.randrange(2)];fs.append((b,ws))
        ref=[x for x in range(1<<d) if all(local_form(b,x) in w for b,w in fs)]
        f,dd,info=descend_rect(fs,d);actual=0 if f is None else sum(all(local_form(b,x) in w for b,w in f) for x in range(1<<dd));assert actual==len(ref)
        if actual:
            x=next(x for x in range(1<<dd) if all(local_form(b,x) in w for b,w in f));assert restore(x,info) in ref
            gains+=dd<d
    print('rectangle quadratic gluing: 500 exhaustive transformed-count/witness tests; SAT gains',gains,'seconds',round(perf_counter()-t,3))
if __name__=='__main__':test()
