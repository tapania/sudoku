"""Quadratic star saturation: cancel all non-star quadratic terms, multiply by
one variable, and retain the result in degree <=2. No cubic storage.
"""
from macaulay import Ring,quadratics
from implicit import *
from time import perf_counter

def star_equations(fs,d,roundcap=8,workcap=1000000):
    R=Ring(d,2);P={};Q={};work=0;sweeps=0;t=perf_counter();base=list(quadratics(fs,d,R))
    def add(row):
        while row:
            h=row.bit_length()-1
            if h in P:row^=P[h]
            else:P[h]=row;return 1
        return 0
    for a in base:add(a)
    qrank=len(P)
    masks=[sum(1<<j for j,x in enumerate(R.m) if x.bit_count()==2 and not x>>i&1) for i in range(d)]
    for _ in range(roundcap):
        sweeps+=1;old=len(P)
        for i,mask in enumerate(masks):
            S={};new=[]
            for row in P.values():
                x=row&mask
                while x:
                    h=x.bit_length()-1
                    if h in S:row^=S[h];x=row&mask
                    else:S[h]=row;break
                if not x:new.append(R.multiply_var(row,i))
                work+=1
            for row in new:add(row)
            if any(h<=d for h in P) or work>=workcap:break
        if len(P)==old or any(h<=d for h in P) or work>=workcap:break
    for h,row in P.items():
        if h<=d:
            ok,z=insert(Q,row>>1,row&1)
            if not ok and z:return None,{'rank':len(P),'qrank':qrank,'work':work,'sweeps':sweeps,'seconds':round(perf_counter()-t,4)}
    return Q,{'rank':len(P),'qrank':qrank,'work':work,'sweeps':sweeps,'gain':len(Q),'seconds':round(perf_counter()-t,4)}

def star_descend(fs,d,rounds=20,roundcap=8,workcap=1000000):
    info={'charts':[],'steps':[]}
    for _ in range(rounds):
        if not fs:break
        P,s=star_equations(fs,d,roundcap,workcap);info['steps'].append(s)
        if P is None:return None,0,info
        if not P:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in P.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    from random import Random
    R=Random(519242);t=perf_counter();gains=0;bad=0
    for k in range(1200):
        d=R.randrange(1,10);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)]
        f,d2,info=star_descend(fs,d);actual=0 if f is None else sum(all(sig(b,x) in w for b,w in f) for x in range(1<<d2))
        assert actual==len(ref);gains+=bool(ref) and d2<d;bad+=f is None
    print('quadratic star saturation',1200,'exhaustive transformed-count comparisons',gains,'SAT gains',bad,'UNSAT detected',round(perf_counter()-t,3),'seconds')
if __name__=='__main__':test()
