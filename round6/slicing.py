"""Polynomial-space two-fiber quadratic closure and affine gluing.
A fiber carries all degree-2 constraints plus a selected linear condition.
Its derived affine hull is an overapproximation, never treated as exact.
"""
from staircase import *
from macaulay import Ring,quadratics
from itertools import combinations

def add(P,row):
    while row:
        h=row.bit_length()-1
        if h in P:row^=P[h]
        else:P[h]=row;return h
    return -1

def affine(P,d):return [row for h,row in P.items() if h<=d]

def close_linear(P,R,initial=()):
    # Any newly derived affine row can be multiplied by each variable at degree two.
    todo=list(initial);seen=set()
    while todo:
        h=todo.pop()
        if h in seen:continue
        seen.add(h)
        if h==0:return False
        row=P[h]
        for j in range(R.d):
            k=add(P,R.multiply_var(row,j))
            if k==0:return False
            if 0<k<=R.d:todo.append(k)
    return 0 not in P

def intersection(a,b):
    P={};out=[]
    for i,x in enumerate(a):assert insert(P,x,1<<i)[0]
    for x in b:
        ok,z=insert(P,x)
        if not ok:out.append(xor(a[i] for i in range(len(a)) if z>>i&1))
    return out

def slice_equations(fs,d,limit=0,mode='coordinates',passes=2):
    t=perf_counter();R=Ring(d,2);P={};st={'slices':0,'failed':0,'gains':0,'qrank':0,'seconds':0.0}
    for row in quadratics(fs,d,R):add(P,row)
    st['qrank']=len(P)
    if not close_linear(P,R,[h for h in P if h<=d]):return None,st
    if affine(P,d):return {h-1:(v>>1,v&1) for h,v in P.items() if h<=d},st
    forms=list(dict.fromkeys([1<<j for j in range(d)]+([a for b,w in fs for a in b] if mode=='forms' else [])))
    if mode=='forms':
        from collections import Counter
        weight=Counter(a for b,w in fs for a in b)
        forms.sort(key=lambda a:(-weight[a],a.bit_count(),a))
    if limit:forms=forms[:limit]
    for a in forms:
        eq=[]
        for bit in (0,1):
            q=P.copy();h=add(q,(a<<1)|bit);st['slices']+=1
            if h==0 or not close_linear(q,R,[h] if h>0 else []):eq.append(None);st['failed']+=1
            else:eq.append(affine(q,d))
        if eq[0] is None and eq[1] is None:return None,st
        if eq[0] is None:rows=eq[1]
        elif eq[1] is None:rows=eq[0]
        else:rows=intersection(*eq)
        for row in rows:
            h=add(P,row)
            if h==0:return None,st
            if h>=0:st['gains']+=1
        if affine(P,d):break
    st['seconds']=perf_counter()-t
    return {h-1:(v>>1,v&1) for h,v in P.items() if h<=d},st

def descend_slice(fs,d,limit=0,mode='coordinates',rounds=100):
    info={'charts':[],'steps':[]}
    for _ in range(rounds):
        if not fs:break
        Q,s=slice_equations(fs,d,limit,mode);info['steps'].append(s)
        if Q is None:return None,0,info
        if not Q:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in Q.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    from random import Random
    R=Random(519247);n=0;t=perf_counter()
    for k in range(600):
        d=R.randrange(1,11);fs=[]
        for _ in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        e=sum(all(sig(b,x) in w for b,w in fs) for x in range(1<<d))
        for mode in ('coordinates','forms'):
            f,dd,info=descend_slice(fs,d,mode=mode);actual=0 if f is None else sum(all(sig(b,x) in w for b,w in f) for x in range(1<<dd))
            assert actual==e
            if actual:
                x=next(x for x in range(1<<dd) if all(sig(b,x) in w for b,w in f));y=restore(x,info);assert all(sig(b,y) in w for b,w in fs)
            n+=1
    print('slicing',n,'exhaustive transformed-count comparisons passed',round(perf_counter()-t,3),'seconds')
if __name__=='__main__':test()
