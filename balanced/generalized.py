"""Uncapped generalized balanced complement contraction; integer counts.
For large inputs resource use may be prohibitive. No uniqueness premise.
"""
from itertools import permutations, product
from functools import reduce
from random import Random

def templates(n):
    s=n*n;P=list(permutations(range(n)))
    return [sum(1<<((b*n+ps[b][t])*s+t*n+ps[n+t][b]) for b in range(n) for t in range(n)) for ps in product(P,repeat=2*n)]

def solve(n,clues,Ts=None):
    s=n*n;N=s*s;assert len(clues)==N and all(0<=d<=s for d in clues)
    allmask=(1<<N)-1;Ts=templates(n) if Ts is None else Ts
    fixed=[sum(1<<i for i,d in enumerate(clues) if d==j+1) for j in range(s)];given=reduce(int.__or__,fixed,0)
    ds=[[t for t in Ts if t&given==a] for a in fixed]
    while True:
        if any(not d for d in ds):return 0,None
        union=[reduce(int.__or__,d,0) for d in ds]
        new=[]
        for i,d in enumerate(ds):
            must=allmask^reduce(int.__or__,union[:i]+union[i+1:],0);new.append([t for t in d if t&must==must])
        if list(map(len,new))==list(map(len,ds)):break
        ds=new
    order=sorted(range(s),key=lambda i:len(ds[i]));I=order[::2];J=order[1::2]
    def half(order):
        states={0:(1,())};done=set()
        for i in order:
            done.add(i);must=allmask^reduce(int.__or__,(union[j] for j in range(s) if j not in done),0);nxt={}
            for u,(c,w) in states.items():
                for t in ds[i]:
                    if u&t:continue
                    v=u|t
                    if v&must!=must:continue
                    if v in nxt:
                        a,b=nxt[v];nxt[v]=(a+c,b)
                    else:nxt[v]=(c,w+((i,t),))
            states=nxt
        return states
    a=half(I);b=half(J);count=0;witness=None
    for u,(c,w) in a.items():
        d,z=b.get(allmask^u,(0,()))
        if d and witness is None:
            g=[0]*N
            for i,t in w+z:
                for c0 in range(N):
                    if t>>c0&1:g[c0]=i+1
            witness=g
        count+=c*d
    return count,witness

def tests():
    Ts=templates(2);S=[]
    for ts in product(Ts,repeat=4):
        if reduce(int.__or__,ts,0)!=65535:continue
        S.append(tuple(next(i+1 for i,t in enumerate(ts) if t>>c&1) for c in range(16)))
    assert len(S)==288
    rng=Random(189);assert solve(2,[0]*16,Ts)[0]==288
    for _ in range(1000):
        g=rng.choice(S);p=[x if rng.randrange(2) else 0 for x in g]
        if rng.randrange(3)==0:p[rng.randrange(16)]=rng.randrange(1,5)
        ref=[g for g in S if all(not x or x==y for x,y in zip(p,g))];c,w=solve(2,p,Ts);assert c==len(ref) and ((w is None and not ref) or tuple(w) in ref)
    print('1000 4x4 clue grids: exact counts and witnesses match 288-grid reference')
if __name__=='__main__':tests()
