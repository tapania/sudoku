"""Exact ternary quadratic phase sum in Z[omega], omega^2+omega+1=0.
Demonstrates alternate finite-field lift; no Boolean-SAT encoding speed claim.
"""
from random import Random
from itertools import product,combinations_with_replacement
from time import perf_counter

def add(p,m,c):
    p[m]=(p.get(m,0)+c)%3
    if not p[m]:del p[m]

def mul(p,q):
    r={}
    for a,c in p.items():
        for b,d in q.items():add(r,tuple(sorted(a+b)),c*d)
    return r

def emul(x,y):
    a,b=x;c,d=y;return a*c-b*d,a*d+b*c-b*d

def sub(q,i,l):
    r={}
    for m,c in q.items():
        n=m.count(i);a=tuple(j for j in m if j!=i)
        z={():1}
        for _ in range(n):z=mul(z,l)
        for b,v in z.items():add(r,tuple(sorted(a+b)),c*v)
    return r

def gauss3(q,d):
    q={m:c%3 for m,c in q.items() if c%3};scale=(1,0);live=set(range(d))
    while live:
        i=min(live);live.remove(i);a=q.get((i,i),0);l={};r={}
        for m,c in q.items():
            if m==(i,i):continue
            if i in m:add(l,tuple(j for j in m if j!=i),c)
            else:r[m]=c
        if a:
            # Complete the square: -l^2/(4a) = -a*l^2 over F3.
            for m,c in mul(l,l).items():add(r,m,-a*c)
            scale=emul(scale,(1,2) if a==1 else (-1,-2));q=r
        else:
            j=next((m[0] for m in l if m),None)
            if j is None:
                if l.get((),0):return (0,0)
                q=r;scale=emul(scale,(3,0))
            else:
                live.remove(j);v=l.pop((j,));q=sub(r,j,{m:-v*c%3 for m,c in l.items()});scale=emul(scale,(3,0))
    assert all(not m for m in q);return emul(scale,[(1,0),(0,1),(-1,-1)][q.get((),0)])

def test():
    R=Random(519270);t=perf_counter()
    for k in range(600):
        d=R.randrange(1,8);ms=[()]+[(i,) for i in range(d)]+list(combinations_with_replacement(range(d),2));q={m:R.randrange(3) for m in ms if R.randrange(3)==0}
        c=[0,0,0]
        for w in product(range(3),repeat=d):
            x=0
            for m,a in q.items():
                b=a
                for i in m:b*=w[i]
                x+=b
            c[x%3]+=1
        assert gauss3(q,d)==(c[0]-c[2],c[1]-c[2]),(q,d,c,gauss3(q,d))
    print('ternary Gauss: 600 exact cyclotomic differential comparisons',round(perf_counter()-t,3),'seconds')
if __name__=='__main__':test()
