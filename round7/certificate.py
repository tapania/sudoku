"""Independent exact product-cover certificate checker. Does not import solver.
Certifies equality of original and rectangle-generated quadratic row spaces,
then computes union count and validates a witness. JSON is explicit input.
"""
import json,sys
from time import perf_counter

def polynomial(a,b,d):
    z=0
    for i in range(d+1):
        if not (a>>i)&1:continue
        for j in range(d+1):
            if not (b>>j)&1:continue
            x,y=sorted((i,j))
            if x==0 or x==y:k=y
            else:k=d+1+(x-1)*(2*d-x)//2+(y-x-1)
            z^=1<<k
    return z

def span(rows):
    p={}
    for r in rows:
        while r:
            h=r.bit_length()-1
            if h in p:r^=p[h]
            else:p[h]=r;break
    return p

def affine_zero(rows,d):
    p=span(rows)
    if 0 in p:return 0,None
    x=0
    for h,v in sorted(p.items()):
        b=((v>>1)&x).bit_count()%2^(v&1);x|=b<<(h-1)
    assert all(not (((v>>1)&x).bit_count()%2^(v&1)) for v in rows)
    return 1<<(d-len(p)),x

def check(obj):
    d=obj['d'];E=obj['equations'];A=obj['A'];B=obj['B'];assert all(0<=x<1<<(d+1) for a,b in E for x in (a,b));assert all(0<=x<1<<(d+1) for x in A+B)
    X=[polynomial(a,b,d) for a,b in E];Y=[polynomial(a,b,d) for a in A for b in B]
    r=len(span(X));s=len(span(Y));assert len(span(X+Y))==r==s
    a,x=affine_zero(A,d);b,y=affine_zero(B,d);c,_=affine_zero(A+B,d);N=a+b-c;w=x if x is not None else y
    if N:
        assert w is not None
        def f(v):return (((v>>1)&w).bit_count()^(v&1))&1
        assert all(not(f(a) and f(b)) for a,b in E)
    else:assert w is None
    return r,N,w
if __name__=='__main__':
    t=perf_counter();o=json.load(open(sys.argv[1]));r,n,w=check(o);print('independent certificate rank',r,'count',n,'witness',w,'seconds',round(perf_counter()-t,6))
