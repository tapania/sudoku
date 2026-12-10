"""Exact cover after affine parity elimination is an affine-quadratic system.
Bounded quadratic linearization: derive every affine equation in the span
of the current pair-conflict polynomials, quotient, then iterate.
Resource guards only skip deduction, never claim a contradiction.
"""
from itertools import combinations

def basis_add(piv,x):
    while x:
        h=x.bit_length()-1
        if h in piv:x^=piv[h]
        else:piv[h]=x;return True
    return False

def linear_forms(d,eqs):
    piv={}
    for x in eqs:
        while x>>1:
            h=x.bit_length()-1
            if h in piv:x^=piv[h]
            else:piv[h]=x;break
        else:
            if x:return None
    pm=sum(1<<h for h in piv);f=[]
    for i in range(d):
        h=i+1;x=1<<h
        if h in piv:
            x=piv[h]^x
            while x&pm:
                k=(x&pm).bit_length()-1;x^=(1<<k)^f[k-1]
        f.append(x)
    return f,len(piv)

def bits(x):
    while x:
        a=x&-x;yield a.bit_length()-1;x^=a

def compact(forms):
    used=0
    for f in forms:used|=f
    ids={j:i+1 for i,j in enumerate(bits(used&~1))}
    return [(f&1)|sum(1<<ids[j] for j in bits(f&~1)) for f in forms],len(ids)

def mul(a,b,d):
    # Low d+1 bits: affine terms. Higher: square-free quadratic monomials.
    x=0
    for i in bits(a):
        for j in bits(b):
            if i==0 or j==0 or i==j:x^=1<<max(i,j)
            else:
                u,v=sorted((i,j));x^=1<<(d+1+(v-1)*(v-2)//2+u-1)
    return x

def substitute(f,ff):
    v=f&1
    for j in bits(f&~1):v^=ff[j-1]
    return v

def close_quadratic(forms,groups,m,cap=512,workcap=4000000):
    """forms includes projected indicators; first m are actual row literals.
    Exact-one parity was already imposed by caller. Returns updated forms,
    or None for UNSAT, plus counters. No heuristic rejection on a limit.
    """
    forms,d=compact(forms);initial=d;rounds=0;work=0;rank=0;hitlimit=False
    def info():return {'qinitial':initial,'qfinal':d,'qrounds':rounds,'qrank':rank,'qlimit':int(hitlimit)}
    if d>cap:hitlimit=True;return forms,info()
    while True:
        piv={};low=(1<<(d+1))-1;eq=[];rounds+=1
        seen=set()
        for g in groups:
            for i,j in combinations(g,2):
                a,b=forms[i],forms[j]
                if not a or not b:continue
                if a>b:a,b=b,a
                if (a,b) in seen:continue
                seen.add((a,b));work+=a.bit_count()*b.bit_count()
                if work>workcap:hitlimit=True;return forms,info()
                x=mul(a,b,d)
                while x&~low:
                    h=x.bit_length()-1
                    if h in piv:x^=piv[h]
                    else:piv[h]=x;break
                else:
                    if x==1:return None,info()
                    if x:eq.append(x)
        lin=linear_forms(d,eq)
        if lin is None:return None,info()
        ff,r=lin;rank+=r
        if not r:return forms,info()
        forms,d=compact([substitute(f,ff) for f in forms])
