"""Exact affine conflict solver for arbitrary four-partite exact cover.
No external SAT backend. Complexity in parity nullity, not number of cells.
Counts can be exact (K=None) or capped; witness memory independent of count.
"""
from itertools import combinations
from collections import Counter
from joint import affine_forms,system
from quadratic import compact,linear_forms,substitute

class Limit(Exception):pass

def restrict(forms,eqs):
    if not eqs:return forms
    piv={}
    for x in eqs:
        while x>>1:
            h=x.bit_length()-1
            if h in piv:x^=piv[h]
            else:piv[h]=x;break
        else:
            if x:return None
    pm=sum(1<<h for h in piv);out=[]
    # Row reduction in sparse original coordinates: no re-indexing,
    # and no rebuilding the complete affine map after each branch.
    for f in forms:
        while f&pm:
            h=(f&pm).bit_length()-1;f^=piv[h]
        out.append(f)
    return out

def solve(b,rows,K=2,wcap=2,grouped=True,nodecap=100000):
    _,groups,_=system(b,rows,False);m=len(rows)
    af=affine_forms(m,groups,[(i,) for i in range(m)])
    info={'nodes':0,'linear':0,'pairbranches':0,'groupbranches':0,'initial':0,'max_depth':0}
    if af is None:return 0,[],info
    forms,d=compact(af[0]);info['initial']=d
    pairs=tuple(sorted({(min(i,j),max(i,j)) for g in groups for i,j in combinations(g,2)}))
    def visit(f,pairs,cap,want,depth):
        info['nodes']+=1;info['max_depth']=max(info['max_depth'],depth)
        if nodecap is not None and info['nodes']>nodecap:raise Limit('affine conflict node cap')
        while True:
            eqs=set();active=[]
            for i,j in pairs:
                a,c=f[i],f[j]
                if not a or not c or (a^c)==1:continue
                if a==c:eqs.add(a)
                elif a==1:eqs.add(c)
                elif c==1:eqs.add(a)
                else:active.append((i,j))
            if not eqs:break
            f=restrict(f,eqs);info['linear']+=1
            if f is None:return 0,[]
            pairs=active
        pairs=active
        if not pairs:
            from quadratic import bits
            mask=0
            for v in f:mask|=v&~1
            free=list(bits(mask));d=len(free);n=1<<d;cnt=n if cap is None else min(n,cap)
            words=[1|sum(1<<j for k,j in enumerate(free) if z>>k&1) for z in range(min(cnt,want))]
            return cnt,[tuple(i for i,v in enumerate(f) if (v&z).bit_count()%2) for z in words]
        # Every residual pair has distinct nonzero linear parts, so a=0 or
        # a=1,b=0 lowers the dimension by one or two, respectively.
        freq=Counter(i for p in pairs for i in p)
        i,j=max(pairs,key=lambda p:(max(freq[p[0]],freq[p[1]]),min(freq[p[0]],freq[p[1]])))
        if freq[j]>freq[i]:i,j=j,i
        branches=[(f[i],),(f[i]^1,f[j])];best=(1+5**.5)/2;kind='pairbranches'
        if grouped:
            # Exact-one group of k viable choices, each pins all its forms.
            # If their linear rank is r, its branching number is k^(1/r).
            # Only replace the pair rule when that number is smaller.
            for g in groups:
                gg=[q for q in g if f[q]]
                if len(gg)<3 or any(f[q]==1 for q in gg):continue
                piv={}
                for q in gg:
                    x=f[q]>>1
                    while x:
                        h=x.bit_length()-1
                        if h in piv:x^=piv[h]
                        else:piv[h]=x;break
                r=len(piv)
                if not r:continue
                # exact integer comparison k / phi^r is not needed for
                # correctness: any chosen branches are exact. Bound via
                # conservative 1.618 < phi, avoid numerical borderline.
                if len(gg)*1000**r<1618**r and len(gg)**(1/r)<best:
                    best=len(gg)**(1/r);kind='groupbranches'
                    branches=[tuple(f[q]^(q==a) for q in gg) for a in gg]
        info[kind]+=1;count=0;w=[]
        for eqs in branches:
            ff=restrict(f,eqs)
            if ff is None:continue
            c,ww=visit(ff,pairs,None if cap is None else cap-count,max(0,want-len(w)),depth+1)
            count+=c;w.extend(ww)
            if cap is not None and count>=cap:break
        return count,w
    count,w=visit(forms,pairs,K,wcap,0)
    return count,w,info
