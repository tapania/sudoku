"""Conditional affine capacities: when a projected literal is selected, all
competitors in its exact-one groups vanish. This supplies additional linear
constraints; Gaussian consistency and forced forms yield sound implications."""
def conditional_edges(forms,groups,members,edge,maxforms=500,workcap=20000000):
    unique={}
    for i,f in enumerate(forms):
        if f>1:unique.setdefault(f,2*i);unique.setdefault(f^1,2*i+1)
    if len(unique)>maxforms:return {'ctests':0,'cedges':0,'climit':1}
    cond={f:{f^1} for f in unique}
    for g in groups:
        fs=[forms[j] for j in g]
        # Distinct observables may have the same form; do not deduplicate
        # before creating the competing equations.
        for j,f in enumerate(fs):
            if f in cond:cond[f].update(fs[:j]);cond[f].update(fs[j+1:])
    for j,rr in enumerate(members):
        f=forms[j]^1
        if f in cond:cond[f].update(forms[i] for i in rr)
    tests=edges=work=0
    for f,eqs in cond.items():
        piv={};bad=False;tests+=1
        for x in eqs:
            while x>>1:
                h=x.bit_length()-1
                if h in piv:x^=piv[h]
                else:piv[h]=x;break
            else:
                if x:bad=True;break
        a=unique[f]
        if bad:edge(a,a^1);edges+=1;continue
        pm=sum(1<<h for h in piv)
        for g,b in unique.items():
            x=g
            while x&pm:
                h=(x&pm).bit_length()-1;x^=piv[h];work+=1
            work+=1
            if x==0:edge(a,b^1);edges+=1
            elif x==1:edge(a,b);edges+=1
            if work>workcap:return {'ctests':tests,'cedges':edges,'climit':1}
    return {'ctests':tests,'cedges':edges,'climit':0}
