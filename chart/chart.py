"""Affine exact-one charts. Packed Python ints provide reference mask evaluator."""
import sys
from pathlib import Path
root=Path(__file__).resolve().parent.parent
parent=root/'joint' if (root/'joint').is_dir() else root/'shtuka_joint'
sys.path.insert(0,str(parent))
from joint import affine_forms,system
from quadratic import compact
from affine_solver import restrict
from itertools import product
from math import prod
from collections import defaultdict

class Limit(Exception):pass

def insert(p,x,coef=0):
    while x:
        h=x.bit_length()-1
        if h in p:
            y,c=p[h];x^=y;coef^=c
        else:p[h]=(x,coef);return True,coef
    return False,coef

def reduce(p,x):
    c=0
    while x:
        h=x.bit_length()-1
        if h not in p:return None
        y,a=p[h];x^=y;c^=a
    return c

def basis_chart(forms,groups):
    # Greedy independent group subspaces. Only full rank gain blocks used;
    # overlapping groups remain as constraints checked by mask contraction.
    forms,d=compact(forms);p={};bs=[];blocks=[];chosen=[]
    for i,g in sorted(enumerate(groups),key=lambda q:-len(q[1])):
        local={};ids=[]
        for j in g:
            f=forms[j]>>1
            if insert(local,f)[0]:ids.append(j)
        r=len(ids)
        if r<2:continue
        pp=p.copy()
        for a,j in enumerate(ids):
            if not insert(pp,forms[j]>>1,1<<(len(bs)+a))[0]:break
        else:
            # evaluate all one-hot target vectors against affine relations.
            qq={}
            for a,j in enumerate(ids):assert insert(qq,forms[j]>>1,1<<a)[0]
            allowed=[]
            for a in range(len(g)):
                z=sum((int(j==g[a])^(forms[j]&1))<<i for i,j in enumerate(ids))
                if all(((reduce(qq,forms[j]>>1)&z).bit_count()%2)^(forms[j]&1)==int(j==g[a]) for j in g):allowed.append(z<<len(bs))
            if not allowed:return None
            assert len(set(allowed))==len(allowed)
            if len(allowed)>=1<<r:continue
            p=pp;bs.extend(forms[j]>>1 for j in ids);blocks.append(tuple(allowed));chosen.append(i)
    for i in range(d):
        if insert(p,1<<i,1<<len(bs))[0]:blocks.append((0,1<<len(bs)));bs.append(1<<i)
    assert len(bs)==d
    ff=[(reduce(p,f>>1)<<1)|(f&1) for f in forms]
    return ff,blocks,chosen,d

def support_close(forms,groups):
    """Every group must be one-hot. Intersect affine image with unit vectors,
    then impose their affine hull: unsupported labels zero. Iterate."""
    rounds=0;deleted=0
    while True:
        eq=[]
        for g in groups:
            # relations among forms in group, including constants
            p={};bad=0;constraints=[]
            for a,j in enumerate(g):
                new,c=insert(p,forms[j]>>1,1<<a)
                if not new:
                    const=0
                    for t in range(len(g)):
                        if c>>t&1:const^=forms[g[t]]&1
                    constraints.append((c,const))
            for a,j in enumerate(g):
                if forms[j] and any((c>>a&1)!=v for c,v in constraints):eq.append(forms[j])
            # zero labels already ruled out by relation for constant zero.
            if not any(all((c>>a&1)==v for c,v in constraints) for a in range(len(g))):return None,rounds,deleted
        if not eq:return forms,rounds,deleted
        deleted+=len(set(eq));rounds+=1
        forms=restrict(forms,eq)
        if forms is None:return None,rounds,deleted

def decompose(forms,groups):
    """Coordinate-invariant direct-sum block discovery using a basis drawn
    from the group forms. Every group lives wholly in one dual component."""
    forms,d=compact(forms);p={};n=0
    for f in forms:
        if insert(p,f>>1,1<<n)[0]:n+=1
    assert n==d
    ff=[(reduce(p,f>>1)<<1)|(f&1) for f in forms]
    parent=list(range(d))
    def root(x):
        while x!=parent[x]:parent[x]=parent[parent[x]];x=parent[x]
        return x
    def union(a,b):parent[root(b)]=root(a)
    group_masks=[]
    for g in groups:
        u=0
        for j in g:u|=ff[j]>>1
        if u:
            first=(u&-u).bit_length()-1
            for i in range(d):
                if u>>i&1:union(first,i)
        group_masks.append(u)
    comps=defaultdict(list);constant=[]
    for i,u in enumerate(group_masks):
        if u:comps[root((u&-u).bit_length()-1)].append(groups[i])
        else:constant.append(groups[i])
    return ff,list(comps.values()),constant

def words(blocks):
    for vs in product(*blocks):yield sum(vs)

def scan(forms,groups,K=2,wcap=2,cap=1000000,batch=256):
    ch=basis_chart(forms,groups)
    info={'states':0,'work':0,'low':0,'high':0,'groups':0,'d':0,'checks':0}
    if ch is None:return 0,[],info
    ff,blocks,chosen,d=ch;info['d']=d;info['groups']=len(chosen);info['states']=prod(map(len,blocks))
    if info['states']>cap:raise Limit(info)
    # Group masks indexed by high parity signature. Include all groups;
    # selected groups already satisfied and can safely be skipped.
    lows=[];highs=[];n=1
    for block in blocks:
        if n*len(block)<=batch:lows.append(block);n*=len(block)
        else:highs.append(block)
    low=list(words(lows));info['low']=len(low);info['high']=prod(map(len,highs))
    checks=[]
    for i,g in enumerate(groups):
        if i in chosen:continue
        masks=defaultdict(int)
        for k,z in enumerate(low):
            sig=sum((((ff[j]>>1)&z).bit_count()%2)<<(t) for t,j in enumerate(g))
            for t in range(len(g)):masks[sig^(1<<t)]|=1<<k
        # Put constants in high signature.
        checks.append((tuple(ff[j] for j in g),dict(masks)))
    # Cheap discriminating constraints first; density in the low signatures
    # is only a heuristic, not necessary for correctness.
    checks.sort(key=lambda x: sum(v.bit_count() for v in x[1].values())/(1<<len(x[0])))
    count=0;out=[]
    for h in words(highs):
        mask=(1<<len(low))-1;info['work']+=1
        for fs,ms in checks:
            info['checks']+=1
            sig=sum((((f&((h<<1)|1)).bit_count()%2)<<j) for j,f in enumerate(fs))
            mask &= ms.get(sig,0)
            if not mask:break
        c=mask.bit_count();count+=c
        while mask and len(out)<wcap:
            bit=mask&-mask;mask^=bit;z=low[bit.bit_length()-1]|h
            out.append(tuple(i for i,f in enumerate(ff) if (f&((z<<1)|1)).bit_count()%2))
        if K is not None and count>=K:return K,out[:min(K,wcap)],info
    return count,out,info

def solve(b,rows,K=2,wcap=2,cap=1000000,backend=scan):
    _,groups,_=system(b,rows,False);af=affine_forms(len(rows),groups,[(i,) for i in range(len(rows))]);
    if af is None:return 0,[],{}
    forms,r,dels=support_close(af[0],groups)
    if forms is None:return 0,[],{'rounds':r,'deleted':dels}
    ff,components,constant=decompose(forms,groups)
    # each variable placement belongs to exactly one nonconstant component,
    # or is constant. Map each component's variables and original row IDs.
    if any(sum(ff[j]&1 for j in g)!=1 for g in constant):return 0,[],{}
    total=1;w=[tuple(i for i,f in enumerate(ff) if f==1)];infos=[]
    for gs in components:
        ids=sorted({i for g in gs for i in g if ff[i]>1});idx={j:i for i,j in enumerate(ids)}
        gg=[tuple(idx[j] for j in g if j in idx) for g in gs];gg=list(dict.fromkeys(gg))
        c,ww,info=backend([ff[i] for i in ids],gg,K,wcap,cap);infos.append(info)
        if not c:return 0,[],{'components':infos,'rounds':r,'deleted':dels}
        total=total*c if K is None else min(K,total*c)
        w=[tuple(sorted(a+tuple(ids[j] for j in b))) for a,b in product(w,ww)][:wcap]
    return total,w,{'components':infos,'rounds':r,'deleted':dels}

def scan_pruned(forms,groups,K=2,wcap=2,cap=1000000,batch=256):
    ch=basis_chart(forms,groups)
    info={'states':0,'work':0,'low':0,'high':0,'groups':0,'d':0,'checks':0,'leaves':0,'mask_tables':0}
    if ch is None:return 0,[],info
    ff,blocks,chosen,d=ch;info['d']=d;info['groups']=len(chosen);info['states']=prod(map(len,blocks))
    lows=[];highs=[];n=1
    for block in blocks:
        if n*len(block)<=batch:lows.append(block);n*=len(block)
        else:highs.append(block)
    low=list(words(lows));info['low']=len(low);info['high']=prod(map(len,highs))
    gs=[tuple(ff[j] for j in g) for i,g in enumerate(groups) if i not in chosen]
    def sig(g,z):return sum(((f&z).bit_count()%2)<<j for j,f in enumerate(g))
    # Greedy high ordering: finish constraints with few remaining touched blocks.
    deps=[]
    for block in highs:
        u=0
        for v in block:u|=v^block[0]
        deps.append({i for i,g in enumerate(gs) if any((f>>1)&u for f in g)})
    remain=[sum(i in a for a in deps) for i in range(len(gs))];order=[];left=set(range(len(highs)))
    while left:
        j=max(left,key=lambda j:(sum(1/remain[i]**2 for i in deps[j])/max(1,len(highs[j])), -j))
        left.remove(j);order.append(j)
        for i in deps[j]:remain[i]-=1
    highs=[highs[i] for i in order];q=len(highs)
    tables=[[] for _ in highs];initial=(1<<len(low))-1;rootkeys=[]
    for gi,g in enumerate(gs):
        if len(g)>16:raise Limit(info) # explicit table space cap
        # Include first choice of each block in constant offset by XORing
        # its contribution, then transition on deviations from that choice.
        base=sig(g,1)
        for bl in highs:base^=sig(g,bl[0]<<1)
        rootkeys.append(base)
        m=[0]*(1<<len(g))
        for k,z in enumerate(low):
            v=sig(g,z<<1)
            for i in range(len(g)):m[v^(1<<i)]|=1<<k
        for t in range(q-1,-1,-1):
            tr=tuple(sig(g,(z^highs[t][0])<<1) for z in highs[t]);opts=set(tr)
            if opts=={0}:continue
            # At transition t the table m describes exact local suffix support.
            tables[t].append((gi,tr,m));info['mask_tables']+=len(m)
            m=[__import__('functools').reduce(int.__or__,(m[x^a] for a in opts),0) for x in range(len(m))]
        initial &= m[base]
        if not initial:return 0,[],info
    # Constraints with more zero table entries tend to kill masks early.
    for a in tables:a.sort(key=lambda t:sum(m.bit_count() for m in t[2])/len(t[2]))
    count=0;out=[];key=rootkeys.copy()
    def visit(t,z,mask):
        nonlocal count
        info['work']+=1
        if info['work']>cap:raise Limit(info)
        if t==q:
            info['leaves']+=1;count+=mask.bit_count()
            while mask and len(out)<wcap:
                bit=mask&-mask;mask^=bit;w=low[bit.bit_length()-1]|z
                out.append(tuple(i for i,f in enumerate(ff) if (f&((w<<1)|1)).bit_count()%2))
            return
        for j,h in enumerate(highs[t]):
            y=mask;info['checks']+=1
            for i,tr,m in tables[t]:
                y&=m[key[i]^tr[j]]
                if not y:break
            if not y:continue
            for i,tr,m in tables[t]:key[i]^=tr[j]
            visit(t+1,z|h,y)
            for i,tr,m in tables[t]:key[i]^=tr[j]
            if K is not None and count>=K:return
    visit(0,0,initial)
    return count if K is None else min(K,count),out if K is None else out[:K],info
