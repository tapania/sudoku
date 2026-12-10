"""Exact affine hull of a cluster without materializing its satisfying table.
Tree separator keys + syndrome state, affine-hull semiring. Work cap -> UNKNOWN.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'round4'))
from cycle import setup, hull, insert, reduce, sig, xor, basis, hull_union, hull_sum, count, witness
from descent import nullspace, affine_step

class Limit(Exception):pass

def implicit_hull(fs,d,cap=8,workcap=1000000):
    s=setup(fs,d)
    if not s['q']:return ([],0,{}),{'rho':0,'work':0,'kappa':0}
    a=hull(s)
    if a is None:return None,{'rho':0,'work':0,'kappa':s['kappa']}
    anchor,p=a;r=len(p);info={'rho':r,'work':0,'kappa':s['kappa']}
    if reduce(p,anchor) is None:return None,info
    if r>cap:raise Limit()
    piv=sorted(p);defects=[[sig([1<<j for j in piv],x) for x in l] for l in s['local']]
    # Choose independent ambient forms with one owner each. Each local label contributes
    # its owned evaluation bits; their XOR is an injective global coordinate chart.
    P={};bs=[];local=[]
    for b,ws in zip(s['bs'],s['ws']):
        own=[]
        for j,x in enumerate(b):
            if insert(P,x)[0]:own.append((j,len(bs)));bs.append(x)
        local.append([sum(((w>>j)&1)<<i for j,i in own) for w in ws])
    out=[None]*s['q'];keys=s['keys']
    # Tables: separator signature -> defect syndrome -> affine hull of owned evaluations.
    # Each child has disjoint owned bits. Affine hull commutes with union and Minkowski sum.
    for i in reversed(s['order']):
        tab={}
        for j,w in enumerate(s['ws'][i]):
            a={defects[i][j]:(local[i][j],{})}
            for c in s['children'][i]:
                b=out[c].get(keys[c][0][j],{});z={}
                info['work']+=len(a)*len(b)
                if info['work']>workcap:raise Limit()
                for x,h in a.items():
                    for y,k in b.items():
                        t=hull_sum((h[0],dict(h[1])),k)
                        z[x^y]=hull_union(z.get(x^y),t)
                a=z
                if not a:break
            key=keys[i][1][j] if i else 0;t=tab.setdefault(key,{})
            for v,h in a.items():t[v]=hull_union(t.get(v),h)
        out[i]=tab
    ans=out[0].get(0,{}).get(0)
    return (bs,*ans) if ans is not None else None,info

def equations(ans):
    bs,a,p=ans
    for z in nullspace([v for v,t in p.values()],len(bs)):
        yield xor(bs[j] for j in range(len(bs)) if z>>j&1),(a&z).bit_count()&1

def test():
    from random import Random
    from time import perf_counter
    R=Random(519237);gain=0;bad=0;mx=0;t=perf_counter()
    for k in range(1200):
        d=R.randrange(1,10);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)]
        ans,st=implicit_hull(fs,d,cap=100);mx=max(mx,st['work'])
        assert (ans is None)==(not ref)
        if ans is None:bad+=1;continue
        bs,a,p=ans;ws=[sig(bs,x) for x in ref];q=basis(x^ws[0] for x in ws)
        assert len(q)==len(p) and reduce(p,a^ws[0]) is not None and all(reduce(p,x^a) is not None for x in ws)
        eq=list(equations(ans));assert all(all((v&x).bit_count()%2==b for v,b in eq) for x in ref)
        gain+=bool(eq)
    print('implicit exact hull:',1200,'comparisons,',bad,'UNSAT,',gain,'nontrivial affine hulls, max pair work',mx,'seconds',round(perf_counter()-t,3))
if __name__=='__main__':test()
