from joint import *
from itertools import product
from random import Random
from pathlib import Path
from time import perf_counter
import csv,sys
sys.setrecursionlimit(20000)
rng=Random(76)
def covers(b,rs):
    inc=[[r for r in rs if r[0]==i] for i in range(b)]
    def go(t,chosen):
        if t==b:yield tuple(chosen);return
        for r in inc[t]:
            if not any(any(r[k]==q[k] for k in range(4)) for q in chosen):yield from go(t+1,chosen+[r])
    return set(go(0,[]))
for j in range(600):
    b=rng.randrange(1,5);rs=[t for t in product(range(b),repeat=4) if rng.random()<rng.uniform(.04,.40)]
    ref=covers(b,rs)
    for bundles in (False,True):
        q,_=infer(b,rs,bundles,True,affine=True);assert (set() if q is None else covers(b,q))==ref
        q,_,_=joint_closure(b,rs,bundles,True,affine=True);assert (set() if q is None else covers(b,q))==ref
print('2400 affine/joint full solution-set comparisons passed',flush=True)
# Check the affine parameterization against every assignment on random tiny systems.
for j in range(300):
    m=rng.randrange(1,11);gs=[[i for i in range(m) if rng.random()<.35] for _ in range(rng.randrange(1,8))];mem=[(i,) for i in range(m)]
    af=affine_forms(m,gs,mem)
    ref={x for x in range(1<<m) if all(sum(x>>i&1 for i in g)%2==1 for g in gs)}
    if af is None:assert not ref;continue
    forms,r=af;free=[i for i,f in enumerate(forms) if f==1<<(i+1)]
    out=set()
    for x in range(1<<len(free)):
        z=1|sum((1<<(i+1)) for k,i in enumerate(free) if x>>k&1)
        out.add(sum(1<<i for i,f in enumerate(forms) if (f&z).bit_count()%2))
    assert out==ref and len(out)==1<<(m-r)
print('300 exact affine parametrization checks',flush=True)
res=[]
def run(corpus,n,g):
    b=g.count(0);r=candidates(n,g);assert r is not None
    out=[corpus,n,b,len(r)]
    for affine in (False,True):
        t=perf_counter();q,rounds,info=joint_closure(b,r,True,True,affine=affine);out.extend((*stats(b,q),perf_counter()-t,rounds,info.get('arank',0),info.get('alinks',0)))
    res.append(out)
for corpus in ('original','te3'):
    for line in Path(__import__('os').environ.get('SHTUKA_SAMPLE','../headtohead/sample'),corpus).read_text().splitlines():run(corpus,3,[int(x) if x.isdigit() else 0 for x in line])
for n in (4,5):
    s=n*n
    for i in range(8):
        ds=list(range(1,s+1));rng.shuffle(ds);g=[ds[(r*n+r//n+c)%s] if rng.random()<.45 else 0 for r in range(s) for c in range(s)];run('gen'+str(s),n,g)
    print('done',n,flush=True)
cols=['corpus','n','blanks','candidates']+[f'{mode}_{v}' for mode in ('joint','affine') for v in ('blanks','candidates','s','rounds','rank','links')]
with open('affine.csv','w') as f:w=csv.writer(f);w.writerow(cols);w.writerows(res)
for corpus in sorted(set(r[0] for r in res)):
    rr=[r for r in res if r[0]==corpus];print(corpus,len(rr),{cols[i]:round(sum(r[i] for r in rr),4) for i in (4,5,6,10,11,12,14,15)},flush=True)
