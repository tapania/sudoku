from joint import *
from quadratic import *
from itertools import product
from random import Random
from pathlib import Path
from time import perf_counter
import csv,sys
sys.setrecursionlimit(20000);rng=Random(72)
def covers(b,rs):
    inc=[[r for r in rs if r[0]==i] for i in range(b)]
    def go(t,chosen):
        if t==b:yield tuple(chosen);return
        for r in inc[t]:
            if not any(any(r[k]==q[k] for k in range(4)) for q in chosen):yield from go(t+1,chosen+[r])
    return set(go(0,[]))
for j in range(800):
    b=rng.randrange(1,5);rs=[t for t in product(range(b),repeat=4) if rng.random()<rng.uniform(.04,.40)]
    ref=covers(b,rs)
    q,_=infer(b,rs,True,True,conditional=True);assert (set() if q is None else covers(b,q))==ref
    q,_,_=joint_closure(b,rs,True,True,conditional=True);assert (set() if q is None else covers(b,q))==ref
print('1600 full solution-set comparisons passed',flush=True)
res=[]
def run(corpus,n,g):
    b=g.count(0);r=candidates(n,g);assert r is not None
    out=[corpus,n,b,len(r)]
    for conditional in (False,True):
        t=perf_counter();q,rounds,info=joint_closure(b,r,True,True,affine=True,conditional=conditional);out.extend((*stats(b,q),perf_counter()-t,rounds,info.get('ctests',0),info.get('cedges',0),0,info.get('climit',0)))
    res.append(out)
for corpus in ('original','te3'):
    for line in Path(__import__('os').environ.get('SHTUKA_SAMPLE','../headtohead/sample'),corpus).read_text().splitlines():run(corpus,3,[int(x) if x.isdigit() else 0 for x in line])
    print('done',corpus,flush=True)
for n in (4,5):
    s=n*n
    for i in range(6):
        ds=list(range(1,s+1));rng.shuffle(ds);g=[ds[(r*n+r//n+c)%s] if rng.random()<.45 else 0 for r in range(s) for c in range(s)];run('gen'+str(s),n,g)
    print('done',n,flush=True)
cols=['corpus','n','blanks','candidates']+[f'{mode}_{v}' for mode in ('affine','cond') for v in ('blanks','candidates','s','rounds','tests','edges','unused','limit')]
with open('conditional.csv','w') as f:w=csv.writer(f);w.writerow(cols);w.writerows(res)
for corpus in sorted(set(r[0] for r in res)):
    rr=[r for r in res if r[0]==corpus];print(corpus,len(rr),{cols[i]:round(sum(r[i] for r in rr),4) for i in (4,5,6,12,13,14,16,17,18,19)},flush=True)
