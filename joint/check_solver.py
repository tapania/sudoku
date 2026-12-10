from affine_solver import *
from joint import candidates,joint_closure,closure,ALL,stats
from itertools import product
from random import Random
from pathlib import Path
from time import perf_counter
import csv,sys
sys.setrecursionlimit(20000);rng=Random(72)
def covers(b,rs):
    inc=[[i for i,r in enumerate(rs) if r[0]==j] for j in range(b)]
    def go(t,chosen):
        if t==b:yield tuple(sorted(chosen));return
        for i in inc[t]:
            if not any(any(rs[i][k]==rs[j][k] for k in range(4)) for j in chosen):yield from go(t+1,chosen+[i])
    return set(go(0,[]))
for j in range(1500):
    b=rng.randrange(1,5);rs=[t for t in product(range(b),repeat=4) if rng.random()<rng.uniform(.04,.40)]
    ref=covers(b,rs)
    for grouped in (False,True):
        c,w,info=solve(b,rs,None,len(ref)+1,grouped);assert c==len(ref) and set(w)==ref and len(w)==len(ref),(b,rs,ref,c,w,info)
        c,w,info=solve(b,rs,2,2,grouped);assert c==min(2,len(ref)) and len(w)==c and len(set(w))==c and set(w)<=ref
print('6000 exact/capped solution-count and witness-set comparisons passed',flush=True)
if '--bench' not in sys.argv:quit()
res=[]
for corpus in ('original','te3'):
    for idx,line in enumerate(Path(__import__('os').environ.get('SHTUKA_SAMPLE','../headtohead/sample'),corpus).read_text().splitlines()):
        g=[int(x) if x.isdigit() else 0 for x in line];b=g.count(0);r=candidates(3,g);assert r is not None
        t=perf_counter();r=closure(b,r,ALL);prep=perf_counter()-t;assert r is not None
        vals=[corpus,idx,b,len(r),prep];
        for grouped in (False,True):
            t=perf_counter()
            try:
                c,w,info=solve(b,r,2,2,grouped,nodecap=3000);assert c==1 and len(w)==1 and len(w[0])==b
                assert all(len({r[i][k] for i in w[0]})==b for k in range(4));vals.extend((c,perf_counter()-t,info['initial'],info['nodes'],info['pairbranches'],info['groupbranches']))
            except Limit:vals.extend((-1,perf_counter()-t,0,3000,0,0))
        res.append(vals)
    print('done',corpus,flush=True)
cols=['corpus','index','blanks','candidates','prep_s']+[f'{mode}_{v}' for mode in ('pair','group') for v in ('count','s','dim','nodes','pairbranches','groupbranches')]
with open('solver.csv','w') as f:w=csv.writer(f);w.writerow(cols);w.writerows(res)
for corpus in ('original','te3'):
    rr=[r for r in res if r[0]==corpus];print(corpus,len(rr),{cols[i]:round(sum(r[i] for r in rr),4) for i in range(4,len(cols))},flush=True)
