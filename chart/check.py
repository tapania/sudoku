import chart,shared
from itertools import product
from random import Random
from time import perf_counter
from separator import separator_count
r=Random(72)
def covers(b,rs):
 inc=[[i for i,v in enumerate(rs) if v[0]==j] for j in range(b)]
 def go(t,chosen):
  if t==b:yield tuple(sorted(chosen));return
  for i in inc[t]:
   if not any(any(rs[i][k]==rs[j][k] for k in range(4)) for j in chosen):yield from go(t+1,chosen+[i])
 return set(go(0,[]))
for j in range(1500):
 b=r.randrange(1,5);rs=[t for t in product(range(b),repeat=4) if r.random()<(.18 if b<4 else .06)];ref=covers(b,rs)
 for fun in (lambda *a:chart.solve(*a,backend=chart.scan),lambda *a:chart.solve(*a,backend=chart.scan_pruned),shared.solve):
  c,w,_=fun(b,rs,None,len(ref)+1);assert c==len(ref) and set(w)==ref and len(w)==c
  c,w,_=fun(b,rs,2,2);assert c==min(2,len(ref)) and len(w)==len(set(w))==c and set(w)<=ref
print('9000 exact and capped count/witness checks passed',flush=True)
# Direct sum hidden in dense coordinate changes. 128 independent ternary groups.
for h in (8,32,128):
 d=2*h;vv=[(1<<i)|r.getrandbits(i) for i in range(d)];forms=[];gs=[]
 for i in range(h):
  a,b=vv[2*i:2*i+2];gs.append(tuple(range(len(forms),len(forms)+3)));forms.extend((a<<1,b<<1,1^((a^b)<<1)))
 f,comp,const=chart.decompose(forms,gs);assert len(comp)==h
 total=1;t=perf_counter()
 for g in comp:
  ids=g[0];c,w,info=chart.scan([f[j] for j in ids],[tuple(range(3))],None,1);assert c==3;total*=c
 assert total==3**h;print('hidden independent groups',h,'dimension',d,'count',total,'local scan seconds',perf_counter()-t)
