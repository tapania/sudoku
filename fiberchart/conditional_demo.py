from fiberchart import *
from random import Random
from time import perf_counter
r=Random(10)
for h in (8,32,128):
 d=2*h+1;v=[1<<i|r.getrandbits(i) for i in range(d)];f=[];gs=[]
 for i in range(h):
  a,b=v[2*i+1:2*i+3];s=v[0]
  for aa in (a,a^s):gs.append(tuple(range(len(f),len(f)+3)));f.extend((aa<<1,b<<1,1^((aa^b)<<1)))
 for mode in ('overlap','derived') if h<128 else ('derived',):
  t=perf_counter();c,w,info=solve_forms(f,gs,d,None,1,mode=mode,nodecap=100000);assert c==3**h+2**h;assert all(sum(val(f[j],w[0]) for j in g)==1 for g in gs);print('conditional pair blocks',h,mode,c,perf_counter()-t,info,flush=True)
