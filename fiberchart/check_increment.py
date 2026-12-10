from increment import *
from random import Random
from time import perf_counter
r=Random(47119);t=perf_counter();checks=0
for _ in range(600):
 d=r.randrange(1,9);f=[];gs=[]
 for k in range(r.randrange(1,9)):
  a=[r.randrange(1<<(d+1)) for _ in range(r.randrange(1,5))];v=1
  for x in a:v^=x
  a.append(v);gs.append(tuple(range(len(f),len(f)+len(a))));f+=a
 ref={w for w in range(1<<d) if all(sum(val(f[i],w) for i in g)==1 for g in gs)}
 for mode in ('input','gain'):
  c,w,_=solve_increment(f,gs,d,None,mode=mode);assert c==len(ref) and (not c or w in ref),(f,gs,d,c,ref,w,mode)
  c,w,_=solve_increment(f,gs,d,2,mode=mode);assert c==min(2,len(ref)) and (not c or w in ref);checks+=2
print('increment exact and capped comparisons',checks,'seconds',perf_counter()-t,flush=True)
# Independent-set path, densely mixed coordinates. Each ternary group says
# at most one of adjacent variables is true. Exact count is F_(d+2).
for d in (16,64,256,512):
 v=[1<<i|r.getrandbits(i) for i in range(d)];f=[];gs=[]
 for i in range(d-1):
  gs.append(tuple(range(len(f),len(f)+3)));f.extend((v[i]<<1,v[i+1]<<1,1^((v[i]^v[i+1])<<1)))
 a,b=1,2
 for i in range(d):a,b=b,a+b
 t=perf_counter();c,w,info=solve_increment(f,gs,d,None,mode='input');assert c==a and all(sum(val(f[j],w) for j in g)==1 for g in gs)
 print('path',d,'count',c,'seconds',perf_counter()-t,info,flush=True)
