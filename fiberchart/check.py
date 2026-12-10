from fiberchart import *
from random import Random
from time import perf_counter
from itertools import product
r=Random(47113)
def refcovers(b,rs):
 inc=[[i for i,v in enumerate(rs) if v[0]==j] for j in range(b)]
 def go(t,chosen):
  if t==b:yield tuple(sorted(chosen));return
  for i in inc[t]:
   if not any(any(rs[i][k]==rs[j][k] for k in range(4)) for j in chosen):yield from go(t+1,chosen+[i])
 return set(go(0,[]))
t=perf_counter();checks=0
for _ in range(1000):
 b=r.randrange(1,5);rs=[t for t in product(range(b),repeat=4) if r.random()<(.22 if b<4 else .06)];ref=refcovers(b,rs)
 for mode in ('plain','overlap','separator','derived'):
  c,w,_=solve(b,rs,None,len(ref)+1,mode=mode);assert c==len(ref) and set(w)==ref and len(w)==c,(rs,ref,c,w,mode)
  c,w,_=solve(b,rs,2,2,mode=mode);assert c==min(2,len(ref)) and len(w)==len(set(w))==c and set(w)<=ref;checks+=2
print('exact-cover tests',checks,'seconds',perf_counter()-t,flush=True)
for _ in range(500):
 d=r.randrange(1,9);f=[];gs=[]
 for k in range(r.randrange(1,9)):
  a=[r.randrange(1<<(d+1)) for _ in range(r.randrange(1,5))];v=1
  for x in a:v^=x
  a.append(v);gs.append(tuple(range(len(f),len(f)+len(a))));f+=a
 ref={w for w in range(1<<d) if all(sum(val(f[i],w) for i in g)==1 for g in gs)}
 for mode in ('plain','overlap','separator','derived'):
  c,w,_=solve_forms(f,gs,d,None,len(ref)+1,mode=mode);assert c==len(ref) and set(w)==ref and len(w)==c,(d,f,gs,ref,c,w,mode)
  c,w,_=solve_forms(f,gs,d,2,2,mode=mode);assert c==min(2,len(ref)) and len(w)==len(set(w))==c and set(w)<=ref;checks+=2
print('total checks',checks,'seconds',perf_counter()-t,flush=True)
for n in (8,32,128,512):
 d=n+1;f=[];gs=[];v=[1<<i|r.getrandbits(i) for i in range(d)]
 for i in range(1,d):
  gs.append(tuple(range(len(f),len(f)+3)));f.extend((v[0]<<1,v[i]<<1,1^((v[0]^v[i])<<1)))
 t=perf_counter();c,w,info=solve_forms(f,gs,d,None,2,mode='overlap');assert c==(1<<n)+1;assert len(set(w))==2 and all(all(sum(val(f[j],z) for j in g)==1 for g in gs) for z in w)
 print('star',n,'nodes',info['nodes'],'seconds',perf_counter()-t,'count',c,info,flush=True)
