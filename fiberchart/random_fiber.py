"""One-sided-error random affine exclusion, adapted to exact-one groups.
A trial returns a verified assignment or None (not UNSAT). At a supported
k>=3 group, uniform exclusion of one candidate preserves a fixed solution
with probability (k-1)/k >= 2/3 and lowers dimension by one.
"""
from fiberchart import *
from random import Random

def trial(f,gs,d,rng):
 orig=f;maps=[];old_d=d;steps=0
 while True:
  res,_=closure(f,gs,d)
  if res is None:return None,steps
  f,rec,d=res;maps.append(rec);gg=groups_live(f,gs)
  if not gg:
   w=0
   for a in reversed(maps):w=evaluate(a,w)
   assert w < (1<<old_d) and all(sum(val(orig[j],w) for j in g)==1 for g in gs)
   return w,steps
  g=max(gg,key=len);j=rng.choice(g)
  # At support fixpoint each nonzero form in k>=3 is nonconstant.
  assert f[j]>1
  a=fiber(f,[f[j]],d);steps+=1
  if a is None:return None,steps
  f,rec,dd=a;assert dd==d-1;d=dd;maps.append(rec)

def find(f,gs,d,trials,seed=1):
 rng=Random(seed);work=0
 for i in range(trials):
  w,n=trial(f,gs,d,rng);work+=n
  if w is not None:return w,i+1,work
 return None,trials,work

if __name__=='__main__':
 rng=Random(47120);tests=0;wins=0;unsat=0
 for _ in range(600):
  d=rng.randrange(1,9);f=[];gs=[]
  for k in range(rng.randrange(1,9)):
   a=[rng.randrange(1<<(d+1)) for _ in range(rng.randrange(1,5))];v=1
   for x in a:v^=x
   a.append(v);gs.append(tuple(range(len(f),len(f)+len(a))));f+=a
  ref={w for w in range(1<<d) if all(sum(val(f[i],w) for i in g)==1 for g in gs)}
  w,t,work=find(f,gs,d,30,rng.randrange(1<<31));assert w is None or w in ref
  if not ref:assert w is None;unsat+=1
  else:wins+=w is not None
  tests+=1
 print('random trials tested',tests,'UNSAT controls',unsat,'satisfiable',tests-unsat,'witnesses found',wins,'30-trial cap; failures are UNKNOWN')
