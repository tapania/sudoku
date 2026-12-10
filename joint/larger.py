from affine_solver import solve
from joint import candidates,closure,ALL
from random import Random
from time import perf_counter
from collections import Counter
rng=Random(62012)
def reference(n,grid,K):
 s=n*n;allv=(1<<s)-1;R=[0]*s;C=[0]*s;B=[0]*s;a=grid.copy();out=[]
 for k,d in enumerate(a):
  if d:
   r,c=divmod(k,s);b=(r//n)*n+c//n;p=1<<(d-1)
   if p&(R[r]|C[c]|B[b]):return []
   R[r]|=p;C[c]|=p;B[b]|=p
 def dfs():
  if len(out)==K:return
  best=None;nb=s+1
  for i,d in enumerate(a):
   if d:continue
   r,c=divmod(i,s);b=(r//n)*n+c//n;mask=allv&~(R[r]|C[c]|B[b]);nn=mask.bit_count()
   if not nn:return
   if nn<nb:
    best=(i,r,c,b,mask);nb=nn
    if nn==1:break
  if best is None:out.append(tuple(a));return
  i,r,c,b,mask=best
  while mask and len(out)<K:
   p=mask&-mask;mask^=p;a[i]=p.bit_length();R[r]|=p;C[c]|=p;B[b]|=p
   dfs();R[r]^=p;C[c]^=p;B[b]^=p;a[i]=0
 dfs();return out
for n in (3,4,5,8):
 s=n*n;N=s*s;start=perf_counter();count=Counter();mx=0
 for j in range(40):
  perm=list(range(1,s+1));rng.shuffle(perm);g=[perm[(r*n+r//n+c)%s] for r in range(s) for c in range(s)]
  for k in rng.sample(range(N),rng.randint(2,min(N,30))):g[k]=0
  if j%5==0:g[rng.randrange(N)]=rng.randrange(1,s+1)
  ref=reference(n,g,2);b=g.count(0);rr=candidates(n,g)
  if rr is None:c,w=0,[]
  else:
   c,w,info=solve(b,rr,2,2);mx=max(mx,info['initial']);assert len(w)==c and len(set(w))==c
   for S in w:assert len(S)==b and all(len({rr[i][k] for i in S})==b for k in range(4))
  assert c==len(ref);count[c]+=1
 print(f'{s}x{s}: 40 generalized checks {dict(count)}, max initial nullity {mx}, seconds {perf_counter()-start:.4f}')
for m in (8,32,128,512):
 rr=[tuple(2*j+x for x in t) for j in range(m) for t in ((0,0,0,0),(1,1,1,1),(0,1,1,1),(1,0,0,0))]
 t=perf_counter();c,w,i=solve(2*m,rr,None,2);assert c==1<<m and i['nodes']==1 and len(w)==2
 print('independent exact-cover gadgets',m,'nullity',i['initial'],'nodes',i['nodes'],'exact count',c,'seconds',round(perf_counter()-t,5))
