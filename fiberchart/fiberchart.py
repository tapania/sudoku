"""Overlap-aware exact-one chart with shared-observable branching and conditional direct sums.
All counts exact or saturated; limits raise Limit. No external solver.
"""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent.parent
for name in ('joint','shtuka_joint','chart','shtuka_chart'):
 if (root/name).is_dir():sys.path.insert(0,str(root/name))
from chart import insert,reduce,support_close,Limit
from joint import system,affine_forms
from affine_solver import restrict
from quadratic import bits
from itertools import product
from math import log,prod,exp
from collections import defaultdict

def rank(xs):
 p={}
 for x in xs:insert(p,x)
 return len(p)

def val(f,w):return (f&((w<<1)|1)).bit_count()&1

def evaluate(fs,w):return sum(val(f,w)<<i for i,f in enumerate(fs))

def basis_coords(fs,d):
 p={};bs=[]
 for x in fs:
  if insert(p,x,1<<len(bs))[0]:bs.append(x)
 for i in range(d):
  if insert(p,1<<i,1<<len(bs))[0]:bs.append(1<<i)
 assert len(bs)==d
 return p,bs

def compaction(fs):
 live=0
 for f in fs:live|=f>>1
 ids=list(bits(live));return [(f&1)|sum(1<<(j+1) for j,i in enumerate(ids) if f>>(i+1)&1) for f in fs],ids

def fiber(forms,eqs,d):
 """Affine restriction with a bijective chart and reconstruction map."""
 rr=restrict(forms+[2<<i for i in range(d)],eqs)
 if rr is None:return None
 ff,ids=compaction(rr);return ff[:len(forms)],ff[len(forms):],len(ids)

def closure(forms,groups,d):
 rr,rounds,_=support_close(forms+[2<<i for i in range(d)],groups)
 if rr is None:return None,rounds
 ff,ids=compaction(rr);return (ff[:len(forms)],ff[len(forms):],len(ids)),rounds

def groups_live(f,gs):
 # parity equations are already imposed, every <=2-support group tautological.
 return list(dict.fromkeys(tuple(sorted(j for j in g if f[j])) for g in gs if sum(bool(f[j]) for j in g)>2))

def decomposition(f,gs,d):
 """Find direct sum of active dual subspaces; ignore tautological groups.
 Coordinate change on all d variables, retaining free directions explicitly.
 """
 p,bs=basis_coords((f[j]>>1 for g in gs for j in g),d)
 ff=[(reduce(p,x>>1)<<1)|(x&1) for x in f]
 parent=list(range(d));touched=0
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 gm=[]
 for g in gs:
  m=0
  for j in g:m|=ff[j]>>1
  gm.append(m)
  if not m:continue
  touched|=m;ii=list(bits(m));r=find(ii[0])
  for i in ii[1:]:parent[find(i)]=r
 cs=defaultdict(list)
 for i in bits(touched):cs[find(i)].append(i)
 free=list(bits(((1<<d)-1)^touched));components=[]
 for ids in cs.values():
  m=sum(1<<i for i in ids);gg=[g for g,gm0 in zip(gs,gm) if gm0&m]
  jj=sorted(set(j for g in gg for j in g));idx={j:i for i,j in enumerate(jj)}
  sub=[(ff[j]&1)|sum(((ff[j]>>(i+1))&1)<<(k+1) for k,i in enumerate(ids)) for j in jj]
  components.append((ids,sub,[tuple(idx[j] for j in g) for g in gg]))
 # inverse chart: old coordinate is a linear combination of new coordinates.
 inv=[reduce(p,1<<i)<<1 for i in range(d)]
 return components,free,inv

def beta(a,b):
 lo,hi=1.,2.
 for _ in range(25):
  x=(lo+hi)/2
  if x**(-a)+x**(-b)>1:lo=x
  else:hi=x
 return hi

def line_branches(f,gs):
 """For each candidate observable direction use exact-one implications.
 Enumerate actual forms and pair sums for groups of size <=5. A line in
 a group's dual span partitions its unit labels; excluded forms become zero.
 """
 obs=defaultdict(lambda:[set(),set()]);gps=[]
 for g in gs:
  k=len(g);p={}
  for i,j in enumerate(g[:-1]):assert insert(p,f[j]>>1,1<<i)[0]
  # For ternary groups all 3 lines; for wider groups only singletons + pairs.
  masks=[1<<i for i in range(k)]
  if k<=5:masks += [(1<<i)|(1<<j) for i in range(k) for j in range(i+1,k)]
  seen=set()
  for m in masks:
   line=0;offset=0
   for i in bits(m):line^=f[g[i]]>>1;offset^=f[g[i]]&1
   if not line or line in seen:continue
   seen.add(line)
   for v in (0,1):
    bad=[f[j] for i,j in enumerate(g) if ((m>>i&1)^offset)!=v]
    obs[line][v].update(bad)
 return obs

def conditional_score(f,gs,d,eqs):
 # Pure geometry: no nonlinear support closure. Every forced form is already zero.
 # Keep all old coordinates to measure actual free directions.
 a=fiber(f,eqs,d)
 if a is None:return 0,[],0
 ff,_,dd=a
 if any(all(ff[j]<=1 for j in g) and sum(ff[j] for j in g)!=1 for g in gs):return 0,[],dd
 gg=groups_live(ff,gs)
 if not gg:return exp(-d*log(1.618033988749895)),[],dd
 # After restriction some groups can have rank deficiency; decomposition
 # doesn't require local full rank. All groups with >=3 nonzero forms kept.
 cc,free,_=decomposition(ff,gg,dd)
 dims=[len(ids) for ids,_,_ in cc]
 return sum(exp((x-d)*log(1.618033988749895)) for x in dims)+exp(-d*log(1.618033988749895)),dims,len(free)

def fib_potential(d):
 """Integer work potential F_(d+2), comparable to phi^d."""
 a,b=1,2
 for _ in range(d):a,b=b,a+b
 return a

def certified_separator(f,gs,d,branches):
 # A rank-zero/one component is solved by support closure alone.
 # No floating-point comparison is used for accepting this rule.
 work=0
 for eq in branches:
  a=fiber(f,eq,d)
  if a is None:continue
  ff,_,dd=a
  if any(all(ff[j]<=1 for j in g) and sum(ff[j] for j in g)!=1 for g in gs):continue
  gg=groups_live(ff,gs)
  if not gg:work+=1;continue
  cs,_,_=decomposition(ff,gg,dd)
  work+=max(1,sum(1 if len(ids)<=1 else fib_potential(len(ids)) for ids,_,_ in cs))
 return work<=fib_potential(d)

def derived_lines(f,gs,cap=48,limit=8):
 """Find possible separator directions not present in any original group.
 Intersect small pair-union spaces of groups with a shared explicit line.
 Bounded polynomial shortlist, not a completeness claim.
 """
 from separator import basis,intersect
 from collections import Counter
 spans=[basis(f[j]>>1 for j in g) for g in gs];index=defaultdict(list)
 for i,g in enumerate(gs):
  for x in set(f[j]>>1 for j in g):
   if x:index[x].append(i)
 pairs=set();unions=[];seen=set()
 for ids in index.values():
  for x,i in enumerate(ids):
   for j in ids[x+1:]:
    p=(i,j)
    if p in pairs:continue
    pairs.add(p);u=basis(spans[i]+spans[j]);key=tuple(sorted(u))
    if key in seen:continue
    seen.add(key);unions.append(u)
    if len(unions)>=cap:break
   if len(unions)>=cap:break
  if len(unions)>=cap:break
 cnt=Counter()
 for i,u in enumerate(unions):
  for v in unions[:i]:
   q=intersect(u,v)
   if len(q)==1:cnt[q[0]]+=1
 return [x for x,_ in cnt.most_common(limit)]

def solve_forms(f,gs,d,K=None,wcap=1,nodecap=100000,mode='overlap',split=True,stats=None):
 """Input forms jointly span d (or explicit free d); group parity identically 1.
 Returns counts and assignments in original coordinate chart.
 mode=plain (old rank rule), overlap, separator (conditional cost-aware).
 """
 info=stats if stats is not None else defaultdict(int)
 def add(a,b,cap):return a+b if cap is None else min(cap,a+b)
 def mul(a,b,cap):return a*b if cap is None else min(cap,a*b)
 def visit(f,gs,d,cap,want):
  info['nodes']+=1
  if info['nodes']>nodecap:raise Limit(dict(info))
  res,r=closure(f,gs,d);info['rounds']+=r
  if res is None:return 0,[]
  ff,rec,dd=res;gg=groups_live(ff,gs)
  def restore(out):return [evaluate(rec,w) for w in out]
  if not gg:
   c=1<<dd;c=c if cap is None else min(c,cap)
   return c,restore(range(min(c,want)))
  if split:
   cs,free,inv=decomposition(ff,gg,dd)
   if len(cs)>1 or free:
    info['splits']+=1;info['free']+=len(free);info['maxcomponent']=max(info['maxcomponent'],max(len(ids) for ids,_,_ in cs))
    c=1<<len(free);c=c if cap is None else min(c,cap)
    ww=[sum(((a>>j)&1)<<i for j,i in enumerate(free)) for a in range(min(c,want))]
    for ids,f2,g2 in cs:
     n,w=visit(f2,g2,len(ids),cap,want)
     if not n:return 0,[]
     c=mul(c,n,cap)
     ww=[a|sum(((b>>j)&1)<<i for j,i in enumerate(ids)) for a,b in product(ww,w)][:want]
    return c,restore([evaluate(inv,w) for w in ww])
  # Standard full group or Fibonacci choice. Full group always valid after closure.
  g=max(gg,key=len);k=len(g)
  if k>=4:
   branches=[tuple(ff[j]^(j==i) for j in g) for i in g];best=k**(1/(k-1));kind='group'
  else:
   a,b=map(lambda i:ff[i],g[:2]);branches=[(a,),(a^1,b)];best=beta(1,2);kind='pair'
  if mode!='plain':
   candidates=[]
   for line,bs in line_branches(ff,gg).items():
    bb=[tuple(sorted(bs[v]|{(line<<1)^v})) for v in (0,1)]
    drops=[rank(x>>1 for x in q) for q in bb]
    v=beta(*drops);candidates.append((v,-sum(drops),line,bb,drops))
   candidates.sort(key=lambda t:t[:3]);
   if candidates and candidates[0][0]<best-1e-7:
    best,_,_,branches,drops=candidates[0];kind='line';info['bestdrops']=max(info['bestdrops'],sum(drops))
   if mode in ('separator','derived') and dd>=5:
    # Cost-aware choice from bounded set. Only accept split with same
    # worst-case branching guarantee (sum phi^-drop <= 1).
    options=[(branches,kind)]+[(bb,'line') for v,_,_,bb,_ in candidates[:8] if v<=1.6180341]
    for h in sorted(gg,key=len,reverse=True)[:6]:
     if len(h)>=4:options.append(([tuple(ff[j]^(j==i) for j in h) for i in h],'group'))
    if mode=='derived' and split:
     for line in derived_lines(ff,gg):
      # Both branches of a hidden separator need only one equation.
      # Their combined component potential must beat the phi^d bound.
      options.append(([(line<<1,),((line<<1)^1,)],'derived'))
    score=float('inf');chosen=None
    for bb,ty in options:
     est=sum(conditional_score(ff,gg,dd,e)[0] for e in bb)
     if ty=='derived' and not certified_separator(ff,gg,dd,bb):continue
     if est<score:score=est;chosen=(bb,ty)
    if chosen and chosen[0]!=branches:info['separator_choices']+=1;branches,kind=chosen
  info[kind]+=1;count=0;out=[]
  for eq in branches:
   a=fiber(ff,eq,dd)
   if a is None:continue
   f2,inv,d2=a
   c,w=visit(f2,gg,d2,None if cap is None else cap-count,max(0,want-len(out)))
   count+=c;out.extend(evaluate(inv,z) for z in w)
   if cap is not None and count>=cap:break
  return count,restore(out)
 c,w=visit(f,gs,d,K,wcap);return c,w,dict(info)

def solve(b,rows,K=2,wcap=2,nodecap=100000,mode='overlap',split=True):
 _,gs,_=system(b,rows,False);af=affine_forms(len(rows),gs,[(i,) for i in range(len(rows))])
 if af is None:return 0,[],{}
 f,ids=compaction(af[0]);c,w,info=solve_forms(f,gs,len(ids),K,wcap,nodecap,mode,split)
 return c,[tuple(i for i,a in enumerate(f) if val(a,z)) for z in w],info
