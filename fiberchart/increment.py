"""Sparse forward contraction over overlapping exact-one group spans.
States are evaluations of the prefix/suffix intersection, not whole prefixes.
Exact counts, capped counts and one witness; cap raises Limit (not UNSAT).
"""
from fiberchart import *
from separator import intersect,basis
from collections import Counter

def chart_map(bs,fs):
 p={}
 for i,x in enumerate(bs):assert insert(p,x,1<<i)[0]
 out=[reduce(p,x) for x in fs];assert all(x is not None for x in out)
 return out

def signature(masklist,word):return sum(((x&word).bit_count()&1)<<i for i,x in enumerate(masklist))

def local_patterns(f,g):
 bs=basis(f[i]>>1 for i in g);mp=chart_map(bs,[f[i]>>1 for i in g]);const=sum((f[j]&1)<<i for i,j in enumerate(g));p={}
 for i,x in enumerate(mp):insert(p,x,1<<i)
 # reconstruct coordinates from local form evaluations
 rec=[reduce(p,1<<i) for i in range(len(bs))];assert all(x is not None for x in rec)
 out=[]
 for i in range(len(g)):
  z=(1<<i)^const;w=signature(rec,z)
  if signature(mp,w)==z:out.append(w)
 return bs,out

def order_groups(spans,mode):
 if mode=='input':return list(range(len(spans)))
 # Greedy rank-increment ordering: zero-gain constraints first,
 # otherwise maximize gain.
 left=list(range(len(spans)));prefix=[];out=[]
 while left:
  p={}
  for x in prefix:insert(p,x)
  gains=[]
  for i in left:
   pp=p.copy()
   for x in spans[i]:insert(pp,x)
   r=len(pp)-len(p);gains.append((r,i))
  # Fully determined groups first; otherwise select highest gain (better compression).
  r,i=min(gains,key=lambda q:(q[0]!=0,-q[0],q[1]));out.append(i);left.remove(i);prefix=basis(prefix+spans[i])
 return out

def solve_increment(f,gs,d,K=None,witness=True,cap=1000000,mode='gain',geometry=False):
 res,rounds=closure(f,gs,d)
 if res is None:return 0,None,{'rounds':rounds,'states':0,'work':0}
 ff,rec,dd=res;gg=groups_live(ff,gs)
 if not gg:return (1<<dd if K is None else min(K,1<<dd)),evaluate(rec,0),{'rank':0,'free':dd,'states':1,'work':0,'maxwidth':0,'chartlog':0.0,'rounds':rounds}
 locals0=[local_patterns(ff,g) for g in gg];order=order_groups([x[0] for x in locals0],mode);loc=[locals0[i] for i in order];q=len(loc)
 suffix=[[] for _ in range(q+1)]
 for i in range(q-1,-1,-1):suffix[i]=basis(loc[i][0]+suffix[i+1])
 free=dd-len(suffix[0]);left=[];inter=[];tab={0:(1,None)};work=0;peak=1;maxwidth=0;chartlog=0.;boundlog=0.;gains=Counter();total_trans=0
 for i,(bs,ws) in enumerate(loc):
  both=intersect(bs,left);newleft=basis(left+bs);newinter=intersect(newleft,suffix[i+1]);r=len(newleft)-len(left);assert len(both)==len(bs)-r
  gains[r]+=1;maxwidth=max(maxwidth,len(newinter));ma=chart_map(inter,both);mb=chart_map(bs,both)
  # inter+bs need not be independent; build a basis map with original slots as coefficients
  p={}
  for j,x in enumerate(inter+bs):insert(p,x,1<<j)
  ms=[reduce(p,x) for x in newinter];assert all(x is not None for x in ms)
  buckets=defaultdict(list)
  for w in ws:buckets[signature(mb,w)].append(w)
  maxfiber=max(map(len,buckets.values()),default=0);assert maxfiber<=r+1
  if not maxfiber:return 0,None,{'rank':dd,'work':work,'states':peak,'maxwidth':maxwidth}
  chartlog+=log(maxfiber,2);boundlog+=log(r+1,2)
  if not geometry:
   nt={}
   for x,(c,path) in tab.items():
    for w in buckets.get(signature(ma,x),()):
     work+=1
     if work>cap:raise Limit({'work':work,'states':peak,'maxwidth':maxwidth,'step':i,'groups':q})
     key=signature(ms,x|(w<<len(inter)));old,path0=nt.get(key,(0,None));nc=old+c if K is None else min(K,old+c)
     nt[key]=(nc,path0 if old else ((path,bs,w) if witness else None))
   tab=nt;peak=max(peak,len(tab));total_trans+=len(tab)
   if not tab:return 0,None,{'rank':dd,'work':work,'states':peak,'maxwidth':maxwidth,'step':i,'groups':q,'chartlog':chartlog,'boundlog':boundlog}
  inter=newinter;left=newleft
 info={'rank':len(left),'free':free,'states':peak,'work':work,'maxwidth':maxwidth,'groups':q,'chartlog':chartlog,'boundlog':boundlog,'gains':dict(gains),'totalstates':total_trans,'rounds':rounds}
 if geometry:return None,None,info
 count,path=tab[0];count<<=free
 if K is not None:count=min(K,count)
 if not witness:return count,None,info
 p={}
 while path is not None:
  path,bs,w=path
  for j,x in enumerate(bs):
   ok,c=insert(p,x,(w>>j)&1);assert ok or not c
 z=0
 for h,(x,c) in sorted(p.items()):z|=((c^((z&x).bit_count()&1))<<h)
 out=evaluate(rec,z);assert all(sum(val(f[j],out) for j in g)==1 for g in gs)
 return count,out,info
