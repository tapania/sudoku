"""Exact-one dual-space separator tree DP, no raw affine-word enumeration.
Each table is over restrictions to the span intersection with the complement.
"""
from chart import insert,reduce,Limit,support_close
from itertools import product
from collections import defaultdict
from math import prod

def basis(vs):
 p={};out=[]
 for x in vs:
  if insert(p,x)[0]:out.append(x)
 return out

def intersect(a,b):
 p={};out=[]
 for x in b:insert(p,x)
 for i,x in enumerate(a):
  new,c=insert(p,x,1<<i)
  if not new:
   w=0
   for j in range(len(a)):
    if c>>j&1:w^=a[j]
   if w:out.append(w)
 return out

def chartmap(bs,ws):
 p={}
 for i,x in enumerate(bs):assert insert(p,x,1<<i)[0]
 return [reduce(p,x) for x in ws]

def signature(ms,w):return sum(((x&w).bit_count()%2)<<j for j,x in enumerate(ms))

class Node:
 def __init__(self,forms,idx=None,left=None,right=None):
  self.idx=idx;self.left=left;self.right=right
  self.span=basis((f>>1 for f in forms[idx])) if idx is not None else basis(left.span+right.span)
  self.bound=[];self.table=None;self.back=None

def make_tree(forms,order):
 if len(order)==1:return Node(forms,idx=order[0])
 n=len(order)//2
 return Node(forms,left=make_tree(forms,order[:n]),right=make_tree(forms,order[n:]))

def separator_count(fs,order=None,K=None,witness=False,cap=1000000,measure=False,sparse=False):
 """fs is a list of tuples of affine forms, constant in bit zero.
 The free dimension is rank of all linear forms (they are assumed to span
 the actual variable space); leaf counts are exact even if parity not imposed.
 Returns count and optional one assignment to the original coordinates.
 Cap on interface enumerations is explicit, never UNSAT.
 """
 fs=[tuple(f) for f in fs];order=list(range(len(fs))) if order is None else list(order)
 if not fs:return 1,0,{'rank':0,'maxjoin':0,'work':0,'live':0,'maxbound':0}
 t=make_tree(fs,order);info={'rank':len(t.span),'maxjoin':0,'work':0,'live':0,'maxbound':0,'leaf_patterns':0}
 def add(a,b):return a+b if K is None else min(K,a+b)
 def mul(a,b):return a*b if K is None else min(K,a*b)
 def rec(t,outside):
  t.bound=intersect(t.span,outside);info['maxbound']=max(info['maxbound'],len(t.bound))
  if t.idx is not None:
   g=fs[t.idx];p={};ids=[]
   for i,f in enumerate(g):
    if insert(p,f>>1,1<<len(ids))[0]:ids.append(i)
   bs=[g[i]>>1 for i in ids];assert len(bs)==len(t.span)
   ms=chartmap(bs,[f>>1 for f in g]);bm=chartmap(bs,t.bound);tab={};back={}
   for i in range(len(g)):
    info['leaf_patterns']+=1
    w=sum((int(j==i)^(g[j]&1))<<h for h,j in enumerate(ids));sig=signature(ms,w)
    if sig!=((1<<i)^sum((f&1)<<j for j,f in enumerate(g))):continue
    key=signature(bm,w);tab[key]=add(tab.get(key,0),1);back[key]=(bs,w)
   t.table=tab;t.back=back if witness else None;info['live']=max(info['live'],len(tab));return
  a,b=t.left,t.right
  rec(a,basis(outside+b.span));rec(b,basis(outside+a.span))
  bs=basis(a.bound+b.bound);info['maxjoin']=max(info['maxjoin'],len(bs));assert all(x is not None for x in chartmap(bs,t.bound))
  if measure:return
  tab={};back={}
  if sparse:
   # Match actual child supports only on their intersection. Recover the
   # parent restriction from the concatenated consistent child keys.
   j=intersect(a.bound,b.bound);ja=chartmap(a.bound,j);jb=chartmap(b.bound,j)
   pp={}
   for i,x in enumerate(a.bound+b.bound):insert(pp,x,1<<i)
   pm=[reduce(pp,x) for x in t.bound];assert all(x is not None for x in pm)
   buckets=defaultdict(list)
   for y,cy in b.table.items():buckets[signature(jb,y)].append((y,cy))
   info['work']+=len(a.table)+len(b.table)
   for x,cx in a.table.items():
    z=buckets.get(signature(ja,x),())
    info['work']+=len(z)
    if info['work']>cap:raise Limit(info)
    for y,cy in z:
     k=signature(pm,x|(y<<len(a.bound)));tab[k]=add(tab.get(k,0),mul(cx,cy));back[k]=(x,y)
  else:
   if len(bs)>cap.bit_length() or info['work']+(1<<len(bs))>cap:raise Limit(info)
   am=chartmap(bs,a.bound);bm=chartmap(bs,b.bound);pm=chartmap(bs,t.bound)
   info['work']+=1<<len(bs)
   for w in range(1<<len(bs)):
    x=signature(am,w);y=signature(bm,w);c=a.table.get(x,0)*b.table.get(y,0)
    if c:
     k=signature(pm,w);tab[k]=add(tab.get(k,0),c);back[k]=(x,y)
  t.table=tab;t.back=back if witness else None;info['live']=max(info['live'],len(tab))
 if measure:
  # compute ranks without materializing even leaf tables
  def geom(t,outside):
   t.bound=intersect(t.span,outside);info['maxbound']=max(info['maxbound'],len(t.bound))
   if t.idx is not None:return
   geom(t.left,basis(outside+t.right.span));geom(t.right,basis(outside+t.left.span));j=len(basis(t.left.bound+t.right.bound));info['maxjoin']=max(info['maxjoin'],j);info['work']+=1<<j
  geom(t,[]);return None,None,info
 rec(t,[]);count=t.table.get(0,0)
 if not witness or not count:return count,None,info
 eqs=[]
 def recover(t,k):
  if t.idx is not None:
   bs,w=t.back[k];eqs.extend((x,(w>>i)&1) for i,x in enumerate(bs));return
  x,y=t.back[k];recover(t.left,x);recover(t.right,y)
 recover(t,0);p={}
 for x,c in eqs:
  while x:
   h=x.bit_length()-1
   if h in p:y,b=p[h];x^=y;c^=b
   else:p[h]=(x,c);break
  else:assert c==0
 w=0
 for h in sorted(p):
  x,c=p[h];w|=(c^((x&w).bit_count()%2))<<h
 assert all(sum(((f&((w<<1)|1)).bit_count()%2) for f in g)==1 for g in fs)
 return count,w,info

if __name__=='__main__':
 from random import Random
 from time import perf_counter
 r=Random(314159);tests=0
 for d in range(1,9):
  for _ in range(100):
   # arbitrary affine forms, ensure full span with tautological two-choice groups
   gs=[tuple(r.randrange(1<<(d+1)) for _ in range(r.randrange(1,6))) for j in range(r.randrange(1,7))]+[(2<<i,(2<<i)|1) for i in range(d)]
   ref=[x for x in range(1<<d) if all(sum((f&((x<<1)|1)).bit_count()%2 for f in g)==1 for g in gs)]
   for sp in (False,True):
    c,w,info=separator_count(gs,witness=True,sparse=sp);assert c==len(ref) and (not c or w in ref);tests+=1
 print('random exact count+witness checks',tests)
 for d in (16,64,256,512):
  # Hide path dependencies by invertible dense triangular transform.
  v=[(1<<i)|r.getrandbits(i) for i in range(d)]
  gs=[(v[i]<<1,v[i+1]<<1,1^((v[i]^v[i+1])<<1)) for i in range(d-1)]
  a,b=1,2
  for _ in range(d):a,b=b,a+b
  t=perf_counter();c,w,info=separator_count(gs,witness=True);assert c==a;print('hidden path',d,'count',c,'seconds',perf_counter()-t,info)
