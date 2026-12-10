import chart,csv,time
from separator import separator_count
from joint import candidates,closure,ALL,affine_forms,system
from quadratic import compact
from pathlib import Path
out=[]
for corpus in ('original','te3'):
 for i,line in enumerate(Path(__import__('os').environ.get('SHTUKA_SAMPLE','../headtohead/sample'),corpus).read_text().splitlines()):
  g=[int(x) if x.isdigit() else 0 for x in line];b=g.count(0);rr=closure(b,candidates(3,g),ALL)
  _,gs,_=system(b,rr,False);af,_=affine_forms(len(rr),gs,[(j,) for j in range(len(rr))]);ff,_,_=chart.support_close(af,gs);ff,d=compact(ff)
  gg=list(dict.fromkeys(tuple(sorted(ff[j] for j in v if ff[j])) for v in gs));gg=[g for g in gg if len(g)>2] # binary groups after closure are tautologies
  # tautological groups may carry free directions; add basis forms if needed
  pp={};used=[]
  for gg1 in gg:
   for f in gg1:chart.insert(pp,f>>1)
  for a in range(d):
   if chart.insert(pp,1<<a)[0]:gg.append((2<<a,(2<<a)|1))
  # two geometric/simple orders (input, overlapping support heuristic)
  t=time.perf_counter();_,_,info=separator_count(gg,measure=True)
  order=list(range(len(gg)));remaining=set(order);seq=[];p={}
  # greedy chain: maximize rank overlap with already selected subspace,
  # prefer small incremental dimension; nonoptimal heuristic.
  spans=[]
  for gr in gg:
   q={};vs=[]
   for f in gr:
    if chart.insert(q,f>>1)[0]:vs.append(f>>1)
   spans.append(vs)
  while remaining:
   def score(j):
    q=p.copy();gain=sum(chart.insert(q,x)[0] for x in spans[j]);return len(spans[j])-gain,-gain,-j
   j=max(remaining,key=score);remaining.remove(j);seq.append(j)
   for x in spans[j]:chart.insert(p,x)
  _,_,inf2=separator_count(gg,order=seq,measure=True)
  st=1;tt=time.perf_counter()
  try:
   c,w,inf3=separator_count(gg,order=seq,K=2,witness=True,sparse=True,cap=100000);assert c==1
   # Reconstruct a solution of all original placement constraints.
   vals=[j for j,f in enumerate(ff) if (f&((w<<1)|1)).bit_count()%2] if w is not None else []
   if not gg:vals=[j for j,f in enumerate(ff) if f==1]
   assert len(vals)==b and all(len({rr[j][k] for j in vals})==b for k in range(4))
  except chart.Limit as e:st=-1;inf3=e.args[0]
  out.append([corpus,i,d,len(gg),info['maxjoin'],inf2['maxjoin'],info['maxbound'],inf2['maxbound'],st,inf3['work'],inf3['live'],time.perf_counter()-tt])
 print(corpus,len(out),flush=True)
with open('separator_sparse.csv','w') as f:w=csv.writer(f);w.writerow('corpus,index,d,factors,join_input,join_greedy,bound_input,bound_greedy,status,work,live,seconds'.split(','));w.writerows(out)
