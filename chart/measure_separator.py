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
  out.append([corpus,i,d,len(gg),info['maxjoin'],inf2['maxjoin'],info['maxbound'],inf2['maxbound'],time.perf_counter()-t])
 print(corpus,len(out),flush=True)
with open('separator_geometry.csv','w') as f:w=csv.writer(f);w.writerow('corpus,index,d,factors,join_input,join_greedy,bound_input,bound_greedy,seconds'.split(','));w.writerows(out)
