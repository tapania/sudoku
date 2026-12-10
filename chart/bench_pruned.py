import chart,time,csv
from joint import candidates,closure,ALL
from pathlib import Path
rows=[]
for corpus in ('original','te3'):
 for i,line in enumerate(Path(__import__('os').environ.get('SHTUKA_SAMPLE','../headtohead/sample'),corpus).read_text().splitlines()):
  g=[int(x) if x.isdigit() else 0 for x in line];b=g.count(0);rr=closure(b,candidates(3,g),ALL)
  t=time.perf_counter();status=1
  try:
   c,w,info=chart.solve(b,rr,2,2,200000,backend=chart.scan_pruned);assert c==1 and len(w[0])==b
  except chart.Limit as e:status=-1;info={'components':[e.args[0]]}
  cc=info.get('components',[]);rows.append([corpus,i,status,time.perf_counter()-t,sum(k.get('work',0) for k in cc),sum(k.get('states',0) for k in cc),sum(k.get('leaves',0) for k in cc),sum(k.get('checks',0) for k in cc),sum(k.get('mask_tables',0) for k in cc)])
  if i%10==0:print(rows[-1],flush=True)
with open('pruned.csv','w') as f:w=csv.writer(f);w.writerow('corpus,index,status,seconds,nodes,chart_states,leaves,checks,table_entries'.split(','));w.writerows(rows)
