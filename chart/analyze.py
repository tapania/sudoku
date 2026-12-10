import chart,time,csv,math
from joint import candidates,closure,ALL,affine_forms,system
from quadratic import compact
from pathlib import Path
rowsout=[]
for corpus in ('original','te3'):
 for i,line in enumerate(Path(__import__('os').environ.get('SHTUKA_SAMPLE','../headtohead/sample'),corpus).read_text().splitlines()):
  g=[int(x) if x.isdigit() else 0 for x in line];b=g.count(0);rr=closure(b,candidates(3,g),ALL);assert rr is not None
  _,gs,_=system(b,rr,False);a,_=affine_forms(len(rr),gs,[(j,) for j in range(len(rr))]);_,d=compact(a)
  t=time.perf_counter();f,r,deleted=chart.support_close(a,gs);assert f is not None
  ff,comp,constant=chart.decompose(f,gs);_,dd=compact(f);p=[];dims=[];ng=0
  for cg in comp:
   ids=sorted({j for c in cg for j in c if ff[j]>1});idx={j:i for i,j in enumerate(ids)};gg=[tuple(idx[j] for j in c if j in idx) for c in cg];gg=list(dict.fromkeys(gg));ch=chart.basis_chart([ff[j] for j in ids],gg);assert ch
   _,blocks,chosen,dim=ch;dims.append(dim);ng+=len(chosen);p.append(math.prod(map(len,blocks)))
  prep=time.perf_counter()-t;row=[corpus,i,d,dd,r,deleted,len(comp),max(dims,default=0),ng,math.log2(sum(p) or 1),prep]
  if sum(p)<=100000:
   t=time.perf_counter();c,w,info=chart.solve(b,rr,2,2,100000);assert c==1 and len(w[0])==b;row.extend([c,time.perf_counter()-t])
  else:row.extend([-1,0])
  rowsout.append(row)
 print(corpus,len(rowsout),flush=True)
with open('analysis.csv','w') as f:w=csv.writer(f);w.writerow('corpus,index,d,closed_d,rounds,deleted,components,maxdim,selected_groups,log2_chart_work,prep_s,count,solve_s'.split(','));w.writerows(rowsout)
