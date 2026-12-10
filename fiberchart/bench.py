from fiberchart import *
import shared,csv,time,os
from joint import candidates,closure as projection_close,ALL
from pathlib import Path
sample=Path(os.environ.get('SHTUKA_SAMPLE','../headtohead/sample'))
with open('bench.csv','w',buffering=1) as fo:
 out=csv.writer(fo);out.writerow(['corpus','index','mode','count','seconds','nodes','line','splits','maxcomponent','bestdrops','separator_choices'])
 for corpus in ('original','te3'):
  for i,line in enumerate((sample/corpus).read_text().splitlines()):
   g=[int(x) if x.isdigit() else 0 for x in line];b=g.count(0);rr=projection_close(b,candidates(3,g),ALL);assert rr is not None
   for mode in ('old','overlap'):
    t=time.perf_counter();c=-1;info={}
    try:
     c,w,info=(shared.solve(b,rr,2,2,100000) if mode=='old' else solve(b,rr,2,2,100000,mode=mode));assert c==1 and len(w[0])==b
    except Limit as e: info=e.args[0] if e.args and isinstance(e.args[0],dict) else {}
    out.writerow([corpus,i,mode,c,time.perf_counter()-t,*[info.get(x,0) for x in ('nodes','line','splits','maxcomponent','bestdrops','separator_choices')]])
   if i%10==0:print(corpus,i,flush=True)
