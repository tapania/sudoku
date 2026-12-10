from increment import *
import csv,time,os
from joint import candidates,closure as projection_close,ALL
sample=Path(os.environ.get('SHTUKA_SAMPLE','../headtohead/sample'))
with open('increment_sudoku.csv','w',buffering=1) as fo:
 out=csv.writer(fo);out.writerow(['corpus','index','mode','count','seconds','d','maxwidth','states','work','chartlog','groups','note'])
 for corpus in ('original','te3'):
  for i,line in enumerate((sample/corpus).read_text().splitlines()[:8]):
   g=[int(x) if x.isdigit() else 0 for x in line];b=g.count(0);rr=projection_close(b,candidates(3,g),ALL);assert rr is not None
   _,gs,_=system(b,rr,False);af=affine_forms(len(rr),gs,[(j,) for j in range(len(rr))]);f,ids=compaction(af[0]);d=len(ids)
   for mode in ('input','gain'):
    t=time.perf_counter();c=-1;note='cap';info={}
    try:
     c,w,info=solve_increment(f,gs,d,2,cap=20000,mode=mode);assert c==1;note='ok'
    except Limit as e:info=e.args[0]
    _,_,geom=solve_increment(f,gs,d,2,mode=mode,geometry=True)
    out.writerow([corpus,i,mode,c,time.perf_counter()-t,d,geom.get('maxwidth',0),info.get('states',0),info.get('work',0),geom.get('chartlog',0),geom.get('groups',0),note]);print(corpus,i,mode,c,flush=True)
