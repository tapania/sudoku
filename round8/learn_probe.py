from learn import *
from probe import load,validate
import csv
p=Path(sys.argv[1]);start=int(sys.argv[2]);end=int(sys.argv[3]);out=csv.writer(sys.stdout);out.writerow(['i','mode','d','d_after','seconds','fibers','learned','sweeps','solution']);sys.stdout.flush()
for i,line in enumerate(p.read_text().splitlines()):
 if not start<=i<end:continue
 fs,d,meta=load(line,True)
 for mode in (sys.argv[4] if len(sys.argv)>4 else 'learn',):
    t=perf_counter();f,dd,info=descend_learn(fs,d,sweeps=8,batch=32,mode='multi' if mode=='multi' else 'binary',carry=mode=='multi');assert f is not None
    dt=perf_counter()-t;st=info['steps'];sol=validate(restore(0,info),meta) if dd==0 else ''
    out.writerow([i,mode,d,dd,round(dt,6),sum(s['fibers'] for s in st),sum(s['learned'] for s in st),sum(s['sweeps'] for s in st),sol]);sys.stdout.flush()
