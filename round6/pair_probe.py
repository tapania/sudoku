from pair_slice import *
from probe import load,validate
import csv

def one(i,line,mode):
 fs,d,meta=load(line,True);t=perf_counter()
 if mode=='pair':f,dd,info=descend_pair(fs,d)
 elif mode=='groups':f,dd,info=descend_q(fs,d,mode='groups',cls=NativeQuotient)
 else:f,dd,info=descend_q(fs,d,mode='hybrid',cls=NativeQuotient)
 assert f is not None
 st=info['steps'];dt=perf_counter()-t
 solution=validate(restore(0,info),meta) if dd==0 else ''
 return [i,mode,d,dd,len(st),sum(s['fibers'] for s in st),sum(s['failed'] for s in st),sum(s['probes'] for s in st if s.get('method')=='pair'),round(dt,6),'solved' if dd==0 else 'residual',solution]
if __name__=='__main__':
 p=Path(sys.argv[1]);n=int(sys.argv[2]);mode=sys.argv[3];start=int(sys.argv[4]) if len(sys.argv)>4 else 0
 out=csv.writer(sys.stdout);out.writerow(['i','mode','d','d_after','rounds','fibers','failed','pair_probes','seconds','status','solution']);sys.stdout.flush()
 for i,line in enumerate(p.read_text().splitlines()[:n]):
  if i<start:continue
  out.writerow(one(i,line,mode));sys.stdout.flush()
