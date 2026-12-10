from meta import *
from probe import load,validate
import csv
from time import perf_counter

def main():
    p=Path(sys.argv[1]);start=int(sys.argv[2]);end=int(sys.argv[3]);modes=sys.argv[4:];out=csv.writer(sys.stdout);out.writerow(['i','mode','d','d_after','pre_s','seconds','calls','hits','fast','pairs','solution']);sys.stdout.flush()
    for i,line in enumerate(p.read_text().splitlines()):
        if not start<=i<end:continue
        t=perf_counter();fs,d,meta=load(line,True);pre=perf_counter()-t
        for mode in modes:
            t=perf_counter()
            if mode=='baseline':f,dd,info=descend_pair(fs,d)
            else:f,dd,info=descend_meta(fs,d,mode='rank' if mode=='rank' else 'reuse',order='groups' if mode=='groups' else 'rank')
            assert f is not None
            sol=validate(restore(0,info),meta) if dd==0 else ''
            dt=perf_counter()-t;st=info['steps'];out.writerow([i,mode,d,dd,round(pre,6),round(dt,6),sum(s.get('calls',s.get('fibers',0)) for s in st),sum(s.get('hits',0) for s in st),sum(s.get('fast',0) for s in st),sum(s.get('pairs',s.get('probes',0) if s.get('method')=='pair' else 0) for s in st),sol]);sys.stdout.flush()
if __name__=='__main__':main()
