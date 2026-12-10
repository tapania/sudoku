from components import *
from generalized import load_general,valid_general
from random import Random
import csv

def main():
    R=Random(519251);old={(int(r['side']),int(r['seed_index'])):r for r in csv.DictReader(open(Path(__file__).with_name('generalized.csv')))}
    out=csv.writer(sys.stdout);out.writerow(['side','seed_index','d','components','largest','free','capped','reference_capped','seconds','status']);sys.stdout.flush()
    for n in (4,5):
        s=n*n
        for i in range(12):
            ds=list(range(1,s+1));R.shuffle(ds);sol=[ds[(r*n+r//n+c)%s] for r in range(s) for c in range(s)];frac=(.45,.50,.55,.60)[i%4];g=[v if R.random()<frac else 0 for v in sol]
            if (s,i) not in old:continue
            f,d,meta=load_general(n,g);assert f is not None;t=perf_counter();p,free=components(f,d);largest=max((len(b) for b,fs in p),default=0)
            c,w,st=capped_components(f,d,cap=128,maxpairs=400);r=old[s,i]['reference_capped']
            if c is not None:
                assert not r or c==int(r)
                if c:valid_general(n,w,meta)
            out.writerow([s,i,d,len(p),largest,free,c,r,round(perf_counter()-t,6),'exact_capped' if c is not None else 'residual']);sys.stdout.flush()
if __name__=='__main__':main()
