"""Probe prior Sudoku corpora after six-projection and shared-fiber closure."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent.parent
# In checkout dependencies are sibling dirs; in local experiment prior files are round2/round3.
for p in (root,root/'round2'):
    for sub in ('fiberchart','chart','joint'):
        if (p/sub).is_dir():sys.path.insert(0,str(p/sub))
sys.path.insert(0,str(root/'round3'))
from cycle import setup,hull,count,reduce
from fiberchart import closure,compaction,groups_live
from increment import local_patterns
from joint import affine_forms,system
from projections import candidates,closure as projection_close,ALL
from buckets import close as bucket_close
import csv,time
from statistics import median

def probe(paths):
    out=csv.writer(sys.stdout);out.writerow(['corpus','i','mode','d','active','rank','kappa','hull_rank','status','seconds'])
    for path in paths:
        for i,line in enumerate(Path(path).read_text().splitlines()[:(30 if 'te3' in path else 27)]):
            if not line or line.startswith('#'):continue
            grid=[int(c) if c not in '.0' else 0 for c in line.strip()];b=grid.count(0);rr=projection_close(b,candidates(3,grid),ALL);assert rr is not None
            _,gs,_=system(b,rr,False);af=affine_forms(len(rr),gs,[(j,) for j in range(len(rr))]);assert af is not None
            f,ids=compaction(af[0]);d=len(ids)
            for mode in ('local','bucket'):
                t=time.perf_counter();z,_=(closure if mode=='local' else bucket_close)(f,gs,d);assert z is not None
                ff,rec,dd=z;gg=groups_live(ff,gs);seen=set();fs=[]
                for g in gg:
                    k=tuple(sorted(ff[j] for j in g));
                    if k in seen:continue
                    seen.add(k);fs.append(local_patterns(ff,g))
                s=setup(fs,dd);a=hull(s);status='geometry';r=0 if a is None else len(a[1]);
                if a is None or reduce(a[1],a[0]) is None:status='unsat';raise AssertionError('unique benchmark')
                if r<=10:
                    c,_=count(s,cap=10);assert c==1;status='solved'
                out.writerow([Path(path).name,i,mode,dd,len(gg),s['rank'],s['kappa'],r,status,round(time.perf_counter()-t,6)]);sys.stdout.flush()
if __name__=='__main__':probe(sys.argv[1:])
