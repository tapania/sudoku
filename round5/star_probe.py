from probe import *
from fiber_poly import star_descend
from descent import restore
import csv

def one(args):
    i,line=args;fs,d=load(line);t=perf_counter();f,d2,info=star_descend(fs,d);assert f is not None
    st=info['steps'];dt=perf_counter()-t
    if d2==0:
        x=restore(0,info);assert all(sig(b,x) in w for b,w in fs)
    return [i,d,d2,len(st),sum(s['rank'] for s in st),sum(s['work'] for s in st),round(dt,6)]
if __name__=='__main__':
    from multiprocessing import Pool
    p=Path(sys.argv[1]);n=int(sys.argv[2]) if len(sys.argv)>2 else 8;workers=int(sys.argv[3]) if len(sys.argv)>3 else 1
    out=csv.writer(sys.stdout);out.writerow(['puzzle','d','d_after','rounds','rank','work','seconds']);sys.stdout.flush()
    jobs=list(enumerate(p.read_text().splitlines()[:n]))
    if workers==1:
        for row in map(one,jobs):out.writerow(row);sys.stdout.flush()
    else:
        with Pool(workers) as pool:
            for row in pool.imap(one,jobs):out.writerow(row);sys.stdout.flush()
