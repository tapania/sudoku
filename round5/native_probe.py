from probe import *
from native_poly import native_descend
from descent import restore
import csv

def one(args):
    i,line=args;fs,d,meta=load(line,metadata=True);t=perf_counter();
    if d>int(__import__("os").environ.get("MAXD","64")):return [i,d,d,0,0,0,0,"",0,0,0,"dimension_cap"]
    f,d2,info=native_descend(fs,d,rounds=10,sparse=bool(int(__import__("os").environ.get("SPARSE","0"))));assert f is not None
    st=info['steps'];dt=perf_counter()-t
    solution=""
    if d2==0:
        x=restore(0,info);assert all(sig(b,x) in w for b,w in fs);solution=validate(x,meta)
    return [i,d,d2,len(st),sum(s['rank'] for s in st),sum(s['prolongations'] for s in st),round(dt,6),solution,sum(a for a,b,n in info["sparse"]),sum(b for a,b,n in info["sparse"]),sum(n for a,b,n in info["sparse"]),"solved" if d2==0 else "residual"]
if __name__=='__main__':
    from multiprocessing import Pool
    p=Path(sys.argv[1]);n=int(sys.argv[2]) if len(sys.argv)>2 else 30;workers=int(sys.argv[3]) if len(sys.argv)>3 else 1
    out=csv.writer(sys.stdout);out.writerow(['puzzle','d','d_after','rounds','rank','work','seconds','solution','weight_before','weight_after','shears','status']);sys.stdout.flush()
    jobs=list(enumerate(p.read_text().splitlines()[:n]))
    if workers==1:
        for row in map(one,jobs):out.writerow(row);sys.stdout.flush()
    else:
        with Pool(workers) as pool:
            for row in pool.imap(one,jobs):out.writerow(row);sys.stdout.flush()
