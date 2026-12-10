from probe import *
from hullsearch import search_hull
from descent import restore
from cycle import witness
import csv

def main():
    out=csv.writer(sys.stdout);out.writerow(['puzzle','d0','d_prefuse','result','hull_dim','rank','nodes','pruned','leaves','sec'])
    path=Path(sys.argv[1]);n=int(sys.argv[2]) if len(sys.argv)>2 else 8
    for i,line in enumerate(path.read_text().splitlines()[:n]):
        fs,d=load(line);f,d1,info=descend(fs,d,cap=256);assert f is not None
        t=perf_counter()
        try:ans,s=search_hull(f,d1,nodecap=10000,seconds=4)
        except Limit:out.writerow([i,d,d1,'limit','','','','','',round(perf_counter()-t,4)]);sys.stdout.flush();continue
        assert ans is not None
        bs,a,p=ans;eq=list(equations(ans));d2=d1-len(eq)
        out.writerow([i,d,d1,'unique' if d2==0 else 'hull',d2,len(bs),s['nodes'],s['pruned'],s['leaves'],round(perf_counter()-t,4)]);sys.stdout.flush()
        if d2==0:
            fs2,d3,ch=affine_step(f+[([v],[b]) for v,b in eq],d1);assert fs2==[] and d3==0
            x=sum((v&1)<<j for j,v in enumerate(ch or []));x=restore(x,info);assert all(sig(b,x) in w for b,w in fs)
if __name__=='__main__':main()
