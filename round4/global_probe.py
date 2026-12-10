from geometry import *
from descent import descend
from cycle import count

def main(paths):
    out=csv.writer(sys.stdout);out.writerow(['corpus','i','cap','d','d_after','before','after','hull_rank','factors','labels','merges','status','seconds'])
    for path in paths:
        lines=Path(path).read_text().splitlines();indices=range(min(8,len(lines)))
        for i in indices:
            line=lines[i];grid=[int(c) if c not in '.0' else 0 for c in line.strip()];b=grid.count(0);rr=projection_close(b,candidates(3,grid),ALL);assert rr is not None
            _,gs,_=system(b,rr,False);af=affine_forms(len(rr),gs,[(j,) for j in range(len(rr))]);assert af is not None
            f,ids=compaction(af[0]);z,_=bucket_close(f,gs,len(ids));assert z is not None
            ff,rec,dd=z;gg=groups_live(ff,gs);seen=set();fs=[]
            for g in gg:
                k=tuple(sorted(ff[j] for j in g));
                if k in seen:continue
                seen.add(k);fs.append(local_patterns(ff,g))
            for cap in (64,256):
                t=time.perf_counter();ff,d2,st=descend(fs,dd,cap=cap,global_tree=True);assert ff is not None;s=setup(ff,d2);a=hull(s);assert a is not None and reduce(a[1],a[0]) is not None
                r=len(a[1]);status='geometry'
                if r<=10:
                    c,_=count(s,cap=10);assert c==1;status='solved'
                out.writerow([Path(path).name,i,cap,dd,d2,st['k0'],st['kappa'],r,len(ff),st['labels'],st['merges'],status,round(time.perf_counter()-t,6)]);sys.stdout.flush()
if __name__=='__main__':main(sys.argv[1:])
