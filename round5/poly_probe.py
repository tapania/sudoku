from probe import *
from macaulay import descend_poly
from descent import restore
import csv

def main():
    p=Path(sys.argv[1]);n=int(sys.argv[2]) if len(sys.argv)>2 else 8;deg=int(sys.argv[3]) if len(sys.argv)>3 else 2
    out=csv.writer(sys.stdout);out.writerow(['puzzle','degree','d','d_after','rounds','rows','rank','work','sec'])
    for i,line in enumerate(p.read_text().splitlines()[:n]):
        fs,d=load(line);t=perf_counter();f,d2,info=descend_poly(fs,d,deg,workcap=100000,saturate=bool(int(sys.argv[4])) if len(sys.argv)>4 else False);assert f is not None
        st=info['steps'];out.writerow([i,deg,d,d2,len(st),sum(s['quadratics'] for s in st),sum(s['rank'] for s in st),sum(s['prolongations'] for s in st),round(perf_counter()-t,4)]);sys.stdout.flush()
        if d2==0:
            x=restore(0,info);assert all(sig(b,x) in w for b,w in fs)
if __name__=='__main__':main()
