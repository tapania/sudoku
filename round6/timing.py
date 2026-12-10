from pair_slice import *
from probe import load,validate
from statistics import median
import csv

def main():
    p=Path(sys.argv[1]);n=int(sys.argv[2]) if len(sys.argv)>2 else 8
    jobs=[load(line,True) for line in p.read_text().splitlines()[:n]]
    modes={'cubic':lambda f,d:descend6(f,d,mode=0),'slice_python':lambda f,d:descend_slice(f,d,mode='forms'),'quotient_python':lambda f,d:descend_q(f,d,mode='groups'),'quotient_C':lambda f,d:descend_q(f,d,mode='groups',cls=NativeQuotient)}
    out=csv.writer(sys.stdout);out.writerow(['mode','round','puzzles','total_seconds']);sys.stdout.flush()
    for r in range(3):
        for mode,fn in modes.items():
            t=perf_counter()
            for f,d,meta in jobs:
                z,dd,info=fn(f,d);assert z is not None and dd==0;validate(restore(0,info),meta)
            out.writerow([mode,r,n,round(perf_counter()-t,6)]);sys.stdout.flush()
if __name__=='__main__':main()
