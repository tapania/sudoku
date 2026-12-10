from basis_meta import *
from probe import load,validate
import csv

def main():
 p=Path(sys.argv[1]);start=int(sys.argv[2]);end=int(sys.argv[3]);out=csv.writer(sys.stdout);out.writerow(['i','mode','d','d_after','weight','new_weight','basis_s','solve_s','calls','solution']);sys.stdout.flush()
 for i,line in enumerate(p.read_text().splitlines()):
    if not start<=i<end:continue
    fs,d,meta=load(line,True)
    for mode in ('original','shear','matroid3','shear+matroid3'):
        t=perf_counter();w=sum(v.bit_count() for b,ws in fs for v in b);ch=[];a=fs;ww=w
        if mode=='shear':a,c,_,ww,_=sparsify(fs,d);ch=[c]
        if 'matroid' in mode:a,ch,_,ww,_=optimize_basis(fs,d,3,shear=mode.startswith('shear'))
        bt=perf_counter()-t;t=perf_counter();f,dd,info=descend_pair(a,d);assert f is not None
        st=perf_counter()-t;sol=validate(restore(restore(0,info),{'charts':ch}),meta) if dd==0 else ''
        out.writerow([i,mode,d,dd,w,ww,round(bt,6),round(st,6),sum(s['fibers'] for s in info['steps']),sol]);sys.stdout.flush()
if __name__=='__main__':main()
