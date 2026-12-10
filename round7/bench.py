"""Same-process comparisons; explicit input construction excluded, all solver
preparation included. Counts exact, limits reported UNKNOWN."""
from colon import *
from arithmetic import puncture_mod,quadratic_mod,exact_from_bound
import csv,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
for p in ('round4','round5','round6'):sys.path.insert(0,str(root/p))
import cycle,probe,pair_slice
from corpus import lines
from time import perf_counter
from random import Random

def hidden(n,seed=519266):
    R=Random(seed);d=2*n;mix=[(1<<j)|R.getrandbits(j) for j in range(d)];R.shuffle(mix);A=mix[:n];B=mix[n:];fs=[]
    for a in A:
        bb=B[:];R.shuffle(bb)
        for j in range(n):
            for i in range(j):
                if R.randrange(2):bb[j]^=bb[i]
        fs.extend(([a,b],[0,1,2]) for b in bb)
    R.shuffle(fs)
    return fs,d

def do_cycle(fs,d,cap=12):
    s=cycle.setup(fs,d);c,r=cycle.count(s,cap=cap);return c,dict(boundary=s['kappa'],peak=1<<r if r<63 else '2^'+str(r))

def row(out,case,d,mode,fn,expect):
    t=perf_counter();s={};c=None;status='UNKNOWN'
    try:
        c,s=fn();status='exact' if c is not None else 'rank_cap'
    except Limit as e:status=str(e);s=e.stats
    if c is not None:assert c==expect,(case,mode,c,expect)
    out.writerow([case,d,mode,status,c,round(perf_counter()-t,6),s.get('peak',''),s.get('boundary',''),s.get('work',''),s.get('qrank',''),s.get('covered',''),s.get('rectangles',''),s.get('residual',''),s.get('colon_calls','')]);sys.stdout.flush()

def main():
    out=csv.writer(sys.stdout);out.writerow(['case','d','mode','status','count','seconds','peak','boundary','work','qrank','covered','rectangles','residual','colon_calls']);sys.stdout.flush()
    for n in (4,8,12,16,24,32):
        fs,d=hidden(n);expect=2*(1<<n)-1
        if n<=12:
            row(out,f'hidden{n}',d,'prior_cycle',lambda:do_cycle(fs,d),expect)
            row(out,f'hidden{n}',d,'packet_tree',lambda:count_sep(fs,d,cap=128,workcap=100000,greedy=False),expect)
            row(out,f'hidden{n}',d,'graph_rect',lambda:count_lift(fs,d,cap=128,workcap=100000,greedy=False),expect)
        row(out,f'hidden{n}',d,'colon',lambda:count_colon(fs,d,seedcap=8,paircap=3,cap=128,workcap=100000,greedy=False),expect)
    # Use actual prior Sudoku data; same affine factors fed to all backends.
    for name in ('original','te3'):
        for i,line in enumerate(lines(name)[:8]):
            t=perf_counter();fs,d,meta=probe.load(line,True);pre=perf_counter()-t
            case=f'{name}{i}'
            out.writerow([case,d,'prior_preprocess','setup','',round(pre,6),'','','','','','','','']);sys.stdout.flush()
            row(out,case,d,'packet_tree',lambda:count_sep(fs,d,cap=128,workcap=50000,greedy=True),1)
            row(out,case,d,'graph_rect',lambda:count_lift(fs,d,cap=128,workcap=50000,greedy=True),1)
            if d<=64:row(out,case,d,'colon',lambda:count_colon(fs,d,seedcap=8,paircap=3,cap=128,workcap=50000,greedy=True),1)
            def old():
                a,dd,info=pair_slice.descend_pair(fs,d,maxpairs=2000)
                if a is None:return 0,{}
                if dd==0:
                    assert probe.validate(pair_slice.restore(0,info),meta);return 1,{}
                return None,{}
            row(out,case,d,'prior_pair',old,1)
if __name__=='__main__':main()
