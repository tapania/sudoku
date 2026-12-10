from rect_glue import *
from separator import count_sep,Limit
from colon import count_colon
from probe import load,validate
from pair_slice import descend_pair
from statistics import median
import csv
from corpus import lines as corpus_lines

def main():
    out=csv.writer(sys.stdout);out.writerow(['corpus','i','d','mode','result','d_after','seconds','probes','covered','max_gain','walsh_trials','walsh_applied']);sys.stdout.flush()
    for name in ('original','te3'):
        lines=corpus_lines(name);ids=list(range(8)) if name=='te3' else [1,2,11,12,13,14,15,16]
        for i in ids:
            fs,d,meta=load(lines[i],True)
            if not d:continue
            for mode in ('rectangle_glue','prior_pair','holographic'):
                t=perf_counter();st=[];dd=d;status='residual';w=None
                try:
                    if mode=='holographic':
                        c,s=count_sep(fs,d,cap=128,workcap=50000,holographic=True);assert c==1;status='exact';st=[s]
                    else:
                        if mode=='rectangle_glue':
                            if d>96:continue
                            f,dd,info=descend_rect(fs,d,seedcap=8,paircap=6)
                        else:f,dd,info=descend_pair(fs,d)
                        assert f is not None;st=info['steps'];status='exact' if dd==0 else 'residual'
                        if dd==0:assert validate(restore(0,info),meta)
                except Limit as e:status=str(e);st=[e.stats]
                out.writerow([name,i,d,mode,status,dd,round(perf_counter()-t,6),sum(s.get('probes',0) for s in st),sum(s.get('covered',0) for s in st),max([s.get('max_gain',0) for s in st] or [0]),sum(s.get('walsh_trials',0) for s in st),sum(s.get('walsh_applied',0) for s in st)]);sys.stdout.flush()
if __name__=='__main__':main()
