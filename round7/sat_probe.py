"""Seeded ordinary CNF and densely recharted XNF, independent exact DPLL counts.
Compare previous cycle contraction with packet/rectangle backends. Resource
limits are explicit; this is not a public competition benchmark."""
from colon import *
from pathlib import Path
import sys,csv
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'round4'));import cycle
from random import Random
from functools import lru_cache

def dpll(clauses,d):
    @lru_cache(None)
    def go(cs,free):
        if () in cs:return 0
        if not cs:return 1<<free.bit_count()
        lit=min(cs,key=len)[0]
        if len(min(cs,key=len))==1:choices=(lit,)
        else:choices=(lit,-lit)
        ans=0
        for l in choices:
            a=tuple(sorted(set(tuple(x for x in c if x!=-l) for c in cs if l not in c)))
            ans+=go(a,free&~(1<<(abs(l)-1)))
        return ans
    return go(tuple(sorted(set(tuple(sorted(c)) for c in clauses))),(1<<d)-1)

def main():
    R=Random(519272);out=csv.writer(sys.stdout);out.writerow(['kind','seed_index','d','clauses','reference','reference_seconds','mode','result','count','seconds','peak','boundary','work']);sys.stdout.flush()
    for i in range(12):
        d=(12,16,20)[i%3];m=2*d if i<6 else 4*d;cs=[]
        for _ in range(m):cs.append([v*(1 if R.randrange(2) else -1) for v in R.sample(range(1,d+1),3)])
        t=perf_counter();ref=dpll(cs,d);rt=perf_counter()-t
        mix=[(1<<j)|R.getrandbits(j) for j in range(d)]
        for kind,b in (('cnf',[1<<j for j in range(d)]),('xnf',mix)):
            fs=[]
            for cl in cs:
                forms=[b[abs(l)-1] for l in cl];bad=sum((l<0)<<j for j,l in enumerate(cl));fs.append((forms,[x for x in range(8) if x!=bad]))
            for mode in ('cycle','packets','packets_table'):
                t=perf_counter();c=None;s={};status='UNKNOWN'
                try:
                    if mode=='cycle':
                        z=cycle.setup(fs,d);c,r=cycle.count(z,cap=10);s={'boundary':z['kappa']};status='rank_cap' if c is None else 'exact'
                    else:
                        c,s=count_sep(fs,d,cap=128,workcap=100000,tablebits=10 if mode=='packets_table' else 0);status='exact'
                    if c is not None:assert c==ref,(cs,c,ref,kind)
                except Limit as e:status=str(e);s=e.stats
                out.writerow([kind,i,d,m,ref,round(rt,6),mode,status,c,round(perf_counter()-t,6),s.get('peak',''),s.get('boundary',''),s.get('work','')]);sys.stdout.flush()
if __name__=='__main__':main()
