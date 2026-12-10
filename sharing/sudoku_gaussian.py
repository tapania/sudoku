"""Probe whether clean Gaussian integration is reached on real Sudoku factors.
This deliberately samples conditional instances, not a held-out solver benchmark.
"""
from pathlib import Path
import sys,csv
from random import Random
from time import perf_counter
root=Path(__file__).resolve().parents[1]
# In repo the legacy and frobenius directories are siblings; optional local layout.
for p in (root/'legacy',root/'frobenius',root,root/'shtuka_frobenius'):
    sys.path.insert(0,str(p))
import frobenius as f
from shtuka_sudoku import init,unary,ALL
from gaussian import eval2,ref2
from shared import bits

def matrix(n,L,t):
    t^=sum(s for s in L if s.bit_count()==1)
    a=[0 if t>>i&1 else 1<<i for i in range(n)]
    for s in L:
        if s.bit_count()==2:
            i,j=bits(s);a[i]|=1<<j;a[j]|=1<<i
    return a,[s for s in L if s.bit_count()>2]

def sample(puzzles,ref):
    rng=Random(90203);answers={x['name']:x['solution'] for x in csv.DictReader(open(ref))}
    stats={};out=[]
    def add(k):stats[k]=stats.get(k,0)+1
    for line in open(puzzles):
        name,p=line.strip().split('\t');ts=unary(init(p));g=answers[name];truth=[sum(1<<j for j,x in enumerate(g) if x==str(i+1)) for i in range(9)]
        for _ in range(32):
            add('attempts');chosen=rng.sample(range(9),rng.choice((2,3,4)));used=0;ok=True;selected={}
            # Half condition on true templates; half on random mutually disjoint templates.
            real=rng.randrange(2)==0
            for i in chosen:
                d=[t for t in ts[i] if not t&used]
                if not d:ok=False;break
                t=truth[i] if real else rng.choice(d);used|=t;selected[i]=t
                real=real and t==truth[i] # stays false for random mode, truth checked below
            if not ok:add('empty_choice');continue
            remaining=[i for i in range(9) if i not in chosen];ds=[[t for t in ts[i] if not t&used] for i in remaining]
            if any(not d for d in ds):add('empty_domain');continue
            expected=all(t==truth[i] for i,t in selected.items())
            ds,t,_=f.descent(ds,ALL^used,shift_cap=4096)
            if any(not d for d in ds):assert not expected;add('zero_descent');continue
            if not ds:assert (t==0)==expected;add('scalar_descent');continue
            cs,t,r=f.coordinates(ds,t)
            if cs is None:assert not expected;add('affine_zero');continue
            if any(len(d)%2==0 for d in cs):add('even_residual');continue
            if r>12:add('rank_limit');continue
            add('log_reached');st=perf_counter();L=f.xor_set(s for d in cs for s in f.unit_log(f.jet(d)));a,high=matrix(r,L,t);out0=eval2(a,high);elapsed=perf_counter()-st
            assert out0[0]==ref2(a,high)==expected
            W=0
            for h in high:W|=h
            out.append((name,r,len(high),W.bit_count(),out0[1],out0[2],out0[3],out0[0],elapsed))
            if out0[1]<r:add('compressed')
            if not high:add('quadratic')
    print(stats)
    print('name,rank,high_terms,defect_support,compressed_dim,clean_nullity,states,parity,seconds')
    for x in out:print(','.join(map(str,x)))
if __name__=='__main__':sample(*sys.argv[1:])
