"""Cubic-seed polynomial descent for CNF and affine-literal CNF."""
from macaulay import descend_poly
from implicit import *
from sat import factors
from descent import restore
from random import Random
from time import perf_counter

def test():
    R=Random(519244);t=perf_counter();out=[]
    for mode in ('cnf','xnf'):
        gains=unsat=unique=0
        for k in range(600):
            d=R.randrange(1,11);cs=[]
            for _ in range(R.randrange(1,13)):
                c=[((1<<R.randrange(d)) if mode=='cnf' else R.randrange(1<<d),R.randrange(2)) for _ in range(R.randrange(1,4))];cs.append(c)
            valid=lambda w:all(any(((a&w).bit_count()&1)^b for a,b in c) for c in cs)
            ref=sum(valid(w) for w in range(1<<d));fs=factors(cs,d)
            f,d2,info=descend_poly(fs,d,3,rounds=10,saturate=True,cubic_seeds=True)
            got=0 if f is None else sum(all(sig(b,x) in w for b,w in f) for x in range(1<<d2));assert got==ref
            if f is not None and d2==0:assert valid(restore(0,info));unique+=1
            gains+=ref>0 and d2<d;unsat+=f is None
        out.append((mode,600,gains,unsat,unique))
    print('SAT cubic',out,'seconds',round(perf_counter()-t,3))
    # Planted rank-three XORs, written as ordinary 3-CNF clauses. Dense linear
    # equations can be hidden behind clauses, but recovered by local algebra.
    d=32;w=R.getrandbits(d);cs=[];p={}
    while len(p)<d:
        ii=R.sample(range(d),3);mask=sum(1<<j for j in ii);b=(mask&w).bit_count()&1
        if not insert(p,mask)[0]:continue
        for x in range(8):
            if x.bit_count()%2==b:continue
            cs.append([(1<<j,(x>>k)&1) for k,j in enumerate(ii)])
    f,d2,info=descend_poly(factors(cs,d),d,3,rounds=10,saturate=True,cubic_seeds=True);assert d2==0 and restore(0,info)==w
    print('planted XOR-in-3CNF',d,'variables',len(cs),'clauses ->',d2,'affine dimension')
if __name__=='__main__':test()
