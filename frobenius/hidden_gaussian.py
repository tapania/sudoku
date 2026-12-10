"""A family with high raw conductor but exactly quadratic aggregate logarithm."""
from frobenius import *
from itertools import combinations

def run(n):
    rng=Random(n);edges=list(combinations(range(n),2));rng.shuffle(edges);assert len(edges)%2==0
    start=perf_counter();L=set();count=0;terms=0
    for k in range(0,len(edges),2):
        e,f=edges[k:k+2];others=list(set(range(n))-set(e)-set(f));cube=sum(1<<j for j in rng.sample(others,3))
        for edge in [e,f]:
            mask=sum(1<<j for j in edge);d=jet(exp_log({mask,cube}))
            assert len(d)==21 and affine_basis(d) is None
            recovered=unit_log(jet(d));assert recovered=={mask,cube}
            L^=recovered;count+=1;terms+=len(d)
    t1=perf_counter();assert len(L)==len(edges) and all(x.bit_count()==2 for x in L)
    ans,h,_=log_count(n,L,(1<<n)-1);assert ans==1 and h==0
    print(f'{n},{count},{terms},{n-5},{len(L)},{ans},{t1-start:.9f},{perf_counter()-t1:.9f}')
if __name__=='__main__':
    print('dimension,factors,explicit_terms,raw_cut_lower_bound,quadratic_terms,parity,log_seconds,det_seconds')
    for n in (16,32,64,80,160):run(n)
