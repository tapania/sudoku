"""Count all balanced occupancy masks, without constructing any Sudoku solutions."""
from collections import Counter
from itertools import combinations
from math import comb,log2
from time import perf_counter

def bands(n,k):
    s=n*n;base=1<<(3*n).bit_length();stride=base.bit_length()-1
    rows=[sum(1<<(stride*j) for j in c) for c in combinations(range(s),k)]
    h={0:1}
    for _ in range(n):
        g=Counter()
        for a,w in h.items():
            for b in rows:g[a+b]+=w
        h=g
    return {a:w for a,w in h.items() if all(sum((a>>(stride*(t*n+j)))&(base-1) for j in range(n))==k for t in range(n))},stride

def masks9(k):
    h,stride=bands(3,k);t=sum(k<<(stride*j) for j in range(9))
    # Packed digits add without carry (base > 9), so integer equality is
    # equivalent to nine exact column constraints.
    return sum(u*v*h.get(t-a-b,0) for a,u in h.items() for b,v in h.items()),sum(h.values()),len(h)

if __name__=='__main__':
    print('k,bands,signatures,row_box_bound,exact_balanced,log2_exact')
    for k in range(5):
        st=perf_counter();v,h,z=masks9(k);print(k,h,z,h**3,v,log2(v),sep=',',flush=True)
