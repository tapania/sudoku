"""Signed affine defects, with 2-adic filtration and exact phase evaluation."""
from fiber import Phase,bits,xor,hull,propagate,fiber,gauss,split_flat,reference,templates,domains,insert
from transport import periods
from random import Random
from collections import Counter
from time import perf_counter
from itertools import product
import sys

def flat(a,B):
    s=[a]
    for b in B:s += [x^b for x in s]
    return s

def descent(ds,t,w,Q,precision=None,cap=1000,punctures=True):
    """Evaluate signed amplitude, or exact residue mod 2^precision; LIMIT is None."""
    mod=None if precision is None else 1<<precision;stats=Counter();memo={}
    def go(ds):
        stats['nodes']+=1
        if stats['nodes']>cap:raise OverflowError
        ds=propagate(ds,t)
        if ds is None:stats['contradictions']+=1;return 0
        key=tuple(tuple(sorted(d)) for d in ds)
        if key in memo:stats['hits']+=1;return memo[key]
        f=fiber(ds,t,w)
        if f is None:stats['contradictions']+=1;return 0
        a,B,H=f
        non=[i for i,d in enumerate(ds) if len(d)!=1<<len(H[i][1])]
        if mod is not None:
            # Product periods intersected with conservation: disjoint labels make
            # dimension = sum local ranks - rank of combined occupancy image.
            k=0;I={}
            for i,d in enumerate(ds):
                hs=H[i][1] if i not in non else periods(d,128).values()
                for h in hs:k+=1;insert(I,h)
            if k-len(I)>=2*precision-1:
                stats['valuation_prunes']+=1;memo[key]=0;return 0
        if not non:
            stats['gauss']+=1;stats['integrated_dim']+=len(B)
            if precision==1:ans=int(not B) # modulo 2 all phases equal one
            else:ans=gauss(a,B,Q)
        else:
            # Dense local domains have a smaller *negative* defect than their support.
            choices=[( (1<<len(H[i][1]))-len(ds[i]),i) for i in non if (1<<len(H[i][1]))<2*len(ds[i])]
            if punctures and choices:
                _,i=min(choices);A=tuple(flat(*H[i]));holes=tuple(sorted(set(A)-set(ds[i])));assert 0<len(holes)<len(ds[i]);stats['punctures']+=1
                ans=go(ds[:i]+[A]+ds[i+1:])-go(ds[:i]+[holes]+ds[i+1:])
            else:
                i=min(non,key=lambda j:len(ds[j]));L,R=split_flat(ds[i]);stats['splits']+=1
                ans=go(ds[:i]+[L]+ds[i+1:])+go(ds[:i]+[R]+ds[i+1:])
        if mod is not None:ans%=mod
        memo[key]=ans;return ans
    try:return go(list(map(tuple,ds))),stats
    except OverflowError:return None,stats

def tests():
    rng=Random(8924);st=Counter()
    for _ in range(1600):
        w=rng.randrange(1,6);m=rng.randrange(1,5);ds=[tuple(rng.sample(range(1<<w),rng.randrange(1,min(9,1<<w)+1))) for _ in range(m)];t=rng.randrange(1<<w);Q=Phase(w*m,rng);ref=reference(ds,t,w,Q)
        for k in (None,1,2,3):
            a,s=descent(ds,t,w,Q,k,cap=10000);assert a==(ref if k is None else ref%(1<<k)),(ds,t,a,ref,k,s);st.update(s)
    print('6400 signed/residue oracle tests matched enumeration; counters',dict(st),flush=True)
    # Three allowed states out of four on each pair; no need to expand 3^n solutions.
    # Product of punctured affine flats has a signed expansion; mod2 filter removes
    # any term with positive surviving affine dimension. General exact phase still hard.

def sudoku(path,refpath,limit,mode):
    import csv
    rng=Random(3313);T=templates(3);refs={r['name']:r['solution'] for r in csv.DictReader(open(refpath))}
    print('name,status,seconds,nodes,splits,punctures,gauss,valuation_prunes,hits',flush=True)
    for line in open(path):
        name,p=line.strip().split('\t');ds=domains(p,T);Q=Phase(729,rng);st=perf_counter();a,s=descent(ds,(1<<81)-1,81,Q,precision=1 if mode!='exact' else None,cap=limit,punctures=mode!='split');dt=perf_counter()-st
        if a is not None:
            x=sum(1<<(81*(int(c)-1)+j) for j,c in enumerate(refs[name]));assert a==(1 if mode!='exact' else (-1)**Q.q(x)),(name,a,s)
        print(name,'OK' if a is not None else 'LIMIT',f'{dt:.6f}',*(s[k] for k in ('nodes','splits','punctures','gauss','valuation_prunes','hits')),sep=',',flush=True)
if __name__=='__main__':
    if len(sys.argv)==5:sudoku(sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4])
    else:tests()
