"""Boolean ideal certificates, i.e. static degree-bounded Nullstellensatz over GF(2).
Full-degree completeness is tested, not claimed polynomial-time.
"""
from itertools import combinations
from random import Random
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'dual'))
from dual import Basis,bits

def mul(f,g):
    z=0
    for a in bits(f):
        for b in bits(g):z^=1<<(a|b)
    return z

def evaluate(f,x):return sum(a&x==a for a in bits(f))&1

def clause_violation(cl):
    f=1
    for l in cl:
        x=1<<(1<<(abs(l)-1));f=mul(f, x^1 if l>0 else x)
    return f

def monomials(n,d):
    for k in range(d+1):
        for J in combinations(range(n),k):yield sum(1<<j for j in J)

def closure(n,fs,d):
    # Compact column indices, avoids 2^n-bit integer exponents in d-bounded rows.
    mons=list(monomials(n,d));idx={a:i for i,a in enumerate(mons)};B=Basis()
    for f in fs:
        terms=list(bits(f))
        # Only monomials of degree <=d used as multipliers. Include any
        # product whose actual degree is <=d, after cancellation.
        for a in mons:
            out=set()
            for b in terms:
                c=a|b
                if c in out:out.remove(c)
                else:out.add(c)
            if all(c in idx for c in out):B.add(sum(1<<idx[c] for c in out))
    return B,idx

def test():
    rng=Random(62126);checks=0;refutations=0;hist={};partial=0
    for _ in range(500):
        n=rng.randrange(2,7);cls=[[(j+1)*rng.choice([-1,1]) for j in rng.sample(range(n),min(n,3))] for k in range(rng.randrange(1,4*n+1))];fs=list(map(clause_violation,cls));S=[x for x in range(1<<n) if all(not evaluate(f,x) for f in fs)];B,idx=closure(n,fs,n)
        assert len(B)==(1<<n)-len(S)
        for j in range(10):
            f=rng.getrandbits(1<<n);z=sum(1<<idx[a] for a in bits(f));assert (B.reduce(z)==0)==all(not evaluate(f,x) for x in S);checks+=1
        for d in range(1,n+1):
            R,I=closure(n,fs,d);found=not R.reduce(1)
            assert not found or not S
            if found:hist[d]=hist.get(d,0)+1;refutations+=1;break
        if len(S)==1:
            # Unit certificates from the same ideal, without querying SAT for each bit.
            for d in range(1,n+1):
                R,I=closure(n,fs,d)
                count=sum(not R.reduce((1<<I[1<<i])^((S[0]>>i)&1)) for i in range(n))
                if count==n:partial+=1;break
    print('full ideal dimensions',500,'arbitrary dependency comparisons',checks)
    print('UNSAT refutations by least tested degree',hist,'total',refutations,'unique full bit certificates',partial)
if __name__=='__main__':test()
