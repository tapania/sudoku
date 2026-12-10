"""2-adic phase truncation and sharp bounded-model detection."""
from itertools import combinations
from collections import defaultdict, Counter
from random import Random
from fiber import Phase,bits,gauss
from transport import Quadratic

def monomials(b):return [1<<i for i in range(b)]+[(1<<i)|(1<<j) for i,j in combinations(range(b),2)]
def amp(S,L):return sum((-1)**sum(x&s==s for s in L) for x in S)
def truncated(S,L,k):
    """Only conditioned counts with degree <=2(k-1); merge equal unions."""
    mod=1<<k;out={0:1};levels=[{0:1}]+[{} for _ in range(k-1)]
    for s in L:
        for j in reversed(range(1,k)):
            for x,c in levels[j-1].items():levels[j][x|s]=(levels[j].get(x|s,0)-2*c)%mod
    out=defaultdict(int)
    for lev in levels:
        for x,c in lev.items():out[x]=(out[x]+c)%mod
    return sum(c*sum(x&s==s for x in S) for s,c in out.items() if c)%mod

def min_valuation(S,b,k):
    """Minimum coefficient valuation truncated at k; finite differences imply
    it equals min valuation among all Boolean phase probes, truncated at k."""
    L=monomials(b);v=k
    for j in range(k):
        for J in combinations(L,j):
            mask=0
            for s in J:mask|=s
            c=sum(x&mask==mask for x in S)
            if c:v=min(v,j+(c&-c).bit_length()-1)
    return v

def test():
    rng=Random(892763);n=0
    for _ in range(1600):
        b=rng.randrange(1,8);S=rng.sample(range(1<<b),rng.randrange(1,1<<b));L=[s for s in monomials(b) if rng.getrandbits(1)];k=rng.randrange(1,5)
        assert truncated(S,L,k)==amp(S,L)%(1<<k);n+=1
    print(n,'truncated phase residue comparisons passed',flush=True)
    # Every nonempty subset of the 3-cube, every quadratic phase, k=1,2,3.
    b=3;L=monomials(b);q=1<<len(L);n=0;invisible=[]
    for s in range(1,1<<(1<<b)):
        S=list(bits(s));vals=[amp(S,[L[j] for j in bits(r)]) for r in range(q)]
        for k in (1,2,3):
            good=sum(a%(1<<k)!=0 for a in vals);v=min_valuation(S,b,k)
            assert (good==0)==(v==k)
            if v<k:assert good*(1<<v)>=q
            if len(S)<1<<(2*k-1):assert good*(1<<(k-1))>=q
            n+=1
            if k==2 and good==0:invisible.append(len(S))
    print(n,'exhaustive set/precision cases; mod4 invisible sizes',invisible,flush=True)
    for k in range(1,5):
        d=2*k-1;S=list(range(1<<d));L=monomials(d)
        assert min_valuation(S,d,k)==k
        for _ in range(100):
            Q=Phase(d,rng);assert gauss(0,[1<<i for i in range(d)],Q)%(1<<k)==0
    print('sharp affine cube counterexamples k=1..4 verified',flush=True)
    # Exact expected moments conditional on fixed free rank, with all remaining
    # coefficients randomized; compare analytic second and fourth moment formulas.
    for f,d,r,T in [(2,2,0,[0,1,3]),(2,2,2,[0,1,3]),(3,2,1,[0,1,3])]:
        n=f+d;rows=[0]*n
        for i in range(0,f-r,2):rows[i]|=1<<(i+1);rows[i+1]|=1<<i
        pairs=[(i,j) for i,j in combinations(range(n),2) if j>=f];s2=s4=total=0
        for l in range(1<<n):
            for b in range(1<<len(pairs)):
                R=rows[:]
                for z in bits(b):i,j=pairs[z];R[i]|=1<<j;R[j]|=1<<i
                Q=Quadratic(n,0,l,R);P,C,p,_=Q.integrate(f)
                A=(1<<p)*sum((-1)**P.q(y) for y in T if all((row&y).bit_count()%2==v for row,v in C));s2+=A*A;s4+=A**4;total+=1
        m=len(T);assert s2==total*(1<<f)*m;assert s4==total*(1<<(2*f))*((1<<r)*m+3*m*(m-1))
        print('conditional phase distribution',f,d,r,'exact seeds',total,'relative variance',s4/total/(s2/total)**2-1,flush=True)
if __name__=='__main__':test()
