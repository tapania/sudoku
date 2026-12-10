"""Solution-label moment ladder; generic exact finite tests."""
from itertools import product, combinations
from random import Random
from collections import defaultdict

def moments(labels,n,k):
    """All positive Boolean moments up to degree k, by GF(2) XOR."""
    out=set()
    for x in labels:
        bits=[i for i in range(n) if x>>i&1]
        for d in range(min(k,len(bits))+1):
            for I in combinations(bits,d):
                s=sum(1<<i for i in I)
                if s in out:out.remove(s)
                else:out.add(s)
    return out

def tagged_count(domains,target):
    """One group-algebra product in dual numbers: parity and XOR of labels.
    Each domain entry is (occupancy, unique choice tag). Tags use disjoint
    blocks across factors, so a tuple's label is the XOR of its tags."""
    p={0:(1,0)}
    for d in domains:
        q=defaultdict(lambda:(0,0))
        for s,(b,m) in p.items():
            for x,tag in d:
                c,v=q[s^x];q[s^x]=(c^b,v^m^(tag if b else 0))
        p={s:v for s,v in q.items() if v!=(0,0)}
    return p.get(target,(0,0))

def xor(xs):
    z=0
    for x in xs:z^=x
    return z

def tests():
    # Exhaustively enumerate all Boolean subsets in dimensions <=4.
    cases=0
    for n in range(5):
        for mask in range(1,1<<(1<<n)):
            labels=[x for x in range(1<<n) if mask>>x&1]
            k=len(labels).bit_length()-1
            assert moments(labels,n,k), (labels,k)
            cases+=1
    rng=Random(17017)
    for _ in range(2000):
        n=rng.randrange(1,7);offset=0;ds=[]
        for j in range(rng.randrange(1,6)):
            d=[]
            for x in rng.sample(range(1<<n),rng.randrange(1,min(6,1<<n)+1)):
                d.append((x,1<<offset));offset+=1
            ds.append(d)
        target=rng.randrange(1<<n)
        labels=[xor(t for _,t in c) for c in product(*ds) if xor(x for x,_ in c)==target]
        assert len(set(labels))==len(labels)
        assert tagged_count(ds,target)==(len(labels)%2,xor(labels))
        if labels:
            k=len(labels).bit_length()-1
            m=moments(labels,offset,k)
            assert m
            q=min(m,key=lambda s:(s.bit_count(),s))
            assert sum(x&q==q for x in labels)%2==1
    # Sharpness: full Boolean cube has no nonzero moment below its dimension.
    for d in range(9):
        labels=list(range(1<<d))
        if d:assert not moments(labels,d,d-1)
        assert moments(labels,d,d)=={(1<<d)-1}
    print(f'{cases} exhaustive nonempty Boolean subsets, 2000 tagged XOR cases, sharp cubes d=0..8: passed')

if __name__=='__main__':tests()
