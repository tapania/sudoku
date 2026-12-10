"""Weighted Frobenius, random augmentation-zero gauges and exact failure modes."""
from random import Random
from itertools import product
from shared import mul, powf

def add(a,b):
    z=a.copy()
    for k,v in b.items():
        z[k]=z.get(k,0)^v
        if not z[k]:del z[k]
    return z

def conv(a,b):
    z={}
    for x,u in a.items():
        for y,v in b.items():
            c=x^y;z[c]=z.get(c,0)^mul(u,v)
    return {k:v for k,v in z.items() if v}

def aug(a):
    s=0
    for v in a.values():s^=v
    return s

def weighted_coeff(ds,ws,t):
    p={0:1}
    for d,w in zip(ds,ws):
        q={}
        for x,a in zip(d,w):q[x]=q.get(x,0)^a
        p=conv(p,q)
    return p.get(t,0)

def labels(ds,t):
    return [s for s in product(*(range(len(d)) for d in ds)) if xor_all(d[j] for d,j in zip(ds,s))==t]

def xor_all(xs):
    z=0
    for x in xs:z^=x
    return z

def restricted_poly(solutions,ns,constrained):
    # anchor 0 substituted by sum of all other coordinate variables.
    support=set()
    for s in solutions:
        opts=[range(1,n) if flag and j==0 else [j] for j,n,flag in zip(s,ns,constrained)]
        for t in product(*opts):
            if t in support:support.remove(t)
            else:support.add(t)
    return support

def eval_poly(support,ws):
    z=0
    for t in support:
        a=1
        for w,j in zip(ws,t):a=mul(a,w[j])
        z^=a
    return z

def main():
    rng=Random(319922)
    for _ in range(3000):
        a={x:rng.randrange(1,65536) for x in rng.sample(range(32),rng.randrange(1,10))}
        b={x:rng.randrange(1,65536) for x in rng.sample(range(32),rng.randrange(1,10))}
        c={x:rng.randrange(1,65536) for x in rng.sample(range(32),rng.randrange(1,5))}
        sq=mul(aug(a),aug(a));scalar={0:sq} if sq else {}
        assert conv(a,a)==scalar
        assert conv(a,b)==add(conv(a,add(b,conv(c,a))),conv(c,scalar))
    print('3000 weighted Frobenius square and corrected gauge identities matched')
    sat=unique=multi=lost_unique=lost_multi=miss=zero_squares=0
    for _ in range(3000):
        ds=[rng.sample(range(16),rng.randrange(2,6)) for _ in range(rng.randrange(1,6))];t=rng.randrange(16)
        ref=labels(ds,t);ns=list(map(len,ds));flags=[rng.choice([True,False]) for d in ds]
        w=[[rng.randrange(65536) for _ in d] for d in ds];full=weighted_coeff(ds,w,t)
        assert full==eval_poly(ref,w)
        for i,flag in enumerate(flags):
            if flag:
                w[i][0]=xor_all(w[i][1:]);zero_squares+=1
        poly=restricted_poly(ref,ns,flags);z=weighted_coeff(ds,w,t)
        assert z==eval_poly(poly,w)
        if ref:
            sat+=1;unique+=len(ref)==1;multi+=len(ref)>1
            lost_unique+=len(ref)==1 and not poly;lost_multi+=len(ref)>1 and not poly
            miss+=bool(poly) and not z
        else:assert not poly and not z
    assert lost_unique==0
    print(f'3000 gauge-compatible random probes: SAT={sat}, unique={unique}, multi={multi}, identically lost unique={lost_unique}, identically lost multi={lost_multi}, nonzero restricted polynomial random misses={miss}, square-zero weighted factors={zero_squares}')
    ds=[[0,1],[0,1]];ref=labels(ds,0)
    assert len(ref)==2 and not restricted_poly(ref,[2,2],[True,True])
    assert restricted_poly(ref,[2,2],[True,False])
    print('explicit two-solution obstruction: both augmentations zero forces cancellation; freeing either mode restores nonzero polynomial')
if __name__=='__main__':main()
