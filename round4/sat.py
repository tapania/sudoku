"""Transfer the defect backend to bounded-width CNF and affine-literal CNF (XNF).
A literal is (linear mask, affine constant); a clause is OR of literals.
Local allowed tables cost exponential in clause rank, not ambient dimension.
"""
from cycle import basis,tagged,reduce,sig,setup,count,witness
from descent import descend,restore
from random import Random

def factors(clauses,d,widthcap=12):
    out=[]
    for c in clauses:
        bs=basis(a for a,b in c)
        if len(bs)>widthcap:return None
        p=tagged(bs);ms=[reduce(p,a) for a,b in c];cs=sum(b<<i for i,(a,b) in enumerate(c))
        ws=[w for w in range(1<<len(bs)) if sig(ms,w)^cs]
        if len(ws)==1<<len(bs):continue
        out.append((bs,ws))
    return out

def solve(clauses,d,tablecap=64,rankcap=20):
    fs=factors(clauses,d)
    if fs is None:return None,None,{}
    fs,d2,info=descend(fs,d,cap=tablecap)
    if fs is None:return 0,None,info
    s=setup(fs,d2);c,r=count(s,cap=rankcap);info['effective']=r
    if c is None:return None,None,info
    w=restore(witness(s,cap=rankcap),info) if c else None
    if c:assert all(any(((a&w).bit_count()&1)^b for a,b in cl) for cl in clauses)
    return c,w,info

def test():
    R=Random(519236);stats=[]
    for mode in ('cnf','xnf'):
        gains=0;limits=0;solved=0;maxgain=0
        for k in range(500):
            d=R.randrange(1,10);cs=[]
            for _ in range(R.randrange(1,9)):
                c=[((1<<R.randrange(d)) if mode=='cnf' else R.randrange(1<<d),R.randrange(2)) for _ in range(R.randrange(1,4))];cs.append(c)
            e=sum(all(any(((a&w).bit_count()&1)^b for a,b in c) for c in cs) for w in range(1<<d))
            c,w,info=solve(cs,d,tablecap=32,rankcap=12)
            if c is None:limits+=1;continue
            assert c==e and (w is None)==(e==0);solved+=1
            if c:gains+=info['d']<d;maxgain=max(maxgain,d-info['d'])
        stats.append((mode,solved,limits,gains,maxgain))
    for s in stats:print('SAT transfer',s)
if __name__=='__main__':test()
