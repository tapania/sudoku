"""Greedy invertible GF(2) shear changes minimize local-form Hamming weight.
Each transformation x_i := y_i + y_j is bijective, with explicit chart.
"""
from implicit import *

def sparsify(fs,d,steps=1000):
    if not fs:return fs,[2<<i for i in range(d)],0,0,0
    rows=[v for b,w in fs for v in b];cols=[0]*d
    for k,v in enumerate(rows):
        while v:
            h=(v&-v).bit_length()-1;v^=1<<h;cols[h]|=1<<k
    counts=[v.bit_count() for v in cols];before=sum(counts);chart=[2<<i for i in range(d)];n=0
    for _ in range(steps):
        best=(0,0,0)
        for i,v in enumerate(cols):
            c=counts[i]
            for j,u in enumerate(cols):
                if i==j:continue
                gain=2*(v&u).bit_count()-c
                if gain>best[0]:best=(gain,i,j)
        gain,i,j=best
        if not gain:break
        cols[j]^=cols[i];counts[j]-=gain;n+=1
        chart=[f^((1<<(j+1)) if f>>(i+1)&1 else 0) for f in chart]
    out=[];at=0
    for b,w in fs:
        bb=[]
        for v in b:
            bb.append(sum(((c>>at)&1)<<i for i,c in enumerate(cols)));at+=1
        out.append((bb,w))
    return out,chart,before,sum(counts),n

def test():
    from random import Random
    from descent import restore
    R=Random(519243)
    for _ in range(600):
        d=R.randrange(1,10);fs=[]
        for j in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        f,ch,a,b,n=sparsify(fs,d);assert a>=b
        allwords=set()
        for x in range(1<<d):
            y=restore(x,{'charts':[ch]});allwords.add(y)
            assert all(sig(bb,x)==sig(cc,y) for (bb,_),(cc,_) in zip(f,fs))
        assert len(allwords)==1<<d
    print('sparse chart 600 exhaustive bijection comparisons passed')
if __name__=='__main__':test()
