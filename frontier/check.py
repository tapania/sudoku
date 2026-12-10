"""Independent checks of rank transport, modular lifts and Sudoku witnesses."""
import csv,itertools,random,sys
from pathlib import Path
import numpy as np
import box as m
from lift_rank import profile,matrix

def reference(p,limit=None):
    g=[int(x) if x not in '.0' else 0 for x in p];h=[0]*27;out=[]
    hs=[(i//9,9+i%9,18+(i//27)*3+(i%9)//3) for i in range(81)]
    for i,d in enumerate(g):
        if d:
            bit=1<<(d-1)
            if any(h[j]&bit for j in hs[i]):return []
            for j in hs[i]:h[j]|=bit
    def go():
        best=None
        for i,d in enumerate(g):
            if d:continue
            a,b,c=hs[i];r=511&~(h[a]|h[b]|h[c]);n=r.bit_count()
            if not n:return
            if best is None or n<best[0]:best=n,i,r
        if best is None:out.append(''.join(map(str,g)));return
        _,i,r=best
        while r:
            t=r&-r;r^=t;g[i]=t.bit_length()
            for j in hs[i]:h[j]^=t
            go()
            for j in hs[i]:h[j]^=t
            g[i]=0
            if limit is not None and len(out)>=limit:return
    go();return out

def weight(p,seed):
    rng=random.Random(seed);weights=np.array([[[rng.randrange(256) for _ in m.P] for side in range(2)] for e in range(9)],np.uint8)
    ans=1
    for i in range(3):
        for j in range(3):
            b=[[int(p[(3*i+r)*9+3*j+c])-1 for c in range(3)] for r in range(3)]
            u=m.PI[tuple(sum(1<<d for d in row) for row in b)];v=m.PI[tuple(sum(1<<b[r][c] for r in range(3)) for c in range(3))]
            ans=int(m.MT[ans,m.MT[weights[3*i+j,0,u],weights[3*i+j,1,v]]])
    return ans

def main():
    rng=np.random.default_rng(7633)
    a=matrix();u,v=m.box('.'*9);assert u.shape==(1680,42) and np.array_equal(m.mm(u,v.T,False),a)
    assert all(len(t)==56 for t in m.triples())
    assert profile(a,8)==[42,78,70,90,0,0,0,0]
    for _ in range(500):
        n,p=map(int,rng.integers(1,13,size=2))
        for mode,q in [(False,2),(True,256),(4,4),(8,8),(16,16),(256,256)]:
            a=rng.integers(0,q,(n,p),dtype=np.uint8);u,v=m.factor(a,mode);assert np.array_equal(m.mm(u,v,mode),a)
    for _ in range(100):
        a=np.array([[int(rng.integers(0,1<<30))<<40|int(rng.integers(0,1<<30)) for j in range(7)] for i in range(5)],dtype=object);q=1<<80;u,v=m.factor(a,q);assert np.array_equal(m.mm(u,v,q),a)
    print('500 x 6 + 100 big-integer matrix factorizations; box rank and modular profile passed',flush=True)
    for _ in range(200):
        ranks=list(map(int,rng.integers(1,5,9)))
        for mode,q in [(False,2),(True,256),(4,4),(8,8)]:
            ts=[rng.integers(0,q,tuple(ranks[e] for e in es),dtype=np.uint8) for es in m.ES]
            for ex in [-1,0,3]:
                value,*_=m.net(ts,ranks,mode,ex);a=np.array(1,np.uint8);ae=[]
                for i in range(6):
                    if i!=ex:a,ae=m.contract(a,ae,ts[i],m.ES[i],mode)
                if ex>=0:a=a.transpose([ae.index(x) for x in m.ES[ex]])
                assert np.array_equal(a,value)
    print('200 x 4 x 3 random tensor transport checks passed',flush=True)
    edge=Path(__file__).with_name('edges.tsv');cases=[p for name,p in (x.split('\t') for x in edge.read_text().splitlines())]
    base=cases[-1];rr=random.Random(7132)
    for _ in range(80):
        g=list(base)
        for i in rr.sample(range(81),rr.randrange(10,36)):g[i]='.'
        if rr.randrange(4)==0:
            i=rr.randrange(81);g[i]=str(rr.randrange(1,10))
        cases.append(''.join(g))
    hist={}
    for i,p in enumerate(cases):
        S=reference(p);hist[len(S)]=hist.get(len(S),0)+1
        for mode in [False,8,True,m.exact_modulus()]:
            value,g,*_=m.solve(p,mode,713+i)
            exp=len(S)% (mode if type(mode) is int else 2) if mode is not True else __import__('functools').reduce(int.__xor__,(weight(x,713+i) for x in S),0)
            assert value==exp,(i,mode,value,exp)
            assert not value or g in S
    print('84 Sudoku parity, mod8, exact count and GF256 checks:',hist,flush=True)
    if len(sys.argv)>1:
        root=Path(sys.argv[1]);here=Path(__file__).parent
        for f,r in [('final_original.csv','results/mrv.csv'),('final_te3.csv','discovery/te3_mrv.csv')]:
            a=list(csv.DictReader(open(here/f)));b={x['name']:x['solution'] for x in csv.DictReader(open(root/r))};assert len(a)==len(b) and all(x['value']=='1' and x['solution']==b[x['name']] for x in a)
        print('127 recorded solutions agree with repository MRV reference')
if __name__=='__main__':main()
