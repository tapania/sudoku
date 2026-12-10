"""Coordinate-invariant direct-sum factor decomposition.
Matroid dependencies join factor owners. Components span independent summands,
so counts multiply and witnesses glue by a single affine solve.
"""
from pair_slice import *
from collections import defaultdict

def components(fs,d):
    n=len(fs);parent=list(range(n));p={};bs=[];owner=[];coords=[]
    def find(i):
        while i!=parent[i]:parent[i]=parent[parent[i]];i=parent[i]
        return i
    def union(a,b):
        a=find(a);b=find(b)
        if a!=b:parent[b]=a
    for i,(b,w) in enumerate(fs):
        c=[]
        for v in b:
            ok,z=insert(p,v,1<<len(bs))
            if ok:z=1<<len(bs);bs.append(v);owner.append(i)
            else:
                # insert was passed a fresh tag for the dependent row. Remove it.
                z^=1<<len(bs)
                x=z
                while x:
                    j=(x&-x).bit_length()-1;x^=1<<j;union(i,owner[j])
            c.append(z)
        coords.append(c)
    groups=defaultdict(list);owned=defaultdict(list)
    for i in range(n):groups[find(i)].append(i)
    for i,o in enumerate(owner):owned[find(o)].append(i)
    out=[]
    for g,ids in groups.items():
        js=owned[g];mask=sum(1<<j for j in js);assert all(not (v&~mask) for i in ids for v in coords[i]);index={j:k for k,j in enumerate(js)}
        f=[]
        for i in ids:
            b=[sum(1<<index[j] for j in js if v>>j&1) for v in coords[i]];f.append((b,fs[i][1]))
        out.append(([bs[j] for j in js],f))
    return out,d-len(bs)

def capped_components(fs,d,K=2,cap=128,enumcap=20,maxpairs=400):
    parts,free=components(fs,d);n=min(K,1<<free);equations=[];stats=[];unknown=False
    for b,f in parts:
        k=len(b);dd=k;t=perf_counter();ans=None;w=None
        if k<=cap:
            a,dd,info=descend_pair(f,k,maxpairs=maxpairs)
            if a is None:return 0,None,stats
            if dd<=enumcap:
                ans=0
                for x in range(1<<dd):
                    if all(sig(bs,x) in ws for bs,ws in a):
                        ans+=1
                        if w is None:w=restore(x,info)
                        if ans>=K:break
                if not ans:return 0,None,stats
        stats.append((k,dd,ans,perf_counter()-t))
        if ans is None:unknown=True;continue
        n=min(K,n*ans);equations.extend((a,(w>>i)&1) for i,a in enumerate(b))
    if unknown:return None,None,stats
    p={}
    for v,t in equations:assert insert(p,v,t)[0]
    x=0
    for h,(v,t) in sorted(p.items()):x|=(t^((v&x).bit_count()&1))<<h
    assert all(sig(b,x) in w for b,w in fs)
    return n,x,stats

def test():
    from random import Random
    R=Random(519252);n=0;t=perf_counter()
    for k in range(800):
        d=R.randrange(1,11);fs=[]
        for _ in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)];c,w,st=capped_components(fs,d)
        assert c==min(2,len(ref)) and (w is None)==(not ref) and (w is None or w in ref);n+=1
    print('components',n,'exhaustive capped count/witness comparisons passed',round(perf_counter()-t,3),'seconds')
    # Dense invertible coordinate change hides 128 independent 4-bit NAND cycles.
    d=512;mix=[(1<<j)|R.getrandbits(j) for j in range(d)];fs=[]
    for i in range(128):
        for j in range(4):fs.append(([mix[4*i+j],mix[4*i+(j+1)%4]],[0,1,2]))
    p,free=components(fs,d);assert len(p)==128 and free==0 and all(len(b)==4 for b,f in p)
    c,w,st=capped_components(fs,d);assert c==2 and all(sig(b,w) in ws for b,ws in fs)
    print('dense hidden components: d=512, 128 components of dimension 4, valid capped count and witness')
if __name__=='__main__':test()
