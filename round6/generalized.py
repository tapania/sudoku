"""Seeded generalized Sudoku controls. Independent exact-cover search gives
capped reference counts; affine residual counted exhaustively only if small."""
from pair_slice import *
from probe import *
from random import Random
import csv

def load_general(n,grid):
    b=grid.count(0);rr=projection_close(b,candidates(n,grid),ALL)
    if rr is None:return None,0,None
    _,gs,_=system(b,rr,False);af=affine_forms(len(rr),gs,[(j,) for j in range(len(rr))]);assert af is not None
    f,ids=compaction(af[0]);z,_=bucket_close(f,gs,len(ids));assert z is not None
    ff,rec,dd=z;gg=groups_live(ff,gs);seen=set();fs=[]
    for g in gg:
        k=tuple(sorted(ff[j] for j in g))
        if k not in seen:seen.add(k);fs.append(local_patterns(ff,g))
    return fs,dd,(grid,rr,ff,gs)

def valid_general(n,x,meta):
    grid,rr,ff,gs=meta;from fiberchart import val
    s=n*n;bits=[val(f,x) for f in ff];assert all(sum(bits[j] for j in g)==1 for g in gs)
    cells=[i for i,v in enumerate(grid) if not v];used={s*(i//s)+v-1 for i,v in enumerate(grid) if v};rd=[j for j in range(s*s) if j not in used];out=grid[:]
    for r,bit in zip(rr,bits):
        if bit:i=cells[r[0]];assert not out[i];out[i]=rd[r[1]]%s+1
    target=set(range(1,s+1));assert all(set(out[s*r:s*r+s])==target for r in range(s));assert all(set(out[c::s])==target for c in range(s));assert all({out[s*(n*r+i)+n*c+j] for i in range(n) for j in range(n)}==target for r in range(n) for c in range(n));assert all(not v or v==out[i] for i,v in enumerate(grid));return out

def reference(n,grid,K=2,nodecap=100000):
    b=grid.count(0);rows=candidates(n,grid)
    if rows is None:return 0,0
    gs=[0]*(4*b);im=[]
    for i,r in enumerate(rows):
        z=tuple(j*b+v for j,v in enumerate(r));im.append(z)
        for g in z:gs[g]|=1<<i
    masks=[sum(1<<g for g in z) for z in im];conf=[]
    for z in im:
        a=0
        for g in z:a|=gs[g]
        conf.append(a)
    nodes=0
    def go(active,req,K):
        nonlocal nodes;nodes+=1
        if nodes>nodecap:raise Limit()
        if not req:return 1
        r=req;best=None
        while r:
            h=(r&-r).bit_length()-1;r^=1<<h;a=gs[h]&active;k=a.bit_count()
            if not k:return 0
            if best is None or k<best[0]:best=k,a
            if k==1:break
        a=best[1];total=0
        while a:
            i=(a&-a).bit_length()-1;a^=1<<i;total+=go(active&~conf[i],req&~masks[i],K-total)
            if total>=K:break
        return total
    try:return go((1<<len(rows))-1,(1<<(4*b))-1,K),nodes
    except Limit:return None,nodes

def main():
    R=Random(519251);out=csv.writer(sys.stdout);out.writerow(['side','seed_index','clue_fraction','clues','d','d_after','reference_capped','reference_nodes','reduced_capped','seconds','status']);sys.stdout.flush()
    for n in (4,5):
        s=n*n
        for i in range(12 if n==4 else 5):
            ds=list(range(1,s+1));R.shuffle(ds);sol=[ds[(r*n+r//n+c)%s] for r in range(s) for c in range(s)];frac=(.45,.50,.55,.60)[i%4];g=[v if R.random()<frac else 0 for v in sol]
            ref,nodes=reference(n,g);t=perf_counter();f,d,meta=load_general(n,g);assert f is not None;dd=d;actual=None;status='dimension_cap';dt=0
            if d<=128:
                z,dd,info=descend_pair(f,d,maxpairs=400);assert z is not None
                if dd<=20:
                    actual=0
                    for x in range(1<<dd):
                        if all(sig(b,x) in w for b,w in z):valid_general(n,restore(x,info),meta);actual+=1
                        if actual==2:break
                    assert ref is None or actual==ref;status='exact_capped'
                else:status='residual'
            dt=perf_counter()-t
            out.writerow([s,i,frac,sum(bool(x) for x in g),d,dd,ref,nodes,actual,round(dt,6),status]);sys.stdout.flush()
if __name__=='__main__':main()
