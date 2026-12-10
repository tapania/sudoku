"""Bounded-defect overlapping implicit clusters on previous Sudoku corpora."""
from implicit import *
from cycle import pair
from descent import descend
from geometry import *
from random import Random
from time import perf_counter

def load(line,metadata=False):
    grid=[int(c) if c not in '.0' else 0 for c in line.strip()];b=grid.count(0);rr=projection_close(b,candidates(3,grid),ALL);assert rr is not None
    _,gs,_=system(b,rr,False);af=affine_forms(len(rr),gs,[(j,) for j in range(len(rr))]);assert af is not None
    f,ids=compaction(af[0]);z,_=bucket_close(f,gs,len(ids));assert z is not None
    ff,rec,dd=z;gg=groups_live(ff,gs);seen=set();fs=[]
    for g in gg:
        k=tuple(sorted(ff[j] for j in g))
        if k not in seen:seen.add(k);fs.append(local_patterns(ff,g))
    return (fs,dd,(grid,rr,ff,gs)) if metadata else (fs,dd)

def validate(word,meta):
    grid,rr,ff,gs=meta;from fiberchart import val
    bits=[val(f,word) for f in ff];assert all(sum(bits[j] for j in g)==1 for g in gs)
    cells=[i for i,x in enumerate(grid) if not x];used={9*(i//9)+v-1 for i,v in enumerate(grid) if v};rd=[j for j in range(81) if j not in used];out=grid[:]
    for r,bit in zip(rr,bits):
        if bit:
            i=cells[r[0]];assert out[i]==0;out[i]=rd[r[1]]%9+1
    target=set(range(1,10));assert all(set(out[9*r:9*r+9])==target for r in range(9));assert all(set(out[c::9])==target for c in range(9));assert all({out[9*(3*r+i)+3*c+j] for i in range(3) for j in range(3)}==target for r in range(3) for c in range(3));assert all(not x or out[i]==x for i,x in enumerate(grid))
    return ''.join(map(str,out))

def windows(fs,d,cap=6,maxf=24,seeds=16,seed=1):
    R=Random(seed);n=len(fs);B=[b for b,w in fs];W=[[0]*n for _ in B]
    for i in range(n):
        for j in range(i):W[i][j]=W[j][i]=len(pair(B[i],B[j]))
    starts=list(range(n));R.shuffle(starts);seen=set()
    for i in starts[:seeds]:
        ids=[i];P={};k=0
        for x in B[i]:insert(P,x)
        remain=set(range(n))-{i};weight=W[i][:];tie=[R.random() for _ in B]
        while remain and len(ids)<maxf:
            best=None
            for j in remain:
                if not weight[j]:continue
                Q=dict(P);nr=sum(insert(Q,x)[0] for x in B[j]);inter=len(B[j])-nr;inc=inter-weight[j]
                if k+inc>cap:continue
                # Prefer dense overlap, then low defect cost. Randomized tie for alternative windows.
                score=(weight[j]-inc, -inc,inter,tie[j])
                if best is None or score>best[0]:best=(score,j,Q,inc)
            if best is None:break
            _,j,P,inc=best;k+=inc;ids.append(j);remain.remove(j)
            for v in remain:weight[v]=max(weight[v],W[j][v])
        key=tuple(sorted(ids))
        if len(ids)>1 and key not in seen:seen.add(key);yield [fs[j] for j in ids],len(P),k

def improve(fs,d,cap=6,maxf=24,seeds=16,rounds=3):
    info=dict(windows=0,limits=0,rankgain=0,work=0,largest_rank=0,largest_factors=0,charts=[])
    for rnd in range(rounds):
        if not fs:break
        P={};eq=[]
        for sub,rank,k in windows(fs,d,cap,maxf,seeds,519237+rnd):
            info['windows']+=1;info['largest_rank']=max(info['largest_rank'],rank);info['largest_factors']=max(info['largest_factors'],len(sub))
            try:a,s=implicit_hull(sub,d,cap=cap,workcap=100000)
            except Limit:info['limits']+=1;continue
            info['work']+=s['work']
            if a is None:return None,0,info
            for v,t in equations(a):
                ok,z=insert(P,v,t)
                if not ok and z:return None,0,info
        if not P:break
        for v,t in P.values():eq.append(([v],[t]))
        fs,d2,ch=affine_step(fs+eq,d);info['rankgain']+=d-d2;d=d2
        if ch is not None:info['charts'].append(ch)
        if fs is None:return None,0,info
        # Local propagation of affine reductions to fixpoint.
        while fs:
            fs,d2,ch=affine_step(fs,d);info['rankgain']+=d-d2;d=d2
            if ch is not None:info['charts'].append(ch)
            if fs is None:return None,0,info
            if ch is None:break
    return fs,d,info

def main(path):
    import argparse
    p=argparse.ArgumentParser();p.add_argument('path');p.add_argument('--seeds',type=int,default=16);p.add_argument('--cap',type=int,default=6);p.add_argument('--maxf',type=int,default=24);p.add_argument('--n',type=int,default=8);p.add_argument('--prefuse',type=int,default=64);a=p.parse_args()
    for i,line in enumerate(Path(a.path).read_text().splitlines()[:a.n]):
        fs,d=load(line);t=perf_counter();f,d1,_=descend(fs,d,cap=a.prefuse);assert f is not None
        f2,d2,st=improve(f,d1,a.cap,a.maxf,a.seeds);assert f2 is not None
        print(i,d,d1,d2,st['windows'],st['limits'],st['largest_rank'],st['largest_factors'],st['work'],round(perf_counter()-t,3),flush=True)
if __name__=='__main__':main(None)
