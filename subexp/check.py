from subexp import *
from random import Random
from time import perf_counter
from itertools import combinations
from collections import defaultdict
rng=Random(90287)

def all_packs(C):
    groups=defaultdict(list)
    def go(x,S,start):
        groups[x].append(S)
        for i in range(start,C.M):
            if not x&C.rows[i]:go(x|C.rows[i],S+(i,),i+1)
    go(0,(),0)
    return {x:sorted(ss) for x,ss in groups.items()}

start=perf_counter();ck=0;iec=0;cont=0
for _ in range(240):
    b=rng.randrange(1,5);allrows=[sum(1<<(j*b+a) for j,a in enumerate(t)) for t in product(range(b),repeat=4)]
    rng.shuffle(allrows);C=Cover(4*b,allrows[:rng.randrange(1,min(19,len(allrows))+1)])
    ref=all_packs(C)
    for X,ss in ref.items():
        assert C.count(X)==len(ss)
        if rng.randrange(6)==0:
            assert C.count_ie(X)==len(ss);iec+=1
        for K in (1,2,3):
            for i,S in enumerate(ss):
                assert C.canonical(S,K)==(i<K);ck+=1
    for K in (1,2,3):
        ell=min(2,b);small=set(C.small(ell,K));assert small=={s for ss in ref.values() for s in ss[:K] if len(s)<=ell}
        d=1
        while d**ell<=len(small):d+=1
        cs=list(C.containers(ell,K,d,cache=True));
        assert all(any(set(S)<=set(c) for c in cs) for ss in ref.values() for S in ss[:K]);cont+=1
        assert len(cs)<d**ell and all(len(c)<2*ell*d for c in cs)
print('240 random 4-partite hypergraphs:',ck,'top-K membership comparisons,',iec,'signed inclusion-exclusion checks,',cont,'container cover checks; seconds',round(perf_counter()-start,3))

# Genuine container branching. Complete 3x3x3x3 product, all 81 rows.
b=3;rows=[sum(1<<(j*b+a) for j,a in enumerate(t)) for t in product(range(b),repeat=4)];C=Cover(4*b,rows);ref=all_packs(C)
for K in (1,2,5):
    ell=2;small=list(C.small(ell,K));d=1+isqrt(len(small));stats={};t=perf_counter();cs=list(C.containers(ell,K,d,True,stats));
    assert all(any(set(S)<=set(c) for c in cs) for ss in ref.values() for S in ss[:K]);
    print('nontrivial containers',K,'small',len(small),'full covers',len(ref[C.full]),stats,'seconds',round(perf_counter()-t,4))
# Exercise streaming mode without cache, actual nontrivial branching.
t=perf_counter();stats={};cs2=list(C.containers(2,1,1+isqrt(len(list(C.small(2,1)))),False,stats));assert all(any(set(s)<=set(c) for c in cs2) for ss in ref.values() for s in ss[:1]);print('streaming nontrivial containers',stats,'seconds',round(perf_counter()-t,4))

# Independently enumerate small Sudoku solutions by row permutations, not cover.
perms=list(__import__('itertools').permutations(range(1,5)));grids=[]
for rr in product(perms,repeat=4):
    if any(len({rr[r][c] for r in range(4)})<4 for c in range(4)):continue
    if any(len({rr[r][c] for r in range(i,i+2) for c in range(j,j+2)})<4 for i in (0,2) for j in (0,2)):continue
    grids.append(sum(rr,()))
assert len(grids)==288
counts=defaultdict(int);start=perf_counter()
for t in range(200):
    g=list(rng.choice(grids));g=[a if rng.random()<0.45 else 0 for a in g]
    if t%5==0:g[rng.randrange(16)]=rng.randrange(1,5)
    true=[x for x in grids if all(not a or a==b for a,b in zip(g,x))];counts[min(2,len(true))]+=1
    for K in (1,2,5):
        out=solve(2,g,K,1);assert len(out)==min(K,len(true)) and all(x in true for x in out)
print('200 independently enumerated 4x4 puzzles, 600 capped solves',dict(counts),'seconds',round(perf_counter()-start,3))

# Encode all solutions of small graphs exactly (no multiplicity from the encoding).
start=perf_counter();nw=0;nprof=0
for t in range(160):
    b=rng.randrange(1,4);rr=[sum(1<<(j*b+a) for j,a in enumerate(x)) for x in product(range(b),repeat=4)];rng.shuffle(rr);rr=rr[:rng.randrange(1,min(12,len(rr))+1)]
    true=set(exact_covers(4*b,rr));
    for z in range(1,min(b,2)+1):
        B=BlockCSP(b,rr,z);out=[]
        for p in B.profiles():
            nprof+=1;w,o,scopes,N=B.layout(p);assert sum(map(len,scopes))<=4*N
            for s in B.reference(p):
                x=B.encode(p,s);assert B.chosen(p,x)==s and all(B.check_group(p,g,x) for g in range(len(scopes)));nw+=1;out.append(s)
        assert set(out)==true and len(out)==len(true)
print('160 random block encodings (up to 2 partitions each),',nprof,'profiles,',nw,'accepted codewords; no duplicate representations; seconds',round(perf_counter()-start,3))
for a in range(12):
    for k in range(a+1):
        for i,S in enumerate(combinations(range(a),k)):assert unrank(a,k,i)==S and rank(a,k,S)==i
print('4095 combinatorial subset codes checked')

calls=0
for t in range(200):
    b=rng.randrange(1,4);rr=[sum(1<<(j*b+a) for j,a in enumerate(x)) for x in product(range(b),repeat=4)];rng.shuffle(rr);rr=rr[:rng.randrange(1,min(15,len(rr))+1)]
    true=set(exact_covers(4*b,rr))
    for K in (1,2,5):
        res=list(oracle_covers(4*b,rr,K));assert len(res)==len(set(res))==min(K,len(true)) and set(res)<=true;calls+=1
for t in range(60):
    g=list(rng.choice(grids));g=[a if rng.random()<0.8 else 0 for a in g]
    if t%5==0:g[rng.randrange(16)]=rng.randrange(1,5)
    true=[x for x in grids if all(not a or a==b for a,b in zip(g,x))]
    out=theorem_pipeline(2,g,2);assert len(out)==min(2,len(true)) and all(x in true for x in out)
print(calls,'oracle-driven capped search comparisons; 60 full block-CSP pipeline Sudoku tests passed')
