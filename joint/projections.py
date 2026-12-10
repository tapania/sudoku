"""General Sudoku exact-cover pair-projection propagation. Standard library only."""
from itertools import combinations
from collections import deque
from random import Random
import sys

def candidates(n,grid):
    s=n*n; N=s*s
    def req(i,d):
        r,c=divmod(i,s);return (i,r*s+d,c*s+d,((r//n)*n+c//n)*s+d)
    used=[set() for _ in range(4)]
    for i,d in enumerate(grid):
        if d:
            for k,x in enumerate(req(i,d-1)):
                if x in used[k]: return None
                used[k].add(x)
    maps=[{v:i for i,v in enumerate(x for x in range(N) if x not in u)} for u in used]
    return [tuple(m[x] for m,x in zip(maps,q)) for i,d in enumerate(grid) if not d for v in range(s) for q in (req(i,v),) if all(x not in u for x,u in zip(q,used))]

def singles(b,rows):
    # Fix singleton requirements by deleting competing rows, retain forced rows.
    inc=[[[] for _ in range(b)] for _ in range(4)]
    for i,r in enumerate(rows):
        for k,x in enumerate(r):inc[k][x].append(i)
    deg=[[len(x) for x in I] for I in inc]
    q=deque((k,x) for k in range(4) for x in range(b) if deg[k][x]<=1)
    alive=[True]*len(rows);fixed=set()
    while q:
        k,x=q.popleft()
        if deg[k][x]==0:return None
        if deg[k][x]!=1:continue
        i=next(i for i in inc[k][x] if alive[i])
        if i in fixed:continue
        fixed.add(i)
        for l,y in enumerate(rows[i]):
            for j in inc[l][y]:
                if j==i or not alive[j]:continue
                alive[j]=False
                for h,z in enumerate(rows[j]):
                    deg[h][z]-=1
                    if deg[h][z]<=1:q.append((h,z))
    return [r for i,r in enumerate(rows) if alive[i]]

def support(b,edges):
    """All edges occurring in some perfect matching, or None if absent."""
    adj=[[] for _ in range(b)]
    for u,v in sorted(edges):adj[u].append(v)
    mate=[-1]*b
    def augment(u,seen):
        for v in adj[u]:
            if v in seen:continue
            seen.add(v)
            if mate[v]<0 or augment(mate[v],seen):mate[v]=u;return True
        return False
    for u in sorted(range(b),key=lambda u:len(adj[u])):
        if not augment(u,set()):return None
    # Contract each matched pair: unmatched edge u-v becomes u->mate[v].
    # It extends to a matching exactly when it lies on a directed cycle.
    graph=[[mate[v] for v in a if mate[v]!=u] for u,a in enumerate(adj)]
    rev=[[] for _ in range(b)]
    for u,a in enumerate(graph):
        for v in a:rev[v].append(u)
    seen=set();order=[]
    def dfs(u):
        seen.add(u)
        for v in graph[u]:
            if v not in seen:dfs(v)
        order.append(u)
    for u in range(b):
        if u not in seen:dfs(u)
    comp=[-1]*b
    for u in reversed(order):
        if comp[u]>=0:continue
        comp[u]=u;stack=[u]
        while stack:
            for v in rev[stack.pop()]:
                if comp[v]<0:comp[v]=u;stack.append(v)
    return {(u,v) for u,v in edges if comp[u]==comp[mate[v]]}

def closure(b,rows,pairs):
    rows=singles(b,rows)
    if rows is None:return None
    while True:
        old=len(rows)
        for a,c in pairs:
            ok=support(b,{(r[a],r[c]) for r in rows})
            if ok is None:return None
            rows=[r for r in rows if (r[a],r[c]) in ok]
        rows=singles(b,rows)
        if rows is None:return None
        if len(rows)==old:return rows

def stats(b,rows):
    if rows is None:return (0,0)
    cnt=[0]*b
    for r in rows:cnt[r[0]]+=1
    return sum(x>1 for x in cnt),sum(x for x in cnt if x>1)

TRIADS=((1,3),(2,3)); ALL=tuple(combinations(range(4),2))

if __name__=='__main__':
    from time import perf_counter
    from pathlib import Path
    import csv
    rng=Random(81);sys.setrecursionlimit(10000)
    out=[]
    def run(name,n,g):
        b=g.count(0);r=candidates(n,g);assert r is not None
        result=[]
        for p in ((),TRIADS,ALL):
            t=perf_counter();s=closure(b,r,p);dt=perf_counter()-t
            result.extend((*stats(b,s),round(dt,6),int(s is None)))
        out.append([name,n,b,len(r),*result])
    for corpus in ('original','te3'):
        for i,line in enumerate(Path(__import__('os').environ.get('SHTUKA_SAMPLE','../headtohead/sample'),corpus).read_text().splitlines()):
            run(corpus,3,[int(x) if x.isdigit() else 0 for x in line[:81]])
    for n in (4,5,8):
        s=n*n
        for i in range(12 if n<8 else 3):
            # Permuted standard Latin Sudoku construction, random 45% clues.
            ds=list(range(1,s+1));rng.shuffle(ds)
            g=[ds[(r*n+r//n+c)%s] if rng.random()<.45 else 0 for r in range(s) for c in range(s)]
            run('generated'+str(s),n,g)
    names=['corpus','n','blanks','candidates']+[f'{mode}_{metric}' for mode in ('single','triad','all') for metric in ('blanks','candidates','seconds','unsat')]
    with open('projections.csv','w') as f:
        w=csv.writer(f);w.writerow(names);w.writerows(out)
    for name in sorted(set(r[0] for r in out)):
        rr=[r for r in out if r[0]==name];print(name,len(rr),[sum(r[i] for r in rr) for i in [2,3,4,5,6,8,9,10,12,13,14]],flush=True)
