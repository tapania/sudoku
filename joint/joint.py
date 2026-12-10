"""Joint projected-literal implication closure for four-partite exact cover."""
from collections import defaultdict
from itertools import combinations
from projections import candidates,closure,singles,ALL,stats

def system(b,rows,bundles=True):
    groups=[]; incidence=[[[] for _ in range(b)] for _ in range(4)]
    for i,r in enumerate(rows):
        for p,v in enumerate(r):incidence[p][v].append(i)
    groups.extend(g for part in incidence for g in part)
    members=[(i,) for i in range(len(rows))]; implies=[]
    if bundles:
        maps=[]
        for p,q in ALL:
            edge=defaultdict(list)
            for i,r in enumerate(rows):edge[r[p],r[q]].append(i)
            mp=[None]*len(rows);left=[[] for _ in range(b)];right=[[] for _ in range(b)]
            for (u,v),rr in edge.items():
                j=len(members);members.append(tuple(rr));left[u].append(j);right[v].append(j)
                for i in rr:mp[i]=j;implies.append((2*i,2*j))
                if len(rr)==1:implies.append((2*j,2*rr[0]))
            groups.extend(left);groups.extend(right);maps.append(mp)
        for j,rr in enumerate(members[len(rows):],len(rows)):
            for mp in maps:
                k=mp[rr[0]]
                if k!=j and all(mp[i]==k for i in rr):implies.append((2*j,2*k))
    return members,groups,implies

def scc(adj):
    n=len(adj);rev=[[] for _ in adj]
    for u,a in enumerate(adj):
        for v in a:rev[v].append(u)
    seen=bytearray(n);order=[]
    for u in range(n):
        if seen[u]:continue
        seen[u]=1;stack=[(u,iter(adj[u]))]
        while stack:
            v,it=stack[-1];w=next(it,-1)
            if w==-1:order.append(v);stack.pop()
            elif not seen[w]:seen[w]=1;stack.append((w,iter(adj[w])))
    comp=[-1]*n;nc=0
    for u in reversed(order):
        if comp[u]>=0:continue
        comp[u]=nc;stack=[u]
        while stack:
            for v in rev[stack.pop()]:
                if comp[v]<0:comp[v]=nc;stack.append(v)
        nc+=1
    return comp,nc

def affine_forms(m,groups,members):
    """Affine expressions over the free placement variables of Ax=1 mod 2.
    Bit zero is the constant; bit i+1 identifies free variable i.
    Projected edge indicators equal XOR of their mutually exclusive rows.
    Returns None on a certified parity contradiction.
    """
    piv={}
    for g in groups:
        x=1
        for i in g:x^=1<<(i+1)
        while x>>1:
            h=x.bit_length()-1
            if h in piv:x^=piv[h]
            else:piv[h]=x;break
        else:
            if x:return None
    pm=sum(1<<h for h in piv);f=[]
    for i in range(m):
        h=i+1;x=1<<h
        if h in piv:
            x=piv[h]^x
            while x&pm:
                k=(x&pm).bit_length()-1;x^=(1<<k)^f[k-1]
        f.append(x)
    a=[]
    for rr in members:
        x=0
        for i in rr:x^=f[i]
        a.append(x)
    return a,len(piv)

def infer(b,rows,bundles=True,consensus=True,reach_limit=20000,affine=False,quadratic=False,conditional=False):
    members,groups,implies=system(b,rows,bundles);n=len(members)
    adj=[set() for _ in range(2*n)]
    def edge(a,c):adj[a].add(c);adj[c^1].add(a^1)
    for a,c in implies:edge(a,c)
    for g in groups:
        if not g:return None,{}
        for u,v in combinations(g,2):edge(2*u,2*v+1)
        if len(g)==1:edge(2*g[0]+1,2*g[0])
        if len(g)==2:edge(2*g[0]+1,2*g[1])
    arank=0;alinks=0;qi={};ci={}
    if affine or quadratic or conditional:
        af=affine_forms(len(rows),groups[:4*b],members)
        if af is None:return None,{}
        forms,arank=af;seen={}
        if quadratic:
            from quadratic import close_quadratic
            forms,qi=close_quadratic(forms,groups[:4*b],len(rows))
            if forms is None:return None,qi
        for j,f in enumerate(forms):
            if f<2:edge(2*j+f,2*j+(f^1));alinks+=1
            else:
                k=2*j+(f&1);g=f>>1
                if g in seen:edge(k,seen[g]);edge(seen[g],k);alinks+=1
                else:seen[g]=k
    if conditional:
        from conditional import conditional_edges
        ci=conditional_edges(forms,groups,members,edge)
    comp,nc=scc(adj)
    if any(comp[2*i]==comp[2*i+1] for i in range(n)):return None,{}
    dag=[set() for _ in range(nc)];neg=[-1]*nc
    for u,a in enumerate(adj):
        cu=comp[u];neg[cu]=comp[u^1]
        for v in a:
            if cu!=comp[v]:dag[cu].add(comp[v]);assert cu<comp[v]
    info={'literals':2*n,'components':nc,'linked':n-len({min(comp[2*i],comp[2*i+1]) for i in range(n)}),'reach':nc<=reach_limit,'max_clause':0,'long':0,'arank':arank,'alinks':alinks,**qi,**ci}
    for g in groups:
        c={comp[2*i] for i in g}
        if any(neg[i] in c for i in c):continue
        info['max_clause']=max(info['max_clause'],len(c));info['long']+=len(c)>2
    if nc>reach_limit:return rows,info
    reach=[0]*nc
    for u in reversed(range(nc)):
        a=1<<u
        for v in dag[u]:a|=reach[v]
        reach[u]=a
    forced=0
    for u,v in enumerate(neg):
        if reach[u]>>v&1:forced|=reach[v]
    if consensus:
        for g in groups:
            x=reach[comp[2*g[0]]]
            for i in g[1:]:x&=reach[comp[2*i]]
            forced|=x
    if any((forced>>u&1) and (forced>>v&1) for u,v in enumerate(neg)):return None,info
    kill=set()
    for j,rr in enumerate(members):
        if forced>>comp[2*j+1]&1:kill.update(rr)
    for j,rr in enumerate(members):
        if forced>>comp[2*j]&1:
            for p in range(4):
                v=rows[rr[0]][p]
                if all(rows[i][p]==v for i in rr):kill.update(set(groups[p*b+v])-set(rr))
    return [r for i,r in enumerate(rows) if i not in kill],info

def joint_closure(b,rows,bundles=True,consensus=True,reach_limit=20000,affine=False,quadratic=False,conditional=False):
    rounds=0;last={}
    while True:
        rows=closure(b,rows,ALL)
        if rows is None:return None,rounds,last
        rr,last=infer(b,rows,bundles,consensus,reach_limit,affine,quadratic,conditional);rounds+=1
        if rr is None:return None,rounds,last
        if len(rr)==len(rows):return rr,rounds,last
        rows=rr
