"""Deterministic top-K canonical packing containers, Sudoku reduction,
and succinct four-partite CSP encoding. The bundled decision oracle is
exhaustive, NOT the external subexponential CSP theorem implementation.
All masks use Python integers; all counting is exact.
"""
from itertools import combinations, product
from math import comb, isqrt
from collections import defaultdict


def bits(x):
    while x:
        y=x&-x;yield y.bit_length()-1;x^=y


def submasks(x):
    y=x
    while True:
        yield y
        if y==0:return
        y=(y-1)&x


class Cover:
    def __init__(self, u, rows):
        self.u=u; self.rows=tuple(rows); self.M=len(rows);self.full=(1<<u)-1
        assert u%4==0 and len(set(rows))==len(rows)
        assert all(r.bit_count()==4 and r&self.full==r for r in rows)
        self.calls=0
    def count_ie(self, target, start=0):
        """Count exact covers of target with rows >= start via signed IE."""
        self.calls+=1
        if target.bit_count()%4:return 0
        k=target.bit_count()//4
        if k==0:return 1
        rr=[r for r in self.rows[start:] if r&target==r]
        if len(rr)<k:return 0
        # All rows have size 4, so a k-row cover is automatically disjoint.
        z=0
        for Y in submasks(target):
            c=sum(r&Y==r for r in rr)
            if c>=k:z+=(-1 if (target^Y).bit_count()%2 else 1)*comb(c,k)
        assert z>=0
        return z
    def count(self,target,start=0):
        # Degree 0/1/2 exact shortcuts to make the tiny experiment fast.
        k=target.bit_count()//4
        if target.bit_count()%4:return 0
        if k==0:return 1
        rr=[r for r in self.rows[start:] if r&target==r]
        if k==1:return len(rr)
        if k==2:
            h=set(rr);return sum((target^r) in h for r in rr)//2
        return self.count_ie(target,start)
    def canonical(self,S,K):
        """Is S among the first K packings of its union in lex order?"""
        x=0
        for i in S:
            if x&self.rows[i]:return False
            x|=self.rows[i]
        c=0;prev=-1
        for a in S:
            for i in range(prev+1,a):
                r=self.rows[i]
                if r&x==r:
                    c+=self.count(x^r,i+1)
                    if c>=K:return False
            x^=self.rows[a];prev=a
        return True
    def small(self,ell,K):
        """Downward-closed enumeration, one actual packing at a time."""
        def visit(S,x,start):
            yield S
            if len(S)==ell:return
            for i in range(start,self.M):
                r=self.rows[i]
                if not x&r and self.canonical(S+(i,),K):
                    yield from visit(S+(i,),x|r,i+1)
        yield from visit((),0,0)
    def containers(self,ell,K=1,d=None,cache=False,stats=None):
        """Top-K containers; streaming default is polynomial workspace.
        Optional cache for tiny tests. Explicit stack avoids recursion depth M.
        d^ell must exceed the actual size of the small family. Default uses
        K*sum binom(u,4j), i.e. a provable upper bound, not observed counts.
        """
        assert ell>=1 and K>=1
        small=list(self.small(ell,K)) if cache else None
        if d is None:
            bound=K*sum(comb(self.u,4*j) for j in range(min(ell,self.u//4)+1))
            lo,hi=1,bound+1
            while lo<hi:
                m=(lo+hi)//2
                if m**ell>bound:hi=m
                else:lo=m+1
            d=lo
        else:
            nsmall=len(small) if small is not None else sum(1 for _ in self.small(ell,K))
            assert nsmall<d**ell
        if stats is not None:stats.update(d=d,ell=ell,nodes=0,containers=0,maxsize=0,maxfinger=0)
        # Fast path if whole family fits: no need even to enumerate small sets.
        if self.M<=ell*d:
            if stats is not None:stats.update(nodes=1,containers=1,maxsize=self.M)
            yield tuple(range(self.M));return
        smasks=[sum(1<<j for j in S) for S in small] if small is not None else None
        stack=[(0,0)]
        while stack:
            f,r=stack.pop();k=f.bit_count();assert k<ell
            if stats is not None:
                stats['nodes']+=1;stats['maxfinger']=max(stats['maxfinger'],k)
            deg=defaultdict(int);cnt=0
            stream=smasks if smasks is not None else (sum(1<<j for j in S) for S in self.small(ell,K))
            for S in stream:
                if S&f==f and not S&r:
                    cnt+=1
                    for i in bits(S&~f):deg[i]+=1
            assert cnt>0 and cnt<d**(ell-k)
            # Active iff F+{i} is canonical: because k<ell and downward closure.
            if len(deg)<=ell*d:
                C=tuple(sorted(set(bits(f))|set(deg)))
                assert len(C)<2*ell*d
                if stats is not None:
                    stats['containers']+=1;stats['maxsize']=max(stats['maxsize'],len(C))
                yield C;continue
            v=min(deg,key=lambda j:(deg[j],j));assert d*deg[v]<cnt
            stack.append((f,r|1<<v));stack.append((f|1<<v,r))


def exact_covers(u,rows,limit=None):
    """Independent exact-cover DFS; exponential reference backend."""
    full=(1<<u)-1;inc=[[] for _ in range(u)]
    for i,r in enumerate(rows):
        for b in bits(r):inc[b].append(i)
    def dfs(x,chosen):
        if not x:yield tuple(sorted(chosen));return
        v=min(bits(x),key=lambda j:sum(rows[i]&x==rows[i] for i in inc[j]))
        for i in inc[v]:
            r=rows[i]
            if r&x==r:yield from dfs(x^r,chosen+(i,))
    if limit is None:yield from dfs(full,())
    else:
        from itertools import islice
        yield from islice(dfs(full,()),limit)


def sudoku(n,grid):
    """n=box side; zero denotes blank. Return (Cover, row labels, grid).
    Return None on a conflicting clue. Four requirement parts each b long.
    """
    s=n*n;N=s*s;assert len(grid)==N and all(0<=a<=s for a in grid)
    def req(i,a):
        r,c=divmod(i,s);box=(r//n)*n+c//n
        return (i,N+r*s+a-1,2*N+c*s+a-1,3*N+box*s+a-1)
    used=set()
    for i,a in enumerate(grid):
        if a:
            z=set(req(i,a))
            if z&used:return None
            used|=z
    free=[j for j in range(4*N) if j not in used];index={a:i for i,a in enumerate(free)}
    rows=[];labels=[]
    for i,a in enumerate(grid):
        if not a:
            for d in range(1,s+1):
                q=req(i,d)
                if not any(j in used for j in q):
                    rows.append(sum(1<<index[j] for j in q));labels.append((i,d))
    assert len(free)==4*grid.count(0)
    return Cover(len(free),rows),labels,list(grid)


def decode(grid,labels,ids):
    out=grid.copy()
    for i in ids:
        j,a=labels[i];assert out[j]==0;out[j]=a
    assert all(out);return tuple(out)


def unrank(a,k,j):
    """Lexicographic k-subset of range(a), exact combinatorial code."""
    assert 0<=j<comb(a,k);out=[];lo=0
    while k:
        for x in range(lo,a-k+1):
            v=comb(a-x-1,k-1)
            if j<v:out.append(x);lo=x+1;k-=1;break
            j-=v
    return tuple(out)


def rank(a,k,ss):
    assert len(ss)==k;v=0;lo=0
    for x in ss:
        for y in range(lo,x):v+=comb(a-y-1,k-1)
        lo=x+1;k-=1
    return v


class BlockCSP:
    """Four-partite exact cover -> Boolean CSP with linear total incidence.
    A count profile fixes how many rows are chosen in each group-tuple.
    No truth tables for predicates are generated. Decoder is polynomial.
    """
    def __init__(self,b,rows,z):
        self.b=b;self.rows=rows;self.z=z
        self.groups=[[] for _ in range(4*z)];self.gid={}
        for h in range(4):
            for j in range(b):
                g=h*z+j*z//b;v=h*b+j;self.gid[v]=g;self.groups[g].append(v)
        buckets=defaultdict(list)
        for i,r in enumerate(rows):
            vs=list(bits(r));assert [j//b for j in vs]==list(range(4))
            buckets[tuple(self.gid[j] for j in vs)].append(i)
        self.keys=sorted(buckets);self.buckets=[buckets[k] for k in self.keys]
        self.target=[len(g) for g in self.groups]
    def profiles(self):
        """Enumerate all count vectors satisfying group capacity equations."""
        left=self.target.copy();ks=self.keys
        def visit(i,p):
            if i==len(ks):
                if not any(left):yield tuple(p)
                return
            g=ks[i]
            for c in range(1+min(len(self.buckets[i]),*(left[j] for j in g))):
                for j in g:left[j]-=c
                yield from visit(i+1,p+[c])
                for j in g:left[j]+=c
        yield from visit(0,[])
    def layout(self,p):
        assert len(p)==len(self.keys)
        widths=[(comb(len(B),k)-1).bit_length() for B,k in zip(self.buckets,p)]
        at=0;offsets=[];scopes=[[] for _ in self.groups]
        for g,w in zip(self.keys,widths):
            offsets.append(at)
            for j in g:scopes[j].extend(range(at,at+w))
            at+=w
        # Padding to at least 4b ensures theorem's scope size comparison.
        for i in range(at, max(at,4*self.b)):scopes.append([i])
        return widths,offsets,scopes,max(at,4*self.b)
    def chosen(self,p,word):
        widths,offsets,_,_=self.layout(p);out=[]
        for B,k,w,o in zip(self.buckets,p,widths,offsets):
            x=(word>>o)&((1<<w)-1)
            if x>=comb(len(B),k):return None
            out.extend(B[j] for j in unrank(len(B),k,x))
        if word>>sum(widths):return None
        return tuple(sorted(out))
    def check_group(self,p,g,word):
        widths,offsets,scopes,_=self.layout(p)
        if g>=len(self.groups):return not (word>>scopes[g][0]&1)
        target=sum(1<<j for j in self.groups[g]);seen=0
        for keys,B,k,w,o in zip(self.keys,self.buckets,p,widths,offsets):
            if g not in keys:continue
            x=(word>>o)&((1<<w)-1)
            if x>=comb(len(B),k):return False
            for j in unrank(len(B),k,x):
                y=self.rows[B[j]]&target
                if not y or seen&y:return False
                seen|=y
        return seen==target
    def encode(self,p,S):
        widths,offsets,_,_=self.layout(p);word=0;S=set(S)
        for B,k,w,o in zip(self.buckets,p,widths,offsets):
            ii=tuple(j for j,i in enumerate(B) if i in S);assert len(ii)==k
            word|=rank(len(B),k,ii)<<o
        return word
    def reference(self,p):
        """Exhaustive Boolean CSP backend for validation only."""
        w,o,scopes,N=self.layout(p)
        for x in range(1<<sum(w)):
            if all(self.check_group(p,g,x) for g in range(len(scopes))):
                yield self.chosen(p,x)


def solve(n,grid,K=2,ell=1,backend=None):
    """Top-K-preserving containers then exact cover. Optional callback
    backend(u,rows,K)-> distinct exact covers saturated at K. Default is
    reference DFS, NOT a subexponential runtime guarantee.
    """
    obj=sudoku(n,grid)
    if obj is None:return []
    C,labels,grid=obj
    if not C.u:return [tuple(grid)]
    if backend is None:backend=lambda u,rr,k:exact_covers(u,rr,k)
    seen=set()
    for container in C.containers(ell,K):
        for S in backend(C.u,[C.rows[i] for i in container],K):
            seen.add(decode(grid,labels,[container[i] for i in S]))
            if len(seen)>=K:return sorted(seen)
    return sorted(seen)


def default_ell(b):
    """Theta(b/sqrt(log b)) for large b, all-integer parameter choice."""
    return max(1,min(b//2,b//max(1,isqrt(max(1,b.bit_length())))))


def default_z(b):
    z=1
    while z**8<b:z+=1
    return z


def reference_decision(B,p,fixed,length):
    """Reference decision callback: fixed low 'length' bits, exact brute force.
    NOT a subexponential backend. Padding bits are constrained to zero.
    """
    w,o,scopes,D=B.layout(p);a=sum(w)
    if fixed>>a:return False
    if length>=a:return all(B.check_group(p,g,fixed) for g in range(len(scopes)))
    return any(all(B.check_group(p,g,fixed|(tail<<length)) for g in range(len(scopes)))
               for tail in range(1<<(a-length)))


def oracle_covers(u,rows,K,decide=reference_decision,z=None):
    """Decision-to-search on the block CSP interface. Each decide call may
    fix a prefix (unit constraints); no wide blocking clause is required.
    Replace reference_decision by a backend implementing cited Theorem 2.2.
    """
    b=u//4
    if not b:yield ();return
    B=BlockCSP(b,rows,default_z(b) if z is None else z);left=K
    for p in B.profiles():
        _,_,_,D=B.layout(p)
        stack=[(0,0)]
        while stack:
            x,j=stack.pop()
            if not decide(B,p,x,j):continue
            if j==D:
                S=B.chosen(p,x);assert S is not None
                yield S;left-=1
                if not left:return
            else:
                stack.append((x|1<<j,j+1));stack.append((x,j+1))


def theorem_pipeline(n,grid,K=2,decide=reference_decision,ell=None):
    """All stages of the proved reduction, with a pluggable decision backend.
    This runnable reference uses exponential brute-force decision by default.
    """
    b=grid.count(0)
    return solve(n,grid,K,default_ell(b) if ell is None else ell,
                 backend=lambda u,rr,k:oracle_covers(u,rr,k,decide))
