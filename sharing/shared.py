"""Reference exact-cover compiler; scalar, reverse gradient and pair supports."""
from random import Random
from time import perf_counter
from itertools import combinations
import sys
sys.setrecursionlimit(20000)

def bits(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b

def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        b>>=1;a<<=1
        if a&65536:a^=0x1100b
    return r

def powf(a,k):
    r=1
    while k:
        if k&1:r=mul(r,a)
        a=mul(a,a);k>>=1
    return r

class Compiler:
    def __init__(self,n,rows,share=True,split=True):
        assert all(0<x<1<<n for x in rows)
        self.n=n;self.rows=rows;self.share=share;self.split=split
        self.inc=[[] for _ in range(n)]
        for i,r in enumerate(rows):
            for j in bits(r):self.inc[j].append(i)
        self.nodes=[(False,()),(True,())];self.memo={};self.calls=self.hits=self.splits=0
        self.root=self.build((1<<n)-1)
    def add(self,prod,es):
        if not es:return int(prod)
        self.nodes.append((prod,tuple(es)));return len(self.nodes)-1
    def build(self,u):
        self.calls+=1
        if not u:return 1
        if self.share and u in self.memo:self.hits+=1;return self.memo[u]
        lists=[];best=None
        for c in bits(u):
            a=[r for r in self.inc[c] if self.rows[r]&u==self.rows[r]]
            if not a:
                if self.share:self.memo[u]=0
                return 0
            lists.append((c,a))
            if best is None or len(a)<len(best):best=a
        out=None
        if self.split and len(best)>1:
            # Exact factorization by connected components of active requirements.
            remaining=u;parts=[];nbr={c:0 for c,_ in lists}
            for c,rs in lists:
                for r in rs:nbr[c]|=self.rows[r]
            while remaining:
                todo=remaining&-remaining;v=0
                while todo:
                    b=todo&-todo;todo^=b;v|=b;todo|=nbr[b.bit_length()-1]&~v
                parts.append(v);remaining^=v
            if len(parts)>1:
                self.splits+=1;ch=[self.build(p) for p in parts]
                out=self.add(True,[(-1,c) for c in ch]) if all(ch) else 0
        if out is None:
            es=[]
            for r in best:
                ch=self.build(u^self.rows[r])
                if ch:es.append((r,ch))
            out=self.add(False,es)
        if self.share:self.memo[u]=out
        return out
    def count(self):
        v=[0,1]
        for prod,es in self.nodes[2:]:
            z=int(prod)
            for _,c in es:z=z*v[c] if prod else z+v[c]
            v.append(z)
        return v[self.root]
    def fingerprint(self,w):
        v=[0,1];adj=[0]*len(self.nodes);grad=[0]*len(w)
        for prod,es in self.nodes[2:]:
            z=int(prod)
            for r,c in es:z=mul(z,v[c]) if prod else z^mul(w[r],v[c])
            v.append(z)
        adj[self.root]=1
        for i in range(len(self.nodes)-1,1,-1):
            prod,es=self.nodes[i]
            if not adj[i]:continue
            if prod:
                pre=[1]
                for _,c in es:pre.append(mul(pre[-1],v[c]))
                suf=1
                for j in reversed(range(len(es))):
                    c=es[j][1];adj[c]^=mul(adj[i],mul(pre[j],suf));suf=mul(suf,v[c])
            else:
                for r,c in es:grad[r]^=mul(adj[i],v[c]);adj[c]^=mul(adj[i],w[r])
        return v[self.root],grad
    def isolate(self,weights):
        # Tropical valuation and tied optimum counts, saturated at two.
        # None denotes no model. This does not rely on random uniqueness.
        val=[None,(0,1,0)]
        for prod,es in self.nodes[2:]:
            if prod:
                cost,count,mask=0,1,0
                for _,c in es:
                    a,b,z=val[c];cost+=a;count=min(2,count*b);mask|=z
                v=(cost,count,mask)
            else:
                v=None
                for r,c in es:
                    a,b,z=val[c];a+=weights[r];z|=1<<r
                    if v is None or a<v[0]:v=(a,b,z)
                    elif a==v[0]:v=(a,min(2,b+v[1]),v[2])
            val.append(v)
        return val[self.root]
    def supports(self):
        inside=[0]*len(self.nodes);outside=[0]*len(self.nodes);live={self.root};pair=[0]*len(self.rows)
        for i,(prod,es) in enumerate(self.nodes[2:],2):
            for r,c in es:inside[i]|=inside[c]|(0 if prod else 1<<r)
        for i in range(len(self.nodes)-1,1,-1):
            if i not in live:continue
            prod,es=self.nodes[i]
            for r,c in es:
                live.add(c);outside[c]|=outside[i]
                if prod:outside[c]|=inside[i]&~inside[c]
                else:pair[r]|=outside[i]|inside[c];outside[c]|=1<<r
        assert all(not ((p>>i)&1) for i,p in enumerate(pair))
        return inside[self.root],pair

def brute(n,rows):
    out=[]
    for x in range(1<<len(rows)):
        u=0
        for r in bits(x):
            if u&rows[r]:break
            u|=rows[r]
        else:
            if u==(1<<n)-1:out.append(x)
    return out

def eval_models(models,w):
    total=0;g=[0]*len(w)
    for m in models:
        ids=list(bits(m));v=1
        for i in ids:v=mul(v,w[i])
        total^=v
        for i in ids:
            v=1
            for j in ids:
                if i!=j:v=mul(v,w[j])
            g[i]^=v
    return total,g

def ladder(k):
    rows=[(1<<(2*i))|(1<<(2*i+1)) for i in range(k)]
    rows += [(1<<(2*i+j))|(1<<(2*(i+1)+j)) for i in range(k-1) for j in (0,1)]
    return 2*k,rows

def squares(k):
    n,rows=ladder(2);return n*k,[r<<(n*i) for i in range(k) for r in rows]

def fib(k):
    a,b=0,1
    for _ in range(k):a,b=b,a+b
    return a

def main():
    rng=Random(471992); iso=Random(7171)
    # Verify irreducibility via every nonzero element's multiplicative inverse.
    # This test is intentionally not a proof of the C code.
    assert powf(2,65535)==1 and all(powf(2,65535//p)!=1 for p in (3,5,17,257))
    sats=multis=zero_parity=rescued=misses=isolated=0
    for _ in range(2000):
        n=rng.randrange(1,8);rows=[rng.randrange(1,1<<n) for _ in range(rng.randrange(1,12))]
        ref=brute(n,rows);exact=Compiler(n,rows)
        assert exact.count()==len(ref)
        s=0;pair=[0]*len(rows)
        for m in ref:
            s|=m
            for i in bits(m):pair[i]|=m^(1<<i)
        assert exact.supports()==(s,pair)
        w=[rng.randrange(65536) for _ in rows];val,g=exact.fingerprint(w);assert (val,g)==eval_models(ref,w)
        assert all(not x or s>>i&1 for i,x in enumerate(g))
        weights=[iso.randrange(1,2*len(rows)+1) for _ in rows];opt=exact.isolate(weights)
        if ref:
            costs=[sum(weights[i] for i in bits(m)) for m in ref];best=min(costs)
            assert opt[0]==best and opt[1]==min(2,costs.count(best)) and opt[2] in ref
            assert sum(weights[i] for i in bits(opt[2]))==best
            isolated+=opt[1]==1
        else:assert opt is None
        sats+=bool(ref);multis+=len(ref)>1;zero_parity+=bool(ref) and len(ref)%2==0;rescued+=bool(ref) and len(ref)%2==0 and bool(val);misses+=bool(ref) and not val
    print('random exact cover: 2000 count, pair support, weighted coefficient and gradient checks; SAT',sats,'multi',multis,'even SAT',zero_parity,'rescued',rescued,'fingerprint misses',misses,'unique random optimum',isolated)
    print('family,k,mode,count_bits,calls,hits,splits,dag_nodes,seconds')
    for name,make,ks in [('ladder',ladder,[8,12,16,20,50,100,250]),('squares',squares,[4,8,12,16,20,50,100,250])]:
        for k in ks:
            n,rows=make(k);ref=fib(k+1) if name=='ladder' else 1<<k
            for mode in ('tree','shared','and'):
                if mode=='tree' and (k>20 if name=='ladder' else k>16):continue
                st=perf_counter();c=Compiler(n,rows,mode!='tree',mode=='and');elapsed=perf_counter()-st
                assert c.count()==ref
                print(f'{name},{k},{mode},{ref.bit_length()},{c.calls},{c.hits},{c.splits},{len(c.nodes)-2},{elapsed:.8f}',flush=True)
if __name__=='__main__':main()
