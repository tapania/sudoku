"""Coordinate-invariant packet-valued separator surgery.
For a cluster U and outside O, message over U intersect O counts local
assignments with that boundary. No enumeration of boundary evaluations.
"""
from theta import *

def insert(p,v,t=0):
    while v:
        h=v.bit_length()-1
        if h in p:a,b=p[h];v^=a;t^=b
        else:p[h]=v,t;return True,t
    return False,t

def basis(xs):
    p={}
    for x in xs:insert(p,x)
    return [v for v,t in p.values()]

def tagged(bs):
    p={}
    for i,x in enumerate(bs):assert insert(p,x,1<<i)[0]
    return p

def coords(p,x):
    t=0
    while x:
        h=x.bit_length()-1
        if h not in p:raise ValueError('not in span')
        a,b=p[h];x^=a;t^=b
    return t

def intersect(a,b):
    p=tagged(a);n=len(a);out=[]
    for i,x in enumerate(b):
        ok,z=insert(p,x,1<<(n+i))
        if not ok:
            y=0
            for k,v in enumerate(a):
                if z>>k&1:y^=v
            if y:out.append(y)
    return basis(out)

def extend(a,b):
    p=tagged(a);out=list(a)
    for x in b:
        if insert(p,x,1<<len(out))[0]:out.append(x)
    return out

def pull(a,chart):
    E,q,c=a;es=[];qq=set()
    for e in E:
        x=0
        for v in bits(e>>1):x^=chart[v.bit_length()-1]
        es.append((x<<1)|(e&1))
    for m in q:
        r={0}
        for v in bits(m):r=prod(r,set(bits(chart[v.bit_length()-1])))
        qq^=r
    return normalize(es,qq,c)

def build(fs,ids=None,greedy=True):
    if ids is None:ids=list(range(len(fs)))
    if len(ids)==1:return (fs[ids[0]][0],ids[0],None)
    if greedy:
        # Balanced agglomeration with rank-overlap gain; no assumed optimality.
        A=[ids[0]];R=ids[1:];p=tagged(basis(fs[A[0]][0]));k=len(p)
        while len(A)<len(ids)//2:
            best=None
            for i in R:
                P=dict(p);n=sum(insert(P,v)[0] for v in fs[i][0]);key=(len(fs[i][0])-n,-n,-i)
                if best is None or key>best[0]:best=key,i,P
            _,i,p=best;R.remove(i);A.append(i)
    else:A,R=ids[:len(ids)//2],ids[len(ids)//2:]
    a=build(fs,A,greedy);b=build(fs,R,greedy)
    return basis(a[0]+b[0]),a,b

def count_sep(fs,d,cap=512,workcap=1000000,mode='adaptive',greedy=True,packets=None,holographic=False,weighted=False,tablebits=0):
    # packets, if given, are already on each independent factor basis.
    st=dict(peak=0,work=0,merges=0,boundary=0,nodes=0,modes=defaultdict(int),walsh_trials=0,walsh_applied=0,table_nodes=0,table_entries=0)
    if not fs:return 1<<d,st
    root=build(fs,greedy=greedy)
    def comp(ps):
        p,m=compact(ps);st['merges']+=m;st['peak']=max(st['peak'],len(p))
        if len(p)>cap:raise Limit('packet cap',st)
        return p
    def go(t,O):
        U,l,r=t;W=intersect(U,O);s=len(W);st['boundary']=max(s,st['boundary']);st['nodes']+=1
        if r is None:
            C=extend(W,U);P=tagged(C)
            if packets is None:
                a,n=expand([coords(P,v) for v in fs[l][0]],fs[l][1],mode);st['modes'][n]+=1;a=comp(a)
            else:a=comp(pull(p,[coords(P,v) for v in fs[l][0]]) for p in packets[l])
        else:
            A,a=go(l,basis(O+r[0]));B,b=go(r,basis(O+l[0]))
            if not a or not b:return W,[]
            C=extend(W,A+B);assert len(C)==len(basis(A+B));P=tagged(C)
            ca=[coords(P,v) for v in A];cb=[coords(P,v) for v in B]
            # Adaptive small-interface table contraction; evaluate each child
            # once on its own chart, then join only consistent chart values.
            if tablebits and len(C)<=tablebits and len(a)*len(b)>=128:
                work=(1<<len(A))*len(a)+(1<<len(B))*len(b)+(1<<len(C))
                st['work']+=work
                if st['work']>workcap:raise Limit('table work',st)
                ta=[sum(evaluate(p,w) for p in a) for w in range(1<<len(A))]
                tb=[sum(evaluate(p,w) for p in b) for w in range(1<<len(B))]
                D=defaultdict(int);mask=(1<<s)-1
                for w in range(1<<len(C)):
                    x=ta[local_form(ca,w)];y=tb[local_form(cb,w)]
                    if x and y:D[w&mask]+=x*y
                st['table_nodes']+=1;st['table_entries']+=len(ta)+len(tb)+(1<<len(C))
                return W,comp(delta([1<<i for i in range(s)],w,c) for w,c in D.items() if c)
            aa=[pull(p,ca) for p in a];bb=[pull(p,cb) for p in b]
            if holographic:
                # For an internal coordinate x, Parseval transforms both child
                # functions and divides the contraction by 2. Try only a few
                # high-overlap coordinates. Any choice preserves exact value.
                transformed=0
                def change(p,x):
                    y=1<<len(C);out=[]
                    for z in p:
                        h=walsh(z,x,y)
                        if h is None:continue
                        e,q,c=h
                        def remap(v):return (v^y|x) if v&y else v
                        out.append(normalize([(remap(v>>1)<<1)|(v&1) for v in e],(remap(m) for m in q),c))
                    return compact(out)[0]
                for i in range(len(C)-1,s-1,-1):
                    if st['walsh_trials']>=workcap or transformed>=4:break
                    x=1<<i
                    if not(scope(aa)&scope(bb)&x):continue
                    st['walsh_trials']+=1
                    a1=change(aa,x);b1=change(bb,x)
                    def score(a,b):
                        def weight(z):return sum(sum(e.bit_count() for e in E)+sum(m.bit_count() for m in q) for E,q,c in z)
                        return (len(a)*len(b),weight(a)*len(b)+weight(b)*len(a) if holographic=='weight' else 0)
                    if score(a1,b1)<score(aa,bb):
                        aa,bb=a1,b1;transformed+=1;st['walsh_applied']+=1
                if transformed:aa=[(e,q,c*Fraction(1,1<<transformed)) for e,q,c in aa]
            st['work']+=len(aa)*len(bb)
            if st['work']>workcap or len(aa)*len(bb)>max(4096,cap*16):raise Limit('product work',st)
            a=comp(mul(x,y) for x in aa for y in bb)
        for i in range(len(C)-1,s-1,-1):a=comp(marginal(p,1<<i) for p in a)
        return W,a
    W,p=go(root,[]);assert not W and not scope(p)
    c=sum(a[2] for a in p)*(1<<(d-len(root[0])))
    if weighted:return c,st
    assert c>=0 and int(c)==c
    return int(c),st

def witness_sep(fs,d,packets=None,**kw):
    """Polynomial number of exact prefix-count queries; any cap is UNKNOWN."""
    c,_=count_sep(fs,d,packets=packets,**kw)
    if c==0:return None
    a=list(fs);p=None if packets is None else list(packets);word=0
    for i in range(d):
        a.append(([1<<i],[0]))
        if p is not None:p.append([delta([1],0)])
        n,_=count_sep(a,d,packets=p,**kw)
        if not n:
            a[-1]=([1<<i],[1]);word|=1<<i
            if p is not None:p[-1]=[delta([1],1)]
    return word

def test():
    R=Random(519261);t=perf_counter();mx=0;merges=0
    for k in range(1000):
        d=R.randrange(1,10);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)));w=[j for j in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        ref=sum(all(local_form(b,x) in w for b,w in fs) for x in range(1<<d))
        for greedy in (False,True):
            c,st=count_sep(fs,d,cap=2048,greedy=greedy,holographic=greedy,tablebits=10 if greedy else 0);assert c==ref,(fs,ref,c);mx=max(mx,st['boundary']);merges+=st['merges']
    print('separator: 2000 exhaustive comparisons, max boundary',mx,'merges',merges,'seconds',round(perf_counter()-t,3))
if __name__=='__main__':test()
