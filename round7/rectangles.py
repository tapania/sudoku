"""Collective exclusion lift: recover exact-one simplex indicators and group
bilinear exclusions into complete rectangles of affine predicates.
All graph edges are actual exclusions, no inferred edges are assumed.
"""
from separator import *

def indicator_forms(b,ws):
    k=len(b);ws=sorted(set(ws))
    if len(ws)!=k+1 or len(basis((w<<1)|1 for w in ws))!=k+1:return None
    if k==0:return []
    out=[]
    for i in range(len(ws)):
        p={}
        for j,w in enumerate(ws):assert insert(p,(w<<1)|1,int(i==j))[0]
        x=0
        for h,(v,t) in sorted(p.items()):x|=(t^parity(v&x))<<h
        y=0
        for j,v in enumerate(b):
            if x>>(j+1)&1:y^=v
        # Encodes the affine equation under which this predicate is true.
        out.append((y<<1)|(1^(x&1)))
    assert len(set(out))==k+1
    return out

def rectangle(A,B):
    # all products a*b=0 iff all A false OR all B false.
    a=tuple(x^1 for x in A);b=tuple(x^1 for x in B)
    if len(A)==1:
        return compact([normalize(a),normalize(tuple(A)+b)])[0]
    if len(B)==1:
        return compact([normalize(b),normalize(tuple(B)+a)])[0]
    return compact([normalize(a),normalize(b),normalize(a+b,(),-1)])[0]

def lift(fs):
    graph=defaultdict(set);rest=[];stats=dict(edges=0,rectangles=0,max_area=0,simplex=0,terms=0)
    for b,w in fs:
        if len(set(w))==1<<len(b):continue
        a=indicator_forms(b,w)
        if a is None:rest.append((b,w));continue
        stats['simplex']+=1
        for x,y in combinations(a,2):
            # k=1 full table removed already; distinct noncomplementary
            # indicator forms for k>=2.
            if y not in graph[x]:stats['edges']+=1;graph[x].add(y);graph[y].add(x)
    new=[];pack=[]
    for b,w in rest:
        ps,_=expand([1<<j for j in range(len(b))],w);new.append((b,w));pack.append(ps)
    while graph:
        # Greedy formal concept from up to 16 maximum-degree seed vertices.
        best=None
        for v in sorted(graph,key=lambda x:(-len(graph[x]),x))[:16]:
            A=set(graph[v]);B=set.intersection(*(graph[a] for a in A));A=set.intersection(*(graph[b] for b in B))
            key=(len(A)*len(B),min(len(A),len(B)),len(A)+len(B))
            if best is None or key>best[0]:best=key,A,B
        key,A,B=best;assert A and B and not A&B
        stats['rectangles']+=1;stats['max_area']=max(stats['max_area'],key[0]);bs=basis(x>>1 for x in sorted(A|B));P=tagged(bs)
        a=[(coords(P,x>>1)<<1)|(x&1) for x in sorted(A)];b=[(coords(P,x>>1)<<1)|(x&1) for x in sorted(B)];ps=rectangle(a,b);stats['terms']+=len(ps);new.append((bs,[]));pack.append(ps)
        for x in A:
            for y in B:graph[x].remove(y);graph[y].remove(x)
        for x in A|B:
            if not graph[x]:del graph[x]
    return new,pack,stats

def count_lift(fs,d,**kw):
    a,p,s=lift(fs);c,t=count_sep(a,d,packets=p,**kw);t.update(s);return c,t

def test():
    R=Random(519262);t=perf_counter();mx=0;ed=0
    for i in range(1000):
        d=R.randrange(1,10);fs=[]
        for j in range(R.randrange(0,12)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            k=len(b);a=R.randrange(1<<k);w=[a]+[a^(1<<j) for j in range(k)] if R.randrange(3) else [x for x in range(1<<k) if R.randrange(2)]
            fs.append((b,w))
        ref=sum(all(local_form(b,x) in w for b,w in fs) for x in range(1<<d));c,s=count_lift(fs,d,cap=2048);assert c==ref,(fs,ref,c,s);mx=max(mx,s['max_area']);ed+=s['edges']
    print('rectangle lift: 1000 exhaustive comparisons, edges',ed,'largest rectangle',mx,'seconds',round(perf_counter()-t,3))
if __name__=='__main__':test()
