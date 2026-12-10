"""Independent phase-vector, recombination and sampling tests. Only tests enumerate models."""
from pathlib import Path
import sys,random,itertools,subprocess,csv,math,collections,tempfile
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/('frontier' if (ROOT/'frontier').exists() else 'shtuka_frontier')))
from check import reference
sys.path.insert(0,str(ROOT/('native_frontier' if (ROOT/'native_frontier').exists() else 'shtuka_next')))
from check_native import signature,labels,grids4,T,PI,MASK

def mix(x):
    x=(x+0x9e3779b97f4a7c15)&MASK;x=((x^(x>>30))*0xbf58476d1ce4e5b9)&MASK;x=((x^(x>>27))*0x94d049bb133111eb)&MASK;return x^(x>>31)

def amp(S,seed):
    v=collections.defaultdict(complex)
    for g in S:
        ids,sign=signature(g);z=sign
        for i,(a,b,c) in enumerate(ids[1:],1):z*=(1j)**(mix(seed^(i<<32)^(a*56+T[a][b,c]))&3)
        v[ids[0]]+=z
    return v

def sigmoment(S,obs):
    # S = list (tuple of labels, signed coefficient)
    c=collections.defaultdict(int)
    for a,sa in S:
        for b,sb in S:
            k=tuple((x,y) if i in obs else tuple(sorted((x,y))) for i,(x,y) in enumerate(zip(a,b)))
            c[k]+=sa*sb
    return sum(v*v for v in c.values())

def exchange(a,b,edges,obs):
    d=len(a);D=[i for i in range(d) if a[i]!=b[i]];parent=list(range(d));frustrated=[]
    def root(i):
        while i!=parent[i]:i=parent[i]
        return i
    for u,v,table in edges:
        if a[u]==b[u] or a[v]==b[v]:continue
        c=table(a[u],b[v]);e=table(b[u],a[v])
        if not c or not e:parent[root(u)]=root(v)
        elif c*e*table(a[u],a[v])*table(b[u],b[v])<0:frustrated.append((u,v))
    C={root(i) for i in D};pin={root(i) for i in D if i in obs};odd=set()
    for u,v in frustrated:odd.symmetric_difference_update({root(u)});odd.symmetric_difference_update({root(v)})
    free=C-pin
    return (0 if odd&free else 1<<len(free)),len(C),bool(odd&free)

def recombination_tests():
    rng=random.Random(938);negative=0;tests=0
    for _ in range(400):
        d=rng.randrange(2,7);edges=[]
        for u in range(d):
            for v in range(u+1,d):
                if rng.randrange(2):
                    tab=[[rng.choice([-1,0,1]) for _ in range(2)] for _ in range(2)]
                    edges.append((u,v,lambda a,b,t=tab:t[a][b]))
        S=[]
        for a in itertools.product(range(2),repeat=d):
            s=math.prod(t(a[u],a[v]) for u,v,t in edges)
            if s:S.append((a,s))
        for obs in (set(),{0},{0,1}):
            a=[exchange(x,y,edges,obs) for x,_ in S for y,_ in S]
            assert sum(v[0] for v in a)==sigmoment(S,obs);tests+=1;negative+=sum(v[2] for v in a)
    print('random signed graphs',tests,'moment comparisons; sign-frustrated ordered pairs',negative)

def sudoku_edges(n):
    def s(a,b):
        if any((x&y).bit_count()!=1 for x in a for y in b):return 0
        return (-1)**sum((a[r]&b[c])>(a[t]&b[c]) for c in range(n) for r in range(n) for t in range(r+1,n))
    # Cache only queried local signed relations.
    from functools import lru_cache
    s=lru_cache(None)(s)
    return [(u,n+v,lambda a,b,u=u,v=v:s(a[v],b[u])) for u in range(n) for v in range(n)]

def sudoku_moments(name,S,n):
    data=[labels(g,n) for g in S];m=len(data);edges=sudoku_edges(n)
    for obs in (set(),{0},{0,1}):
        a=[exchange(x,y,edges,obs) for x,_ in data for y,_ in data];fourth=sum(v[0] for v in a);assert fourth==sigmoment(data,obs)
        hist=collections.Counter(v[1] for v in a);print(name,'obs',sorted(obs),'count',m,'relative_var',round(fourth/m**2-1,8),'components',dict(sorted(hist.items())),'frustrated',sum(v[2] for v in a))

def resample_tests():
    rng=random.Random(53);checked=0;worst=0
    for _ in range(200):
        d=rng.randrange(2,5);h=rng.randrange(2,5);X=[tuple(rng.randrange(6) for _ in range(d)) for _ in range(h)];K=rng.randrange(1,6)
        mu=[F(sum(x[i] for x in X),h) for i in range(d)];m=sum(mu)
        if not m:continue
        p=[x/m for x in mu]+[F(0)];C=sum((F(sum(x),1)/m-1)**2 for x in X)/h;out=[F(0)]*(d+1)
        for seq in itertools.product(X,repeat=K):
            z=[sum(a[i] for a in seq) for i in range(d)];tot=sum(z)
            if not tot:out[-1]+=F(1,h**K)
            else:
                for i,w in enumerate(z):out[i]+=F(w,tot*h**K)
        tv=sum(abs(a-b) for a,b in zip(p,out))/2;assert tv<= (C+F(1,4))/K and float(tv)<=.5*math.sqrt(float(C)/K)+1e-12
        worst=max(worst,float(tv));checked+=1
    print('exact finite resampling laws',checked,'max observed TV',worst)

def validate_recorded():
    for c,ref in [('original',ROOT/('results/mrv.csv' if (ROOT/'results/mrv.csv').exists() else 'shtuka_native/mrv.csv')),('te3',ROOT/('discovery/te3_mrv.csv' if (ROOT/'discovery').exists() else 'shtuka_discovery/te3_mrv.csv'))]:
        a=list(csv.DictReader(open(HERE/(c+'.csv'))));assert all(r['status']=='1' for r in a)
        assert ref.exists(), ref
        if ref.exists():
            b=list(csv.DictReader(open(ref)));assert len(a)==len(b) and all(x['name']==y['name'] and x['solution']==y['solution'] for x,y in zip(a,b))
        print(c,len(a),'unique corpus witnesses')
    cases={name:reference(p) for f in ('edges.tsv','many.tsv') for name,p in (l.split('\t') for l in (HERE/f).read_text().splitlines())}
    for f in ('edge_samples.csv','edge_samples8.csv','many_samples.csv','tree_many.csv'):
        rows=list(csv.DictReader(open(HERE/f)));a=[r for r in rows if r['status']=='1'];assert all(r['solution'] in cases[r['name']] for r in a);print(f,len(a),'verified samples of',len(rows))
    return cases

def main():
    cases=validate_recorded();recombination_tests();resample_tests();sudoku_moments('blank4',grids4(),2)
    for n in ('two','four','many36','many66'):sudoku_moments(n,cases[n],3)
    count=0;comp=0
    with tempfile.TemporaryDirectory() as td:
        pth=Path(td)/'one.tsv'
        for fn in ('edges.tsv','many.tsv'):
            for line in (HERE/fn).read_text().splitlines():
                name,p=line.split('\t');S=cases[name]
                if not S:continue
                pth.write_text(line+'\n')
                for seed in range(1,9):
                    x=subprocess.check_output([str(HERE/'sample'),str(pth),'0','1',str(seed)],text=True);r=list(csv.DictReader(x.splitlines()));got={(int(a['p0']),int(a['p1']),int(a['p2'])):complex(int(a['real']),int(a['imag'])) for a in r};expected=amp(S,seed);assert all(got.get(k,0)==v for k,v in expected.items()) and all(expected.get(k,0)==v for k,v in got.items()),(name,seed);count+=1;comp+=len(got)
    print('native exact conditional amplitude vectors',count,'individual entries',comp,'passed')
if __name__=='__main__':main()
