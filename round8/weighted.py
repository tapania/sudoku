"""Cost-filtered affine representative contraction for solver meta-optimization.
A representative is an actual point with an actual cost; rank is taken after
homogenization, so every prefix cost threshold preserves the affine hull.
"""
from graded import *

def representatives(points):
    p={};out=[]
    for cost,v in sorted(set(points)):
        if insert(p,(v<<1)|1)[0]:out.append((cost,v))
    return out

def product_reps(a,b):
    if not a or not b:return []
    ca,x=a[0];cb,y=b[0]
    return representatives([(c+cb,v^y) for c,v in a]+[(ca+c,x^v) for c,v in b[1:]])

def weighted_basis(fs,d,rankcap=10,widthcap=10,workcap=1000000):
    start=perf_counter();b=[list(b) for b,w in fs];costs=[True]*len(b);p={};bs=[];owned=[]
    for bb in b:
        own=[]
        for j,a in enumerate(bb):
            if insert(p,a)[0]:own.append((j,len(bs)));bs.append(a)
        owned.append(own)
    for i in range(d):
        if insert(p,1<<i)[0]:b.append([1<<i]);owned.append([(0,len(bs))]);bs.append(1<<i);costs.append(False)
    if not b:return [],0,dict(kappa=0,work=0,peak=0,seconds=perf_counter()-start)
    if max(map(len,b))>widthcap:raise Limit('local width cap')
    s=setup([(a,list(range(1<<len(a)))) for a in b],d);k=s['kappa']
    if k>rankcap:raise Limit('defect cap')
    dp=[None]*len(b);work=0;peak=0;peak_reps=0
    for i in reversed(s['order']):
        tab=defaultdict(dict)
        for j,w in enumerate(s['ws'][i]):
            v=sum(((w>>a)&1)<<z for a,z in owned[i]);acc={s['local'][i][j]:[(w.bit_count() if costs[i] else 0,v)]}
            for c in s['children'][i]:
                child=dp[c].get(s['keys'][c][0][j],{});out={}
                for u,a in acc.items():
                    for v,bb in child.items():
                        work+=1
                        if work>workcap:raise Limit('work cap')
                        key=u^v;out[key]=representatives(out.get(key,[])+product_reps(a,bb))
                acc=out
            key=s['keys'][i][1][j] if i else 0;t=tab[key]
            for z,a in acc.items():t[z]=representatives(t.get(z,[])+a)
        dp[i]=tab;peak=max(peak,sum(len(t) for t in tab.values()));peak_reps=max(peak_reps,sum(len(a) for t in tab.values() for a in t.values()))
        for c in s['children'][i]:dp[c]=None
    p={};B=[];total=0;charts={}
    for j,a in enumerate(bs):assert insert(charts,a,1<<j)[0]
    for w,y in dp[0][0][0]:
        if not insert(p,y)[0]:continue
        v=0
        for h,(r,t) in sorted(charts.items()):v|=(((r&v).bit_count()^(y&t).bit_count())&1)<<h
        assert sig(bs,v)==y and sum((v&a).bit_count()&1 for bb,_ in fs for a in bb)==w
        B.append(v);total+=w
    assert len(B)==d
    return B,total,dict(kappa=k,work=work,peak=peak,peak_reps=peak_reps,seconds=perf_counter()-start)

def test():
    from random import Random
    R=Random(519263);n=0
    def space(A,t):return len(basis((v<<1)|1 for c,v in A if c<=t))
    for i in range(1000):
        A=[(R.randrange(10),R.randrange(32)) for _ in range(R.randrange(1,20))];B=[(R.randrange(10),R.randrange(32)) for _ in range(R.randrange(1,20))]
        ref=[(c+d,x^y) for c,x in A for d,y in B];got=product_reps(representatives(A),representatives(B));
        for t in range(19):
            p=basis((v<<1)|1 for c,v in got if c<=t);q=basis((v<<1)|1 for c,v in ref if c<=t);assert len(p)==len(q) and len(basis(p+q))==len(p)
        assert set(got)<=set(ref);n+=1
    print(n,'weighted product sublevel-span comparisons passed',flush=True)
    done=skipped=0
    for _ in range(500):
        d=R.randrange(1,10);fs=[]
        for j in range(R.randrange(0,7)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)));fs.append((b,[0]))
        try:B,w,info=weighted_basis(fs,d)
        except Limit:skipped+=1;continue
        assert w==minimum_basis(columns(fs,d),full=True)[1] and len(basis(B))==d;done+=1
    print('weighted global basis comparisons',done,'limits',skipped,flush=True)
    for d in (16,32,64,96,128,256):
        mix=[(1<<i)|R.getrandbits(i) for i in range(d)];fs=[([mix[i],mix[(i+1)%d]],[0,1,2]) for i in range(d)]
        B,w,info=weighted_basis(fs,d);assert w==2*d
        print('hidden cycle',d,'initial',sum(x.bit_count() for x in columns(fs,d)),'global',w,info,flush=True)
if __name__=='__main__':test()
