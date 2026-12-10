"""Exact global minimum-weight coordinate basis via graded representative hulls.
A meta-solver built from the Round IV defect tree and Round V implicit hull.
Each state stores actual representative evaluations, not only their differences.
"""
from basis_meta import *
from cycle import setup
from collections import defaultdict

class Rep:
    def __init__(self):self.words=[];self.p={}
    def add(self,x):
        if not self.words:self.words.append(x);return
        if insert(self.p,x^self.words[0])[0]:self.words.append(x)
    def sum_into(self,a,b):
        x,y=a.words[0],b.words[0]
        for v in a.words:self.add(v^y)
        for v in b.words[1:]:self.add(x^v)

def grade_basis(fs,d,rankcap=8,widthcap=10,workcap=1000000):
    start=perf_counter();b=[list(b) for b,w in fs];costs=[True]*len(b);p={};bs=[];owned=[]
    # Assign every independent ambient observable to one owner factor.
    for bb in b:
        own=[]
        for j,a in enumerate(bb):
            if insert(p,a)[0]:own.append((j,len(bs)));bs.append(a)
        owned.append(own)
    for i in range(d):
        if insert(p,1<<i)[0]:b.append([1<<i]);owned.append([(0,len(bs))]);bs.append(1<<i);costs.append(False)
    assert len(bs)==d
    if not b:return [],0,dict(kappa=0,work=0,peak=0,seconds=perf_counter()-start)
    if max(map(len,b))>widthcap:raise Limit('local width cap')
    # Meta instance: original allowed labels irrelevant; ALL directions are candidates.
    fs2=[(a,list(range(1<<len(a)))) for a in b];s=setup(fs2,d);k=s['kappa']
    if k>rankcap:raise Limit('defect cap')
    dp=[None]*len(b);work=0;peak=0
    for i in reversed(s['order']):
        tab=defaultdict(dict)
        for j,w in enumerate(s['ws'][i]):
            v=sum(((w>>a)&1)<<z for a,z in owned[i]);r=Rep();r.add(v)
            acc={(s['local'][i][j],w.bit_count() if costs[i] else 0):r}
            for c in s['children'][i]:
                child=dp[c].get(s['keys'][c][0][j],{});out={}
                for (u,g),a in acc.items():
                    for (v,h),bb in child.items():
                        work+=1
                        if work>workcap:raise Limit('work cap')
                        key=u^v,g+h
                        if key not in out:out[key]=Rep()
                        out[key].sum_into(a,bb)
                acc=out
            key=s['keys'][i][1][j] if i else 0;t=tab[key]
            for z,a in acc.items():
                if z not in t:t[z]=Rep()
                for v in a.words:t[z].add(v)
        dp[i]=tab;peak=max(peak,sum(len(t) for t in tab.values()))
        for c in s['children'][i]:dp[c]=None
    # At zero syndrome, union affine representatives of every exact weight.
    # Their LINEAR span equals span of all true words of that weight.
    C=columns(fs,d);p={};B=[];total=0;charts={}
    for j,a in enumerate(bs):assert insert(charts,a,1<<j)[0]
    for (z,w),a in sorted(dp[0][0].items(),key=lambda z:z[0][1]):
        if z:continue
        for y in a.words:
            if not insert(p,y)[0]:continue
            v=0
            for h,(r,t) in sorted(charts.items()):v|=(((r&v).bit_count()^(y&t).bit_count())&1)<<h
            assert sig(bs,v)==y and sum((v&a).bit_count()&1 for bb,_ in fs for a in bb)==w
            B.append(v);total+=w
            if len(B)==d:return B,total,dict(kappa=k,work=work,peak=peak,seconds=perf_counter()-start)
    raise AssertionError('basis not found')

def test():
    from random import Random
    R=Random(519262);done=skipped=0
    for _ in range(250):
        d=R.randrange(1,9);fs=[]
        for j in range(R.randrange(0,6)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,4)));fs.append((b,[0]))
        try:B,w,info=grade_basis(fs,d)
        except Limit:skipped+=1;continue
        assert w==minimum_basis(columns(fs,d),full=True)[1] and len(basis(B))==d;done+=1
    print('graded exact basis comparisons',done,'limits',skipped,flush=True)
    for d in (16,32,64,96):
        mix=[(1<<i)|R.getrandbits(i) for i in range(d)];fs=[([mix[i],mix[(i+1)%d]],[0,1,2]) for i in range(d)]
        t=perf_counter();B,w,info=grade_basis(fs,d,workcap=2000000);assert w==2*d
        _,_,old,sh,_=sparsify(fs,d);B2,w2,n=minimum_basis(columns(fs,d),order=3)
        print('hidden cycle',d,'initial',old,'shear',sh,'pool3',w2,'global',w,info,flush=True)
if __name__=='__main__':test()
