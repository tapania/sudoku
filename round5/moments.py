"""Polynomial-space exact affine hull by signed tree contraction.
At most rank independent parity tests; each either proves an equation or adds
an independent witness. Witness extraction uses prefix conditioning.
"""
from implicit import *
from collections import defaultdict
from time import perf_counter

class Oracle:
    def __init__(self,fs,d,cap=12):
        self.s=s=setup(fs,d);self.bs=[];self.P={};self.local=[];self.calls=0
        if not s['q']:
            self.empty=False;self.r=0;self.defects=[];return
        a=hull(s);self.empty=a is None or reduce(a[1],a[0]) is None
        self.r=0 if self.empty else len(a[1]);
        if self.r>cap:raise Limit()
        piv=sorted(a[1]) if not self.empty else []
        self.defects=[[sig([1<<j for j in piv],x) for x in l] for l in s['local']]
        for b,ws in zip(s['bs'],s['ws']):
            own=[]
            for j,x in enumerate(b):
                if insert(self.P,x)[0]:own.append((j,len(self.bs)));self.bs.append(x)
            self.local.append([sum(((w>>j)&1)<<i for j,i in own) for w in ws])
    def moment(self,z=0,allowed=None):
        self.calls+=1;s=self.s
        if self.empty:return 0
        if not s['q']:return 1
        keys=s['keys'];out=[None]*s['q'];total=0
        # Character z over the owned coordinate chart. No extra defect dimension.
        for u in range(1<<self.r):
            for i in reversed(s['order']):
                tab=defaultdict(int)
                for j in range(len(s['ws'][i])) if allowed is None else allowed[i]:
                    a=1-2*(((u&self.defects[i][j]).bit_count()+(z&self.local[i][j]).bit_count())&1)
                    for c in s['children'][i]:
                        a*=out[c].get(keys[c][0][j],0)
                        if not a:break
                    key=keys[i][1][j] if i else 0;tab[key]+=a
                out[i]=tab
            total+=out[0].get(0,0)
        assert total%(1<<self.r)==0
        return total>>self.r
    def find(self,z=0,b=0):
        # Return owned coordinates of a globally consistent satisfying assignment.
        s=self.s
        if not s['q']:return 0
        allowed=[list(range(len(w))) for w in s['ws']]
        for i in s['order']:
            for j in allowed[i]:
                allowed[i]=[j];n=self.moment(0,allowed)
                if z:n=(n+(1-2*b)*self.moment(z,allowed))//2
                if n>0:break
            else:raise AssertionError('no witness')
        return xor(self.local[i][a[0]] for i,a in enumerate(allowed))

def moment_hull(fs,d,cap=12):
    o=Oracle(fs,d,cap);n=o.moment();info={'rho':o.r,'tests':0,'calls':0,'count':n,'witnesses':0}
    if not n:
        info['calls']=o.calls;return None,info
    a=o.find();P={};Q={};D=len(o.bs);info['witnesses']=1
    while len(P)+len(Q)<D:
        z=next(z for z in nullspace([v for v,t in P.values()],D) if reduce(Q,z) is None)
        val=(a&z).bit_count()&1;m=o.moment(z);info['tests']+=1
        if m==(1-2*val)*n:
            assert insert(Q,z)[0]
        else:
            w=o.find(z,1^val);assert (w&z).bit_count()%2!=val
            assert insert(P,w^a)[0];info['witnesses']+=1
    info['calls']=o.calls
    assert info['tests']==D
    return (o.bs,a,P),info

def test():
    from random import Random
    R=Random(519239);t=perf_counter();mx=0;ws=0;ct=0;tests=0;complete=0
    for k in range(800):
        d=R.randrange(1,9);fs=[]
        for _ in range(R.randrange(0,8)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,5)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)]
        ans,st=moment_hull(fs,d,cap=100);assert (ans is None)==(not ref)
        if ans is not None:
            bs,a,p=ans;v=[sig(bs,x) for x in ref];q=basis(x^v[0] for x in v)
            assert len(q)==len(p) and reduce(p,a^v[0]) is not None and all(reduce(p,x^a) is not None for x in v)
            assert st['count']<<(d-len(bs))==len(ref)
        mx=max(mx,st['calls']);ws+=st['witnesses'];ct+=st['calls'];tests+=st['tests'];complete+=ans is not None
    print('signed moment hull',800,'exhaustive comparisons',complete,'SAT',ws,'witnesses',tests,'parity tests',ct,'calls, max',mx,'seconds',round(perf_counter()-t,3))
if __name__=='__main__':test()
