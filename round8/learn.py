"""Learn global quadratic implications from conditional affine deductions.
No recursive search: every probe is an exhaustive binary partition.
A stalled/capped pass is not an UNSAT result. Derived rows are chart-local.
"""
from meta import *

def from_space(R,P):
    # The base echelon space is immutable during each batch.
    Q=NativeQuotient.__new__(NativeQuotient);d=R.d
    Q.d=d;Q.P=dict(P);Q.R=R;Q.rank=len(P);Q.aff=affine(P,d);Q.bad=0 in P
    if Q.aff:return Q
    ns=[];n=0
    for i in range(len(R.m)):
        if i not in P:ns.append(1<<n);n+=1
        else:
            x=P[i]^(1<<i);v=0
            while x:
                j=(x&-x).bit_length()-1;x^=1<<j;v^=ns[j]
            ns.append(v)
    Q.width=n;Q.mul=[[ns[R.idx[(1<<j)|((1<<k) if k>=0 else 0)]] for k in range(-1,d)] for j in range(d)];Q.cache={}
    Q.w=(n+63)//64;Q.aw=(d+64)//64;w=Q.w
    Q.M=(c_uint64*(d*(d+1)*w))(*(x>>(64*i)&MASK for row in Q.mul for x in row for i in range(w)))
    Q.p=(c_uint64*(n*w))();Q.has=(c_uint8*n)();Q.out=(c_uint64*((d+1)*Q.aw))()
    return Q

def indicator_guards(b,ws):
    p={}
    for i,w in enumerate(ws):
        if not insert(p,1|(w<<1),1<<i)[0]:return []
    if len(p)!=len(b)+1:return []
    forms=[reduce(p,1<<j) for j in range(len(b)+1)]
    return [((xor(a for j,a in enumerate(b) if forms[j+1]>>i&1))<<1)|((forms[0]>>i)&1) for i in range(len(ws))]

def learn_equations(fs,d,sweeps=8,batch=32,mode='binary',seed=()):
    t=perf_counter();R=Ring(d,2);P={};st=dict(probes=0,fibers=0,failed=0,learned=0,sweeps=0)
    for r in quadratics(fs,d,R):add(P,r)
    for r in seed:add(P,r)
    st['initial_rank']=len(P);learned=list(seed)
    def finish(rows):
        st['rank']=len(P);st['seconds']=perf_counter()-t;st['rows']=learned
        return None if rows is None or 1 in rows else {v.bit_length()-2:(v>>1,v&1) for v in rows if v},st
    cnt=Counter(a for b,w in fs for a in b);cnt.update(a for b,w in fs for a in group_forms(b,w) if a)
    forms=sorted(set(cnt)|{1<<j for j in range(d)},key=lambda a:(-cnt[a],a.bit_count(),a))
    groups=[]
    if mode=='multi':
        for b,ws in sorted(fs,key=lambda f:(len(f[1]),-sum(cnt[a] for a in f[0]),len(f[0]))):
            gg=indicator_guards(b,ws)
            if gg:groups.append((b,ws,gg))
    for _ in range(sweeps):
        if 0 in P:return finish(None)
        if affine(P,d):return finish(affine(P,d))
        Q=from_space(R,P);st['sweeps']+=1;old=len(P)
        if groups:
            for b,ws,gg in groups:
                st['probes']+=1;rows=None;parts=[]
                for w,g in zip(ws,gg):
                    st['fibers']+=1;rs=Q.fiber(conditions(b,w))
                    if rs is None:
                        st['failed']+=1;return finish([g])
                    rows=meet(rows,canon(rs));parts.append((g,rs))
                if rows:return finish(rows)
                for g,rs in parts:
                    for p in rs:
                        r=R.prod(g,p);h=add(P,r)
                        if h>=0:st['learned']+=1;learned.append(r)
                        if h==0:return finish(None)
                if affine(P,d):return finish(affine(P,d))
                if batch and len(P)-old>=batch:break
            if batch and len(P)-old>=batch:continue
        for a in forms:
            st['probes']+=1;u=a<<1;xs=Q.fiber([u]);ys=Q.fiber([u|1]);st['fibers']+=2;st['failed']+=int(xs is None)+int(ys is None)
            if xs is None and ys is None:return finish(None)
            z=ys if xs is None else xs if ys is None else intersection(xs,ys)
            if z:return finish(z)
            # If p vanishes in l=b, (1+l+b)*p vanishes globally.
            for g,rs in ((u|1,xs),(u,ys)):
                for p in rs:
                    r=R.prod(g,p);h=add(P,r)
                    if h>=0:st['learned']+=1;learned.append(r)
                    if h==0:return finish(None)
            if affine(P,d):return finish(affine(P,d))
            if batch and len(P)-old>=batch:break
        if len(P)==old:break
    return finish([])

def substitute_rows(rows,chart,d2):
    R=Ring(len(chart),2);S=Ring(d2,2);cache={0:1};out=[]
    def mon(i):
        if i not in cache:
            m=R.m[i];q=1
            while m:
                h=(m&-m).bit_length()-1;m^=1<<h;q=S.prod(q,chart[h])
            cache[i]=q
        return cache[i]
    for row in rows:
        v=0
        while row:
            h=(row&-row).bit_length()-1;row^=1<<h;v^=mon(h)
        if v:out.append(v)
    return out

def descend_learn(fs,d,sweeps=8,batch=32,fallback=False,mode='binary',carry=False):
    info={'charts':[],'steps':[]};seed=[]
    while fs:
        Q,s=learn_equations(fs,d,sweeps,batch,mode,seed);learned=s.pop('rows');info['steps'].append(s)
        if Q is None:return None,0,info
        if not Q and fallback:
            f,dd,rest=descend_pair(fs,d);info['charts']+=rest['charts'];info['steps']+=rest['steps'];return f,dd,info
        if not Q:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in Q.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);seed=substitute_rows(learned,ch,d2) if carry else [];d=d2
    return fs,d,info

def test():
    from random import Random
    R=Random(519265);gain=0;learn=0
    for _ in range(600):
        d=R.randrange(1,11);fs=[]
        for i in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)));w=[j for j in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        ref=[x for x in range(1<<d) if all(sig(b,x) in w for b,w in fs)]
        for mode,carry in [('binary',False),('multi',True)]:
            f,dd,info=descend_learn(fs,d,sweeps=4,batch=8,mode=mode,carry=carry)
            sol=[] if f is None else [restore(x,info) for x in range(1<<dd) if all(sig(b,x) in w for b,w in f)]
            assert sorted(sol)==ref
            gain+=bool(ref) and dd<d;learn+=sum(s.get('learned',0) for s in info['steps'])
    print('learning 1200 exhaustive solution-set comparisons passed;',gain,'SAT gains;',learn,'learned quadratic pivots')
if __name__=='__main__':test()
