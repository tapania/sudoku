"""Native packed Macaulay kernel, same derivations and caps as Python."""
from macaulay import Ring,quadratics
from implicit import *
from time import perf_counter
from ctypes import CDLL,c_uint64,c_uint32,c_uint,c_int,POINTER
from functools import lru_cache
lib=CDLL(str(Path(__file__).with_name('macaulay_kernel.so')))
lib.macaulay3.argtypes=[c_uint,c_uint,c_uint,c_uint,POINTER(c_uint64),POINTER(c_uint32),c_uint,c_int,POINTER(c_uint64),POINTER(c_uint)]
lib.macaulay3.restype=c_int
@lru_cache(maxsize=2)
def maps(d):
    R=Ring(d,3);n2=1+d+d*(d-1)//2;w2=(n2+63)//64
    M=(c_uint32*(d*n2))(*(R.idx[x|(1<<j)] for j in range(d) for x in R.m[:n2]));return R,n2,w2,M

def native_equations(fs,d,workcap=100000,saturate=True):
    t=perf_counter();R,n2,w2,M=maps(d);base=list(quadratics(fs,d,R));nr=len(base);W=(d+64)//64
    A=(c_uint64*(nr*w2))(*(x>>(64*j)&((1<<64)-1) for x in base for j in range(w2)))
    B=(c_uint64*((d+1)*W))();st=(c_uint*3)();rc=lib.macaulay3(d,n2,len(R.m),nr,A,M,workcap,saturate,B,st)
    if rc:raise Limit('allocation')
    Q={};bad=False
    for h in range(d+1):
        row=sum(int(B[h*W+j])<<(64*j) for j in range(W));ok,z=insert(Q,row>>1,row&1)
        if not ok and z:bad=True;break
    return None if bad else Q,{'degree':3,'quadratics':nr,'qrank':st[0],'rank':st[1],'gain':len(Q),'prolongations':st[2],'seconds':round(perf_counter()-t,4)}

def native_descend(fs,d,rounds=10,workcap=100000,saturate=True,sparse=False):
    info={'charts':[],'steps':[],'sparse':[]}
    for _ in range(rounds):
        if not fs:break
        if sparse:
            from sparse_chart import sparsify
            fs,ch,before,after,ns=sparsify(fs,d);info['charts'].append(ch);info['sparse'].append((before,after,ns))
        P,s=native_equations(fs,d,workcap,saturate);info['steps'].append(s)
        if P is None:return None,0,info
        if not P:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in P.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    from random import Random
    from macaulay import poly_equations
    R=Random(519241);t=perf_counter()
    for k in range(1200):
        d=R.randrange(1,11);fs=[]
        for _ in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)))
            w=[i for i in range(1<<len(b)) if R.randrange(3)]
            fs.append((b,w))
        for sat in (False,True):
            a,s=poly_equations(fs,d,3,saturate=sat);b,t2=native_equations(fs,d,saturate=sat)
            assert (a is None)==(b is None)
            if a is not None:
                assert len(a)==len(b) and all(reduce(b,v)==t for v,t in a.values())
            for key in ('quadratics','qrank','rank','prolongations'):assert s[key]==t2[key],(key,s,t2)
    print('native kernel',2400,'Python differential comparisons passed',round(perf_counter()-t,3),'seconds')
if __name__=='__main__':test()
