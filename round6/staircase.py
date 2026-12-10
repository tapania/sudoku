from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'round5'))
from native_poly import *
from descent import restore
from ctypes import c_uint64
lib2=CDLL(str(Path(__file__).with_name('staircase_kernel.so')))
lib2.staircase3.argtypes=[c_uint,c_uint,c_uint,c_uint,POINTER(c_uint64),POINTER(c_uint32),c_uint,c_int,POINTER(c_uint64),POINTER(c_uint64)]
lib2.staircase3.restype=c_int

def equations6(fs,d,workcap=100000,mode=1):
    t=perf_counter();R,n2,w2,M=maps(d);base=list(quadratics(fs,d,R));nr=len(base);W=(d+64)//64
    A=(c_uint64*(nr*w2))(*(x>>(64*j)&((1<<64)-1) for x in base for j in range(w2)))
    B=(c_uint64*((d+1)*W))();st=(c_uint64*8)();rc=lib2.staircase3(d,n2,len(R.m),nr,A,M,workcap,mode,B,st)
    if rc:raise Limit('allocation')
    Q={};bad=False
    for h in range(d+1):
        row=sum(int(B[h*W+j])<<(64*j) for j in range(W));ok,z=insert(Q,row>>1,row&1)
        if not ok and z:bad=True;break
    return None if bad else Q,dict(zip(('qrank','rank','work','canonical','xorwords','cubic','ambient_cubic','queued'),st))|{'seconds':perf_counter()-t,'gain':len(Q)}

def descend6(fs,d,mode=1,workcap=100000,rounds=100,sparse=False):
    info={'charts':[],'steps':[]}
    for _ in range(rounds):
        if not fs:break
        if sparse:
            from sparse_chart import sparsify
            fs,ch,*_=sparsify(fs,d);info['charts'].append(ch)
        Q,s=equations6(fs,d,workcap,mode);info['steps'].append(s)
        if Q is None:return None,0,info
        if not Q:break
        fs,d2,ch=affine_step(fs+[([v],[t]) for v,t in Q.values()],d)
        if fs is None:return None,0,info
        assert ch is not None and d2<d;info['charts'].append(ch);d=d2
    return fs,d,info

def test():
    from random import Random
    R=Random(519246);n=0;t=perf_counter()
    for k in range(600):
        d=R.randrange(1,11);fs=[]
        for _ in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        a,st=equations6(fs,d,mode=0);b,st2=equations6(fs,d,mode=1)
        assert (a is None)==(b is None)
        if a is not None:assert len(a)==len(b) and all(reduce(b,v)==t for v,t in a.values())
        assert st['rank']==st2['rank']
        e=sum(all(sig(b,x) in w for b,w in fs) for x in range(1<<d))
        for mode in (0,1,2):
            f,dd,info=descend6(fs,d,mode);actual=0 if f is None else sum(all(sig(b,x) in w for b,w in f) for x in range(1<<dd))
            assert actual==e
            if actual:
                x=next(x for x in range(1<<dd) if all(sig(b,x) in w for b,w in f));y=restore(x,info);assert all(sig(b,y) in w for b,w in fs)
            n+=1
    print('staircase',n,'transformed count checks, 600 batch rank comparisons',round(perf_counter()-t,3),'seconds')
if __name__=='__main__':test()
