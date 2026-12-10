from arithmetic import *
from ctypes import CDLL,c_uint64,c_uint,c_int,POINTER,byref
from pathlib import Path
lib=CDLL(str(Path(__file__).with_name('gauss64.so')))
lib.gauss64.argtypes=[c_uint,POINTER(c_uint64),c_uint64,c_uint,POINTER(c_uint)];lib.gauss64.restype=c_int

def encode(q,d):
    a=(c_uint64*d)();l=0;c=0
    for v in q:
        if not v:c=1
        elif v.bit_count()==1:l^=v
        else:
            x=v&-v;y=v^x;a[x.bit_length()-1]^=y;a[y.bit_length()-1]^=x
    return a,l,c

def run_encoded(d,a,l,c):
    e=c_uint();s=lib.gauss64(d,a,l,c,byref(e));assert s in (-1,0,1);return s*(1<<e.value)

def native(q,d):return run_encoded(d,*encode(q,d))

def test():
    R=Random(519265);t=perf_counter();qs=[]
    for i in range(3000):
        d=R.randrange(1,65);p=R.choice([2,4,8,16]);q={m for m in [0]+[1<<i for i in range(d)]+[a|b for a,b in combinations([1<<i for i in range(d)],2)] if R.randrange(p)==0};assert native(q,d)==gauss(q,d)
        if i<300:qs.append((q,d))
    print('native Gauss: 3000 differential checks',round(perf_counter()-t,3),'seconds')
    # Full encoding included, not just the native call.
    data=[]
    for i in range(400):
        d=64;q={m for m in [0]+[1<<i for i in range(d)]+[a|b for a,b in combinations([1<<i for i in range(d)],2)] if R.randrange(4)==0};data.append(q)
    t=perf_counter();a=[gauss(q,64) for q in data];py=perf_counter()-t
    t=perf_counter();b=[native(q,64) for q in data];ct=perf_counter()-t;assert a==b
    print('400 dense 64-bit phases: python',round(py,6),'C with encoding',round(ct,6),'speedup',round(py/ct,3))
if __name__=='__main__':test()
