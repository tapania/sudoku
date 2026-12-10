from quotient import *
from ctypes import c_uint8
lib3=CDLL(str(Path(__file__).with_name('fiber_kernel.so')))
lib3.fiber2.argtypes=[c_uint,c_uint,c_uint,POINTER(c_uint64),POINTER(c_uint64),POINTER(c_uint64),POINTER(c_uint8),POINTER(c_uint64)]
lib3.fiber2.restype=c_int
MASK=(1<<64)-1
class NativeQuotient(Quotient):
    def __init__(self,fs,d):
        super().__init__(fs,d)
        if self.aff:return
        self.w=(self.width+63)//64;self.aw=(d+64)//64;w=self.w
        self.M=(c_uint64*(d*(d+1)*w))(*(x>>(64*i)&MASK for row in self.mul for x in row for i in range(w)))
        self.p=(c_uint64*(self.width*w))();self.has=(c_uint8*self.width)();self.out=(c_uint64*((d+1)*self.aw))()
    def fiber(self,rows):
        aw=self.aw;A=(c_uint64*(len(rows)*aw))(*(x>>(64*i)&MASK for x in rows for i in range(aw)))
        rc=lib3.fiber2(self.d,self.width,len(rows),A,self.M,self.p,self.has,self.out)
        if rc<0:raise Limit('allocation')
        if rc:return None
        return [v for h in range(1,self.d+1) if (v:=sum(int(self.out[h*aw+i])<<(64*i) for i in range(aw)))]

def test():
    from random import Random
    R=Random(519249);n=0;t=perf_counter()
    for k in range(800):
        d=R.randrange(1,13);fs=[]
        for _ in range(R.randrange(0,10)):
            b=basis(R.randrange(1<<d) for _ in range(R.randrange(1,6)));w=[i for i in range(1<<len(b)) if R.randrange(3)];fs.append((b,w))
        a=Quotient(fs,d);b=NativeQuotient(fs,d)
        if a.aff:continue
        for _ in range(6):
            rows=[R.randrange(1<<(d+1)) for _ in range(R.randrange(1,5))];x=a.fiber(rows);y=b.fiber(rows)
            assert (x is None)==(y is None)
            if x is not None:assert len(x)==len(y) and len(intersection(x,y))==len(x)
            n+=1
    print('native fiber',n,'Python differential comparisons passed',round(perf_counter()-t,3),'seconds')
if __name__=='__main__':test()
