"""Round XIII weighted crossing signatures through packet separators.
15-piece partition data from tapania/shtuka-sat commit 4f716385, guarded.py.
Independent direct Walsh table from crossing sign formula. No SAT exponent claim.
"""
from separator import *
from functools import lru_cache

class Poly:
    def __init__(self,a=0):
        if isinstance(a,Poly):self.a=a.a;return
        if isinstance(a,(int,Fraction)):a=(a,)
        a=list(a)
        while a and not a[-1]:a.pop()
        self.a=tuple(a)
    def __bool__(self):return bool(self.a)
    def __hash__(self):return hash(self.a)
    def __eq__(self,b):return self.a==Poly(b).a
    def __neg__(self):return Poly([-x for x in self.a])
    def __abs__(self):return -self if self.a and next(x for x in self.a if x)<0 else self
    def __add__(self,b):
        b=Poly(b);return Poly([(self.a[i] if i<len(self.a) else 0)+(b.a[i] if i<len(b.a) else 0) for i in range(max(len(self.a),len(b.a)))])
    __radd__=__add__
    def __mul__(self,b):
        b=Poly(b);a=[0]*max(0,len(self.a)+len(b.a)-1)
        for i,x in enumerate(self.a):
            for j,y in enumerate(b.a):a[i+j]+=x*y
        return Poly(a)
    __rmul__=__mul__
    def __repr__(self):return repr(self.a)

PARTS = [
 (0, [72,144,288], []),
 (9, [24,35,196,256], [1,2,3,5,6,8,9,10,12]),
 (11,[22,34,132,262], [0,3,4,5,6,10,12]),
 (12,[30,43,197,326], [0,1,3,5,6,8,10,12]),
 (14,[21,40,128,322], [0,1,3,5,6,8,9,10,12]),
 (20,[8,49,70,384], [0,3,5,6,8,9,10,12]),
 (23,[13,33,68,261], [0,2,3,5,6,10,12]),
 (36,[10,19,67,129], [1,2,3,4,5,8,9,10,12]),
 (65,[28,32,192,259], [0,2,3,4,5,6,8,9,10,12]),
 (67,[20,38,134,258], [1,3,5,9,10,12]),
 (68,[29,46,198,323], [2,3,4,5,9,10,12]),
 (70,[16,42,133,320], [2,3,4,5,6,9,10,12]),
 (132,[14,48,64,385], [2,3,5,6,9,10,12]),
 (135,[12,37,69,257], [3,5,8,9,10,12]),
 (260,[11,17,66,131], [0,1,2,3,4,5,6,8,10,12]),
]

def solve(rows):
    p={}
    for a,b in rows:
        ok,z=insert(p,a,b)
        if not ok and z:return None
    x=0
    for h,(v,t) in sorted(p.items()):x|=(t^parity(v&x))<<h
    return x

@lru_cache(None)
def local():
    ps=[]
    for i,(a,B,Q) in enumerate(PARTS):
        # Dimension 9 is a fixed constant: independent annihilator basis.
        ann=basis(v for v in range(512) if all(not parity(v&b) for b in B))
        E=[(v<<1)|parity(v&a) for v in ann];forms=[]
        for j in range(len(B)):
            v=solve((b,int(j==k)) for k,b in enumerate(B));forms.append(set(bits(v))^({0} if parity(v&a) else set()))
        phase=set()
        for m in Q:
            q={0}
            for j in bits(m):q=prod(q,forms[j.bit_length()-1])
            phase^=q
        ps.append(normalize(E,phase,Poly([64,64] if i==0 else [32,-32])))
    return ps

@lru_cache(None)
def table():
    def sign(p,q):
        a,b,c=(p>>j&1 for j in range(3));d,e,f=(q>>j&1 for j in range(3));return 1-2*((a*(d+e+f)+b*(e+f)+c*f+d*b*c+a*e*c+a*b*f)&1)
    tab=[]
    for z in range(512):
        x,y,u=(z>>(3*j)&7 for j in range(3));v=x^y^u;tab.append(Poly([sign(x,y)*sign(v,u),sign(x,u)*sign(v,y)]))
    a=tab[:]
    for j in range(9):
        for w in range(512):
            if not w>>j&1:x,y=a[w],a[w^(1<<j)];a[w]=x+y;a[w^(1<<j)]=x+-y
    assert all(sum(evaluate(p,w) for p in local())==a[w] for w in range(512))
    return a

def chart(t,eq):
    p={}
    for a,b in eq:
        ok,z=insert(p,a,b)
        if not ok and z:return None
    rows=list(p.values());h=len(rows);cols=[sum(((a>>j)&1)<<i for i,(a,b) in enumerate(rows)) for j in range(9*t)];rhs=sum(b<<i for i,(a,b) in enumerate(rows));return h,cols,rhs

def pack_cross(t,eq,cap=512,greedy=False,tablebits=10):
    ch=chart(t,eq)
    if ch is None:return Poly(0),{}
    h,cols,rhs=ch;fs=[];ps=[]
    for i in range(t):
        b=basis(cols[9*i:9*i+9]);p=tagged(b);c=[coords(p,v) for v in cols[9*i:9*i+9]];a,_=compact(pull(z,c) for z in local());fs.append((b,[]));ps.append(a)
    if rhs:fs.append(([rhs],[]));ps.append([normalize((),(1,),Poly(1))])
    v,s=count_sep(fs,h,packets=ps,cap=cap,workcap=1000000,greedy=greedy,weighted=True,tablebits=tablebits)
    v=Poly(v)*Fraction(1,1<<h);assert all(int(x)==x for x in v.a);return v,s

def direct(t,eq):
    ch=chart(t,eq)
    if ch is None:return Poly(0)
    h,cols,rhs=ch;T=table();v=Poly(0)
    for w in range(1<<h):
        a=Poly(-1 if parity(rhs&w) else 1)
        for i in range(t):
            a*=T[local_form(cols[9*i:9*i+9],w)]
            if not a:break
        v+=a
    v*=Fraction(1,1<<h);return v

def ring_eq(t):
    return [((1<<(9*i+j))^(1<<(9*((i+1)%t)+3+j)),0) for i in range(t) for j in range(3)]

def ring_ref(t):
    T=table();a=[[T[x|(y<<3)] for y in range(8)] for x in range(8)];b=[[Poly(int(i==j)) for j in range(8)] for i in range(8)]
    for _ in range(t):b=[[sum(b[i][k]*a[k][j] for k in range(8)) for j in range(8)] for i in range(8)]
    return sum(b[i][i] for i in range(8))*Fraction(1,1<<(3*t))

def test():
    table();R=Random(519271);t0=perf_counter();limits=0;n=0
    for k in range(80):
        t=R.randrange(1,4);h=R.randrange(0, min(10,9*t)+1);x=R.getrandbits(9*t);eq=[(a,parity(a&x)) for a in (R.getrandbits(9*t) for j in range(h))];ref=direct(t,eq)
        try:v,s=pack_cross(t,eq,cap=2048)
        except Limit:limits+=1;continue
        assert v==ref,(t,eq,v,ref);n+=1
    print('crossing local spectrum 512 entries; random weighted exact comparisons',n,'limits',limits,'seconds',round(perf_counter()-t0,3))
    for t in (4,8,16,32,64):
        eq=ring_eq(t);a=perf_counter();ref=ring_ref(t);rt=perf_counter()-a;a=perf_counter()
        try:v,s=pack_cross(t,eq,cap=512);assert v==ref;print('crossing ring',t,'packet seconds',round(perf_counter()-a,6),'reference transfer seconds',round(rt,6),'peak',s['peak'],'boundary',s['boundary'],'work',s['work'],'table nodes',s['table_nodes'],'coefficient0',v.a[0] if v else 0)
        except Limit as e:print('crossing ring',t,'limit',str(e),'seconds',round(perf_counter()-a,6))
if __name__=='__main__':test()
