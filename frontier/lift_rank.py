"""2-adic rank profile of the unweighted box incidence matrix.
Eliminate units modulo 2^k; divide the all-even residual by two.
"""
import numpy as np
from box import blank, P
from time import perf_counter

def matrix():
    return np.unpackbits(np.array([list(r.to_bytes((len(P)+7)//8,'little')) for r in blank()],np.uint8),axis=1,bitorder='little')[:,:len(P)]

def profile(A,k):
    A=A.copy().astype(np.uint8);rs=[]
    for i in range(k):
        mask=(1<<(k-i))-1;d=0
        A&=mask
        while A.shape[0] and A.shape[1]:
            # Search for a unit pivot. This is a Schur-complement step over Z/2^j.
            q=np.flatnonzero(A&1)
            if not len(q):break
            r,c=divmod(int(q[0]),A.shape[1]);A[[0,r]]=A[[r,0]];A[:,[0,c]]=A[:,[c,0]]
            u=pow(int(A[0,0]),-1,mask+1)
            A=(A[1:,1:]-(A[1:,0,None]*A[None,0,1:]*u))&mask;d+=1
        rs.append(d)
        assert not np.any(A&1)
        A>>=1
    return rs
if __name__=='__main__':
    a=matrix();t=perf_counter();print('modular rank profile k=8:',profile(a,8),'seconds',perf_counter()-t,flush=True)
