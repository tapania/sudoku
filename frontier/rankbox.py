from itertools import combinations, permutations
from collections import defaultdict
from math import factorial,log2

def parts():
    all_=set(range(9));out=[]
    for a in combinations(range(9),3):
        rem=all_-set(a)
        for b in combinations(sorted(rem),3):
            c=rem-set(b)
            out.append((sum(1<<d for d in a),sum(1<<d for d in b),sum(1<<d for d in c)))
    return out

def rank(xs):
    B={}
    for x in xs:
        while x:
            h=x.bit_length()-1
            if h in B:x^=B[h]
            else:B[h]=x;break
    return len(B)

P=parts();ix={p:i for i,p in enumerate(P)}
def local(p):
    rows=[0]*1680;nn=0
    for a in permutations(range(9)):
        if any(c not in '.0' and int(c)!=d+1 for c,d in zip(p,a)):continue
        r=tuple(sum(1<<a[3*i+j] for j in range(3)) for i in range(3))
        c=tuple(sum(1<<a[3*i+j] for i in range(3)) for j in range(3))
        rows[ix[r]]|=1<<ix[c];nn+=1
    return nn,rank(rows),sum(bool(x) for x in rows)
if __name__=='__main__':
    for p in ('.'*9,'1'+'.'*8,'12'+'.'*7,'1...2....','123......','1...2...3','1234.....','123456...'):
        print(p,local(p),flush=True)
