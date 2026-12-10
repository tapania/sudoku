"""Full affine span of single-digit Sudoku templates, from local swaps."""
from itertools import permutations, product, combinations
from random import Random

def rank(xs):
    B={}
    for x in xs:
        while x:
            h=x.bit_length()-1
            if h not in B:B[h]=x;break
            x^=B[h]
    return len(B)

def template(n, rows, cols):
    s=n*n
    return sum(1<<((b*n+rows[b][t])*s+t*n+cols[t][b]) for b in range(n) for t in range(n))

def rect(s,r,q,c,d):return (1<<(r*s+c))^(1<<(r*s+d))^(1<<(q*s+c))^(1<<(q*s+d))

def swaps(n):
    s=n*n
    # Construct two valid templates realizing each admissible rectangle.
    for r,q in combinations(range(s),2):
        for c,d in combinations(range(s),2):
            b,t=r//n,c//n;bb,tt=q//n,d//n
            if (b==bb)==(t==tt):continue
            rows=[list(range(n)) for _ in range(n)];cols=[list(range(n)) for _ in range(n)]
            def assign(p,i,v):j=p.index(v);p[i],p[j]=p[j],p[i]
            assign(rows[b],t,r%n);assign(cols[t],b,c%n)
            if b==bb:
                # Preserve first assignment; choose second distinct position.
                assign(rows[b],tt,q%n);assign(cols[tt],b,d%n)
                x=template(n,rows,cols);rows[b][t],rows[b][tt]=rows[b][tt],rows[b][t]
            else:
                assign(rows[bb],t,q%n);assign(cols[t],bb,d%n)
                x=template(n,rows,cols);cols[t][b],cols[t][bb]=cols[t][bb],cols[t][b]
            y=template(n,rows,cols);assert x^y==rect(s,r,q,c,d)
            yield x^y

def tests():
    for n in (2,3):
        P=list(permutations(range(n)));ts=[template(n,p[:n],p[n:]) for p in product(P,repeat=2*n)]
        assert len(set(ts))==len(ts)
        r=rank(t^ts[0] for t in ts);assert r==n**4-3*n*n+2*n
        print(f'n={n}: all {len(ts)} templates, affine rank {r}')
    for n in (2,3,4,5):
        s=n*n;r=rank(swaps(n));assert r==s*s-3*s+2*n
        print(f'n={n}: constructive swap span rank {r}, predicted {s*s-3*s+2*n}')

if __name__=='__main__':tests()
