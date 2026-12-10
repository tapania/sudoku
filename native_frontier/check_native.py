"""Independent checks of native box solver, including complex phase probes.
Reference enumeration only on small cases; large corpus compared to saved MRV.
"""
from pathlib import Path
from itertools import product
from collections import Counter,defaultdict
import csv, subprocess, random, sys, tempfile
HERE=Path(__file__).resolve().parent
# Repository paths, or explicit local research directories for the development run.
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'frontier' if (ROOT/'frontier').exists() else ROOT/'shtuka_frontier'))
from check import reference
from box import valid
P=[(a,b,511^a^b) for a in range(512) if a.bit_count()==3 for b in range(512) if b.bit_count()==3 and not a&b]
PI={p:i for i,p in enumerate(P)}
T=[]
for a in P:
    T.append({(j,PI[tuple(511^x^y for x,y in zip(a,b))]):t for t,(j,b) in enumerate((j,b) for j,b in enumerate(P) if all(not(x&y) for x,y in zip(a,b)))})
assert all(len(t)==56 for t in T)
MASK=(1<<64)-1
def rnd(s):
    s^=(s<<13)&MASK;s^=s>>7;s^=(s<<17)&MASK;return s

def weights(seed,mode):
    s=seed or 1
    if mode=='weighted':
        out=[]
        for _ in range(9*2*1680):s=rnd(s);out.append(1+s%255)
    else:
        out=[]
        for _ in range(6*1680*56):s=rnd(s);out.append(s)
    return out

def labels(g,n=3):
    s=n*n;row=[];col=[];sign=1
    for i in range(n):
        rr=[]
        for j in range(n):
            b=[[int(g[(n*i+r)*s+n*j+c])-1 for c in range(n)] for r in range(n)]
            r=tuple(sum(1<<d for d in a) for a in b);c=tuple(sum(1<<b[r][j] for r in range(n)) for j in range(n));rr.append(r)
            if i==0:col.append([])
            col[j].append(c)
            sign*=(-1)**sum(b[r][j]>b[t][j] for j in range(n) for r in range(n) for t in range(r+1,n))
        row.append(tuple(rr))
    return tuple(row)+tuple(map(tuple,col)),sign

def signature(g):
    lab,sg=labels(g);ids=[tuple(PI[x] for x in t) for t in lab];return ids,sg

def gf(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a=(a<<1)^(0x11b if a&128 else 0)
    return z

def expected(S,mode,seed,ws):
    if mode=='parity':return len(S)%2
    if mode=='weighted':
        z=0
        for g in S:
            ids,_=signature(g);a=1
            for i in range(3):
                for j in range(3):
                    e=3*i+j;a=gf(a,ws[(e*2)*1680+ids[i][j]]);a=gf(a,ws[(e*2+1)*1680+ids[3+j][i]])
            z^=a
        return z
    q=241 if mode.startswith('phase') else 251
    iroot=next(i for i in range(1,241) if i*i%241==240);z=0
    for g in S:
        ids,sg=signature(g);a=sg
        for v,(i,j,k) in enumerate(ids):
            r=ws[(v*1680+i)*56+T[i][j,k]]
            if mode=='signed':w=1 if r&1 else -1
            elif mode=='field':w=1+r%250
            else:w=[1,iroot,-1,-iroot][r&3];w=-w if mode=='phaseconj' and r&1 else w
            a=a*w%q
        z=(z+a)%q
    return z

def run(path,mode,seed=737):
    x=subprocess.run([str(HERE/'native_box'),str(path),mode,str(seed)],check=True,capture_output=True,text=True)
    return list(csv.DictReader(x.stdout.splitlines()))

def moment(S,n,group=False):
    # Fourth-root phase moments exactly by multiset signature collisions.
    lab=[labels(g,n) for g in S];m=len(lab);signed=defaultdict(int);unsigned=Counter()
    for a,sa in lab:
        for b,sb in lab:
            if group:a1=tuple((a[i],a[i+n]) for i in range(n));b1=tuple((b[i],b[i+n]) for i in range(n))
            else:a1,b1=a,b
            key=tuple(tuple(sorted((x,y))) for x,y in zip(a1,b1));signed[key]+=sa*sb;unsigned[key]+=1
    fourth=sum(x*x for x in signed.values());u4=sum(x*x for x in unsigned.values());d=n if group else 2*n
    assert fourth<=u4<=m+(1<<d)*m*(m-1)
    return fourth/m**2-1,u4/m**2-1,len(signed)

def grids4():
    from itertools import permutations
    rows=list(permutations('1234'));out=[]
    for a,b,c,d in product(rows,repeat=4):
        g=(a,b,c,d)
        if all(len({g[r][k] for r in range(4)})==4 for k in range(4)) and all(len({g[r][k] for r in range(i,i+2) for k in range(j,j+2)})==4 for i in (0,2) for j in (0,2)):out.append(''.join(map(''.join,g)))
    assert len(out)==288;return out

def main():
    edgefile=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'frontier'/'edges.tsv';edges=[p for name,p in (x.split('\t') for x in edgefile.read_text().splitlines())];base=edges[-1];rr=random.Random(7132);cases=edges[:]
    for _ in range(80):
        g=list(base)
        for i in rr.sample(range(81),rr.randrange(10,36)):g[i]='.'
        if rr.randrange(4)==0:g[rr.randrange(81)]=str(rr.randrange(1,10))
        cases.append(''.join(g))
    S=[reference(p) for p in cases];hist=Counter(map(len,S));print('independent exact-count reference',dict(hist),flush=True)
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'cases.tsv';f.write_text(''.join(f'{i}\t{p}\n' for i,p in enumerate(cases)))
        for mode,base_mode in [('parity','parity'),('gac','parity'),('gac-triangle','parity'),('gac-cycle','parity'),('weighted-gac','weighted'),('signed-gac','signed'),('field-gac','field'),('phase-gac','phase'),('phaseconj-gac','phaseconj')]:
            ws=weights(737,base_mode) if base_mode!='parity' else None
            a=run(f,mode);assert len(a)==len(S)
            for i,(r,ss) in enumerate(zip(a,S)):
                val=int(r['value']);exp=expected(ss,base_mode,737,ws);assert val==exp or val==-2 and not ss,(mode,i,val,exp,len(ss));assert val<=0 or r['solution'] in ss
            print(mode,len(a),'oracle+valid witness checks passed',flush=True)
        # 12 independent seeds on multiple-solution edge cases; signed conjugate
        # values must reconstruct the actual Gaussian integer, not just parity.
        f.write_text(''.join(f'{i}\t{p}\n' for i,p in enumerate(edges)))
        vals=Counter();N=12
        for seed in range(1,N+1):
            ws=weights(seed,'phase');a=run(f,'phase-gac',seed);b=run(f,'phaseconj-gac',seed)
            for i,(r,t,ss) in enumerate(zip(a,b,S[:4])):
                if not ss:continue
                x,y=int(r['value']),int(t['value']);assert x==expected(ss,'phase',seed,ws) and y==expected(ss,'phaseconj',seed,ws);q=241;iroot=next(z for z in range(1,q) if z*z%q==q-1);real=((x+y)*pow(2,-1,q))%q;imag=((x-y)*pow(2*iroot,-1,q))%q;real=real-q if real>q//2 else real;imag=imag-q if imag>q//2 else imag;vals[i]+=real*real+imag*imag
        print('phase conjugate probes',N,'sample mean |A|^2:',{k:v/N for k,v in vals.items()},flush=True)
    s4=grids4();print('exact complex relative variances (signed, unsigned, signatures)')
    for name,ss,n in [('blank4',s4,2)]+[(str(i),ss,3) for i,ss in enumerate(S[:4]) if ss]:
        print(name,len(ss),'nodes',moment(ss,n),'matched pairs',moment(ss,n,True),flush=True)
    print('all native reference comparisons passed')
if __name__=='__main__':main()
