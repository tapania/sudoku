"""Independent reference for matched-pair phase oracle."""
from check_native import signature, T, MASK, HERE, reference, run, grids4, moment
from pathlib import Path
from collections import Counter
import tempfile, subprocess, csv, random, sys

def mix(z):
    z=(z+0x9e3779b97f4a7c15)&MASK
    z=((z^(z>>30))*0xbf58476d1ce4e5b9)&MASK
    z=((z^(z>>27))*0x94d049bb133111eb)&MASK
    return z^(z>>31)

def expected(S,seed,conj):
    q=241;i=next(x for x in range(1,q) if x*x%q==q-1);w=[1,-i if conj else i,-1,i if conj else -i];res=0
    for g in S:
        ids,sg=signature(g);a=sg;ids=[t[0]*56+T[t[0]][t[1],t[2]] for t in ids]
        for k in range(3):a=a*w[mix(seed^((k<<34)|(ids[k]<<17)|ids[k+3]))&3]%q
        res=(res+a)%q
    return res

def probe(path,seed,conj):
    return list(csv.DictReader(subprocess.run([str(HERE/'pair_phase'),str(path),'conj' if conj else 'phase',str(seed)],check=True,text=True,capture_output=True).stdout.splitlines()))

def main():
    edgefile=Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent/'frontier'/'edges.tsv';edges=[p for name,p in (x.split('\t') for x in edgefile.read_text().splitlines())];base=edges[-1];rr=random.Random(7132);cases=edges[:]
    for _ in range(80):
        g=list(base)
        for i in rr.sample(range(81),rr.randrange(10,36)):g[i]='.'
        if rr.randrange(4)==0:g[rr.randrange(81)]=str(rr.randrange(1,10))
        cases.append(''.join(g))
    S=[reference(p) for p in cases]
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'cases.tsv';f.write_text(''.join(f'{i}\t{p}\n' for i,p in enumerate(cases)))
        for conj in (False,True):
            a=probe(f,737,conj);assert len(a)==84
            for i,(r,ss) in enumerate(zip(a,S)):
                val=int(r['value']);exp=expected(ss,737,conj);assert val==exp or val==-2 and not ss,(i,val,exp);assert val<=0 or r['solution'] in ss
        f.write_text(''.join(f'{i}\t{p}\n' for i,p in enumerate(edges)));sums=Counter()
        for seed in range(1,13):
            a,b=probe(f,seed,False),probe(f,seed,True)
            for i,(r,t,ss) in enumerate(zip(a,b,S[:4])):
                if not ss:continue
                x,y=int(r['value']),int(t['value']);assert x==expected(ss,seed,False) and y==expected(ss,seed,True);q=241;iroot=next(z for z in range(1,q) if z*z%q==q-1);re=((x+y)*pow(2,-1,q))%q;im=((x-y)*pow(2*iroot,-1,q))%q;re=re-q if re>q//2 else re;im=im-q if im>q//2 else im;sums[i]+=re*re+im*im
        print('168 matched-pair oracle and witness checks passed; 12 conjugate probes on edge cases: mean |A|^2', {k:v/12 for k,v in sums.items()})
if __name__=='__main__':main()
