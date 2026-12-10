"""Independent exact reference and native capped-count regression tests."""
from pathlib import Path
from random import Random
import csv, subprocess, tempfile, sys
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent

def reference(p):
    g=[int(x) if x not in '.0' else 0 for x in p];h=[0]*27;out=[]
    hs=[(i//9,9+i%9,18+(i//27)*3+(i%9)//3) for i in range(81)]
    for i,d in enumerate(g):
        if d:
            bit=1<<(d-1)
            if any(h[j]&bit for j in hs[i]):return []
            for j in hs[i]:h[j]|=bit
    def go():
        best=None
        for i,d in enumerate(g):
            if d:continue
            a,b,c=hs[i];r=511&~(h[a]|h[b]|h[c]);n=r.bit_count()
            if not n:return
            if best is None or n<best[0]:best=n,i,r
        if best is None:out.append(''.join(map(str,g)));return
        _,i,r=best
        while r:
            t=r&-r;r^=t;g[i]=t.bit_length()
            for j in hs[i]:h[j]^=t
            go()
            for j in hs[i]:h[j]^=t
            g[i]=0
    go();return out

def check_rows(rows,ss,K):
    assert len(rows)==len(ss)
    for r,S in zip(rows,ss):
        c=int(r['count']);w=r['witnesses'].split(':') if r['witnesses'] else []
        assert c==min(K,len(S)),(r['name'],c,len(S),K)
        assert len(w)==len(set(w))==c and set(w)<=set(S)
        assert r['solution']==(w[0] if w else '')

def choose(*ps):
    for p in ps:
        if p.exists():return p
    raise FileNotFoundError(ps)

def main():
    refs=[('original',choose(ROOT/'results/mrv.csv',ROOT.parent/'shtuka_native/mrv.csv')),('te3',ROOT/'discovery/te3_mrv.csv')]
    for f,ref in refs:
        b=list(csv.DictReader(ref.open()));ss=[[x['solution']] for x in b]
        for mode in range(7):check_rows(list(csv.DictReader((HERE/f'{f}_{mode}.csv').open())),ss,2)
        print(f,len(b),'unique cases, seven modes match independent MRV',flush=True)
    for f,K in [('edges',5),('many',64)]:
        file=choose(ROOT/'sampler'/f'{f}.tsv',ROOT/f'{f}.tsv');S=[reference(l.split('\t')[1]) for l in file.read_text().splitlines()]
        for mode in range(7):check_rows(list(csv.DictReader((HERE/f'{f}_{mode}.csv').open())),S,K)
        print(f,'reference counts',[len(x) for x in S],flush=True)
    base=next(p for n,p in (l.split('\t') for l in choose(ROOT/'sampler/edges.tsv',ROOT/'edges.tsv').read_text().splitlines()) if n=='complete');rng=Random(261210);ps=[]
    for _ in range(120):
        g=list(base)
        for i in rng.sample(range(81),rng.randrange(10,45)):g[i]='.'
        if rng.randrange(3)==0:g[rng.randrange(81)]=str(rng.randrange(1,10))
        ps.append(''.join(g))
    S=[reference(p) for p in ps]
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'cases.tsv';f.write_text(''.join(f'{i}\t{p}\n' for i,p in enumerate(ps)))
        for K in (1,2,5,16):
            for mode in range(7):
                r=subprocess.run([str(HERE/'native'),str(f),str(K),str(mode)],check=True,capture_output=True,text=True);check_rows(list(csv.DictReader(r.stdout.splitlines())),S,K)
    print('3360 native count and complete witness-list comparisons passed',flush=True)
if __name__=='__main__':main()
