"""Independent exact grid references and native saturated-count checks."""
from pathlib import Path
from collections import Counter
from random import Random
import csv, subprocess, sys, tempfile
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path.insert(0,str(ROOT/('frontier' if (ROOT/'frontier').exists() else 'shtuka_frontier')))
from check import reference
SAMPLER=ROOT/('sampler' if (ROOT/'sampler').exists() else 'shtuka_sampler')

def check_rows(rows,ss,K):
    assert len(rows)==len(ss)
    for r,S in zip(rows,ss):
        c=int(r['count']);w=r['witnesses'].split(':') if r['witnesses'] else []
        assert c==min(K,len(S)),(r['name'],c,len(S),K)
        assert len(w)==len(set(w))==c and set(w)<=set(S)
        assert r['solution']==(w[0] if w else '')

def main():
    for f,ref in [('original',ROOT/('results/mrv.csv' if (ROOT/'results/mrv.csv').exists() else 'shtuka_native/mrv.csv')),('te3',ROOT/('discovery/te3_mrv.csv' if (ROOT/'discovery').exists() else 'shtuka_discovery/te3_mrv.csv'))]:
        b=list(csv.DictReader(open(ref)))
        for mode in ('','cycle_'):
            a=list(csv.DictReader(open(HERE/(mode+f+'.csv'))));assert len(a)==len(b) and all(x['name']==y['name'] and x['count']=='1' and x['solution']==y['solution']==x['witnesses'] for x,y in zip(a,b))
        print(f,len(b),'unique cases, base/cycle matched MRV')
    for f,K in [('edges',5),('many',64)]:
        ps=[p for n,p in (l.split('\t') for l in (SAMPLER/(f+'.tsv')).read_text().splitlines())];S=[reference(p) for p in ps];check_rows(list(csv.DictReader(open(HERE/(f+'.csv')))),S,K);print(f,'exact reference counts',[len(x) for x in S],'threshold',K)
    base=next(p for n,p in (l.split('\t') for l in (SAMPLER/'edges.tsv').read_text().splitlines()) if n=='complete');rng=Random(8172);ps=[]
    for _ in range(120):
        g=list(base)
        for i in rng.sample(range(81),rng.randrange(10,45)):g[i]='.'
        if rng.randrange(3)==0:g[rng.randrange(81)]=str(rng.randrange(1,10))
        ps.append(''.join(g))
    S=[reference(p) for p in ps];print('120 independent random clue grids:',dict(Counter(map(len,S))))
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'cases.tsv';f.write_text(''.join(f'{i}\t{p}\n' for i,p in enumerate(ps)))
        for K in (1,2,5,16):
            for mode in ('','local','pair','cycle'):
                args=[str(HERE/'layers'),str(f),str(K)]+([mode] if mode else [])
                r=subprocess.run(args,check=True,capture_output=True,text=True);check_rows(list(csv.DictReader(r.stdout.splitlines())),S,K)
    print('1920 native count and complete witness-list comparisons passed')
if __name__=='__main__':main()
