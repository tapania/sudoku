"""Independent exact grid references and native saturated-count checks."""
from pathlib import Path
from collections import Counter
from random import Random
import csv, subprocess, sys, tempfile
from itertools import permutations
from matrix_free import basis
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path.insert(0,str(ROOT/('frontier' if (ROOT/'frontier').exists() else 'shtuka_frontier')))
from check import reference
SAMPLER=ROOT/('sampler' if (ROOT/'sampler').exists() else 'shtuka_sampler')

def label_tuple(grid):
    # Each band/stack is determined by its three ordered partition labels.
    # Distinct tuples correspond exactly to distinct local configurations.
    rows=[];cols=[]
    for i in range(3):
        rows.append(tuple(tuple(sorted(grid[(3*i+r)*9+3*j+c] for c in range(3))) for j in range(3) for r in range(3)))
        cols.append(tuple(tuple(sorted(grid[(3*j+r)*9+3*i+c] for r in range(3))) for j in range(3) for c in range(3)))
    return tuple(rows+cols)

def true_width(S,order):
    tuples=[label_tuple(g) for g in S];out=[]
    for i in range(7):
        cols={};rows={}
        for g in tuples:
            a=tuple(g[j] for j in order[:i]);b=tuple(g[j] for j in order[i:]);j=cols.setdefault(b,len(cols));rows[a]=rows.get(a,0)|(1<<j)
        out.append(len(basis(rows.values())))
    return out

def check_rows(rows,ss,K,allow_limit=False):
    assert len(rows)==len(ss);completed=0
    for r,S in zip(rows,ss):
        c=int(r['count']);w=r['witnesses'].split(':') if r['witnesses'] else []
        if c<0 and allow_limit:assert not w;continue
        assert c==min(K,len(S)),(r['name'],c,len(S),K)
        assert len(w)==len(set(w))==c and set(w)<=set(S)
        assert r['solution']==(w[0] if w else '')
        if r.get('exactcount'):assert int(r['exactcount'])==len(S)
        if r.get('rankprofile'):
            order=list(map(int,r['orderprofile'].split(':')));assert sorted(order)==list(range(6))
            assert list(map(int,r['rankprofile'].split(':')))==true_width(S,order)
        completed+=1
    return completed

def main():
    for f,ref in [('original',ROOT/('results/mrv.csv' if (ROOT/'results/mrv.csv').exists() else 'shtuka_native/mrv.csv')),('te3',ROOT/('discovery/te3_mrv.csv' if (ROOT/'discovery').exists() else 'shtuka_discovery/te3_mrv.csv'))]:
        b=list(csv.DictReader(open(ref)))
        for mode in ('','cycle_','observable_','tree_','compile_'):
            a=list(csv.DictReader(open(HERE/(mode+f+'.csv'))));assert len(a)==len(b) and all(x['name']==y['name'] and x['count']=='1' and x['solution']==y['solution']==x['witnesses'] for x,y in zip(a,b))
        print(f,len(b),'unique cases, all five modes matched MRV')
    for f,K in [('edges',5),('many',64)]:
        ps=[p for n,p in (l.split('\t') for l in (SAMPLER/(f+'.tsv')).read_text().splitlines())];S=[reference(p) for p in ps];
        for mode in ('','observable_','tree_','compile_','opt_'):
            rs=list(csv.DictReader(open(HERE/(mode+f+'.csv'))));n=check_rows(rs,S,K,mode in ('compile_','opt_'))
            if mode=='opt_':
                for r,ss in zip(rs,S):
                    if r['rankprofile']:
                        assert max(map(int,r['rankprofile'].split(':')))==min(max(true_width(ss,o)) for o in permutations(range(6)))
            print(f,mode or 'base',n,'completed reference checks')
        print(f,'exact reference counts',[len(x) for x in S],'threshold',K)
    base=next(p for n,p in (l.split('\t') for l in (SAMPLER/'edges.tsv').read_text().splitlines()) if n=='complete');rng=Random(8172);ps=[]
    for _ in range(120):
        g=list(base)
        for i in rng.sample(range(81),rng.randrange(10,45)):g[i]='.'
        if rng.randrange(3)==0:g[rng.randrange(81)]=str(rng.randrange(1,10))
        ps.append(''.join(g))
    S=[reference(p) for p in ps];print('120 independent random clue grids:',dict(Counter(map(len,S))))
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'cases.tsv';f.write_text(''.join(f'{i}\t{p}\n' for i,p in enumerate(ps)))
        completed=0;limits=0
        for K in (1,2,5,16):
            for mode in ('','cycle','observable','tree','compile','opt'):
                args=[str(HERE/'implicit'),str(f),str(K)]+([mode] if mode else [])
                r=subprocess.run(args,check=True,capture_output=True,text=True);n=check_rows(list(csv.DictReader(r.stdout.splitlines())),S,K,mode in ('compile','opt'));completed+=n;limits+=len(S)-n
    print(completed,'native count/witness/rank-profile checks passed;',limits,'explicit limits')
if __name__=='__main__':main()
