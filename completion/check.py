"""Independent checks of native result files. Run after make and benchmark."""
import csv
from pathlib import Path

def rows(p):return list(csv.DictReader(open(p)))
def grid_ok(p,g):
    if len(g)!=81 or any(x!='.' and x!='0' and x!=y for x,y in zip(p,g)):return False
    ds=set('123456789')
    return all(set(g[9*r:9*r+9])==ds for r in range(9)) and all(set(g[c::9])==ds for c in range(9)) and all({g[9*(3*b+r)+3*t+c] for r in range(3) for c in range(3)}==ds for b in range(3) for t in range(3))
def count_small(p):
    g=list(p)
    if any(p[i]!='.' and p[i]==p[j] and (i//9==j//9 or i%9==j%9 or (i//27,i%9//3)==(j//27,j%9//3)) for i in range(81) for j in range(i)):return 0
    def go():
        opts=[]
        for i,x in enumerate(g):
            if x!='.':continue
            v=set('123456789')-{g[j] for j in range(81) if i//9==j//9 or i%9==j%9 or (i//27,i%9//3)==(j//27,j%9//3)}
            if not v:return 0
            opts.append((i,v))
        if not opts:return 1
        i,vs=min(opts,key=lambda x:len(x[1]));n=0
        for x in vs:g[i]=x;n+=go()
        g[i]='.';return n
    return go()
def input_rows(path):return dict(x.rstrip('\n').split('\t') for x in open(path))
def main():
    import sys
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('..')
    for stem,inp,ref,n in [('original',root/'puzzles.tsv',root/'results/mrv.csv',27),('te3',root/'discovery/te3.tsv',root/'discovery/te3_mrv.csv',100)]:
        puzzles=input_rows(inp);truth={x['name']:x['solution'] for x in rows(ref)}
        for mode in ('frob','parity','positive','moments'):
            a=rows(f'{stem}_{mode}.csv');assert len(a)==n
            assert all(x['status']=='SOLVED' and grid_ok(puzzles[x['name']],x['solution']) and x['solution']==truth[x['name']] for x in a)
            if mode!='positive':assert all(x['parity']=='1' for x in a)
            if mode=='moments':assert all(x['jet_witness']=='1' and x['witness_calls']=='0' for x in a)
    p=input_rows('edge_cases.tsv')
    assert [count_small(p[k]) for k in ('two','four','contradictory','complete')]==[2,4,0,1]
    for mode in ('frob','parity','positive','moments'):
        a={x['name']:x for x in rows(f'edges_{mode}.csv')}
        assert a['contradictory']['status']=='UNSAT'
        assert all(a[k]['status']=='SOLVED' and grid_ok(p[k],a[k]['solution']) for k in ('two','four','empty','complete'))
        if mode!='positive':assert a['two']['parity']==a['four']['parity']=='0' and a['complete']['parity']=='1' and a['empty']['parity']=='-1'
        if mode=='moments':assert a['two']['jet_isolate']=='1' and a['four']['jet_isolate']=='0'
    print('127 independently validated corpus solutions per mode; edge cases 2, 4, 0, uncomputed-many, 1 passed')
if __name__=='__main__':main()
