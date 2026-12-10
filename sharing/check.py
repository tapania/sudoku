import csv

def read(p):return list(csv.DictReader(open(p)))
for corpus,ref,n in [('original','../results/mrv.csv',27),('te3','../discovery/te3_mrv.csv',100)]:
    expected=read(ref)
    for mode in ('tree','or','and','random'):
        a=read(f'{corpus}_{mode}.csv')
        assert len(a)==len(expected)==n
        for x,y in zip(a,expected):
            assert x['name']==y['name'] and x['status']=='SOLVED' and x['solution']==y['solution']
            assert x['count_cap2']=='1' and x['support']=='81' and x['parity_support']=='81' and x['pair_support']=='3240'
            assert int(x['random_support'])<=81 # probabilistic, never rely on full recovery
        print(corpus,mode,'validated',n,'unique grids and their full support')
a={x['name']:x for x in read('edge_and.csv')}
assert a['two']['count_cap2']=='2' and a['two']['support']=='85' and a['two']['pair_support']=='3554' and a['two']['parity_support']=='8'
assert a['four']['count_cap2']=='2' and a['four']['support']=='89' and a['four']['pair_support']=='3884' and a['four']['parity_support']=='0'
assert a['contradictory']['status']=='UNSAT' and a['complete']['count_cap2']=='1'
print('nonunique, inconsistent, completed regression cases matched')
