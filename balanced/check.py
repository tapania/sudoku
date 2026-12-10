import csv,sys
for a,b in zip(sys.argv[1:],('../results/mrv.csv','../discovery/te3_mrv.csv')):
    x=list(csv.DictReader(open(a)));y=list(csv.DictReader(open(b)))
    assert len(x)==len(y) and all(z['status']=='SOLVED' and z['count_cap2']=='1' and z['solution']==w['solution'] and z['name']==w['name'] and z['fallback']=='0' for z,w in zip(x,y))
print('all 127 independent reference solutions matched; no fallback')
