"""Exact bounded-depth decision policy search over observed costs.
Shared-boundary DP state = (canonical subset of training examples, depth).
No puzzle identity or corpus appears as an inference feature.
"""
from pathlib import Path
import csv,hashlib,sys,json
from functools import lru_cache
import numpy as np
ROOT=Path(__file__).resolve().parent
import gzip
AUDIT='--audit' in sys.argv or not (ROOT/'profile.csv').exists()
sample=Path(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1]!='--audit' else ROOT.parent/'round2'/'sample'
if AUDIT:
    rows=list(csv.DictReader(gzip.open(ROOT/'training_costs.csv.gz','rt')))
    keys=[(r['corpus'],int(r['i'])) for r in rows]
    cfg=[(8,8),(0,8),(4,8),(16,8),(32,8),(64,8),(8,4),(8,16),(8,32),(8,216),(0,0),(16,16),(32,16),(0,16)]
    cost=np.array([[int(r[f'c{j}']) for j in range(len(cfg))] for r in rows],dtype=np.int64)
    X=np.array([[int(r[f'f{k}']) for k in range(6)] for r in rows],dtype=int)
    splits=np.array([{'train':0,'validation':50,'test':75}[r['split']] for r in rows]);lines=None
else:
    rows=list(csv.DictReader((ROOT/'profile.csv').open()))
    keys=list(dict.fromkeys((r['corpus'],int(r['i'])) for r in rows));ix={k:i for i,k in enumerate(keys)}
    N=len(keys);C=1+max(int(r['config']) for r in rows);cost=np.zeros((N,C),dtype=np.int64);X=np.zeros((N,6),int);cfg=[None]*C
    for r in rows:
        i=ix[r['corpus'],int(r['i'])];j=int(r['config']);cost[i,j]=int(r['ns']);X[i]=[int(r[f'f{k}']) for k in range(6)];cfg[j]=int(r['delay']),int(r['cap'])
    lines={c:[l for l in (sample/c).read_text().splitlines() if not l.startswith('#')] for c,i in keys}
    # Exact duplicate puzzle strings are kept in the same split.
    splits=np.array([int.from_bytes(hashlib.sha256(('519260:'+lines[c][i].replace('0','.')).encode()).digest()[:4],'little')%100 for c,i in keys])
assert (cost>0).all()
tr=np.flatnonzero(splits<50);va=np.flatnonzero((splits>=50)&(splits<75));te=np.flatnonzero(splits>=75)
# Candidate splits derived solely from training features; no test outcomes.
tests=sorted({(j,int(q)) for j in range(6) for q in np.quantile(X[tr,j],np.arange(.1,1,.1),method='nearest') if X[tr,j].min()<=q<X[tr,j].max()})
# bitsets share equivalent subsets, just like memoized syndrome frontiers.
def mask_of(a):return sum(1<<int(i) for i in a)
def ids(mask):
 return np.fromiter((i for i in range(len(tr)) if mask>>i&1),int)
M=mask_of(range(len(tr)));cuts=[mask_of(np.flatnonzero(X[tr,j]<=t)) for j,t in tests];traincost=cost[tr]
@lru_cache(None)
def solve(mask,h):
    arr=ids(mask);s=traincost[arr].sum(axis=0);best=(int(s.min()),('leaf',int(s.argmin())))
    if h:
        seen=set()
        for k,m in enumerate(cuts):
            a=mask&m;b=mask^a
            if not a or not b or a in seen:continue
            seen.add(a)
            # Exact lower bound: unconstrained per-example oracle.
            if oracle(a)+oracle(b)>=best[0]:continue
            x,u=solve(a,h-1);y,v=solve(b,h-1)
            if x+y<best[0]:best=x+y,('split',*tests[k],u,v)
    return best
@lru_cache(None)
def oracle(mask):return int(traincost[ids(mask)].min(axis=1).sum())
def pred(t,i):
 if t[0]=='leaf':return t[1]
 return pred(t[3] if X[i,t[1]]<=t[2] else t[4],i)
def report(t,a):
 z=np.array([pred(t,i) for i in a]);return int(cost[a,z].sum()),int(cost[a,0].sum()),int(cost[a].min(axis=1).sum())
models=[]
for h in range(3):
 v,t=solve(M,h);models.append(t);print('depth',h,'tree',t,'train',report(t,tr),'validation',report(t,va),'states',solve.cache_info(),flush=True)
h=min(range(len(models)),key=lambda h:report(models[h],va)[0]);t=models[h];print('selected',h,t,'test',report(t,te),'sizes',len(tr),len(va),len(te),flush=True)
# Also report best fixed schedule chosen by training, not post hoc test optimum.
for c in sorted({c for c,i in keys}):
 a=[i for i in te if keys[i][0]==c];print('test',c,len(a),report(t,a),flush=True)
def code(t):
 if t[0]=='leaf':a,b=cfg[t[1]];return f'*delay={a};*cap={b};'
 return f'if(f[{t[1]}]<={t[2]}){{{code(t[3])}}}else{{{code(t[4])}}}'
(ROOT/'policy.inc').write_text('/* Exact cost-optimal bounded-depth training policy; see optimize.py. */\nstatic void meta_select(const unsigned *f,unsigned *delay,unsigned *cap){(void)f;'+code(t)+'}\n')
(ROOT/'policy.json').write_text(json.dumps(dict(tree=t,configs=cfg,tests=tests,depth=h,split_seed=519260,train=len(tr),validation=len(va),test=len(te),states=solve.cache_info().currsize,train_total=report(t,tr),validation_total=report(t,va),test_total=report(t,te)),indent=2)+'\n')
# Preserve train/test source indexes and create exact heldout files for fresh timing.
if lines is not None:
 for c in sorted({c for c,i in keys}):
  out=[keys[i][1] for i in te if keys[i][0]==c];d=ROOT/'heldout';d.mkdir(exist_ok=True);(d/c).write_text(''.join(lines[c][i]+'\n' for i in out))
with (ROOT/'split.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['corpus','i','split']);w.writerows((c,i,'train' if splits[k]<50 else 'validation' if splits[k]<75 else 'test') for k,(c,i) in enumerate(keys))
