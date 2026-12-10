#!/usr/bin/env python3
import csv, subprocess, random, itertools, tempfile, pathlib, sys
from collections import Counter
rng=random.Random(741893)
exe=str(pathlib.Path(sys.argv[1] if len(sys.argv)>1 else './cover').resolve())
def ref(n,p,K):
 s=n*n; allm=(1<<s)-1;p=p[:];r=[0]*s;c=[0]*s;b=[0]*s
 for i,d in enumerate(p):
  if d:
   x=1<<(d-1);j,k=divmod(i,s);l=j//n*n+k//n
   if (r[j]|c[k]|b[l])&x:return []
   r[j]|=x;c[k]|=x;b[l]|=x
 out=[]
 def dfs():
  best=-1;opts=0;z=s+1
  for i,d in enumerate(p):
   if d:continue
   j,k=divmod(i,s);l=j//n*n+k//n;m=allm&~(r[j]|c[k]|b[l]);h=m.bit_count()
   if h<z:best=i;opts=m;z=h
   if not z:return
   if z==1:break
  if best<0:out.append(tuple(p));return
  j,k=divmod(best,s);l=j//n*n+k//n
  while opts and len(out)<K:
   x=opts&-opts;opts^=x;p[best]=x.bit_length();r[j]|=x;c[k]|=x;b[l]|=x;dfs();r[j]^=x;c[k]^=x;b[l]^=x;p[best]=0
 dfs();return out
def valid(n,p,g):
 s=n*n;want=set(range(1,s+1))
 return len(g)==s*s and all(not x or x==y for x,y in zip(p,g)) and all(set(g[i*s:(i+1)*s])==want and set(g[i::s])==want for i in range(s)) and all({g[(i+a)*s+j+b] for a in range(n) for b in range(n)}==want for i in range(0,s,n) for j in range(0,s,n))
def generated(n,num):
 s=n*n;out=[]
 for t in range(num):
  rows=[x*n+y for x in rng.sample(range(n),n) for y in rng.sample(range(n),n)];cols=[x*n+y for x in rng.sample(range(n),n) for y in rng.sample(range(n),n)];digits=rng.sample(range(1,s+1),s)
  g=[digits[(r*n+r//n+c)%s] for r in rows for c in cols];assert valid(n,[0]*(s*s),g)
  for i in rng.sample(range(s*s),rng.randint(2,min(s*s,60 if n<=3 else 14))):g[i]=0
  if t%5==0:g[rng.randrange(s*s)]=rng.randrange(1,s+1)
  out.append(g)
 return out
def check(n,ps,modes,K):
 s=n*n;truth=[len(ref(n,p,K)) for p in ps];total=0
 with tempfile.TemporaryDirectory() as d:
  f=pathlib.Path(d)/'p.tsv';f.write_text(''.join(f'{i}\t'+(''.join(map(str,p)) if s<=9 else ' '.join(map(str,p)))+'\n' for i,p in enumerate(ps)))
  for m in modes:
   cmd=[exe,str(f),str(n),str(K),m,'1'];a=list(csv.DictReader(subprocess.check_output(cmd,text=True,stderr=subprocess.DEVNULL).splitlines()));assert len(a)==len(ps)
   for i,x in enumerate(a):
    assert int(x['count'])==truth[i],(n,m,i,x['count'],truth[i]);gs=[tuple(map(int,z if s<=9 else z.split())) for z in x['solutions'].split(':') if z];assert len(gs)==len(set(gs))==truth[i] and all(valid(n,ps[i],g) for g in gs),(m,i)
   total+=len(a)
 print(f'{n*n}x{n*n} K={K}, {len(ps)} independent reference puzzles, {total} mode comparisons, classifications {dict(Counter(truth))}')
 return total
p4=generated(2,180)+[[0]*16]
p9=generated(3,240)+[[0]*81]
p16=generated(4,40);p25=generated(5,40)
total=0
for K in (1,2,5):
 total+=check(2,p4,['dlx','container','container-ie'],K)
 total+=check(3,p9,['fast','triad','perm','vector','vector-triad','vector-perm','dlx','container-fast','container-ie'],K)
for n,p in [(4,p16),(5,p25)]:total+=check(n,p,['dlx','container-ie'],2)
print('TOTAL independent count and witness comparisons',total)
