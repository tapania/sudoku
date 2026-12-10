#!/usr/bin/env python3
"""Same-corpus, same-host benchmarks; per-puzzle repetitions are averaged,
then corpus totals are median of three process runs. Separate K=1 and K=2.
Optional TDOKU_BENCH executable built using the documented upstream API."""
import csv, subprocess, statistics as st, pathlib, os, sys, re, json
from io import StringIO
from collections import defaultdict
root=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '..').resolve()
here=pathlib.Path(__file__).resolve().parent
corpora={'original':root/'puzzles.tsv','te3':root/'discovery/te3.tsv'}
cc=os.getenv('CC','cc');flags=['-O3','-march=native']
for src,exe,extra in [('dual/native.c','dual',[]),('implicit/implicit.c','implicit',['-I',str(root/'layers'),'-I',str(root/'native_frontier')]),('native_frontier/native_box.c','native_box',[])]:
 subprocess.run([cc,*flags,*extra,str(root/src),'-lm','-o',str(here/exe)],check=True)
for path in corpora.values():assert path.is_file(),path
rows=[];details=[]
for k in (1,2):
 for name,path in corpora.items():
  inp=dict(line.rstrip('\n').split('\t') for line in path.open())
  modes={m:[str(here/'cover'),str(path),'3',str(k),m,'30'] for m in ['fast','triad','perm','vector','vector-triad','vector-perm','dlx','container','container-fast','container-ie']}
  modes['kudoku-adapted']=[str(here/'kudoku_ref'),str(path),str(k),'30']
  if k==2:
   modes['prior-dual']=[str(here/'dual'),str(path),'2','5'];modes['prior-implicit']=[str(here/'implicit'),str(path),'2','base']
  else:modes['prior-parity']=[str(here/'native_box'),str(path),'gac-triangle']
  if os.getenv('TDOKU_BENCH'):modes['tdoku']=[os.environ['TDOKU_BENCH'],str(path),str(k),'30']
  # All known unique corpus. Validate every measured returned grid and count.
  def validate(p,g):
   assert len(g)==81 and all(x in '.0' or x==y for x,y in zip(p,g));want=set('123456789');assert all(set(g[i*9:(i+1)*9])==want and set(g[i::9])==want for i in range(9));assert all({g[(i+a)*9+j+b] for a in range(3) for b in range(3)}==want for i in (0,3,6) for j in (0,3,6))
  for m,cmd in modes.items():
   ts=[];pre=[];all_times=[];results=[]
   for trial in range(3):
    p=subprocess.run(cmd,capture_output=True,text=True,check=True);a=list(csv.DictReader(StringIO(p.stdout)));assert len(a)==len(inp),(m,len(a),len(inp))
    t=[]
    for r in a:
     assert int(r.get('count',r.get('value','-1')))==1,(m,r)
     g=r.get('solutions',r.get('solution','')).split(':')[0];validate(inp[r['name']],g);t.append(float(r['seconds']))
    ts.append(sum(t));all_times.append(t);results.append(a)
    q=re.search(r'(?:init_seconds=|precompute )([0-9.]+)',p.stderr)
    if q:pre.append(float(q[1]))
   best=min(range(3),key=lambda j:abs(ts[j]-st.median(ts)));a=results[best];t=all_times[best];row={'limit':k,'corpus':name,'mode':m,'puzzles':len(a),'median_total_ms':round(st.median(ts)*1e3,6),'mean_us':round(st.median(ts)*1e6/len(a),4),'median_puzzle_us':round(st.median(t)*1e6,4),'max_puzzle_us':round(max(t)*1e6,4),'min_run_ms':round(min(ts)*1e3,6),'max_run_ms':round(max(ts)*1e3,6),'median_prep_ms':round(st.median(pre)*1e3,6) if pre else '', 'max_containers':max([int(r.get('containers',0)) for r in a])}
   rows.append(row);print(row,flush=True)
   for r in a:details.append({'limit':k,'corpus':name,'mode':m,'name':r['name'],'seconds':r['seconds'],'count':r.get('count',r.get('value')),'solution':r.get('solutions',r.get('solution',''))})
for path,a in [('benchmark_summary.csv',rows),('benchmark_details.csv',details)]:
 with (here/path).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=a[0]);w.writeheader();w.writerows(a)
