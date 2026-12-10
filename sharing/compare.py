"""Same-machine benchmark; old executable should be built first."""
from subprocess import check_output
import csv,io,sys,statistics
from pathlib import Path
if len(sys.argv)!=4:raise SystemExit('usage: compare.py OLD_EXEC ORIGINAL_TSV TE3_TSV')
old,original,te3=sys.argv[1:];paths=[original,te3]
print('algorithm,round,ms')
for name,exe,mode in [('shared-tree','./shared','tree'),('shared-or','./shared','or'),('shared-and','./shared','and'),('random-order','./shared','random'),('previous-positive',old,'positive'),('previous-frob',old,'frob'),('previous-moments',old,'moments')]:
    for rep in range(5):
        total=0
        for p in paths:
            data=list(csv.DictReader(io.StringIO(check_output([exe,p,mode],text=True))))
            assert all(x['status']=='SOLVED' for x in data)
            if exe=='./shared':total+=sum(float(x['compile_ms'])+float(x['eval_ms']) for x in data)
            else:total+=sum(float(x['seconds'])*1000 for x in data)
        print(f'{name},{rep+1},{total:.6f}',flush=True)
