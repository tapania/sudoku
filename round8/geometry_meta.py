from weighted import *
from probe import load
import csv
out=csv.writer(sys.stdout);out.writerow(['corpus','i','d','factors','kappa','seconds','status'])
for path,start,end in [(Path(sys.argv[1]),11,19),(Path(sys.argv[2]),0,8)]:
 for i,line in enumerate(path.read_text().splitlines()):
  if not start<=i<end:continue
  f,d=load(line);t=perf_counter();s=setup([(b,[0]) for b,w in f],d);k=s['kappa'];status='eligible' if k<=10 else 'defect_cap';out.writerow([path.name,i,d,len(f),k,round(perf_counter()-t,6),status]);sys.stdout.flush()
