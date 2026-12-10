from staircase import *
from probe import load,validate
import csv

def one(job):
 i,line,mode,cap=job;fs,d,meta=load(line,True);t=perf_counter()
 if d>cap:return [i,mode,d,d,0,0,0,0,0,0,0,'cap']
 f,dd,info=descend6(fs,d,mode=mode,workcap=100000)
 assert f is not None
 st=info['steps'];dt=perf_counter()-t
 if dd==0:validate(restore(0,info),meta)
 return [i,mode,d,dd,len(st),sum(s['work'] for s in st),sum(s['canonical'] for s in st),sum(s['xorwords'] for s in st),sum(s['cubic'] for s in st),sum(s['ambient_cubic'] for s in st),round(dt,6),'solved' if dd==0 else 'residual']
if __name__=='__main__':
 p=Path(sys.argv[1]);n=int(sys.argv[2]);modes=list(map(int,sys.argv[3].split(',')));cap=int(sys.argv[4]) if len(sys.argv)>4 else 64
 out=csv.writer(sys.stdout);out.writerow(['i','mode','d','d_after','rounds','work','canonical','xorwords','cubic','ambient_cubic','seconds','status']);sys.stdout.flush()
 for job in [(i,line,m,cap) for i,line in enumerate(p.read_text().splitlines()[:n]) for m in modes]:out.writerow(one(job));sys.stdout.flush()
