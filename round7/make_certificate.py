from bench import hidden
from colon import compile_lift,edges_from
from pathlib import Path
import json
from certificate import check
fs,d=hidden(32);_,_,s=compile_lift(fs,d,seedcap=8,paircap=3);assert s['residual']==0 and len(s['probes'])==1
A,B,_=s['probes'][0];E,rest=edges_from(fs);assert not rest
obj=dict(d=d,equations=E,A=A,B=B);p=Path(__file__).with_name('hidden64_certificate.json');p.write_text(json.dumps(obj,separators=(',',':'))+'\n');assert check(obj)[1]==(1<<33)-1
