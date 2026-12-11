"""Generate an experimental native policy wrapper from Round III, not a fork."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
s=(p.parent/'round3'/'fast9_fiber.c').read_text()
def replace(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
replace('static void dfs9(State9*s,Solve9*z){','''/* Mode 54 with configurable cap/delay. No change to solver semantics. */
static unsigned meta_delay=8,meta_cap=8,meta_features[6];
static int meta_policy=-1;
#include "policy.inc"
static void dfs9(State9*s,Solve9*z){''')
replace('z->jmode==54?8:z->jmode==55?24','z->jmode==54?meta_delay:z->jmode==55?24')
replace('z->jmode>=54?8:16;if(!template_close(s,z,cap))return;','z->jmode==54?meta_cap:z->jmode>=54?8:16;if(cap&&!template_close(s,z,cap))return;')
replace('if(unresolved<25||2*placements>9*unresolved)z.jmode=1;', '''if(mode==54){
    unsigned low=100,high=0,bin=0,active=0;
    for(unsigned b=0;b<6;b++){unsigned v=s.total[b];if(v>9&&v<low)low=v;if(v>high)high=v;}
    for(unsigned i=0;i<54;i++){unsigned k=pop9(s.config[i]);bin+=k==2;active+=k>1;}
    meta_features[0]=unresolved;meta_features[1]=placements;meta_features[2]=low;meta_features[3]=high;meta_features[4]=bin;meta_features[5]=active;
    if(meta_policy>=0)meta_select(meta_features,&meta_delay,&meta_cap);
   }
   if(unresolved<25||2*placements>9*unresolved)z.jmode=1;''')
s+='''\nunsigned meta9(const unsigned char *p,unsigned K,unsigned delay,unsigned cap,int policy,unsigned char *out,uint64_t *stats,unsigned *features){
 meta_delay=delay;meta_cap=cap;meta_policy=policy;memset(meta_features,0,sizeof meta_features);
 unsigned n=fast9(p,0,K,54,out,stats);if(features)memcpy(features,meta_features,sizeof meta_features);return n;
}\n'''
output = Path(sys.argv[1]) if len(sys.argv) > 1 else p/'generated.c'
output.write_text(s)
