/* Enumerate complete digit templates with capped exact domains. A template
 * is encoded by six permutation indices, and a 81-bit box-major mask. */
#define DCAP 32
struct DT {uint64_t lo,hi;uint32_t code;};
struct DD {struct DT t[DCAP];unsigned n;};
static unsigned digit_product(const State9*s,unsigned d){unsigned p=1;for(unsigned i=0;i<6;i++)p*=pop9(s->config[9*i+d]);return p;}
static unsigned digit_list(const State9*s,unsigned d,struct DT*out,unsigned cap){
 unsigned hd[3],vd[3];uint8_t ct[3][6][3];
 for(unsigned i=0;i<3;i++){hd[i]=s->config[9*i+d];vd[i]=s->config[27+9*i+d];}
 for(unsigned i=0;i<3;i++)for(unsigned x=hd[i];x;x&=x-1){unsigned h=low9(x);for(unsigned j=0;j<3;j++)ct[i][h][j]=template_compat[s->mask[243+9*(3*i+j)+d]&FULL][i][j][h]&vd[j];}
 unsigned n=0;
 for(unsigned x=hd[0];x;x&=x-1){unsigned h0=low9(x);for(unsigned y=hd[1];y;y&=y-1){unsigned h1=low9(y),a0=ct[0][h0][0]&ct[1][h1][0],a1=ct[0][h0][1]&ct[1][h1][1],a2=ct[0][h0][2]&ct[1][h1][2];if(!(a0&&a1&&a2))continue;
 for(unsigned z=hd[2];z;z&=z-1){unsigned h2=low9(z),b0=a0&ct[2][h2][0],b1=a1&ct[2][h2][1],b2=a2&ct[2][h2][2];if(!(b0&&b1&&b2))continue;
 for(unsigned u=b0;u;u&=u-1)for(unsigned v=b1;v;v&=v-1)for(unsigned w=b2;w;w&=w-1){if(n==cap)return cap+1;unsigned h[3]={h0,h1,h2},p[3]={low9(u),low9(v),low9(w)};uint64_t lo=0,hi=0;uint32_t code=0;
 for(unsigned i=0;i<3;i++){code|=h[i]<<(3*i);code|=p[i]<<(3*(i+3));for(unsigned j=0;j<3;j++){unsigned box=3*i+j,pos=3*perm9[h[i]][j]+perm9[p[j]][i];if(box<7)lo|=UINT64_C(1)<<(9*box+pos);else hi|=UINT64_C(1)<<(9*(box-7)+pos);}}
 out[n++]=(struct DT){lo,hi,code};}
 }}}
 return n;
}
static inline int digit_disjoint(struct DT a,struct DT b){return !(a.lo&b.lo)&&!(a.hi&b.hi);}
/* Pairwise semijoin over complete lists. Projection only, no hidden domain
 * restrictions. An over-cap list is ignored, never used to delete options. */
static int digit_pair(State9*s,Solve9*z,unsigned cap,unsigned prodcap){
 struct DD a[9];unsigned active=0;
 for(unsigned d=0;d<9;d++){a[d].n=0;unsigned p=digit_product(s,d);if(p<2||p>prodcap)continue;unsigned n=digit_list(s,d,a[d].t,cap);if(!n)return 0;if(n>cap)continue;a[d].n=n;active|=1u<<d;}
 if(pop9(active)<2)return 1;
 unsigned dirty=0,change;
 do{change=0;for(unsigned d=0;d<9;d++)if(active>>d&1)for(unsigned e=d+1;e<9;e++)if(active>>e&1){unsigned ed=0,dd=0;
  for(unsigned i=0;i<a[d].n;i++){unsigned m=0;for(unsigned j=0;j<a[e].n;j++)if(digit_disjoint(a[d].t[i],a[e].t[j]))m|=1u<<j;if(m){dd|=1u<<i;ed|=m;}}
  if(!dd)return 0;
  if(pop9(dd)!=a[d].n){unsigned k=0;for(unsigned i=0;i<a[d].n;i++)if(dd>>i&1)a[d].t[k++]=a[d].t[i];a[d].n=k;dirty|=1u<<d;change=1;}
  if(pop9(ed)!=a[e].n){unsigned k=0;for(unsigned j=0;j<a[e].n;j++)if(ed>>j&1)a[e].t[k++]=a[e].t[j];a[e].n=k;dirty|=1u<<e;change=1;}
 }}while(change);
 // Even without pair deletions, a complete template list can reveal new
 // single-digit supports. Limit projection to affected lists for speed.
 if(!dirty)return 1;
 Queue9 q={0};for(unsigned d=0;d<9;d++)if(dirty>>d&1){uint64_t lo=0,hi=0;unsigned cfg[6]={0};for(unsigned i=0;i<a[d].n;i++){struct DT t=a[d].t[i];lo|=t.lo;hi|=t.hi;for(unsigned b=0;b<6;b++)cfg[b]|=1u<<((t.code>>(3*b))&7);}
 for(unsigned b=0;b<6;b++){unsigned id=9*b+d,old=s->config[id];if(old!=cfg[b]){s->config[id]=cfg[b];s->total[b]-=pop9(old)-pop9(cfg[b]);q.dirty|=UINT64_C(1)<<id;s->pending|=1u<<d;}}
 for(unsigned b=0;b<9;b++){unsigned c=243+9*b+d,v=(b<7?lo>>(9*b):hi>>(9*(b-7)))&FULL,bad=(s->mask[c]&FULL)&~v;if(bad&&(s->mask[c]&DONE))return 0;for(;bad;bad&=bad-1)if(!remove9(s,&q,incident9[c][low9(bad)],z))return 0;}}
 return propagate9(s,&q,z);
}
static void dfs9(State9*s,Solve9*z);
/* Branch on a whole digit when its exact domain has two alternatives. */
static int digit_branch(State9*s,Solve9*z,unsigned prodcap,unsigned maxchoice){
 unsigned best=0,bp=UINT32_MAX;for(unsigned d=0;d<9;d++){unsigned p=digit_product(s,d);if(p>1&&p<bp){bp=p;best=d;}}
 if(bp>prodcap)return 0;
 struct DT t[DCAP];unsigned n=digit_list(s,best,t,maxchoice);if(n>maxchoice)return 0;
 for(unsigned i=0;i<n&&z->count<z->limit;i++){State9 child=*s;Queue9 q={0};int ok=1;
  for(unsigned b=0;b<9&&ok;b++){unsigned c=243+9*b+best,v=(b<7?t[i].lo>>(9*b):t[i].hi>>(9*(b-7)))&FULL;assert(single9(v)&&v);if(!(child.mask[c]&DONE))ok=choose9(&child,&q,incident9[c][low9(v)],z);else ok=(child.mask[c]&FULL)==v;}
  if(ok&&propagate9(&child,&q,z))dfs9(&child,z);
 }return 1;
}
