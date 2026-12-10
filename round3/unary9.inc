/* Native unary-origin branching. All equations introduced here are unary
 * placement restrictions (or row operations on their span). In particular,
 * no negative persistent band restrictions may be hidden at entry. */
#define UHASH 1024
#define UGHASH 512
struct UGroup {uint64_t f[9];unsigned k;};
struct ULine {uint64_t l;unsigned head[2],cnt[2];};
struct UOcc {uint16_t g,j;unsigned next;};
static unsigned uhash(uint64_t x,unsigned bits){return (unsigned)(((x^(x>>23)^(x>>43))*UINT64_C(11400714819323198485))>>(64-bits));}
static unsigned u_slot(struct ULine *ls,uint64_t l){unsigned a=uhash(l,10);while(ls[a].l&&ls[a].l!=l)a=(a+1)&(UHASH-1);return a;}
static void u_leaf(struct Aff9*p,const uint64_t*f,const struct UGroup*g,unsigned ng,struct ULine *ls){
 Solve9*z=p->z;unsigned row_slot[AMAX],free_slots[AMAX],nf=0;
 for(unsigned i=0;i<p->n;i++)if(f[i]>1){unsigned a=u_slot(ls,f[i]&~UINT64_C(1));row_slot[i]=a;if(!ls[a].l){ls[a].l=f[i]&~UINT64_C(1);free_slots[nf++]=a;}}
 for(uint64_t ordinal=0;z->count<z->limit;ordinal++){
  uint64_t v=ordinal;uint8_t values[UHASH];
  for(unsigned i=0;i<ng;i++){unsigned k=g[i].k,choice=v%k;v/=k;for(unsigned j=0;j<k;j++){uint64_t a=g[i].f[j];values[u_slot(ls,a&~UINT64_C(1))]=(j==choice)^(a&1);}}
  for(unsigned i=0;i<nf;i++){values[free_slots[i]]=v&1;v>>=1;}
  if(v)break;unsigned char*grid=z->solutions+81*z->count;memcpy(grid,p->base->grid,81);
  for(unsigned i=0;i<p->n;i++)if((f[i]&1)^(f[i]>1?values[row_slot[i]]:0)){unsigned row=p->actual[i];grid[row/9]=row%9+1;}
  z->count++;
 }
}
static void a_visit_unary(struct Aff9*p,uint64_t*f){
 Solve9*z=p->z;if(z->count>=z->limit||p->limited)return;
 if(++p->nodes>ANODES){p->limited=1;return;}
 unsigned bg,k;if((z->jmode==82||z->jmode==83||(z->jmode==84&&p->nodes==1))? !plane_support(p,f,&bg,&k,2,5):(z->jmode==77||z->jmode==78||(z->jmode==79&&p->nodes==1))? !bucket_support(p,f,&bg,&k,2):!shared_support(p,f,&bg,&k))return;
 if(!k){uint64_t live=0;for(unsigned i=0;i<p->n;i++)live|=f[i]&~UINT64_C(1);uint64_t w=0;do{
  unsigned char*grid=z->solutions+81*z->count;memcpy(grid,p->base->grid,81);for(unsigned i=0;i<p->n;i++)if(__builtin_parityll(f[i]&(w|1))){unsigned row=p->actual[i];grid[row/9]=row%9+1;}z->count++;if(z->count==z->limit)break;w=(w-live)&live;}while(w);return;}
 struct UGroup g[324];uint16_t gh[UGHASH]={0};unsigned ng=0;
 struct ULine ls[UHASH]={0};struct UOcc oc[2916];unsigned no=0,slots[AMAX],ns=0;
 for(unsigned i=0;i<p->ng;i++){
  QGroup*q=&p->g[i];uint64_t a[9];unsigned n=0;for(unsigned j=0;j<q->n;j++)if(f[q->a[j]]){uint64_t v=f[q->a[j]];unsigned t=n++;while(t&&a[t-1]>v){a[t]=a[t-1];t--;}a[t]=v;}
  if(n<3)continue;uint64_t hash=n;for(unsigned j=0;j<n;j++)hash=hash*UINT64_C(0x9e3779b97f4a7c15)+a[j];unsigned h=uhash(hash,9);
  while(gh[h]){struct UGroup*b=&g[gh[h]-1];if(b->k==n&&!memcmp(a,b->f,n*sizeof *a))break;h=(h+1)&(UGHASH-1);}if(gh[h])continue;
  gh[h]=ng+1;g[ng].k=n;memcpy(g[ng].f,a,n*sizeof *a);
  for(unsigned j=0;j<n;j++){uint64_t l=a[j]&~UINT64_C(1);assert(l);unsigned t=u_slot(ls,l);if(!ls[t].l){ls[t].l=l;slots[ns++]=t;}unsigned v=1^(a[j]&1);oc[no]=(struct UOcc){ng,j,ls[t].head[v]};ls[t].head[v]=++no;ls[t].cnt[v]+=n-1;}
  ng++;
 }
 // Shortlist cheap recurrence estimates. Every shortlisted line occurs in
 // at least two distinct active groups, so exact branch ranks certify it.
 unsigned shortlist[4]={0},nshort=0;double costs[4]={2,2,2,2};
 static const double weight[10]={1,0.6823278038,0.4655712319,0.3176721962,0.2167565725,0.1478990357,0.1009156237,0.0688575368,0.0469834120,0.0320557078};
 for(unsigned i=0;i<ns;i++){struct ULine*l=&ls[slots[i]];unsigned num=0;for(unsigned v=0;v<2;v++)for(unsigned j=l->head[v];j&&num<2;j=oc[j-1].next)num++;if(num<2)continue;
  unsigned a=l->cnt[0]+1,b=l->cnt[1]+1;double cost=weight[a<9?a:9]+weight[b<9?b:9];unsigned t=0;while(t<4&&cost>=costs[t])t++;if(t==4)continue;for(unsigned j=3;j>t;j--){costs[j]=costs[j-1];shortlist[j]=shortlist[j-1];}costs[t]=cost;shortlist[t]=slots[i];if(nshort<4)nshort++;
 }
 if(!nshort){u_leaf(p,f,g,ng,ls);return;}
 uint64_t eq[2][64];unsigned nr[2]={0,0},okbest[2]={0,0};double best=3;
 double w[65]={1};for(unsigned i=1;i<=64;i++)w[i]=w[i-1]*weight[1];
 for(unsigned i=0;i<nshort;i++){struct ULine*l=&ls[shortlist[i]];uint64_t piv[2][64]={{0}};unsigned r[2]={0,0},ok[2]={1,1};
  for(unsigned v=0;v<2;v++){ol_aff_add(piv[v],l->l^v,&r[v]);for(unsigned t=l->head[v];t&&ok[v];t=oc[t-1].next){struct UOcc*o=&oc[t-1];struct UGroup*h=&g[o->g];for(unsigned j=0;j<h->k;j++)if(j!=o->j&&!ol_aff_add(piv[v],h->f[j],&r[v])){ok[v]=0;break;}}}
  double cost=(ok[0]?w[r[0]]:0)+(ok[1]?w[r[1]]:0);
  if(cost>=best)continue;best=cost;
  for(unsigned v=0;v<2;v++){nr[v]=0;okbest[v]=ok[v];if(ok[v])for(int j=63;j>=1;j--)if(piv[v][j])eq[v][nr[v]++]=piv[v][j];}
 }
 // Rank-two coincident distinct ternary predicates cannot have a consistent
 // shared-true child; if a defensive check fails, use old exact fallback.
 if(okbest[0]&&okbest[1]&&!((nr[0]>=2&&nr[1]>=2)||(nr[0]>=1&&nr[1]>=3)||(nr[0]>=3&&nr[1]>=1))){a_visit_overlap(p,f);return;}
 for(unsigned v=0;v<2&&z->count<z->limit&&!p->limited;v++)if(okbest[v]){uint64_t ff[AMAX];memcpy(ff,f,p->n*sizeof *f);for(unsigned j=0;j<nr[v];j++)a_fix(ff,p->n,eq[v][j]);a_visit_unary(p,ff);}
}
