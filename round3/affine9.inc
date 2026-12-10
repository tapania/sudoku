/* Exact affine conflict backend for the open placement rows of a 9x9 state.
 * Only call when no hidden band exclusions beyond unary supports exist.
 * Resource caps cause fallback; they do not prove UNSAT. */
#define AW 12
#define AMAX 324
#define ANODES 1500
struct Aff9 {unsigned n,ng,nodes,limited;uint16_t actual[AMAX];QGroup g[324];const State9* base;Solve9*z;};
static inline unsigned a_hi(uint64_t x){return 63-__builtin_clzll(x);}
static int a_fix(uint64_t *f,unsigned n,uint64_t v){
 if(v<2)return v==0;
 uint64_t bit=UINT64_C(1)<<a_hi(v);
 for(unsigned i=0;i<n;i++)if(f[i]&bit)f[i]^=v;
 return 1;
}
static int a_rank(const uint64_t*f,const uint16_t*g,unsigned k){uint64_t p[64]={0};unsigned r=0;for(unsigned i=0;i<k;i++){uint64_t x=f[g[i]]&~UINT64_C(1);while(x){unsigned h=a_hi(x);if(p[h])x^=p[h];else{p[h]=x;r++;break;}}}return r;}
static void a_visit(struct Aff9*p,uint64_t*f){
 Solve9*z=p->z;if(z->count>=z->limit||p->limited)return;
 if(++p->nodes>ANODES){p->limited=1;return;}
 unsigned bi=AMAX,bj=AMAX,bg=324,bk=0,br=0;uint16_t best[9];
 for(;;){uint64_t force=0;bi=bj=AMAX;bg=324;bk=br=0;
  for(unsigned j=0;j<p->ng&&!force;j++){
   QGroup*g=&p->g[j];uint16_t u[9];unsigned k=0;
   for(unsigned a=0;a<g->n;a++)if(f[g->a[a]])u[k++]=g->a[a];
   if(!k)return; // parity says one must survive
   for(unsigned a=0;a<k&&!force;a++)for(unsigned b=a+1;b<k;b++){
    uint64_t x=f[u[a]],y=f[u[b]];
    if(x==y){force=x;break;}
    if(x==1){force=y;break;}if(y==1){force=x;break;}
    if((x^y)==1){for(unsigned c=0;c<k;c++)if(c!=a&&c!=b){force=f[u[c]];break;}if(force)break;continue;}
    if(bi==AMAX){bi=u[a];bj=u[b];}
   }
   if(!force&&k>=4){unsigned r=a_rank(f,u,k);static const unsigned minrank[10]={0,0,0,3,3,4,4,5,5,5};
    // rank/log2(k), integer fixed-point comparison; every selected group
    // satisfies k < phi^rank, so the pair recurrence remains an upper bound.
    static const unsigned logk[10]={0,0,1000,1585,2000,2322,2585,2807,3000,3170};
    if(r>=minrank[k]&&(!bk||r*logk[bk]>br*logk[k])){bg=j;bk=k;br=r;memcpy(best,u,k*sizeof *u);}
   }
  }
  if(!force)break;if(!a_fix(f,p->n,force))return;
 }
 if(bi==AMAX){
  uint64_t live=0;for(unsigned i=0;i<p->n;i++)live|=f[i]&~UINT64_C(1);
  uint64_t w=0;do{
   unsigned char*g=z->solutions+81*z->count;memcpy(g,p->base->grid,81);
   for(unsigned i=0;i<p->n;i++)if(__builtin_parityll(f[i]&(w|1))){unsigned row=p->actual[i];g[row/9]=row%9+1;}
   z->count++;if(z->count==z->limit)break;w=(w-live)&live;
  }while(w);return;
 }
 if(bg<324){
  for(unsigned a=0;a<bk&&z->count<z->limit&&!p->limited;a++){
   uint64_t ff[AMAX];memcpy(ff,f,p->n*sizeof *f);int ok=1;
   for(unsigned i=0;i<bk;i++)if(!a_fix(ff,p->n,ff[best[i]]^(i==a))){ok=0;break;}
   if(ok)a_visit(p,ff);
  }return;
 }
 uint64_t ff[AMAX];memcpy(ff,f,p->n*sizeof *f);
 if(a_fix(ff,p->n,ff[bi]))a_visit(p,ff);
 if(z->count<z->limit&&!p->limited&&a_fix(f,p->n,f[bi]^1)&&a_fix(f,p->n,f[bj]))a_visit(p,f);
}
#include "chart9.inc"
#include "shared9.inc"
#include "bucket9.inc"
#include "plane9.inc"
#include "unary9.inc"
static int affine9(State9*s,Solve9*z,unsigned maxrows){
 struct Aff9 p={.base=s,.z=z};uint16_t idx[729];
 for(unsigned c=0;c<81;c++)if(!(s->mask[c]&DONE))for(unsigned m=s->mask[c];m;m&=m-1){
  unsigned row=incident9[c][low9(m)];if(p.n>=maxrows||p.n>=AMAX)return 0;idx[row]=p.n;p.actual[p.n++]=row;
 }
 if(!p.n)return 0;
 unsigned words=(p.n+64)/64,rank=0;uint64_t piv[AMAX][AW];uint8_t has[AMAX]={0};
 for(unsigned c=0;c<324;c++)if(!(s->mask[c]&DONE)){
  QGroup*g=&p.g[p.ng++];uint64_t x[AW]={1};g->n=0;
  for(unsigned m=s->mask[c];m;m&=m-1){unsigned v=idx[incident9[c][low9(m)]];g->a[g->n++]=v;unsigned h=v+1;x[h/64]|=UINT64_C(1)<<(h%64);}
  int done=0;for(int w=words-1;w>=0&&!done;){uint64_t v=x[w];if(w==0)v&=~UINT64_C(1);if(!v){w--;continue;}unsigned h=64*w+a_hi(v),i=h-1;
   if(has[i])for(int j=0;j<=w;j++)x[j]^=piv[i][j];
   else{has[i]=1;rank++;memcpy(piv[i],x,words*sizeof *x);done=1;}
  }
  if(!done&&x[0]&1)return 1; // certified parity contradiction
 }
 if(p.n-rank>63)return 0;
 uint64_t f[AMAX];unsigned at=1;
 for(unsigned i=0;i<p.n;i++){
  if(!has[i]){f[i]=UINT64_C(1)<<at++;continue;}
  uint64_t v=piv[i][0]&1;
  unsigned h=i+1;for(unsigned w=0;w<=h/64;w++){
   uint64_t x=piv[i][w];if(!w)x&=~UINT64_C(1);if(w==h/64)x&=~(UINT64_C(1)<<(h%64));
   for(;x;x&=x-1)v^=f[64*w+__builtin_ctzll(x)-1];
  }f[i]=v;
 }
 if(z->jmode>=30&&z->jmode<=32){if(chart9_scan(&p,f,z->jmode==32?12:63,z->jmode==32?256:50000))return 1;if(z->jmode!=31)return 0;}
 if(z->jmode==80||z->jmode==81){unsigned bg,k;if(!bucket_support(&p,f,&bg,&k,2))return 1;Queue9 q={0};unsigned change=0;
  for(unsigned i=0;i<p.n;i++)if(f[i]==0){if(!remove9(s,&q,p.actual[i],z))return 1;change=1;}
  if(change&&!propagate9(s,&q,z))return 1;return 0;}
 unsigned old=z->count;if(z->jmode==63||z->jmode==64||z->jmode==77||z->jmode==78||z->jmode==79||z->jmode==82||z->jmode==83||z->jmode==84)a_visit_unary(&p,f);else if(z->jmode==35||z->jmode==36||z->jmode==37||z->jmode==38||z->jmode==39||z->jmode==40)a_visit_overlap(&p,f);else if(z->jmode==33||z->jmode==34)a_visit_shared(&p,f);else a_visit(&p,f);z->nodes+=p.nodes;
 if(p.limited){z->count=old;return 0;}return 1;
}
