/* One-hot affine support and shared elimination across every group branch. */
static int shared_support(struct Aff9*p,uint64_t*f,unsigned*bestg,unsigned*bestk){
 for(;;){unsigned forced=0;*bestg=324;*bestk=0;
  for(unsigned j=0;j<p->ng;j++){
   QGroup*g=&p->g[j];uint16_t ids[9];unsigned k=0;
   for(unsigned i=0;i<g->n;i++)if(f[g->a[i]])ids[k++]=g->a[i];
   if(!k)return 0;if(k==1){if(!a_fix(f,p->n,f[ids[0]]^1))return 0;continue;}if(k==2)continue;
   uint64_t v[8],bit[8];unsigned code[8],r=0,bad=0,all=(1u<<k)-1;
   // Sum of all forms is one; last linear form is redundant. A relation
   // among the first k-1 forms characterizes missing unit vectors.
   for(unsigned i=0;i<k-1;i++){
    uint64_t x=f[ids[i]]&~UINT64_C(1);unsigned c=1u<<i;
    for(unsigned a=0;a<r;a++)if(x&bit[a]){x^=v[a];c^=code[a];}
    if(x){v[r]=x;bit[r]=UINT64_C(1)<<a_hi(x);code[r++]=c;}
    else{unsigned s=0;for(unsigned y=c;y;y&=y-1)s^=f[ids[__builtin_ctz(y)]]&1;bad|=s?(all^c):c;}
   }
   if(bad==all)return 0;
   if(bad){for(unsigned i=0;i<k;i++)if(bad>>i&1){if(f[ids[i]]){if(!a_fix(f,p->n,f[ids[i]]))return 0;forced++;}}}
   else if(k>*bestk){*bestg=j;*bestk=k;}
  }
  if(!forced)return 1;
 }
}
static void a_visit_shared(struct Aff9*p,uint64_t*f){
 Solve9*z=p->z;if(z->count>=z->limit||p->limited)return;
 if(++p->nodes>ANODES){p->limited=1;return;}
 unsigned bg,k;if(!shared_support(p,f,&bg,&k))return;
 if(!k){ // all groups have <=2 supported alternatives: parity makes them exact.
  uint64_t live=0;for(unsigned i=0;i<p->n;i++)live|=f[i]&~UINT64_C(1);
  uint64_t w=0;do{unsigned char*g=z->solutions+81*z->count;memcpy(g,p->base->grid,81);for(unsigned i=0;i<p->n;i++)if(__builtin_parityll(f[i]&(w|1))){unsigned row=p->actual[i];g[row/9]=row%9+1;}z->count++;if(z->count==z->limit)break;w=(w-live)&live;}while(w);return;
 }
 QGroup*g=&p->g[bg];uint16_t ids[9];unsigned n=0;for(unsigned i=0;i<g->n;i++)if(f[g->a[i]])ids[n++]=g->a[i];assert(n==k);
 if(k==3){ // Fibonacci split: a=0, or a=1. The second also forces others.
  uint64_t ff[AMAX];memcpy(ff,f,p->n*sizeof *f);if(a_fix(ff,p->n,ff[ids[0]]))a_visit_shared(p,ff);
  if(z->count<z->limit&&!p->limited&&a_fix(f,p->n,f[ids[0]]^1)&&a_fix(f,p->n,f[ids[1]]))a_visit_shared(p,f);return;
 }
 uint64_t v[8],bit[8],lin[AMAX];unsigned rhs[8];uint16_t cv[AMAX];unsigned all=(1u<<k)-1;
 for(unsigned i=0;i<k-1;i++){
  uint64_t x=f[ids[i]]&~UINT64_C(1);unsigned y=(1u<<i)^((f[ids[i]]&1)?all:0);
  for(unsigned j=0;j<i;j++)if(x&bit[j]){x^=v[j];y^=rhs[j];}
  assert(x);v[i]=x;bit[i]=UINT64_C(1)<<a_hi(x);rhs[i]=y;
 }
 for(unsigned i=0;i<p->n;i++){
  uint64_t x=f[i]&~UINT64_C(1);unsigned y=(f[i]&1)?all:0;
  for(unsigned j=0;j<k-1;j++)if(x&bit[j]){x^=v[j];y^=rhs[j];}
  lin[i]=x;cv[i]=y;
 }
 for(unsigned j=0;j<k&&z->count<z->limit&&!p->limited;j++){
  uint64_t ff[AMAX];for(unsigned i=0;i<p->n;i++)ff[i]=lin[i]|((cv[i]>>j)&1);
  a_visit_shared(p,ff);
 }
}

#include "overlap9.inc"
static void a_visit_overlap(struct Aff9*p,uint64_t*f){
 Solve9*z=p->z;if(z->count>=z->limit||p->limited)return;
 if(++p->nodes>ANODES){p->limited=1;return;}
 unsigned bg,k;if(!shared_support(p,f,&bg,&k))return;
 if(!k){ // all groups have <=2 supported alternatives: parity makes them exact.
  uint64_t live=0;for(unsigned i=0;i<p->n;i++)live|=f[i]&~UINT64_C(1);
  uint64_t w=0;do{unsigned char*g=z->solutions+81*z->count;memcpy(g,p->base->grid,81);for(unsigned i=0;i<p->n;i++)if(__builtin_parityll(f[i]&(w|1))){unsigned row=p->actual[i];g[row/9]=row%9+1;}z->count++;if(z->count==z->limit)break;w=(w-live)&live;}while(w);return;
 }
 QGroup*g=&p->g[bg];uint16_t ids[9];unsigned n=0;for(unsigned i=0;i<g->n;i++)if(f[g->a[i]])ids[n++]=g->a[i];assert(n==k);
 if((z->jmode==37||z->jmode==38||z->jmode==39||z->jmode==40)&&ol_branch_all(p,f,k))return;
 if(k==3&&ol_branch(p,f))return;
 if(k==3){ // Fibonacci split: a=0, or a=1. The second also forces others.
  uint64_t ff[AMAX];memcpy(ff,f,p->n*sizeof *f);if(a_fix(ff,p->n,ff[ids[0]]))a_visit_overlap(p,ff);
  if(z->count<z->limit&&!p->limited&&a_fix(f,p->n,f[ids[0]]^1)&&a_fix(f,p->n,f[ids[1]]))a_visit_overlap(p,f);return;
 }
 uint64_t v[8],bit[8],lin[AMAX];unsigned rhs[8];uint16_t cv[AMAX];unsigned all=(1u<<k)-1;
 for(unsigned i=0;i<k-1;i++){
  uint64_t x=f[ids[i]]&~UINT64_C(1);unsigned y=(1u<<i)^((f[ids[i]]&1)?all:0);
  for(unsigned j=0;j<i;j++)if(x&bit[j]){x^=v[j];y^=rhs[j];}
  assert(x);v[i]=x;bit[i]=UINT64_C(1)<<a_hi(x);rhs[i]=y;
 }
 for(unsigned i=0;i<p->n;i++){
  uint64_t x=f[i]&~UINT64_C(1);unsigned y=(f[i]&1)?all:0;
  for(unsigned j=0;j<k-1;j++)if(x&bit[j]){x^=v[j];y^=rhs[j];}
  lin[i]=x;cv[i]=y;
 }
 for(unsigned j=0;j<k&&z->count<z->limit&&!p->limited;j++){
  uint64_t ff[AMAX];for(unsigned i=0;i<p->n;i++)ff[i]=lin[i]|((cv[i]>>j)&1);
  a_visit_overlap(p,ff);
 }
}
