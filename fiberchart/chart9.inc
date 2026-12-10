/* Exact mixed-radix affine chart, with backward lane support tables.
 * Included after affine9 types/helpers. Every resource limit returns 0 (fallback).
 * All masks describe legal assignments, not counts modulo 2. */
#if defined(__AVX2__)
#include <immintrin.h>
typedef __m256i ChMask;
static inline ChMask ch_and(ChMask a,ChMask b){return _mm256_and_si256(a,b);}
static inline ChMask ch_or(ChMask a,ChMask b){return _mm256_or_si256(a,b);}
static inline int ch_empty(ChMask a){return _mm256_testz_si256(a,a);}
#else
typedef struct {uint64_t w[4];} ChMask;
static inline ChMask ch_and(ChMask a,ChMask b){for(int i=0;i<4;i++)a.w[i]&=b.w[i];return a;}
static inline ChMask ch_or(ChMask a,ChMask b){for(int i=0;i<4;i++)a.w[i]|=b.w[i];return a;}
static inline int ch_empty(ChMask a){return !(a.w[0]|a.w[1]|a.w[2]|a.w[3]);}
#endif
static inline ChMask ch_load(const uint64_t *a){ChMask m;memcpy(&m,a,32);return m;}
static inline void ch_store(uint64_t *a,ChMask m){memcpy(a,&m,32);}
static inline ChMask ch_zero(void){uint64_t a[4]={0};return ch_load(a);}
static inline ChMask ch_bit(unsigned i){uint64_t a[4]={0};a[i/64]=UINT64_C(1)<<(i%64);return ch_load(a);}
typedef struct{uint64_t p[64],c[64];} ChBasis;
static int ch_insert(ChBasis *p,uint64_t x,uint64_t c){while(x){unsigned i=a_hi(x);if(p->p[i]){x^=p->p[i];c^=p->c[i];}else{p->p[i]=x;p->c[i]=c;return 1;}}return 0;}
static uint64_t ch_reduce(const ChBasis *p,uint64_t x){uint64_t c=0;while(x){unsigned i=a_hi(x);assert(p->p[i]);x^=p->p[i];c^=p->c[i];}return c;}
typedef struct{unsigned k;uint64_t v[9];} ChBlock;
typedef struct{unsigned g,k;uint16_t tr[9];ChMask *tab;unsigned score;} ChEntry;
typedef struct{struct Aff9*p;uint64_t f[AMAX],lo[256];unsigned nl,nh;ChBlock hi[64];unsigned nn[64];ChEntry *ee[64];uint16_t keys[324];ChMask *arena;size_t used,cap;uint64_t nodes,nodecap;int limit;} Chart9;
static unsigned ch_sig(const uint64_t*f,const QGroup*g,uint64_t w){unsigned k=0;for(unsigned i=0;i<g->n;i++)k|=(unsigned)__builtin_parityll(f[g->a[i]]&w)<<i;return k;}
/* Full one-hot support in the affine image of each group. */
static int ch_support(struct Aff9*p,uint64_t*f){for(;;){unsigned deleted=0;for(unsigned j=0;j<p->ng;j++){
 QGroup*g=&p->g[j];ChBasis b={0};unsigned bad=0;for(unsigned i=0;i<g->n;i++){
  uint64_t x=f[g->a[i]]>>1,c=UINT64_C(1)<<i;
  while(x){unsigned a=a_hi(x);if(b.p[a]){x^=b.p[a];c^=b.c[a];}else{b.p[a]=x;b.c[a]=c;break;}}
  if(!x){unsigned s=0;for(unsigned l=0;l<g->n;l++)if(c>>l&1)s^=f[g->a[l]]&1;bad|=s?((1u<<g->n)-1)^(unsigned)c:(unsigned)c;}
 }
 if(bad==((1u<<g->n)-1))return 0;
 for(unsigned i=0;i<g->n;i++)if((bad>>i&1)&&f[g->a[i]]){if(!a_fix(f,p->n,f[g->a[i]]))return 0;deleted++;}
 }if(!deleted)return 1;}}
static int ch_cmp(const void*a,const void*b){const ChEntry*x=a,*y=b;return (x->score>y->score)-(x->score<y->score);}
static void ch_walk(Chart9*c,unsigned depth,uint64_t high,ChMask mask){
 Solve9*z=c->p->z;if(z->count>=z->limit||c->limit)return;
 if(++c->nodes>c->nodecap){c->limit=1;return;}
 if(depth==c->nh){uint64_t w[4];ch_store(w,mask);for(unsigned i=0;i<4&&z->count<z->limit;i++)while(w[i]&&z->count<z->limit){unsigned j=64*i+__builtin_ctzll(w[i]);w[i]&=w[i]-1;assert(j<c->nl);uint64_t v=((high|c->lo[j])<<1)|1;unsigned char*g=z->solutions+81*z->count;memcpy(g,c->p->base->grid,81);for(unsigned a=0;a<c->p->n;a++)if(__builtin_parityll(c->f[a]&v)){unsigned row=c->p->actual[a];g[row/9]=row%9+1;}z->count++;}return;}
 ChEntry*e=c->ee[depth];unsigned n=c->nn[depth];
 for(unsigned j=0;j<c->hi[depth].k&&z->count<z->limit&&!c->limit;j++){
  ChMask y=mask;unsigned i=0;for(;i<n;i++){ChEntry*a=&e[i];y=ch_and(y,a->tab[c->keys[a->g]^a->tr[j]]);if(ch_empty(y))break;}if(i<n)continue;
  for(i=0;i<n;i++)c->keys[e[i].g]^=e[i].tr[j];ch_walk(c,depth+1,high|c->hi[depth].v[j],y);for(i=0;i<n;i++)c->keys[e[i].g]^=e[i].tr[j];
 }
}
static int chart9_scan(struct Aff9*p,uint64_t*f,unsigned dimcap,uint64_t nodecap){
 uint64_t ff[AMAX];memcpy(ff,f,p->n*sizeof *f);if(!ch_support(p,ff))return 1;
 uint64_t live=0;for(unsigned i=0;i<p->n;i++)live|=ff[i]>>1;
 unsigned d=__builtin_popcountll(live);if(d>dimcap)return 0;
 ChBasis global={0};unsigned at=0,nb=0;ChBlock blocks[64];uint8_t chosen[324]={0};
 for(unsigned sz=9;sz>=3;sz--)for(unsigned g=0;g<p->ng;g++){
  QGroup*gg=&p->g[g];unsigned k=0;uint16_t active[9];for(unsigned j=0;j<gg->n;j++)if(ff[gg->a[j]])active[k++]=gg->a[j];if(k!=sz)continue;
  ChBasis local={0},tmp=global;unsigned ids[9],r=0;
  for(unsigned j=0;j<k;j++){uint64_t x=ff[active[j]]>>1;if(ch_insert(&local,x,UINT64_C(1)<<r))ids[r++]=active[j];}
  if(r<2)continue;
  unsigned j=0;for(;j<r;j++)if(!ch_insert(&tmp,ff[ids[j]]>>1,UINT64_C(1)<<(at+j)))break;if(j<r)continue;
  ChBlock b={0};for(unsigned t=0;t<k;t++){
   uint64_t x=0;for(unsigned h=0;h<r;h++)x|=(uint64_t)((ids[h]==active[t])^(ff[ids[h]]&1))<<h;
   unsigned good=1;for(unsigned h=0;h<k;h++)if((__builtin_parityll(ch_reduce(&local,ff[active[h]]>>1)&x)^(ff[active[h]]&1))!=(h==t)){good=0;break;}if(good)b.v[b.k++]=x<<at;
  }
  if(!b.k)return 1;if(b.k>=(UINT64_C(1)<<r))continue;global=tmp;at+=r;blocks[nb++]=b;chosen[g]=1;
 }
 for(uint64_t x=live;x;x&=x-1){uint64_t bit=x&-x;if(ch_insert(&global,bit,UINT64_C(1)<<at)){blocks[nb++]=(ChBlock){.k=2,.v={0,UINT64_C(1)<<at}};at++;}}
 assert(at==d);Chart9*c=calloc(1,sizeof *c);if(!c)return 0;c->p=p;c->nodecap=nodecap;
 for(unsigned i=0;i<p->n;i++)c->f[i]=(ch_reduce(&global,ff[i]>>1)<<1)|(ff[i]&1);
 c->nl=1;for(unsigned i=0;i<nb;i++){ChBlock*b=&blocks[i];if(c->nl*b->k<=256){unsigned n=c->nl;for(unsigned j=1;j<b->k;j++)for(unsigned k=0;k<n;k++)c->lo[j*n+k]=c->lo[k]|b->v[j];for(unsigned k=0;k<n;k++)c->lo[k]|=b->v[0];c->nl*=b->k;}else c->hi[c->nh++]=*b;}
 // Compress groups by removing zero forms; keep distinct indices, constants.
 QGroup gs[324];unsigned ng=0;for(unsigned i=0;i<p->ng;i++)if(!chosen[i]){QGroup t={0};for(unsigned j=0;j<p->g[i].n;j++)if(c->f[p->g[i].a[j]])t.a[t.n++]=p->g[i].a[j];if(!t.n){free(c);return 1;}if(t.n==1&&c->f[t.a[0]]==1)continue;gs[ng++]=t;}
 // Greedy completion order. Group dependencies computed once in block space.
 uint64_t dep[324]={0};unsigned cnt[324]={0};for(unsigned i=0;i<ng;i++)for(unsigned j=0;j<c->nh;j++){
  unsigned sig=ch_sig(c->f,&gs[i],c->hi[j].v[0]<<1);for(unsigned t=1;t<c->hi[j].k;t++)if(ch_sig(c->f,&gs[i],c->hi[j].v[t]<<1)!=sig){dep[i]|=UINT64_C(1)<<j;cnt[i]++;break;}}
 ChBlock ordered[64];uint64_t left=c->nh==64?UINT64_MAX:(UINT64_C(1)<<c->nh)-1;for(unsigned i=0;i<c->nh;i++){double best=-1;unsigned jbest=0;for(uint64_t x=left;x;x&=x-1){unsigned j=__builtin_ctzll(x);double v=0;for(unsigned a=0;a<ng;a++)if(dep[a]>>j&1)v+=1.0/(cnt[a]*cnt[a]);v/=c->hi[j].k;if(v>best){best=v;jbest=j;}}ordered[i]=c->hi[jbest];left^=UINT64_C(1)<<jbest;for(unsigned a=0;a<ng;a++)if(dep[a]>>jbest&1)cnt[a]--;}
 memcpy(c->hi,ordered,c->nh*sizeof *ordered);
 // Exact memory budget: allocate tables only for changes in a group signature.
 size_t total=0;for(unsigned i=0;i<ng;i++)total+=(size_t)__builtin_popcountll(dep[i])<<gs[i].n;
 if(total>131072){free(c);return 0;} // at most 4 MiB
 c->arena=aligned_alloc(32,(total?total:1)*sizeof(ChMask));ChEntry *entries=calloc(c->nh?c->nh*ng:1,sizeof *entries);if(!c->arena||!entries){free(c->arena);free(entries);free(c);return 0;}
 for(unsigned j=0;j<c->nh;j++)c->ee[j]=entries+j*ng;
 ChMask initial=ch_zero();for(unsigned i=0;i<c->nl;i++)initial=ch_or(initial,ch_bit(i));
 for(unsigned i=0;i<ng;i++){
  QGroup*g=&gs[i];unsigned size=1u<<g->n;ChMask m[512],tmp[512];memset(m,0,size*sizeof *m);
  unsigned base=ch_sig(c->f,g,1);for(unsigned t=0;t<c->nh;t++)base^=ch_sig(c->f,g,c->hi[t].v[0]<<1);c->keys[i]=base;
  for(unsigned j=0;j<c->nl;j++){unsigned v=ch_sig(c->f,g,c->lo[j]<<1);ChMask b=ch_bit(j);for(unsigned k=0;k<g->n;k++)m[v^(1u<<k)]=ch_or(m[v^(1u<<k)],b);}
  for(int t=(int)c->nh-1;t>=0;t--){unsigned tr[9],u[9],nu=0;ChBlock*b=&c->hi[t];for(unsigned a=0;a<b->k;a++){tr[a]=ch_sig(c->f,g,(b->v[a]^b->v[0])<<1);unsigned j=0;while(j<nu&&u[j]!=tr[a])j++;if(j==nu)u[nu++]=tr[a];}if(nu==1)continue;
   ChEntry*e=&c->ee[t][c->nn[t]++];e->g=i;e->k=g->n;e->tab=c->arena+c->used;c->used+=size;assert(c->used<=total);memcpy(e->tab,m,size*sizeof *m);for(unsigned j=0;j<b->k;j++)e->tr[j]=tr[j];unsigned score=0;
   for(unsigned j=0;j<size;j++){uint64_t w[4];ch_store(w,m[j]);for(unsigned k=0;k<4;k++)score+=__builtin_popcountll(w[k]);ChMask v=ch_zero();for(unsigned k=0;k<nu;k++)v=ch_or(v,m[j^u[k]]);tmp[j]=v;}e->score=(score*512u)/size;memcpy(m,tmp,size*sizeof *m);
  }
  initial=ch_and(initial,m[base]);if(ch_empty(initial))break;
 }
 unsigned old=p->z->count;for(unsigned i=0;i<c->nh;i++)qsort(c->ee[i],c->nn[i],sizeof(ChEntry),ch_cmp);
 if(!ch_empty(initial))ch_walk(c,0,0,initial);p->z->nodes+=c->nodes;int ok=!c->limit;if(!ok)p->z->count=old;
 free(entries);free(c->arena);free(c);return ok;
}
