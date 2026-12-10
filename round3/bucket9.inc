/* Exact shared-fiber indicator lifting. Local support fixpoint required.
 * First k-1 forms of a k-label factor are independent. If the intersection
 * of two factor spans has rank >=2, match all local labels by the evaluation
 * on that intersection. Every signature bucket is a shared indicator. */
struct BF {uint64_t f[9],v[8],pivot;uint16_t tag[8];unsigned k;};
static unsigned b_build(struct Aff9*p,const uint64_t*f,struct BF*a){
 unsigned n=0;
 for(unsigned g=0;g<p->ng;g++){QGroup*q=&p->g[g];uint64_t fs[9];unsigned k=0;
  for(unsigned j=0;j<q->n;j++)if(f[q->a[j]])fs[k++]=f[q->a[j]];if(k<3)continue;
  struct BF*b=&a[n++];b->k=k;b->pivot=0;memcpy(b->f,fs,k*sizeof *fs);
  for(unsigned i=0;i<k-1;i++){uint64_t x=fs[i]&~UINT64_C(1);unsigned t=1u<<i;
   for(unsigned j=0;j<i;j++)if(x&(UINT64_C(1)<<a_hi(b->v[j]))){x^=b->v[j];t^=b->tag[j];}
   assert(x);b->v[i]=x;b->tag[i]=t;b->pivot|=UINT64_C(1)<<a_hi(x);
  }
 }return n;
}
static int b_pair(const struct BF*a,const struct BF*b,uint64_t*piv,unsigned*rank){
 // Pivot mask overlap is a necessary upper bound on the intersection rank.
 if(__builtin_popcountll(a->pivot&b->pivot)<2)return 1;
 uint64_t v[16],bits[16];uint32_t t[16],rel[8];unsigned nr=a->k-1,ns=0;
 for(unsigned i=0;i<nr;i++){v[i]=a->v[i];bits[i]=UINT64_C(1)<<a_hi(v[i]);t[i]=a->tag[i];}
 for(unsigned i=0;i<b->k-1;i++){
  uint64_t x=b->f[i]&~UINT64_C(1);unsigned s=1u<<(9+i);
  for(unsigned j=0;j<nr;j++)if(x&bits[j]){x^=v[j];s^=t[j];}
  if(x){v[nr]=x;bits[nr]=UINT64_C(1)<<a_hi(x);t[nr++]=s;}else rel[ns++]=s;
 }
 if(ns<2)return 1;
 unsigned ca=0,cb=0,sa[9]={0},sb[9]={0};for(unsigned i=0;i<a->k;i++)ca|=(a->f[i]&1)<<i;for(unsigned i=0;i<b->k;i++)cb|=(b->f[i]&1)<<i;
 for(unsigned i=0;i<ns;i++){unsigned x=rel[i]&511,y=rel[i]>>9,ac=__builtin_parity(x&ca),bc=__builtin_parity(y&cb);
  for(unsigned j=0;j<a->k;j++)sa[j]|=(((x>>j)&1)^ac)<<i;
  for(unsigned j=0;j<b->k;j++)sb[j]|=(((y>>j)&1)^bc)<<i;
 }
 unsigned seen=0;
 for(unsigned i=0;i<a->k;i++)if(!(seen>>i&1)){unsigned aa=0,bb=0;uint64_t e=0;
  for(unsigned j=i;j<a->k;j++)if(sa[j]==sa[i]){aa|=1u<<j;e^=a->f[j];}
  for(unsigned j=0;j<b->k;j++)if(sb[j]==sa[i]){bb|=1u<<j;e^=b->f[j];}
  seen|=aa;
  if(!bb){for(unsigned m=aa;m;m&=m-1)if(!ol_aff_add(piv,a->f[low9(m)],rank))return 0;}
  else if(e&&!ol_aff_add(piv,e,rank))return 0;
 }
 for(unsigned i=0;i<b->k;i++){unsigned ok=0;for(unsigned j=0;j<a->k;j++)ok|=sb[i]==sa[j];if(!ok&&!ol_aff_add(piv,b->f[i],rank))return 0;}
 return 1;
}
static int bucket_support(struct Aff9*p,uint64_t*f,unsigned*bg,unsigned*k,unsigned rounds){
 for(unsigned round=0;;round++){
  if(!shared_support(p,f,bg,k))return 0;if(!*k||round==rounds)return 1;
  struct BF a[324];unsigned n=b_build(p,f,a),rank=0;uint64_t piv[64]={0};
  for(unsigned i=0;i<n;i++)for(unsigned j=i+1;j<n;j++)if(!b_pair(&a[i],&a[j],piv,&rank))return 0;
  if(!rank)return 1;
  for(int j=63;j>0;j--)if(piv[j])a_fix(f,p->n,piv[j]);
 }
}
