/* Hash the two-dimensional dual planes of small full-support factors.
 * For linear observables a,b in a group, the product a*b evaluated on
 * one-hot labels is the XOR of all labels in the corresponding bucket. */
#define PLHASH 4096
struct PLE {uint64_t a,b,prod;};
static unsigned plhash(uint64_t a,uint64_t b){uint64_t h=(a^(a>>23))*UINT64_C(0x9e3779b97f4a7c15)^(b^(b>>21))*UINT64_C(0xbf58476d1ce4e5b9);return (unsigned)(h^(h>>32))&(PLHASH-1);}
static int pl_add(struct PLE*tab,unsigned*used,uint64_t a,uint64_t b,uint64_t product,uint64_t*piv,unsigned*rank){
 unsigned i=plhash(a,b);while(tab[i].a&&(tab[i].a!=a||tab[i].b!=b))i=(i+1)&(PLHASH-1);
 if(tab[i].a)return ol_aff_add(piv,product^tab[i].prod,rank);
 if(*used<PLHASH*3/4){tab[i]=(struct PLE){a,b,product};(*used)++;}return 1;
}
static int plane_support(struct Aff9*p,uint64_t*f,unsigned*bg,unsigned*k,unsigned rounds,unsigned maxk){
 for(unsigned round=0;;round++){
  if(!shared_support(p,f,bg,k))return 0;if(!*k||round==rounds)return 1;
  struct PLE tab[PLHASH]={0};unsigned used=0,rank=0;uint64_t piv[64]={0};
  for(unsigned g=0;g<p->ng;g++){QGroup*q=&p->g[g];uint64_t fs[9];unsigned n=0;
   for(unsigned j=0;j<q->n;j++)if(f[q->a[j]])fs[n++]=f[q->a[j]];
   if(n<3||n>maxk)continue;
   uint64_t sums[64]={0};unsigned lim=1u<<(n-1),all=(1u<<n)-1;
   for(unsigned m=1;m<(1u<<n);m++){unsigned j=low9(m);sums[m]=sums[m&(m-1)]^fs[j];}
   for(unsigned x=1;x<lim;x++){uint64_t a=sums[x]&~UINT64_C(1);unsigned aa=x^((sums[x]&1)?all:0);
    for(unsigned y=x+1;y<lim;y++){uint64_t b=sums[y]&~UINT64_C(1),c=a^b;if(!(a<b&&b<c)&&!(b<a&&a<c))continue;
     // numeric ordering of the canonical pair is independent of basis choice
     unsigned bb=y^((sums[y]&1)?all:0);uint64_t pr=sums[aa&bb];if(a<b){if(!pl_add(tab,&used,a,b,pr,piv,&rank))return 0;}else if(!pl_add(tab,&used,b,a,pr,piv,&rank))return 0;
    }
   }
  }
  if(!rank)return 1;
  for(int j=63;j>0;j--)if(piv[j])a_fix(f,p->n,piv[j]);
 }
}
