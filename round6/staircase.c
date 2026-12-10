/* Canonical cubic pivots plus noncanonical syzygy reduction. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
typedef struct { uint64_t **p; unsigned *order,n; uint64_t xors; } E;
static int add(E *e,uint64_t *a,unsigned w){
 while(w){uint64_t v=a[w-1]; if(!v){--w;continue;}
  unsigned h=(w-1)*64+63-__builtin_clzll(v);uint64_t *b=e->p[h];
  if(!b){b=malloc((size_t)w*sizeof *b);if(!b)return -1;memcpy(b,a,(size_t)w*sizeof *b);e->p[h]=b;e->order[e->n++]=h;return 1;}
  e->xors+=w;for(unsigned j=0;j<w;j++)a[j]^=b[j];
 }return 0;
}
static unsigned mul(uint64_t *buf,unsigned w3,const uint64_t *row,unsigned len,const uint32_t *map){
 memset(buf,0,(size_t)w3*sizeof *buf);unsigned top=0;
 for(unsigned k=0;k<len;k++)for(uint64_t v=row[k];v;v&=v-1){unsigned idx=map[64*k+__builtin_ctzll(v)];buf[idx/64]^=UINT64_C(1)<<(idx%64);if(idx/64+1>top)top=idx/64+1;}
 return top;
}
/* mode 0 old schedule; mode 1 canonical schedule; mode 2 canonical schedule
 * and early restart at first new affine equation (sound but different closure). */
int staircase3(unsigned d,unsigned n2,unsigned n3,unsigned nr,const uint64_t *rows,const uint32_t *map,unsigned workcap,int mode,uint64_t *out,uint64_t *stats){
 unsigned w2=(n2+63)/64,w3=(n3+63)/64,wa=(d+64)/64;int rc=-1;
 E e={calloc(n3,sizeof(uint64_t*)),malloc((size_t)n3*sizeof(unsigned)),0,0};
 uint64_t *buf=calloc(w3,sizeof *buf);unsigned *queue=malloc((size_t)n2*sizeof *queue),*owner=malloc((size_t)n3*sizeof *owner),*cost=malloc((size_t)n3*sizeof *cost);uint8_t *done=calloc((size_t)n2*d,1);
 if(!e.p||!e.order||!buf||!queue||!owner||!cost||!done)goto end;
 memset(out,0,(size_t)(d+1)*wa*sizeof *out);memset(stats,0,8*sizeof *stats);
 for(unsigned i=0;i<nr;i++){memcpy(buf,rows+(size_t)i*w2,(size_t)w2*sizeof *buf);if(add(&e,buf,w2)<0)goto end;}
 unsigned nq=e.n,at=0,scanned=e.n,work=0,canonical=0;stats[0]=e.n;memcpy(queue,e.order,(size_t)nq*sizeof *queue);
 while(at<nq&&work<workcap){unsigned endq=nq;
  if(mode){
   for(unsigned k=n2;k<n3;k++){owner[k]=UINT32_MAX;cost[k]=UINT32_MAX;}
   for(unsigned i=at;i<endq;i++){unsigned h=queue[i];if(h<=d)continue;unsigned wt=0;for(unsigned k=0;k<=h/64;k++)wt+=__builtin_popcountll(e.p[h][k]);
    for(unsigned j=0;j<d;j++){unsigned k=map[(size_t)j*n2+h];if(k>=n2&&!e.p[k]&&wt<cost[k]){cost[k]=wt;owner[k]=h*d+j;}}
   }
   for(unsigned k=n2;k<n3&&work<workcap;k++)if(owner[k]!=UINT32_MAX){unsigned h=owner[k]/d,j=owner[k]%d;unsigned top=mul(buf,w3,e.p[h],h/64+1,map+(size_t)j*n2);
    // Lexicographic degree-compatible leading term; direct insertion is exact.
    assert(top && (top-1)*64+63-__builtin_clzll(buf[top-1])==k);
    assert(!e.p[k]);uint64_t *v=malloc((size_t)top*sizeof *v);if(!v)goto end;memcpy(v,buf,(size_t)top*sizeof *v);e.p[k]=v;e.order[e.n++]=k;done[(size_t)h*d+j]=1;++work;++canonical;
   }
  }
  while(at<endq&&work<workcap){unsigned h=queue[at++];for(unsigned j=0;j<d&&work<workcap;j++){
   if(done[(size_t)h*d+j])continue;unsigned top=mul(buf,w3,e.p[h],h/64+1,map+(size_t)j*n2);++work;if(add(&e,buf,top)<0)goto end;
   if(mode==2&&e.n&&e.order[e.n-1]<=d&&e.n>scanned)goto finish;
  }}
  int affine=0;for(unsigned i=scanned;i<e.n;i++){unsigned h=e.order[i];if(h<n2){queue[nq++]=h;if(h<=d)affine=1;}}scanned=e.n;if(affine)break;
 }
 finish:
 for(unsigned h=0;h<=d;h++)if(e.p[h])memcpy(out+(size_t)h*wa,e.p[h],(size_t)(h/64+1)*sizeof *out);
 stats[1]=e.n;stats[2]=work;stats[3]=canonical;stats[4]=e.xors;for(unsigned h=n2;h<n3;h++)stats[5]+=e.p[h]!=NULL;stats[6]=n3-n2;stats[7]=nq;rc=0;
 end:if(e.p)for(unsigned i=0;i<e.n;i++)free(e.p[e.order[i]]);free(e.p);free(e.order);free(buf);free(queue);free(owner);free(cost);free(done);return rc;
}
