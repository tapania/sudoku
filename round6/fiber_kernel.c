/* Native quotient fiber closure. All rows live in an immutable quotient of
 * the degree-two polynomial space. Conditional linear equations and their
 * products are the only new generators. Return -1 on allocation failure. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
typedef struct {unsigned n,w,aw,d;uint64_t *p;uint8_t *has;unsigned *queue,nq;} F;
static int add(F *f,uint64_t *a){
 unsigned w=f->w;
 while(w){uint64_t v=a[w-1];if(!v){--w;continue;}unsigned h=(w-1)*64+63-__builtin_clzll(v);assert(h<f->n);uint64_t *b=f->p+(size_t)h*f->w;
  if(!f->has[h]){f->has[h]=1;memcpy(b,a,w*sizeof *b);if(h<=f->d)f->queue[f->nq++]=h;return (int)h;}
  for(unsigned i=0;i<w;i++)a[i]^=b[i];
 }return -2;
}
/* Caller supplies zeroed/reusable workspace. out uses (d+1) affine rows. */
int fiber2(unsigned d,unsigned n,unsigned nr,const uint64_t *in,const uint64_t *mul,uint64_t *p,uint8_t *has,uint64_t *out){
 unsigned w=(n+63)/64,aw=(d+64)/64;F f={n,w,aw,d,p,has,NULL,0};
 unsigned *queue=malloc((size_t)(d+1)*sizeof *queue);uint64_t *buf=calloc(w,sizeof *buf);if(!queue||!buf){free(queue);free(buf);return -1;}f.queue=queue;
 memset(has,0,n);memset(out,0,(size_t)(d+1)*aw*sizeof *out);int rc=0;
 for(unsigned i=0;i<nr;i++){memset(buf,0,w*sizeof *buf);memcpy(buf,in+(size_t)i*aw,aw*sizeof *buf);if(add(&f,buf)==0){rc=1;goto done;}}
 for(unsigned at=0;at<f.nq;at++){unsigned h=queue[at];const uint64_t *a=p+(size_t)h*w;
  for(unsigned j=0;j<d;j++){
   memset(buf,0,w*sizeof *buf);const uint64_t *m=mul+(size_t)j*(d+1)*w;
   for(unsigned k=0;k<=h/64;k++)for(uint64_t v=a[k];v;v&=v-1){unsigned idx=64*k+__builtin_ctzll(v);const uint64_t *b=m+(size_t)idx*w;for(unsigned z=0;z<w;z++)buf[z]^=b[z];}
   if(add(&f,buf)==0){rc=1;goto done;}
  }
 }
 for(unsigned h=1;h<=d;h++)if(has[h])memcpy(out+(size_t)h*aw,p+(size_t)h*w,(h/64+1)*sizeof *out);
 done:free(queue);free(buf);return rc;
}
