/* Packed elimination for degree-3 Boolean polynomial descent.
 * Rows ordered by degree, then lexicographic monomial. The caller constructs
 * exact local vanishing equations and multiplication maps. No UNSAT on OOM.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <limits.h>

typedef struct {uint64_t **p;unsigned *order;unsigned n;} E;
static int add(E *e,uint64_t *a,unsigned w){
    while(w){uint64_t v=a[w-1];if(!v){--w;continue;}
        unsigned h=(w-1)*64+63-__builtin_clzll(v);
        uint64_t *b=e->p[h];
        if(!b){b=malloc((size_t)w*sizeof *b);if(!b)return -1;memcpy(b,a,(size_t)w*sizeof *b);e->p[h]=b;e->order[e->n++]=h;return 1;}
        for(unsigned j=0;j<w;j++)a[j]^=b[j];
    }return 0;
}
/* return 0 success, -1 allocation failure. out[h] low-degree row with pivot h
 * for h=0..d, or zero. stats: quadratic rank, total rank, prolongations. */
int macaulay3(unsigned d,unsigned n2,unsigned n3,unsigned nr,const uint64_t *rows,
             const uint32_t *map,unsigned workcap,int saturate,uint64_t *out,unsigned *stats){
    unsigned w2=(n2+63)/64,w3=(n3+63)/64,wa=(d+64)/64;int rc=-1;
    E e={calloc(n3,sizeof(uint64_t*)),malloc((size_t)n3*sizeof(unsigned)),0};
    uint64_t *buf=calloc(w3,sizeof *buf);unsigned *queue=malloc((size_t)n2*sizeof *queue);
    if(!e.p||!e.order||!buf||!queue)goto done;
    memset(out,0,(size_t)(d+1)*wa*sizeof *out);
    for(unsigned i=0;i<nr;i++){memcpy(buf,rows+(size_t)i*w2,(size_t)w2*sizeof *buf);if(add(&e,buf,w2)<0)goto done;}
    stats[0]=e.n;unsigned nq=e.n,at=0,scanned=e.n,work=0;memcpy(queue,e.order,(size_t)nq*sizeof *queue);
    while(at<nq&&work<workcap){unsigned h=queue[at++],len=h/64+1;const uint64_t *row=e.p[h];
        for(unsigned j=0;j<d&&work<workcap;j++){
            memset(buf,0,(size_t)w3*sizeof *buf);const uint32_t *m=map+(size_t)j*n2;unsigned top=0;
            for(unsigned k=0;k<len;k++)for(uint64_t v=row[k];v;v&=v-1){unsigned idx=m[64*k+__builtin_ctzll(v)];buf[idx/64]^=UINT64_C(1)<<(idx%64);if(idx/64+1>top)top=idx/64+1;}
            ++work;if(add(&e,buf,top)<0)goto done;
        }
        if(saturate&&at==nq){int affine=0;for(unsigned i=scanned;i<e.n;i++){unsigned k=e.order[i];if(k<n2){queue[nq++]=k;if(k<=d)affine=1;}}scanned=e.n;if(affine)break;}
    }
    for(unsigned h=0;h<=d;h++)if(e.p[h])memcpy(out+(size_t)h*wa,e.p[h],(size_t)(h/64+1)*sizeof *out);
    stats[1]=e.n;stats[2]=work;rc=0;
 done: if(e.p)for(unsigned i=0;i<e.n;i++)free(e.p[e.order[i]]);free(e.p);free(e.order);free(buf);free(queue);return rc;
}
