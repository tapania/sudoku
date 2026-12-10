/* Exact mod-4 quadratic-phase oracle for punctured affine 2-blocks.
   Each block has choices 01,10,11; 00 is the removed point.
   First bit has occupancy column occ[i], second bit is invisible to occupancy.
   The full dense quadratic phase is arbitrary (random in benchmarks). */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static uint64_t rng=0x9e3779b97f4a7c15ULL;
static uint64_t random64(void){rng^=rng>>12;rng^=rng<<25;rng^=rng>>27;return rng*2685821657736338717ULL;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
typedef struct{int n,nb;uint64_t *occ,*Q;unsigned char *lin;} Instance;
static Instance make(int n,int rank){Instance a={n,(2*n+63)/64,0,0,0};a.occ=calloc((size_t)n,sizeof(uint64_t));a.lin=malloc((size_t)2*n);a.Q=malloc((size_t)2*n*a.nb*sizeof(uint64_t));assert(a.occ&&a.lin&&a.Q);uint64_t mask=rank==64?UINT64_MAX:((UINT64_C(1)<<rank)-1);for(int i=0;i<n;i++)a.occ[i]=random64()&mask;for(int i=0;i<2*n;i++){a.lin[i]=(unsigned char)(random64()&1);for(int j=0;j<a.nb;j++)a.Q[(size_t)i*a.nb+j]=random64();}return a;}
static void release(Instance*a){free(a->occ);free(a->Q);free(a->lin);}
static int phase_add(const Instance*a,const int*ids,int k,int i){unsigned z=a->lin[i];for(int j=0;j<k;j++){int u=ids[j],lo=u<i?u:i,hi=u<i?i:u;z^=(unsigned)(a->Q[(size_t)lo*a->nb+hi/64]>>(hi%64))&1;}return (int)z;}
static int phase(const Instance*a,const int*ids,int k){int z=0;for(int j=0;j<k;j++)z^=phase_add(a,ids,j,ids[j]);return z?-1:1;}
static int sum_term(const Instance*a,const int*blocks,int k,uint64_t t){int ans=0;for(unsigned x=0;x<(1u<<(2*k));x++){uint64_t o=0;int ids[4],n=0;for(int j=0;j<k;j++){int v=(int)(x>>(2*j))&3,i=blocks[j];if(v&1){o^=a->occ[i];ids[n++]=2*i;}if(v&2)ids[n++]=2*i+1;}if(o==t)ans+=phase(a,ids,n);}return ans;}
static int oracle4(const Instance*a,uint64_t t){int ans=sum_term(a,NULL,0,t);for(int i=0;i<a->n;i++){int b[2]={i,0};ans=(ans-sum_term(a,b,1,t))&3;for(int j=0;j<i;j++){b[1]=j;ans=(ans+sum_term(a,b,2,t))&3;}}if(a->n&1)ans=-ans;return (int)((unsigned)ans&3u);}
/* Reference over all 3^n original choices, with incremental phase. */
static int brute_rec(const Instance*a,int i,uint64_t o,uint64_t t,int sign,int *ids,int k){if(i==a->n)return o==t?sign:0;int r=0,ix=2*i,iy=ix+1;int qx=phase_add(a,ids,k,ix),qy=phase_add(a,ids,k,iy);ids[k]=ix;r+=brute_rec(a,i+1,o^a->occ[i],t,qx?-sign:sign,ids,k+1);ids[k]=iy;r+=brute_rec(a,i+1,o,t,qy?-sign:sign,ids,k+1);ids[k]=ix;ids[k+1]=iy;int q=qx^phase_add(a,ids,k+1,iy);r+=brute_rec(a,i+1,o^a->occ[i],t,q?-sign:sign,ids,k+2);return r&3;}
static int brute(const Instance*a,uint64_t t){int *ids=malloc((size_t)2*a->n*sizeof(int));assert(ids);int r=brute_rec(a,0,0,t,1,ids,0)&3;free(ids);return r;}
int main(void){int even_detect=0;for(int i=0;i<1000;i++){int n=1+(int)(random64()%8),rank=1+(int)(random64()%6);Instance a=make(n,rank);uint64_t t=random64()&((1u<<rank)-1);int v=oracle4(&a,t);assert(v==brute(&a,t));even_detect+=v==2&&t!=0;release(&a);}printf("1000 mod4 dense-phase cross-checks passed; even nonzero-target detections=%d\n",even_detect);puts("blocks,terms,oracle_seconds,reference_seconds,residue");int ns[]={8,10,12,14,64,256,1024,4096};for(unsigned k=0;k<sizeof ns/sizeof *ns;k++){int n=ns[k];Instance a=make(n,n<12?4:12);uint64_t t=a.occ[0];double s=now();int r=oracle4(&a,t);double dt=now()-s,br=-1;if(n<=14){s=now();int ref=brute(&a,t);br=now()-s;assert(ref==r);}printf("%d,%llu,%.9f,%.9f,%d\n",n,1ULL+n+(unsigned long long)n*(n-1)/2,dt,br,r);fflush(stdout);release(&a);}return 0;}
