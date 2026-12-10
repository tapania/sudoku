/* Generalized Sudoku exact-cover container front end, C11 + GMP.
 * Complete practical DLX / fast9 backend; NOT the external subexponential CSP.
 * The signed canonical-membership mode uses exact integer inclusion-exclusion. */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <assert.h>
#include <limits.h>
#include <time.h>
#include <gmp.h>
#include <errno.h>
#include "fast9.c"
typedef struct{int v[4],cell,digit;} Row;
typedef struct{int u,m,b,s,N;Row*rows;int*off,*inc,*grid;} Cover;
typedef struct Run Run;
struct Run {int K,count;int *grids;uint64_t nodes,containers,cnodes,small,checks,ie;int ell,d,sign,backend,limit;void (*inspect)(Cover*,Run*,const unsigned char*);};
static void *mem(size_t n,size_t s){if(s&&n>SIZE_MAX/s){fprintf(stderr,"size overflow\n");exit(2);}void*p=calloc(n?n:1,s?s:1);if(!p){perror("calloc");exit(2);}return p;}
static double clocksec(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void req(int n,int s,int N,int i,int d,int q[4]){int r=i/s,c=i%s,b=(r/n)*n+c/n;q[0]=i;q[1]=N+r*s+d-1;q[2]=2*N+c*s+d-1;q[3]=3*N+b*s+d-1;}
static void incidence(Cover*c){c->off=mem(c->u+1,sizeof(int));c->inc=mem(4*(size_t)c->m,sizeof(int));for(int i=0;i<c->m;i++)for(int j=0;j<4;j++)c->off[c->rows[i].v[j]+1]++;for(int i=0;i<c->u;i++)c->off[i+1]+=c->off[i];int *a=mem(c->u,sizeof(int));memcpy(a,c->off,c->u*sizeof(int));for(int i=0;i<c->m;i++)for(int j=0;j<4;j++)c->inc[a[c->rows[i].v[j]]++]=i;free(a);}
static void release(Cover*c){free(c->rows);free(c->off);free(c->inc);}
static int create(Cover*c,int n,int*grid){
 if(n<1||n>32)return -1;int s=n*n,N=s*s,b=0;c->s=s;c->N=N;c->grid=grid;int*map=mem(4*(size_t)N,sizeof(int));
 for(int i=0;i<N;i++){int d=grid[i];if(d<0||d>s){free(map);return -1;}if(!d){b++;continue;}int q[4];req(n,s,N,i,d,q);for(int j=0;j<4;j++){if(map[q[j]]){free(map);return 0;}map[q[j]]=-1;}}
 c->b=b;int u=0;for(int i=0;i<4*N;i++)if(map[i]!=-1)map[i]=u++;c->u=u;assert(u==4*b);
 size_t max=(size_t)b*(s<b?s:b);if(max>INT_MAX/4-4*(size_t)N-1){free(map);return -1;}c->rows=mem(max,sizeof(Row));
 for(int i=0;i<N;i++)if(!grid[i])for(int d=1;d<=s;d++){int q[4];req(n,s,N,i,d,q);if(map[q[1]]<0||map[q[2]]<0||map[q[3]]<0)continue;Row*r=&c->rows[c->m++];for(int j=0;j<4;j++)r->v[j]=map[q[j]];r->cell=i;r->digit=d;}
 assert((size_t)c->m<=max);free(map);incidence(c);return 1;
}
static int subset(const Row*r,const unsigned char*x){return x[r->v[0]]&&x[r->v[1]]&&x[r->v[2]]&&x[r->v[3]];}
static void mark(const Row*r,unsigned char*x,int v){for(int j=0;j<4;j++)x[r->v[j]]=v;}
/* Count covers of an arbitrary target, using only row IDs >= start. */
static int cap_count(Cover*c,unsigned char*x,int left,int start,int K){
 if(!left)return 1;int best=-1,nmin=INT_MAX;
 for(int j=0;j<c->u;j++)if(x[j]){int n=0;for(int i=c->off[j];i<c->off[j+1];i++)if(c->inc[i]>=start&&subset(c->rows+c->inc[i],x))n++;if(!n)return 0;if(n<nmin){nmin=n;best=j;if(n==1)break;}}
 int total=0;for(int i=c->off[best];i<c->off[best+1]&&total<K;i++){int id=c->inc[i];Row*r=c->rows+id;if(id<start||!subset(r,x))continue;mark(r,x,0);total+=cap_count(c,x,left-4,start,K-total);mark(r,x,1);}return total;
}
typedef struct{Cover*c;int *ids,ni,*bits,t,k;unsigned char*mask;mpz_t sum,term;} IE;
static void ie_rec(IE*z,int i,int parity){if(i==z->t){unsigned long n=0;for(int j=0;j<z->ni;j++)n+=subset(z->c->rows+z->ids[j],z->mask);if(n>=(unsigned)z->k){mpz_bin_uiui(z->term,n,z->k);if(parity)mpz_sub(z->sum,z->sum,z->term);else mpz_add(z->sum,z->sum,z->term);}return;}ie_rec(z,i+1,parity^1);z->mask[z->bits[i]]=1;ie_rec(z,i+1,parity);z->mask[z->bits[i]]=0;}
static int ie_count(Cover*c,unsigned char*x,int left,int start,int K,Run*z){if(left<=8)return cap_count(c,x,left,start,K);IE a={.c=c,.t=left,.k=left/4};a.ids=mem(c->m,sizeof(int));a.bits=mem(left,sizeof(int));a.mask=mem(c->u,1);int t=0;for(int j=0;j<c->u;j++)if(x[j])a.bits[t++]=j;assert(t==left);for(int i=start;i<c->m;i++)if(subset(c->rows+i,x))a.ids[a.ni++]=i;mpz_inits(a.sum,a.term,NULL);z->ie++;ie_rec(&a,0,0);assert(mpz_sgn(a.sum)>=0);int r=mpz_cmp_ui(a.sum,K)>=0?K:(int)mpz_get_ui(a.sum);mpz_clears(a.sum,a.term,NULL);free(a.ids);free(a.bits);free(a.mask);return r;}
static int canonical(Cover*c,int*S,int k,Run*z){z->checks++;unsigned char*x=mem(c->u,1);for(int j=0;j<k;j++){Row*r=c->rows+S[j];for(int l=0;l<4;l++)assert(!x[r->v[l]]);mark(r,x,1);}int start=0,total=0,left=4*k;for(int j=0;j<k&&total<z->K;j++){for(int i=start;i<S[j]&&total<z->K;i++){Row*r=c->rows+i;if(!subset(r,x))continue;mark(r,x,0);total+=z->sign?ie_count(c,x,left-4,i+1,z->K-total,z):cap_count(c,x,left-4,i+1,z->K-total);mark(r,x,1);}mark(c->rows+S[j],x,0);left-=4;start=S[j]+1;}free(x);return total<z->K;}
/* Streaming top-K small family, no exponential list in memory. */
typedef struct{Cover*c;Run*z;unsigned char *f,*r,*x;int*S,nf;uint64_t *deg,count;int overflow;} Stream;
static void visit_small(Stream*a,int k,int start,int hits){if(a->overflow)return;if(hits==a->nf){if(a->count==UINT64_MAX){a->overflow=1;return;}a->count++;for(int j=0;j<k;j++)if(!a->f[a->S[j]])a->deg[a->S[j]]++;}if(k==a->z->ell)return;
 for(int i=start;i<a->c->m;i++){if(a->r[i])continue;Row*r=a->c->rows+i;if(!subset(r,a->x))continue;a->S[k]=i;if(!canonical(a->c,a->S,k+1,a->z))continue;mark(r,a->x,0);visit_small(a,k+1,i+1,hits+a->f[i]);mark(r,a->x,1);}}
static uint64_t degrees(Cover*c,Run*z,unsigned char*f,unsigned char*r,int nf,uint64_t*deg){Stream a={.c=c,.z=z,.f=f,.r=r,.nf=nf,.deg=deg};a.S=mem(z->ell,sizeof(int));a.x=mem(c->u,1);memset(a.x,1,c->u);visit_small(&a,0,0,0);free(a.S);free(a.x);if(a.overflow){z->limit=1;return 0;}if(UINT64_MAX-z->small<a.count)z->small=UINT64_MAX;else z->small+=a.count;return a.count;}
/* Array dancing links, deterministic minimum-column backend. */
typedef struct{int L,R,U,D,C,id;} Node;
typedef struct{Cover*c;Run*z;Node*a;int*size,*chosen;int p,local;} DLX;
static void dl_cover(DLX*d,int c){Node*a=d->a;a[a[c].R].L=a[c].L;a[a[c].L].R=a[c].R;for(int i=a[c].D;i!=c;i=a[i].D)for(int j=a[i].R;j!=i;j=a[j].R){a[a[j].D].U=a[j].U;a[a[j].U].D=a[j].D;d->size[a[j].C]--;}}
static void dl_uncover(DLX*d,int c){Node*a=d->a;for(int i=a[c].U;i!=c;i=a[i].U)for(int j=a[i].L;j!=i;j=a[j].L){d->size[a[j].C]++;a[a[j].D].U=j;a[a[j].U].D=j;}a[a[c].R].L=c;a[a[c].L].R=c;}
static void record(Cover*c,Run*z,const int*g){for(int i=0;i<z->count;i++)if(!memcmp(z->grids+i*(size_t)c->N,g,c->N*sizeof(int)))return;if(z->count<z->K)memcpy(z->grids+(size_t)z->count++*c->N,g,c->N*sizeof(int));}
static void dl_search(DLX*d,int k){d->z->nodes++;Node*a=d->a;if(!a[0].R){assert(k==d->c->b);int*g=mem(d->c->N,sizeof(int));memcpy(g,d->c->grid,d->c->N*sizeof(int));for(int j=0;j<k;j++){Row*r=d->c->rows+d->chosen[j];g[r->cell]=r->digit;}record(d->c,d->z,g);free(g);d->local++;return;}
 int c=a[0].R;for(int i=a[c].R;i;i=a[i].R)if(d->size[i]<d->size[c]){c=i;if(d->size[c]<=1)break;}if(!d->size[c])return;dl_cover(d,c);for(int i=a[c].D;i!=c&&d->z->count<d->z->K&&d->local<d->z->K;i=a[i].D){d->chosen[k]=a[i].id;for(int j=a[i].R;j!=i;j=a[j].R)dl_cover(d,a[j].C);dl_search(d,k+1);for(int j=a[i].L;j!=i;j=a[j].L)dl_uncover(d,a[j].C);}dl_uncover(d,c);}
static void solve_container(Cover*c,Run*z,const unsigned char*allow){z->containers++;if(z->inspect){z->inspect(c,z,allow);return;}if(c->s==9&&z->backend>=0){unsigned char p[81],a[729]={0};for(int i=0;i<81;i++){p[i]=c->grid[i];if(p[i])a[i*9+p[i]-1]=1;}for(int i=0;i<c->m;i++)if(!allow||allow[i])a[c->rows[i].cell*9+c->rows[i].digit-1]=1;unsigned char*g=mem(z->K,81);uint64_t stats[3];unsigned k=fast9(p,a,z->K,z->backend,g,stats);z->nodes+=stats[0];for(unsigned j=0;j<k;j++){int b[81];for(int i=0;i<81;i++)b[i]=g[81*j+i];record(c,z,b);}free(g);return;}
 DLX d={.c=c,.z=z,.p=c->u+1};d.a=mem((size_t)c->u+1+4*(size_t)c->m,sizeof(Node));d.size=mem(c->u+1,sizeof(int));d.chosen=mem(c->b,sizeof(int));Node*a=d.a;for(int i=0;i<=c->u;i++){a[i].L=i?i-1:c->u;a[i].R=i==c->u?0:i+1;a[i].U=a[i].D=i;}
 for(int i=0;i<c->m;i++)if(!allow||allow[i]){int first=d.p;for(int j=0;j<4;j++){int k=d.p++,col=c->rows[i].v[j]+1;a[k]=(Node){.L=first+(j+3)%4,.R=first+(j+1)%4,.U=a[col].U,.D=col,.C=col,.id=i};a[a[col].U].D=k;a[col].U=k;d.size[col]++;}}
 dl_search(&d,0);free(d.a);free(d.size);free(d.chosen);
}
/* The theoretical d is chosen using exact integers. Clamp at M+1, since
 * larger values mean the immediate one-container path anyway. */
static int choose_d(Cover*c,Run*z){mpz_t h,t,p;mpz_inits(h,t,p,NULL);for(int j=0;j<=z->ell&&j<=c->b;j++){mpz_bin_uiui(t,c->u,4*j);mpz_add(h,h,t);}mpz_mul_ui(h,h,z->K);int lo=1,hi=c->m+1;while(lo<hi){int m=lo+(hi-lo)/2;mpz_ui_pow_ui(p,m,z->ell);if(mpz_cmp(p,h)>0)hi=m;else lo=m+1;}mpz_clears(h,t,p,NULL);return lo;}
static void container_rec(Cover*c,Run*z,unsigned char*f,unsigned char*r,int nf){if(z->count>=z->K||z->limit)return;z->cnodes++;uint64_t*deg=mem(c->m,sizeof(uint64_t));uint64_t cnt=degrees(c,z,f,r,nf,deg);if(z->limit){free(deg);return;}int a=0,v=-1;for(int i=0;i<c->m;i++)if(deg[i]){a++;if(v<0||deg[i]<deg[v])v=i;}
 if((uint64_t)a<=(uint64_t)z->ell*z->d){unsigned char*allow=mem(c->m,1);for(int i=0;i<c->m;i++)allow[i]=f[i]||deg[i];solve_container(c,z,allow);free(allow);free(deg);return;}
 if(nf+1>=z->ell||!cnt||deg[v]>(cnt-1)/(unsigned)z->d){z->limit=1;free(deg);return;}free(deg);f[v]=1;container_rec(c,z,f,r,nf+1);f[v]=0;r[v]=1;container_rec(c,z,f,r,nf);r[v]=0;
}
static void run_cover(Cover*c,Run*z,int tight){if(!c->b){record(c,z,c->grid);return;}if(c->m<c->b)return;z->ell=z->ell>c->b?c->b:z->ell;if(!z->ell){int l=1;while((1ULL<<l)<=(unsigned)c->b)l++;int j=1;while((j+1)*(j+1)<=l)j++;z->ell=c->b/j;if(z->ell<1)z->ell=1;if(c->b>1&&z->ell>c->b/2)z->ell=c->b/2;}
 unsigned char*f=mem(c->m,1),*r=mem(c->m,1);if(tight){uint64_t*deg=mem(c->m,sizeof(uint64_t));uint64_t h=degrees(c,z,f,r,0,deg);free(deg);mpz_t p;mpz_init(p);int lo=1,hi=c->m+1;while(lo<hi){int mid=lo+(hi-lo)/2;mpz_ui_pow_ui(p,mid,z->ell);if(mpz_cmp_ui(p,h)>0)hi=mid;else lo=mid+1;}z->d=lo;mpz_clear(p);}else z->d=choose_d(c,z);
 if(!z->limit){if((uint64_t)c->m<=(uint64_t)z->ell*z->d){z->cnodes++;solve_container(c,z,NULL);}else container_rec(c,z,f,r,0);}free(f);free(r);
}
static int valid(int n,const int*p,const int*g){int s=n*n,N=s*s;unsigned char*x=mem(4*(size_t)N,1);for(int i=0;i<N;i++){if(g[i]<1||g[i]>s||(p[i]&&p[i]!=g[i])){free(x);return 0;}int q[4];req(n,s,N,i,g[i],q);for(int j=0;j<4;j++)if(x[q[j]]++){free(x);return 0;}}free(x);return 1;}
static void print_grid(int s,int N,const int*g){for(int i=0;i<N;i++){if(s<=9)putchar('0'+g[i]);else printf("%s%d",i?" ":"",g[i]);}}
static int parse(int s,int N,char*p,int*g){size_t len=strcspn(p,"\r\n");p[len]=0;if(s<=9&&len==(size_t)N&&strspn(p,".0123456789")==len){for(int i=0;i<N;i++)g[i]=p[i]=='.'?0:p[i]-'0';return 1;}char*e;for(int i=0;i<N;i++){while(*p==' '||*p==','||*p=='\t')p++;if(!*p)return 0;long d=strtol(p,&e,10);if(e==p||d<0||d>s)return 0;g[i]=(int)d;p=e;}while(*p==' '||*p=='\t'||*p==',')p++;return !*p;}
int main(int argc,char**argv){if(argc<5||argc>8){fprintf(stderr,"usage: %s puzzles.tsv box_side K mode [reps] [ell] [tight]\nmodes fast,triad,perm,vector,vector-triad,vector-perm,dlx,container,container-ie,container-fast\n",argv[0]);return 2;}int n=atoi(argv[2]),K=atoi(argv[3]),reps=argc>5?atoi(argv[5]):1,ell=argc>6?atoi(argv[6]):0,tight=argc>7?atoi(argv[7]):0;if(n<1||n>32||K<1||K>10000||reps<1||ell<0)return 2;int s=n*n,N=s*s;char*mode=argv[4];int backend=-1,cont=0,sign=0;if(!strcmp(mode,"fast"))backend=0;else if(!strcmp(mode,"triad"))backend=1;else if(!strcmp(mode,"vector"))backend=3;else if(!strcmp(mode,"vector-triad"))backend=4;else if(!strcmp(mode,"vector-perm"))backend=5;else if(!strcmp(mode,"perm"))backend=2;else if(!strcmp(mode,"container"))cont=1;else if(!strcmp(mode,"container-ie"))cont=sign=1;else if(!strcmp(mode,"container-fast"))cont=1,backend=1;else if(strcmp(mode,"dlx"))return 2;if(backend>=0&&n!=3)return 2;double t=clocksec();if(backend>=0)init9();if(backend>=3)initvec();fprintf(stderr,"init_seconds=%.9f\n",clocksec()-t);FILE*f=fopen(argv[1],"r");if(!f)return 2;char*line=NULL;size_t len=0;int*g=mem(N,sizeof(int)),*out=mem((size_t)K*N,sizeof(int));unsigned char*p9=mem(81,1),*out9=mem(K,81);puts("name,count,seconds,nodes,containers,container_nodes,small,canonical_checks,ie_calls,ell,d,solutions");while(getline(&line,&len,f)>0){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;if(!parse(s,N,p,g))return 2;for(int i=0;i<N;i++)if(g[i]<0||g[i]>s)return 2;Run z={0};t=clocksec();for(int rep=0;rep<reps;rep++){z=(Run){.K=K,.grids=out,.backend=backend,.ell=ell,.sign=sign};if(!cont&&backend>=0){for(int i=0;i<81;i++)p9[i]=g[i];uint64_t st[3];z.count=fast9(p9,NULL,K,backend,out9,st);z.nodes=st[0];z.containers=1;for(int j=0;j<z.count;j++)for(int i=0;i<81;i++)out[81*j+i]=out9[81*j+i];}else{Cover c={0};int v=create(&c,n,g);if(v<0)z.limit=1;else if(v){if(cont)run_cover(&c,&z,tight);else solve_container(&c,&z,NULL);}release(&c);}}double dt=(clocksec()-t)/reps;for(int j=0;j<z.count;j++)assert(valid(n,g,out+j*(size_t)N));for(int j=0;j<z.count;j++)for(int k=0;k<j;k++)assert(memcmp(out+j*(size_t)N,out+k*(size_t)N,N*sizeof(int)));printf("%s,%d,%.9f,%llu,%llu,%llu,%llu,%llu,%llu,%d,%d,",line,z.limit?-1:z.count,dt,(unsigned long long)z.nodes,(unsigned long long)z.containers,(unsigned long long)z.cnodes,(unsigned long long)z.small,(unsigned long long)z.checks,(unsigned long long)z.ie,z.ell,z.d);for(int j=0;j<z.count;j++){if(j)putchar(':');print_grid(s,N,out+j*(size_t)N);}puts("");fflush(stdout);}free(line);free(g);free(out);free(p9);free(out9);fclose(f);return 0;}
