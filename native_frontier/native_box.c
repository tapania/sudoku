/* Native GF(2)/GF(256) box tensor contraction, with optional exact local support closure.
 * No search fallback. A zero field value is inconclusive (unless local inconsistency).
 */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#include <inttypes.h>
#define P 1680
#define W 27
#define R 42
#define A 216
#define T 56
#define CAP 50000000ULL
#define MEMCAP 5000000ULL
typedef uint8_t u8;
typedef uint64_t u64;
static uint16_t part[P][3], idx[512][512], adj[P][A], tri[P][T][2];
static u64 compat[P][W];
static u8 mt[256][256],inv[256];
static int weighted,propagate,triangle_mode,cycle_mode,prime_mode,phase_mode,conjugate_mode,field_mode,fieldp=251,iroot;
static u8 signs[6][P][T],sm[P][P];
static u8 at[256][256],st[256][256];
static inline u8 plus(u8 a,u8 b){return prime_mode?at[a][b]:a^b;}
static inline u8 minus(u8 a,u8 b){return prime_mode?st[a][b]:a^b;}
static int cycle_removed;
static u64 jointwork,jointpeak;static int jointrank,jointdim;
static u64 rng=1;
static u64 rnd(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void *alloc(size_t n){void *p=calloc(n?n:1,1);if(!p){fprintf(stderr,"OOM\n");exit(2);}return p;}
static int pop(unsigned x){return __builtin_popcount(x);}
static int es[6][3]={{0,1,2},{3,4,5},{6,7,8},{0,3,6},{1,4,7},{2,5,8}};
static int hit(int a,int b){return (compat[a][b/64]>>(b%64))&1;}
static void init(void){int n=0;for(int a=0;a<512;a++)if(pop(a)==3)for(int b=0;b<512;b++)if(!(a&b)&&pop(b)==3){part[n][0]=a;part[n][1]=b;part[n][2]=511^a^b;idx[a][b]=n++;}assert(n==P);
 for(int i=0;i<P;i++){int na=0,nt=0;for(int j=0;j<P;j++){int ok=1,dis=1;for(int a=0;a<3;a++){dis&=!(part[i][a]&part[j][a]);for(int b=0;b<3;b++)ok&=pop(part[i][a]&part[j][b])==1;}if(ok){compat[i][j/64]|=1ULL<<(j%64);adj[i][na++]=j;int sg=0;for(int c=0;c<3;c++)for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)sg^=(part[i][a]&part[j][c])>(part[i][b]&part[j][c]);sm[i][j]=sg?fieldp-1:1;}if(dis){tri[i][nt][0]=j;tri[i][nt++][1]=idx[511^part[i][0]^part[j][0]][511^part[i][1]^part[j][1]];}}assert(na==A&&nt==T);}
 for(int a=0;a<256;a++)for(int b=0;b<256;b++){unsigned x=a,y=b,z=0;while(y){if(y&1)z^=x;y>>=1;x=(x<<1)^((x&128)?0x11b:0);}if(prime_mode){z=(a*b)%fieldp;at[a][b]=(a+b)%fieldp;st[a][b]=(a+fieldp-b%fieldp)%fieldp;}else{at[a][b]=st[a][b]=a^b;}mt[a][b]=z;if(z==1&&a<fieldp&&b<fieldp)inv[a]=b;else if(!prime_mode&&z==1)inv[a]=b;}}
/* Each edge has two original partition domains. Enforce generalized arc consistency
 * for the nine binary box constraints and six ternary band/stack constraints. */
static u8 dom[2][9][P];static int dc[2][9],rounds,removed;static u64 supports[2][9][W];
static void drop(int side,int e,int p){if(dom[side][e][p]){dom[side][e][p]=0;supports[side][e][p/64]&=~(1ULL<<(p%64));dc[side][e]--;removed++;}}

/* Exact four-box plaquette consistency: project band/stack triples onto the
 * two sides lying on the cycle, then compute which labels lie on closed walks.
 * Each genuine global solution induces such a walk, so deletion is sound.
 * The third incident labels are existentially quantified (not identified across
 * different cycles). Only unary support masks are changed; box rank is preserved. */
static u64 rel[8][P][W];
static int intersects(const u64*a,const u64*b){for(int w=0;w<W;w++)if(a[w]&b[w])return 1;return 0;}
static void pair_relation(int s,int e,int f,u64 a[P][W]){
 if(e==f){for(int i=0;i<P;i++)if(dom[s][e][i])for(int w=0;w<W;w++)a[i][w]=compat[i][w]&supports[1-s][e][w];return;}
 for(int i=0;i<P;i++)if(dom[s][e][i])memset(a[i],0,sizeof a[i]);
 int v=s?3+e%3:e/3,*ed=es[v],i0=0,i1=0;while(ed[i0]!=e)i0++;while(ed[i1]!=f)i1++;for(int i=0;i<P;i++)if(dom[s][ed[0]][i])for(int j=0;j<T;j++){int q[3]={i,tri[i][j][0],tri[i][j][1]};if(dom[s][ed[1]][q[1]]&&dom[s][ed[2]][q[2]])a[q[i0]][q[i1]/64]|=1ULL<<(q[i1]%64);}}
static int cycle(int a,int b,int c,int d){int e[8]={a,b,b,d,d,c,c,a},s[8]={0,0,1,1,0,0,1,1},start=0;
 for(int i=1;i<8;i++)if(dc[s[i]][e[i]]<dc[s[start]][e[start]])start=i;
 /* Rotate so the smallest domain is first. */
 int ee[8],ss[8];for(int i=0;i<8;i++){ee[i]=e[(i+start)%8];ss[i]=s[(i+start)%8];}
 for(int i=0;i<8;i++)pair_relation(ss[i],ee[i],ee[(i+1)%8],rel[i]);
 u64 ok[8][W]={{0}};
 for(int root=0;root<P;root++)if(dom[ss[0]][ee[0]][root]){u64 f[8][W]={{0}},back[W]={0};f[0][root/64]=1ULL<<(root%64);
  for(int i=0;i<7;i++)for(int w=0;w<W;w++){u64 z=f[i][w];while(z){int t=__builtin_ctzll(z),p=w*64+t;z&=z-1;for(int k=0;k<W;k++)f[i+1][k]|=rel[i][p][k];}}
  for(int w=0;w<W;w++){u64 z=f[7][w];while(z){int t=__builtin_ctzll(z),p=w*64+t;z&=z-1;if(rel[7][p][root/64]>>(root%64)&1)back[w]|=1ULL<<t;}}
  int any=0;for(int w=0;w<W;w++)any|=back[w]!=0;if(!any)continue;
  for(int w=0;w<W;w++)ok[7][w]|=back[w];
  for(int i=6;i>=0;i--){u64 prev[W]={0};for(int w=0;w<W;w++){u64 z=f[i][w];while(z){int t=__builtin_ctzll(z),p=w*64+t;z&=z-1;if(intersects(rel[i][p],back))prev[w]|=1ULL<<t;}ok[i][w]|=prev[w];}memcpy(back,prev,sizeof back);}}
 for(int i=0;i<8;i++){for(int p=0;p<P;p++)if(!(ok[i][p/64]>>(p%64)&1)&&dom[ss[i]][ee[i]][p]){drop(ss[i],ee[i],p);cycle_removed++;}if(!dc[ss[i]][ee[i]])return 0;}return 1;}
static int domains(const char *p){rounds=removed=cycle_removed=0;memset(supports,0,sizeof supports);for(int e=0;e<9;e++){int req[2][3]={{0}};for(int r=0;r<3;r++)for(int c=0;c<3;c++){char d=p[(3*(e/3)+r)*9+3*(e%3)+c];if(d>'0'&&d<='9'){req[0][r]|=1<<(d-'1');req[1][c]|=1<<(d-'1');}}for(int s=0;s<2;s++){dc[s][e]=0;for(int i=0;i<P;i++){int yes=1;for(int r=0;r<3;r++)yes&=(part[i][r]&req[s][r])==req[s][r];dom[s][e][i]=yes;if(yes){dc[s][e]++;supports[s][e][i/64]|=1ULL<<(i%64);}}if(!dc[s][e])return 0;}}
 if(!propagate)return 1;
 int last;do{last=removed;rounds++;
 for(int e=0;e<9;e++)for(int s=0;s<2;s++){for(int i=0;i<P;i++)if(dom[s][e][i]){int yes=0;for(int w=0;w<W;w++)if(compat[i][w]&supports[1-s][e][w]){yes=1;break;}if(!yes)drop(s,e,i);}if(!dc[s][e])return 0;}
 for(int v=0;v<6;v++){int s=v/3,*e=es[v];u8 ok[3][P]={{0}};for(int i=0;i<P;i++)if(dom[s][e[0]][i])for(int j=0;j<T;j++){int b=tri[i][j][0],c=tri[i][j][1];if(dom[s][e[1]][b]&&dom[s][e[2]][c])ok[0][i]=ok[1][b]=ok[2][c]=1;}
 for(int a=0;a<3;a++){for(int i=0;i<P;i++)if(!ok[a][i])drop(s,e[a],i);if(!dc[s][e[a]])return 0;}}
  if(cycle_mode&&last==removed){for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)for(int c=0;c<3;c++)for(int d=c+1;d<3;d++)if(!cycle(a*3+c,a*3+d,b*3+c,b*3+d))return 0;}
 }while(last!=removed);return 1;}
/* Factor the clue/support-restricted box in GF(2); row coefficients and basis
 * are encoded as bitsets, then lifted to the extension field if requested. */
static u8 bv[2][9][P][R];static int ranks[9];
static int factor_box(int e){u64 basis[R][W]={{0}};int piv[P],r=0;memset(piv,-1,sizeof piv);memset(bv[0][e],0,sizeof bv[0][e]);memset(bv[1][e],0,sizeof bv[1][e]);
 for(int i=0;i<P;i++)if(dom[0][e][i]){u64 x[W],coef=0;for(int w=0;w<W;w++)x[w]=compat[i][w]&supports[1][e][w];for(int w=W-1;w>=0;){if(!x[w]){w--;continue;}int h=w*64+63-__builtin_clzll(x[w]);int j=piv[h];if(j<0){assert(r<R);piv[h]=r;memcpy(basis[r],x,sizeof x);coef^=1ULL<<r++;break;}coef^=1ULL<<j;for(int l=0;l<=w;l++)x[l]^=basis[j][l];}for(int j=0;j<r;j++)bv[0][e][i][j]=(coef>>j)&1;}
 for(int i=0;i<P;i++)for(int j=0;j<r;j++)bv[1][e][i][j]=(basis[j][i/64]>>(i%64))&1;
 if(weighted)for(int s=0;s<2;s++)for(int i=0;i<P;i++){/* nonzero independent ideal weights; seeded PRNG in experiments */u8 v=(u8)(1+rnd()%255);for(int j=0;j<r;j++)bv[s][e][i][j]*=v;}
 return r;}

static int factor_signed(int e){u8 *basis=alloc(R*P),*x=alloc(P);int piv[R],r=0;memset(bv[0][e],0,sizeof bv[0][e]);memset(bv[1][e],0,sizeof bv[1][e]);
 for(int i=0;i<P;i++)if(dom[0][e][i]){for(int j=0;j<P;j++)x[j]=dom[1][e][j]?sm[i][j]:0;for(int j=0;j<r;j++){u8 a=x[piv[j]];bv[0][e][i][j]=a;if(a)for(int k=0;k<P;k++)x[k]=minus(x[k],mt[a][basis[j*P+k]]);}int h=0;while(h<P&&!x[h])h++;if(h<P){assert(r<R);u8 a=x[h];piv[r]=h;bv[0][e][i][r]=a;for(int k=0;k<P;k++)basis[r*P+k]=mt[inv[a]][x[k]];r++;}}
 for(int i=0;i<P;i++){for(int j=0;j<r;j++)bv[1][e][i][j]=basis[j*P+i];}free(basis);free(x);return r;}
/* tensors have canonical ascending edge order; data dense row-major */
typedef struct{unsigned mask;int d[9];size_t n;u8 *x;}Tensor;
static Tensor make(unsigned m,const int *d){Tensor t={.mask=m,.n=1};for(int e=0;e<9;e++)if(m>>e&1){t.d[e]=d[e];t.n*=d[e];}t.x=alloc(t.n);return t;}
static Tensor copy(Tensor a){Tensor t=a;t.x=alloc(t.n);memcpy(t.x,a.x,t.n);return t;}
static void kill(Tensor *t){free(t->x);t->x=NULL;}
static size_t stride(Tensor a,int e){size_t s=1;for(int i=e+1;i<9;i++)if(a.mask>>i&1)s*=a.d[i];return s;}
static unsigned vm(int v){return (1u<<es[v][0])|(1u<<es[v][1])|(1u<<es[v][2]);}
static Tensor build(int v,const int *d,u64 *terms){int s=v/3,*e=es[v],a=d[e[0]],b=d[e[1]],c=d[e[2]];Tensor t=make(vm(v),d);u8 *tmp=alloc((size_t)b*c);
 for(int i=0;i<P;i++)if(dom[s][e[0]][i]){memset(tmp,0,(size_t)b*c);u8 *x=bv[s][e[0]][i];int any=0;for(int l=0;l<a;l++)any|=x[l];if(!any)continue;
 for(int j=0;j<T;j++){int y=tri[i][j][0],z=tri[i][j][1];if(!dom[s][e[1]][y]||!dom[s][e[2]][z])continue;(*terms)++;u8 *u=bv[s][e[1]][y],*w=bv[s][e[2]][z];for(int k=0;k<b;k++)if(u[k])for(int l=0;l<c;l++)tmp[k*c+l]=plus(tmp[k*c+l],mt[prime_mode?mt[u[k]][signs[v][i][j]]:u[k]][w[l]]);}
 for(int k=0;k<a;k++)if(x[k])for(int l=0;l<b*c;l++)t.x[k*b*c+l]=plus(t.x[k*b*c+l],mt[x[k]][tmp[l]]);}
 free(tmp);return t;}
static Tensor outer(int v,const int *d,int *q,u8 weight){int *e=es[v],a=d[e[0]],b=d[e[1]],c=d[e[2]];Tensor t=make(vm(v),d);for(int i=0;i<a;i++)for(int j=0;j<b;j++)for(int k=0;k<c;k++)t.x[(i*b+j)*c+k]=mt[weight][mt[mt[bv[0][e[0]][q[0]][i]][bv[0][e[1]][q[1]][j]]][bv[0][e[2]][q[2]][k]]];return t;}
/* Local transport: flatten one tensor along an edge; A=U B over the field,
 * replace A with B and contract U into the opposite tensor. */
static int compress(Tensor *a,Tensor *b,int e){int d=a->d[e];if(d<2)return d;size_t m=a->n/d,sa=stride(*a,e),sb=stride(*b,e),mb=b->n/d;
 u8 *bs=alloc(d*m),*u=alloc((size_t)d*d),*x=alloc(m);size_t piv[R];int r=0;assert(d<=R);
 for(int i=0;i<d;i++){for(size_t k=0;k<m;k++)x[k]=a->x[(k/sa*d+i)*sa+k%sa];for(int j=0;j<r;j++){u8 z=x[piv[j]];u[i*d+j]=z;if(z){u8 *tab=mt[z],*y=bs+j*m;for(size_t k=0;k<m;k++)x[k]=minus(x[k],tab[y[k]]);}}
 size_t h=0;while(h<m&&!x[h])h++;if(h<m){u8 z=x[h],*tab=mt[inv[z]];u[i*d+r]=z;piv[r]=h;for(size_t k=0;k<m;k++)bs[r*m+k]=tab[x[k]];r++;}}
 free(x);if(r==d||r==0){free(bs);free(u);return r;}
 int ad[9],bd[9];memcpy(ad,a->d,sizeof ad);memcpy(bd,b->d,sizeof bd);ad[e]=bd[e]=r;Tensor aa=make(a->mask,ad),bb=make(b->mask,bd);
 for(int j=0;j<r;j++)for(size_t k=0;k<m;k++)aa.x[(k/sa*r+j)*sa+k%sa]=bs[j*m+k];
 for(int i=0;i<d;i++)for(int j=0;j<r;j++)if(u[i*d+j]){u8 *tab=mt[u[i*d+j]];for(size_t k=0;k<mb;k++)bb.x[(k/sb*r+j)*sb+k%sb]=plus(bb.x[(k/sb*r+j)*sb+k%sb],tab[b->x[(k/sb*d+i)*sb+k%sb]]);}
 free(bs);free(u);kill(a);kill(b);*a=aa;*b=bb;return r;}
static u64 size(unsigned m,int *d){u64 x=1;for(int i=0;i<9;i++)if(m>>i&1)x*=d[i];return x;}
static u64 bestcost,bestpeak;static int order[6],cur[6];
static void plan(int *d,unsigned todo,unsigned live,u64 cost,u64 peak,int n){if(cost>bestcost)return;if(!todo){if(cost<bestcost||(cost==bestcost&&peak<bestpeak)){bestcost=cost;bestpeak=peak;memcpy(order,cur,sizeof order);}return;}for(int i=0;i<6;i++)if(todo>>i&1){unsigned m=vm(i),l=live^m;u64 p=size(l,d);cur[n]=i;plan(d,todo^(1u<<i),l,cost+size(live|m,d),p>peak?p:peak,n+1);}}
/* Build index tables for arbitrary binary contraction: shared edges are summed.
 * All three index groups are disjoint, hence offsets add. */
static size_t *offset(Tensor a,unsigned m,const int *d){size_t n=size(m,(int*)d),*out=alloc(n*sizeof *out);for(size_t i=0;i<n;i++){size_t z=i;for(int e=8;e>=0;e--)if(m>>e&1){if(a.mask>>e&1)out[i]+=(z%d[e])*stride(a,e);z/=d[e];}}return out;}
static Tensor contract(Tensor a,Tensor b,int *d){unsigned common=a.mask&b.mask,fm=a.mask^b.mask,al=a.mask&fm,bl=b.mask&fm;Tensor t=make(fm,d);size_t na=size(al,d),nb=size(bl,d),nc=size(common,d);size_t *ax=offset(a,al,d),*bx=offset(b,bl,d),*ak=offset(a,common,d),*bk=offset(b,common,d),*cx=offset(t,al,d),*cy=offset(t,bl,d);
 /* Pack B's contraction indices once. Dot products share the same B rows. */
 u8 *bp=alloc(nb*nc);for(size_t j=0;j<nb;j++)for(size_t k=0;k<nc;k++)bp[j*nc+k]=b.x[bx[j]+bk[k]];
 if(!weighted&&!prime_mode){size_t words=(nc+63)/64;u64 *ap=alloc(words*sizeof *ap),*bb=alloc(nb*words*sizeof *bb);for(size_t j=0;j<nb;j++)for(size_t k=0;k<nc;k++)if(bp[j*nc+k])bb[j*words+k/64]|=1ULL<<(k%64);for(size_t i=0;i<na;i++){memset(ap,0,words*sizeof *ap);for(size_t k=0;k<nc;k++)if(a.x[ax[i]+ak[k]])ap[k/64]|=1ULL<<(k%64);for(size_t j=0;j<nb;j++){u64 z=0;for(size_t k=0;k<words;k++)z^=ap[k]&bb[j*words+k];t.x[cx[i]+cy[j]]=__builtin_parityll(z);}}free(ap);free(bb);}
 else{u8 *ap=alloc(nc);for(size_t i=0;i<na;i++){for(size_t k=0;k<nc;k++)ap[k]=a.x[ax[i]+ak[k]];for(size_t j=0;j<nb;j++){u8 z=0;for(size_t k=0;k<nc;k++)z=plus(z,mt[ap[k]][bp[j*nc+k]]);t.x[cx[i]+cy[j]]=z;}}free(ap);}
 free(bp);free(ax);free(bx);free(ak);free(bk);free(cx);free(cy);return t;}

/* Fusing a perfect matching of K3,3 leaves a triangle with two original
 * bonds per super-edge. Treat each fused tensor as a matrix. */
static u8 *matrix(Tensor t,unsigned a,unsigned b,int *d){size_t m=size(a,d),n=size(b,d);u8 *x=alloc(m*n);size_t *i=offset(t,a,d),*j=offset(t,b,d);for(size_t r=0;r<m;r++)for(size_t c=0;c<n;c++)x[r*n+c]=t.x[i[r]+j[c]];free(i);free(j);return x;}
/* GF2 rank decomposition on packed rows. Store U by row and B packed,
 * then compute (U^T Bmatrix) and (V Cmatrix) via XOR accumulation. */
static int tri_value(u8 *a,u8 *b,u8 *c,size_t m,size_t n,size_t k,int *rank){size_t nw=(n+63)/64,cap=m<n?m:n;u64 *v=alloc(cap*nw*sizeof *v),*x=alloc(nw*sizeof *x);u8 *u=alloc(m*cap);int *p=alloc(n*sizeof *p);for(size_t j=0;j<n;j++)p[j]=-1;size_t r=0;
 for(size_t i=0;i<m;i++){memset(x,0,nw*sizeof *x);for(size_t j=0;j<n;j++)if(a[i*n+j])x[j/64]|=1ULL<<(j%64);for(int w=(int)nw-1;w>=0;){if(!x[w]){w--;continue;}size_t h=(size_t)w*64+63-__builtin_clzll(x[w]);int q=p[h];if(q<0){p[h]=(int)r;memcpy(v+r*nw,x,nw*sizeof *x);u[i*cap+r++]=1;break;}u[i*cap+q]^=1;for(int z=0;z<=w;z++)x[z]^=v[q*nw+z];}}
 u8 *l=alloc(r*k),*h=alloc(r*k);for(size_t i=0;i<m;i++)for(size_t j=0;j<r;j++)if(u[i*cap+j])for(size_t t=0;t<k;t++)l[j*k+t]^=b[i*k+t];for(size_t i=0;i<r;i++)for(size_t j=0;j<n;j++)if(v[i*nw+j/64]>>(j%64)&1)for(size_t t=0;t<k;t++)h[i*k+t]^=c[j*k+t];u8 z=0;for(size_t i=0;i<r*k;i++)z^=l[i]&h[i];*rank=(int)r;free(v);free(x);free(u);free(p);free(l);free(h);return z;}
static int triangle(Tensor *ts,int *d,Tensor *out,u64 *cost,u64 *peak){
 int perms[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}},best=-1;u64 score=UINT64_MAX;unsigned masks[3];
 for(int p=0;p<6;p++){unsigned f[3];u64 v=0,pk=0;for(int i=0;i<3;i++){unsigned a=vm(i),b=vm(3+perms[p][i]);f[i]=a^b;v+=size(a|b,d);u64 s=size(f[i],d);if(s>pk)pk=s;}u64 m=size(f[0]&f[1],d),n=size(f[0]&f[2],d),k=size(f[1]&f[2],d);v+=m*n*k;if(v<score&&pk<=MEMCAP&&v<=CAP){best=p;score=v;memcpy(masks,f,sizeof masks);}}
 if(best<0)return 0;
 Tensor f[3];u64 buildwork=0,pk=0;for(int i=0;i<3;i++){f[i]=contract(ts[i],ts[3+perms[best][i]],d);buildwork+=size(vm(i)|vm(3+perms[best][i]),d);if(f[i].n>pk)pk=f[i].n;assert(f[i].mask==masks[i]);}
 /* Factor the matrix with the smallest dimensions first. Permuting nodes
  * only permutes the factors and transposes as needed. */
 int a=0;if(f[1].n<f[a].n)a=1;if(f[2].n<f[a].n)a=2;int b=(a+1)%3,c=(a+2)%3;unsigned ab=f[a].mask&f[b].mask,ac=f[a].mask&f[c].mask,bc=f[b].mask&f[c].mask;size_t m=size(ab,d),n=size(ac,d),k=size(bc,d);u8 *ma=matrix(f[a],ab,ac,d),*mb=matrix(f[b],ab,bc,d),*mc=matrix(f[c],ac,bc,d);int r=0;int z=tri_value(ma,mb,mc,m,n,k,&r);free(ma);free(mb);free(mc);for(int i=0;i<3;i++)kill(&f[i]);*out=make(0,d);out->x[0]=z;*cost=score;*peak=pk;jointwork=buildwork+(u64)r*(m+n)*k;jointpeak=pk;jointrank=r;jointdim=(int)(m<n?m:n);return 1;
}
static int net(Tensor *orig,int exclude,Tensor *out,u64 *cost,u64 *peak,int *gchanges){Tensor ts[6]={{0}};int d[9];memcpy(d,ranks,sizeof d);for(int i=0;i<6;i++)if(i!=exclude)ts[i]=copy(orig[i]);int change;
 do{change=0;for(int i=0;i<6;i++)if(i!=exclude)for(int j=0;j<3;j++){int e=es[i][j],k=i<3?3+e%3:e/3;if(k==exclude||d[e]<2)continue;int r=compress(&ts[i],&ts[k],e);if(!r){*out=make(exclude<0?0:vm(exclude),ranks);*cost=*peak=0;goto done;}if(r<d[e]){d[e]=r;change=1;(*gchanges)++;}}}while(change);
 if(triangle_mode&&exclude<0&&!weighted&&!prime_mode&&triangle(ts,d,out,cost,peak))goto done;
 bestcost=bestpeak=UINT64_MAX;unsigned todo=63;if(exclude>=0)todo^=1u<<exclude;plan(d,todo,0,0,0,0);*cost=bestcost;*peak=bestpeak;if(bestcost>CAP||bestpeak>MEMCAP){for(int i=0;i<6;i++)kill(&ts[i]);return 0;}
 Tensor a=make(0,d);a.x[0]=1;for(int i=0;i<(exclude<0?6:5);i++){Tensor b=contract(a,ts[order[i]],d);kill(&a);a=b;}*out=a;
 done:for(int i=0;i<6;i++)kill(&ts[i]);return 1;}
static int validate(const char *p,char *g){for(int i=0;i<81;i++)if(p[i]>'0'&&p[i]<='9'&&p[i]!=g[i])return 0;for(int i=0;i<9;i++){int r=0,c=0,b=0;for(int j=0;j<9;j++){r|=1<<(g[9*i+j]-'1');c|=1<<(g[9*j+i]-'1');b|=1<<(g[(3*(i/3)+j/3)*9+3*(i%3)+j%3]-'1');}if(r!=511||c!=511||b!=511)return 0;}return 1;}
static int solve(const char*p,char*g,u64*cost,u64*peak,u64*terms,int*changes){if(!domains(p))return -2;for(int e=0;e<9;e++)if(!(ranks[e]=prime_mode?factor_signed(e):factor_box(e)))return -2;if(prime_mode)for(int v=0;v<6;v++)for(int i=0;i<P;i++)for(int j=0;j<T;j++){u64 x=rnd();if(phase_mode){int q=x&3;u8 a[4]={1,(u8)(conjugate_mode?fieldp-iroot:iroot),(u8)(fieldp-1),(u8)(conjugate_mode?iroot:fieldp-iroot)};signs[v][i][j]=a[q];}else if(field_mode)signs[v][i][j]=1+x%(fieldp-1);else signs[v][i][j]=(x&1)?1:fieldp-1;}Tensor ts[6];for(int i=0;i<6;i++)ts[i]=build(i,ranks,terms);Tensor root;int val=-1;if(!net(ts,-1,&root,cost,peak,changes))goto done;val=root.x[0];kill(&root);if(!val)goto done;
 int sel[3][3],col[3][3];for(int i=0;i<3;i++){Tensor env;u64 co,pk;if(!net(ts,i,&env,&co,&pk,changes)){val=-1;goto done;}int *e=es[i],a=ranks[e[0]],b=ranks[e[1]],c=ranks[e[2]],found=0;u8 selected_weight=1;u8 *tmp=alloc((size_t)b*c),*tmp2=alloc(c);
 for(int x=0;x<P&&!found;x++)if(dom[0][e[0]][x]){memset(tmp,0,(size_t)b*c);for(int j=0;j<a;j++)if(bv[0][e[0]][x][j])for(int k=0;k<b*c;k++)tmp[k]=plus(tmp[k],mt[bv[0][e[0]][x][j]][env.x[j*b*c+k]]);
 for(int j=0;j<T;j++){int y=tri[x][j][0],z=tri[x][j][1];if(!dom[0][e[1]][y]||!dom[0][e[2]][z])continue;memset(tmp2,0,c);for(int k=0;k<b;k++)if(bv[0][e[1]][y][k])for(int l=0;l<c;l++)tmp2[l]=plus(tmp2[l],mt[bv[0][e[1]][y][k]][tmp[k*c+l]]);u8 sum=0;for(int k=0;k<c;k++)sum=plus(sum,mt[tmp2[k]][bv[0][e[2]][z][k]]);if(sum){sel[i][0]=x;sel[i][1]=y;sel[i][2]=z;selected_weight=prime_mode?signs[i][x][j]:1;found=1;break;}}}
 free(tmp);free(tmp2);kill(&env);if(!found){fprintf(stderr,"witness failure\n");exit(3);}kill(&ts[i]);ts[i]=outer(i,ranks,sel[i],selected_weight);}
 for(int j=0;j<3;j++){int found=0,*e=es[j+3];for(int x=0;x<P&&!found;x++)if(dom[1][e[0]][x]&&hit(sel[0][j],x))for(int t=0;t<T;t++){int y=tri[x][t][0],z=tri[x][t][1];if(dom[1][e[1]][y]&&dom[1][e[2]][z]&&hit(sel[1][j],y)&&hit(sel[2][j],z)){col[j][0]=x;col[j][1]=y;col[j][2]=z;found=1;break;}}assert(found);}
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int r=0;r<3;r++)for(int c=0;c<3;c++){unsigned x=part[sel[i][j]][r]&part[col[j][i]][c];assert(pop(x)==1);g[(3*i+r)*9+3*j+c]='1'+__builtin_ctz(x);}
 g[81]=0;assert(validate(p,g));
 done:for(int i=0;i<6;i++)kill(&ts[i]);return val;}

static void selftest(void){char p[82];memset(p,'.',81);p[81]=0;propagate=0;assert(domains(p));int r=prime_mode?factor_signed(0):factor_box(0);assert(r==42);for(int i=0;i<P;i++)for(int j=0;j<P;j++){u8 v=0;for(int a=0;a<r;a++)v=plus(v,mt[bv[0][0][i][a]][bv[1][0][j][a]]);assert(v==(prime_mode?sm[i][j]:hit(i,j)));}printf("blank box exact factor check: rank=%d, %d entries\n",r,P*P);
 if(!prime_mode&&!weighted){for(int t=0;t<1000;t++){size_t m=1+rnd()%15,n=1+rnd()%15,k=1+rnd()%15;u8 *a=alloc(m*n),*b=alloc(m*k),*c=alloc(n*k);for(size_t i=0;i<m*n;i++)a[i]=rnd()&1;for(size_t i=0;i<m*k;i++)b[i]=rnd()&1;for(size_t i=0;i<n*k;i++)c[i]=rnd()&1;u8 v=0;for(size_t i=0;i<m;i++)for(size_t j=0;j<n;j++)for(size_t l=0;l<k;l++)v^=a[i*n+j]&b[i*k+l]&c[j*k+l];int q;assert(v==tri_value(a,b,c,m,n,k,&q));free(a);free(b);free(c);}}puts("selftest passed");}
int main(int argc,char **argv){if(argc<3||argc>4)return 2;phase_mode=strstr(argv[2],"phase")!=NULL;conjugate_mode=strstr(argv[2],"conj")!=NULL;field_mode=strstr(argv[2],"field")!=NULL;prime_mode=strstr(argv[2],"signed")!=NULL||phase_mode||field_mode;fieldp=phase_mode?241:251;if(phase_mode){for(int i=1;i<fieldp;i++)if(i*i%fieldp==fieldp-1){iroot=i;break;}assert(iroot);}weighted=strstr(argv[2],"weighted")!=NULL;propagate=strstr(argv[2],"gac")!=NULL;triangle_mode=strstr(argv[2],"triangle")!=NULL;cycle_mode=strstr(argv[2],"cycle")!=NULL;double t=now();init();fprintf(stderr,"precompute %.6f s\n",now()-t);if(!strcmp(argv[1],"--selftest")){selftest();return 0;}FILE*f=fopen(argv[1],"r");if(!f)return 2;puts("name,value,seconds,rounds,removed,cycle_removed,ranksum,cost,peak,localterms,compressions,jointwork,jointpeak,jointrank,jointdim,solution");char line[512];while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;char g[82]={0};u64 cost=0,peak=0,terms=0;int changes=0;memset(ranks,0,sizeof ranks);rng=argc==4?strtoull(argv[3],NULL,10):737;if(!rng)rng=1;jointwork=jointpeak=0;jointrank=jointdim=0;double s=now();int v=solve(p,g,&cost,&peak,&terms,&changes);int sum=0;for(int i=0;i<9;i++)sum+=ranks[i];printf("%s,%d,%.9f,%d,%d,%d,%d,%"PRIu64",%"PRIu64",%"PRIu64",%d,%"PRIu64",%"PRIu64",%d,%d,%s\n",line,v,now()-s,rounds,removed,cycle_removed,sum,cost,peak,terms,changes,jointwork,jointpeak,jointrank,jointdim,g);fflush(stdout);}fclose(f);return 0;}
