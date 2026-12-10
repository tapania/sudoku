/* Exact cover compilation: hash-consed OR/AND circuit, all supports in one pass. */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#define C 324
#define R 729
#define CW 6
#define RW 12
#define CAP (1u<<20)
#define ECAP (1u<<22)
typedef struct {uint64_t w[CW];} Cols;
typedef struct {uint64_t w[RW];} Rows;
typedef struct {uint32_t child; int row;} Edge;
typedef struct {uint32_t start,n; unsigned char product,count;} Node;
typedef struct {Cols u; uint32_t id,epoch;} Memo;
static Node nodes[CAP]; static Edge edges[ECAP]; static Memo memo[CAP];
static Rows inc[C],conf[R],initial;static Cols req[R];static int rc[R][4];
static uint32_t nn,ne,epoch,memoused;static int split,memoize,limited,random_order;static int order[C];
static unsigned long long calls,hits,components,scans;
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void cs(Cols *a,int i){a->w[i/64]|=1ull<<(i%64);}static int ct(Cols a,int i){return (a.w[i/64]>>(i%64))&1;}
static void rs(Rows *a,int i){a->w[i/64]|=1ull<<(i%64);}static int rt(Rows a,int i){return (a.w[i/64]>>(i%64))&1;}
static Cols sub(Cols a,Cols b){for(int i=0;i<CW;i++)a.w[i]&=~b.w[i];return a;}
static Rows rsub(Rows a,Rows b){for(int i=0;i<RW;i++)a.w[i]&=~b.w[i];return a;}
static Rows band(Rows a,Rows b){for(int i=0;i<RW;i++)a.w[i]&=b.w[i];return a;}
static void bor(Rows *a,Rows b){for(int i=0;i<RW;i++)a->w[i]|=b.w[i];}
static int pop(Rows a){int n=0;for(int i=0;i<RW;i++)n+=__builtin_popcountll(a.w[i]);return n;}
static int empty(Cols a){for(int i=0;i<CW;i++)if(a.w[i])return 0;return 1;}
static uint64_t mix(uint64_t a){a^=a>>30;a*=0xbf58476d1ce4e5b9ull;a^=a>>27;a*=0x94d049bb133111ebull;return a^(a>>31);}
static unsigned hash(Cols a){uint64_t h=0x9e3779b97f4a7c15ull;for(int i=0;i<CW;i++)h=mix(h^a.w[i]);return h&(CAP-1);}
static int root(int *p,int a){while(a!=p[a]){p[a]=p[p[a]];a=p[a];}return a;}
static void link(int *p,int a,int b){a=root(p,a);b=root(p,b);if(a!=b)p[b]=a;}
static int satadd(int a,int b){return a+b>1?2:a+b;}static int satmul(int a,int b){return a*b>1?2:a*b;}
static uint32_t make_node(Edge *es,int n,int prod){if(!n)return prod?1:0;if(nn==CAP||ne+(unsigned)n>ECAP){limited=1;return 0;}uint32_t id=nn++;int v=prod?1:0;for(int i=0;i<n;i++)v=prod?satmul(v,nodes[es[i].child].count):satadd(v,nodes[es[i].child].count);nodes[id]=(Node){ne,(uint32_t)n,prod,v};memcpy(edges+ne,es,n*sizeof *es);ne+=n;return id;}
/* Active rows are exactly those with all four requirements still uncovered,
   relative to the fixed clue-filtered initial row list. Thus u alone is a key. */
static uint32_t compile(Cols u,Rows active){
    calls++;if(limited)return 0;if(empty(u))return 1;
    unsigned h=hash(u);if(memoize){unsigned tries=0;while(memo[h].epoch==epoch&&memcmp(&memo[h].u,&u,sizeof u)){h=(h+1)&(CAP-1);if(++tries==CAP){limited=1;return 0;}}if(memo[h].epoch==epoch){hits++;return memo[h].id;}}
    int best=-1,nmin=10;Rows choices={{0}};uint32_t out=0;
    if(random_order){for(int j=0;j<C;j++){int c=order[j];if(!ct(u,c))continue;Rows a=band(active,inc[c]);int n=pop(a);scans++;if(n<nmin){nmin=n;best=c;choices=a;if(!n)goto done;if(n==1)goto chosen;}}}else for(int w=0;w<CW;w++){uint64_t z=u.w[w];while(z){int c=64*w+__builtin_ctzll(z);z&=z-1;Rows a=band(active,inc[c]);int n=pop(a);scans++;if(n<nmin){nmin=n;best=c;choices=a;if(!n)goto done;if(n==1)goto chosen;}}}
chosen:
    assert(best>=0);
    if(split&&nmin>1){
        int p[C];for(int c=0;c<C;c++)p[c]=c;
        for(int w=0;w<RW;w++){uint64_t z=active.w[w];while(z){int r=64*w+__builtin_ctzll(z);z&=z-1;for(int k=1;k<4;k++)link(p,rc[r][0],rc[r][k]);}}
        Cols part[C]={0};Rows rr[C]={0};int roots[C],np=0;
        for(int c=0;c<C;c++)if(ct(u,c)){int r=root(p,c);if(empty(part[r]))roots[np++]=r;cs(&part[r],c);}
        if(np>1){components++;for(int w=0;w<RW;w++){uint64_t z=active.w[w];while(z){int r=64*w+__builtin_ctzll(z);z&=z-1;rs(&rr[root(p,rc[r][0])],r);}}Edge es[C];for(int i=0;i<np;i++){int r=roots[i];uint32_t child=compile(part[r],rr[r]);if(!child)goto done;es[i]=(Edge){child,-1};}out=make_node(es,np,1);goto done;}
    }
    {Edge es[9];int n=0;for(int w=0;w<RW;w++){uint64_t z=choices.w[w];while(z){int r=64*w+__builtin_ctzll(z);z&=z-1;uint32_t child=compile(sub(u,req[r]),rsub(active,conf[r]));if(child)es[n++]=(Edge){child,r};}}out=make_node(es,n,0);}
done:if(memoize&&!limited){if(memoused==CAP){limited=1;return 0;}/* descendants may occupy this hash slot; probe again */h=hash(u);while(memo[h].epoch==epoch&&memcmp(&memo[h].u,&u,sizeof u))h=(h+1)&(CAP-1);if(memoused==CAP){limited=1;return 0;}if(memo[h].epoch!=epoch)memoused++;memo[h]=(Memo){u,out,epoch};}return out;
}
static void setup(const char *p){memset(&initial,0,sizeof initial);memset(inc,0,sizeof inc);memset(conf,0,sizeof conf);memset(req,0,sizeof req);
    for(int c=0;c<81;c++)for(int d=0;d<9;d++){int r=c*9+d;rc[r][0]=c;rc[r][1]=81+9*(c/9)+d;rc[r][2]=162+9*(c%9)+d;rc[r][3]=243+9*(3*(c/27)+(c%9)/3)+d;for(int k=0;k<4;k++)cs(&req[r],rc[r][k]);if(p[c]=='.'||p[c]=='0'||p[c]=='1'+d){rs(&initial,r);for(int k=0;k<4;k++)rs(&inc[rc[r][k]],r);}}
    for(int r=0;r<R;r++)for(int k=0;k<4;k++)bor(&conf[r],inc[rc[r][k]]);
}
static int valid(const char*p,const char*g){int used[C]={0};for(int c=0;c<81;c++){int d=g[c]-'1';if(d<0||d>=9||(p[c]!='.'&&p[c]!='0'&&g[c]!=p[c]))return 0;int r=c*9+d;for(int k=0;k<4;k++)if(used[rc[r][k]]++)return 0;}return 1;}
static void witness(uint32_t id,char*g){if(id<=1)return;Node n=nodes[id];for(unsigned j=0;j<(n.product?n.n:1);j++){Edge e=edges[n.start+j];if(e.row>=0)g[e.row/9]='1'+e.row%9;witness(e.child,g);}}
static unsigned char live[CAP];
static Rows support(uint32_t id){Rows s={{0}};memset(live,0,nn);live[id]=1;for(uint32_t i=nn;i-->2;)if(live[i]){Node n=nodes[i];for(unsigned j=0;j<n.n;j++){Edge e=edges[n.start+j];live[e.child]=1;if(e.row>=0)rs(&s,e.row);}}return s;}
/* Exact pair supports without one query per pair.  For each live node,
   in = labels in a submodel, out = labels in any compatible context.
   At an AND, children have disjoint requirements, hence disjoint row labels. */
static unsigned long long pairs(uint32_t id){
    Rows *inside=calloc(nn,sizeof *inside),*outside=calloc(nn,sizeof *outside);assert(inside&&outside);Rows pair[R]={0};
    for(uint32_t i=2;i<nn;i++)if(live[i]){Node n=nodes[i];for(unsigned j=0;j<n.n;j++){Edge e=edges[n.start+j];bor(&inside[i],inside[e.child]);if(e.row>=0)rs(&inside[i],e.row);}}
    assert(live[id]);
    for(uint32_t i=nn;i-->2;)if(live[i]){Node n=nodes[i];for(unsigned j=0;j<n.n;j++){Edge e=edges[n.start+j];bor(&outside[e.child],outside[i]);if(n.product){bor(&outside[e.child],rsub(inside[i],inside[e.child]));}else{bor(&pair[e.row],outside[i]);bor(&pair[e.row],inside[e.child]);rs(&outside[e.child],e.row);}}}
    unsigned long long count=0;for(int a=0;a<R;a++){assert(!rt(pair[a],a));count+=pop(pair[a]);/* symmetric by construction */for(int w=0;w<RW;w++){uint64_t z=pair[a].w[w];while(z){int b=64*w+__builtin_ctzll(z);z&=z-1;assert(rt(pair[b],a));}}}
    free(inside);free(outside);return count/2;
}
/* GF(2^16), irreducible polynomial x^16+x^12+x^3+x+1. */
static uint16_t mul(uint16_t a,uint16_t b){uint16_t out=0;while(b){if(b&1)out^=a;int h=a>>15;a<<=1;if(h)a^=0x100b;b>>=1;}return out;}
static uint16_t val[CAP],adj[CAP],weights[R],grad[R];
static uint64_t rng=0x71820b5c97694d89ull;static uint16_t rand16(void){rng+=0x9e3779b97f4a7c15ull;return (uint16_t)mix(rng);}
static uint16_t fingerprint(uint32_t id,Rows *seen,int random){for(int r=0;r<R;r++)weights[r]=random?rand16():1;val[0]=0;val[1]=1;memset(adj,0,nn*sizeof *adj);memset(grad,0,sizeof grad);
    for(uint32_t i=2;i<nn;i++){Node n=nodes[i];uint16_t v=n.product?1:0;for(unsigned j=0;j<n.n;j++){Edge e=edges[n.start+j];if(n.product)v=mul(v,val[e.child]);else v^=mul(weights[e.row],val[e.child]);}val[i]=v;}
    adj[id]=1;for(uint32_t i=nn;i-->2;)if(adj[i]){Node n=nodes[i];if(n.product){uint16_t pre[C+1],suf=1;pre[0]=1;for(unsigned j=0;j<n.n;j++)pre[j+1]=mul(pre[j],val[edges[n.start+j].child]);for(unsigned j=n.n;j-->0;){uint32_t c=edges[n.start+j].child;adj[c]^=mul(adj[i],mul(pre[j],suf));suf=mul(suf,val[c]);}}else for(unsigned j=0;j<n.n;j++){Edge e=edges[n.start+j];grad[e.row]^=mul(adj[i],val[e.child]);adj[e.child]^=mul(adj[i],weights[e.row]);}}
    for(int r=0;r<R;r++)if(grad[r])rs(seen,r);
    return val[id];}
int main(int argc,char**argv){if(argc!=3)return 2;split=!strcmp(argv[2],"and");memoize=strcmp(argv[2],"tree")!=0;random_order=!strcmp(argv[2],"random");if(!split&&memoize&&!random_order&&strcmp(argv[2],"or"))return 2;FILE*f=fopen(argv[1],"r");if(!f)return 2;char line[512];puts("name,status,compile_ms,eval_ms,calls,hits,splits,scans,nodes,edges,count_cap2,support,parity_support,random_support,fingerprints,pair_support,solution");
    while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;char g[82]={0};double start=now();setup(p);for(int j=0;j<C;j++)order[j]=j;if(random_order)for(int j=C-1;j>0;j--){int k=rand16()%(j+1),t=order[j];order[j]=order[k];order[k]=t;}if(++epoch==0){memset(memo,0,sizeof memo);epoch=1;}nn=2;ne=0;memoused=0;nodes[0]=(Node){0,0,0,0};nodes[1]=(Node){0,0,0,1};calls=hits=components=scans=0;limited=0;Cols all={{0}};for(int c=0;c<C;c++)cs(&all,c);uint32_t id=compile(all,initial);double tm=now();Rows s={{0}},par={{0}},rand={{0}};int fp=0;unsigned long long pairn=0;if(!limited){s=support(id);pairn=pairs(id);uint16_t pv=fingerprint(id,&par,0);assert(pv<=1);if(nodes[id].count<2)assert(pv==nodes[id].count);for(int k=0;k<2;k++)fp+=fingerprint(id,&rand,1)!=0;for(int i=0;i<R;i++){assert(!rt(rand,i)||rt(s,i));assert(!rt(par,i)||rt(s,i));}if(nodes[id].count){witness(id,g);assert(valid(p,g));}if(nodes[id].count==1)assert(pop(s)==81&&pop(par)==81&&pairn==3240);}
        printf("%s,%s,%.6f,%.6f,%llu,%llu,%llu,%llu,%u,%u,%d,%d,%d,%d,%d,%llu,%s\n",line,limited?"LIMIT":id?"SOLVED":"UNSAT",1000*(tm-start),1000*(now()-tm),calls,hits,components,scans,nn-2,ne,limited?-1:nodes[id].count,pop(s),pop(par),pop(rand),fp,pairn,g);fflush(stdout);
    }fclose(f);return 0;}
