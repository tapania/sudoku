/* Exact complement-join DP over balanced partial Sudoku covers. */
#define main prior_main
#include "fusion_solver.c"
#undef main
#include <math.h>
#include <limits.h>
#ifndef CAP
#define CAP (1u<<22)
#endif
typedef struct {Mask u; unsigned short ix[9]; unsigned char count,height;uint32_t l,r;} Node;
typedef struct {Node *a;size_t n,cap;uint32_t root;} Map;
static unsigned long long transitions,merged,peak,rank_reject;
static int rank_filter;
static void drop(Map*m){free(m->a);memset(m,0,sizeof *m);}
static int initmap(Map*m,size_t cap){m->cap=cap;m->a=malloc(cap*sizeof(Node));if(!m->a){drop(m);return 0;}return 1;}
static int grow(Map*m){if(m->cap>=CAP)return 0;Node*a=realloc(m->a,m->cap*2*sizeof(Node));if(!a)return 0;m->a=a;m->cap*=2;return 1;}
static int ht(Map*m,uint32_t i){return i?m->a[i-1].height:0;}
static void refresh(Map*m,uint32_t i){Node*p=&m->a[i-1];int l=ht(m,p->l),r=ht(m,p->r);p->height=(unsigned char)(1+(l>r?l:r));}
static uint32_t rotl(Map*m,uint32_t i){uint32_t j=m->a[i-1].r;m->a[i-1].r=m->a[j-1].l;m->a[j-1].l=i;refresh(m,i);refresh(m,j);return j;}
static uint32_t rotr(Map*m,uint32_t i){uint32_t j=m->a[i-1].l;m->a[i-1].l=m->a[j-1].r;m->a[j-1].r=i;refresh(m,i);refresh(m,j);return j;}
static uint32_t ins(Map*m,uint32_t i,uint32_t j){if(!i)return j;Node*p=&m->a[i-1];if(m->a[j-1].u<p->u)p->l=ins(m,p->l,j);else p->r=ins(m,p->r,j);refresh(m,i);int b=ht(m,p->l)-ht(m,p->r);if(b>1){Node*q=&m->a[p->l-1];if(ht(m,q->r)>ht(m,q->l))p->l=rotl(m,p->l);return rotr(m,i);}if(b< -1){Node*q=&m->a[p->r-1];if(ht(m,q->l)>ht(m,q->r))p->r=rotr(m,p->r);return rotl(m,i);}return i;}
static uint32_t find(Map*m,Mask u){uint32_t i=m->root;while(i){Node*p=&m->a[i-1];if(p->u==u)return i;i=u<p->u?p->l:p->r;}return 0;}
static int add(Map*m,Node z){uint32_t i=find(m,z.u);if(i){m->a[i-1].count=2;merged++;return 1;}if(m->n==m->cap&&!grow(m))return 0;z.l=z.r=0;z.height=1;m->a[m->n++]=z;m->root=ins(m,m->root,(uint32_t)m->n);if(m->n>peak)peak=m->n;return 1;}
static int half(State*s,int subset,Mask*unions,Map*out){int order[9],n=0;for(int i=0;i<9;i++)if(subset>>i&1)order[n++]=i;for(int i=1;i<n;i++){int j=i,v=order[i];while(j&&s->n[order[j-1]]>s->n[v]){order[j]=order[j-1];j--;}order[j]=v;}
    Map a={0};if(!initmap(&a,16))return 0;Node seed={0};seed.count=1;assert(add(&a,seed));int done=0;
    for(int k=0;k<n;k++){int i=order[k];done|=1<<i;Mask other=0;for(int j=0;j<9;j++)if(!(done>>j&1))other|=unions[j];Mask must=ALL^other;Mask basis[81]={0},target=ALL;if(rank_filter){for(int j=0;j<9;j++)if(!(done>>j&1)){Mask base=s->t[j][0];target^=base;for(int z=1;z<s->n[j];z++)insert(basis,s->t[j][z]^base);}}Map b={0};if(!initmap(&b,16)){drop(&a);return 0;}
        for(size_t j=0;j<a.n;j++)for(int t=0;t<s->n[i];t++){transitions++;Mask x=s->t[i][t];if(x&a.a[j].u)continue;Node z=a.a[j];z.u|=x;if((z.u&must)!=must)continue;if(rank_filter&&!member(basis,z.u^target)){rank_reject++;continue;}z.ix[i]=(unsigned short)t;if(!add(&b,z)){drop(&a);drop(&b);return 0;}}
        drop(&a);a=b;if(!a.n)break;
    }*out=a;return 1;}
static const char*solve_balanced(const char*p,char*g,int*cnt,size_t*left,size_t*right){State s={0};Mask clues[9]={0},used=0,unions[9]={0};const char*status="UNSAT";Map a={0},b={0};*cnt=0;
    for(int c=0;c<81;c++)if(p[c]>='1'&&p[c]<='9'){Mask t=(Mask)1<<c;clues[p[c]-'1']|=t;used|=t;}
    for(int i=0;i<9;i++){s.t[i]=malloc(NT*sizeof(Mask));if(!s.t[i]){status="LIMIT";goto done;}for(int j=0;j<nt;j++)if((templates[j]&used)==clues[i])s.t[i][s.n[i]++]=templates[j];}
    if(!unary(&s))goto done;
    for(int i=0;i<9;i++)for(int j=0;j<s.n[i];j++)unions[i]|=s.t[i][j];
    /* Choose a 4/5 partition minimizing the larger log product; equal-size
       partitions are not required for correctness. */
    int best=0;double score=1e99;for(int mask=1;mask<511;mask++)if(__builtin_popcount((unsigned)mask)==4){double l=0,r=0;for(int i=0;i<9;i++)if(mask>>i&1)l+=log((double)s.n[i]);else r+=log((double)s.n[i]);double v=fmax(l,r);if(v<score){score=v;best=mask;}}
    if(!half(&s,best,unions,&a)){status="LIMIT";goto done;}*left=a.n;if(!a.n)goto done;
    if(!half(&s,511^best,unions,&b)){status="LIMIT";goto done;}*right=b.n;
    for(size_t j=0;j<a.n;j++){uint32_t h=find(&b,ALL^a.a[j].u);if(!h)continue;Node *x=&a.a[j],*y=&b.a[h-1];if(!*cnt){for(int i=0;i<9;i++){Mask t=s.t[i][(best>>i&1)?x->ix[i]:y->ix[i]];while(t){int c=hi(t);t^=(Mask)1<<c;g[c]='1'+i;}}g[81]=0;}*cnt=(*cnt||x->count==2||y->count==2)?2:1;}
    if(*cnt)status=validate(p,g)?"SOLVED":"ERROR";
done:drop(&a);drop(&b);for(int i=0;i<9;i++)free(s.t[i]);return status;}
/* Resource-bounded native mode may use exact independent cell search as
   a complete fallback. It is not part of the balanced-state bound. */
static void count2dfs(char*g,int*r,int*c,int*b,int*count,char*first){if(*count>=2)return;int best=-1,n=10,mask=0;for(int i=0;i<81;i++)if(g[i]=='.'){int m=511&~(r[i/9]|c[i%9]|b[i/27*3+i%9/3]),k=__builtin_popcount(m);if(!k)return;if(k<n){best=i;n=k;mask=m;}}if(best<0){if(!*count)memcpy(first,g,82);++*count;return;}int x=best/9,y=best%9,z=best/27*3+y/3;while(mask&&*count<2){int d=__builtin_ctz(mask),m=1<<d;mask^=m;g[best]='1'+d;r[x]|=m;c[y]|=m;b[z]|=m;count2dfs(g,r,c,b,count,first);r[x]^=m;c[y]^=m;b[z]^=m;g[best]='.';}}
static const char* fallback(const char*p,char*g,int*cnt){char work[82];strcpy(work,p);int r[9]={0},c[9]={0},b[9]={0};*cnt=0;for(int i=0;i<81;i++){if(work[i]=='0')work[i]='.';if(work[i]=='.')continue;int m=1<<(work[i]-'1'),k=i/27*3+i%9/3;if((r[i/9]|c[i%9]|b[k])&m)return "UNSAT";r[i/9]|=m;c[i%9]|=m;b[k]|=m;}count2dfs(work,r,c,b,cnt,g);return *cnt?(validate(p,g)?"SOLVED":"ERROR"):"UNSAT";}
int main(int argc,char**argv){if(argc<2||argc>4)return 2;int full=0;for(int i=2;i<argc;i++){if(!strcmp(argv[i],"complete"))full=1;else if(!strcmp(argv[i],"rank"))rank_filter=1;else return 2;}gen(0,0,0,0);assert(nt==NT);FILE*f=fopen(argv[1],"r");if(!f)return 2;char line[512];puts("name,status,seconds,count_cap2,transitions,merged,peak,left,right,solution,fallback,rank_reject");while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;transitions=merged=peak=rank_reject=0;int cnt=0;size_t l=0,r=0;char g[82]={0};double start=now();int fb=0;const char*s;int clues=0;for(int i=0;i<81;i++)clues+=p[i]>'0'&&p[i]<='9';if(full&&clues<12){s=fallback(p,g,&cnt);fb=1;}else{s=solve_balanced(p,g,&cnt,&l,&r);if(full&&!strcmp(s,"LIMIT")){s=fallback(p,g,&cnt);fb=1;}}printf("%s,%s,%.9f,%d,%llu,%llu,%llu,%zu,%zu,%s,%d,%llu\n",line,s,now()-start,cnt,transitions,merged,peak,l,r,!strcmp(s,"SOLVED")?g:"",fb,rank_reject);fflush(stdout);if(!strcmp(s,"ERROR"))return 1;}fclose(f);return 0;}
