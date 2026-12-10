#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <assert.h>
typedef unsigned __int128 Mask;
typedef uint64_t Word;
#define NT 46656
#define ALL (((Mask)1<<81)-1)
#define LIMIT ((size_t)128<<20)
static Mask templates[NT]; static int nt;
static void gen(int r,int cols,int boxes,Mask m){
    if(r==9){assert(nt<NT);templates[nt++]=m;return;}
    for(int c=0;c<9;c++)if(!(cols>>c&1)&&!(boxes>>(c/3)&1))
        gen(r+1,cols|1<<c,r%3==2?0:boxes|1<<(c/3),m|((Mask)1<<(9*r+c)));
}
static int hi(Mask x){Word h=x>>64;return h?127-__builtin_clzll(h):63-__builtin_clzll((Word)x);}
static void insert(Mask *basis,Mask x){while(x){int h=hi(x);if(!basis[h]){basis[h]=x;return;}x^=basis[h];}}
static int member(Mask *basis,Mask x){while(x){int h=hi(x);if(!basis[h])return 0;x^=basis[h];}return 1;}
typedef struct {Mask *t[9];int n[9],w[9];Word *r[9][9];long long deleted,checks;int passes;} State;
static Word *row(State *s,int i,int j,int a){return s->r[i][j]+(size_t)a*s->w[j];}
static int has(Word *r,int n){for(int w=0;w<n;w++)if(r[w])return 1;return 0;}
static void free_rel(State *s){for(int i=0;i<9;i++)for(int j=0;j<9;j++){free(s->r[i][j]);s->r[i][j]=NULL;}}
static int unary(State *s){int changed;do{
    Mask u[9]={0};for(int i=0;i<9;i++){if(!s->n[i])return 0;for(int a=0;a<s->n[i];a++)u[i]|=s->t[i][a];}
    changed=0;for(int i=0;i<9;i++){Mask other=0;for(int j=0;j<9;j++)if(i!=j)other|=u[j];Mask must=ALL^other;int n=0;
        for(int a=0;a<s->n[i];a++)if((s->t[i][a]&must)==must)s->t[i][n++]=s->t[i][a];
        changed|=n!=s->n[i];s->n[i]=n;}
    }while(changed);return 1;}
static int build(State *s){size_t bytes=0;Mask u[9]={0};
    for(int i=0;i<9;i++){s->w[i]=(s->n[i]+63)/64;for(int a=0;a<s->n[i];a++)u[i]|=s->t[i][a];}
    for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(i!=j)bytes+=(size_t)s->n[i]*s->w[j]*sizeof(Word);
    if(bytes>LIMIT)return 0;
    for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(i!=j){s->r[i][j]=calloc((size_t)s->n[i]*s->w[j],sizeof(Word));if(!s->r[i][j])return 0;}
    for(int i=0;i<9;i++)for(int j=i+1;j<9;j++){Mask others=0;for(int k=0;k<9;k++)if(k!=i&&k!=j)others|=u[k];Mask must=ALL^others;
        for(int a=0;a<s->n[i];a++)for(int b=0;b<s->n[j];b++){Mask x=s->t[i][a],y=s->t[j][b];if(!(x&y)&&((x|y)&must)==must){row(s,i,j,a)[b/64]|=1ULL<<(b%64);row(s,j,i,b)[a/64]|=1ULL<<(a%64);}}}
    return 1;}
#include "fusion.h"
/* mode 1: path; 2: coverage; 3: GF(2); 5: fused GF(2). */
static int supported(State *s,int i,int j,int a,int b,int mode){Mask cover=0,basis[81]={0},target=ALL^(s->t[i][a]|s->t[j][b]),remain=target;
    for(int k=0;k<9;k++)if(k!=i&&k!=j){Word *p=row(s,i,k,a),*q=row(s,j,k,b);int found=0;Mask base=0;
        for(int w=0;w<s->w[k];w++){Word z=p[w]&q[w];if(!z)continue;
            if(mode==1){found=1;break;}
            while(z){int c=64*w+__builtin_ctzll(z);z&=z-1;Mask t=s->t[k][c];cover|=t;
                if(mode>=3){if(!found){base=t;target^=base;}else insert(basis,t^base);}found=1;}
        }if(!found)return 0;
    }int ok=mode==1||((cover&remain)==remain&&(mode<3||member(basis,target)));
    long long nf=0;return ok&&(mode!=5||fused_partition(s,i,j,a,b,&nf));}
static void ablation(State *s,const char *name){long long edges=0,path=0,cover=0,affine=0,fused=0,nforest=0;
    for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)for(int a=0;a<s->n[i];a++){
        Word *p=row(s,i,j,a);for(int w=0;w<s->w[j];w++){Word z=p[w];while(z){int b=64*w+__builtin_ctzll(z);z&=z-1;edges++;
            if(!supported(s,i,j,a,b,1))path++;else if(!supported(s,i,j,a,b,2))cover++;
            else if(!supported(s,i,j,a,b,3))affine++;else if(!fused_partition(s,i,j,a,b,&nforest))fused++;
        }}
    }printf("%s,%lld,%lld,%lld,%lld,%lld,%lld\n",name,edges,path,cover,affine,fused,nforest);
}
static void closure(State *s,int mode){long long delta;do{delta=0;s->passes++;
    for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)for(int a=0;a<s->n[i];a++){Word *p=row(s,i,j,a);
        for(int w=0;w<s->w[j];w++){Word z=p[w];while(z){int bit=__builtin_ctzll(z),b=64*w+bit;z&=z-1;s->checks++;
            if(!supported(s,i,j,a,b,mode)){p[w]&=~(1ULL<<bit);row(s,j,i,b)[a/64]&=~(1ULL<<(a%64));delta++;}}}}
    s->deleted+=delta;}while(delta);}
static int validate(const char *p,const char *g){int r[9]={0},c[9]={0},b[9]={0};for(int i=0;i<81;i++){
    int d=g[i]-'1';if(d<0||d>8||(p[i]!='.'&&p[i]!='0'&&p[i]!=g[i]))return 0;int x=1<<d,k=i/27*3+i%9/3;
    if((r[i/9]|c[i%9]|b[k])&x)return 0;
    r[i/9]|=x;c[i%9]|=x;b[k]|=x;}return 1;}
static const char *solve(const char *p,int mode,char *g,State *s,const char *name){Mask clue[9]={0},used=0;const char *status="STALL";
    for(int c=0;c<81;c++)if(p[c]>='1'&&p[c]<='9'){Mask x=(Mask)1<<c;clue[p[c]-'1']|=x;used|=x;}
    for(int i=0;i<9;i++){s->t[i]=malloc(NT*sizeof(Mask));if(!s->t[i]){status="LIMIT";goto done;}
        for(int a=0;a<nt;a++)if((templates[a]&used)==clue[i])s->t[i][s->n[i]++]=templates[a];}
    for(;;){if(!unary(s)){status="UNSAT";break;}int total=0;for(int i=0;i<9;i++)total+=s->n[i];
        if(total==9){Mask u=0;memset(g,'0',81);for(int i=0;i<9;i++){Mask t=s->t[i][0];if(u&t){status="UNSAT";goto done;}u|=t;while(t){int c=hi(t);t^=(Mask)1<<c;g[c]='1'+i;}}g[81]=0;status=validate(p,g)?"SOLVED":"ERROR";break;}
        if(!build(s)){status="LIMIT";break;}if(mode==6){ablation(s,name);status="ABLATE";break;}if(mode)closure(s,mode);
        int left=0;for(int i=0;i<9;i++){int n=0;for(int a=0;a<s->n[i];a++){int ok=1;for(int j=0;j<9;j++)if(i!=j&&!has(row(s,i,j,a),s->w[j])){ok=0;break;}if(ok)s->t[i][n++]=s->t[i][a];}s->n[i]=n;left+=n;}
        free_rel(s);if(left==total)break;
    }
done:free_rel(s);for(int i=0;i<9;i++)free(s->t[i]);return status;}
/* Independent cell-MRV backtracking reference: first solution, not uniqueness. */
static int dfs(char *g,int *r,int *c,int *b,long long *nodes){(*nodes)++;int best=-1,mask=0,n=10;
    for(int i=0;i<81;i++)if(g[i]=='.'){int m=511&~(r[i/9]|c[i%9]|b[i/27*3+i%9/3]),k=__builtin_popcount(m);if(!k)return 0;if(k<n){n=k;best=i;mask=m;if(n==1)break;}}
    if(best<0)return 1;
    int x=best/9,y=best%9,z=best/27*3+y/3;
    while(mask){int d=__builtin_ctz(mask),m=1<<d;mask^=m;g[best]='1'+d;r[x]|=m;c[y]|=m;b[z]|=m;
        if(dfs(g,r,c,b,nodes))return 1;
        r[x]^=m;c[y]^=m;b[z]^=m;g[best]='.';}return 0;}
static const char *reference(const char *p,char *g,long long *nodes){int r[9]={0},c[9]={0},b[9]={0};strcpy(g,p);
    for(int i=0;i<81;i++){if(g[i]=='0')g[i]='.';if(g[i]=='.')continue;int m=1<<(g[i]-'1'),k=i/27*3+i%9/3;if((r[i/9]|c[i%9]|b[k])&m)return "UNSAT";r[i/9]|=m;c[i%9]|=m;b[k]|=m;}
    return dfs(g,r,c,b,nodes)?(validate(p,g)?"SOLVED":"ERROR"):"UNSAT";}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
int main(int argc,char **argv){if(argc!=4){fprintf(stderr,"usage: %s puzzles.tsv pair|path|cover|affine|mrv|fused|ablate repetitions\n",argv[0]);return 2;}
    const char *names[]={"pair","path","cover","affine","mrv","fused","ablate"};int mode=0;while(mode<7&&strcmp(names[mode],argv[2]))mode++;int reps=atoi(argv[3]);if(mode==7||reps<1)return 2;
    double start=now();gen(0,0,0,0);assert(nt==NT);fprintf(stderr,"template precomputation %.6f s\n",now()-start);
    FILE *f=fopen(argv[1],"r");if(!f)return 2;char line[512];puts(mode==6?"name,edges,path,cover,affine,fused,forest_edges":"name,mode,status,seconds,passes,deleted,checks,nodes,solution");
    while(fgets(line,sizeof line,f)){char *p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;
        State s={0};char g[82]={0};long long nodes=0;const char *status=NULL;start=now();for(int rep=0;rep<reps;rep++){memset(&s,0,sizeof s);nodes=0;g[0]=0;status=mode==4?reference(p,g,&nodes):solve(p,mode,g,&s,line);}double elapsed=(now()-start)/reps;
        if(mode==6)continue;
        printf("%s,%s,%s,%.9f,%d,%lld,%lld,%lld,%s\n",line,names[mode],status,elapsed,s.passes,s.deleted,s.checks,nodes,strcmp(status,"SOLVED")?"":g);fflush(stdout);if(!strcmp(status,"ERROR"))return 1;}
    fclose(f);return 0;}
