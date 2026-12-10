/* Include the existing template generator, unary propagation and validator. */
#define main old_solver_main
#include "fusion_solver.c"
#undef main
#define CAP 1048576u
#define HCAP (2u*CAP)
#define WORK 100000000ULL
static Mask B[512][81]; static int rankB[512];
static int pop(unsigned m){return __builtin_popcount(m);}
static int rank_of(Mask *b){int n=0;for(int i=0;i<81;i++)n+=!!b[i];return n;}
static Mask reduce(Mask *b,Mask x){for(int h=80;h>=0;h--)if(b[h]&&(x>>h&1))x^=b[h];return x;}
typedef struct {Mask x;unsigned short pick[9];unsigned char count;} Node;
static Node a[CAP],b[CAP];static unsigned tab[HCAP];
#define SCAP 131072u
static unsigned shead[SCAP],slink[NT];
static unsigned hash(Mask x){uint64_t h=(uint64_t)x ^ ((uint64_t)(x>>64)*0x9e3779b97f4a7c15ULL);h^=h>>30;h*=0xbf58476d1ce4e5b9ULL;h^=h>>27;h*=0x94d049bb133111ebULL;return (unsigned)(h^(h>>31))&(HCAP-1);}
static const char *run(const char *p,char *g,int *width,unsigned *peak,unsigned long long *work,int *count,int *total,int *fullrank){
    State s={0};Mask clues[9]={0},used=0,base[9],target=ALL;int order[9],cost[512],prev[512];double tie[512];const char *status="LIMIT";
    for(int c=0;c<81;c++)if(p[c]>='1'&&p[c]<='9'){Mask x=(Mask)1<<c;clues[p[c]-'1']|=x;used|=x;}
    for(int i=0;i<9;i++){s.t[i]=malloc(NT*sizeof(Mask));if(!s.t[i])goto done;for(int j=0;j<nt;j++)if((templates[j]&used)==clues[i])s.t[i][s.n[i]++]=templates[j];}
    if(!unary(&s)){status="UNSAT";goto done;}
    memset(B,0,sizeof B);rankB[0]=0;
    for(int i=0;i<9;i++){*total+=s.n[i];base[i]=s.t[i][0];target^=base[i];for(int j=1;j<s.n[i];j++)insert(B[1<<i],s.t[i][j]^base[i]);rankB[1<<i]=rank_of(B[1<<i]);}
    for(unsigned m=1;m<512;m++)if(pop(m)>1){unsigned lo=m&-m;memcpy(B[m],B[m^lo],sizeof B[m]);for(int h=0;h<81;h++)if(B[lo][h])insert(B[m],B[lo][h]);rankB[m]=rank_of(B[m]);}
    *fullrank=rankB[511];if(!member(B[511],target)){status="UNSAT";goto done;}
    cost[0]=0;tie[0]=0;for(unsigned m=1;m<512;m++){cost[m]=1000;tie[m]=1e100;int w=rankB[m]+rankB[511^m]-rankB[511];for(int i=0;i<9;i++)if(m>>i&1){unsigned n=m^(1<<i);int c=cost[n]>w?cost[n]:w;int wp=rankB[n]+rankB[511^n]-rankB[511];double t=tie[n]+(double)s.n[i]*(double)(1ULL<<(wp<60?wp:60));if(c<cost[m]||(c==cost[m]&&t<tie[m])){cost[m]=c;tie[m]=t;prev[m]=i;}}}
    *width=cost[511];unsigned m=511;for(int k=8;k>=0;k--){order[k]=prev[m];m^=1u<<order[k];}
    Node *cur=a,*next=b;unsigned ncur=1;memset(cur,0,sizeof *cur);cur[0].count=1;*peak=1;m=0;
    for(int k=0;k<9;k++){int i=order[k];m|=1u<<i;Mask *suffix=B[511^m];unsigned nn=0;memset(tab,0,sizeof tab);
        /* Linear reduction: precompute each increment's suffix syndrome. */
        Mask *sy=malloc((size_t)s.n[i]*sizeof *sy);if(!sy)goto done;memset(shead,0,sizeof shead);for(int j=0;j<s.n[i];j++){sy[j]=reduce(suffix,s.t[i][j]^base[i]);unsigned h=hash(sy[j])&(SCAP-1);slink[j]=shead[h];shead[h]=j+1;}
        for(unsigned v=0;v<ncur;v++){Mask want=reduce(suffix,target^cur[v].x);if(++*work>WORK){free(sy);goto done;}for(unsigned jj=shead[hash(want)&(SCAP-1)];jj;jj=slink[jj-1]){int j=jj-1;if(++*work>WORK){free(sy);goto done;}if(sy[j]!=want)continue;Mask x=cur[v].x^s.t[i][j]^base[i];unsigned h=hash(x);while(tab[h]&&next[tab[h]-1].x!=x)h=(h+1)&(HCAP-1);
            if(tab[h]){Node *z=&next[tab[h]-1];z->count=2;}else{if(nn==CAP){*peak=CAP;free(sy);goto done;}Node *z=&next[nn];*z=cur[v];z->x=x;z->pick[i]=(unsigned short)j;tab[h]=++nn;}}}
        free(sy);if(nn>*peak)*peak=nn;if(!nn){status="UNSAT";goto done;}Node *tmp=cur;cur=next;next=tmp;ncur=nn;
    }
    assert(ncur==1&&cur[0].x==target);*count=cur[0].count;memset(g,'0',81);g[81]=0;for(int i=0;i<9;i++){Mask x=s.t[i][cur[0].pick[i]];while(x){int h=hi(x);x^=(Mask)1<<h;g[h]='1'+i;}}
    status=validate(p,g)?"SOLVED":"ERROR";
done:for(int i=0;i<9;i++)free(s.t[i]);return status;
}
int main(int argc,char **argv){if(argc!=2)return 2;gen(0,0,0,0);FILE *f=fopen(argv[1],"r");if(!f)return 2;char line[512];puts("name,status,seconds,width,rank,peak,transitions,count,templates,solution");while(fgets(line,sizeof line,f)){char *p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;char g[82]={0};int w=0,c=0,t=0,r=0;unsigned peak=0;unsigned long long work=0;double start=now();const char *s=run(p,g,&w,&peak,&work,&c,&t,&r);printf("%s,%s,%.9f,%d,%d,%u,%llu,%d,%d,%s\n",line,s,now()-start,w,r,peak,work,c,t,g);fflush(stdout);if(!strcmp(s,"ERROR"))return 1;}fclose(f);return 0;}
