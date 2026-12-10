/* Native Frobenius parity descent. Never infer UNSAT without uniqueness. */
#define main old_solver_main
#include "fusion_solver.c"
#undef main
#define MAXD 9
#define SH 8192
static Mask polys[MAXD][NT],tmp[NT],shifted[NT],keys[SH];
static unsigned short counts[SH];
static int ns[MAXD];
static unsigned hsh(Mask x){uint64_t h=(uint64_t)x^((uint64_t)(x>>64)*0x9e3779b97f4a7c15ULL);h^=h>>30;h*=0xbf58476d1ce4e5b9ULL;h^=h>>27;return (unsigned)(h^(h>>31))&(SH-1);}
static int cmp(const void *a,const void *b){Mask x=*(const Mask*)a,y=*(const Mask*)b;return (x>y)-(x<y);}
static Mask reduce_basis(Mask *B,Mask x){for(int h=80;h>=0;h--)if(B[h]&&(x>>h&1))x^=B[h];return x;}
static int affine(int k,Mask *B){memset(B,0,81*sizeof *B);for(int j=1;j<ns[k];j++)insert(B,polys[k][j]^polys[k][0]);int rank=0;for(int h=0;h<81;h++)rank+=!!B[h];return rank<17&&(1u<<rank)==(unsigned)ns[k]?rank:-1;}
static int toggle_duplicates(Mask *p,int n){qsort(p,(size_t)n,sizeof *p,cmp);int m=0;for(int a=0;a<n;){int b=a+1;while(b<n&&p[b]==p[a])b++;if((b-a)&1)p[m++]=p[a];a=b;}return m;}
static int intersection(int i,int j,Mask h){int n=0;for(int a=0;a<ns[i];a++){Mask x=polys[i][a]^h;n+=bsearch(&x,polys[j],(size_t)ns[j],sizeof x,cmp)!=NULL;}return n;}
static int max_overlap(int i,int j,Mask *shift){int best=0;*shift=0;
    if((long long)ns[i]*ns[j]>4096){Mask h=polys[i][0]^polys[j][0];int k=intersection(i,j,h);*shift=h;return k;}
    memset(counts,0,sizeof counts);for(int a=0;a<ns[i];a++)for(int b=0;b<ns[j];b++){Mask x=polys[i][a]^polys[j][b];unsigned h=hsh(x);while(counts[h]&&keys[h]!=x)h=(h+1)&(SH-1);keys[h]=x;int k=++counts[h];if(k>best||(k==best&&x<*shift)){best=k;*shift=x;}}
    return best;}
static int symdiff(int i,int j,Mask h){for(int k=0;k<ns[i];k++)shifted[k]=polys[i][k]^h;qsort(shifted,(size_t)ns[i],sizeof(Mask),cmp);int a=0,b=0,n=0;while(a<ns[i]||b<ns[j]){if(a<ns[i]&&(b==ns[j]||shifted[a]<polys[j][b])){if(n==NT)return -1;tmp[n++]=shifted[a++];}else if(b<ns[j]&&(a==ns[i]||polys[j][b]<shifted[a])){if(n==NT)return -1;tmp[n++]=polys[j][b++];}else{a++;b++;}}memcpy(polys[j],tmp,(size_t)n*sizeof *tmp);return n;}
/* -1 = unresolved. 0 and 1 are exact count parity. Removed factor marked -1. */
static int descent_native(Mask target,int *ops,int *quot,int *odd,int *rank_out,int *residual){
    for(;;){int live=0;for(int k=0;k<MAXD;k++){if(!ns[k])return 0;if(ns[k]>0)live++;}if(!live)return target==0;
        int found=0;for(int i=0;i<MAXD;i++)if(ns[i]>0){Mask B[81];int r=affine(i,B);if(r<0)continue;target=reduce_basis(B,target^polys[i][0]);ns[i]=-1;*quot+=r;for(int j=0;j<MAXD;j++)if(ns[j]>0){for(int k=0;k<ns[j];k++)polys[j][k]=reduce_basis(B,polys[j][k]);ns[j]=toggle_duplicates(polys[j],ns[j]);}found=1;break;}if(found)continue;
        int bi=-1,bj=-1,gain=0,bc=0;Mask bh=0;
        for(int i=0;i<MAXD;i++)if(ns[i]>0)for(int j=0;j<MAXD;j++)if(i!=j&&ns[j]>0){int oc=ns[i]&1;if(oc&&(ns[i]!=ns[j]||i>j))continue;if(!oc&&ns[i]>=2*ns[j])continue;Mask h;int k=max_overlap(i,j,&h);int g=oc?(k==ns[i]?2*k:0):2*k-ns[i];if(g>gain){gain=g;bi=i;bj=j;bh=h;bc=oc;}}
        if(bi<0)break;
        if(bc){target^=bh;ns[bi]=ns[bj]=-1;(*odd)++;}else{int n=symdiff(bi,bj,bh);assert(n>=0);ns[bj]=n;(*ops)++;}
    }
    Mask B[81]={0};for(int i=0;i<MAXD;i++)if(ns[i]>0){target^=polys[i][0];*residual+=ns[i];for(int j=1;j<ns[i];j++)insert(B,polys[i][j]^polys[i][0]);}
    for(int h=0;h<81;h++){*rank_out+=!!B[h];}return member(B,target)?-1:0;
}
static void load_domains(State *s){for(int i=0;i<MAXD;i++){ns[i]=s->n[i];memcpy(polys[i],s->t[i],(size_t)ns[i]*sizeof(Mask));qsort(polys[i],(size_t)ns[i],sizeof(Mask),cmp);}}
static void conditional(State *s,int i,int j,int a,int b){for(int k=0;k<MAXD;k++){ns[k]=-1;if(k==i||k==j)continue;ns[k]=0;Word *p=row(s,i,k,a),*q=row(s,j,k,b);for(int w=0;w<s->w[k];w++){Word z=p[w]&q[w];while(z){int c=64*w+__builtin_ctzll(z);z&=z-1;polys[k][ns[k]++]=s->t[k][c];}}qsort(polys[k],(size_t)ns[k],sizeof(Mask),cmp);}}
static void ablate_native(State *s,const char *name,const char *puzzle){char g[82];long long nodes=0;assert(!strcmp(reference(puzzle,g,&nodes),"SOLVED"));Mask truth[9]={0};for(int c=0;c<81;c++)truth[g[c]-'1']|=(Mask)1<<c;
    long long tested=0,zero=0,one=0,ops=0,quot=0,cancels=0;double start=now();
    for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)for(int a=0;a<s->n[i];a++){Word *p=row(s,i,j,a);for(int w=0;w<s->w[j];w++){Word z=p[w];while(z){int b=64*w+__builtin_ctzll(z);z&=z-1;long long nf=0;if(!supported(s,i,j,a,b,3)||!fused_partition(s,i,j,a,b,&nf))continue;
        tested++;conditional(s,i,j,a,b);int op=0,qu=0,od=0,r=0,res=0;int result=descent_native(ALL^s->t[i][a]^s->t[j][b],&op,&qu,&od,&r,&res);ops+=op;quot+=qu;cancels+=od;
        if(result>=0){int truepair=s->t[i][a]==truth[i]&&s->t[j][b]==truth[j];assert(result==truepair);zero+=result==0;one+=result==1;}
    }}}
    printf("%s,%lld,%lld,%lld,%lld,%lld,%lld,%.9f\n",name,tested,zero,one,ops,quot,cancels,now()-start);fflush(stdout);
}
int main(int argc,char **argv){if(argc!=3)return 2;int ab=!strcmp(argv[2],"ablate");if(!ab&&strcmp(argv[2],"descent"))return 2;gen(0,0,0,0);FILE *f=fopen(argv[1],"r");if(!f)return 2;char line[512];puts(ab?"name,after_fused,zero,one,row_ops,quotient_rank,odd_cancel,seconds":"name,parity,seconds,row_ops,quotient_rank,odd_cancel,initial_terms,residual_terms,residual_rank");
    while(fgets(line,sizeof line,f)){char *p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;double st=now();State s={0};Mask clues[9]={0},used=0;for(int c=0;c<81;c++)if(p[c]>='1'&&p[c]<='9'){Mask x=(Mask)1<<c;clues[p[c]-'1']|=x;used|=x;}
        for(int i=0;i<9;i++){s.t[i]=malloc(NT*sizeof(Mask));if(!s.t[i])return 2;for(int j=0;j<nt;j++)if((templates[j]&used)==clues[i])s.t[i][s.n[i]++]=templates[j];}
        if(unary(&s)){int n=0;for(int i=0;i<9;i++)n+=s.n[i];if(ab){if(n>9&&build(&s))ablate_native(&s,line,p);}else{load_domains(&s);int op=0,qu=0,od=0,r=0,res=0;int result=descent_native(ALL,&op,&qu,&od,&r,&res);printf("%s,%d,%.9f,%d,%d,%d,%d,%d,%d\n",line,result,now()-st,op,qu,od,n,res,r);}}
        free_rel(&s);for(int i=0;i<9;i++)free(s.t[i]);
    }fclose(f);return 0;}
