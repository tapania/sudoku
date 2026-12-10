/* Exact completion of the Frobenius parity oracle. No uniqueness premise. */
#include "native.h"
#define M 9
#define CCAP (1u<<19)
typedef struct {Mask uncovered; unsigned short digits; unsigned char val; unsigned int epoch;} Entry;
static Entry cache[CCAP];
static unsigned int epoch;
static State domains;
static unsigned long long calls,hits,frob_calls,frob_decides,branches,positive_calls;
static int enable_frob, enable_moments;
static unsigned long long moment_calls, moment_hits;
static int recovered_by_moment, isolated_by_moment;
#define MCAP (1u<<16)
typedef struct {Mask label[9]; unsigned char parity;} Moment;
typedef struct {Mask uncovered; unsigned short digits; unsigned int epoch; Moment m;} MomentEntry;
static MomentEntry mcache[MCAP];
static unsigned key(Mask u,int digits){uint64_t x=(uint64_t)u^((uint64_t)(u>>64)*0x9e3779b97f4a7c15ULL)^((uint64_t)digits*0xc2b2ae3d27d4eb4fULL);x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return (unsigned)(x^(x>>31))&(CCAP-1);}
typedef struct {int count[9], total, digit, cell, choices; int *idx[9];} Local;
/* Each residual candidate is an original template wholly inside uncovered. */
static void free_local(Local *l){for(int i=0;i<9;i++)free(l->idx[i]);}
static int inspect(Mask u,int digits,Local *l){
    int cells[81]={0};l->choices=NT+1;l->digit=-1;l->cell=-1;
    for(int i=0;i<M;i++)if(digits>>i&1){
        l->idx[i]=malloc((size_t)domains.n[i]*sizeof(int));if(!l->idx[i])abort();
        for(int j=0;j<domains.n[i];j++){Mask x=domains.t[i][j];if((x&u)!=x)continue;l->idx[i][l->count[i]++]=j;while(x){int h=hi(x);x^=(Mask)1<<h;cells[h]++;}}
        int n=l->count[i];if(!n)return 0;l->total+=n;
        if(n<l->choices){l->choices=n;l->digit=i;l->cell=-1;}
    }
    while(u){int h=hi(u);u^=(Mask)1<<h;if(!cells[h])return 0;if(cells[h]<l->choices){l->choices=cells[h];l->digit=-1;l->cell=h;}}
    return 1;
}
static int eligible(const Local*l,int i,Mask t){return l->digit==i||(l->digit<0&&(t>>l->cell&1));}
static int parity(Mask u,int digits){
    calls++;if(!digits)return u==0;
    unsigned h=key(u,digits);Entry e=cache[h];if(e.epoch==epoch&&e.uncovered==u&&e.digits==digits){hits++;return e.val;}
    Local l={0};int answer=0;if(!inspect(u,digits,&l))goto done;
    /* Frobenius is optional and only called on small residual domain lists.
       A zero parity is valid for this coefficient; it is NOT an UNSAT claim. */
    if(enable_frob&&l.total<=128&&l.choices>1){
        for(int i=0;i<9;i++){ns[i]=-1;if(digits>>i&1){ns[i]=l.count[i];for(int j=0;j<ns[i];j++)polys[i][j]=domains.t[i][l.idx[i][j]];qsort(polys[i],(size_t)ns[i],sizeof(Mask),cmp);}}
        int op=0,qu=0,od=0,r=0,res=0;frob_calls++;int v=descent_native(u,&op,&qu,&od,&r,&res);
        if(v>=0){frob_decides++;answer=v;goto done;}
    }
    for(int i=0;i<9;i++)if(digits>>i&1)for(int j=0;j<l.count[i];j++){
        Mask t=domains.t[i][l.idx[i][j]];if(!eligible(&l,i,t))continue;branches++;answer^=parity(u^t,digits^(1<<i));
    }
done:free_local(&l);cache[h]=(Entry){u,(unsigned short)digits,(unsigned char)answer,epoch};return answer;
}
/* First-order solution-label jet: (count mod 2, XOR of all solution grids).
   A parity-zero term can have nonzero tangent, so scalar descent alone
   must not discard it. Original labels are maintained through contraction. */
static Moment moment(Mask u,int digits){
    moment_calls++;Moment out={0};if(!digits){out.parity=u==0;return out;}
    unsigned h=key(u,digits)&(MCAP-1);MomentEntry *e=&mcache[h];
    if(e->epoch==epoch&&e->uncovered==u&&e->digits==digits){moment_hits++;return e->m;}
    Local l={0};if(inspect(u,digits,&l))for(int i=0;i<9;i++)if(digits>>i&1)for(int j=0;j<l.count[i];j++){
        Mask t=domains.t[i][l.idx[i][j]];if(!eligible(&l,i,t))continue;
        Moment a=moment(u^t,digits^(1<<i));out.parity^=a.parity;
        for(int k=0;k<9;k++)out.label[k]^=a.label[k];
        if(a.parity)out.label[i]^=t;
    }
    free_local(&l);*e=(MomentEntry){u,(unsigned short)digits,epoch,out};
    cache[key(u,digits)]=(Entry){u,(unsigned short)digits,out.parity,epoch};return out;
}
static int jet_grid(const Moment*m,const char*p,char*g){
    Mask used=0;memset(g,0,82);for(int i=0;i<9;i++){Mask x=m->label[i];if(x&used)return 0;used|=x;while(x){int h=hi(x);x^=(Mask)1<<h;g[h]='1'+i;}}return used==ALL&&validate(p,g);
}
/* Given an odd coefficient, partition the exact original choices and follow
   one odd subcoefficient. The transformed polynomial is never a witness. */
static int witness(Mask u,int digits,char*g,int odd){
    positive_calls++;if(!digits)return u==0;
    Local l={0};if(!inspect(u,digits,&l)){free_local(&l);return 0;}
    for(int i=0;i<9;i++)if(digits>>i&1)for(int j=0;j<l.count[i];j++){
        Mask t=domains.t[i][l.idx[i][j]];if(!eligible(&l,i,t))continue;
        if(odd&&!parity(u^t,digits^(1<<i)))continue;
        if(witness(u^t,digits^(1<<i),g,odd)){while(t){int h=hi(t);t^=(Mask)1<<h;g[h]='1'+i;}free_local(&l);return 1;}
    }
    free_local(&l);return 0;
}
static const char *complete(const char*p,char*g,int *rootpar,int plain){
    memset(&domains,0,sizeof domains);if(++epoch==0){memset(cache,0,sizeof cache);memset(mcache,0,sizeof mcache);epoch=1;}calls=hits=frob_calls=frob_decides=branches=positive_calls=moment_calls=moment_hits=0;recovered_by_moment=isolated_by_moment=0;

    Mask used=0,clues[9]={0};for(int c=0;c<81;c++)if(p[c]>='1'&&p[c]<='9'){Mask t=(Mask)1<<c;clues[p[c]-'1']|=t;used|=t;}
    for(int i=0;i<9;i++){domains.t[i]=malloc(NT*sizeof(Mask));if(!domains.t[i])abort();for(int j=0;j<nt;j++)if((templates[j]&used)==clues[i])domains.t[i][domains.n[i]++]=templates[j];}
    const char*status="UNSAT";*rootpar=-1;
    if(unary(&domains)){
        int total=0;for(int i=0;i<9;i++)total+=domains.n[i];
        /* Sparse-input safeguard: skip parity on very large initial lists,
           then use complete positive-support search. No UNSAT on a budget. */
        int odd=0;
        if(!plain&&total<=10000){
            if(enable_moments){
                Moment m=moment(ALL,511);*rootpar=m.parity;odd=m.parity;
                if(odd&&jet_grid(&m,p,g)){recovered_by_moment=1;status="SOLVED";goto finish;}
                if(!odd)for(int i=0;i<9;i++)if(m.label[i]){
                    /* A nonzero label moment is an odd count conditioned on
                       this digit occupying this cell. Restrict exact domains. */
                    Mask bit=(Mask)1<<hi(m.label[i]);int n=0;
                    for(int j=0;j<domains.n[i];j++)if(domains.t[i][j]&bit)domains.t[i][n++]=domains.t[i][j];
                    domains.n[i]=n;if(++epoch==0){memset(cache,0,sizeof cache);memset(mcache,0,sizeof mcache);epoch=1;}odd=1;isolated_by_moment=1;break;
                }
            }else{*rootpar=parity(ALL,511);odd=*rootpar==1;}
        }
        /* Even root parity: exact natural-support search, not rejection. */
        memset(g,0,82);if(witness(ALL,511,g,odd)){g[81]=0;status=validate(p,g)?"SOLVED":"ERROR";}else if(odd)status="ERROR";
    }else if(!plain)*rootpar=0;
finish:
    for(int i=0;i<9;i++)free(domains.t[i]);
    return status;
}
int main(int argc,char**argv){
    if(argc!=3)return 2;
    int plain=!strcmp(argv[2],"positive");enable_moments=!strcmp(argv[2],"moments");enable_frob=!strcmp(argv[2],"frob")||enable_moments;if(!plain&&!enable_frob&&strcmp(argv[2],"parity"))return 2;
    gen(0,0,0,0);assert(nt==NT);FILE*f=fopen(argv[1],"r");if(!f)return 2;char line[512];
    puts("name,status,seconds,parity,coefficient_calls,cache_hits,frob_calls,frob_decides,contractions,witness_calls,moment_calls,moment_hits,jet_witness,jet_isolate,solution");
    while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;char g[82]={0};int par;double st=now();const char*s=complete(p,g,&par,plain);printf("%s,%s,%.9f,%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%d,%d,%s\n",line,s,now()-st,par,calls,hits,frob_calls,frob_decides,branches,positive_calls,moment_calls,moment_hits,recovered_by_moment,isolated_by_moment,!strcmp(s,"SOLVED")?g:"");fflush(stdout);if(!strcmp(s,"ERROR"))return 1;}
    fclose(f);return 0;
}
