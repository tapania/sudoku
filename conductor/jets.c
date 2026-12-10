/* Frozen-graph parity multiplicity ablation; requires unique-solution promise. */
#define main old_solver_main
#include "fusion_solver.c"
#undef main
static unsigned coords(Mask *basis,Mask x){unsigned y=0;int idx=0;for(int h=80;h>=0;h--)if(basis[h]){if(x>>h&1){x^=basis[h];y|=1u<<idx;}idx++;}assert(!x);return y;}
static int jet(State *s,int i,int j,int a,int b,int *rank_out,int *order_out,int *top_out){
    Mask basis[81]={0},bases[9]={0};int order=0,orders[9]={0};*top_out=-1;
    for(int k=0;k<9;k++)if(k!=i&&k!=j){
        Word *p=row(s,i,k,a),*q=row(s,j,k,b);int n=0;Mask base=0,xor=0;
        for(int w=0;w<s->w[k];w++){Word z=p[w]&q[w];while(z){int c=64*w+__builtin_ctzll(z);z&=z-1;Mask t=s->t[k][c];xor^=t;if(!n)base=t;else insert(basis,t^base);n++;}}
        assert(n>0);bases[k]=base;
        if(n&1)continue;
        order++;orders[k]++;
        if(xor)continue;
        order++;orders[k]++;
        /* Second-order moment parity, including the diagonal (already zero). */
        Mask moment[81]={0};
        for(int w=0;w<s->w[k];w++){Word z=p[w]&q[w];while(z){int c=64*w+__builtin_ctzll(z);z&=z-1;Mask t=s->t[k][c],u=t;while(u){int h=hi(u);u^=(Mask)1<<h;moment[h]^=t;}}}
        int any=0;for(int h=0;h<81;h++)any|=!!moment[h];if(!any){order++;orders[k]++;}
    }
    int rank=0;for(int h=0;h<81;h++)rank+=!!basis[h];*rank_out=rank;*order_out=order;
    if(rank==order&&rank<=12){unsigned N=1u<<rank;unsigned char prod[4096]={1},next[4096],coeff[4096],counts[4096]={1},newcounts[4096];Mask target=ALL^s->t[i][a]^s->t[j][b];
        for(int k=0;k<9;k++)if(k!=i&&k!=j){target^=bases[k];memset(coeff,0,N);memset(next,0,N);memset(newcounts,0,N);Word *p=row(s,i,k,a),*q=row(s,j,k,b);
            for(int w=0;w<s->w[k];w++){Word z=p[w]&q[w];while(z){int c=64*w+__builtin_ctzll(z);z&=z-1;unsigned v=coords(basis,s->t[k][c]^bases[k]);coeff[v]^=1;
                for(unsigned u=0;u<N;u++)if(counts[u]){unsigned x=u^v;unsigned n=newcounts[x]+counts[u];newcounts[x]=n>2?2:n;}}}
            memcpy(counts,newcounts,N);
            for(int h=0;h<rank;h++)for(unsigned u=0;u<N;u++)if(!(u>>h&1))coeff[u]^=coeff[u|1u<<h];
            for(unsigned u=0;u<N;u++)if(prod[u])for(unsigned v=0;v<N;v++)if(coeff[v]&&__builtin_popcount(v)==orders[k]&&!(u&v))next[u|v]^=1;
            memcpy(prod,next,N);
        }
        unsigned z=coords(basis,target);*top_out=prod[N-1];assert(*top_out==(counts[z]&1)); /* valid only under uniqueness; independent saturated count check */
        assert(counts[z]<2);return !*top_out;
    }
    return order>rank;
}
static void study(State *s,const char *name){long long tested=0,rejected=0,afterfused=0,newrej=0;int maxdiff=-100;long long equal=0,topzero=0;int maxeqrank=0;
    for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)for(int a=0;a<s->n[i];a++){
        Word *p=row(s,i,j,a);for(int w=0;w<s->w[j];w++){Word z=p[w];while(z){int b=64*w+__builtin_ctzll(z);z&=z-1;
            if(!supported(s,i,j,a,b,3))continue;
            tested++;int rank,ord,top,rej=jet(s,i,j,a,b,&rank,&ord,&top);rejected+=rej;topzero+=(top==0);if(ord==rank){equal++;if(rank>maxeqrank)maxeqrank=rank;}if(ord-rank>maxdiff)maxdiff=ord-rank;
            long long nf=0;if(!fused_partition(s,i,j,a,b,&nf))continue;afterfused++;newrej+=rej;
        }}
    }printf("%s,%lld,%lld,%lld,%lld,%d,%lld,%d,%lld\n",name,tested,rejected,afterfused,newrej,maxdiff,equal,maxeqrank,topzero);fflush(stdout);
}
int main(int argc,char **argv){if(argc!=2)return 2;gen(0,0,0,0);FILE *f=fopen(argv[1],"r");if(!f)return 2;char line[512];puts("name,after_affine,jet_reject,after_fused,additional_jet_reject,max_order_minus_rank,equal,max_equal_rank,leading_top_zero");
    while(fgets(line,sizeof line,f)){char *p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;
        State s={0};Mask clues[9]={0},used=0;for(int c=0;c<81;c++)if(p[c]>='1'&&p[c]<='9'){Mask x=(Mask)1<<c;clues[p[c]-'1']|=x;used|=x;}
        for(int i=0;i<9;i++){s.t[i]=malloc(NT*sizeof(Mask));if(!s.t[i])return 2;for(int j=0;j<nt;j++)if((templates[j]&used)==clues[i])s.t[i][s.n[i]++]=templates[j];}
        if(unary(&s)){int n=0;for(int i=0;i<9;i++)n+=s.n[i];if(n>9&&build(&s))study(&s,line);}
        free_rel(&s);for(int i=0;i<9;i++)free(s.t[i]);
    }fclose(f);return 0;}
