/* Exact-integer random-phase conditional vectors, using the existing rank-42
 * solver as a local library. No solution enumeration or SAT fallback. */
#define main old_native_main
#if __has_include("../native_frontier/native_box.c")
#include "../native_frontier/native_box.c"
#else
#include "../shtuka_next/native_box.c"
#endif
#undef main
#include <gmp.h>
typedef __uint128_t u128;
typedef struct {int a,t,q[3];} Label;
static Label *labels[6]; static int nl[6],fixed[3];
static int ps[32],np,curprime;static u8 *cache[32];static int cranks[32][9];
static u64 phase_seed,probes_used,envcalls;static u128 max_bound;static int max_primes,certified_tree;
static u64 mix(u64 x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
static int isprime(int p){for(int i=2;i*i<=p;i++)if(!(p%i))return 0;return p>1;}
static void tables(int p){if(p==curprime&&iroot)return;for(int a=0;a<P;a++)for(int j=0;j<A;j++){int b=adj[a][j];if(sm[a][b]!=1)sm[a][b]=(u8)(p-1);}fieldp=curprime=p;iroot=0;for(int i=1;i<p;i++)if(i*i%p==p-1){iroot=i;break;}assert(iroot);for(int a=0;a<p;a++)for(int b=0;b<p;b++){at[a][b]=(a+b)%p;st[a][b]=(a+p-b)%p;mt[a][b]=a*b%p;if(mt[a][b]==1)inv[a]=b;}}
static void setup_prime(int k){tables(ps[k]);if(!cache[k]){for(int e=0;e<9;e++){ranks[e]=factor_signed(e);assert(ranks[e]>0);}cache[k]=alloc(sizeof bv);memcpy(cache[k],bv,sizeof bv);memcpy(cranks[k],ranks,sizeof ranks);}else{memcpy(bv,cache[k],sizeof bv);memcpy(ranks,cranks[k],sizeof ranks);}}
static int active(int v,int i){if(v<3)return fixed[v]<0||fixed[v]==i;for(int b=0;b<3;b++)if(fixed[b]>=0&&!hit(labels[b][fixed[b]].q[v-3],labels[v][i].q[b]))return 0;return 1;}
static void getlabels(void){for(int v=0;v<6;v++){nl[v]=0;int s=v/3,*e=es[v];for(int a=0;a<P;a++)if(dom[s][e[0]][a])for(int t=0;t<T;t++){int b=tri[a][t][0],c=tri[a][t][1];if(dom[s][e[1]][b]&&dom[s][e[2]][c])labels[v][nl[v]++]=(Label){a,t,{a,b,c}};}}}
/* Tree upper bounds. The dropped box constraints are relaxed, not approximated.
 * Message is indexed by the original partition on the parent's end of the edge. */
static int tree[6][6];
static u128 *tree_message(int v,int parent){u128 *ch[6]={0};for(int w=0;w<6;w++)if(tree[v][w]&&w!=parent)ch[w]=tree_message(w,v);u128 *agg=alloc(P*sizeof *agg),*res=alloc(P*sizeof *res);int slot=v<3?parent-3:parent;
 for(int i=0;i<nl[v];i++)if(active(v,i)){Label l=labels[v][i];u128 a=1;for(int w=(v<3?3:0);w<(v<3?6:3);w++)if(ch[w])a*=ch[w][l.q[w%3]];agg[l.q[slot]]+=a;}
 for(int a=0;a<P;a++)if(agg[a])for(int j=0;j<A;j++)res[adj[a][j]]+=agg[a];
 for(int w=0;w<6;w++){free(ch[w]);}free(agg);return res;}
static u128 bound(int target,u128 *ub){for(int i=0;i<nl[target];i++)ub[i]=~(u128)0;/* Nine double-star spanning trees: central band and stack. */
 for(int b=0;b<3;b++)for(int s=3;s<6;s++){memset(tree,0,sizeof tree);for(int j=3;j<6;j++)tree[b][j]=tree[j][b]=1;for(int j=0;j<3;j++)tree[s][j]=tree[j][s]=1;u128 *ch[6]={0};for(int w=0;w<6;w++)if(tree[target][w])ch[w]=tree_message(w,target);for(int i=0;i<nl[target];i++){u128 x=1;Label l=labels[target][i];for(int w=3;w<6;w++)if(ch[w])x*=ch[w][l.q[w-3]];if(x<ub[i])ub[i]=x;}for(int w=0;w<6;w++)free(ch[w]);}
 u128 m=0,total=0;for(int i=0;i<nl[target];i++){if(ub[i]>m)m=ub[i];total+=ub[i];}if(total==1)certified_tree++;return m;}
/* Only two exact conjugate environments per prime; extract every target
 * amplitude with shared first-partition contraction. */
static int vector(int target,int conj,u64 seed,u8 *out){Tensor ts[6]={{0}};u64 terms=0;for(int v=0;v<6;v++)if(v!=target){if(v<3&&fixed[v]>=0){ts[v]=outer(v,ranks,labels[v][fixed[v]].q,1);continue;}memset(signs[v],0,sizeof signs[v]);for(int i=0;i<nl[v];i++)if(active(v,i)){Label l=labels[v][i];int z=mix(seed^((u64)v<<32)^((u64)l.a*T+l.t))&3;u8 a[4]={1,(u8)(conj?fieldp-iroot:iroot),(u8)(fieldp-1),(u8)(conj?iroot:fieldp-iroot)};signs[v][l.a][l.t]=a[z];}ts[v]=build(v,ranks,&terms);}
 Tensor env;u64 co,pk;int gc=0;envcalls++;int ok=net(ts,target,&env,&co,&pk,&gc);for(int v=0;v<6;v++)kill(&ts[v]);if(!ok)return 0;int *e=es[target],a=ranks[e[0]],b=ranks[e[1]],c=ranks[e[2]];u8 *tmp=alloc((size_t)b*c),*tmp2=alloc(c);int last=-1;
 for(int i=0;i<nl[target];i++){Label l=labels[target][i];if(last!=l.a){last=l.a;memset(tmp,0,(size_t)b*c);for(int j=0;j<a;j++)if(bv[0][e[0]][last][j])for(int k=0;k<b*c;k++)tmp[k]=plus(tmp[k],mt[bv[0][e[0]][last][j]][env.x[j*b*c+k]]);}memset(tmp2,0,c);for(int k=0;k<b;k++)if(bv[0][e[1]][l.q[1]][k])for(int z=0;z<c;z++)tmp2[z]=plus(tmp2[z],mt[bv[0][e[1]][l.q[1]][k]][tmp[k*c+z]]);u8 x=0;for(int j=0;j<c;j++)x=plus(x,mt[tmp2[j]][bv[0][e[2]][l.q[2]][j]]);out[i]=x;}
 free(tmp);free(tmp2);kill(&env);return 1;}
static u128 crt(u128 x,u128 m,int r,int p){int delta=(r+p-(int)(x%p))%p;return x+m*mt[delta][inv[(int)(m%p)]];}
static void set128(mpz_t z,u128 a){u64 w[2]={(u64)a,(u64)(a>>64)};mpz_import(z,2,-1,sizeof(u64),0,0,w);}
static void print128(u128 a){char b[50];int i=0;do{b[i++]='0'+a%10;a/=10;}while(a);while(i)putchar(b[--i]);}
static int choose(int target,int K,gmp_randstate_t rs,int dump,u64 seed0){int n=nl[target];u128 *ub=alloc(n*sizeof *ub);u128 B=bound(target,ub);if(B>max_bound)max_bound=B;if(!B){free(ub);return -2;}u128 modulus=1;int k=0;while(modulus<=2*B){assert(k<np);modulus*=ps[k++];}if(k>max_primes)max_primes=k;
 mpz_t *w=alloc(n*sizeof *w);for(int i=0;i<n;i++)mpz_init(w[i]);mpz_t total,z,tmp;mpz_inits(total,z,tmp,NULL);u128 *re=alloc(n*sizeof *re),*im=alloc(n*sizeof *im);u8 *ap=alloc(n),*am=alloc(n);int answer=-1;
 for(int q=0;q<K;q++){u64 seed=dump?seed0:mix(seed0+(u64)q);u128 M=1;memset(re,0,n*sizeof *re);memset(im,0,n*sizeof *im);for(int j=0;j<k;j++){setup_prime(j);if(!vector(target,0,seed,ap)||!vector(target,1,seed,am))goto end;int p=fieldp;for(int i=0;i<n;i++){int a=mt[at[ap[i]][am[i]]][inv[2]],b=mt[st[ap[i]][am[i]]][inv[2*iroot%p]];re[i]=crt(re[i],M,a,p);im[i]=crt(im[i],M,b,p);}M*=p;}
  probes_used++;for(int i=0;i<n;i++){u128 a=re[i]>M/2?M-re[i]:re[i],b=im[i]>M/2?M-im[i]:im[i];assert(a<=ub[i]&&b<=ub[i]);if(dump){printf("%d,%d,%d,%d,",target,labels[target][i].q[0],labels[target][i].q[1],labels[target][i].q[2]);if(re[i]>M/2)putchar('-');print128(a);putchar(',');if(im[i]>M/2)putchar('-');print128(b);putchar('\n');}set128(z,a);mpz_mul(z,z,z);set128(tmp,b);mpz_addmul(z,tmp,tmp);mpz_add(w[i],w[i],z);mpz_add(total,total,z);}}
 if(dump){answer=0;goto end;}if(!mpz_sgn(total)){answer=-3;goto end;}mpz_urandomm(z,rs,total);for(int i=0;i<n;i++){if(mpz_cmp(z,w[i])<0){answer=i;break;}mpz_sub(z,z,w[i]);}assert(answer>=0);
 end:for(int i=0;i<n;i++)mpz_clear(w[i]);mpz_clears(total,z,tmp,NULL);free(w);free(ub);free(re);free(im);free(ap);free(am);return answer;}
static int sample(const char*p,char*g,int K,gmp_randstate_t rs,u64 seed){for(int b=0;b<3;b++)fixed[b]=-1;for(int b=0;b<3;b++){int v=choose(b,K,rs,0,mix(seed^b));if(v<0)return v;fixed[b]=v;}int col[3];mpz_t z;mpz_init(z);for(int v=3;v<6;v++){int n=0;for(int i=0;i<nl[v];i++)n+=active(v,i);assert(n);mpz_set_ui(z,n);mpz_urandomm(z,rs,z);unsigned q=mpz_get_ui(z);col[v-3]=-1;for(int i=0;i<nl[v];i++)if(active(v,i)&&q--==0){col[v-3]=i;break;}assert(col[v-3]>=0);}mpz_clear(z);
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int r=0;r<3;r++)for(int c=0;c<3;c++){unsigned x=part[labels[i][fixed[i]].q[j]][r]&part[labels[j+3][col[j]].q[i]][c];assert(pop(x)==1);g[(3*i+r)*9+3*j+c]='1'+__builtin_ctz(x);}
 g[81]=0;assert(validate(p,g));return 1;}

#ifndef SHTUKA_NO_SAMPLE_MAIN
int main(int argc,char **argv){if(argc<4||argc>5){fprintf(stderr,"usage: sample puzzles.tsv draws K [seed], draws=0 dumps band-0 amplitudes\n");return 2;}int draws=atoi(argv[2]),K=atoi(argv[3]);if(draws<0||K<1)return 2;phase_seed=argc==5?strtoull(argv[4],0,10):737;prime_mode=phase_mode=propagate=1;fieldp=241;init();curprime=241;for(int p=251;p>=5;p--)if(p%4==1&&isprime(p))ps[np++]=p;for(int v=0;v<6;v++)labels[v]=alloc(P*T*sizeof(Label));FILE*f=fopen(argv[1],"r");if(!f)return 2;gmp_randstate_t rs;gmp_randinit_mt(rs);gmp_randseed_ui(rs,(unsigned long)(phase_seed^0xa5a5a5a5));char line[512];if(draws)puts("name,draw,status,seconds,probes,envcalls,max_conditional_bound,max_primes,tree_singleton,solution");else puts("band,p0,p1,p2,real,imag");while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;int ok=domains(p);if(ok)getlabels();for(int j=0;j<np;j++){free(cache[j]);cache[j]=0;}for(int b=0;b<3;b++)fixed[b]=-1;if(!draws){if(ok){int q=choose(0,1,rs,1,phase_seed);if(q<0)return 3;}continue;}for(int i=0;i<draws;i++){char g[82]={0};double t=now();probes_used=envcalls=0;max_bound=0;max_primes=certified_tree=0;int status=ok?sample(p,g,K,rs,mix(phase_seed+i)):-2;printf("%s,%d,%d,%.9f,%"PRIu64",%"PRIu64",",line,i,status,now()-t,probes_used,envcalls);print128(max_bound);printf(",%d,%d,%s\n",max_primes,certified_tree,g);fflush(stdout);}}for(int j=0;j<np;j++)free(cache[j]);for(int i=0;i<6;i++)free(labels[i]);gmp_randclear(rs);fclose(f);return 0;}

#endif
