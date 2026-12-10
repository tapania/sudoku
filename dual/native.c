/* Native observable-span sandwich solver. Uses original box/band relations.
 * No explicit ambient tensor, one-sided suffix basis or scalar parity count. */
#define main previous_main
#include "../native_frontier/native_box.c"
#undef main
#define MAX_LAYERS 64
typedef struct { uint16_t p[3]; } Label;
typedef struct { uint32_t id[6]; } State;
typedef struct { State *a; size_t n,cap; } States;
static Label *labels[6];static size_t nl[6];;
static int K=2;
static char models[MAX_LAYERS][82];
static int node_edge_axis(int v,int e){return v<3?e%3:e/3;}
static void append(States *s,State x){if(s->n==s->cap){s->cap=s->cap?2*s->cap:16;s->a=realloc(s->a,s->cap*sizeof *s->a);assert(s->a);}s->a[s->n++]=x;}
static void free_labels(void){for(int i=0;i<6;i++){free(labels[i]);labels[i]=NULL;nl[i]=0;}}
static void setup_labels(void){for(int v=0;v<6;v++){int *e=es[v],s=v/3;labels[v]=alloc(P*T*sizeof(Label));for(int a=0;a<P;a++)if(dom[s][e[0]][a])for(int j=0;j<T;j++){int b=tri[a][j][0],c=tri[a][j][1];if(dom[s][e[1]][b]&&dom[s][e[2]][c])labels[v][nl[v]++]=(Label){{a,b,c}};}}}
static int decode(const char *p,State x,char*g){for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int r=0;r<3;r++)for(int c=0;c<3;c++){unsigned a=part[labels[i][x.id[i]].p[j]][r]&part[labels[3+j][x.id[3+j]].p[i]][c];if(pop(a)!=1)return 0;g[(3*i+r)*9+3*j+c]='1'+__builtin_ctz(a);}g[81]=0;return validate(p,g);}

#include <limits.h>
typedef unsigned __int128 V;
#define M 128
#define CALLCAP 300000000ULL
#define POOLMAX 200000
static uint64_t queries,nodes,leaves,early,rankprunes,envs,peakrows,peakrank,meetgain,acrounds,acremoved,peakkeep;
static int mode,limited;
typedef struct{V p[M];int n;} Basis;
static int hi(V x){uint64_t t=x>>64;return t?127-__builtin_clzll(t):63-__builtin_clzll((uint64_t)x);}
static int lo(V x){uint64_t t=x;return t?__builtin_ctzll(t):64+__builtin_ctzll((uint64_t)(x>>64));}
static int parity(V x){return (__builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64)))&1;}
static V bit(int i){return (V)1<<i;}
static V lowmask(int m){return m==M?~(V)0:bit(m)-1;}
static V reduce(const Basis*b,V x){while(x){int i=hi(x);if(!b->p[i])break;x^=b->p[i];}return x;}
static int add(Basis*b,V x){x=reduce(b,x);if(!x)return 0;b->p[hi(x)]=x;b->n++;return 1;}
static int includes(const Basis*a,const Basis*b){for(int i=0;i<M;i++)if(b->p[i]&&reduce(a,b->p[i]))return 0;return 1;}
static Basis product(Basis a,Basis b){Basis c={0};for(int i=0;i<M;i++)if(a.p[i])for(int j=0;j<M;j++)if(b.p[j])add(&c,a.p[i]&b.p[j]);return c;}
static Basis orth(Basis a,int m){Basis b={0};for(int i=0;i<m;i++)if(!a.p[i]){V x=bit(i);for(int j=0;j<m;j++)if(a.p[j]&&parity(a.p[j]&x))x^=bit(j);add(&b,x);}return b;}
static Basis meet(Basis a,Basis b,int m){Basis c=orth(a,m),d=orth(b,m);for(int i=0;i<m;i++)if(d.p[i])add(&c,d.p[i]);return orth(c,m);}
static unsigned edge_mask(unsigned rest){unsigned e=0;for(int u=0;u<3;u++)for(int v=3;v<6;v++)if((rest>>u&1)&&(rest>>v&1))e|=1u<<(3*u+v-3);return e;}
static int fits_edges(State s,int v,size_t j,unsigned assigned,unsigned e){Label a=labels[v][j];for(int i=0;i<3;i++){int ed=es[v][i],b=v<3?3+ed%3:ed/3;if((assigned>>b&1)&&(e>>ed&1)){int p=labels[b][s.id[b]].p[node_edge_axis(b,ed)];queries++;if(queries>CALLCAP){limited=1;return 0;}if(!hit(a.p[i],p))return 0;}}return 1;}
static int vertex_cover(unsigned c,unsigned e){for(int i=0;i<9;i++)if((e>>i&1)&&!(c>>(i/3)&1)&&!(c>>(3+i%3)&1))return 0;return 1;}
static unsigned cover(unsigned r,unsigned e){unsigned best=0;long double bs=1e300L;for(unsigned c=r;;c=(c-1)&r){if(vertex_cover(c,e)){long double q=1;for(int i=0;i<6;i++)if(c>>i&1)q*=nl[i];if(q<bs||(q==bs&&pop(c)<pop(best))){best=c;bs=q;}}if(!c)break;}return best;}
/* Every label mask encodes compatibility with all current candidate prefixes. */
typedef struct{int m;unsigned rest;V *mask[6];} Batch;
/* Exact necessary support, separately for every prefix coordinate.
 * Collapse each neighbor label's mask into its partition-index mask.
 * Intersect with the OR of all compatible partition masks. */
static void arc_batch(Batch*b){unsigned e=edge_mask(b->rest);int changed;do{changed=0;acrounds++;
 for(int ed=0;ed<9;ed++)if(e>>ed&1)for(int side=0;side<2;side++){
  int u=side?3+ed%3:ed/3,v=side?ed/3:3+ed%3;V avail[P]={0},allow[P]={0};u8 seen[P]={0};int ax=node_edge_axis(u,ed),bx0=node_edge_axis(v,ed);
  for(size_t j=0;j<nl[v];j++)avail[labels[v][j].p[bx0]]|=b->mask[v][j];
  for(size_t j=0;j<nl[u];j++){V old=b->mask[u][j];if(!old)continue;int q=labels[u][j].p[ax];if(!seen[q]){seen[q]=1;for(int a=0;a<A;a++)allow[q]|=avail[adj[q][a]];}V x=old&allow[q];if(x!=old){b->mask[u][j]=x;changed=1;acremoved+=__builtin_popcountll((uint64_t)(old^x))+__builtin_popcountll((uint64_t)((old^x)>>64));}}
 }
 }while(changed);
}
static Basis unary_upper(const Batch*b,State s,unsigned assigned,unsigned remain,unsigned e,V z){Basis x={0};add(&x,z);for(int v=0;v<6&&x.n&&!limited;v++)if(remain>>v&1){Basis y={0};for(size_t j=0;j<nl[v];j++)if((b->mask[v][j]&z)&&fits_edges(s,v,j,assigned,e))add(&y,b->mask[v][j]&z);x=product(x,y);}return x;}
static void walk(const Batch*b,unsigned e,unsigned cv,unsigned assigned,State s,V z,Basis*L,const Basis*U,int prune){nodes++;if(nodes>CALLCAP){limited=1;return;}if(limited||!z)return;if(U&&includes(L,U)){early++;return;}
 if(!cv){leaves++;Basis x=unary_upper(b,s,assigned,b->rest^assigned,e,z);for(int i=0;i<M;i++)if(x.p[i])add(L,x.p[i]);return;}
 if(prune&&assigned){Basis x=unary_upper(b,s,assigned,b->rest^assigned,e,z);if(includes(L,&x)){rankprunes++;return;}}
 int v=-1;for(int i=0;i<6;i++)if(cv>>i&1)if(v<0||nl[i]<nl[v])v=i;
 for(size_t j=0;j<nl[v]&&!limited;j++){V y=z&b->mask[v][j];if(!y||!fits_edges(s,v,j,assigned,e))continue;s.id[v]=j;walk(b,e,cv^(1u<<v),assigned|(1u<<v),s,y,L,U,prune);if(U&&includes(L,U))break;}}
static Basis envelope(const Batch*b,unsigned e){Basis x={0};envs++;walk(b,e,cover(b->rest,e),0,(State){{0}},lowmask(b->m),&x,NULL,0);return x;}
static Basis exact_span(const Batch*b){unsigned e=edge_mask(b->rest);Basis U={0},L={0};for(int i=0;i<b->m;i++)add(&U,bit(i));
 if(mode){U=envelope(b,0);if((mode==2||mode==4||mode==6)&&U.n){int before=U.n;/* Star edge subsets are forests; every relaxation contains the truth. */for(int v=0;v<6&&!limited&&U.n;v++)if(b->rest>>v&1){unsigned f=e&vm(v);if(!f||f==e)continue;Basis a=envelope(b,f);U=meet(U,a,b->m);}meetgain+=before-U.n;}}
 if(mode>=3)L=U; /* Sound upper space is sufficient for capped row representatives. */
 else if(!limited&&U.n)walk(b,e,cover(b->rest,e),0,(State){{0}},lowmask(b->m),&L,mode?&U:NULL,mode!=0);
 if(!limited){assert(includes(&U,&L));if((uint64_t)L.n>peakrank)peakrank=L.n;}return L;}
/* Given the exact column span of candidate-prefix validity, use low-row pivots
 * to retain K disjoint row-basis layers. This avoids any tensor factors. */
static size_t compact_batch(State *a,size_t m,unsigned used){if(mode>=3 && m<=(size_t)K && used!=63)return m;Batch b={.m=(int)m,.rest=63^used};if(m>peakrows)peakrows=m;for(int v=0;v<6;v++)if(b.rest>>v&1){b.mask[v]=alloc(nl[v]*sizeof(V));for(size_t j=0;j<nl[v]&&!limited;j++)for(size_t i=0;i<m;i++)if(fits_edges(a[i],v,j,used,511))b.mask[v][j]|=bit(i);}
 Basis q={0};if(!limited&&mode>=5)arc_batch(&b);if(!limited)q=exact_span(&b);for(int v=0;v<6;v++)free(b.mask[v]);if(limited)return 0;
 V avail=lowmask(m),selected=0;for(int layer=0;layer<K;layer++){V piv[M]={0};for(int j=0;j<M;j++)if(q.p[j]){V x=q.p[j]&avail;while(x){int h=lo(x);if(!piv[h]){piv[h]=x;break;}x^=piv[h];}}V take=0;for(int j=0;j<(int)m;j++)if(piv[j])take|=bit(j);if(!take)break;selected|=take;avail^=take;}
 size_t n=0;for(size_t i=0;i<m;i++)if(selected&bit(i))a[n++]=a[i];if(n>peakkeep)peakkeep=n;return n;}
static int dual_solve(const char*p,char*g){queries=nodes=leaves=early=rankprunes=envs=peakrows=peakrank=meetgain=acrounds=acremoved=peakkeep=0;limited=0;if(!domains(p))return 0;setup_labels();for(int i=0;i<6;i++)if(!nl[i]){free_labels();return 0;}int order[6];for(int i=0;i<6;i++)order[i]=i;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)if(nl[order[j]]<nl[order[i]]){int t=order[i];order[i]=order[j];order[j]=t;}
 States front={0},out={0};append(&front,(State){{0}});unsigned used=0;int result=-1;
 for(int step=0;step<6&&!limited;step++){int v=order[step];State batch[M];size_t n=0;for(size_t i=0;i<front.n&&!limited;i++)for(size_t j=0;j<nl[v]&&!limited;j++)if(fits_edges(front.a[i],v,j,used,511)){State s=front.a[i];s.id[v]=j;batch[n++]=s;if(n==M){n=compact_batch(batch,n,used|(1u<<v));for(size_t q=0;q<n;q++)append(&out,batch[q]);n=0;if(out.n>POOLMAX){limited=1;break;}}}
  if(n&&!limited){n=compact_batch(batch,n,used|(1u<<v));for(size_t q=0;q<n;q++)append(&out,batch[q]);}
  if(limited)break;
  /* Representatives of each disjoint chunk preserve saturated counts by
   * capped addition. Recompact their union when it fits one batch. */
  if(out.n<=M&&out.n)out.n=compact_batch(out.a,out.n,used|(1u<<v));
  if(limited)break;
  free(front.a);front=out;out=(States){0};used|=1u<<v;if(!front.n){result=0;break;}
  if(step==5){result=front.n<(size_t)K?(int)front.n:K;for(int i=0;i<result;i++){assert(decode(p,front.a[i],models[i]));for(int j=0;j<i;j++)assert(strcmp(models[i],models[j]));}if(result)memcpy(g,models[0],82);}}
 free(front.a);free(out.a);free_labels();return limited?-1:result;}
int main(int argc,char**argv){if(argc<2||argc>4)return 2;K=argc>2?atoi(argv[2]):2;mode=argc>3?atoi(argv[3]):2;if(K<1||K>MAX_LAYERS||mode<0||mode>6)return 2;propagate=1;init();FILE*f=fopen(argv[1],"r");if(!f)return 2;puts("name,count,seconds,queries,nodes,leaves,early,rankprunes,envelopes,peakrows,peakrank,meetgain,acrounds,acremoved,peakkeep,solution,witnesses");char line[512];while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;char g[82]={0};double start=now();int r=dual_solve(p,g);printf("%s,%d,%.9f,%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%s,",line,r,now()-start,queries,nodes,leaves,early,rankprunes,envs,peakrows,peakrank,meetgain,acrounds,acremoved,peakkeep,g);for(int i=0;i<r;i++){if(i)putchar(':');fputs(models[i],stdout);}puts("");fflush(stdout);}fclose(f);return 0;}
