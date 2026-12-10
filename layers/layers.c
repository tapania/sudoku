/* Saturated-count representative contraction over GF(2), no parity inference. */
#define main previous_main
#include "native_box.c"
#undef main
#include <math.h>
#define MAX_LAYERS 64
#define DIM_LIMIT 3000000ULL
#define BYTE_LIMIT (192ULL<<20)
#define WORK_LIMIT 30000000ULL
#define XOR_LIMIT 300000000ULL
#define ENUM_LIMIT 300000000ULL

typedef struct { uint16_t p[3]; } Label;
typedef struct { uint32_t id[6]; } State;
typedef struct { State *a; size_t n,cap; } States;
static Label *labels[6];static size_t nl[6];static u64 vec[2][9][P];
static u64 attempts,compatible,discarded,xorwords,enumsteps,peakdim,peakstates,peakbytes;
static int K=2;
static char models[MAX_LAYERS][82];
static int node_edge_axis(int v,int e){return v<3?e%3:e/3;}
static void append(States *s,State x){if(s->n==s->cap){s->cap=s->cap?2*s->cap:16;s->a=realloc(s->a,s->cap*sizeof *s->a);assert(s->a);}s->a[s->n++]=x;}
static void free_labels(void){for(int i=0;i<6;i++){free(labels[i]);labels[i]=NULL;nl[i]=0;}}
static void setup_labels(void){for(int v=0;v<6;v++){int *e=es[v],s=v/3;labels[v]=alloc(P*T*sizeof(Label));for(int a=0;a<P;a++)if(dom[s][e[0]][a])for(int j=0;j<T;j++){int b=tri[a][j][0],c=tri[a][j][1];if(dom[s][e[1]][b]&&dom[s][e[2]][c])labels[v][nl[v]++]=(Label){{a,b,c}};}}}
static u64 cutdim(unsigned edges){u64 d=1;for(int e=0;e<9;e++)if(edges>>e&1)d*=ranks[e];return d;}
static int order2[6],temporder[6];static double bestscore;
static void choose(unsigned todo,unsigned edges,int step,double states,double score){if(!todo){if(score<bestscore){bestscore=score;memcpy(order2,temporder,sizeof order2);}return;}for(int v=0;v<6;v++)if(todo>>v&1){unsigned f=edges^vm(v);double d=(double)cutdim(f);double count=states*nl[v];double work=count*(1+d/64.);/* Estimate only; no effect on correctness. */if(d>DIM_LIMIT)work*=1e6;temporder[step]=v;choose(todo^(1u<<v),f,step+1,fmin(count,K*d),score+work);}}
/* A pure tensor is the Kronecker product of the original boundary vectors.
 * Enumerate its nonzero coordinates, with a work cap. */
static int fill(u64 *row,const u64 *vs,const size_t *str,int n,size_t pos){if(n==0){row[pos/64]|=1ULL<<(pos%64);return 1;}for(u64 z=*vs;z;z&=z-1){if(++enumsteps>ENUM_LIMIT)return 0;if(!fill(row,vs+1,str+1,n-1,pos+(size_t)__builtin_ctzll(z)*(*str)))return 0;}return 1;}
static int row_for(State x,unsigned used,unsigned f,u64 *row){u64 vs[9];size_t str[9];int n=0;size_t d=1;for(int e=8;e>=0;e--)if(f>>e&1){int a=e/3,b=3+e%3,v=(used>>a&1)?a:b;int s=v/3,p=labels[v][x.id[v]].p[node_edge_axis(v,e)];vs[n]=vec[s][e][p];str[n++]=d;d*=ranks[e];}return fill(row,vs,str,n,0);}
static int fits(State x,int v,size_t j,unsigned used){int *e=es[v];Label a=labels[v][j];for(int i=0;i<3;i++){int b=v<3?3+e[i]%3:e[i]/3;if(used>>b&1){int p=labels[b][x.id[b]].p[node_edge_axis(b,e[i])];if(!hit(a.p[i],p))return 0;}}return 1;}
static int decode(const char *p,State x,char*g){for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int r=0;r<3;r++)for(int c=0;c<3;c++){unsigned a=part[labels[i][x.id[i]].p[j]][r]&part[labels[3+j][x.id[3+j]].p[i]][c];if(pop(a)!=1)return 0;g[(3*i+r)*9+3*j+c]='1'+__builtin_ctz(a);}g[81]=0;return validate(p,g);}
#include "closure.inc"
/* Return 0..K, or -1 LIMIT. Different rows are different partial assignments,
 * even when their boundary vectors agree. A layer is a basis of its residual
 * input, built greedily by first-independent insertion. */
static int solve_layers(const char *p,char*g){attempts=compatible=discarded=xorwords=enumsteps=peakdim=peakstates=peakbytes=0;memset(ranks,0,sizeof ranks);if(!domains(p))return 0;for(int e=0;e<9;e++){ranks[e]=factor_box(e);if(!ranks[e])return 0;for(int s=0;s<2;s++)for(int a=0;a<P;a++){u64 x=0;for(int i=0;i<ranks[e];i++)if(bv[s][e][a][i])x|=1ULL<<i;vec[s][e][a]=x;}}setup_labels();for(int i=0;i<6;i++)if(!nl[i]){free_labels();return 0;}if(!rank_closure()){free_labels();return 0;}bestscore=1e300;choose(63,0,0,1.,0.);States old={0},next={0};append(&old,(State){{0}});unsigned used=0,f=0;int result=-1;
 for(int step=0;step<6;step++){int v=order2[step];f^=vm(v);u64 d=cutdim(f);if(d>peakdim)peakdim=d;if(d>DIM_LIMIT||d*K*sizeof(u64*)>BYTE_LIMIT)goto done;size_t words=(d+63)/64;u64 **piv=alloc(d*K*sizeof *piv),*raw=alloc(words*sizeof *raw),*row=alloc(words*sizeof *row);size_t memory=d*K*sizeof *piv+2*words*sizeof *raw;int ok=1;
  for(size_t i=0;i<old.n&&ok&&(step!=5||next.n<(size_t)K);i++)for(size_t j=0;j<nl[v];j++){if(++attempts>WORK_LIMIT){ok=0;break;}State s=old.a[i];if(!fits(s,v,j,used))continue;compatible++;s.id[v]=j;memset(raw,0,words*sizeof *raw);if(!row_for(s,used|(1u<<v),f,raw)){ok=0;break;}int added=0;
   for(int layer=0;layer<K&&!added&&ok;layer++){memcpy(row,raw,words*sizeof *row);for(int w=(int)words-1;w>=0;){if(!row[w]){w--;continue;}size_t h=(size_t)w*64+63-__builtin_clzll(row[w]);assert(h<d);u64 **q=&piv[(size_t)layer*d+h];if(!*q){if(memory+words*sizeof *row>BYTE_LIMIT){ok=0;break;}*q=alloc(words*sizeof *row);memcpy(*q,row,words*sizeof *row);memory+=words*sizeof *row;append(&next,s);added=1;break;}if((xorwords+=(u64)w+1)>XOR_LIMIT){ok=0;break;}for(int z=0;z<=w;z++)row[z]^=(*q)[z];}}
   if(ok&&!added)discarded++;
   if(step==5&&next.n==(size_t)K)break;
  }
  if(memory>peakbytes)peakbytes=memory;
  if(next.n>peakstates)peakstates=next.n;
  for(size_t j=0;j<d*K;j++){free(piv[j]);}
  free(piv);free(raw);free(row);
  if(!ok)goto done;
  free(old.a);old=next;next=(States){0};used|=1u<<v;if(!old.n){result=0;goto done;}
 }
 result=(int)old.n;assert(result<=K);if(result){for(size_t j=0;j<old.n;j++){assert(decode(p,old.a[j],models[j]));for(size_t i=0;i<j;i++)assert(strcmp(models[i],models[j]));}memcpy(g,models[0],82);}
 done:free(old.a);free(next.a);free_labels();return result;
}
#ifndef LAYERS_MAIN
#define LAYERS_MAIN main
#endif
int LAYERS_MAIN(int argc,char **argv){if(argc<2||argc>4)return 2;if(argc>2)K=atoi(argv[2]);if(K<1||K>MAX_LAYERS)return 2;propagate=1;cycle_mode=argc>3&&strstr(argv[3],"cycle")!=NULL;closure_mode=argc>3&&strstr(argv[3],"pair")?2:argc>3&&strstr(argv[3],"local")?1:0;double t=now();init();fprintf(stderr,"precompute %.6f s\n",now()-t);FILE*f=fopen(argv[1],"r");if(!f)return 2;puts("name,count,seconds,attempts,compatible,discarded,xorwords,enumsteps,peakdim,peakstates,peakbytes,ranksum,localrounds,localremoved,pairremoved,closure_skip,solution,witnesses");char line[512];while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;char g[82]={0};localrounds=localremoved=pairremoved=closure_skip=0;double s=now();int v=solve_layers(p,g);int sum=0;for(int i=0;i<9;i++)sum+=ranks[i];printf("%s,%d,%.9f,%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%"PRIu64",%d,%d,%d,%d,%d,%s,",line,v,now()-s,attempts,compatible,discarded,xorwords,enumsteps,peakdim,peakstates,peakbytes,sum,localrounds,localremoved,pairremoved,closure_skip,g);for(int j=0;j<v;j++){if(j)putchar(':');fputs(models[j],stdout);}putchar('\n');fflush(stdout);}fclose(f);return 0;}
