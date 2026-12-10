/* Matched-pair fourth-root phase oracle. Reuses native box factors; does NOT
 * enumerate global solutions. A local pair is two compatible band/stack
 * triples, assigned one phase. Identity matching is fixed, not optimized. */
#define main native_main
#include "native_box.c"
#undef main
#define PAIR_CAP 50000000ULL
#define VECTOR_CAP 5000000ULL

typedef struct {int p[3],id;} Choice;
typedef struct {int g,na,nb,nr,nc;unsigned rm,cm;Choice *a,*b;u8 *av,*bv_;size_t *ra,*ca;Tensor t;u64 pairs;} Group;
static u64 seed_;
static u64 mix(u64 z){z+=0x9e3779b97f4a7c15ULL;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static u8 wphase(int g,int a,int b){u64 label=((u64)g<<34)|((u64)a<<17)|(u64)b;int q=mix(seed_^label)&3;u8 ws[4]={1,(u8)(conjugate_mode?fieldp-iroot:iroot),(u8)(fieldp-1),(u8)(conjugate_mode?iroot:fieldp-iroot)};return ws[q];}
static Choice *choices(int v,int *n){int s=v/3,*e=es[v];Choice *a=alloc(P*T*sizeof *a);*n=0;for(int i=0;i<P;i++)if(dom[s][e[0]][i])for(int j=0;j<T;j++){int b=tri[i][j][0],c=tri[i][j][1];if(dom[s][e[1]][b]&&dom[s][e[2]][c])a[(*n)++]=(Choice){{i,b,c},i*T+j};}return a;}
static u8 *vectors(Choice *a,int n,int v,int skip,int dim){u8 *x=alloc((size_t)n*dim);int s=v/3,e0=0,e1=0,j0=0,j1=0;for(int i=0,j=0;i<3;i++)if(i!=skip){if(!j){e0=es[v][i];j0=i;}else{e1=es[v][i];j1=i;}j++;}int r=ranks[e0],c=ranks[e1];assert(r*c==dim);for(int i=0;i<n;i++)for(int j=0;j<r;j++)for(int k=0;k<c;k++)x[(size_t)i*dim+j*c+k]=mt[bv[s][e0][a[i].p[j0]][j]][bv[s][e1][a[i].p[j1]][k]];return x;}
static void freegroup(Group *g){free(g->a);free(g->b);free(g->av);free(g->bv_);free(g->ra);free(g->ca);kill(&g->t);}
static u8 coefficient(Group *g,int a,int b){return mt[sm[g->a[a].p[g->g]][g->b[b].p[g->g]]][wphase(g->g,g->a[a].id,g->b[b].id)];}
static void addterm(Group *g,int a,int b,u8 w){u8 *x=g->av+(size_t)a*g->nr,*y=g->bv_+(size_t)b*g->nc;for(int i=0;i<g->nr;i++)if(x[i]){u8 *tab=mt[mt[w][x[i]]];for(int j=0;j<g->nc;j++)g->t.x[g->ra[i]+g->ca[j]]=plus(g->t.x[g->ra[i]+g->ca[j]],tab[y[j]]);}}
static int buildgroup(Group *g,int id,u64 *work){g->g=id;g->a=choices(id,&g->na);g->b=choices(id+3,&g->nb);unsigned in=1u<<(4*id);g->rm=vm(id)^in;g->cm=vm(id+3)^in;g->nr=(int)size(g->rm,ranks);g->nc=(int)size(g->cm,ranks);u64 n=(u64)g->nr*g->nc;
 if((u64)g->na*g->nb>PAIR_CAP||n>VECTOR_CAP||(u64)g->na*g->nr>VECTOR_CAP||(u64)g->nb*g->nc>VECTOR_CAP)return 0;
 g->t=make(g->rm|g->cm,ranks);g->ra=offset(g->t,g->rm,ranks);g->ca=offset(g->t,g->cm,ranks);g->av=vectors(g->a,g->na,id,id,g->nr);g->bv_=vectors(g->b,g->nb,id+3,id,g->nc);
 for(int a=0;a<g->na;a++)for(int b=0;b<g->nb;b++){u8 c=coefficient(g,a,b);if(!c)continue;if(*work+n>PAIR_CAP)return 0;*work+=n;g->pairs++;addterm(g,a,b,c);}
 return 1;}
static u8 inner(Group *g,int a,int b,Tensor env){u8 *x=g->av+(size_t)a*g->nr,*y=g->bv_+(size_t)b*g->nc,z=0;for(int i=0;i<g->nr;i++)if(x[i]){u8 q=0;for(int j=0;j<g->nc;j++)q=plus(q,mt[y[j]][env.x[g->ra[i]+g->ca[j]]]);z=plus(z,mt[x[i]][q]);}return z;}
static int solve_pair(const char *p,char *out,u64 *work,u64 *cost,u64 *npairs){if(!domains(p))return -2;for(int e=0;e<9;e++)if(!(ranks[e]=factor_signed(e)))return -2;Group g[3]={{0}};int val=-1,rs[3][3],cs[3][3];for(int i=0;i<3;i++)if(!buildgroup(g+i,i,work))goto done;for(int i=0;i<3;i++)*npairs+=g[i].pairs;
 unsigned a=g[0].t.mask,b=g[1].t.mask,c=g[2].t.mask;*cost=size(a|b,ranks)+size(c,ranks);if(*cost>CAP||size(c,ranks)>MEMCAP)goto done;
 Tensor q=contract(g[0].t,g[1].t,ranks),root=contract(q,g[2].t,ranks);kill(&q);val=root.x[0];kill(&root);if(!val)goto done;
 for(int i=0;i<3;i++){Tensor env=contract(g[(i+1)%3].t,g[(i+2)%3].t,ranks);Group *h=g+i;int found=0;for(int j=0;j<h->na&&!found;j++)for(int k=0;k<h->nb;k++){u8 w=coefficient(h,j,k);if(w&&inner(h,j,k,env)){memcpy(rs[i],h->a[j].p,sizeof rs[i]);memcpy(cs[i],h->b[k].p,sizeof cs[i]);memset(h->t.x,0,h->t.n);addterm(h,j,k,w);found=1;break;}}kill(&env);assert(found);}
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int r=0;r<3;r++)for(int c_=0;c_<3;c_++){unsigned x=part[rs[i][j]][r]&part[cs[j][i]][c_];assert(pop(x)==1);out[(3*i+r)*9+3*j+c_]='1'+__builtin_ctz(x);}
 out[81]=0;assert(validate(p,out));
 done:for(int i=0;i<3;i++)freegroup(g+i);return val;}
int main(int argc,char **argv){if(argc<2||argc>4)return 2;prime_mode=phase_mode=propagate=1;fieldp=241;conjugate_mode=argc>=3&&!strcmp(argv[2],"conj");seed_=argc==4?strtoull(argv[3],NULL,10):737;for(int i=1;i<fieldp;i++)if(i*i%fieldp==fieldp-1){iroot=i;break;}assert(iroot);init();FILE *f=fopen(argv[1],"r");if(!f)return 2;puts("name,value,seconds,pairwork,cost,pairs,solution");char line[512];while(fgets(line,sizeof line,f)){char *p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81||strspn(p,".0123456789")!=81)return 2;char out[82]={0};u64 w=0,c=0,np=0;double t=now();int v=solve_pair(p,out,&w,&c,&np);printf("%s,%d,%.9f,%"PRIu64",%"PRIu64",%"PRIu64",%s\n",line,v,now()-t,w,c,np,out);fflush(stdout);}fclose(f);return 0;}
