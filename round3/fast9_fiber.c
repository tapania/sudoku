/* Exact-cover support masks. All reductions preserve the full solution set.
 * Band matching: project digit placements onto the six permutations of three
 * rows (or columns), retain precisely supported triads. */
#include <stdint.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#if defined(__AVX512BW__)
#include <immintrin.h>
#define VECT9 1
#endif
#define FULL 511u
#define DONE 512u
#define COLUMNS 324
#define ROWS 729
typedef struct { uint16_t c[4],bit[4]; } Row9;
static Row9 rows9[ROWS];
static uint16_t incident9[COLUMNS][9];
static uint8_t proj[2][512],dirty_axis[512][9];
static uint16_t expand[2][8], band_support[512], perm_support[64];
static uint8_t perm_allowed[512];
static const uint16_t box_exclusive[9]={432,360,216,390,325,195,54,45,27};
static const unsigned perm9[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
static uint8_t band_boxes[54][3],band_digits[54],band_axis[54];
static uint64_t dirty9[COLUMNS];
static int initialized9;
#ifdef VECT9
static uint16_t eliminate9[ROWS][352];
#endif
typedef struct { uint16_t mask[352]; unsigned char grid[81],config[54],total[6]; uint16_t pending; } State9;
typedef struct { uint16_t items[COLUMNS]; unsigned head,tail; uint64_t dirty; } Queue9;
typedef struct { unsigned limit, count; unsigned char *solutions; uint64_t nodes,deleted,triads; int mode,jmode; uint64_t qcalls,qhits; } Solve9;
static unsigned low9(unsigned x){return (unsigned)__builtin_ctz(x);}
static unsigned pop9(unsigned x){return (unsigned)__builtin_popcount(x);}
static inline int bandmode(int m){return (m>=15&&m<=19)||m==22||m==23||m==25||m==27||m==30||m==31||m==33||m==35||m==37||m==39||m==63||m==77||m==79||m==82||m==84||(m>=41&&m<=58)||(m>=70&&m<=76);}
static void init9(void){
 if(initialized9)return; initialized9=1;
 for(int r=0;r<9;r++)for(int c=0;c<9;c++)for(int d=0;d<9;d++){
  int x=9*r+c,id=9*x+d,b=3*(r/3)+c/3, p=3*(r%3)+c%3;
  Row9 a={{x,81+9*r+d,162+9*c+d,243+9*b+d},{1u<<d,1u<<c,1u<<r,1u<<p}};
  rows9[id]=a;for(int j=0;j<4;j++)incident9[a.c[j]][low9(a.bit[j])]=id;
 }

 for(int ax=0;ax<2;ax++)for(int m=0;m<512;m++)for(int k=0;k<9;k++)if(m>>k&1)proj[ax][m]|=1u<<(ax?k%3:k/3);
 for(int ax=0;ax<2;ax++)for(int m=0;m<8;m++)for(int k=0;k<9;k++)if(m>>(ax?k%3:k/3)&1)expand[ax][m]|=1u<<k;
 for(unsigned m=0;m<512;m++)for(unsigned k=0;k<9;k++){unsigned old=m|(1u<<k);dirty_axis[m][k]=(proj[0][old]!=proj[0][m])|((proj[1][old]!=proj[1][m])<<1);}
 for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++){
  unsigned s=0;for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(i!=j){int k=3-i-j;if((a>>i&1)&&(b>>j&1)&&(c>>k&1))s|=(1u<<i)|(1u<<(3+j))|(1u<<(6+k));}band_support[a|(b<<3)|(c<<6)]=s;
 }
 for(unsigned i=0;i<512;i++)for(unsigned j=0;j<6;j++)if((i&(1u<<perm9[j][0]))&&(i&(1u<<(3+perm9[j][1])))&&(i&(1u<<(6+perm9[j][2]))))perm_allowed[i]|=1u<<j;
 for(unsigned i=0;i<64;i++)for(unsigned j=0;j<6;j++)if(i>>j&1)perm_support[i]|=(1u<<perm9[j][0])|(1u<<(3+perm9[j][1]))|(1u<<(6+perm9[j][2]));
 for(int ax=0;ax<2;ax++)for(int b=0;b<3;b++)for(int d=0;d<9;d++){
  int i=ax*27+b*9+d;band_axis[i]=ax;band_digits[i]=d;for(int k=0;k<3;k++){int box=ax?3*k+b:3*b+k;band_boxes[i][k]=box;dirty9[243+9*box+d]|=UINT64_C(1)<<i;}
 }
}
#ifdef VECT9
static void initvec(void){static int done;if(done)return;done=1;init9();
 for(int row=0;row<ROWS;row++){
  const Row9 *a=&rows9[row];
  for(int j=0;j<4;j++)for(int k=0;k<9;k++){
   int r=incident9[a->c[j]][k];if(r==row)continue;
   const Row9*b=&rows9[r];for(int h=0;h<4;h++)eliminate9[row][b->c[h]]|=b->bit[h];
  }
  for(int j=0;j<352;j++)eliminate9[row][j]=~eliminate9[row][j];
 }
 }
#else
static void initvec(void){}
#endif
static inline int single9(unsigned x){return !(x&(x-1));}
static inline int remove9(State9*s,Queue9*q,int row,Solve9*z){
 const Row9*a=&rows9[row];
 for(int j=0;j<4;j++){
  unsigned c=a->c[j],m=s->mask[c];if((m&DONE)||!(m&a->bit[j]))continue;
  m^=a->bit[j];s->mask[c]=m;z->deleted++;if(((z->jmode>=41&&z->jmode<=58)||(((z->jmode>=70&&z->jmode<=76)||z->jmode==80||z->jmode==81))))s->pending|=1u<<(row%9);
  if(!m)return 0;if(single9(m)){assert(q->tail<COLUMNS);q->items[q->tail++]=c;}
  if(j==3){
   if(z->jmode>=21&&z->jmode!=23){unsigned a0=dirty_axis[m][low9(a->bit[j])];if(a0&1)q->dirty|=dirty9[c]&((UINT64_C(1)<<27)-1);if(a0&2)q->dirty|=dirty9[c]&~((UINT64_C(1)<<27)-1);}
   else q->dirty|=dirty9[c];
  }
 }
 return 1;
}
#ifdef VECT9
static inline int vector_choose9(State9*s,Queue9*q,int row,Solve9*z){
 (void)z;const Row9*a=&rows9[row];
 if(s->mask[a->c[0]]&DONE)return s->grid[a->c[0]]==row%9+1;
 for(int j=0;j<4;j++){unsigned m=s->mask[a->c[j]];if((m&DONE)||!(m&a->bit[j]))return 0;}
 // Chosen rows are pairwise compatible with earlier choices, so their
 // conflict masks never remove the selected low bit of a closed column.
 // Padding lanes use DONE to avoid false zero detections.
 for(unsigned c=0;c<352;c+=32){
  __m512i old=_mm512_loadu_si512(s->mask+c);
  __m512i m=_mm512_and_si512(old,_mm512_loadu_si512(eliminate9[row]+c));
  uint32_t changed=_mm512_cmpneq_epi16_mask(old,m);
  if(!changed)continue;
  if(_mm512_cmpeq_epi16_mask(m,_mm512_setzero_si512()))return 0;
  _mm512_storeu_si512(s->mask+c,m);
  uint32_t singles=changed&_mm512_cmpeq_epi16_mask(_mm512_and_si512(m,_mm512_sub_epi16(m,_mm512_set1_epi16(1))),_mm512_setzero_si512());
  for(;singles;singles&=singles-1){unsigned j=c+low9(singles);assert(j<COLUMNS&&q->tail<COLUMNS);q->items[q->tail++]=j;}
  if(c+32>243)for(;changed;changed&=changed-1){unsigned j=c+low9(changed);if(j<COLUMNS)q->dirty|=dirty9[j];}
 }
 for(int j=0;j<4;j++)s->mask[a->c[j]]=DONE|a->bit[j];
 s->grid[a->c[0]]=row%9+1;return 1;
}
#endif
static inline int choose9(State9*s,Queue9*q,int row,Solve9*z){
#ifdef VECT9
 if(z->mode>=3)return vector_choose9(s,q,row,z);
#endif
 const Row9*a=&rows9[row];unsigned m[4];
 if(s->mask[a->c[0]]&DONE)return s->grid[a->c[0]]==row%9+1;
 for(int j=0;j<4;j++){unsigned c=a->c[j];m[j]=s->mask[c];if((m[j]&DONE)||!(m[j]&a->bit[j]))return 0;}
 for(int j=0;j<4;j++)s->mask[a->c[j]]=DONE|a->bit[j];
 s->grid[a->c[0]]=row%9+1;q->dirty|=dirty9[a->c[3]];if(((z->jmode>=41&&z->jmode<=58)||(((z->jmode>=70&&z->jmode<=76)||z->jmode==80||z->jmode==81))))s->pending|=1u<<(row%9);
 m[3]=(m[3]&box_exclusive[low9(a->bit[3])])|a->bit[3];
 for(int j=0;j<4;j++)for(unsigned x=m[j]^a->bit[j];x;x&=x-1)if(!remove9(s,q,incident9[a->c[j]][low9(x)],z))return 0;
 return 1;
}
static int propagate9(State9*s,Queue9*q,Solve9*z){
 for(;;){
  while(q->head<q->tail){unsigned c=q->items[q->head++],m=s->mask[c];if(m&DONE)continue;if(!choose9(s,q,incident9[c][low9(m)],z))return 0;}
  if(z->mode==0||z->mode==3||!q->dirty)return 1;
  unsigned i=__builtin_ctzll(q->dirty);q->dirty&=q->dirty-1;z->triads++;
  unsigned ax=band_axis[i],d=band_digits[i],c[3],m[3],key=0;
  for(int j=0;j<3;j++){c[j]=243+9*band_boxes[i][j]+d;m[j]=s->mask[c[j]]&FULL;key|=(unsigned)proj[ax][m[j]]<<(3*j);}
  unsigned sup;
  if(bandmode(z->jmode)){unsigned old=s->config[i],opt=old&perm_allowed[key];s->config[i]=opt;if(old!=opt&&((z->jmode>=41&&z->jmode<=58)||(((z->jmode>=70&&z->jmode<=76)||z->jmode==80||z->jmode==81))))s->pending|=1u<<d;if(z->jmode>=22)s->total[i/9]-=pop9(old)-pop9(opt);sup=perm_support[opt];}else sup=band_support[key];if(!sup)return 0;
  for(int j=0;j<3;j++){
   unsigned bad=m[j]&~expand[ax][(sup>>(3*j))&7];
   if(bad&&(s->mask[c[j]]&DONE))return 0;
   for(;bad;bad&=bad-1)if(!remove9(s,q,incident9[c[j]][low9(bad)],z))return 0;
  }
 }
}

/* Quotient of Boolean exact-one observations by equality/complement.
 * Candidate rows plus optional horizontal/vertical projected triads.
 * Each group contains mutually exclusive observables with at least one true. */
#define QN (729+486+1)
#define QC (324+324)
#define QTRUE (QN-1)
typedef struct { uint16_t a[9]; uint8_t n; } QGroup;
typedef struct { uint16_t p[QN],sz[QN]; uint8_t flip[QN]; int8_t force[QN]; } QDS;
static inline unsigned qfind(QDS *d,unsigned x,unsigned *v){
 unsigned f=0;while(d->p[x]!=x){f^=d->flip[x];x=d->p[x];}*v=f;return x;
}
static int qunion(QDS*d,unsigned x,unsigned y,unsigned w){
 unsigned a,b,rx=qfind(d,x,&a),ry=qfind(d,y,&b);w^=a^b;
 if(rx==ry)return !w;
 if(d->sz[rx]<d->sz[ry]){unsigned t=rx;rx=ry;ry=t;}
 d->p[ry]=rx;d->flip[ry]=w;d->sz[rx]+=d->sz[ry];return 1;
}
static int qforce(QDS*d,unsigned r,unsigned v){if(d->force[r]>=0)return d->force[r]==(int)v;d->force[r]=v;return 1;}
static unsigned qtri(unsigned ax,unsigned boxdigit,unsigned k){return 729+243*ax+3*boxdigit+k;}
static int quotient9(State9*s,Queue9*q,Solve9*z,unsigned *branch,int bundled){
 QDS d;QGroup groups[QC];unsigned ng=0;uint16_t active[729];unsigned na=0;
 for(unsigned i=0;i<QN;i++){d.p[i]=i;d.sz[i]=1;d.flip[i]=0;d.force[i]=-1;}
 for(unsigned c=0;c<324;c++){
  unsigned m=s->mask[c];if(m&DONE)continue;
  QGroup *g=&groups[ng++];g->n=0;
  for(unsigned a=m;a;a&=a-1){unsigned row=incident9[c][low9(a)];g->a[g->n++]=row;if(c<81)active[na++]=row;}
 }
 if(bundled){
  for(unsigned bd=0;bd<81;bd++){
   unsigned m=s->mask[243+bd];if(m&DONE)continue;
   for(unsigned ax=0;ax<2;ax++){
    QGroup*g=&groups[ng++];g->n=0;
    for(unsigned a=proj[ax][m];a;a&=a-1){unsigned k=low9(a),j=qtri(ax,bd,k),v=m&expand[ax][1u<<k];g->a[g->n++]=j;if(single9(v)&&!qunion(&d,j,incident9[243+bd][low9(v)],0))return -1;}
   }
  }
  for(unsigned ax=0;ax<2;ax++)for(unsigned rd=0;rd<81;rd++){
   unsigned m=s->mask[81+81*ax+rd];if(m&DONE)continue;
   unsigned line=rd/9,digit=rd%9;
   QGroup*g=&groups[ng++];g->n=0;
   for(unsigned k=0;k<3;k++)if(m&(7u<<(3*k))){unsigned box=ax?3*k+line/3:3*(line/3)+k;g->a[g->n++]=qtri(ax,9*box+digit,line%3);}
  }
 }
 assert(ng<=QC);
 for(unsigned j=0;j<ng;j++){QGroup*g=&groups[j];if(!g->n)return -1;
  if(g->n==1){if(!qunion(&d,g->a[0],QTRUE,0))return -1;}
  if(g->n==2){if(!qunion(&d,g->a[0],g->a[1],1))return -1;}
 }
 unsigned f,rt=qfind(&d,QTRUE,&f);if(!qforce(&d,rt,1^f))return -1;
 uint16_t root[QN];uint8_t sign[QN];for(unsigned j=0;j<QN;j++){root[j]=qfind(&d,j,&f);sign[j]=f;}
 for(unsigned j=0;j<ng;j++){
  QGroup*g=&groups[j];
  for(unsigned a=0;a<g->n;a++)for(unsigned b=a+1;b<g->n;b++){
   unsigned u=g->a[a],v=g->a[b];if(root[u]!=root[v])continue;
   if(sign[u]==sign[v]){if(!qforce(&d,root[u],sign[u]))return -1;}
   else for(unsigned k=0;k<g->n;k++)if(k!=a&&k!=b){unsigned w=g->a[k];if(!qforce(&d,root[w],sign[w]))return -1;}
  }
 }
 /* Translate forced colors back to the original placement masks. */
 unsigned char kill[729]={0};
 for(unsigned j=0;j<na;j++){
  unsigned u=active[j];int f=d.force[root[u]];if(f<0)continue;
  if((f^sign[u])==0)kill[u]=1;
  else for(unsigned k=0;k<4;k++){const Row9*a=&rows9[u];unsigned c=a->c[k];for(unsigned m=(s->mask[c]&FULL)&~a->bit[k];m;m&=m-1)kill[incident9[c][low9(m)]]=1;}
 }
 if(bundled)for(unsigned bd=0;bd<81;bd++){
  unsigned c=243+bd,m=s->mask[c];if(m&DONE)continue;
  for(unsigned ax=0;ax<2;ax++)for(unsigned a=proj[ax][m];a;a&=a-1){unsigned k=low9(a),u=qtri(ax,bd,k);int f=d.force[root[u]];if(f<0)continue;
   unsigned bad=(m&FULL)&((f^sign[u])?~expand[ax][1u<<k]:expand[ax][1u<<k]);for(;bad;bad&=bad-1)kill[incident9[c][low9(bad)]]=1;
  }
 }
 int changed=0;for(unsigned i=0;i<na;i++)if(kill[active[i]]){changed=1;if(!remove9(s,q,active[i],z))return -1;}
 if(changed)return 1;
 /* Select a candidate in the largest linked component, counting actual rows
  * rather than duplicate projection aliases. Both branches disjointly cover
  * all models. */
 uint16_t weight[QN]={0};for(unsigned i=0;i<na;i++)weight[root[active[i]]]++;
 unsigned best=1;for(unsigned i=0;i<na;i++){unsigned u=active[i];if(weight[root[u]]>best){best=weight[root[u]];*branch=u;}}
 return 0;
}
static unsigned impact9(State9*s,unsigned row){unsigned v=0;const Row9*a=&rows9[row];for(int j=0;j<4;j++)v+=pop9(s->mask[a->c[j]]&FULL);return v;}

/* Fast bounded look at binary requirements, a proxy for quotient branching.
 * SIMD finds the candidate columns without materializing the implication graph.
 */
static unsigned choose_impact9(State9*s,int mode){
 unsigned best=324,score=0,lim=mode==10?6:mode==11?12:mode==12?24:324;
 unsigned inspected=0;
#if defined(__AVX512BITALG__) && defined(__AVX512BW__)
 for(unsigned c=0;c<352;c+=32){
  __m512i m=_mm512_loadu_si512(s->mask+c);
  uint32_t bits=_mm512_cmpeq_epi16_mask(_mm512_popcnt_epi16(m),_mm512_set1_epi16(2))&_mm512_cmplt_epu16_mask(m,_mm512_set1_epi16(512));
  for(;bits;bits&=bits-1){unsigned j=c+low9(bits),x=s->mask[j],a=incident9[j][low9(x)],b=incident9[j][low9(x&(x-1))];
   unsigned v=impact9(s,a)+impact9(s,b);
   if(mode==14){v=0;for(int k=0;k<4;k++){unsigned y=s->mask[rows9[a].c[k]]&FULL,w=s->mask[rows9[b].c[k]]&FULL;v+= (pop9(y)==2)*16+pop9(y)+(pop9(w)==2)*16+pop9(w);}}
   if(v>score){score=v;best=j;}if(++inspected>=lim)return best;
  }
 }
#else
 for(unsigned j=0;j<324;j++){unsigned x=s->mask[j];if(x&DONE||pop9(x)!=2)continue;unsigned a=incident9[j][low9(x)],b=incident9[j][low9(x&(x-1))],v=impact9(s,a)+impact9(s,b);if(v>score){score=v;best=j;}if(++inspected>=lim)return best;}
#endif
 return best;
}
#include "affine9.inc"
#include "template9.inc"
#include "digit9.inc"
static void dfs9(State9*s,Solve9*z){
 z->nodes++;unsigned linked=729;
 if((z->jmode==80||z->jmode==81)&&z->nodes==1){z->qcalls++;if(affine9(s,z,324)){z->qhits++;return;}}
 if(z->jmode==81&&z->nodes>1&&z->nodes%8==1){unsigned n=0;for(unsigned i=0;i<81;i++)n+=!(s->mask[i]&DONE);if(n<=18&&n){z->qcalls++;if(affine9(s,z,60)){z->qhits++;return;}}}
 if(((z->jmode>=70&&z->jmode<=76)||z->jmode==80||z->jmode==81)){
  if(z->nodes>8&&!template_close(s,z,8))return;
  if((z->jmode==71||z->jmode==73||z->jmode==74||z->jmode==75||z->jmode==76)&& (z->jmode==74?z->nodes==1:z->jmode==75?z->nodes>8&&(z->nodes%8==1):z->jmode==76?z->nodes==1||z->nodes%16==1:z->nodes>8)){if(!digit_pair(s,z, z->jmode==76?16:8, z->jmode==76?256:64))return;}
  if((z->jmode==70||z->jmode==72||z->jmode==73||z->jmode==75)&&digit_branch(s,z,z->jmode==72?64:16,z->jmode==72?3:2))return;
 }
 if(z->jmode>=41&&z->jmode<=58&&z->jmode!=42&&(z->jmode<54||z->nodes> (z->jmode==54?8:z->jmode==55?24:z->jmode==56?64:z->jmode==57?16:32))){unsigned cap=z->jmode==44?216:z->jmode==45?8:z->jmode==46?32:z->jmode==47?216:z->jmode==48?2:z->jmode==49?4:z->jmode==50?8:z->jmode==51?16:z->jmode==52?32:z->jmode==53?216:z->jmode>=54?8:16;if(!template_close(s,z,cap))return;}
 if(((z->jmode==27||z->jmode==30||z->jmode==31||(z->jmode==33||z->jmode==35||z->jmode==37||z->jmode==39||(z->jmode==63||z->jmode==77||z->jmode==79||z->jmode==82||z->jmode==84)))&&z->nodes==1)||z->jmode==28||z->jmode==32||z->jmode==34||z->jmode==36||z->jmode==38||z->jmode==40||z->jmode==64||z->jmode==78||z->jmode==83){unsigned unresolved=0;for(unsigned i=0;i<81;i++)unresolved+=!(s->mask[i]&DONE);if(unresolved&& (z->jmode==27||z->jmode==30||z->jmode==31||(z->jmode==33||z->jmode==35||z->jmode==37||z->jmode==39||(z->jmode==63||z->jmode==77||z->jmode==79||z->jmode==82||z->jmode==84))||unresolved<=15)){z->qcalls++;if(affine9(s,z,(z->jmode==27||z->jmode==30||z->jmode==31||(z->jmode==33||z->jmode==35||z->jmode==37||z->jmode==39||(z->jmode==63||z->jmode==77||z->jmode==79||z->jmode==82||z->jmode==84)))?324:45)){z->qhits++;return;}}}
 if(z->jmode>=6&&z->jmode<=8 && (z->jmode!=6||z->nodes==1)){
  for(;;){Queue9 q={0};z->qcalls++;int rc=quotient9(s,&q,z,&linked,z->jmode!=7);if(rc<0)return;if(!rc)break;z->qhits++;linked=729;if(!propagate9(s,&q,z))return;}
 }
 unsigned best=0,bestsize=10,score=0;
 if((z->jmode>=10&&z->jmode<=14)||z->jmode==24){unsigned c=choose_impact9(s,z->jmode==24?10:z->jmode);if(c<324){best=c;bestsize=2;}}
 if(bestsize!=2&&!(bandmode(z->jmode)&&z->jmode>=22))for(unsigned c=0;c<COLUMNS;c++){unsigned m=s->mask[c];if(m&DONE)continue;unsigned k=pop9(m);if(k<bestsize){bestsize=k;best=c;if(k==2&&z->jmode!=9)break;score=0;}if(z->jmode==9&&k==bestsize){unsigned sc=0;for(unsigned a=m;a;a&=a-1)sc+=impact9(s,incident9[c][low9(a)]);if(sc>score){score=sc;best=c;}}}
 if(bestsize==10&&!(bandmode(z->jmode)&&z->jmode>=22)){memcpy(z->solutions+81*z->count++,s->grid,81);return;}
 if(bandmode(z->jmode)){
  unsigned band=6,bs=100,bv=54,vs=100;
  if(z->jmode==15||z->jmode==18||z->jmode>=22){for(unsigned b=0;b<6;b++){unsigned v=0;if(z->jmode>=22)v=s->total[b];else for(unsigned d=0;d<9;d++)v+=pop9(s->config[9*b+d]);if(v>9&&v<bs){bs=v;band=b;}}}
  if(z->jmode>=22&&band==6){for(unsigned c=0;c<81;c++)assert(s->mask[c]&DONE);memcpy(z->solutions+81*z->count++,s->grid,81);return;}
  unsigned first=0,last=54;if(band<6&&z->jmode!=42&&z->jmode!=43&&z->jmode!=47){first=9*band;last=first+9;}
  for(unsigned i=first;i<last;i++){unsigned k=pop9(s->config[i]);if(k<2)continue;
   if(k<vs){vs=k;bv=i;}
   else if(k==vs&&(z->jmode==42||z->jmode==43||z->jmode==47||(z->jmode>=50&&z->jmode<=53))){if(template_branch_score(s,i)>template_branch_score(s,bv))bv=i;}
   else if(k==vs&&(z->jmode==18||z->jmode==25)){unsigned a=0,b=0;for(unsigned j=0;j<3;j++){a+=pop9(s->mask[243+9*band_boxes[i][j]+band_digits[i]]&FULL);b+=pop9(s->mask[243+9*band_boxes[bv][j]+band_digits[bv]]&FULL);}if(a>b)bv=i;}
  }
  if(bv<54&&(z->jmode!=17||vs==2)&&(z->jmode!=19||vs<=bestsize)){
   unsigned opts=s->config[bv],bit=opts&-opts;State9 t=*s;Queue9 q={0};t.config[bv]=bit;t.pending|=1u<<band_digits[bv];t.total[bv/9]-=pop9(opts)-1;q.dirty=UINT64_C(1)<<bv;
   if(propagate9(&t,&q,z))dfs9(&t,z);
   if(z->count<z->limit){s->config[bv]=opts^bit;s->pending|=1u<<band_digits[bv];s->total[bv/9]--;q=(Queue9){0};q.dirty=UINT64_C(1)<<bv;if(propagate9(s,&q,z))dfs9(s,z);}return;
  }
 }
 if(linked<729&&z->jmode==8){
  State9 t=*s;Queue9 q={0};if(choose9(&t,&q,linked,z)&&propagate9(&t,&q,z))dfs9(&t,z);
  if(z->count<z->limit){t=*s;q=(Queue9){0};if(remove9(&t,&q,linked,z)&&propagate9(&t,&q,z))dfs9(&t,z);}return;
 }
 if(z->mode==2||z->mode==5){ // Branch on a whole band permutation if this is at least as selective as a row choice.
  static const unsigned perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  unsigned which=54,opts=0;
  for(unsigned i=0;i<54;i++){
   unsigned ax=band_axis[i],d=band_digits[i],a[3];
   for(int j=0;j<3;j++)a[j]=proj[ax][s->mask[243+9*band_boxes[i][j]+d]&FULL];
   unsigned o=0;for(int p=0;p<6;p++)if((a[0]>>perm[p][0]&1)&&(a[1]>>perm[p][1]&1)&&(a[2]>>perm[p][2]&1))o|=1u<<p;
   unsigned k=pop9(o);if(k>1&&k<=bestsize){which=i;opts=o;bestsize=k;if(k==2)break;}
  }
  if(which<54){for(;opts&&z->count<z->limit;opts&=opts-1){State9 t=*s;Queue9 q={0};unsigned p=low9(opts),ax=band_axis[which],d=band_digits[which];int ok=1;
   for(int j=0;j<3&&ok;j++){unsigned c=243+9*band_boxes[which][j]+d, bad=(t.mask[c]&FULL)&~expand[ax][1u<<perm[p][j]];for(;bad;bad&=bad-1)if(!remove9(&t,&q,incident9[c][low9(bad)],z)){ok=0;break;}}
   if(ok&&propagate9(&t,&q,z))dfs9(&t,z);
  }return;}
 }
 for(unsigned x=s->mask[best];x&&z->count<z->limit;x&=x-1){State9 t;State9 *child=&t;if(z->jmode>=15&&single9(x))child=s;else t=*s;Queue9 q={0};if(choose9(child,&q,incident9[best][low9(x)],z)&&propagate9(child,&q,z))dfs9(child,z);}
}
/* allowed=NULL: unrestricted blank placements. Otherwise allowed is a
 * 729-entry flag vector for the container, plus the original clue rows. */
unsigned fast9_old(const unsigned char *p,const unsigned char *allowed,unsigned K,int mode,unsigned char*out,uint64_t*stats){
 init9();if(mode>=3)initvec();State9 s={0};Queue9 q={0};Solve9 z={.limit=K,.solutions=out,.mode=mode};
 for(int c=0;c<COLUMNS;c++)s.mask[c]=FULL;for(int c=COLUMNS;c<352;c++)s.mask[c]=DONE;
 if(allowed){for(int i=0;i<ROWS;i++)if(!allowed[i]&& !remove9(&s,&q,i,&z))goto end;}
 for(int i=0;i<81;i++)if(p[i]&& !choose9(&s,&q,9*i+p[i]-1,&z))goto end;
 if(propagate9(&s,&q,&z))dfs9(&s,&z);
end:if(stats){stats[0]=z.nodes;stats[1]=z.deleted;stats[2]=z.triads;}return z.count;
}

/* Direct initialization of exact-cover support masks.  A clue covers four
 * requirements; all other placements are legal iff their row, column and box
 * digit requirements are uncovered. The resulting masks are identical to
 * applying all clue rows individually, before singleton propagation. */
static uint64_t last_qcalls,last_qhits;
void joint9_stats(uint64_t *s){s[0]=last_qcalls;s[1]=last_qhits;}
unsigned fast9(const unsigned char *p,const unsigned char *allowed,unsigned K,int mode,unsigned char*out,uint64_t*stats){
 if(!K)return 0;
 if(allowed || (mode>=3&&mode<6))return fast9_old(p,allowed,K,mode>=6?1:mode,out,stats);
 init9();if((mode>=41&&mode<=58)||((mode>=70&&mode<=76)||mode==80||mode==81))template_init();State9 s={0};Queue9 q={0};Solve9 z={.limit=K,.solutions=out,.mode=mode>=6?1:mode,.jmode=mode};
 s.pending=FULL;memset(s.config,63,sizeof s.config);memset(s.total,54,sizeof s.total);
 unsigned clues=0;for(unsigned i=0;i<81;i++)clues+=p[i]!=0;
 if(mode==29)z.jmode=clues>=17?23:1;
 if(((mode>=54&&mode<=58)||((mode>=70&&mode<=76)||mode==80||mode==81))&&clues<17)z.jmode=1;
 unsigned r[9]={0},c[9]={0},b[9]={0};
 for(int i=0;i<81;i++)if(p[i]){
  unsigned d=p[i]-1,x=i/9,y=i%9,k=(x/3)*3+y/3;
  if(d>=9)goto end;unsigned m=1u<<d;if((r[x]|c[y]|b[k])&m)goto end;
  r[x]|=m;c[y]|=m;b[k]|=m;
  const Row9*a=&rows9[i*9+d];for(int j=0;j<4;j++)s.mask[a->c[j]]=DONE|a->bit[j];s.grid[i]=p[i];
 }
 for(int i=0;i<81;i++)if(!p[i]){
  unsigned x=i/9,y=i%9,k=(x/3)*3+y/3,m=FULL&~(r[x]|c[y]|b[k]);if(!m)goto end;
  s.mask[i]=m;
  for(;m;m&=m-1){const Row9*a=&rows9[i*9+low9(m)];for(int j=1;j<4;j++)s.mask[a->c[j]]|=a->bit[j];}
 }
 for(int j=0;j<COLUMNS;j++){unsigned m=s.mask[j];if(!m)goto end;if(!(m&DONE)&&single9(m))q.items[q.tail++]=j;}
 for(int j=COLUMNS;j<352;j++)s.mask[j]=DONE;
 q.dirty=(UINT64_C(1)<<54)-1;
 if(propagate9(&s,&q,&z)){
  if((mode==29&&z.jmode==23)||(((mode>=54&&mode<=58)||((mode>=70&&mode<=76)||mode==80||mode==81))&&z.jmode>=54)){unsigned unresolved=0,placements=0;for(unsigned i=0;i<81;i++)if(!(s.mask[i]&DONE)){unresolved++;placements+=pop9(s.mask[i]);}
   // Fixed, intentionally simple root router. Dense/underconstrained states
   // remain in the cell engine; no corpus labels or solution assumption.
   if(unresolved<25||2*placements>9*unresolved)z.jmode=1;
  }
  dfs9(&s,&z);
 }
end:last_qcalls=z.qcalls;last_qhits=z.qhits;if(stats){stats[0]=z.nodes;stats[1]=z.deleted;stats[2]=z.triads;}return z.count;
}
