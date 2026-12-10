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
static uint8_t proj[2][512];
static uint16_t expand[2][8], band_support[512];
static uint8_t band_boxes[54][3],band_digits[54],band_axis[54];
static uint64_t dirty9[COLUMNS];
static int initialized9;
#ifdef VECT9
static uint16_t eliminate9[ROWS][352];
#endif
typedef struct { uint16_t mask[352]; unsigned char grid[81]; } State9;
typedef struct { uint16_t items[COLUMNS]; unsigned head,tail; uint64_t dirty; } Queue9;
typedef struct { unsigned limit, count; unsigned char *solutions; uint64_t nodes,deleted,triads; int mode; } Solve9;
static unsigned low9(unsigned x){return (unsigned)__builtin_ctz(x);}
static unsigned pop9(unsigned x){return (unsigned)__builtin_popcount(x);}
static void init9(void){
 if(initialized9)return; initialized9=1;
 for(int r=0;r<9;r++)for(int c=0;c<9;c++)for(int d=0;d<9;d++){
  int x=9*r+c,id=9*x+d,b=3*(r/3)+c/3, p=3*(r%3)+c%3;
  Row9 a={{x,81+9*r+d,162+9*c+d,243+9*b+d},{1u<<d,1u<<c,1u<<r,1u<<p}};
  rows9[id]=a;for(int j=0;j<4;j++)incident9[a.c[j]][low9(a.bit[j])]=id;
 }

 for(int ax=0;ax<2;ax++)for(int m=0;m<512;m++)for(int k=0;k<9;k++)if(m>>k&1)proj[ax][m]|=1u<<(ax?k%3:k/3);
 for(int ax=0;ax<2;ax++)for(int m=0;m<8;m++)for(int k=0;k<9;k++)if(m>>(ax?k%3:k/3)&1)expand[ax][m]|=1u<<k;
 for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++){
  unsigned s=0;for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(i!=j){int k=3-i-j;if((a>>i&1)&&(b>>j&1)&&(c>>k&1))s|=(1u<<i)|(1u<<(3+j))|(1u<<(6+k));}band_support[a|(b<<3)|(c<<6)]=s;
 }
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
  m^=a->bit[j];s->mask[c]=m;z->deleted++;
  if(!m)return 0;if(single9(m)){assert(q->tail<COLUMNS);q->items[q->tail++]=c;}
  if(j==3)q->dirty|=dirty9[c];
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
 s->grid[a->c[0]]=row%9+1;q->dirty|=dirty9[a->c[3]];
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
  unsigned sup=band_support[key];if(!sup)return 0;
  for(int j=0;j<3;j++){
   unsigned bad=m[j]&~expand[ax][(sup>>(3*j))&7];
   if(bad&&(s->mask[c[j]]&DONE))return 0;
   for(;bad;bad&=bad-1)if(!remove9(s,q,incident9[c[j]][low9(bad)],z))return 0;
  }
 }
}
static void dfs9(State9*s,Solve9*z){
 z->nodes++;unsigned best=0,bestsize=10;
 for(unsigned c=0;c<COLUMNS;c++){unsigned m=s->mask[c];if(m&DONE)continue;unsigned k=pop9(m);if(k<bestsize){bestsize=k;best=c;if(k==2)break;}}
 if(bestsize==10){memcpy(z->solutions+81*z->count++,s->grid,81);return;}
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
 for(unsigned x=s->mask[best];x&&z->count<z->limit;x&=x-1){State9 t=*s;Queue9 q={0};if(choose9(&t,&q,incident9[best][low9(x)],z)&&propagate9(&t,&q,z))dfs9(&t,z);}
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
unsigned fast9(const unsigned char *p,const unsigned char *allowed,unsigned K,int mode,unsigned char*out,uint64_t*stats){
 if(allowed || mode>=3)return fast9_old(p,allowed,K,mode,out,stats);
 init9();State9 s={0};Queue9 q={0};Solve9 z={.limit=K,.solutions=out,.mode=mode};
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
 if(propagate9(&s,&q,&z))dfs9(&s,&z);
end:if(stats){stats[0]=z.nodes;stats[1]=z.deleted;stats[2]=z.triads;}return z.count;
}
