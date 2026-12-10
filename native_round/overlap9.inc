/* Select a common line in ternary groups. At support fixpoint each group
 * has rank two. For a line l, fixing l=1+constant forces the other form
 * to zero. Rank both collections of forced equations, including l. */
#define OL_SIZE 2048
static unsigned ol_add(uint64_t *p,uint64_t x){
 x&=~UINT64_C(1);while(x){unsigned h=a_hi(x);if(p[h])x^=p[h];else{p[h]=x;return 1;}}return 0;
}
static int ol_choose(struct Aff9*p,const uint64_t*f,uint64_t eq[2][64],unsigned r[2]){
 struct OLEntry{uint64_t line;unsigned head[2],cnt[2];};
 struct OLNode{uint64_t other;unsigned next;};
 // One other form per ternary group per line. 324 groups, 3 lines each.
 struct OLEntry e[OL_SIZE]={0};struct OLNode nn[972];unsigned used=0;
 unsigned slots[972],ns=0;
 for(unsigned j=0;j<p->ng;j++){
  QGroup*g=&p->g[j];uint64_t a[3];unsigned k=0;
  for(unsigned i=0;i<g->n;i++)if(f[g->a[i]]){if(k==3){k=4;break;}a[k++]=f[g->a[i]];}
  if(k!=3)continue;
  for(unsigned i=0;i<3;i++){
   uint64_t l=a[i]&~UINT64_C(1);if(!l)continue;
   unsigned h=(unsigned)((l^(l>>23)^(l>>43))*UINT64_C(11400714819323198485)>>(64-11));
   while(e[h].line&&e[h].line!=l)h=(h+1)&(OL_SIZE-1);
   if(!e[h].line){e[h].line=l;slots[ns++]=h;}
   unsigned v=1^(a[i]&1);nn[used]=(struct OLNode){a[(i+1)%3],e[h].head[v]};e[h].head[v]=++used;e[h].cnt[v]++;
  }
 }
 unsigned best=0;uint64_t bestline=0;
 // Rank only the candidate lines with repeated incidences. Use conservative
 // score 2*min(rank)+max(rank), lex tie-break on minimum rank.
 for(unsigned i=0;i<ns;i++){
  struct OLEntry*t=&e[slots[i]];if(t->cnt[0]+t->cnt[1]<2)continue;
  uint64_t b[2][64]={{0}};unsigned rr[2]={1,1};
  for(unsigned v=0;v<2;v++){ol_add(b[v],t->line);for(unsigned n=t->head[v];n;n=nn[n-1].next)rr[v]+=ol_add(b[v],nn[n-1].other);}
  unsigned lo=rr[0]<rr[1]?rr[0]:rr[1],hi=rr[0]+rr[1]-lo;if(lo==1&&hi<3)continue;
  unsigned score=2*lo+hi;if(score<=best)continue;best=score;bestline=t->line;r[0]=r[1]=0;
  // Rebuild affine pivots, not just linear rank. Inconsistent branch -> 1.
  for(unsigned v=0;v<2;v++){
   uint64_t piv[64]={0};unsigned bad=0;
   uint64_t x=t->line^v;unsigned h=a_hi(x);piv[h]=x;
   for(unsigned n=t->head[v];n;n=nn[n-1].next){x=nn[n-1].other;while(x>1){h=a_hi(x);if(piv[h])x^=piv[h];else{piv[h]=x;break;}}if(x==1){bad=1;break;}}
   if(bad){eq[v][0]=1;r[v]=1;}else for(int h=63;h>=1;h--)if(piv[h])eq[v][r[v]++]=piv[h];
  }
 }
 return bestline!=0;
}
static void a_visit_overlap(struct Aff9*p,uint64_t*f);
static int ol_branch(struct Aff9*p,uint64_t*f){
 uint64_t eq[2][64];unsigned r[2];if(!ol_choose(p,f,eq,r))return 0;
 Solve9*z=p->z;
 for(unsigned v=0;v<2&&z->count<z->limit&&!p->limited;v++){
  if(eq[v][0]==1)continue;
  uint64_t ff[AMAX];memcpy(ff,f,p->n*sizeof *f);
  // Descending pivots: substitute higher pivots then lower ones.
  for(unsigned i=0;i<r[v];i++)a_fix(ff,p->n,eq[v][i]);
  a_visit_overlap(p,ff);
 }
 return 1;
}
/* All group sizes: each candidate's affine indicator defines a binary line.
 * If the line takes its selected polarity, all other group members vanish.
 * Select by the weighted recurrence at the fallback branching factor. */
static int ol_aff_add(uint64_t *p,uint64_t x,unsigned *rank){
 while(x>1){unsigned h=a_hi(x);if(p[h])x^=p[h];else{p[h]=x;(*rank)++;return 1;}}return x==0;
}
static int ol_choose_all(struct Aff9*p,const uint64_t*f,unsigned kmax,uint64_t eq[2][64],unsigned r[2]){
 struct OLEntryA{uint64_t line;unsigned head[2];};struct OLNodeA{uint16_t group,row;unsigned next;};
 struct OLEntryA e[1024]={0};struct OLNodeA nn[2916];unsigned used=0,ns=0,slots[AMAX];
 for(unsigned j=0;j<p->ng;j++){
  QGroup*g=&p->g[j];unsigned k=0;for(unsigned i=0;i<g->n;i++)k+=f[g->a[i]]!=0;if(k<3)continue;
  for(unsigned i=0;i<g->n;i++)if(f[g->a[i]]>1){unsigned row=g->a[i];uint64_t a=f[row],l=a&~UINT64_C(1);unsigned h=(unsigned)((l^(l>>23)^(l>>43))*UINT64_C(11400714819323198485)>>(64-10));
   while(e[h].line&&e[h].line!=l)h=(h+1)&1023;
   if(!e[h].line){e[h].line=l;slots[ns++]=h;}
   unsigned v=1^(a&1);nn[used]=(struct OLNodeA){j,row,e[h].head[v]};e[h].head[v]=++used;
  }
 }
 static const double inverse[10]={0,0,0,0.6180339887498948482,0.6299605249474365824,0.668740304976422,0.6988271187715792,0.7230200263994838,0.7429971445684742,0.7598356856515925};
 double weight[65]={1};for(unsigned i=1;i<=64;i++)weight[i]=weight[i-1]*inverse[kmax];double best=1.0;int found=0;
 // Cheap upper bound on rank gain from distinct forced rows. Only run
 // exact Gaussian rank on the best 8 directions. This is a heuristic for
 // which directions to inspect, never for pruning or the rank certificate.
 unsigned shortslots[8]={0};double cheap[8]={2,2,2,2,2,2,2,2};unsigned shortlist=0;
 if(p->z->jmode==39||p->z->jmode==40){
  for(unsigned i=0;i<ns;i++){
   struct OLEntryA*t=&e[slots[i]];unsigned count[2]={1,1};
   for(unsigned v=0;v<2;v++){
    uint64_t seen[6]={0};for(unsigned n=t->head[v];n;n=nn[n-1].next){struct OLNodeA*nd=&nn[n-1];QGroup*g=&p->g[nd->group];for(unsigned j=0;j<g->n;j++){unsigned row=g->a[j];if(row==nd->row||!f[row])continue;uint64_t bit=UINT64_C(1)<<(row%64);if(!(seen[row/64]&bit)){seen[row/64]|=bit;count[v]++;}}}
   }
   double sc=weight[count[0]<64?count[0]:64]+weight[count[1]<64?count[1]:64];unsigned at=0;while(at<8&&sc>=cheap[at])at++;if(at==8)continue;for(unsigned j=7;j>at;j--){cheap[j]=cheap[j-1];shortslots[j]=shortslots[j-1];}cheap[at]=sc;shortslots[at]=slots[i];if(shortlist<8)shortlist++;
  }
 }
 unsigned ncheck=(p->z->jmode==39||p->z->jmode==40)?shortlist:ns;
 for(unsigned i=0;i<ncheck;i++){
  struct OLEntryA*t=&e[(p->z->jmode==39||p->z->jmode==40)?shortslots[i]:slots[i]];uint64_t piv[2][64]={{0}};unsigned rr[2]={0,0},ok[2]={1,1};
  for(unsigned v=0;v<2;v++){
   ol_aff_add(piv[v],t->line^v,&rr[v]);
   for(unsigned n=t->head[v];n&&ok[v];n=nn[n-1].next){struct OLNodeA*nd=&nn[n-1];QGroup*g=&p->g[nd->group];for(unsigned j=0;j<g->n;j++)if(g->a[j]!=nd->row&&!ol_aff_add(piv[v],f[g->a[j]],&rr[v])){ok[v]=0;break;}}
  }
  double score=(ok[0]?weight[rr[0]]:0)+(ok[1]?weight[rr[1]]:0);if(score>=best-1e-10)continue;best=score;found=1;
  for(unsigned v=0;v<2;v++){r[v]=0;if(!ok[v]){eq[v][0]=1;r[v]=1;}else for(int h=63;h>=1;h--)if(piv[v][h])eq[v][r[v]++]=piv[v][h];}
 }
 return found;
}
static int ol_branch_all(struct Aff9*p,uint64_t*f,unsigned kmax){
 uint64_t eq[2][64];unsigned r[2];if(!ol_choose_all(p,f,kmax,eq,r))return 0;Solve9*z=p->z;
 for(unsigned v=0;v<2&&z->count<z->limit&&!p->limited;v++){
  if(eq[v][0]==1)continue;uint64_t ff[AMAX];memcpy(ff,f,p->n*sizeof *f);for(unsigned i=0;i<r[v];i++)a_fix(ff,p->n,eq[v][i]);a_visit_overlap(p,ff);
 }
 return 1;
}
