/* Exact per-digit template contraction. A horizontal-band permutation and
 * vertical-stack permutation intersect at one cell in each box. Given the
 * three horizontal options, the three vertical domains are independent. */
static uint16_t template_transpose[512];
static uint8_t template_compat[512][3][3][6];
static void template_init(void){
 static int ready;if(ready)return;ready=1;
 for(unsigned m=0;m<512;m++)for(unsigned k=m;k;k&=k-1){unsigned p=low9(k);template_transpose[m]|=1u<<(3*(p%3)+p/3);}
 for(unsigned m=0;m<512;m++)for(unsigned b=0;b<3;b++)for(unsigned s=0;s<3;s++)for(unsigned h=0;h<6;h++){
  unsigned r=perm9[h][s],v=0;for(unsigned k=0;k<6;k++)if(m&(1u<<(3*r+perm9[k][b])))v|=1u<<k;
  template_compat[m][b][s][h]=v;
 }
}
/* Return -1 contradiction, 0 unchanged, 1 changed. Axis transpose is not
 * needed: choose the cheaper of enumerating horizontal or vertical triples. */
static int template_digit(State9*s,Queue9*q,Solve9*z,unsigned d,unsigned cap){
 unsigned hd[3],vd[3],m[3][3],a=1,b=1,na=0,nb=0;
 for(unsigned i=0;i<3;i++){hd[i]=s->config[9*i+d];vd[i]=s->config[27+9*i+d];a*=pop9(hd[i]);b*=pop9(vd[i]);na+=!single9(hd[i]);nb+=!single9(vd[i]);}
 if(!a||!b)return -1;
 if(na<=1||nb<=1)return 0;
 if(a>cap&&b>cap)return 0;
 unsigned trans=b<a;
 if(trans){for(unsigned i=0;i<3;i++){unsigned t=hd[i];hd[i]=vd[i];vd[i]=t;}}
 for(unsigned i=0;i<3;i++)for(unsigned j=0;j<3;j++){
  unsigned v=s->mask[243+9*(trans?3*j+i:3*i+j)+d]&FULL;
  if(trans)v=template_transpose[v];m[i][j]=v;
 }
 unsigned hs[3]={0},vs[3]={0},cells[3][3]={{0}};
 uint8_t compat[3][6][3];unsigned edges[3]={0};
 for(unsigned i=0;i<3;i++)for(unsigned x=hd[i];x;x&=x-1){unsigned h=low9(x);for(unsigned j=0;j<3;j++){unsigned v=template_compat[m[i][j]][i][j][h]&vd[j];compat[i][h][j]=v;if(v!=vd[j])edges[i]|=1u<<j;}}
 // Detect cycles in the nontrivial bipartite relations. On a forest the
 // arc-consistent existing band state already gives exact edge support.
 if(z->jmode==41||z->jmode==44||z->jmode==45||z->jmode==46||z->jmode>=54){unsigned parent[6]={0,1,2,3,4,5},cycle=0;
  for(unsigned i=0;i<3;i++)for(unsigned x=edges[i];x;x&=x-1){unsigned a=i,b=3+low9(x);while(parent[a]!=a)a=parent[a];while(parent[b]!=b)b=parent[b];if(a==b)cycle=1;else parent[a]=b;}
  if(!cycle)return 0;
 }
 for(unsigned x=hd[0];x;x&=x-1){unsigned i=low9(x);
  for(unsigned y=hd[1];y;y&=y-1){unsigned j=low9(y),a0=compat[0][i][0]&compat[1][j][0],a1=compat[0][i][1]&compat[1][j][1],a2=compat[0][i][2]&compat[1][j][2];if(!(a0&&a1&&a2))continue;
   for(unsigned u=hd[2];u;u&=u-1){unsigned k=low9(u),w0=a0&compat[2][k][0],w1=a1&compat[2][k][1],w2=a2&compat[2][k][2];if(!(w0&&w1&&w2))continue;
    hs[0]|=1u<<i;hs[1]|=1u<<j;hs[2]|=1u<<k;vs[0]|=w0;vs[1]|=w1;vs[2]|=w2;
    unsigned h[3]={i,j,k},w[3]={w0,w1,w2};
    for(unsigned l=0;l<3;l++){unsigned sup=perm_support[w[l]];for(unsigned t=0;t<3;t++)cells[t][l]|=((sup>>(3*t))&7)<<(3*perm9[h[t]][l]);}
   }
  }
 }
 if(!hs[0])return -1;int changed=0;
 for(unsigned i=0;i<3;i++)for(unsigned side=0;side<2;side++){
  unsigned id=27*(side^trans)+9*i+d,old=s->config[id],v=side?vs[i]:hs[i];
  if(old!=v){s->config[id]=v;s->total[id/9]-=pop9(old)-pop9(v);q->dirty|=UINT64_C(1)<<id;changed=1;}
 }
 for(unsigned i=0;i<3;i++)for(unsigned j=0;j<3;j++){
  unsigned c=243+9*(trans?3*j+i:3*i+j)+d,v=cells[i][j];
  if(trans)v=template_transpose[v];
  unsigned bad=(s->mask[c]&FULL)&~v;if(bad&&(s->mask[c]&DONE))return -1;
  for(;bad;bad&=bad-1){if(!remove9(s,q,incident9[c][low9(bad)],z))return -1;changed=1;}
 }
 return changed;
}
static int template_close(State9*s,Solve9*z,unsigned cap){
 while(s->pending){Queue9 q={0};int changed=0;
  unsigned dirty=s->pending;s->pending=0;
  for(;dirty;dirty&=dirty-1){unsigned d=low9(dirty);int rc=template_digit(s,&q,z,d,cap);if(rc<0)return 0;changed|=rc;s->pending&=~(1u<<d);}
  if(!changed)return 1;if(!propagate9(s,&q,z))return 0;
 }return 1;
}
/* Score a band variable by summed unary cell deletions over its two
 * disjoint fibers, favoring a stronger worst child. Only a heuristic. */
static unsigned template_branch_score(const State9*s,unsigned id){
 unsigned opts=s->config[id],bit=opts&-opts,ax=band_axis[id],d=band_digits[id],a=perm_support[bit],b=perm_support[opts^bit];unsigned loss[2]={0};
 for(unsigned j=0;j<3;j++){unsigned m=s->mask[243+9*band_boxes[id][j]+d]&FULL;
  loss[0]+=pop9(m&~expand[ax][(a>>(3*j))&7]);loss[1]+=pop9(m&~expand[ax][(b>>(3*j))&7]);}
 unsigned lo=loss[0]<loss[1]?loss[0]:loss[1];return 3*lo+loss[0]+loss[1];
}
