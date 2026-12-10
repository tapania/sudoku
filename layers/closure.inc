/* Optional local projection of layered representatives. Every reduction
 * preserves the global count capped at K, not all solutions when count>K. */
static int closure_mode=0,localrounds,localremoved,pairremoved,closure_skip;
static void refactor(void){for(int e=0;e<9;e++){ranks[e]=factor_box(e);for(int s=0;s<2;s++)for(int a=0;a<P;a++){u64 x=0;for(int i=0;i<ranks[e];i++)if(bv[s][e][a][i])x|=1ULL<<i;vec[s][e][a]=x;}}}
static void refresh_support(void){memset(dom,0,sizeof dom);memset(supports,0,sizeof supports);memset(dc,0,sizeof dc);for(int v=0;v<6;v++)for(size_t j=0;j<nl[v];j++)for(int a=0;a<3;a++){int s=v/3,e=es[v][a],p=labels[v][j].p[a];if(!dom[s][e][p]){dom[s][e][p]=1;supports[s][e][p/64]|=1ULL<<(p%64);dc[s][e]++;}}}
static int close_labels(void){int change;do{refresh_support();change=0;for(int v=0;v<6;v++){size_t n=0;for(size_t j=0;j<nl[v];j++){Label l=labels[v][j];int good=1;for(int a=0;a<3;a++){if(!intersects(compat[l.p[a]],supports[1-v/3][es[v][a]])){good=0;break;}}if(good)labels[v][n++]=l;}change|=n!=nl[v];nl[v]=n;if(!n)return 0;}}while(change);return 1;}
/* Build K greedy basis layers on all internally compatible choices in a
 * one- or two-node cluster. Restrict its vertex domains to projections of
 * retained tuples. Projection may add back tuples, so the resulting set
 * is between the representative-restricted set and the old set. */
static int project_cluster(int v,int w){unsigned used=(1u<<v)|(w<0?0:1u<<w),f=vm(v)^(w<0?0:vm(w));size_t D=cutdim(f),words=(D+63)/64,M=nl[v],N=w<0?1:nl[w];
 if(!D)return 0;
 if(D>100000||M*N>150000||D*K*sizeof(u64*)+2*words*sizeof(u64)>32ULL*1024*1024){closure_skip++;return 1;}
 u64 **piv=alloc(D*K*sizeof *piv),*raw=alloc(words*sizeof *raw),*row=alloc(words*sizeof *row);size_t memory=D*K*sizeof *piv+2*words*sizeof *raw;u8 *mv=alloc(M),*mw=alloc(N);int ok=1;u64 old_enum=enumsteps,old_xor=xorwords;
 for(size_t i=0;i<M&&ok;i++)for(size_t j=0;j<N&&ok;j++){State x={{0}};x.id[v]=i;if(w>=0){x.id[w]=j;if(!fits(x,w,j,1u<<v))continue;}memset(raw,0,words*sizeof *raw);if(!row_for(x,used,f,raw)||enumsteps-old_enum>5000000ULL){ok=0;break;}int added=0;
  for(int l=0;l<K&&!added&&ok;l++){memcpy(row,raw,words*sizeof *row);for(int z=(int)words-1;z>=0;){if(!row[z]){z--;continue;}size_t h=(size_t)z*64+63-__builtin_clzll(row[z]);u64 **q=&piv[(size_t)l*D+h];if(!*q){if(memory+words*sizeof *row>32ULL*1024*1024){ok=0;break;}*q=alloc(words*sizeof *row);memcpy(*q,row,words*sizeof *row);memory+=words*sizeof *row;mv[i]=mw[j]=1;added=1;break;}xorwords+=(u64)z+1;if(xorwords-old_xor>20000000ULL){ok=0;break;}for(int k=0;k<=z;k++)row[k]^=(*q)[k];}}
 }
 for(size_t j=0;j<D*K;j++){free(piv[j]);}free(piv);free(raw);free(row);
 if(ok){size_t m=0,n=0;for(size_t i=0;i<M;i++)if(mv[i])labels[v][m++]=labels[v][i];if(w>=0){for(size_t j=0;j<N;j++)if(mw[j])labels[w][n++]=labels[w][j];}else n=1;int delta=(int)(M+N-m-n);if(w<0)localremoved+=delta;else pairremoved+=delta;nl[v]=m;if(w>=0)nl[w]=n;ok=m&&n?1:0;}else{closure_skip++;ok=1;}
 free(mv);free(mw);return ok;
}
static int rank_closure(void){localrounds=localremoved=pairremoved=closure_skip=0;if(!closure_mode)return 1;int last;
 do{last=localremoved+pairremoved;localrounds++;if(!close_labels())return 0;refactor();for(int v=0;v<6;v++)if(!project_cluster(v,-1))return 0;
 if(closure_mode>1)for(int v=0;v<3;v++)for(int w=3;w<6;w++)if(!project_cluster(v,w))return 0;
 }while(last!=localremoved+pairremoved);if(!close_labels())return 0;refactor();return 1;}
