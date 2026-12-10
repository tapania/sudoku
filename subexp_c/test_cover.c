#define main cover_main
#include "cover.c"
#undef main
static int observed[5],maxsize,expected[5][4],kk;
static void inspect(Cover*c,Run*z,const unsigned char*a){(void)z;int sz=0;for(int i=0;i<c->m;i++)sz+=!a||a[i];if(sz>maxsize)maxsize=sz;for(int j=0;j<kk;j++){int ok=1;for(int i=0;i<c->b;i++)ok&=!a||a[expected[j][i]];observed[j]|=ok;}}
static void product_cover(Cover*c,int b){c->b=b;c->u=4*b;c->m=b*b*b*b;c->N=b;c->rows=mem(c->m,sizeof(Row));for(int i=0;i<c->m;i++){int a=i;for(int j=3;j>=0;j--){c->rows[i].v[j]=j*b+a%b;a/=b;}}incidence(c);}
static void first(Cover*c,unsigned char*x,int*S,int k,int start){if(k==c->b){if(kk<5){memcpy(expected[kk++],S,k*sizeof(int));}return;}for(int i=start;i<c->m&&kk<5;i++)if(subset(c->rows+i,x)){S[k]=i;mark(c->rows+i,x,0);first(c,x,S,k+1,i+1);mark(c->rows+i,x,1);}}
static unsigned seed=1234567;static unsigned rnd(void){seed^=seed<<13;seed^=seed>>17;seed^=seed<<5;return seed;}
int main(void){
 init9();for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++){unsigned s=0;for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)if(i!=j&&i!=k&&j!=k&&(a>>i&1)&&(b>>j&1)&&(c>>k&1))s|=1u<<i|1u<<(3+j)|1u<<(6+k);assert(s==band_support[a|(b<<3)|(c<<6)]);}puts("512 exact matching table checks passed");
 Cover c={0};product_cover(&c,3);unsigned char x[16];memset(x,1,12);int S[4];first(&c,x,S,0,0);assert(kk==5);
 for(int K=1;K<=5;K++){if(K==3||K==4)continue;memset(observed,0,sizeof observed);maxsize=0;Run z={.K=K,.ell=2,.backend=-1,.inspect=inspect};run_cover(&c,&z,1);assert(!z.limit);for(int j=0;j<K;j++)assert(observed[j]);assert(z.containers>1);printf("81-row branching case K=%d d=%d containers=%llu maxsize=%d canonical_checks=%llu preserved=%d\n",K,z.d,(unsigned long long)z.containers,maxsize,(unsigned long long)z.checks,K);}
 release(&c);
 for(int t=0;t<120;t++){Cover p={0};product_cover(&p,3);free(p.off);free(p.inc);for(int i=p.m-1;i>0;i--){int j=rnd()%(i+1);Row r=p.rows[i];p.rows[i]=p.rows[j];p.rows[j]=r;}p.m=10+rnd()%45;incidence(&p);memset(x,1,12);Run z={0};int start=rnd()%p.m;int a=cap_count(&p,x,12,start,1000000),b=ie_count(&p,x,12,start,1000000,&z);assert(a==b&&z.ie==1);release(&p);}puts("120 signed inclusion-exclusion comparisons (12-bit residual universe) passed");
 return 0;
}
