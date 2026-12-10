#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
int gauss64(unsigned,const uint64_t*,uint64_t,unsigned,unsigned*);
static uint64_t st=519273;
static uint64_t rnd(void){st^=st<<13;st^=st>>7;st^=st<<17;return st;}
int main(void){
 for(unsigned k=0;k<2000;k++){
  unsigned d=k<1000?1+rnd()%12:64;uint64_t A[64]={0},l=rnd();unsigned c=rnd()&1,e=0;
  for(unsigned i=0;i<d;i++)for(unsigned j=0;j<i;j++)if(rnd()&1){A[i]|=UINT64_C(1)<<j;A[j]|=UINT64_C(1)<<i;}
  int s=gauss64(d,A,l,c,&e);assert(s>=-1&&s<=1&&e<=d);
  if(d<=12){int ref=0;for(uint64_t w=0;w<(UINT64_C(1)<<d);w++){
   unsigned q=c^__builtin_parityll(l&w);for(unsigned i=0;i<d;i++)if(w>>i&1)q^=__builtin_parityll(A[i]&w&((UINT64_C(1)<<i)-1));ref+=q?-1:1;
  }assert(ref==s*(1<<e));}
 }
 puts("ASan/UBSan 2000 native Gauss controls, 1000 independent brute sums passed");
}
