/* Exact real quadratic Gauss sum over GF(2), up to 64 variables.
 * Return sign; exponent gives |sum|=2^exponent when sign != 0.
 * Inputs: symmetric alternating polar adjacency, linear mask, constant.
 */
#include <stdint.h>
#include <string.h>
int gauss64(unsigned d,const uint64_t *adj,uint64_t linear,unsigned constant,unsigned *exponent){
    if(d>64)return -2;
    uint64_t A[64]={0},live=d==64?UINT64_MAX:((UINT64_C(1)<<d)-1);
    memcpy(A,adj,d*sizeof *A);linear&=live;unsigned pairs=0;constant&=1;
    while(live){
        uint64_t z=live;unsigned i=0;while(z){i=__builtin_ctzll(z);if(A[i]&live)break;z&=z-1;}
        if(!z)break;
        unsigned j=__builtin_ctzll(A[i]&live);uint64_t x=UINT64_C(1)<<i,y=UINT64_C(1)<<j;
        live&=~(x|y);uint64_t L=A[i]&live,M=A[j]&live;unsigned lc=(linear>>i)&1,mc=(linear>>j)&1;
        constant^=lc&mc;linear^=(L&M)^(lc?M:0)^(mc?L:0);linear&=live;
        for(uint64_t a=L|M;a;a&=a-1){unsigned k=__builtin_ctzll(a);uint64_t bit=UINT64_C(1)<<k;
            if(L&bit)A[k]^=M;if(M&bit)A[k]^=L;A[k]&=~bit;
        }
        pairs++;
    }
    *exponent=d-pairs;
    if(linear&live)return 0;
    return constant?-1:1;
}
