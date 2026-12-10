/* Independent brute-force reference for one-digit contraction. */
#include "fast9_fiber.c"
static uint32_t rng=123456789u;
static unsigned rnd(unsigned n){rng^=rng<<13;rng^=rng>>17;rng^=rng<<5;return rng%n;}
int main(void){init9();template_init();unsigned good=0,bad=0;
 for(unsigned trial=0;trial<3000;trial++){
  State9 s={0};Queue9 q={0};Solve9 z={.jmode=47,.mode=1};unsigned h[3],v[3],m[9],eh[3]={0},ev[3]={0},em[9]={0};
  for(unsigned i=0;i<6;i++)s.config[9*i]=3|rnd(64); // >=2 options on both axes
  for(unsigned i=0;i<3;i++){h[i]=s.config[9*i];v[i]=s.config[27+9*i];}
  for(unsigned i=0;i<9;i++)m[i]=trial%2?rnd(512):511u&~(1u<<rnd(9));
  for(unsigned row=0;row<729;row++){Row9*a=&rows9[row];if(row%9==0&&!(m[(a->c[3]-243)/9]&a->bit[3]))continue;for(unsigned i=0;i<4;i++)s.mask[a->c[i]]|=a->bit[i];}
  for(unsigned i=0;i<6;i++)s.total[i]=pop9(s.config[i*9]);
  for(unsigned a=0;a<6;a++)if(h[0]>>a&1)for(unsigned b=0;b<6;b++)if(h[1]>>b&1)for(unsigned c=0;c<6;c++)if(h[2]>>c&1)
  for(unsigned d=0;d<6;d++)if(v[0]>>d&1)for(unsigned e=0;e<6;e++)if(v[1]>>e&1)for(unsigned f=0;f<6;f++)if(v[2]>>f&1){
   unsigned hh[3]={a,b,c},vv[3]={d,e,f},cells[9],ok=1;for(unsigned i=0;i<3;i++)for(unsigned j=0;j<3;j++){unsigned t=3*perm9[hh[i]][j]+perm9[vv[j]][i];cells[3*i+j]=1u<<t;if(!(m[3*i+j]&cells[3*i+j]))ok=0;}
   if(ok){for(unsigned i=0;i<3;i++){eh[i]|=1u<<hh[i];ev[i]|=1u<<vv[i];}for(unsigned i=0;i<9;i++)em[i]|=cells[i];}
  }
  int result=template_digit(&s,&q,&z,0,216);
  if(!eh[0]){assert(result<0);bad++;continue;}
  assert(result>=0);good++;for(unsigned i=0;i<3;i++){assert(s.config[9*i]==eh[i]);assert(s.config[27+9*i]==ev[i]);}for(unsigned i=0;i<9;i++)assert((s.mask[243+9*i]&FULL)==em[i]);
 }
 printf("3000 exact template contraction comparisons (%u feasible, %u infeasible) passed\n",good,bad);
}
