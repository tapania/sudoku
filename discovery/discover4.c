#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
static uint8_t grids[288][16],g[16]; static int ng;
static uint16_t t[16];static int nt;
static void gen(int p){if(p==16){assert(ng<288);memcpy(grids[ng++],g,16);return;}for(int d=0;d<4;d++){int ok=1;for(int q=0;q<p;q++)if(g[q]==d&&(q/4==p/4||q%4==p%4||(q/8==p/8&&q%4/2==p%4/2)))ok=0;if(ok){g[p]=d;gen(p+1);}}}
static void templates(int r,int cols,int boxes,uint16_t m){if(r==4){assert(nt<16);t[nt++]=m;return;}for(int c=0;c<4;c++)if(!(cols>>c&1)&&!(boxes>>(c/2)&1))templates(r+1,cols|1<<c,r%2?0:boxes|1<<(c/2),m|1<<(4*r+c));}
static int closure(int idx,int clues,int mode){uint16_t dom[4]={0};uint16_t r[4][4][16]={0};for(int d=0;d<4;d++){int mask=0;for(int i=0;i<16;i++)if(grids[idx][i]==d)mask|=1<<i;for(int a=0;a<nt;a++)if((t[a]&clues)==(mask&clues))dom[d]|=1<<a;}
for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j)for(int a=0;a<nt;a++)if(dom[i]>>a&1)for(int b=0;b<nt;b++)if((dom[j]>>b&1)&&!(t[a]&t[b]))r[i][j][a]|=1<<b;
int change;do{change=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int a=0;a<nt;a++)for(int b=0;b<nt;b++)if(r[i][j][a]>>b&1){int k[2],z=0;for(int h=0;h<4;h++)if(h!=i&&h!=j)k[z++]=h;unsigned s=r[i][k[0]][a]&r[j][k[0]][b],v=r[i][k[1]][a]&r[j][k[1]][b];int ok=s&&v;if(ok&&mode){ok=0;while(s){int c=__builtin_ctz(s);s&=s-1;if(r[k[0]][k[1]][c]&v){ok=1;break;}}}if(!ok){r[i][j][a]&=~(1<<b);r[j][i][b]&=~(1<<a);change=1;}}}while(change);
for(int i=0;i<4;i++){int count=0;for(int a=0;a<nt;a++){int ok=1;for(int j=0;j<4;j++)if(i!=j&&!r[i][j][a])ok=0;count+=ok;}if(count!=1)return 0;}return 1;}
int main(void){gen(0);templates(0,0,0,0);assert(ng==288&&nt==16);unsigned unique=0,stalls=0,fused=0,canonical=0;for(int j=0;j<ng;j++)if(grids[j][0]==0&&grids[j][1]==1&&grids[j][2]==2&&grids[j][3]==3){canonical++;uint8_t ambiguous[65536]={0};for(int k=0;k<ng;k++)if(k!=j){unsigned agree=0;for(int i=0;i<16;i++)if(grids[k][i]==grids[j][i])agree|=1<<i;for(unsigned s=agree;;s=(s-1)&agree){ambiguous[s]=1;if(!s)break;}}
for(int mask=0;mask<65536;mask++)if(!ambiguous[mask]){unique++;if(!closure(j,mask,0)){stalls++;if(closure(j,mask,1))fused++;if(stalls<=3){printf("stall ");for(int i=0;i<16;i++)putchar(mask>>i&1?'1'+grids[j][i]:'.');puts("");}}}}
printf("grids=%d canonical=%u templates=%d unique_canonical=%u all_unique=%u path_stalls=%u fused_rescues=%u\n",ng,canonical,nt,unique,unique*24,stalls,fused);}
