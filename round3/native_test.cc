#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <array>
#include <vector>
#include "tdoku.h"
extern "C" unsigned fast9(const unsigned char*,const unsigned char*,unsigned,int,unsigned char*,uint64_t*);
extern "C" void joint9_stats(uint64_t*);
static bool valid(const unsigned char*p,const unsigned char*g){unsigned r[9]={},c[9]={},b[9]={};for(int i=0;i<81;i++){if(g[i]<1||g[i]>9||(p[i]&&p[i]!=g[i]))return false;unsigned m=1u<<(g[i]-1);int x=i/9,y=i%9,z=x/3*3+y/3;if((r[x]|c[y]|b[z])&m)return false;r[x]|=m;c[y]|=m;b[z]|=m;}return true;}
int main(int argc,char**argv){unsigned long long checks=0,affcalls[85]={},affhits[85]={};bool automatic=argc>1&&!strcmp(argv[1],"--auto");std::vector<int> modes=automatic?std::vector<int>{29,54,64,70,71,72,73,74,75,76,78,80,81,83}:std::vector<int>{23,54,63,64,70,71,72,73,74,75,76,77,78,79,80,81,82,83,84};for(int file=automatic?2:1;file<argc;file++){FILE*f=fopen(argv[file],"r");if(!f)return 2;char line[1024];while(fgets(line,sizeof line,f)){if(line[0]=='#')continue;if(strcspn(line,"\r\n")!=81)return 2;line[81]=0;unsigned char p[81],out[162];for(int i=0;i<81;i++){if(line[i]=='0')line[i]='.';p[i]=line[i]=='.'?0:line[i]-'0';}size_t g=0;char sol[82];size_t ref=TdokuSolverDpllTriadSimd(line,2,0,sol,&g);for(int mode:modes){uint64_t stats[3],a[2];unsigned n=fast9(p,nullptr,2,mode,out,stats);if(n!=ref){fprintf(stderr,"mismatch mode %d count %d vs %zu %s\n",mode,n,ref,line);return 1;}for(unsigned j=0;j<n;j++)if(!valid(p,out+81*j))abort();if(n==2&&!memcmp(out,out+81,81))abort();joint9_stats(a);affcalls[mode]+=a[0];affhits[mode]+=a[1];checks++;}}fclose(f);}printf("%llu native capped count and witness comparisons passed\n",checks);for(int mode:modes)printf("mode %d affine attempts %llu completions %llu\n",mode,affcalls[mode],affhits[mode]);}
