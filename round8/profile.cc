#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <vector>
#include <array>
#include <algorithm>
#include <cstdint>
#include <string>
#include "tdoku.h"
extern "C" unsigned meta9(const unsigned char*,unsigned,unsigned,unsigned,int,unsigned char*,uint64_t*,unsigned*);
using P=std::array<unsigned char,81>;
struct Config {unsigned delay,cap;};
static const Config opts[]={{8,8},{0,8},{4,8},{16,8},{32,8},{64,8},{8,4},{8,16},{8,32},{8,216},{0,0},{16,16},{32,16},{0,16}};
static bool valid(const P&p,const unsigned char*g){unsigned r[9]={},c[9]={},b[9]={};for(int i=0;i<81;i++){if(g[i]<1||g[i]>9||(p[i]&&p[i]!=g[i]))return false;unsigned m=1u<<(g[i]-1);int j=i/9,k=i%9,l=j/3*3+k/3;if((r[j]|c[k]|b[l])&m)return false;r[j]|=m;c[k]|=m;b[l]|=m;}return true;}
int main(int argc,char**argv){printf("corpus,i,config,delay,cap,f0,f1,f2,f3,f4,f5,ns,nodes,count\n");for(int a=1;a<argc;a++){FILE*f=fopen(argv[a],"r");if(!f)return 2;const char*name=strrchr(argv[a],'/');name=name?name+1:argv[a];char line[256];unsigned i=0;while(fgets(line,sizeof line,f)){if(line[0]=='#')continue;if(strcspn(line,"\r\n")!=81)return 3;P p;for(int j=0;j<81;j++){if(line[j]=='0')line[j]='.';p[j]=line[j]=='.'?0:line[j]-'0';}line[81]=0;size_t guesses;char sol[82];size_t ref=TdokuSolverDpllTriadSimd(line,2,0,sol,&guesses);unsigned nc=sizeof(opts)/sizeof(opts[0]);for(unsigned k=0;k<nc;k++){unsigned idx=(k+i)%nc;auto cfg=opts[idx];unsigned char g[162];uint64_t st[3];unsigned ft[6];unsigned n=0;std::array<double,5> t;for(int rep=0;rep<5;rep++){auto begin=std::chrono::steady_clock::now();n=meta9(p.data(),2,cfg.delay,cfg.cap,-1,g,st,ft);auto end=std::chrono::steady_clock::now();t[rep]=std::chrono::duration<double,std::nano>(end-begin).count();if(n!=ref)abort();for(unsigned j=0;j<n;j++)if(!valid(p,g+81*j))abort();if(n==2&&!memcmp(g,g+81,81))abort();}std::sort(t.begin(),t.end());printf("%s,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%.0f,%llu,%u\n",name,i,idx,cfg.delay,cfg.cap,ft[0],ft[1],ft[2],ft[3],ft[4],ft[5],t[2],(unsigned long long)st[0],n);}i++;}fclose(f);fflush(stdout);}}
