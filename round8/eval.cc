/* Independent held-out timing with interleaved engines and actual old binary. */
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <vector>
#include <array>
#include <algorithm>
#include <cstdint>
#include <string>
#include <random>
#include "tdoku.h"
extern "C" unsigned meta9(const unsigned char*,unsigned,unsigned,unsigned,int,unsigned char*,uint64_t*,unsigned*);
extern "C" unsigned previous9(const unsigned char*,const unsigned char*,unsigned,int,unsigned char*,uint64_t*);
using P=std::array<unsigned char,81>;
struct Result {unsigned n=0,saved=0;unsigned char g[162];uint64_t nodes=0;};
static bool valid(const P&p,const unsigned char*g){unsigned r[9]={},c[9]={},b[9]={};for(int i=0;i<81;i++){if(g[i]<1||g[i]>9||(p[i]&&p[i]!=g[i]))return false;unsigned m=1u<<(g[i]-1);int j=i/9,k=i%9,l=j/3*3+k/3;if((r[j]|c[k]|b[l])&m)return false;r[j]|=m;c[k]|=m;b[l]|=m;}return true;}
static void save(const char*g,void*arg){auto*r=(Result*)arg;if(r->saved>=2)abort();for(unsigned i=0;i<81;i++)r->g[81*r->saved+i]=g[i]-'0';r->saved++;}
static Result solve(const P&p,const char*line,unsigned e){Result r;uint64_t st[3];if(e==0)r.n=previous9(p.data(),nullptr,2,54,r.g,st);else if(e==3){r.n=TdokuEnumerate(line,2,save,&r);if(r.n!=r.saved)abort();return r;}else r.n=meta9(p.data(),2,e==2?0:8,8,e==1?0:-1,r.g,st,nullptr);r.saved=r.n;r.nodes=st[0];return r;}
int main(int argc,char**argv){std::mt19937 rng(519264);printf("corpus,i,engine,ns,nodes,count\n");for(int a=1;a<argc;a++){FILE*f=fopen(argv[a],"r");if(!f)return 2;const char*name=strrchr(argv[a],'/');name=name?name+1:argv[a];char line[256];unsigned i=0;while(fgets(line,sizeof line,f)){if(line[0]=='#')continue;if(strcspn(line,"\r\n")!=81)return 3;P p;for(int j=0;j<81;j++){if(line[j]=='0')line[j]='.';p[j]=line[j]=='.'?0:line[j]-'0';}line[81]=0;size_t guesses;char sol[82];size_t ref=TdokuSolverDpllTriadSimd(line,2,0,sol,&guesses);std::array<unsigned,5> order={0,1,2,3,4};std::array<double,9> t[5];uint64_t nodes[5]={};for(int rep=-1;rep<9;rep++){std::shuffle(order.begin(),order.end(),rng);for(unsigned e:order){auto begin=std::chrono::steady_clock::now();auto r=solve(p,line,e);auto end=std::chrono::steady_clock::now();if(rep>=0)t[e][rep]=std::chrono::duration<double,std::nano>(end-begin).count();if(r.n!=ref||r.n!=r.saved)abort();for(unsigned j=0;j<r.n;j++)if(!valid(p,r.g+81*j))abort();if(r.n==2&&!memcmp(r.g,r.g+81,81))abort();nodes[e]=r.nodes;}}for(unsigned e=0;e<5;e++){std::sort(t[e].begin(),t[e].end());printf("%s,%u,%u,%.0f,%llu,%zu\n",name,i,e,t[e][4],(unsigned long long)nodes[e],ref);}i++;}fclose(f);fflush(stdout);}}
