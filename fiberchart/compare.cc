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
extern "C" unsigned fast9(const unsigned char*,const unsigned char*,unsigned,int,unsigned char*,uint64_t*);
extern "C" unsigned fast9_baseline(const unsigned char*,const unsigned char*,unsigned,int,unsigned char*,uint64_t*);
using P=std::array<char,82>;
struct Result {size_t n; char g[2][81]; size_t saved; uint64_t nodes;};
static void save(const char*g,void*arg){auto*r=(Result*)arg; if(r->saved>=2)abort();memcpy(r->g[r->saved++],g,81);}
static Result solve(const P&p,int engine,int k){Result r{};if(engine==0||engine==1){size_t guesses=0;if(engine==0&&k==2)r.n=TdokuEnumerate(p.data(),k,save,&r);else {r.n=TdokuSolverDpllTriadSimd(p.data(),k,0,r.g[0],&guesses);r.saved=k==1?r.n:0;}r.nodes=guesses;}else{unsigned char a[81],out[162];uint64_t st[3];for(int i=0;i<81;i++)a[i]=p[i]=='.'?0:p[i]-'0';r.n=engine==90?fast9_baseline(a,nullptr,k,1,out,st):fast9(a,nullptr,k,engine-2,out,st);r.saved=r.n;r.nodes=st[0];for(size_t j=0;j<r.n;j++)for(int i=0;i<81;i++)r.g[j][i]=out[j*81+i]+'0';}return r;}
static bool valid(const P&p,const char*g){unsigned r[9]={},c[9]={},b[9]={};for(int i=0;i<81;i++){if(g[i]<'1'||g[i]>'9'||(p[i]!='.'&&p[i]!=g[i]))return false;unsigned m=1u<<(g[i]-'1');int j=i/9,k=i%9,l=j/3*3+k/3;if((r[j]|c[k]|b[l])&m)return false;r[j]|=m;c[k]|=m;b[l]|=m;}return true;}
static uint64_t hash(const Result&r){uint64_t h=r.n;for(size_t j=0;j<r.saved;j++)for(char c:r.g[j])h=h*31+(unsigned)c;return h;}
int main(int argc,char**argv){if(argc!=4)return 2;int rounds=atoi(argv[2]),k=atoi(argv[3]);if(k<1||k>2)return 2;FILE*f=fopen(argv[1],"r");if(!f)return 2;char line[1024];std::vector<P> ps;while(fgets(line,sizeof line,f)){if(line[0]=='#')continue;P p{};if(strcspn(line,"\r\n")!=81)return 3;for(int i=0;i<81;i++){char c=line[i];if(c=='0')c='.';if(c!='.'&&(c<'1'||c>'9'))return 3;p[i]=c;}ps.push_back(p);}fclose(f);if(ps.empty())return 2;std::vector<int> engines={0,25,35,37,38,39,40,41,42};std::vector<size_t> expected;for(auto&p:ps){auto r=solve(p,0,k);expected.push_back(r.n);for(size_t j=0;j<r.saved;j++)if(!valid(p,r.g[j]))abort();}auto name=[](int e){switch(e){case 0:return "tdoku-witness";case 90:return "previous-direct";case 25:return "cached";case 29:return "affine-root";case 30:return "affine-late";case 32:return "chart-root";case 33:return "chart-affine";case 34:return "chart-late";case 35:return "shared-root";case 36:return "shared-late";case 37:return "overlap-root";case 38:return "overlap-late";case 39:return "all-overlap-root";case 40:return "all-overlap-late";case 41:return "short-overlap-root";case 42:return "short-overlap-late";default:return "unknown";}};for(int e:engines){size_t counts[3]={};uint64_t nodes=0;for(size_t i=0;i<ps.size();i++){auto r=solve(ps[i],e,k);if(r.n!=expected[i]){fprintf(stderr,"count mismatch %zu %d\n",i,e);return 4;}for(size_t j=0;j<r.saved;j++)if(!valid(ps[i],r.g[j]))abort();if(r.saved==2&&memcmp(r.g[0],r.g[1],81)==0)abort();counts[r.n]++;nodes+=r.nodes;}
std::vector<double> times;uint64_t checksum=0;for(int j=0;j<rounds;j++){auto t=std::chrono::steady_clock::now();uint64_t h=0;for(auto&p:ps)h+=hash(solve(p,e,k));auto end=std::chrono::steady_clock::now();times.push_back(std::chrono::duration<double>(end-t).count()*1e6/ps.size());if(j&&h!=checksum)abort();checksum=h;}std::sort(times.begin(),times.end());printf("%s,%d,%zu,%zu,%zu,%zu,%.4f,%.4f,%.4f,%llu,%llu\n",name(e),k,ps.size(),counts[0],counts[1],counts[2],times[times.size()/2],times.front(),times.back(),(unsigned long long)nodes,(unsigned long long)checksum);fflush(stdout);} }
