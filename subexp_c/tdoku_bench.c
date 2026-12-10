/* Optional upstream Tdoku benchmark adapter; build against Tdoku's library.
 * K=1 calls SolveSudoku; K>=2 enumerates and captures actual witnesses. */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <assert.h>
#include "tdoku.h"
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
typedef struct{char *grids;size_t n,K;} Result;
static void save(const char*g,void*arg){Result*r=arg;assert(r->n<r->K);memcpy(r->grids+81*r->n++,g,81);}
static int valid(const char*p,const char*g){unsigned r[9]={0},c[9]={0},b[9]={0};for(int i=0;i<81;i++){if(g[i]<'1'||g[i]>'9'||(p[i]!='.'&&p[i]!=g[i]))return 0;unsigned m=1u<<(g[i]-'1');int j=i/9,k=i%9,l=j/3*3+k/3;if((r[j]|c[k]|b[l])&m)return 0;r[j]|=m;c[k]|=m;b[l]|=m;}return 1;}
int main(int argc,char**argv){if(argc!=4)return 2;size_t K=(size_t)atoi(argv[2]);int reps=atoi(argv[3]);if(!K||K>10000||reps<1)return 2;FILE*f=fopen(argv[1],"r");if(!f)return 2;char line[512];Result res={calloc(K,81),0,K};if(!res.grids)return 2;puts("name,count,seconds,solutions");while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81)return 2;for(int i=0;i<81;i++)if(p[i]=='0')p[i]='.';size_t n=0;double t=now();for(int rep=0;rep<reps;rep++){res.n=0;if(K==1){size_t guesses=0;n=SolveSudoku(p,1,0,res.grids,&guesses);res.n=n;}else n=Enumerate(p,K,save,&res);assert(n==res.n);}double dt=(now()-t)/reps;for(size_t j=0;j<n;j++){assert(valid(p,res.grids+81*j));for(size_t k=0;k<j;k++)assert(memcmp(res.grids+81*j,res.grids+81*k,81));}printf("%s,%zu,%.9f,",line,n,dt);for(size_t j=0;j<n;j++){if(j)putchar(':');printf("%.81s",res.grids+81*j);}puts("");}free(res.grids);fclose(f);return 0;}
