/* Adapted Kudoku benchmark reference. Based on Attractive Chaos's 2011
 * sudoku_v1.c and the capped wrapper in t-dillon/tdoku/other/kudoku.
 * Repairs missing loop braces in the retrieved snapshot and replaces signed
 * left shift by multiplication; explicit clue validation and timing wrapper.
 * Not a claim of byte-identical upstream source.
 *
 * Copyright (c) 2011 by Attractive Chaos <attractor@live.co.uk>
 * Permission is hereby granted, free of charge, to any person obtaining
 * a copy of this software and associated documentation files (the
 * "Software"), to deal in the Software without restriction, including
 * without limitation the rights to use, copy, modify, merge, publish,
 * distribute, sublicense, and/or sell copies of the Software, and to
 * permit persons to whom the Software is furnished to do so, subject to
 * the following conditions:
 * The above copyright notice and this permission notice shall be
 * included in all copies or substantial portions of the Software.
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
 * MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
 * IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
 * CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
 * TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
 * SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <stdio.h>
#include <time.h>
#include <assert.h>
typedef struct{uint16_t r[324][9],c[729][4];} sdaux_t;
static sdaux_t aux;
static void init(void){int nr[324]={0};for(int i=0,r=0;i<9;i++)for(int j=0;j<9;j++)for(int k=0;k<9;k++,r++){aux.c[r][0]=9*i+j;aux.c[r][1]=(i/3*3+j/3)*9+k+81;aux.c[r][2]=9*i+k+162;aux.c[r][3]=9*j+k+243;for(int z=0;z<4;z++){int c=aux.c[r][z];aux.r[c][nr[c]++]=r;}}}
static inline int sd_update(int8_t sr[729],uint8_t sc[324],int r,int v){int min=10,min_c=0;for(int c2=0;c2<4;c2++)sc[aux.c[r][c2]]+=v*128;for(int c2=0;c2<4;c2++){int c=aux.c[r][c2];if(v>0){for(int r2=0;r2<9;r2++){int rr=aux.r[c][r2];if(sr[rr]++!=0)continue;for(int j=0;j<4;j++){int cc=aux.c[rr][j];if(--sc[cc]<min)min=sc[cc],min_c=cc;}}}else{for(int r2=0;r2<9;r2++){int rr=aux.r[c][r2];if(--sr[rr]!=0)continue;const uint16_t*p=aux.c[rr];++sc[p[0]];++sc[p[1]];++sc[p[2]];++sc[p[3]];}}}return min<<16|min_c;}
static int solve(const char*s,char*out,int limit){int8_t sr[729]={0},cr[81];uint8_t sc[324];int16_t cc[81];int i,j,r,c,r2,dir,cand,n=0,min=0,hints=0;memset(sc,9,sizeof sc);memset(cr,-1,sizeof cr);for(i=0;i<81;i++){int a=s[i]>='1'&&s[i]<='9'?s[i]-'1':-1;if(a>=0){r=i*9+a;if(sr[r])return 0;sd_update(sr,sc,r,1);++hints;}cc[i]=-1;out[i]=s[i];}out[81]=0;
 for(i=0,dir=1,cand=10<<16;;){while(i>=0&&i<81-hints){if(dir==1){min=cand>>16;cc[i]=cand&0xffff;if(min>1)for(c=0;c<324;c++)if(sc[c]<min){min=sc[c];cc[i]=c;if(min<=1)break;}if(min==0||min==10){cr[i--]=dir=-1;}}if(i<0)break;c=cc[i];if(dir==-1&&cr[i]>=0)sd_update(sr,sc,aux.r[c][cr[i]],-1);for(r2=cr[i]+1;r2<9;r2++)if(sr[aux.r[c][r2]]==0)break;if(r2<9){cand=sd_update(sr,sc,aux.r[c][r2],1);cr[i++]=r2;dir=1;}else cr[i--]=dir=-1;}if(i<0)break;for(j=0;j<i;j++){r=aux.r[cc[j]][cr[j]];out[r/9]='1'+r%9;}++n;--i;dir=-1;if(n==limit)break;}return n;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static int valid(const char*p,const char*g){unsigned r[9]={0},c[9]={0},b[9]={0};for(int i=0;i<81;i++){if(g[i]<'1'||g[i]>'9'||(p[i]>='1'&&p[i]<='9'&&p[i]!=g[i]))return 0;unsigned m=1u<<(g[i]-'1');int j=i/9,k=i%9,l=j/3*3+k/3;if((r[j]|c[k]|b[l])&m)return 0;r[j]|=m;c[k]|=m;b[l]|=m;}return 1;}
int main(int argc,char**argv){if(argc!=4)return 2;int K=atoi(argv[2]),reps=atoi(argv[3]);if(K<1||reps<1)return 2;double t=now();init();fprintf(stderr,"init_seconds=%.9f\n",now()-t);FILE*f=fopen(argv[1],"r");if(!f)return 2;char line[512];puts("name,count,seconds,solution");while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;*p++=0;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81)return 2;int v=0;char g[82]={0};t=now();for(int j=0;j<reps;j++)v=solve(p,g,K);double dt=(now()-t)/reps;if(v&&!valid(p,g))return 3;printf("%s,%d,%.9f,%s\n",line,v,dt,v?g:"");}fclose(f);return 0;}
