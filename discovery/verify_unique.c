#define main oldmain
#include "fusion_solver.c"
#undef main
static int count(char *g,int *r,int *c,int *b,int limit){int best=-1,mask=0,n=10;for(int i=0;i<81;i++)if(g[i]=='.'){int m=511&~(r[i/9]|c[i%9]|b[i/27*3+i%9/3]),k=__builtin_popcount(m);if(!k)return 0;if(k<n){n=k;best=i;mask=m;if(n==1)break;}}if(best<0)return 1;int x=best/9,y=best%9,z=best/27*3+y/3,total=0;while(mask&&total<limit){int d=__builtin_ctz(mask),m=1<<d;mask^=m;g[best]='1'+d;r[x]|=m;c[y]|=m;b[z]|=m;total+=count(g,r,c,b,limit-total);r[x]^=m;c[y]^=m;b[z]^=m;g[best]='.';}return total;}
static int unique(const char *p){char g[82];strcpy(g,p);int r[9]={0},c[9]={0},b[9]={0};for(int i=0;i<81;i++)if(g[i]!='.'){int m=1<<(g[i]-'1'),k=i/27*3+i%9/3;if((r[i/9]|c[i%9]|b[k])&m)return 0;r[i/9]|=m;c[i%9]|=m;b[k]|=m;}return count(g,r,c,b,2)==1;}
int main(int argc,char **argv){if(argc!=2)return 2;FILE*f=fopen(argv[1],"r");if(!f)return 2;char line[512];int n=0,u=0;while(fgets(line,sizeof line,f)){char*p=strchr(line,'\t');if(!p)return 2;p++;p[strcspn(p,"\r\n")]=0;if(strlen(p)!=81)return 2;for(int i=0;i<81;i++)if(p[i]=='0')p[i]='.';n++;u+=unique(p);}printf("tested=%d unique=%d\n",n,u);fclose(f);return n!=u;}
