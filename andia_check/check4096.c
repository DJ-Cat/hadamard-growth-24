// exact GE on stored matrix, S = A/d with int64 A, integer d; verifies every pivot is a whole-block maximum
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <dispatch/dispatch.h>
#define N 4096
static int64_t *A; static int8_t *H;
static int64_t gcd(int64_t a,int64_t b){if(a<0)a=-a;if(b<0)b=-b;while(b){int64_t t=a%b;a=b;b=t;}return a;}
int main(int c,char**v){
 FILE*f=fopen(v[1],"rb"); fseek(f,128,SEEK_SET); H=malloc(N*N); if(fread(H,1,N*N,f)!=N*N)return 1;
 A=malloc(8L*N*N); for(long i=0;i<(long)N*N;i++){if(H[i]!=1&&H[i]!=-1){puts("not sign");return 1;}A[i]=H[i];}
 __block int bad=0; dispatch_queue_t q=dispatch_get_global_queue(0,0);
 dispatch_apply(N,q,^(size_t i){for(int j=i+1;j<N;j++){int s=0;for(int k=0;k<N;k++)s+=H[i*N+k]*H[(long)j*N+k];if(s)bad=1;}});
 printf("Hadamard: %s\n",bad?"NO":"yes"); fflush(stdout); if(bad)return 1;
 int64_t d=1; int64_t*mx=malloc(8*N),*gg=malloc(8*N); double best=0;
 for(int k=0;k<N;k++){
  dispatch_apply(N-k,q,^(size_t t){int64_t m=0;int64_t*r=A+(k+t)*N;for(int j=k;j<N;j++){int64_t x=r[j]<0?-r[j]:r[j];if(x>m)m=x;}mx[t]=m;});
  int64_t m=0;for(int t=0;t<N-k;t++)if(mx[t]>m)m=mx[t];
  int64_t p=A[(long)k*N+k]; if(!p||llabs(p)!=m){printf("ILLEGAL pivot step %d\n",k+1);return 1;}
  double val=(double)m/d; if(val>best)best=val;
  if(m>(int64_t)N*d)printf("step %d: pivot %lld/%lld > n\n",k+1,(long long)m,(long long)d);
  if(k>=N-14)printf("  p_%d = %g\n",k+1,val);
  if(k==N-1)break;
  if((__int128)2*m*m>=INT64_MAX){printf("overflow risk step %d\n",k+1);return 1;}
  int64_t ap=llabs(p),sg=p<0?-1:1,nd=d*ap; int64_t*pr=A+(long)k*N;
  dispatch_apply(N-k-1,q,^(size_t t){int64_t*r=A+(k+1+t)*N,l=r[k]*sg,g=nd;for(int j=k+1;j<N;j++){r[j]=ap*r[j]-l*pr[j];if(g!=1&&r[j]%g)g=gcd(g,r[j]);}gg[t]=g;});
  int64_t g=nd;for(int t=0;t<N-k-1;t++)g=gcd(g,gg[t]);
  if(g>1)dispatch_apply(N-k-1,q,^(size_t t){int64_t*r=A+(k+1+t)*N;for(int j=k+1;j<N;j++)r[j]/=g;});
  d=nd/g;
 }
 printf("all %d pivots legal; growth factor = %g, n = %d\n",N,best,N);}
