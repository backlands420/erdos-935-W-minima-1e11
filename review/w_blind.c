#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef unsigned __int128 u128;
#define K 20
#define SEG (1<<20)
typedef struct { u128 w; uint64_t n; } ent;
typedef struct { ent e[K]; int c; } top;
static void ins(top*t,u128 w,uint64_t n){
  if(t->c==K && w>t->e[K-1].w) return;
  int i = t->c<K ? t->c++ : K-1;
  while(i>0 && (t->e[i-1].w>w || (t->e[i-1].w==w && t->e[i-1].n>n))){t->e[i]=t->e[i-1];i--;}
  t->e[i].w=w;t->e[i].n=n;
}
static uint32_t pr[10000]; static int np;
static void pr_u128(u128 x,char*b){char t[64];int k=0;if(!x)t[k++]='0';while(x){t[k++]='0'+(int)(x%10);x/=10;}int j=0;while(k)b[j++]=t[--k];b[j]=0;}
int main(int argc,char**argv){
  uint64_t lo=strtoull(argv[1],0,10),hi=strtoull(argv[2],0,10);
  { static char s[100001]; for(int i=2;i<=100000;i++)if(!s[i]){ if(i>=5)pr[np++]=i; for(int j=2*i;j<=100000;j+=i)s[j]=1;} }
  top G[2]; G[0].c=G[1].c=0;
  uint64_t nseg=(hi-lo+SEG-1)/SEG;
  #pragma omp parallel num_threads(3)
  {
    top T[2]; T[0].c=T[1].c=0;
    uint32_t*rem=malloc((SEG+4)*4); uint64_t*w=malloc((SEG+4)*8); uint8_t*v2=malloc(SEG+4),*v3=malloc(SEG+4);
    #pragma omp for schedule(dynamic,1)
    for(uint64_t sg=0;sg<nseg;sg++){
      uint64_t s=lo+sg*SEG, e=s+SEG; if(e>hi)e=hi; int len=(int)(e-s)+3;
      for(int i=0;i<len;i++){ uint64_t m=s+i; int a=__builtin_ctzll(m); m>>=a; int b=0; while(m%3==0){m/=3;b++;} v2[i]=a;v3[i]=b;rem[i]=(uint32_t)m;w[i]=1;}
      for(int k=0;k<np;k++){ uint32_t p=pr[k]; uint64_t f=((s+p-1)/p)*p;
        for(int i=(int)(f-s);i<len;i+=p){ uint32_t r=rem[i]/p; if(r%p==0){do r/=p;while(r%p==0);} else w[i]*=p; rem[i]=r; } }
      for(int i=0;i<len;i++) if(rem[i]>1) w[i]*=rem[i];
      for(int i=0;i<(int)(e-s);i++){
        for(int l=2;l<=3;l++){
          int s2=0,s3=0; u128 W=1;
          for(int j=0;j<=l;j++){s2+=v2[i+j];s3+=v3[i+j];W*=w[i+j];}
          if(s2==1)W*=2; if(s3==1)W*=3;
          ins(&T[l-2],W,s+i);
        }
      }
    }
    #pragma omp critical
    { for(int l=0;l<2;l++)for(int i=0;i<T[l].c;i++)ins(&G[l],T[l].e[i].w,T[l].e[i].n); }
    free(rem);free(w);free(v2);free(v3);
  }
  for(int l=2;l<=3;l++){ printf("range [%llu,%llu) l=%d\n",(unsigned long long)lo,(unsigned long long)hi,l);
    for(int i=0;i<G[l-2].c&&i<8;i++){char b[64];pr_u128(G[l-2].e[i].w,b);printf("  W=%s n=%llu\n",b,(unsigned long long)G[l-2].e[i].n);} }
  return 0;
}
