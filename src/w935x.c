// Exact W_l(n) minima for l=2,3 on a range [lo,hi): W = product of primes with v_p(n(n+1)..(n+l)) = 1.
// Requires hi <= 1e11+10 (primes up to 320000 make the cofactor prime). Keeps the 20 smallest (W,n) per l.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
#define K 20
#define SEG (1<<19)
#define PLIM 320000
typedef struct { u128 w; u64 n; } ent;
typedef struct { ent e[K]; int c; } top;
static void ins(top*t,u128 w,u64 n){
  if(t->c==K && w>t->e[K-1].w) return;
  int i = t->c<K ? t->c++ : K-1;
  while(i>0 && (t->e[i-1].w>w || (t->e[i-1].w==w && t->e[i-1].n>n))){t->e[i]=t->e[i-1];i--;}
  t->e[i].w=w;t->e[i].n=n;
}
static uint32_t pr[40000]; static u64 inv[40000]; static u64 lim[40000]; static int np;
static void pr_u128(u128 x,char*b){char t[64];int k=0;if(!x)t[k++]='0';while(x){t[k++]='0'+(int)(x%10);x/=10;}int j=0;while(k)b[j++]=t[--k];b[j]=0;}
int main(int argc,char**argv){
  u64 lo=strtoull(argv[1],0,10),hi=strtoull(argv[2],0,10); int nt=argc>3?atoi(argv[3]):4;
  if(hi>100000000010ULL){fprintf(stderr,"hi too large\n");return 1;}
  { static char s[PLIM+1]; for(int i=2;i<=PLIM;i++)if(!s[i]){ if(i>=5){pr[np]=i; u64 x=i; u64 y=x; for(int k=0;k<6;k++) y*=2-x*y; inv[np]=y; lim[np]=~0ULL/i; np++;} for(int j=2*i;j<=PLIM;j+=i)s[j]=1;} }
  top G[2]; G[0].c=G[1].c=0;
  u64 nseg=(hi-lo+SEG-1)/SEG;
  #pragma omp parallel num_threads(nt)
  {
    top T[2]; T[0].c=T[1].c=0;
    u64*rem=malloc((SEG+4)*8); u64*w=malloc((SEG+4)*8); uint8_t*v2=malloc(SEG+4),*v3=malloc(SEG+4);
    #pragma omp for schedule(dynamic,1)
    for(u64 sg=0;sg<nseg;sg++){
      u64 s=lo+sg*SEG, e=s+SEG; if(e>hi)e=hi; int len=(int)(e-s)+3;
      for(int i=0;i<len;i++){ u64 m=s+i; int a=__builtin_ctzll(m); m>>=a; int b=0; while(m%3==0){m/=3;b++;} v2[i]=a;v3[i]=b;rem[i]=m;w[i]=1;}
      for(int k=0;k<np;k++){ u64 p=pr[k]; u64 iv=inv[k], lm=lim[k]; u64 f=((s+p-1)/p)*p;
        for(int i=(int)(f-s);i<len;i+=p){ u64 r=rem[i]*iv; u64 q=r*iv; if(q<=lm){ r=q; /* divisible by p^2 */ while(1){ u64 q2=r*iv; if(q2<=lm) r=q2; else break; } } else w[i]*=p; rem[i]=r; } }
      for(int i=0;i<len;i++) if(rem[i]>1) w[i]*=rem[i];
      for(int i=0;i<(int)(e-s);i++){
        for(int l=2;l<=3;l++){
          int s2=0,s3=0; u128 W=1; int over=0;
          for(int j=0;j<=l;j++){s2+=v2[i+j];s3+=v3[i+j];W*=w[i+j]; if(W>((u128)1<<88)){over=1;break;} }
          if(over) continue;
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
    for(int i=0;i<G[l-2].c&&i<5;i++){char b[64];pr_u128(G[l-2].e[i].w,b);printf("  W=%s n=%llu\n",b,(unsigned long long)G[l-2].e[i].n);} }
  return 0;
}
