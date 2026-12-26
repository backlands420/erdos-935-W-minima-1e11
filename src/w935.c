// Erdos 935: W_l(n) = product of primes p with v_p(n(n+1)...(n+l)) = 1, l=2,3.
// For each decade [10^k,10^(k+1)), k=4..K-1, report the minimum of W_l(n) and minimizers (candidates within 1e-3 in log).
// usage: w935 K nthreads out.txt
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64; typedef uint8_t u8;
#define L (1u<<18)
static u64 *pr; static size_t npr;
static int tabc[2][36];
static int val(u64 m,int p){int v=0;while(m%p==0){m/=p;v++;}return v;}
static void mktab(){
  for(int li=0;li<2;li++){int l=li+2;
    for(int r=0;r<36;r++){ u64 n=r+36*1000; int t2=0,t3=0;
      for(int i=0;i<=l;i++){t2+=val(n+i,2);t3+=val(n+i,3);}
      tabc[li][r]=(t2==1?1:0)|(t3==1?2:0); } }
}
typedef struct { u64 n; float lw; } cand;
int main(int argc,char**argv){
  int K=atoi(argv[1]); int nt=atoi(argv[2]); const char*out=argv[3]; omp_set_num_threads(nt);
  mktab();
  u64 RA=0,RB=0; if(argc>5){RA=strtoull(argv[4],0,10);RB=strtoull(argv[5],0,10);}
  u64 PM=(u64)sqrt(RB?(double)RB:pow(10.0,K))+1000;
  { u8*b=calloc(PM+1,1); pr=malloc(PM*8/4); npr=0; for(u64 i=2;i<=PM;i++){ if(!b[i]){pr[npr++]=i; for(u64 j=i*i;j<=PM;j+=i) b[j]=1;} } free(b); }
  float *lgp=malloc(npr*4); for(size_t i=0;i<npr;i++) lgp[i]=(float)log((double)pr[i]);
  float l2=logf(2.f), l3=logf(3.f);
  FILE*f=fopen(out,"w");
  for(int k=(RB?-1:4);k<(RB?0:K);k++){
    u64 A=1; for(int i=0;i<k;i++) A*=10; u64 B=A*10; if(RB){A=RA;B=RB;} // n in [A,B)
    u64 nseg=(B-A+L-1)/L;
    cand *cl[2]; size_t cn[2]={0,0}, cc[2]={1<<20,1<<20}; cl[0]=malloc(cc[0]*sizeof(cand)); cl[1]=malloc(cc[1]*sizeof(cand));
    #pragma omp parallel
    {
      float *S=malloc((L+8)*4), *w=malloc((L+8)*4);
      #pragma omp for schedule(dynamic,4)
      for(u64 s=0;s<nseg;s++){
        u64 lo=A+s*L, hi=lo+L; if(hi>B) hi=B; u64 len=hi-lo; u64 mlen=len+4; // m in [lo, lo+mlen)
        memset(S,0,mlen*4); memset(w,0,mlen*4);
        u64 mtop=lo+mlen;
        for(size_t pi=0;pi<npr;pi++){
          u64 p=pr[pi]; if(p*p>=mtop) break; float lp=lgp[pi];
          for(u64 m=((lo+p-1)/p)*p; m<mtop; m+=p){ S[m-lo]+=lp; if(p>=5) w[m-lo]+=lp; }
          u64 pk=p*p;
          for(;pk<mtop;pk*=p){ for(u64 m=((lo+pk-1)/pk)*pk; m<mtop; m+=pk){ S[m-lo]+=lp; if(p>=5 && pk==p*p) w[m-lo]-=lp; } if(pk>mtop/p) break; }
        }
        for(u64 i=0;i<mlen;i++){ float c=logf((float)(lo+i)) - S[i]; if(c>1.0f) w[i]+=c; }
        for(int li=0;li<2;li++){
          int l=li+2; float best=1e30f; 
          // first pass: find min
          for(u64 i=0;i<len;i++){ float x=0; for(int j=0;j<=l;j++) x+=w[i+j]; int t=tabc[li][(lo+i)%36]; if(t&1) x+=l2; if(t&2) x+=l3; if(x<best) best=x; }
          for(u64 i=0;i<len;i++){ float x=0; for(int j=0;j<=l;j++) x+=w[i+j]; int t=tabc[li][(lo+i)%36]; if(t&1) x+=l2; if(t&2) x+=l3;
            if(x<=best+0.01f){
              #pragma omp critical
              { if(cn[li]==cc[li]){cc[li]*=2; cl[li]=realloc(cl[li],cc[li]*sizeof(cand));} cl[li][cn[li]].n=lo+i; cl[li][cn[li]].lw=x; cn[li]++; }
            } }
        }
      }
      free(S);free(w);
    }
    for(int li=0;li<2;li++){
      float mn=1e30f; for(size_t i=0;i<cn[li];i++) if(cl[li][i].lw<mn) mn=cl[li][i].lw;
      for(size_t i=0;i<cn[li];i++) if(cl[li][i].lw<=mn+0.01f) fprintf(f,"l=%d decade=%d n=%llu logW=%.5f\n",li+2,k,(unsigned long long)cl[li][i].n,cl[li][i].lw);
      free(cl[li]);
    }
    fflush(f); fprintf(stderr,"decade %d done\n",k);
  }
  fclose(f); return 0;
}
