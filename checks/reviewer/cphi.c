// c(n): iterations of n -> phi(n)+1 until prime. Exhaustive for 1..N.
// usage: cphi N [segbits] [subbits] [dumpfile]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef uint64_t u64;
#define MAXK 256
#define DEFER 255

static u64 isqrt64(u64 x){ u64 r=(u64)sqrtl((long double)x); while(r*r>x) r--; while((r+1)*(r+1)<=x) r++; return r; }

int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10);
  int segbits = argc>2? atoi(argv[2]) : 24;
  int subbits = argc>3? atoi(argv[3]) : 16;
  const char* dump = argc>4? argv[4] : NULL;
  u64 SEG=1ULL<<segbits, SUB=1ULL<<subbits;
  if(SUB>SEG) SUB=SEG;
  u64 P=isqrt64(N)+1;
  // small primes up to P
  char* comp=calloc(P+1,1); u64* pr=malloc(sizeof(u64)*(P+1)); size_t np=0;
  for(u64 i=2;i<=P;i++){ if(!comp[i]){ pr[np++]=i; for(u64 j=i*i;j<=P;j+=i) comp[j]=1; } }
  free(comp);
  uint8_t* C=malloc(N+1);
  if(!C){fprintf(stderr,"alloc fail\n");return 1;}
  u64* PHI=malloc(sizeof(u64)*SEG);
  u64* PROD=malloc(sizeof(u64)*SEG);
  u64 hist[MAXK]; u64 least[MAXK];
  for(int k=0;k<MAXK;k++){hist[k]=0;least[k]=UINT64_MAX;}
  u64 ndefer=0;
  double t0=omp_get_wtime();
  for(u64 L=1; L<=N; L+=SEG){
    u64 R=L+SEG; if(R>N+1) R=N+1; // [L,R)
    u64 nsub=(R-L+SUB-1)/SUB;
    #pragma omp parallel for schedule(dynamic,1)
    for(u64 s=0;s<nsub;s++){
      u64 a=L+s*SUB, b=a+SUB; if(b>R) b=R; // [a,b)
      u64* phi=PHI+(a-L); u64* prod=PROD+(a-L);
      u64 len=b-a;
      for(u64 i=0;i<len;i++){phi[i]=1;prod[i]=1;}
      u64 top=b-1;
      for(size_t j=0;j<np;j++){
        u64 p=pr[j]; if(p*p>top) break;
        u64 pk=p;
        while(pk<=top){
          u64 m=((a+pk-1)/pk)*pk;
          if(pk==p){ for(;m<b;m+=pk){ u64 i=m-a; phi[i]*=(p-1); prod[i]*=p; } }
          else     { for(;m<b;m+=pk){ u64 i=m-a; phi[i]*=p;     prod[i]*=p; } }
          if(pk>top/p) break;
          pk*=p;
        }
      }
      for(u64 i=0;i<len;i++){
        u64 n=a+i;
        if(prod[i]!=n){ u64 q=n/prod[i]; phi[i]*=(q-1); }
        u64 f=phi[i];
        if(n>=2 && f==n-1){ C[n]=0; }
        else { u64 t=f+1; if(t<L) C[n]=1+C[t]; else C[n]=DEFER; }
      }
    }
    // sequential fix-up, increasing order
    for(u64 n=L;n<R;n++){
      if(C[n]==DEFER){ u64 t=PHI[n-L]+1; if(C[t]==DEFER){fprintf(stderr,"dep error n=%llu\n",(unsigned long long)n);return 2;} C[n]=1+C[t]; ndefer++; }
    }
    // stats
    #pragma omp parallel
    {
      u64 h[MAXK], lst[MAXK];
      for(int k=0;k<MAXK;k++){h[k]=0;lst[k]=UINT64_MAX;}
      #pragma omp for schedule(static)
      for(u64 n=L;n<R;n++){ int k=C[n]; h[k]++; if(n<lst[k]) lst[k]=n; }
      #pragma omp critical
      for(int k=0;k<MAXK;k++){hist[k]+=h[k]; if(lst[k]<least[k]) least[k]=lst[k];}
    }
    if(((L-1)/SEG)%64==0) { fprintf(stderr,"L=%llu t=%.1fs\n",(unsigned long long)L,omp_get_wtime()-t0); }
  }
  printf("N=%llu time=%.1fs deferred=%llu\n",(unsigned long long)N,omp_get_wtime()-t0,(unsigned long long)ndefer);
  int kmax=0; for(int k=0;k<MAXK;k++) if(hist[k]) kmax=k;
  printf("max=%d count_at_max=%llu\n",kmax,(unsigned long long)hist[kmax]);
  for(int k=0;k<=kmax;k++) printf("k=%d least=%llu count=%llu\n",k,(unsigned long long)least[k],(unsigned long long)hist[k]);
  // all n attaining max
  printf("n with c=max:");
  for(u64 n=1;n<=N;n++) if(C[n]==kmax) printf(" %llu",(unsigned long long)n);
  printf("\n");
  if(dump){ FILE*f=fopen(dump,"wb"); fwrite(C+1,1,N,f); fclose(f); }
  return 0;
}
