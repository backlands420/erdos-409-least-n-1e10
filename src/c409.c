/* Erdos #409: c(n) = number of iterations of x -> phi(x)+1 needed to reach a prime, for all n <= X.
   DP in increasing n: c(n)=0 if n prime, else 1 + c(phi(n)+1), and phi(n)+1 < n for composite n > 1
   (c(1): 1 -> phi(1)+1 = 2, so c(1)=1). phi by segmented sieve. Prints records (least n with c(n)=k for new k),
   the histogram, and FNV-1a-64 of c(1..X) bytes. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>
typedef uint64_t u64;
#define SEG (1u<<22)
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10);
  unsigned char*c=malloc(X+1); if(!c){fprintf(stderr,"oom\n");return 1;}
  u64 L=2; while(L*L<=X) L++; char*cmp=calloc(L+1,1); unsigned*P=malloc(4*(L+1)); long np=0;
  for(u64 i=2;i<=L;i++) if(!cmp[i]){P[np++]=i; for(u64 j=i*i;j<=L;j+=i) cmp[j]=1;}
  int nt=omp_get_max_threads(); u64 **PH=malloc(nt*8),**RM=malloc(nt*8);
  for(int t=0;t<nt;t++){PH[t]=malloc(8ull*SEG);RM[t]=malloc(8ull*SEG);}
  u64 first[256]={0}, hist[256]={0}; u64 fnv=14695981039346656037ULL; int maxc=-1;
  c[0]=0;
  for(u64 base=1;base<=X;base+=(u64)SEG*nt){
    #pragma omp parallel
    { int t=omp_get_thread_num(); u64 lo=base+(u64)t*SEG; if(lo<=X){ u64 len=SEG; if(lo+len>X+1) len=X+1-lo;
        u64*ph=PH[t],*rm=RM[t]; for(u64 i=0;i<len;i++){ph[i]=lo+i;rm[i]=lo+i;}
        u64 hi=lo+len;
        for(long k=0;k<np;k++){u64 p=P[k]; if(p*p>=hi) break; for(u64 j=(lo+p-1)/p*p;j<hi;j+=p){u64 i=j-lo; ph[i]-=ph[i]/p; u64 r=rm[i]/p; while(r%p==0) r/=p; rm[i]=r;}}
        for(u64 i=0;i<len;i++){ if(rm[i]>1) ph[i]-=ph[i]/rm[i]; }
        // mark primes: n>1 with phi(n)=n-1
    } }
    for(int t=0;t<nt;t++){ u64 lo=base+(u64)t*SEG; if(lo>X) break; u64 len=SEG; if(lo+len>X+1) len=X+1-lo;
      for(u64 i=0;i<len;i++){ u64 n=lo+i, f=PH[t][i]; int v;
        if(n==1) v=1; else if(f==n-1) v=0; else { u64 m=f+1; v=c[m]+1; }
        c[n]=(unsigned char)v; hist[v]++; if(!first[v]) first[v]=n; fnv^=(unsigned char)v; fnv*=1099511628211ULL;
        if(v>maxc){maxc=v; printf("%d %llu\n",v,(unsigned long long)n); fflush(stdout);} } }
  }
  printf("# least n with c(n)=k (A039652):"); for(int v=0;v<256;v++) if(first[v]) printf(" %d:%llu",v,(unsigned long long)first[v]); printf("\n");
  printf("# X=%llu max c=%d fnv1a64=%016llx\n# histogram:",(unsigned long long)X,maxc,(unsigned long long)fnv);
  for(int v=0;v<256;v++) if(hist[v]) printf(" %d:%llu",v,(unsigned long long)hist[v]); printf("\n");
  return 0; }
