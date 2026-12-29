// Complete census (interval) of primitive weird numbers
// n = 2^k * p*q*r*s*t, k>=1, p<q<r<s<t odd primes, XLO < n <= X.
// Erdos #470 finite partial. Written for this package (2026-12-29).
//
// Reduction: if n is primitive weird then every proper divisor is
// deficient (a semiperfect/perfect proper divisor would make n
// semiperfect by scaling; a weird one contradicts primitivity).
// Hence m = n/t is deficient and n abundant.  With def(m)=2m-sigma(m)>0,
// Delta(n)=sigma(n)-2n = sigma(m) - t*def(m), so t <= (sigma(m)-1)/def(m)
// exactly.  Abundant n is weird iff Delta is not a subset sum of distinct
// divisors of n (complement argument).  Candidates are certified
// semiperfect by greedy / randomized-greedy subset-sum certificates
// (success is a proof); the rest get an exact bitset subset-sum test.
// Output iff also every maximal proper divisor is deficient, which by
// monotonicity of sigma(d)/d under divisibility gives primitivity.
// Pruning uses long-double abundancy upper bounds with a 1e-9 relative
// safety margin: a branch is cut only when even the optimistic bound
// (next primes replaced by +2) is <= 2*(1-1e-9), far above rounding error.
// Usage: census X outfile kmin kmax pmin pmax XLO
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef long long i64; typedef unsigned long long u64;
static int *pr; static int npr;
static void sieve(int N){
  char *comp=calloc(N+1,1); pr=malloc((N/8+100)*sizeof(int)); npr=0;
  for(int i=2;i<=N;i++) if(!comp[i]){ pr[npr++]=i;
    if((i64)i*i<=N) for(i64 j=(i64)i*i;j<=N;j+=i) comp[j]=1; }
  free(comp);
}
static int idx_gt(i64 v){ int lo=0,hi=npr;
  while(lo<hi){int mid=(lo+hi)/2; if(pr[mid]<=v)lo=mid+1; else hi=mid;} return lo; }
static u64 rs=0x9E3779B97F4A7C15ULL;
static inline u64 rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

// divisors of 2^k*p*q*r*s*t, descending, only those <= Delta; returns count
static int divs_desc(int k,int p,int q,int r,int s,int t,i64 Delta,i64*out){
  int odd[5]={p,q,r,s,t}; i64 base[32]; int nb=0;
  for(int mask=0;mask<32;mask++){ i64 d=1;
    for(int i=0;i<5;i++) if(mask>>i&1) d*=odd[i];
    if(d<=Delta) base[nb++]=d; }
  for(int i=1;i<nb;i++){ i64 v=base[i]; int j=i-1;
    while(j>=0&&base[j]<v){base[j+1]=base[j];j--;} base[j+1]=v; }
  int idx[64]={0}; int nd=0;
  for(int e=0;e<=k;e++){ while(idx[e]<nb && (base[idx[e]]<<e)>Delta) idx[e]++; }
  for(;;){ int best=-1; i64 bv=0;
    for(int e=0;e<=k;e++){ if(idx[e]>=nb) continue;
      i64 v=base[idx[e]]<<e;
      if(best<0||v>bv){best=e;bv=v;} }
    if(best<0) break; out[nd++]=bv; idx[best]++; }
  return nd;
}
static int exact_subset(const i64*d,int nd,i64 Delta){
  if(Delta>400000000LL){ fprintf(stderr,"Delta too large for exact test: %lld\n",Delta); exit(4); }
  size_t W=(size_t)(Delta/64)+1; u64*bits=calloc(W,8); bits[0]=1;
  for(int i=0;i<nd;i++){ size_t wsh=d[i]/64; int bsh=d[i]%64;
    for(size_t w=W;w-- >0;){ u64 v=0;
      if(w>=wsh){ v=bits[w-wsh]<<bsh; if(bsh&&w>wsh) v|=bits[w-wsh-1]>>(64-bsh); }
      bits[w]|=v; } }
  int f=(bits[Delta/64]>>(Delta%64))&1; free(bits); return f;
}
typedef struct{i64 n,Delta;int k,p,q,r,s,t;} Term;
static Term*terms; static size_t nt,tcap;
static int cmpterm(const void*a,const void*b){i64 x=((Term*)a)->n,y=((Term*)b)->n;return (x>y)-(x<y);}

int main(int argc,char**argv){
  if(argc<8){fprintf(stderr,"usage: census X out kmin kmax pmin pmax XLO\n");return 2;}
  i64 X=atoll(argv[1]); const char*out=argv[2];
  int kmin=atoi(argv[3]),kmax=atoi(argv[4]),pmin=atoi(argv[5]),pmax=atoi(argv[6]);
  i64 XLO=atoll(argv[7]);
  int sieveN=60000000;
  if((i64)sieveN*sieveN*2<=X){fprintf(stderr,"X too large\n");return 2;}
  sieve(sieveN);
  i64 cand=0,greedy=0,randok=0,exact=0,exactsemi=0,nonprim=0;
  for(int k=kmin;k<=kmax&&k<40;k++){
    i64 pow2=1LL<<k;
    if((__int128)pow2*3*5*7*11*13>X) break;
    long double A2=(long double)((1LL<<(k+1))-1)/pow2;
    i64 cand0=cand;
    for(int ip=1;ip<npr;ip++){int p=pr[ip]; if(p<pmin)continue; if(p>pmax)break;
      if((__int128)pow2*p*p*p*p*p>X)break;
      long double Ap=A2*(1.0L+1.0L/p);
      if(Ap*powl(1.0L+1.0L/(p+2),4)<=2.0L*(1-1e-9L))break;
      for(int iq=ip+1;iq<npr;iq++){int q=pr[iq];
        if((__int128)pow2*p*q*q*q*q>X)break;
        long double Apq=Ap*(1.0L+1.0L/q);
        if(Apq*powl(1.0L+1.0L/(q+2),3)<=2.0L*(1-1e-9L))break;
        for(int ir=iq+1;ir<npr;ir++){int r=pr[ir];
          if((__int128)pow2*p*q*r*r*r>X)break;
          long double Apqr=Apq*(1.0L+1.0L/r);
          if(Apqr*powl(1.0L+1.0L/(r+2),2)<=2.0L*(1-1e-9L))break;
          for(int is=ir+1;is<npr;is++){int s=pr[is];
            i64 m=pow2*(i64)p*q*r*s;
            if(m>X/(s+2))break;
            if(Apqr*(1.0L+1.0L/s)*(1.0L+1.0L/(s+2))<=2.0L*(1-1e-9L))continue;
            i64 sigm=((1LL<<(k+1))-1)*(i64)(p+1)*(q+1)*(r+1)*(s+1);
            i64 def=2*m-sigm; if(def<=0)continue;
            i64 tmax=(sigm-1)/def; if(X/m<tmax)tmax=X/m;
            i64 tlo=XLO/m; if(tlo>=tmax)continue;
            if(tmax>=sieveN){fprintf(stderr,"tmax exceeds sieve\n");return 3;}
            for(int it=idx_gt(tlo>s?tlo:s);it<npr&&pr[it]<=tmax;it++){
              int t=pr[it]; i64 n=m*t; i64 Delta=sigm-(i64)t*def; cand++;
              i64 d[8192]; int nd=divs_desc(k,p,q,r,s,t,Delta,d);
              i64 rem=Delta;
              for(int j=0;j<nd;j++) if(d[j]<=rem)rem-=d[j];
              if(rem==0){greedy++;continue;}
              int ok=0;
              for(int trial=0;trial<600&&!ok;trial++){
                i64 rem2=Delta; u64 bits=0; int nb2=0;
                for(int j=0;j<nd;j++){ if(d[j]>rem2)continue;
                  if(nb2<3){bits=rnd();nb2=64;}
                  int take=bits&7; bits>>=3; nb2-=3;
                  if(!take)continue;
                  rem2-=d[j]; if(rem2==0){ok=1;break;} } }
              if(ok){randok++;continue;}
              exact++;
              if(exact_subset(d,nd,Delta)){exactsemi++;continue;}
              i64 sign=sigm*(i64)(t+1); int prim=1; int pf[6]={2,p,q,r,s,t};
              for(int i=0;i<6;i++){ i64 dd=n/pf[i]; i64 sd;
                if(i==0) sd=sign/((1LL<<(k+1))-1)*((1LL<<k)-1);
                else sd=sign/(pf[i]+1);
                if(sd>=2*dd)prim=0; }
              if(!prim){nonprim++;continue;}
              if(nt>=tcap){tcap=tcap?tcap*2:256;terms=realloc(terms,tcap*sizeof(Term));}
              terms[nt++]=(Term){n,Delta,k,p,q,r,s,t};
            }
          }
        }
      }
    }
    printf("k=%d cand_k=%lld terms=%zu\n",k,cand-cand0,nt); fflush(stdout);
  }
  qsort(terms,nt,sizeof(Term),cmpterm);
  FILE*f=fopen(out,"w");
  fprintf(f,"# primitive weird n=2^k*p*q*r*s*t in (%lld,%lld] k=%d..%d p=%d..%d : %zu terms\n# n k p q r s t Delta\n",XLO,X,kmin,kmax,pmin,pmax,nt);
  for(size_t i=0;i<nt;i++) fprintf(f,"%lld %d %d %d %d %d %d %lld\n",terms[i].n,terms[i].k,terms[i].p,terms[i].q,terms[i].r,terms[i].s,terms[i].t,terms[i].Delta);
  fclose(f);
  printf("DONE X=%lld XLO=%lld cand=%lld greedy=%lld rand=%lld exact=%lld exactsemi=%lld nonprim=%lld terms=%zu\n",X,XLO,cand,greedy,randok,exact,exactsemi,nonprim,nt);
  return 0;
}
