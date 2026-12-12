/* twist_sweep.c (2026-12-07): small-N exploration, all lattices <(a,a,t),(0,0,B)>, lambda(MM^T) by 2^N subset-zeta transforms, double precision power iteration. Not a certificate. Build: gcc -O2 -o twist twist_sweep.c -lm; run: ./twist a B t [iters] */
/* generic small-N tube: Gamma = <(a,a,t),(0,0,B)>, zeta transform over 2^N subsets.
   prints lambda(MM^T)^(1/2N) estimate (power iteration, double). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
int N,a,B,t; int ep[64],em[64],fp[64];
uint64_t tabp[8][256], tabm[8][256];
static inline uint64_t perm(uint64_t X, uint64_t T[8][256]){ uint64_t r=0; for(int c=0;c*8<N;c++) r|=T[c][(X>>(8*c))&255]; return r; }
int main(int argc,char**argv){
  a=atoi(argv[1]);B=atoi(argv[2]);t=atoi(argv[3]); int iters=argc>4?atoi(argv[4]):60; N=a*B;
  for(int i=0;i<a;i++)for(int z=0;z<B;z++){int s=i*B+z; fp[s]=i*B+(z+1)%B;
     ep[s]= (i<a-1)? (i+1)*B+z : 0*B+((z-t)%B+B)%B; }
  for(int s=0;s<N;s++) em[ep[s]]=s;
  for(int c=0;c*8<N;c++) for(int v=0;v<256;v++){ uint64_t rp=0,rm=0; for(int b=0;b<8;b++) if(v>>b&1){int s=8*c+b; if(s<N){rp|=1ULL<<ep[s]; rm|=1ULL<<em[s];}} tabp[c][v]=rp; tabm[c][v]=rm; }
  uint64_t S=1ULL<<N, full=S-1;
  double *x=malloc(8*S),*y=malloc(8*S); char *ok=malloc(S);
  for(uint64_t X=0;X<S;X++){ uint64_t fX=0; for(int s=0;s<N;s++) if(X>>s&1) fX|=1ULL<<fp[s]; ok[X]=!(X&fX); x[X]=ok[X]?1.0:0.0; }
  double lam=0;
  for(int it=0;it<iters;it++){
    /* y = M^T x : zeta of x then y(Y)=Zx(~(Y|Y+e)) */
    for(int j=0;j<N;j++){ uint64_t bit=1ULL<<j; for(uint64_t X=0;X<S;X++) if(X&bit) x[X]+=x[X^bit]; }
    for(uint64_t Y=0;Y<S;Y++) y[Y]= ok[Y]? x[full & ~(Y|perm(Y,tabp))] : 0.0;
    for(int j=0;j<N;j++){ uint64_t bit=1ULL<<j; for(uint64_t X=0;X<S;X++) if(X&bit) y[X]+=y[X^bit]; }
    double nrm=0;
    for(uint64_t X=0;X<S;X++){ x[X]= ok[X]? y[full & ~(X|perm(X,tabm))] : 0.0; if(x[X]>nrm) nrm=x[X]; }
    lam=nrm; for(uint64_t X=0;X<S;X++) x[X]/=nrm;
  }
  printf("a=%d B=%d t=%d N=%d  lam=%.10g  kappa_est=%.10f\n",a,B,t,N,lam,pow(lam,1.0/(2*N)));
}
