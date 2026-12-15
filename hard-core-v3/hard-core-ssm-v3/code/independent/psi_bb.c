/* Independent rigorous branch and bound for
     sup_{t in [0,1]^d} Psi_d(t),  Psi_d(t) = G(lam prod(1-t_i))^(q/2) * (sum t_i^p)^(q-1),
   G(F) = F/(1+F), q = 8059/5000, a = q/(q-1) = 8059/3059, p = a/2 = 8059/6118  (q/a = q-1).
   Directly in d dimensions (d = 2 or 3), no reduction lemma. Only symmetry of Psi_d under
   permutations is used: boxes not meeting {t_1 >= t_2 >= ... >= t_d} are discarded.

   Box bound: the G-part is nonincreasing in every t_i and the sum-part nondecreasing, so on
   [l,u]:  Psi <= A(l) * B(u).  Evaluated in double with every libm/arith result pushed
   2 ulps outward (glibc documents <= 1 ulp for pow on x86_64; + - * / are correctly rounded),
   exponents replaced by double bounds on the side that makes the bound larger, lam by a
   double upper bound.  A box is certified if the bound <= T = P/2^40 (exact double).
   Usage: psi_bb d lam_num lam_den P [minwidth=1e-10] */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
static double up(double x){return nextafter(nextafter(x,INFINITY),INFINITY);}
static double dn(double x){return nextafter(nextafter(x,-INFINITY),-INFINITY);}
static int D; static double LAMup, LAMf, T;
static double eQ2lo, eQ2hi, eQ1lo, eQ1hi, ePlo, ePhi;   /* q/2, q-1, p */
static double powup(double x,double elo,double ehi){ /* upper bound of x^e, e in [elo,ehi], x>=0 */
  if(x<=0) return 0; double r = x<=1 ? pow(x,elo) : pow(x,ehi); return up(r);
}
static double bound(const double*l,const double*u){
  double pr=1; for(int i=0;i<D;i++) pr=up(pr*up(1.0-l[i]));
  double F=up(LAMup*pr); double G=up(F/dn(1.0+F)); if(G>1) G=1;
  double A=powup(G,eQ2lo,eQ2hi);
  double s=0; for(int i=0;i<D;i++) s=up(s+powup(u[i],ePlo,ePhi));
  double B=powup(s,eQ1lo,eQ1hi);
  return up(A*B);
}
static double psi(const double*t){ /* plain float value, diagnostics only */
  double pr=1,s=0; for(int i=0;i<D;i++){pr*=1-t[i]; s+=pow(t[i],8059.0/6118.0);}
  double F=LAMf*pr; return pow(F/(1+F),8059.0/10000.0)*pow(s,3059.0/5000.0);
}
typedef struct{double l[3],u[3];} box;
int main(int argc,char**argv){
  D=atoi(argv[1]); long ln=atol(argv[2]), ld=atol(argv[3]); long long P=atoll(argv[4]);
  double minw=argc>5?atof(argv[5]):1e-10;
  LAMf=(double)ln/ld; LAMup=up(LAMf);
  T=ldexp((double)P,-40);
  eQ2lo=dn(8059.0/10000.0); eQ2hi=up(8059.0/10000.0);
  eQ1lo=dn(3059.0/5000.0);  eQ1hi=up(3059.0/5000.0);
  ePlo=dn(8059.0/6118.0);   ePhi=up(8059.0/6118.0);
  clock_t c0=clock();
  size_t cap=1<<20, n=0; box*st=malloc(cap*sizeof(box));
  box b0; for(int i=0;i<D;i++){b0.l[i]=0;b0.u[i]=1;} st[n++]=b0;
  long long nbox=0, ncert=0, nsym=0, maxdepthfail=0; double best=0, bestt[3]={0,0,0}, worstub=0;
  while(n){
    box b=st[--n]; nbox++;
    int empty=0; for(int i=0;i+1<D;i++) if(b.l[i+1]>b.u[i]) empty=1;
    if(empty){nsym++;continue;}
    double c[3]; for(int i=0;i<D;i++) c[i]=0.5*(b.l[i]+b.u[i]);
    double pv=psi(c); if(pv>best){best=pv; for(int i=0;i<D;i++) bestt[i]=c[i];}
    double ub=bound(b.l,b.u);
    if(ub<=T){ncert++; continue;}
    int j=0; double w=0; for(int i=0;i<D;i++) if(b.u[i]-b.l[i]>w){w=b.u[i]-b.l[i]; j=i;}
    if(w<minw){ maxdepthfail++; if(ub>worstub) worstub=ub;
      if(maxdepthfail<=5) printf("  uncertified box: l=(%.12g,%.12g,%.12g) ub=%.15g\n",b.l[0],b.l[1],D>2?b.l[2]:0,ub);
      continue; }
    if(n+2>cap){cap*=2; st=realloc(st,cap*sizeof(box));}
    double m=0.5*(b.l[j]+b.u[j]);
    box b1=b,b2=b; b1.u[j]=m; b2.l[j]=m; st[n++]=b1; st[n++]=b2;
  }
  printf("d=%d lam=%ld/%ld T=P/2^40=%.15f boxes=%lld certified=%lld sym-discarded=%lld uncertified=%lld\n",
         D,ln,ld,T,nbox,ncert,nsym,maxdepthfail);
  printf("  best point value found %.15f at t=(%.9f, %.9f, %.9f); rel. gap to T %.3e; cpu %.1fs\n",
         best,bestt[0],bestt[1],D>2?bestt[2]:0,(T-best)/T,(double)(clock()-c0)/CLOCKS_PER_SEC);
  printf("RESULT %s\n", maxdepthfail==0?"PASS (sup Psi_d <= T)":"FAIL/INCONCLUSIVE");
  return maxdepthfail!=0;
}
