/* referee11-33434-cube.c -- Referee 11 (3^2.4.3.4), 2026-12-05.
   Branch and bound for alpha(d) = sup over the FULL cube [0,1]^d of
       Psi_d(t) = G(lam * prod(1-t_i))^(q/2) * (sum t_i^p)^(q-1),   G(F) = F/(1+F),
       p = a/2, a = q/(q-1)   (so q/a = q-1),
   written from the definition in paper/draft.tex §3 only.  It does NOT use Lemma 3.2 (two-value
   reduction) or SSSY Lemma 4.  The only reduction is the symmetry of Psi_d under permutations of the
   coordinates (obvious from the formula): we keep boxes meeting {t_1 >= t_2 >= ... >= t_d}.

   Claim checked:  Psi_d(t) <= T := P/2^40 for all t in [0,1]^d  (P/2^40 is exact in double).
   Upper bound on a box B = [l,u]:  min(U1, U2) where
     U1 (monotone): G is increasing, prod(1-t) decreasing in each t_i, sum t^p increasing:
         Psi <= G(lam prod(1-l_i))^(q/2) * (sum u_i^p)^(q-1);
     U2 (mean value form): d/dt_i Psi = Psi * A_i,
         A_i = -(q/2) / ((1+F)(1-t_i)) + (q-1) p t_i^(p-1) / S,   F = lam prod(1-t), S = sum t^p;
       with D_i = [Psi(B)] * [A_i(B)] (interval), expansion point c_i = u_i if D_i >= 0, l_i if
       D_i <= 0, midpoint otherwise; then Psi(t) <= Psi(c) + sum_i sup{D (t_i - c_i)}.
       U2 is used only where S(l) > 0 and u_i < 1 for all i.
   Arithmetic: double intervals, every operation rounded outward (nextafter, 1 ulp for + - * /,
   4 ulps for pow/log/exp/sqrt from glibc).  Constants lam, q, p, q/2, q-1 enter as intervals.
   Usage: referee11-33434-cube LAMNUM LAMDEN QNUM QDEN d P [minwidth]
   Output: PASS (every box pruned below T) or FAIL (a box narrower than minwidth survived), number
   of boxes, and the best lower value found (a point value, rounded down); REFUTED if that value > T.
   Build: gcc -O2 -o referee11-33434-cube referee11-33434-cube.c -lm                                  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

typedef struct { double lo, hi; } iv;
static double dn(double x, int k){ for(int i=0;i<k;i++) x=nextafter(x,-INFINITY); return x; }
static double up(double x, int k){ for(int i=0;i<k;i++) x=nextafter(x, INFINITY); return x; }
static iv mk(double a,double b){ iv r={a,b}; return r; }
static iv add(iv a, iv b){ return mk(dn(a.lo+b.lo,1), up(a.hi+b.hi,1)); }
static iv sub(iv a, iv b){ return mk(dn(a.lo-b.hi,1), up(a.hi-b.lo,1)); }
static iv mul(iv a, iv b){ double c[4]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi}; double m=c[0],M=c[0];
  for(int i=1;i<4;i++){ if(c[i]<m)m=c[i]; if(c[i]>M)M=c[i]; } return mk(dn(m,1),up(M,1)); }
static iv dvd(iv a, iv b){ /* b > 0 required */ if(!(b.lo>0)){ fprintf(stderr,"div by interval containing 0\n"); exit(9);}
  double c[4]={a.lo/b.lo,a.lo/b.hi,a.hi/b.lo,a.hi/b.hi}; double m=c[0],M=c[0];
  for(int i=1;i<4;i++){ if(c[i]<m)m=c[i]; if(c[i]>M)M=c[i]; } return mk(dn(m,1),up(M,1)); }
/* x^e for x in [a,b] subset [0,inf), e in [e1,e2] subset (0,inf): extremes at corners (monotone in each) */
static iv ipow(iv x, iv e){
  double lo=x.lo<0?0:x.lo, hi=x.hi;
  double c[4]={pow(lo,e.lo),pow(lo,e.hi),pow(hi,e.lo),pow(hi,e.hi)}; double m=c[0],M=c[0];
  for(int i=1;i<4;i++){ if(c[i]<m)m=c[i]; if(c[i]>M)M=c[i]; }
  m=dn(m,4); if(m<0) m=0; return mk(m, up(M,4)); }
static iv pt(double x){ return mk(x,x); }

static int d; static iv LAM, Q, P, E1, E2, PM1, E2P; static double T, MINW;
static long long nbox=0, nmv=0; static double best=0; static double bestt[8];

/* monotone enclosure of Psi on box [l,u] (lower uses u for G, l for S) */
static void psi_mono(const double *l,const double *u, iv *psi, iv *F, iv *S){
  iv pl=pt(1), pu=pt(1), sl=pt(0), su=pt(0);
  for(int i=0;i<d;i++){ pl=mul(pl, sub(pt(1),pt(l[i]))); pu=mul(pu, sub(pt(1),pt(u[i])));
    sl=add(sl, ipow(pt(l[i]),P)); su=add(su, ipow(pt(u[i]),P)); }
  iv Fhi=mul(LAM,pl), Flo=mul(LAM,pu);              /* F in [Flo.lo, Fhi.hi] */
  iv Ghi=dvd(Fhi, add(pt(1),Fhi)), Glo=dvd(Flo, add(pt(1),Flo));
  /* G(F) = F/(1+F): interval division above is outward but not monotone-aware; take the safe ends */
  double glo=Glo.lo, ghi=Ghi.hi; if(ghi>1) ghi=1; if(glo<0) glo=0;
  iv g=mk(glo,ghi), s=mk(sl.lo, su.hi);
  iv a=ipow(g,E1), b=ipow(s,E2);
  *psi=mul(a,b); if(psi->lo<0) psi->lo=0;
  *F=mk(Flo.lo, Fhi.hi); *S=s;
}
/* Psi at a point, as an interval */
static iv psi_pt(const double *c){ iv F,S,psi; psi_mono(c,c,&psi,&F,&S); return psi; }

static int upper_ok(const double *l,const double *u){
  iv psi,F,S; psi_mono(l,u,&psi,&F,&S);
  if(psi.hi<=T) return 1;
  /* lower value at midpoint for bookkeeping */
  double c[8]; for(int i=0;i<d;i++) c[i]=0.5*(l[i]+u[i]);
  iv pc=psi_pt(c); if(pc.lo>best){ best=pc.lo; memcpy(bestt,c,sizeof(double)*d); }
  if(S.lo<=0) return 0;
  for(int i=0;i<d;i++) if(u[i]>=1) return 0;
  /* mean value form */
  nmv++;
  iv onepF=add(pt(1),F);
  double e[8]; iv D[8];
  for(int i=0;i<d;i++){
    iv omt=sub(pt(1),mk(l[i],u[i]));                  /* 1 - t_i in [1-u, 1-l] */
    iv t1=dvd(E1, mul(onepF,omt));                     /* (q/2)/((1+F)(1-t_i)) */
    iv tp=ipow(mk(l[i],u[i]),PM1);                     /* t_i^(p-1) */
    iv t2=dvd(mul(E2P,tp), S);                         /* (q-1) p t^(p-1) / S */
    iv A=sub(t2,t1);
    D[i]=mul(psi,A);
    if(D[i].lo>=0) e[i]=u[i]; else if(D[i].hi<=0) e[i]=l[i]; else e[i]=c[i];
  }
  iv pe=psi_pt(e); double U2=pe.hi;
  for(int i=0;i<d;i++){
    double s1=l[i]-e[i], s2=u[i]-e[i];               /* t_i - e_i in [s1,s2] */
    double cand[4]={D[i].lo*s1, D[i].lo*s2, D[i].hi*s1, D[i].hi*s2}; double M=cand[0];
    for(int k=1;k<4;k++) if(cand[k]>M) M=cand[k];
    if(M<0) M=0;
    U2=up(U2+up(M,2),1);
  }
  return U2<=T;
}

int main(int argc,char **argv){
  if(argc<7){ fprintf(stderr,"usage: LAMNUM LAMDEN QNUM QDEN d P [minwidth]\n"); return 1; }
  double ln=atof(argv[1]), ld=atof(argv[2]), qn=atof(argv[3]), qd=atof(argv[4]);
  d=atoi(argv[5]); long long PP=atoll(argv[6]); MINW=argc>7?atof(argv[7]):1e-12;
  if(d<1||d>8){fprintf(stderr,"d\n");return 1;}
  LAM=dvd(pt(ln),pt(ld)); Q=dvd(pt(qn),pt(qd));
  iv one=pt(1);
  iv A=dvd(Q, sub(Q,one));                       /* a = q/(q-1) */
  P=dvd(A, pt(2));                               /* p = a/2 */
  E1=dvd(Q,pt(2)); E2=sub(Q,one); PM1=sub(P,one); E2P=mul(E2,P);
  T=ldexp((double)PP,-40);
  printf("lam=%s/%s q=%s/%s d=%d P=%lld T=%.15f  p in [%.17g,%.17g]\n",argv[1],argv[2],argv[3],argv[4],d,PP,T,P.lo,P.hi);
  /* DFS stack of boxes */
  size_t cap=1<<20, n=0; double *st=malloc(cap*2*d*sizeof(double));
  for(int i=0;i<d;i++){ st[i]=0; st[d+i]=1; } n=1;
  int fail=0; double fl[8],fu[8];
  while(n>0){
    n--; double l[8],u[8]; memcpy(l,st+n*2*d,d*sizeof(double)); memcpy(u,st+n*2*d+d,d*sizeof(double));
    nbox++;
    int skip=0; for(int i=0;i+1<d;i++) if(u[i]<l[i+1]) skip=1;   /* misses the ordered region */
    if(skip) continue;
    if(upper_ok(l,u)) continue;
    int w=0; for(int i=1;i<d;i++) if(u[i]-l[i]>u[w]-l[w]) w=i;
    if(u[w]-l[w]<MINW){ fail=1; memcpy(fl,l,sizeof fl); memcpy(fu,u,sizeof fu); break; }
    double m=0.5*(l[w]+u[w]);
    if(n+2>cap){ cap*=2; st=realloc(st,cap*2*d*sizeof(double)); }
    double *b1=st+n*2*d; memcpy(b1,l,d*sizeof(double)); memcpy(b1+d,u,d*sizeof(double)); b1[d+w]=m; n++;
    double *b2=st+n*2*d; memcpy(b2,l,d*sizeof(double)); memcpy(b2+d,u,d*sizeof(double)); b2[w]=m; n++;
  }
  printf("%s d=%d P=%lld: boxes=%lld meanvalue=%lld best lower value found %.15f at (",fail?"FAIL":"PASS",d,PP,nbox,nmv,best);
  for(int i=0;i<d;i++) printf("%s%.9f",i?",":"",bestt[i]);
  printf(")\n");
  if(best>T) printf("  REFUTED: a point value (rounded down) exceeds T, so P/2^40 < alpha(d)\n");
  if(fail){ printf("  surviving box:"); for(int i=0;i<d;i++) printf(" [%.17g,%.17g]",fl[i],fu[i]); printf("\n"); }
  return fail?2:0;
}
