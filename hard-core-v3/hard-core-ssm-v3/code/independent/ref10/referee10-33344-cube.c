/* referee10 (2026-12-05): rigorous bound  sup_{t in [0,1]^d} Psi_d(t) <= P / 2^40  on the FULL cube,
   without the two-value reduction (Lemma 3.2) and without SSSY Lemma 4.

   Psi_d(t) = G(lam prod (1-t_i))^(q/2) * (sum t_i^p)^(q/a),  G(F) = F/(1+F),  a = q/(q-1), p = a/2,
   q/a = q-1.  Psi_d is symmetric, so only boxes meeting the sorted region t_1 >= ... >= t_d are kept
   (a box meets it iff hi_i >= lo_j for all i < j).

   Interval arithmetic in double with outward rounding: every +,-,*,/ result is moved one ulp outward
   (nextafter), every log/exp/pow result three ulps outward (glibc documents <= 1-2 ulp for these).

   Bounds on a box B = prod [lo_i, hi_i]:
   (U1, monotone)  Psi <= G(lam prod(1-lo_i))^(q/2) * (sum hi_i^p)^(q-1)   (G increasing, F decreasing in t).
   (U2, mean value, log space; only if some lo_i > 0 and all hi_i < 1)
      L = log Psi = (q/2) log G(F) + (q-1) log S,  S = sum t_j^p,
      dL/dt_i = -(q/2) / ((1+F)(1-t_i)) + (q-1) p t_i^(p-1) / S   (enclosed on B as [gl_i, gh_i]).
      Expansion point c: c_i = lo_i if gh_i <= 0, hi_i if gl_i >= 0, else the midpoint.  Then for t in B,
      L(t) <= L(c) + sum_i max{g (t_i - c_i) : g in [gl_i,gh_i], t_i in [lo_i,hi_i]}  (mean value thm on
      the segment [c,t] inside B, where L is C^1 since S >= S(lo) > 0 and t_i <= hi_i < 1).
   A box is discarded when min(U1, exp(U2)) <= T = P/2^40 (exact in double, P < 2^53); otherwise it is
   bisected along its widest side.  If the centre value (rounded down) exceeds T, the target is false: FAIL.

   Usage: cube LAMNUM LAMDEN QNUM QDEN d P [maxboxes]
   Build: gcc -O2 -o cube referee10-33344-cube.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define MAXD 6
static double DN(double x){ return nextafter(x,-INFINITY); }
static double UP(double x){ return nextafter(x, INFINITY); }
static double DN3(double x){ return DN(DN(DN(x))); }
static double UP3(double x){ return UP(UP(UP(x))); }
typedef struct { double lo, hi; } I;
static I mk(double a,double b){ I r={a,b}; return r; }
static I add(I a,I b){ return mk(DN(a.lo+b.lo),UP(a.hi+b.hi)); }
static I sub(I a,I b){ return mk(DN(a.lo-b.hi),UP(a.hi-b.lo)); }
static I mulp(I a,I b){ /* both nonnegative */ return mk(DN(a.lo*b.lo),UP(a.hi*b.hi)); }
static I divp(I a,I b){ /* a >= 0, b > 0 */ return mk(DN(a.lo/b.hi),UP(a.hi/b.lo)); }
static I ratio(long n,long d){ return mk(DN((double)n/(double)d),UP((double)n/(double)d)); }
/* x^e for x >= 0, e > 0 (intervals); monotone in x; in e decreasing for x<1, increasing for x>1 */
static double powdn(double x,double e){ if(x<=0) return 0; return fmax(0,DN3(pow(x,e))); }
static double powup(double x,double e){ if(x<=0) return 0; return UP3(pow(x,e)); }
static I powI(I x,I e){
  double lo = x.lo<1 ? powdn(x.lo,e.hi) : powdn(x.lo,e.lo);
  double hi = x.hi<1 ? powup(x.hi,e.lo) : powup(x.hi,e.hi);
  return mk(lo,hi);
}
static I LAM, Q2, QM1, P, CP, ONE;   /* lam, q/2, q-1, p, (q-1)p */
static int d; static double T;
static long long nbox=0, npruned2=0; static double bestlo=0;

/* G(F) = F/(1+F) on F interval (F >= 0) */
static I Gf(I F){ return mk(DN(F.lo/UP(1+F.lo)), UP(F.hi/DN(1+F.hi))); }
static I Fbox(const double *lo,const double *hi){
  I F=LAM; for(int i=0;i<d;i++){ I u=mk(DN(1-hi[i]),UP(1-lo[i])); if(u.lo<0)u.lo=0; F=mulp(F,u);} return F; }
static I Sbox(const double *lo,const double *hi){
  I S=mk(0,0); for(int i=0;i<d;i++) S=add(S,powI(mk(lo[i],hi[i]),P)); if(S.lo<0) S.lo=0; return S; }
/* Psi enclosure at a point (degenerate box) */
static I psiI(const double *t){ I F=Fbox(t,t), S=Sbox(t,t), G=Gf(F); return mulp(powI(G,Q2),powI(S,QM1)); }
static double logup(double x){ return UP3(log(x)); }

static double bound(const double *lo,const double *hi){
  I F=Fbox(lo,hi), S=Sbox(lo,hi);
  /* U1 */
  double G1=UP(F.hi/DN(1+F.hi));
  double U1=UP(powI(mk(G1,G1),Q2).hi*powI(mk(S.hi,S.hi),QM1).hi);
  int ok=(S.lo>0); for(int i=0;i<d;i++) if(hi[i]>=1) ok=0;
  if(!ok) return U1;
  /* gradient enclosure */
  double c[MAXD], extra=0;
  I onepF=add(ONE,F);
  for(int i=0;i<d;i++){
    I om=mk(DN(1-hi[i]),UP(1-lo[i]));
    I A=divp(Q2,mulp(onepF,om));
    I B=divp(mulp(CP,powI(mk(lo[i],hi[i]),sub(P,ONE))),S);
    I g=sub(B,A);
    if(g.hi<=0){ c[i]=lo[i]; }
    else if(g.lo>=0){ c[i]=hi[i]; }
    else { c[i]=lo[i]+0.5*(hi[i]-lo[i]);   /* exact for dyadic boxes; any c in [lo,hi] is valid */
      double dl=DN(lo[i]-c[i]), dh=UP(hi[i]-c[i]);   /* dl <= 0 <= dh */
      double m1=UP(g.hi*dh), m2=UP(g.lo*dl);          /* g.lo<0, dl<=0 -> product >= 0 */
      double m=m1>m2?m1:m2; extra=UP(extra+m); }
  }
  I Fc=Fbox(c,c), Sc=Sbox(c,c), Gc=Gf(Fc);
  /* upper bound of (q/2) log G + (q-1) log S: for a negative log use the smaller coefficient */
  double lg=logup(Gc.hi), ls=logup(Sc.hi);
  double t1 = lg<0 ? UP(Q2.lo*lg) : UP(Q2.hi*lg);
  double t2 = ls<0 ? UP(QM1.lo*ls) : UP(QM1.hi*ls);
  double Lc=UP(t1+t2);
  double U2=UP3(exp(UP(Lc+extra)));
  if(U2<U1){ npruned2++; return U2; }
  return U1;
}
static int fail=0;
static void rec(double *lo,double *hi,int depth){
  nbox++;
  for(int i=0;i<d;i++) for(int j=i+1;j<d;j++) if(hi[i]<lo[j]) return;   /* misses sorted region */
  double b=bound(lo,hi);
  if(b<=T) return;
  double cc[MAXD]; for(int i=0;i<d;i++) cc[i]=lo[i]+0.5*(hi[i]-lo[i]);
  I v=psiI(cc); if(v.lo>bestlo) bestlo=v.lo;
  if(v.lo>T){ if(!fail){ printf("  FAIL: Psi(centre) >= %.15g > T at", v.lo); for(int i=0;i<d;i++) printf(" %.12g",cc[i]); printf("\n"); } fail=1; return; }
  if(depth>200){ printf("  depth limit\n"); fail=1; return; }
  int w=0; for(int i=1;i<d;i++) if(hi[i]-lo[i]>hi[w]-lo[w]) w=i;
  double m=lo[w]+0.5*(hi[w]-lo[w]), sv;
  sv=hi[w]; hi[w]=m; rec(lo,hi,depth+1); hi[w]=sv;
  if(fail) return;
  sv=lo[w]; lo[w]=m; rec(lo,hi,depth+1); lo[w]=sv;
}
int main(int argc,char **argv){
  if(argc<7){ fprintf(stderr,"usage: cube LAMNUM LAMDEN QNUM QDEN d P\n"); return 1; }
  long ln=atol(argv[1]), ld=atol(argv[2]), qn=atol(argv[3]), qd=atol(argv[4]);
  d=atoi(argv[5]); unsigned long long Pt=strtoull(argv[6],0,10); T=ldexp((double)Pt,-40);
  if(d<1||d>MAXD||Pt>=(1ULL<<53)){ fprintf(stderr,"bad args\n"); return 1; }
  ONE=mk(1,1); LAM=ratio(ln,ld); Q2=ratio(qn,2*qd); QM1=ratio(qn-qd,qd);
  /* p = a/2 = q/(2(q-1)) = qn/(2(qn-qd)) */
  P=ratio(qn,2*(qn-qd)); CP=mulp(QM1,P);
  double lo[MAXD],hi[MAXD]; for(int i=0;i<d;i++){lo[i]=0;hi[i]=1;}
  rec(lo,hi,0);
  printf("cube lam=%ld/%ld q=%ld/%ld d=%d P=%llu (T=%.15f): %s  boxes=%lld  best centre value found=%.15f (2^40*best=%.3f)\n",
    ln,ld,qn,qd,d,Pt,T,fail?"FAIL":"PASS",nbox,bestlo,ldexp(bestlo,40));
  return fail?2:0;
}
