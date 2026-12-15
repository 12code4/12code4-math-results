/* w3cert.c -- lead's exact checker for the THREE-LEVEL criterion (Theorem W3, Lemma D3,
 * notes/sup-potential-z3.md §7; fully relaxed configurations: every u ranges over [0, L], "sum <= V").
 * 2026-12-13, three-level thread.  Lineage: w2cert.c (rigorous primitives copied verbatim: H/Gamma tables,
 * t/u tables, ulp stepping, tangent lines line_up) and two_eig.c (float solver, copied with MLAM = 0, used ONLY
 * to choose the multipliers mu, nu, nu').  The independent checker src/indep_w3/w3check.c was written separately.
 *
 * Build: gcc -O2 -fopenmp -fno-fast-math -ffp-contract=off -o w3cert w3cert.c -lm
 * Usage: OMP_NUM_THREADS=2 ./w3cert DUMP Z LMU HTAB TUVTAB P Q [maxstates]     (tables as for w2cert, lambda = P/Q)
 *
 * MATHEMATICS (Lemma D3).  For a condition state s (deg 1..5) and any mu > 0:
 *   Phi3_s <= mu Gam(C/mu),  C = sum_{e in E(s)} f3*_{c(e)}(mu)  (copies counted),
 *   f3*_c(mu) <= max(0, sup_{u in (0,L]} t(u)(A3 + nu V(u)) - mu u)  for any nu >= 0 and any A3 >= sum_{e'} kappa*_{c(e')}(nu),
 *   kappa*_c'(nu) <= max(0, sup_{u in (0,L]} t(u)(A + nu' V(u)) - nu u)  for any nu' >= 0 and A >= sum z H(nu'/z),
 * and each sup is of a concave function of u (Lemma C), so it is bounded by the max of two tangent lines over
 * [0, uc] and [uc, L] (line_up, outward rounded, as in w2cert).  A child c with W3_c == 0 (every grandchild has
 * W == 0) contributes 0; a state all of whose children do has Phi3_s = 0.
 * ROUNDING: as w2cert (round-to-nearest then one ulp outward by bit stepping; table entries outward from arb).
 * Final test: up(mu * Gam_up(up(C/mu))) <= dn(theta z_s), theta = 1 - 2^-20.
 */

#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <omp.h>

#include <time.h>
#include <fenv.h>

/* ===== float heuristics (copied from two/two_eig.c with MLAM = 0; choices only) ===== */
static uint64_t nst, ntr; static const uint64_t *rowp; static const uint32_t *col; static const uint8_t *mul;
static uint8_t *deg;
static double lam, L, yL, hL, rL;      /* clip: v = L <=> y = yL = 1/(1+lam), h = hL = sqrt(lam/(1+lam)); r <= rL */
static double MLAM = 0;     /* env MLAM: lower bounds m_n on present ratios (see mlow); unset = q_n(lam), the code's original domain */
static double *z; static const double *lmu;
#ifdef COUNT
static long long cnt_par, cnt_ch, cnt_ev, cnt_c3, cnt_c3ev, cnt_c3nw, cnt_c3jump, cnt_c3fail;
#define CNT(x) __atomic_fetch_add(&x, 1, __ATOMIC_RELAXED)
#else
#define CNT(x)
#endif

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }
static void setlam(double l) {
    lam = l; L = log1p(lam); yL = 1/(1+lam); hL = sqrt(lam/(1+lam));
    /* y(r) = 2r/(sqrt(r^2+1)+r) = yL  <=>  r = yL/(2 sqrt(1-yL)) */
    rL = yL/(2*sqrt(1-yL));
}
/* lower bound m_n on the ratio of a present node with n transitions (notes §7, Theorem W3):
 * MLAM unset: q_n(lam) = lam (1+lam)^-n;  MLAM = 0: 0 (full relaxation);  MLAM = lam0 > 1/2: min(q_n(lam0), q_n(lam)) */
static double mlow(int n) {
    double q = lam*pow(1/(1+lam), n);
    if (MLAM < 0) return q;
    if (MLAM == 0) return 0;
    double q0 = MLAM*pow(1/(1+MLAM), n); return q0 < q ? q0 : q;
}

/* ---------- child (level-2 node) ---------- */
#define MAXG 8
typedef struct {
    int n, dead; double a[MAXG], ia[MAXG]; int m[MAXG];
    double wmax, nuend, Rplus, Rmin; int dzero;
    double x;          /* warm start log nu */
    int hasx;
} Child;

static void child_prep(Child *ch, uint32_t c) {
    ch->n = 0; ch->hasx = 0; ch->dead = 1;
    if (deg[c] == 0) return;
    double wmax = 0, amin = 1e300; int dpos = 0, dzero = 0;
    for (uint64_t t = rowp[c]; t < rowp[c+1]; t++) {
        double a = z[col[t]]; int m = mul[t];
        if (a > 0) { ch->a[ch->n] = a; ch->ia[ch->n] = 1/a; ch->m[ch->n] = m; ch->n++; wmax += m*a*hL; dpos += m; if (a < amin) amin = a; }
        else dzero += m;
    }
    if (ch->n == 0) return;
    ch->dead = 0; ch->wmax = wmax; ch->nuend = rL*amin; ch->dzero = dzero;
    ch->Rplus = lam*pow(yL, dpos); ch->Rmin = mlow(dpos+dzero);
}

/* evaluate at x = log nu (nu > nuend): psi, dpsi/dx, and t, W, R, dV/dx */
static inline void child_ev(const Child *ch, double x, double mu, double *psi, double *dpsi, double *Wo, double *Ro, double *dVo) {
    CNT(cnt_ev); double nu = exp(x), W = 0, P = 1, dV = 0;
    for (int j = 0; j < ch->n; j++) {
        double r = nu*ch->ia[j], h, y;
        if (r <= rL) { h = hL; y = yL; }
        else { double q = sqrt(r*r+1), iv = 1/(q*(q+r)); h = q*iv; y = 2*r*h; dV -= ch->m[j]*iv; }
        W += ch->m[j]*ch->a[j]*h;
        double yy = y; for (int k = 1; k < ch->m[j]; k++) yy *= y;
        P *= yy;
    }
    double R = lam*P, om = 1/(1+R), t = R*om;
    *psi = nu + mu - W*om; *dpsi = nu + om*(t*W + nu)*(-dV);
    *Wo = W; *Ro = R; *dVo = dV;
}

/* f*_c(mu) = max(0, sup_{u in [umin,L]} f_c(u) - mu u); returns 1 if present, with fs, u, du/dmu */
static int child_solve(Child *ch, double mu, double *fs, double *uo, double *duo) {
    CNT(cnt_ch); if (ch->dead) { *fs = 0; *uo = 0; *duo = 0; return 0; }
    double R, W, u, du;
    double psiend = ch->nuend + mu - ch->wmax/(1+ch->Rplus);
    if (psiend >= 0) {                 /* maximiser in the clipped / flat region V >= V_+ */
        W = ch->wmax; du = 0; R = ch->Rplus;
        if ((ch->dzero > 0 || ch->Rmin < ch->Rplus) && mu - W/(1+ch->Rplus) > 0) {
            R = W/mu - 1; if (R <= ch->Rmin) R = ch->Rmin; else du = -1/mu;
        }
        u = log1p(R);
    } else {
        double xl = log(ch->nuend), xh = log(ch->wmax);   /* psi(xl) < 0 < psi(xh) */
        double x = (ch->hasx && ch->x > xl && ch->x < xh) ? ch->x : 0.5*(xl+xh);
        double psi, dpsi, dV = 0; R = 0; W = 0;
        for (int it = 0; it < 100; it++) {
            child_ev(ch, x, mu, &psi, &dpsi, &W, &R, &dV);
            if (psi < 0) xl = x; else xh = x;
            double xn = x - psi/dpsi;
            if (!(xn > xl && xn < xh)) xn = 0.5*(xl+xh);
            double st = fabs(xn - x);
            if (st < 1e-9 || xh - xl < 1e-12) break;
            x = xn;
        }
        ch->x = x; ch->hasx = 1;
        u = log1p(R); du = (R/(1+R))*dV/dpsi;
    }
    double t = R/(1+R), f = t*W - mu*u;
    if (f > 0) { *fs = f; *uo = u; *duo = du; return 1; }
    *fs = 0; *uo = 0; *duo = 0; return 0;
}

/* ---------- three-level child (LEVELS=3, optional) ----------
 * f3_c(u) = t(u) * W3^(V(u)),  W3^ = concave majorant of V -> sup{ sum_e' f2_{c(e')}(v_e') : sum v_e' <= V }
 * (">=" relaxed to "<=": a superset, so an upper bound; it makes W3^ nondecreasing, hence f3_c concave by the
 * same psi argument).  W3^ is parametrised by nu >= 0 through the two-level child solve at "mu" = nu:
 * V(nu) = sum m v_e'(nu), W3^(V(nu)) = sum m (f2*_e'(nu) + nu v_e'(nu)); V jumps where a grandchild switches
 * absent/present, and on the jump W3^ is the chord of slope nu (solved directly in V). */
typedef struct { int n, dead; Child g[6]; int m[6]; double wmax, Vpk, Vmax, x, nuo; int hasx;
                 double nb[6], u0[6]; int ord[6]; } Child3;
/* breakpoints: nb_j = sup_u f2_j(u)/u (where grandchild j switches absent), u0_j its u there.  f2*_j is convex
 * decreasing with slope -v, so Newton nu <- nu + fstar/v from nu = 0 increases monotonically to nb_j. */
/* per-state cache for LEVELS=3, filled once per iteration by bp_pass(): for state c viewed as a two-level child
 * function f2_c: its peak value fpk = f2*(0), v at the peak, the breakpoint nb and u0 (0 if c is dead) */
static double (*bp)[4];
static void bp_state(uint64_t c, double *o) {
    Child g; child_prep(&g, (uint32_t)c); o[0] = o[1] = o[2] = o[3] = 0;
    if (g.dead) return;
    double fs, v, dv;
    if (!child_solve(&g, 0.0, &fs, &v, &dv)) return;
    o[0] = fs; o[1] = v;
    double nu = 0, f0 = fs, vv = v;
    for (int it = 0; it < 100; it++) {
        double nn = nu + fs/v, f2, v2, d2;
        if (!child_solve(&g, nn, &f2, &v2, &d2)) break;           /* rounding past the root: keep nu */
        nu = nn; vv = v2; fs = f2; v = v2;
        if (fs <= 1e-15*f0) break;
    }
    o[2] = nu + fs/v; o[3] = vv;
}
static void bp_pass(void) {
    #pragma omp parallel for schedule(dynamic, 4096)
    for (long long c = 0; c < (long long)nst; c++) bp_state(c, bp[c]);
}
static void child3_prep(Child3 *c3, uint32_t c) {
    c3->n = 0; c3->dead = 1; c3->hasx = 0;
    if (deg[c] == 0) return;
    double W = 0, V = 0; int D = 0;
    for (uint64_t t = rowp[c]; t < rowp[c+1]; t++) {
        uint32_t gc = col[t]; D += mul[t];
        if (bp[gc][0] <= 0) continue;
        int j = c3->n; Child *g = &c3->g[j]; child_prep(g, gc); c3->m[j] = mul[t];
        W += mul[t]*bp[gc][0]; V += mul[t]*bp[gc][1];
        c3->nb[j] = bp[gc][2]; c3->u0[j] = bp[gc][3]; c3->ord[j] = j; c3->n++;
    }
    if (c3->n == 0 || W <= 0) return;
    c3->dead = 0; c3->wmax = W; c3->Vpk = V; c3->Vmax = log(lam/mlow(D));
    for (int i = 1; i < c3->n; i++) { int k = c3->ord[i], j = i-1; while (j >= 0 && c3->nb[c3->ord[j]] > c3->nb[k]) { c3->ord[j+1] = c3->ord[j]; j--; } c3->ord[j+1] = k; }
}
/* evaluate at nu; grandchild 'skip' (if >= 0) is excluded and its two one-sided options returned separately */
static inline void child3_ev(Child3 *c3, double nu, double mu, int skip, double *psi, double *dpsi, double *Wo, double *Vo, double *dVo) {
    CNT(cnt_c3ev); double W = 0, V = 0, dV = 0;
    for (int j = 0; j < c3->n; j++) { double fs, v, dv; if (j == skip) continue;
        if (child_solve(&c3->g[j], nu, &fs, &v, &dv)) { W += c3->m[j]*(fs + nu*v); V += c3->m[j]*v; dV += c3->m[j]*dv*nu; } }
    double R = lam*exp(-V), om = 1/(1+R), t = R*om;
    *psi = nu + mu - W*om; *dpsi = nu + om*(t*W + nu)*(-dV); *Wo = W; *Vo = V; *dVo = dV;
}
static inline double psi_of(double nu, double mu, double W, double V) { return nu + mu - W/(1+lam*exp(-V)); }
static int child3_solve(Child3 *c3, double mu, double *fs, double *uo, double *duo) {
    CNT(cnt_c3);
    if (c3->dead) { *fs = 0; *uo = 0; *duo = 0; return 0; }
    double R, W, du = 0, V;
    double Rpk = lam*exp(-c3->Vpk);
    if (mu - c3->wmax/(1+Rpk) >= 0) {           /* flat part V in [Vpk, Vmax], nu = 0 */
        W = c3->wmax; R = Rpk; c3->nuo = 0;
        if (mu > 0 && c3->Vmax > c3->Vpk) { double Rmin = lam*exp(-c3->Vmax); R = W/mu - 1; if (R >= Rpk) R = Rpk; else if (R <= Rmin) R = Rmin; else du = -1/mu; }
    } else {
        /* locate the root among the sorted breakpoints: values psi-(nb_k) <= psi+(nb_k) <= psi-(nb_k+1) ... */
        int lo = 0, hi = c3->n - 1, kin = -1;   /* find smallest k with psi+(nb_k) >= 0 */
        double Wm, Vm, Wp, Vp, pm, pp;
        int found = -1; double fVm = 0, fWp = 0, fVp = 0, fpm = 0;
        while (lo <= hi) {
            int md = (lo+hi)/2, j = c3->ord[md]; double nu = c3->nb[j], ps, dp, Wx, Vx, dV;
            child3_ev(c3, nu, mu, j, &ps, &dp, &Wx, &Vx, &dV);
            Wp = Wx; Vp = Vx; pp = psi_of(nu, mu, Wp, Vp);                        /* j absent  */
            Wm = Wx + c3->m[j]*nu*c3->u0[j]; Vm = Vx + c3->m[j]*c3->u0[j]; pm = psi_of(nu, mu, Wm, Vm);   /* j present (f* = 0) */
            if (pp >= 0) { found = md; fVm = Vm; fWp = Wp; fVp = Vp; fpm = pm; hi = md - 1; } else lo = md + 1;
        }
        (void)kin;
        if (found < 0) found = c3->n;   /* cannot happen (all absent: psi = nu + mu > 0); guard */
        if (found < c3->n && fpm < 0) {   /* root inside the jump at nb: W^ = Wp + nb (V - Vp) on [Vp, Vm] */
            double nu = c3->nb[c3->ord[found]], a = fVp, b = fVm;
            for (int it = 0; it < 200; it++) { double m = 0.5*(a+b); if (psi_of(nu, mu, fWp + nu*(m - fVp), m) > 0) a = m; else b = m; if (b - a < 1e-15*(1+b)) break; }
            V = 0.5*(a+b); W = fWp + nu*(V - fVp); du = 0; c3->nuo = nu; CNT(cnt_c3jump);
        } else {                           /* smooth interval (nb_{found-1}, nb_found) */
            double xl = found > 0 ? log(c3->nb[c3->ord[found-1]]) : log(1e-14*c3->wmax);
            double xh = found < c3->n ? log(c3->nb[c3->ord[found]]) : log(c3->wmax);
            double x = (c3->hasx && c3->x > xl && c3->x < xh) ? c3->x : 0.5*(xl+xh), ps, dp, Wx = 0, Vx = 0, dV = 0, Wl = 0, Vl = 0;
            int ok = 0;
            for (int it = 0; it < 200; it++) {
                CNT(cnt_c3nw); child3_ev(c3, exp(x), mu, -1, &ps, &dp, &Wx, &Vx, &dV);
                if (ps < 0) { xl = x; Wl = Wx; Vl = Vx; } else xh = x;
                if (fabs(ps) <= 1e-13*(exp(x) + mu + Wx)) { ok = 1; break; }
                double xn = (dp > 0) ? x - ps/dp : 0.5*(xl+xh);
                if (!(xn > xl && xn < xh)) xn = 0.5*(xl+xh);
                if (fabs(xn - x) < 1e-10 || xh - xl < 1e-13) { ok = 1; break; }   /* psi is continuous on this interval */
                x = xn;
            }
            c3->x = x; c3->hasx = 1; c3->nuo = exp(x);
            if (ok) { W = Wx; V = Vx; R = lam*exp(-V); du = (R/(1+R))*dV/dp; }
            else if (Wl > 0) { W = Wl; V = Vl; du = 0; CNT(cnt_c3fail); }
            else { W = Wx; V = Vx; du = 0; }
        }
        R = lam*exp(-V);
    }
    double u = log1p(R), t = R/(1+R), f = t*W - mu*u;
    if (f > 0) { *fs = f; *uo = u; *duo = du; return 1; }
    *fs = 0; *uo = 0; *duo = 0; return 0;
}


/* ===== rigorous primitives (copied from w2cert/w2cert.c) ===== */
static double *HT, *GT; static long NH, NG; static double sqrtG_up, lam_hi;
static const double *TT, *UU, *THI, *TLO, *UL, *UH; static long NTUV; static double SCL, Llo, Lhi, lamf;

static void *map_file(const char *fn, size_t *len) {
    int fd = open(fn, O_RDONLY); if (fd < 0) { perror(fn); exit(1); }
    struct stat st; fstat(fd, &st); *len = st.st_size;
    void *p = mmap(NULL, *len, PROT_READ, MAP_PRIVATE, fd, 0); if (p == MAP_FAILED) { perror("mmap"); exit(1); }
    close(fd); return p;
}
static inline double up(double q) { if (q == 0.0) return 4.9406564584124654e-324;
    uint64_t b; memcpy(&b, &q, 8); if (q > 0) b++; else b--; memcpy(&q, &b, 8); return q; }
static inline double dn(double q) { if (q == 0.0) return -4.9406564584124654e-324;
    uint64_t b; memcpy(&b, &q, 8); if (q > 0) b--; else b++; memcpy(&q, &b, 8); return q; }
static inline double dnpos(double q) { double r = dn(q); return r < 0 ? 0.0 : r; }

/* H upper bound for true argument >= r >= 0 (chord on convex, monotone envelope), as in iwcheck.c */
static inline double H_up(double r) {
    if (!(r >= 0) || isnan(r)) return INFINITY;       /* referee 2026-12-13: no (long) cast of NaN */
    if (r >= 128.0) return up(0.25 / r);
    double x = r * 8192.0; long i = (long)x; double w = x - (double)i;
    double d = up(HT[i] - HT[i + 1]); double om = up(1.0 - w);
    return up(HT[i + 1] + up(d * om));
}
/* Gamma upper bound for true argument <= c */
static inline double Gam_up(double c) {
    if (!(c >= 0) || !isfinite(c)) return INFINITY;  /* referee 2026-12-13 */
    double x = c * 65536.0;
    if (x >= (double)(NG - 1)) return up(sqrtG_up * c);
    long i = (long)x; double w = x - (double)i;
    double d = up(GT[i + 1] - GT[i]); return up(GT[i] + up(d * w));
}

typedef struct { int n; double zz[8], mm[8]; int dc; } Kid;   /* grandchildren with z > 0; dc = deg(c) */

static inline void kid_prep(Kid *k, uint32_t c) {
    k->n = 0; k->dc = deg[c];
    for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++) { double zz = z[col[e]]; if (zz > 0) { k->zz[k->n] = zz; k->mm[k->n] = mul[e]; k->n++; } }
}
/* float: V(nu), W(nu) */
static inline void kid_VW(const Kid *k, double nu, double *V, double *W) {
    double yL = 1.0 / (1.0 + lamf), v = 0, w = 0;
    for (int j = 0; j < k->n; j++) { double r = nu / k->zz[j]; double y = 2 * r / (sqrt(r * r + 1) + r); if (y < yL) y = yL;
        v += k->mm[j] * (-log(y)); w += k->mm[j] * k->zz[j] * sqrt(1 - y); }
    *V = v; *W = w;
}
static inline double kid_phi(const Kid *k, double nu, double mu) {
    double V, W; kid_VW(k, nu, &V, &W); double x = lamf * exp(-V);
    return x / (1 + x) * W - mu * log1p(x);
}
/* float heuristic for nu */
static double kid_nu(const Kid *k, double mu) {
    double zmin = 1e300, zmax = 0; for (int j = 0; j < k->n; j++) { if (k->zz[j] < zmin) zmin = k->zz[j]; if (k->zz[j] > zmax) zmax = k->zz[j]; }
    double lo = log(zmin) - 8, hi = log(zmax) + 8, bx = lo, bf = -1e300;   /* coarse scan first: phi is flat */
    for (int i = 0; i <= 96; i++) { double x = lo + (hi - lo) * i / 96.0, f = kid_phi(k, exp(x), mu); if (f > bf) { bf = f; bx = x; } }
    double a = bx - (hi - lo) / 96.0, b = bx + (hi - lo) / 96.0; const double gr = 0.6180339887498949;   /* (plateau at small nu) */
    double x1 = b - gr * (b - a), x2 = a + gr * (b - a), f1 = kid_phi(k, exp(x1), mu), f2 = kid_phi(k, exp(x2), mu);
    for (int it = 0; it < 70; it++) {
        if (f1 >= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a); f1 = kid_phi(k, exp(x1), mu); }
        else          { a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a); f2 = kid_phi(k, exp(x2), mu); }
    }
    return exp(0.5 * (a + b));
}

typedef struct { long a, b; double B; } Cell;

/* ---- f*_c(mu) via the u-concavity lemma ----------------------------------------------------------
 * Fix nu >= 0 and any double A' >= A_c(nu) (so W_c(V) <= A' + nu V for all V >= 0, W_c extended by its
 * last value beyond deg(c) L).  With s = e^{-u}, t = 1 - s, V = V(u) = log(lam/(e^u - 1)), u in (0, L]:
 *   psi(u) = t (A' + nu V) - mu u,   psi'(u) = s (A' + nu V) - nu - mu,   psi'' = -s (A' + nu V + nu/(1-s)) <= 0,
 * so psi is concave and every tangent line l_i(u) = psi(u_i) + psi'(u_i)(u - u_i) bounds psi on (0, L].
 * f*_c(mu) <= max(0, sup_{[umin,L]} psi) <= max(0, max(sup_{[umin,uc]} l_a, sup_{[uc,L]} l_b)) for any uc and
 * any two grid points a, b (V_i = i 2^-S exact; t, u from outward tables).  nu, uc, a, b are chosen by
 * float heuristics; they affect tightness only. */
static inline double H_fl(double r) {               /* float H(r) = max_{v in [0,L]} h(v) - r v */
    double y = 2 * r / (sqrt(r * r + 1) + r), yL = 1.0 / (1.0 + lamf); if (y < yL) y = yL;
    return sqrt(1 - y) + r * log(y);
}
static inline double A_fl(const Kid *k, double nu) { double A = 0; for (int j = 0; j < k->n; j++) A += k->mm[j] * k->zz[j] * H_fl(nu / k->zz[j]); return A; }
static inline double A_up(const Kid *k, double nu) {
    double A = 0.0;
    for (int j = 0; j < k->n; j++) { double r = dnpos(nu / k->zz[j]); A = up(A + up(up(k->mm[j] * k->zz[j]) * H_up(r))); }
    return A;
}
/* float: maximiser V* (>= 0) and value of psi for given (A, nu), by safeguarded Newton on psi' in u */
static double psi_max(double A, double nu, double mu, double umin, double *Vstar) {
    double Lf = Llo, lo = umin, hi = Lf, u;
    #define DPSI(u_, d1, d2) do { double s_ = exp(-(u_)), V_ = log(lamf / expm1(u_)); double q_ = A + nu * V_; \
        d1 = s_ * q_ - nu - mu; d2 = -s_ * (q_ + nu / (1 - s_)); } while (0)
    double d1, d2; DPSI(Lf, d1, d2);
    double e1, e2; DPSI(umin, e1, e2); (void)e2;
    if (d1 >= 0) u = Lf;
    else if (e1 <= 0) u = umin;
    else {
        u = 0.5 * (lo + hi);
        for (int it = 0; it < 60; it++) {
            DPSI(u, d1, d2);
            if (d1 > 0) lo = u; else hi = u;
            double un = u - d1 / d2;
            if (!(un > lo && un < hi)) un = 0.5 * (lo + hi);
            if (fabs(un - u) <= 1e-15 * u) { u = un; break; }
            u = un;
        }
    }
    double V = log(lamf / expm1(u)); if (V < 0) V = 0;
    *Vstar = V;
    return (1 - exp(-u)) * (A + nu * V) - mu * u;
}
/* rigorous upper bound of the tangent line at grid point i, evaluated at the exact double w */
static inline double line_up(double Ap, double nu, double mu, long i, double w) {
    double V = (double)i / SCL;
    double q = up(Ap + up(nu * V));                          /* >= 0 */
    /* Read q as A'' + nu V_i with A'' = q - nu V_i >= A': psi built from A'' is still concave (Lemma C) and
     * still dominates t W - mu u, and both psi(u_i) and the slope interval below use this same A'', so using
     * the upper value q inside the LOWER slope bound plo is sound (referee, 2026-12-13). */
    double psi = up(up(TT[i] * q) - dnpos(mu * UL[i]));      /* psi(u_i) <= ... */
    double slo = dnpos(1.0 - THI[i]), shi = up(1.0 - TLO[i]);  /* s = 1 - t */
    double plo = dn(dn(dn(slo * q) - nu) - mu), phi = up(up(up(shi * q) - nu) - mu);
    double dlo = dn(w - UH[i]), dhi = up(w - UL[i]);         /* w - u_i */
    double m = up(plo * dlo), x; if (isnan(m)) m = INFINITY;
    x = up(plo * dhi); if (!(x <= m)) m = x;
    x = up(phi * dlo); if (!(x <= m)) m = x;
    x = up(phi * dhi); if (!(x <= m)) m = x;
    return up(psi + m);
}

/* ===== three-level bounds (new) ============================================================== */
static int NU0 = 0; static long long DBGS = -1, DBGC = -1;
#define UMIN_F 1e-12          /* float search only; the rigorous lines are evaluated on all of (0, L] */
/* sup over u in (0, L] of psi(u) = t(u)(Ap + nu V(u)) - mu u, for a double Ap >= 0 and nu >= 0:
 * psi is concave (Lemma C / Lemma D3(d)); two tangent lines at grid points ib (on [0, uc]) and ia (on [uc, L])
 * bound it, each maximised at an end of its interval.  Returns a rigorous upper bound (may be negative). */
static double tangent_bound(double Ap, double nu, double mu) {
    /* nu = 0: psi(u) = (1 - e^{-u}) Ap - mu u is smooth and concave on [0, L] with psi(0) = 0, psi'(0) = Ap - mu,
     * so psi(u) <= (Ap - mu) u <= 0 whenever Ap <= mu (exact double comparison; Ap is already an upper bound). */
    if (nu == 0.0 && Ap <= mu) return 0.0;
    /* nu = 0, Ap > mu: sup_{u >= 0} psi = mu (x - 1 - log x), x = Ap/mu, and log x >= (x-1) - (x-1)^2/2 for x >= 1,
     * log(1+d) >= d - d^2/2 + d^3/3 - d^4/4 for all d >= 0 (the difference has derivative d^4/(1+d) >= 0), so
     * psi <= mu (d^2/2 - d^3/3 + d^4/4) with d = x - 1 (used as a further candidate; valid on all u >= 0).
     * Rounding: d^2/2 and d^4/4 up, d^3/3 down (d >= 0). */
    double Bq = INFINITY;
    if (nu == 0.0) { double d = up(up(Ap / mu) - 1.0), d2u = up(d * d), d2l = dn(d * d);
        double t2 = d2u * 0.5, t3 = dn(dn(d2l * d) / 3.0), t4 = up(d2u * d2u) * 0.25;
        if (t3 < 0) t3 = 0;
        Bq = up(mu * up(up(t2 - t3) + t4)); }
    double Vstar; psi_max(Ap, nu, mu, UMIN_F, &Vstar);
    double uc = log1p(lamf * exp(-Vstar));
    if (!(uc >= 0) || !(uc <= Lhi)) uc = 0.5 * Lhi;
    long ia = (long)floor(Vstar * SCL); if (!(ia >= 0)) ia = 0; if (ia > NTUV - 1) ia = NTUV - 1;
    long ib = ia + 1;
    double B = line_up(Ap, nu, mu, ib, 0.0), x; if (isnan(B)) B = INFINITY;
    x = line_up(Ap, nu, mu, ib, uc); if (!(x <= B)) B = x;
    x = line_up(Ap, nu, mu, ia, uc); if (!(x <= B)) B = x;
    x = line_up(Ap, nu, mu, ia, Lhi); if (!(x <= B)) B = x;
    if (isnan(B)) B = INFINITY;
    if (Bq < B) B = Bq;
    return B;
}
/* rigorous upper bound of kappa*_c(nu) (Lemma D3(c),(d)) for the state whose Kid is k; nup = float choice of nu' */
static double kap_bound(const Kid *k, double nu, double nup, double nmax) {
    if (k->n == 0) return 0.0;                     /* W_c == 0  =>  kappa_c == 0 */
    double best = tangent_bound(A_up(k, nup), nup, nu);
    if (nup > 0) { double b0 = tangent_bound(A_up(k, 0.0), 0.0, nu); if (b0 < best) best = b0; }
    if (nmax > 0) {                                /* the float child sat on a kink (nu' not set): search nu' in [0, nmax] */
        const double gr = 0.6180339887498949; double a = 0, b = nmax;
        double x1 = b - gr * (b - a), x2 = a + gr * (b - a);
        double f1 = tangent_bound(A_up(k, x1), x1, nu), f2 = tangent_bound(A_up(k, x2), x2, nu);
        for (int it = 0; it < 40; it++) {
            if (f1 <= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a); f1 = tangent_bound(A_up(k, x1), x1, nu); }
            else          { a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a); f2 = tangent_bound(A_up(k, x2), x2, nu); }
        }
        if (f1 < best) best = f1;
        if (f2 < best) best = f2;
    }
    return best > 0 ? best : 0.0;
}
/* rigorous upper bound of f3*_c(mu) using multiplier nu >= 0 (Lemma D3(b),(d)); *any = 0 iff W3_c == 0 */
static double f3_bound(uint32_t c, double mu, double nu, int *any) {
    double A3 = 0.0; *any = 0;
    for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++) {
        uint32_t gc = col[e]; Kid k; kid_prep(&k, gc);
        if (k.n == 0) continue;
        *any = 1;
        Child g; child_prep(&g, gc); double fs, u, du, nup = 0.0;
        if (!g.dead) { child_solve(&g, nu, &fs, &u, &du); if (g.hasx) nup = exp(g.x); }
        if (!(nup >= 0) || !isfinite(nup)) nup = 0.0;
        double nmax = (!g.dead && !g.hasx) ? 2.0 * g.nuend + 1e-3 : 0.0;
        double kb = kap_bound(&k, nu, nup, nmax);
        A3 = up(A3 + up((double)mul[e] * kb));
        if (DBGC == (long long)c) fprintf(stderr, "  gc %u mul %d nu %.6g nup %.6g hasx %d float fs %.10g v %.6g  kap_rig %.10g (n %d)\n", gc, mul[e], nu, nup, g.hasx, fs, u, kb, k.n);
    }
    if (!*any) return 0.0;
    double B = tangent_bound(A3, nu, mu);
    if (DBGC == (long long)c) { double Vs; double pm = psi_max(A3, nu, mu, UMIN_F, &Vs); fprintf(stderr, "  A3 %.10g psi_max float %.10g V* %.6g (5L=%.4g) B %.10g\n", A3, pm, Vs, 5*Lhi, B); }
    return B > 0 ? B : 0.0;
}
    /* env NU0=1: also try nu = 0 for every child (retry pass) */
static double state_bound(uint64_t s, double mu, int *zeroflag) {
    double C = 0.0; int allzero = 1;
    for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) {
        uint32_t c = col[e];
        Child3 c3; child3_prep(&c3, c); double nu = 0.0, fs, u, du;
        double fsf = 0.0, nhi = 0.0;
        if (!c3.dead) { c3.nuo = 0.0; child3_solve(&c3, mu, &fs, &u, &du); nu = c3.nuo; fsf = fs; nhi = c3.wmax; }
        if (!(nu >= 0) || !isfinite(nu)) nu = 0.0;
        int any; double f = f3_bound(c, mu, nu, &any);
        if (!any) continue;
        allzero = 0;
        if (f > fsf + 1e-9 * (1.0 + fsf) && nu > 0) { int an; double f0 = f3_bound(c, mu, 0.0, &an); if (f0 < f) f = f0; }
        if (f > fsf + 1e-9 * (1.0 + fsf) && nhi > 0) {   /* float multiplier not good enough: search nu in [0, max(2nu, W3max)] */
            const double gr = 0.6180339887498949; double a = 0, b = 2 * nu > nhi ? 2 * nu : nhi; int an;
            double x1 = b - gr * (b - a), x2 = a + gr * (b - a);
            double f1 = f3_bound(c, mu, x1, &an), f2 = f3_bound(c, mu, x2, &an);
            for (int it = 0; it < 30 && !(f1 <= fsf + 1e-10 || f2 <= fsf + 1e-10); it++) {
                if (f1 <= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a); f1 = f3_bound(c, mu, x1, &an); }
                else          { a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a); f2 = f3_bound(c, mu, x2, &an); }
            }
            if (f1 < f) f = f1;
            if (f2 < f) f = f2;
        }
        if (DBGS == (long long)s) { double tv = 0; if (!c3.dead) { Child3 cc; child3_prep(&cc, c); double a1,a2; cc.nuo=0; child3_solve(&cc, mu, &tv, &a1, &a2); }
            fprintf(stderr, "dbg s %llu child %u mul %d mu %.6g nu %.6g float f3* %.10g rig %.10g dead %d wmax %.6g Vpk %.6g n %d\n", (unsigned long long)s, c, mul[e], mu, nu, tv, f, c3.dead, c3.wmax, c3.Vpk, c3.n); }
        if (NU0 && nu > 0) { double f0 = f3_bound(c, mu, 0.0, &any); if (f0 < f) f = f0; }
        C = up(C + up((double)mul[e] * f));
    }
    *zeroflag = allzero;
    if (allzero) return 0.0;
    double B = up(mu * Gam_up(up(C / mu)));
    return isnan(B) ? INFINITY : B;
}

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage: w3cert DUMP Z LMU HTAB TUVTAB P Q [maxstates]\n"); return 1; }
    if (fegetround() != FE_TONEAREST) { fprintf(stderr, "rounding mode is not to-nearest\n"); return 1; }
    size_t len; const uint8_t *p = map_file(argv[1], &len);
    memcpy(&nst, p, 8); memcpy(&ntr, p + 8, 8);
    if (len != 16 + 8 * (nst + 1) + 4 * ntr + ntr) { fprintf(stderr, "dump size\n"); return 1; }
    rowp = (const uint64_t *)(p + 16); col = (const uint32_t *)(p + 16 + 8 * (nst + 1)); mul = p + 16 + 8 * (nst + 1) + 4 * ntr;
    size_t lz; z = (double *)map_file(argv[2], &lz); if (lz != 8 * nst) { fprintf(stderr, "z size\n"); return 1; }
    size_t ll; lmu = map_file(argv[3], &ll); if (ll != 8 * nst) { fprintf(stderr, "lmu size\n"); return 1; }
    size_t lt; const double *tb = map_file(argv[4], &lt);
    lam_hi = tb[0]; sqrtG_up = tb[1]; NH = (long)tb[4]; NG = (long)tb[6];
    if (tb[3] != 128.0 || tb[5] != 65536.0 || NH != 128L * 8192 || lt != 8 * (8 + NH + 1 + NG + 1)) { fprintf(stderr, "bad H table\n"); return 1; }
    HT = malloc(8 * (NH + 1)); GT = malloc(8 * (NG + 1));
    memcpy(HT, tb + 8, 8 * (NH + 1)); memcpy(GT, tb + 8 + NH + 1, 8 * (NG + 1));
    for (long j = NH - 1; j >= 0; j--) if (HT[j] < HT[j + 1]) HT[j] = HT[j + 1];
    for (long j = 1; j <= NG; j++) if (GT[j] < GT[j - 1]) GT[j] = GT[j - 1];
    size_t lu; const double *tu = map_file(argv[5], &lu);
    if (tu[0] != lam_hi) { fprintf(stderr, "lambda mismatch between tables (%.17g vs %.17g)\n", tu[0], lam_hi); return 1; }
    Llo = tu[1]; Lhi = tu[2]; SCL = ldexp(1.0, (int)tu[3]); NTUV = (long)tu[4];
    if (tu[5] != 4.0 || lu != 8 * (8 + 4 * (NTUV + 1))) { fprintf(stderr, "bad tuv table\n"); return 1; }
    TT = tu + 8; TLO = tu + 8 + (NTUV + 1); UU = tu + 8 + 2 * (NTUV + 1); UH = tu + 8 + 3 * (NTUV + 1); THI = TT; UL = UU; lamf = lam_hi;
    {   double P = strtod(argv[6], 0), Q = strtod(argv[7], 0);
        if (!(P > 0 && Q > 0) || P != floor(P) || Q != floor(Q) || P > 1e15 || Q > 1e15) { fprintf(stderr, "bad P Q\n"); return 1; }
        if (!(fma(lam_hi, Q, -P) >= 0) || !(fma(nextafter(lam_hi, 0), Q, -P) < 0)) { fprintf(stderr, "lam_hi %.17g is not up(P/Q)\n", lam_hi); return 1; }
    }
    uint64_t lim = argc > 8 ? strtoull(argv[8], 0, 10) : nst;
    if (lim > nst) lim = nst;
    if (getenv("NU0")) NU0 = atoi(getenv("NU0"));
    if (getenv("DBGS")) DBGS = atoll(getenv("DBGS"));
    if (getenv("DBGC")) DBGC = atoll(getenv("DBGC"));

    deg = malloc(nst); long roots = 0, bad = 0;
    if (rowp[0] != 0 || rowp[nst] != ntr) { fprintf(stderr, "rowp ends\n"); return 1; }
    for (uint64_t s = 0; s < nst; s++) { if (rowp[s + 1] < rowp[s] || rowp[s + 1] > ntr || rowp[s + 1] - rowp[s] > 6) { fprintf(stderr, "bad row %lu\n", (unsigned long)s); return 1; }
        int d = 0; for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) { d += mul[e]; if (mul[e] == 0 || col[e] >= nst) bad++; }
        if (d > 6) { fprintf(stderr, "degree > 6\n"); return 1; } deg[s] = d; if (d == 6) roots++; }
    for (uint64_t e = 0; e < ntr; e++) if (col[e] < nst && deg[col[e]] == 6) bad++;   /* col >= nst already counted */
    long badz = 0; for (uint64_t s = 0; s < nst; s++) { if (!isfinite(z[s]) || z[s] < 0) badz++; if (deg[s] > 0 && deg[s] < 6 && !(z[s] > 0)) badz++; }
    printf("w3cert: dump %s: states %lu transitions %lu roots %ld bad-edges(incl. into roots) %ld bad-z %ld\n", argv[1], (unsigned long)nst, (unsigned long)ntr, roots, bad, badz);
    printf("lambda_hi %.17g L [%.17g, %.17g] grid 2^-%d (%ld points) theta = 1-2^-20  NU0 %d\n", lam_hi, Llo, Lhi, (int)tu[3], NTUV, NU0);
    if (roots != 1 || bad || badz) { printf("VERDICT FAIL (structure)\n"); return 2; }
    const double theta = 1.0 - ldexp(1.0, -20);

    /* float heuristics: lam for the copied solver, breakpoints of every state (choices only) */
    setlam(lamf); MLAM = 0;
    double t0 = omp_get_wtime();
    bp = malloc(32 * nst); bp_pass();
    printf("float breakpoints %.1f s\n", omp_get_wtime() - t0); fflush(stdout);

    long nfail = 0, ncond = 0, nzero = 0, nretry = 0; double maxr = 0; uint64_t argmax = 0;
    long hist[6] = {0};
#pragma omp parallel for schedule(dynamic, 1024) reduction(+:nfail, ncond, nzero, nretry)
    for (uint64_t s = 0; s < lim; s++) {
        if (deg[s] == 0 || deg[s] == 6) continue;
        ncond++;
        double zs = z[s], thr = dnpos(theta * zs);
        double mu = exp(lmu[s]); if (!(mu > 0) || !isfinite(mu)) mu = zs;
        int zf; double B = state_bound(s, mu, &zf);
        if (zf) { nzero++; continue; }
        if (!(B <= thr)) {                                  /* retry: golden search over log mu, rigorous each time */
            nretry++;
            double a = log(mu) - 3, b = log(mu) + 3; const double gr = 0.6180339887498949;
            double x1 = b - gr * (b - a), x2 = a + gr * (b - a);
            double f1 = state_bound(s, exp(x1), &zf), f2 = state_bound(s, exp(x2), &zf);
            if (f1 < B) B = f1;
            if (f2 < B) B = f2;
            for (int it = 0; it < 40 && !(B <= thr); it++) {
                if (f1 <= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a); f1 = state_bound(s, exp(x1), &zf); if (f1 < B) B = f1; }
                else          { a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a); f2 = state_bound(s, exp(x2), &zf); if (f2 < B) B = f2; }
            }
        }
        double r = B / zs; if (isnan(r)) r = INFINITY;
        if (!(B <= thr)) nfail++;
        int hb = r < 0.99 ? 0 : r < 0.999 ? 1 : r < 0.9999 ? 2 : r < 0.99999 ? 3 : (B <= thr) ? 4 : 5;
#pragma omp atomic
        hist[hb]++;
        if (r > maxr) {
#pragma omp critical
            { if (r > maxr) { maxr = r; argmax = s; } }
        }
        if (getenv("W3DBG") && s < 50) fprintf(stderr, "state %lu deg %d ratio %.12f\n", (unsigned long)s, deg[s], r);
        if (omp_get_thread_num() == 0 && (s & 0x7FFFF) == 0) { fprintf(stderr, "  .. state %lu, %.0f s\n", (unsigned long)s, omp_get_wtime() - t0); }
    }
    printf("condition states %ld  Phi3 = 0 exactly %ld  mu-retries %ld\n", ncond, nzero, nretry);
    printf("ratio histogram: <.99 %ld | <.999 %ld | <.9999 %ld | <.99999 %ld | <=theta %ld | FAIL %ld\n", hist[0], hist[1], hist[2], hist[3], hist[4], hist[5]);
    printf("max rigorous bound/z_s = %.12f at state %lu\n", maxr, (unsigned long)argmax);
    printf("VERDICT %s  failing states %ld  (wall %.1f s)\n", nfail ? "FAIL" : lim < nst ? "PARTIAL (maxstates set; not a certificate)" : "PASS", nfail, omp_get_wtime() - t0);
    return nfail ? 2 : 0;
}
