/* two_eig.c -- float nonlinear Perron vector for the TWO-LEVEL sup-potential criterion (Theorem W2,
 * notes/sup-potential-z3.md §5), hard-core Z^3 push, 2026-12-12.  FLOAT ONLY: the output z (and log mu per state)
 * is meant for a later rigorous check; nothing here is a proof.
 *
 * Per state s (non-root, deg >= 1) it computes the Lagrangian dual bound of Lemma D2,
 *     Phi2_s(z) <= D_s(mu) = mu * Gamma(C(mu)/mu),   C(mu) = sum_e f*_{c(e)}(mu),
 * minimised over mu > 0, with every f*_c(mu) evaluated EXACTLY (to float precision, no tables, no hulls):
 *
 *  (a) f_c is concave on its present domain [u_min(c), L].  Writing phi(V) = t(V) W_c(V) - mu u(V) with
 *      R = lam e^-V, t = R/(1+R), u = log(1+R), one gets phi'(V) = t * psi(V),
 *          psi(V) = nu(V) + mu - W_c(V)/(1+R),     nu(V) = W_c'(V) (the inner multiplier),
 *      and psi is nonincreasing in V (nu nonincreasing, W/(1+R) nondecreasing).  So phi is unimodal for EVERY mu,
 *      i.e. f_c(u) - mu u is quasiconcave for all mu, i.e. f_c is concave.  The maximiser is the root of psi.
 *  (b) W_c is parametrised by nu: v_j = clipped maximiser of a_j h(v) - nu v.  With r = nu/a_j, q = sqrt(r^2+1):
 *          h(v_j) = 1/(q+r),  y_j = e^{-v_j} = 2r/(q+r),  nu dv_j/dnu = -h/q     (unclipped; clip at v = L).
 *      So W, e^{-V} = prod y_j and dV/dlog(nu) cost one sqrt and one division per grandchild: no logs.
 *  (c) psi(log nu) is increasing; safeguarded Newton.  Zero-weight grandchildren (deg-0 states) give the flat
 *      part W = W_max for V in [V_+, deg(c) L], solved in closed form.
 *  (d) D(mu) is convex in mu (a sup of affine functions of mu); D'(mu) = g(U*) (U*(C/mu) - S(mu)),
 *      S = sum_e u_e(mu), U* = argmax_U g(U)(U + c) solves U + c = 2(1 + lam e^-U).  Safeguarded Newton on
 *      Delta(log mu) = U* - S (monotone; jumps where a child switches absent/present -> bisection).
 *      Every evaluated mu gives a valid upper bound; the reported value is the least of them.
 *  A primal value g(S) sum_e f_e(u_e) at the final mu (a feasible point, so a LOWER bound for Phi2_s) is also
 *  computed; max primal/z is printed as "lower" (duality-gap diagnostic).
 *
 * Power iteration as supcert_eig: z <- (Phi2(z)/r + z)/2 with r = max_s Phi2_s(z)/z_s (the Collatz-Wielandt
 * upper value, printed each iteration; the per-level contraction is sqrt(r)), then normalise max z = 1 and floor
 * z_s >= 2^-FLOOR on non-root states of positive degree (z = 0 on degree-0 states).
 *
 * Usage: two_eig DUMP LAM ITERS [ZIN|-] [ZOUT]          ZOUT: nst doubles; ZOUT.lmu: nst doubles (log mu_s)
 *   env  LEVELS=1|2|3 (default 2; 1 = one-level Theorem W, for validation against supcert_eig; 3 = three-level,
 *        optional, see child3_solve; the CW value is then max Phi3/z, per level its cube root)
 *        FLOOR=24, DAMP=0.8 (weight of the new vector; 0.5 as supcert_eig is slower, 1.0 may oscillate), PREFETCH=1, STOPBELOW=r (stop as soon as CW <= r),
 *        STOPCONV=eps (stop when CW changed by < eps over the last 10 iterations), PHIOUT=file (writes, for the
 *        INPUT vector of the last iteration, nst doubles Phi2 dual values, then nst doubles primal values),
 *        LMUIN=file (warm-start log mu; default ZIN.lmu if it exists)
 * Bisection: two_eig DUMP bisect LO HI TOL ITERS [ZIN|-] [ZOUT_PREFIX]
 *        runs each lambda until CW < 1 (lambda below lambda*) or converged above 1; warm-starts from the last z.
 * Build: gcc -O3 -march=native -fopenmp -o two_eig two_eig.c -lm
 * Memory: the dump is mmapped (file size), plus 3 doubles + 1 byte per state.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>
#include <omp.h>

static uint64_t nst, ntr; static const uint64_t *rowp; static const uint32_t *col; static const uint8_t *mul;
static uint8_t *deg;
static double lam, L, yL, hL, rL, lamlo = -1;   /* lamlo >= 0: interval relaxation for all lambda' in [lamlo, lam] (zdpush/NOTES.md) */      /* clip: v = L <=> y = yL = 1/(1+lam), h = hL = sqrt(lam/(1+lam)); r <= rL */
static int LEVELS = 2, FLOOREXP = 24;
static double *z, *nz, *lmu, *prim;
#ifdef COUNT
static long long cnt_par, cnt_ch, cnt_ev, cnt_c3, cnt_c3ev, cnt_c3nw, cnt_c3jump, cnt_c3fail;
#define CNT(x) __atomic_fetch_add(&x, 1, __ATOMIC_RELAXED)
#else
#define CNT(x)
#endif

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }
static double LAMW = -1;   /* env LAMW=w: interval relaxation over [lam - w, lam]; LAMLO=x: fixed lower end */
static void setlam(double l) {
    lam = l; if (LAMW >= 0) lamlo = l - LAMW; L = log1p(lam); yL = 1/(1+lam); hL = sqrt(lam/(1+lam));
    /* y(r) = 2r/(sqrt(r^2+1)+r) = yL  <=>  r = yL/(2 sqrt(1-yL)) */
    rL = yL/(2*sqrt(1-yL));
}

/* ---------- child (level-2 node) ---------- */
#define MAXG 12
#define MAXD 12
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
    ch->Rplus = lam*pow(yL, dpos); ch->Rmin = lam*pow(yL, dpos+dzero);
    if (lamlo >= 0) { double ql = lamlo*pow(1+lamlo, -(double)(dpos+dzero)); if (ql < ch->Rmin) ch->Rmin = ql; }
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
        if (ch->Rmin < ch->Rplus && mu - W/(1+ch->Rplus) > 0) {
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
typedef struct { int n, dead; Child g[MAXD]; int m[MAXD]; double wmax, Vpk, Vmax, x; int hasx;
                 double nb[MAXD], u0[MAXD]; int ord[MAXD]; } Child3;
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
    c3->dead = 0; c3->wmax = W; c3->Vpk = V; c3->Vmax = D*L;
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
        W = c3->wmax; R = Rpk;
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
            V = 0.5*(a+b); W = fWp + nu*(V - fVp); du = 0; CNT(cnt_c3jump);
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
            c3->x = x; c3->hasx = 1;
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

/* one-level child: f_c(u) = z_c h(u) on [0,L] */
static inline int child1_solve(double a, double mu, double *fs, double *uo, double *duo) {
    if (a <= 0) { *fs = 0; *uo = 0; *duo = 0; return 0; }
    double r = mu/a, h, y, du;
    if (r <= rL) { h = hL; y = yL; du = 0; }
    else { double q = sqrt(r*r+1); h = 1/(q+r); y = 2*r*h; du = -h/(q*mu); }
    double u = -log(y); if (u > L) u = L;
    double f = a*h - mu*u;
    if (f > 0) { *fs = f; *uo = u; *duo = du; return 1; }
    *fs = 0; *uo = 0; *duo = 0; return 0;
}

/* U* = argmax_{U>=0} g(U)(U+c): U + c = 2(1 + lam e^-U) (Newton from the left converges monotonically) */
static inline double Ustar(double c) {
    if (c >= 2*(1+lam)) return 0;
    double U = 0;
    for (int it = 0; it < 60; it++) {
        double F = lam*exp(-U), ph = U + c - 2 - 2*F, d = 1 + 2*F;
        double Un = U - ph/d;
        if (fabs(Un - U) < 1e-15*(1+U)) { U = Un; break; }
        U = Un;
    }
    return U;
}
static inline double gfun(double U) { double F = lam*exp(-U); return sqrt(F/(1+F)); }

/* ---------- per-state dual minimisation ---------- */
typedef struct { int k; Child ch[MAXD]; int m[MAXD]; double a1[MAXD]; Child3 c3[MAXD]; } Par;

static void par_eval(Par *P, double x, double *Dout, double *Delta, double *dDelta, double *primal) {
    CNT(cnt_par); double mu = exp(x), C = 0, S = 0, dS = 0, Fsum = 0;
    for (int i = 0; i < P->k; i++) {
        double fs, u, du; int pr;
        if (LEVELS == 1) pr = child1_solve(P->a1[i], mu, &fs, &u, &du);
        else if (LEVELS == 3) pr = child3_solve(&P->c3[i], mu, &fs, &u, &du);
        else pr = child_solve(&P->ch[i], mu, &fs, &u, &du);
        if (pr) { C += P->m[i]*fs; S += P->m[i]*u; dS += P->m[i]*du; Fsum += P->m[i]*(fs + mu*u); }
    }
    double c = C/mu, U = Ustar(c), F = lam*exp(-U), g = sqrt(F/(1+F));
    *Dout = g*(mu*U + C);
    *Delta = U - S;
    double dUdc = (U > 0) ? -1/(1+2*F) : 0;
    *dDelta = dUdc*(-S - c) - mu*dS;
    if (primal) *primal = gfun(S)*Fsum;
}

static double state_phi(uint64_t s, double *lmus, double *primal, Par *P) {
    P->k = 0;
    for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) {
        uint32_t c = col[t]; int i = P->k++;
        P->m[i] = mul[t];
        if (LEVELS == 1) P->a1[i] = z[c]; else if (LEVELS == 3) child3_prep(&P->c3[i], c); else child_prep(&P->ch[i], c);
    }
    int alive = 0;
    for (int i = 0; i < P->k; i++) alive |= (LEVELS == 1) ? (P->a1[i] > 0) : (LEVELS == 3) ? !P->c3[i].dead : !P->ch[i].dead;
    if (!alive) { *primal = 0; return 0; }   /* Phi2_s = 0 exactly (every child function is 0) */
    double x = *lmus, D, Dl, dD, best = 1e300, xbest = x, pr;
    double xl = -1e300, xh = 1e300;  /* Delta(xl) < 0 < Delta(xh) */
    par_eval(P, x, &D, &Dl, &dD, 0);
    for (int it = 0; it < 200; it++) {
        if (D < best) { best = D; xbest = x; }
        if (Dl < 0) xl = x; else if (Dl > 0) xh = x; else break;
        double xn = (dD > 0) ? x - Dl/dD : x + (Dl < 0 ? 2 : -2);
        if (xl > -1e299 && xh < 1e299) { if (!(xn > xl && xn < xh)) xn = 0.5*(xl+xh); }
        else { if (xn > x + 2) xn = x + 2; if (xn < x - 2) xn = x - 2;
               if (xl > -1e299 && xn <= xl) xn = x + 2; if (xh < 1e299 && xn >= xh) xn = x - 2; }
        if (fabs(xn - x) < 1e-10 || (xh - xl) < 1e-10) break;
        x = xn; par_eval(P, x, &D, &Dl, &dD, 0);
    }
    par_eval(P, xbest, &D, &Dl, &dD, &pr);   /* primal at the best mu (recomputes D: identical) */
    *lmus = xbest; *primal = pr;
    return best;
}

static int ROOTDEG = 6;   /* degree of the root state (the unique state of maximal degree) */
static int is_cond(uint64_t s) { return deg[s] > 0 && deg[s] < ROOTDEG; }

/* staged software prefetch of the two-level indirection (rowp[c] -> col/mul[rowp[c]] -> z[grandchild]) */
static int PREFETCH = 1;
static inline void pf1(uint64_t s) { for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) __builtin_prefetch(&rowp[col[t]]); }
static inline void pf2(uint64_t s) { for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) { uint64_t b = rowp[col[t]]; __builtin_prefetch(&col[b]); __builtin_prefetch(&mul[b]); } }
static inline void pf3(uint64_t s) { for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) { uint32_t c = col[t];
    for (uint64_t t2 = rowp[c]; t2 < rowp[c+1]; t2++) __builtin_prefetch(&z[col[t2]]); } }
typedef struct { double r, rlow, t; uint64_t arg; } ItRes;
static ItRes evaluate(void) {      /* nz = Phi2(z) (dual), prim = primal values; r = max nz/z */
    double t0 = now(), rmax = 0, rlow = 0; uint64_t arg = 0;
    if (LEVELS == 3) { if (!bp) bp = malloc(32*nst); bp_pass(); }
    #pragma omp parallel
    {
        Par P; double lr = 0, ll = 0; uint64_t la = 0;
        #pragma omp for schedule(dynamic, 2048) nowait
        for (long long s = 0; s < (long long)nst; s++) {
            if (PREFETCH) { if (s + 24 < (long long)nst) pf1(s+24); if (s + 12 < (long long)nst) pf2(s+12); if (s + 4 < (long long)nst) pf3(s+4); }
            if (!is_cond(s)) { nz[s] = 0; prim[s] = 0; continue; }
            double pr; nz[s] = state_phi(s, &lmu[s], &pr, &P); prim[s] = pr;
            if (z[s] > 0) { double q = nz[s]/z[s]; if (q > lr) { lr = q; la = s; } if (pr/z[s] > ll) ll = pr/z[s]; }
            else if (nz[s] > 0) { lr = 1e300; la = s; }
        }
        #pragma omp critical
        { if (lr > rmax) { rmax = lr; arg = la; } if (ll > rlow) rlow = ll; }
    }
    ItRes res = { rmax, rlow, now() - t0, arg };
#ifdef COUNT
    printf("  counts per state: par_eval %.2f child_solve %.2f child_ev %.2f | c3 %.2f c3ev %.2f c3newton %.2f jump %.3f fail %.3f\n", cnt_par/(double)nst, cnt_ch/(double)nst, cnt_ev/(double)nst, cnt_c3/(double)nst, cnt_c3ev/(double)nst, cnt_c3nw/(double)nst, cnt_c3jump/(double)nst, cnt_c3fail/(double)nst); cnt_par = cnt_ch = cnt_ev = cnt_c3 = cnt_c3ev = cnt_c3nw = cnt_c3jump = cnt_c3fail = 0;
#endif
    return res;
}
static void update(double damp, double rmax) {
    double sc = 1.0/rmax, zm = 0;
    for (uint64_t s = 0; s < nst; s++) { z[s] = damp*nz[s]*sc + (1-damp)*z[s]; if (z[s] > zm) zm = z[s]; }
    double inv = 1/zm, fl = ldexp(1.0, -FLOOREXP), lsh = log(inv);
    for (uint64_t s = 0; s < nst; s++) {
        z[s] *= inv; lmu[s] += lsh;
        if (is_cond(s) && z[s] < fl) z[s] = fl;
        if (!is_cond(s)) z[s] = 0;
    }
}

static void load(const char *fn) {
    int fd = open(fn, O_RDONLY); if (fd < 0) { perror(fn); exit(1); }
    struct stat st; fstat(fd, &st);
    uint8_t *b = mmap(0, st.st_size, PROT_READ, MAP_SHARED, fd, 0); if (b == MAP_FAILED) { perror("mmap"); exit(1); }
    nst = ((uint64_t*)b)[0]; ntr = ((uint64_t*)b)[1];
    rowp = (const uint64_t*)(b + 16); col = (const uint32_t*)(b + 16 + 8*(nst+1)); mul = b + 16 + 8*(nst+1) + 4*ntr;
    if ((uint64_t)st.st_size != 16 + 8*(nst+1) + 5*ntr) { fprintf(stderr, "bad dump size\n"); exit(1); }
    deg = malloc(nst);
    for (uint64_t s = 0; s < nst; s++) { int d = 0; for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) d += mul[t];
        if (d > MAXD) { fprintf(stderr, "deg > %d\n", MAXD); exit(1); } deg[s] = d; }
    int dmax = 0; uint64_t nmax = 0;
    for (uint64_t s = 0; s < nst; s++) { if (deg[s] > dmax) { dmax = deg[s]; nmax = 0; } if (deg[s] == dmax) nmax++; }
    if (nmax != 1) { fprintf(stderr, "expected a unique root state of maximal degree (%d states of degree %d)\n", (int)nmax, dmax); exit(1); }
    ROOTDEG = dmax; fprintf(stderr, "root degree %d, non-root degree <= %d\n", dmax, dmax-1);
}
static void init_z(const char *zin) {
    z = malloc(8*nst); nz = malloc(8*nst); lmu = malloc(8*nst); prim = malloc(8*nst);
    int ok = 0;
    if (zin && strcmp(zin, "-")) { FILE *g = fopen(zin, "rb"); if (!g || fread(z,8,nst,g) != nst) { fprintf(stderr, "bad ZIN\n"); exit(1); } fclose(g); ok = 1; }
    if (!ok) for (uint64_t s = 0; s < nst; s++) z[s] = is_cond(s) ? 1.0 : 0.0;
    for (uint64_t s = 0; s < nst; s++) lmu[s] = log(0.05);
    char fn[4096]; const char *li = getenv("LMUIN");
    if (!li && ok) { snprintf(fn, sizeof fn, "%s.lmu", zin); li = fn; }
    if (li) { FILE *g = fopen(li, "rb"); if (g) { if (fread(lmu,8,nst,g) != nst) fprintf(stderr, "short lmu, ignored\n"); fclose(g); } }
    double zm = 0; for (uint64_t s = 0; s < nst; s++) { if (!is_cond(s)) z[s] = 0; if (z[s] > zm) zm = z[s]; }
    for (uint64_t s = 0; s < nst; s++) { z[s] /= zm; lmu[s] -= log(zm); }
    double fl = ldexp(1.0, -FLOOREXP); for (uint64_t s = 0; s < nst; s++) if (is_cond(s) && z[s] < fl) z[s] = fl;
}
static void save(const char *fn) {
    FILE *g = fopen(fn, "wb"); fwrite(z,8,nst,g); fclose(g);
    char f2[4096]; snprintf(f2, sizeof f2, "%s.lmu", fn); g = fopen(f2, "wb"); fwrite(lmu,8,nst,g); fclose(g);
}

/* Evaluate z, then update; up to iters evaluations.  On return z is the LAST EVALUATED vector (its CW value
 * is the returned r): the final update is not applied.  Stops early per STOPBELOW / STOPCONV. */
static double run(int iters, double stopbelow, double stopconv, int verbose) {
    double damp = getenv("DAMP") ? atof(getenv("DAMP")) : 0.8, hist[4096]; int nh = 0;
    double r = 0; const char *po = getenv("PHIOUT");
    for (int it = 0; it < iters; it++) {
        ItRes R = evaluate();
        r = R.r; if (nh < 4096) hist[nh++] = r;
        if (verbose) { printf("it %d CW-upper %.9f  (lower %.9f)  per-level %.9f  argmax %llu deg %d  %.1f s\n", it, r, R.rlow, pow(r, 1.0/LEVELS), (unsigned long long)R.arg, deg[R.arg], R.t); fflush(stdout); }
        int stop = (it == iters-1) || (r <= stopbelow)
                || (stopconv > 0 && nh > 10 && fabs(hist[nh-11] - r) < stopconv)
                || (stopconv > 0 && nh > 30 && r > 1 && hist[nh-11] - r < 0.02*(r - 1));   /* converging above 1 */
        if (stop) { if (po) { FILE *g = fopen(po, "wb"); fwrite(nz,8,nst,g); fwrite(prim,8,nst,g); fclose(g); } break; }
        update(damp, r);
    }
    return r;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: two_eig DUMP LAM ITERS [ZIN|-] [ZOUT]  |  two_eig DUMP bisect LO HI TOL ITERS [ZIN|-] [ZOUTPREFIX]\n"); return 1; }
    if (getenv("LEVELS")) LEVELS = atoi(getenv("LEVELS"));
    if (getenv("LAMW")) LAMW = atof(getenv("LAMW"));
    if (getenv("LAMLO")) lamlo = atof(getenv("LAMLO"));
    if ((LAMW >= 0 || lamlo >= 0) && LEVELS != 2) { fprintf(stderr, "LAMW/LAMLO only with LEVELS=2\n"); exit(1); }
    if (getenv("FLOOR")) FLOOREXP = atoi(getenv("FLOOR"));
    if (getenv("PREFETCH")) PREFETCH = atoi(getenv("PREFETCH"));
    double t0 = now();
    load(argv[1]);
    printf("dump %s: %llu states, %llu transitions, LEVELS %d, threads %d, load %.1f s\n", argv[1], (unsigned long long)nst, (unsigned long long)ntr, LEVELS, omp_get_max_threads(), now()-t0);
    double stopbelow = getenv("STOPBELOW") ? atof(getenv("STOPBELOW")) : -1, stopconv = getenv("STOPCONV") ? atof(getenv("STOPCONV")) : 0;
    if (!strcmp(argv[2], "bisect")) {
        double lo = atof(argv[3]), hi = atof(argv[4]), tol = atof(argv[5]); int iters = atoi(argv[6]);
        init_z(argc > 7 ? argv[7] : 0);
        double *zsave = malloc(8*nst), *lsave = malloc(8*nst); memcpy(zsave, z, 8*nst); memcpy(lsave, lmu, 8*nst);
        while (hi - lo > tol) {
            double lm = 0.5*(lo+hi), rb; setlam(lm);
            memcpy(z, zsave, 8*nst); memcpy(lmu, lsave, 8*nst);
            double r = run(iters, stopbelow > 0 ? stopbelow : 1.0, stopconv > 0 ? stopconv : 2e-7, 1); rb = r;
            printf("BISECT lam %.6f CW %.9f -> %s  (%.0f s total)\n", lm, r, r < 1 ? "below" : "above", now()-t0); fflush(stdout);
            if (rb < 1) { lo = lm; memcpy(zsave, z, 8*nst); memcpy(lsave, lmu, 8*nst);
                if (argc > 8) { char fn[4096]; snprintf(fn, sizeof fn, "%s_%.6f.bin", argv[8], lm); save(fn); } }
            else hi = lm;
        }
        printf("RESULT LEVELS %d: lam* in [%.6f, %.6f]\n", LEVELS, lo, hi);
        return 0;
    }
    setlam(atof(argv[2])); int iters = atoi(argv[3]);
    init_z(argc > 4 ? argv[4] : 0);
    double r = run(iters, stopbelow, stopconv, 1);
    printf("FINAL lam %.6f LEVELS %d CW-upper %.9f of the saved z (per level %.9f) total %.1f s\n", lam, LEVELS, r, pow(r, 1.0/LEVELS), now()-t0);
    if (argc > 5) save(argv[5]);
    return 0;
}
