/* w3check.c -- independent exact checker for the THREE-level criterion
 * (Theorem W3 / Lemma D3, notes/sup-potential-z3.md §7).  Written from the note only
 * (independent checker, 2026-12-13).  Interval primitives (up/dn ulp stepping, series exp/log,
 * H_ub, Gam_ub) are taken from the earlier independent checker src/indep_w2/w2check.c.
 * Nothing under src/z3push/ was read.
 *
 * Build: gcc -O2 -fno-fast-math -ffp-contract=off -pthread -o w3check w3check.c -lm
 *
 * ------------------------------------------------------------------------------------------
 * MATHEMATICS (see REPORT.md for the proofs).  L = log(1+lam), t(u) = 1-e^-u, h(v) = sqrt(t(v)),
 * V(u) = log(lam/(e^u-1)) (V(0) = +inf, V(L) = 0), g(U) = sqrt(G(lam e^-U)), G(F) = F/(1+F).
 *   W_c(V)  = sup{ sum_{e''} z h(v) : v in [0,L]^E(c), sum v <= V }          (leaf level)
 *   kap_c(u) = t(u) W_c(V(u)),  W3_c(V) = sup{ sum_{e'} kap(v) : sum v <= V }, f3_c(u) = t W3_c(V(u))
 *   Phi3_s  = sup{ g(sum u_e) sum_e f3_{c(e)}(u_e) : u in [0,L]^E(s) }.
 * Lemma D3: Phi3_s <= mu Gam(C/mu), C = sum_e f3*_{c(e)}(mu); f3*_c(mu) <= max(0, sup_{(0,L]}
 *   t(A3 + nu V) - mu u) with A3 >= sum_{e'} kap*_{c(e')}(nu); kap*_c(nu) <= max(0, sup_{(0,L]}
 *   t(A + p V) - nu u) with A >= sum_{e''} z H(p/z).  (mu > 0, nu >= 0, p >= 0 arbitrary.)
 * TANGENT BOUND (Lemma C, re-proved in REPORT.md): for doubles A, p >= 0, nu >= 0, the function
 *   psi(u) = t(u)(A + p V(u)) - nu u is concave on (0, L], psi(0+) = 0, psi'(u) = e^-u (A+pV) - p - nu.
 *   For any double V1 >= 0, with u1 = log(1 + lam e^-V1) in (0, L]:
 *     sup_{(0,L]} psi <= psi(u1) + sup_{u in (0,L]} psi'(u1)(u - u1),
 *   evaluated in interval arithmetic.  If p = 0 and A <= nu then psi' <= A - nu <= 0 and sup = 0.
 * Multipliers mu, nu, p come from a float nested water-filling solver (not rigorous; any choice
 * is valid).  The float solver also gives the float dual  min_mu mu Gam(C(mu)/mu)  and a float
 * primal (an explicitly constructed configuration), printed for comparison.
 *
 * RIGOUR / ROUNDING: closed double intervals; every +,-,*,/,sqrt in round-to-nearest, then
 * widened by one ulp outward by bit manipulation (no fesetround); exp/log by Taylor/atanh series
 * in interval arithmetic with explicit truncation bounds; lam = P/Q enclosed; -ffp-contract=off.
 * Final test: bound <= dn(theta * z_s), theta = 1 - 2^-20 exact.
 * ------------------------------------------------------------------------------------------
 * Modes:
 *   w3check check DUMP Z P Q [LMU|-] [-t THREADS] [-v]   rigorous verdict over all condition states
 *   w3check eval  DUMP Z P Q [LMU|-] LIST OUT            per-state: s deg z bound dual primal mu
 *   w3check testT P Q        stdin "A p nu" (hex doubles) -> tangent_ub (hex)   [unit test]
 *   w3check testHG P Q       stdin "H r" | "G c" -> H_ub / Gam_ub (hex)          [unit test]
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>
#include <pthread.h>

/* ============================ interval arithmetic ============================ */
typedef struct { double lo, hi; } I;

static inline double up(double q) {
    if (q == 0.0) return 4.9406564584124654e-324;
    uint64_t b; memcpy(&b, &q, 8);
    if (q > 0) b++; else b--;
    memcpy(&q, &b, 8); return q;
}
static inline double dn(double q) {
    if (q == 0.0) return -4.9406564584124654e-324;
    uint64_t b; memcpy(&b, &q, 8);
    if (q > 0) b--; else b++;
    memcpy(&q, &b, 8); return q;
}
static inline I ip(double x) { I r = {x, x}; return r; }
static inline I iadd(I a, I b) { I r = {dn(a.lo + b.lo), up(a.hi + b.hi)}; return r; }
static inline I isub(I a, I b) { I r = {dn(a.lo - b.hi), up(a.hi - b.lo)}; return r; }
static inline I ineg(I a) { I r = {-a.hi, -a.lo}; return r; }
static inline I imul(I a, I b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    double mn = fmin(fmin(p1, p2), fmin(p3, p4)), mx = fmax(fmax(p1, p2), fmax(p3, p4));
    I r = {dn(mn), up(mx)}; return r;
}
static inline I idiv(I a, I b) {
    if (!(b.lo > 0)) { fprintf(stderr, "idiv: nonpositive denominator\n"); exit(9); }
    double p1 = a.lo / b.lo, p2 = a.lo / b.hi, p3 = a.hi / b.lo, p4 = a.hi / b.hi;
    double mn = fmin(fmin(p1, p2), fmin(p3, p4)), mx = fmax(fmax(p1, p2), fmax(p3, p4));
    I r = {dn(mn), up(mx)}; return r;
}
static inline I isqrt(I a) {
    if (a.hi < 0) { fprintf(stderr, "isqrt of negative\n"); exit(9); }
    double lo = a.lo <= 0 ? 0.0 : dn(sqrt(a.lo));
    if (lo < 0) lo = 0;
    I r = {lo, up(sqrt(a.hi))}; return r;
}

/* 0x1.62e42fefa39efp-1 < ln 2 < 0x1.62e42fefa39f0p-1 */
static const I LN2 = {0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1};

/* exp(x), |x| <= 700: x = k ln2 + r, |r| <= 0.36, Taylor to n = 20, tail < 1e-28 (relative
   to e^r <= 1.44: 0.36^21/21! * 1.44 < 1.3e-29), times 2^k exactly. */
static I iexp1(double x) {
    if (!(fabs(x) <= 700)) { fprintf(stderr, "iexp1 range %g\n", x); exit(9); }
    double kf = nearbyint(x * 1.4426950408889634);
    I r = isub(ip(x), imul(ip(kf), LN2));
    if (!(r.lo >= -0.36 && r.hi <= 0.36)) { fprintf(stderr, "iexp1 reduction\n"); exit(9); }
    I P = ip(1.0);
    for (int n = 20; n >= 1; n--) P = iadd(ip(1.0), imul(idiv(r, ip((double)n)), P));
    P.lo = dn(P.lo - 1e-28); P.hi = up(P.hi + 1e-28);
    if (P.lo < 0) P.lo = 0;
    int k = (int)kf;
    I R = {ldexp(P.lo, k), ldexp(P.hi, k)};
    return R;
}
/* log(x), x > 0 normal: x = m 2^e, m in [sqrt(1/2), sqrt 2), s = (m-1)/(m+1), |s| <= 0.1716,
   log m = 2 s sum_{j<=14} s^{2j}/(2j+1) + tail, tail <= w^15/(31(1-w)) < 1.1e-25 (w = s^2). */
static I ilog1(double x) {
    if (!(x > 0) || !isfinite(x) || x < 1e-300) { fprintf(stderr, "ilog1 arg %g\n", x); exit(9); }
    int e; double m = frexp(x, &e);
    if (m < 0.70710678118654752) { m *= 2.0; e -= 1; }
    double num = m - 1.0;
    I s = idiv(ip(num), iadd(ip(m), ip(1.0)));
    I w = imul(s, s); if (w.lo < 0) w.lo = 0;
    I Q = idiv(ip(1.0), ip(29.0));
    for (int j = 13; j >= 0; j--) Q = iadd(idiv(ip(1.0), ip(2.0 * j + 1)), imul(w, Q));
    Q.hi = up(Q.hi + 1.1e-25);
    I l = imul(ip(2.0), imul(s, Q));
    return iadd(l, imul(ip((double)e), LN2));
}
static I ilog(I x) { I a = ilog1(x.lo), b = ilog1(x.hi); I r = {a.lo, b.hi}; return r; }

/* ============================ data ============================ */
static uint64_t nst, ntr;
static const uint64_t *rowp;
static const uint32_t *col;
static const uint8_t *mul;
static int *dg;
static const double *Z;

static void *map_file(const char *fn, size_t *len) {
    int fd = open(fn, O_RDONLY);
    if (fd < 0) { perror(fn); exit(1); }
    struct stat st; fstat(fd, &st); *len = st.st_size;
    void *p = mmap(NULL, *len, PROT_READ, MAP_PRIVATE, fd, 0);
    if (p == MAP_FAILED) { perror("mmap"); exit(1); }
    close(fd); return p;
}
static void load_dump(const char *fn) {
    size_t len; const uint8_t *p = map_file(fn, &len);
    memcpy(&nst, p, 8); memcpy(&ntr, p + 8, 8);
    size_t need = 16 + 8 * (nst + 1) + 4 * ntr + ntr;
    if (len != need) { fprintf(stderr, "dump size %zu != %zu\n", len, need); exit(1); }
    rowp = (const uint64_t *)(p + 16);
    col = (const uint32_t *)(p + 16 + 8 * (nst + 1));
    mul = p + 16 + 8 * (nst + 1) + 4 * ntr;
    dg = malloc(sizeof(int) * nst);
    if (rowp[0] != 0 || rowp[nst] != ntr) { fprintf(stderr, "rowp ends wrong\n"); exit(2); }
    long hist[8] = {0}, roots = 0;
    for (uint64_t s = 0; s < nst; s++) {
        if (rowp[s + 1] < rowp[s]) { fprintf(stderr, "rowp not monotone\n"); exit(2); }
        int d = 0;
        for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) {
            if (col[e] >= nst || mul[e] == 0) { fprintf(stderr, "bad edge at state %lu\n", (unsigned long)s); exit(2); }
            d += mul[e];
            if (d > 6) { fprintf(stderr, "degree > 6 at %lu\n", (unsigned long)s); exit(2); }
        }
        dg[s] = d; hist[d]++; if (d == 6) roots++;
    }
    long bad = 0;
    for (uint64_t e = 0; e < ntr; e++) if (dg[col[e]] == 6) bad++;
    printf("dump %s: states %lu transitions %lu roots %ld edges-into-roots %ld  deg hist:", fn,
           (unsigned long)nst, (unsigned long)ntr, roots, bad);
    for (int d = 0; d <= 6; d++) printf(" %d:%ld", d, hist[d]);
    printf("\n");
    if (bad || roots != 1) { printf("STRUCTURE FAIL (need exactly one degree-6 root, no edge into it)\n"); exit(2); }
}

/* ============================ float solver (not rigorous) ============================ */
static double lamf, Lf, yLf, sqGf, hpLf;
static double *Wmax1, *pL1, *u01, *k01, *p01, *W3max, *V3max, *sp1, *up1;
static double TOLM = 1e-11;   /* relative tolerance of the float multipliers (loss is quadratic) */   /* per-state precomputation */

static inline double tf_of_u(double u) { return -expm1(-u); }

/* water-filling of the leaf level of state c at multiplier p > 0:
   V = sum m v_k, W = sum m z_k h(v_k), dV = dV/dp, with h'(v_k) = p/z_k clipped to v <= L. */
static long CNT_wf, CNT_l1, CNT_l2, CNT_D;
static inline void wfill(uint64_t c, double p, double *V, double *W, double *dV) {
    CNT_wf++;
    double sV = 0, sW = 0, sd = 0;
    for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++) {
        double zz = Z[col[e]]; if (!(zz > 0)) continue;
        double m = mul[e], r = p / zz;
        double den = sqrt(r * r + 1) + r, om = 1 / (den * den), y = 1 - om;   /* y = e^-v */
        if (y <= yLf) { sV += m * Lf; sW += m * zz * sqGf; }
        else {
            double so = sqrt(om);
            sV += m * (-log1p(-om)); sW += m * zz * so;
            sd += m * (-4 * om * so / (y * (2 - y))) / zz;
        }
    }
    *V = sV; *W = sW; *dV = sd;
}

typedef struct { double u, kap, kst, p, dudnu; } L1r;

/* level 1: maximise kap_c(u) - nu u, kap_c(u) = t(u) W_c(V(u)).  Returns u, kap(u), kap*, the
   leaf multiplier p = W_c'(V(u)) (a valid tangent slope) and du/dnu. pg: warm start (or <= 0). */
static void l1_solve(uint64_t c, double nu, double pg, L1r *r) {
    CNT_l1++;
    double Wm = Wmax1[c];
    r->dudnu = 0;
    if (!(Wm > 0) || nu >= Wm) { r->u = 0; r->kap = 0; r->kst = 0; r->p = 0; return; }
    double V, W, dV, pL = pL1[c];
    double sp = sp1[c], up_ = up1[c];
    if (nu >= sp * Wm) {                                  /* V(u) >= Vpos: W = Wmax, p = 0 */
        r->u = log(Wm / nu); r->kap = Wm - nu; r->kst = r->kap - nu * r->u; r->p = 0; r->dudnu = -1 / nu; return;
    }
    if (nu >= sp * Wm - pL) {                             /* kink at Vpos */
        r->u = up_; r->kap = (1 - sp) * Wm; r->kst = r->kap - nu * up_; r->p = sp * Wm - nu; return;
    }
    /* Newton for q(p) = W s - p = nu (q decreasing, dq/dp <= -1), bracketed */
    double lo = pL, hi = Wm + nu + 1e-300, p = (pg > lo && pg < hi) ? pg : sqrt(lo * hi);
    double x = 0, s = 0, dq = -1;
    for (int it = 0; it < 200; it++) {
        wfill(c, p, &V, &W, &dV);
        x = lamf * exp(-V); s = 1 / (1 + x);
        double q = W * s - p;
        dq = dV * s * (p + W * x * s) - 1;
        if (q > nu) lo = p; else hi = p;
        double pn = p - (q - nu) / dq;
        if (!(pn > lo && pn < hi)) pn = sqrt(lo * hi);
        if (fabs(pn - p) <= TOLM * p || hi - lo <= 1e-15 * hi) break;   /* keep the evaluated p */
        p = pn;
    }
    r->p = p; r->u = log1p(x); r->kap = x * s * W; r->kst = r->kap - nu * r->u;
    r->dudnu = (-x * s * dV) / dq;                       /* du/dp / dq/dp */
}

#define MAXT 6
typedef struct { double u, f3, fst, nu, dudmu; int ng; uint64_t gc[MAXT]; double gm[MAXT], gp[MAXT]; } L2r;

/* W3 at multiplier nu: V3 = sum m u_{c'}(nu), W3 = sum m kap, dV3 = dV3/dnu */
static void w3fill(uint64_t c, double nu, double *pw, double *V3, double *W3, double *dV3) {
    double sV = 0, sW = 0, sd = 0; int i = 0;
    for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++, i++) {
        L1r r; l1_solve(col[e], nu, pw[i], &r); pw[i] = r.p;
        sV += mul[e] * r.u; sW += mul[e] * r.kap; sd += mul[e] * r.dudnu;
    }
    *V3 = sV; *W3 = sW; *dV3 = sd;
}

/* level 2: maximise f3_c(u) - mu u.  Stores the multiplier nu = W3_c'(V(u)) and the grandchildren's
   leaf multipliers p at that nu.  nug: warm start. */
static void l2_solve(uint64_t c, double mu, double nug, L2r *r) {
    CNT_l2++;
    double Wm = W3max[c];
    int i = 0;
    for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++, i++) { r->gc[i] = col[e]; r->gm[i] = mul[e]; r->gp[i] = p01[col[e]]; }
    r->ng = i; r->dudmu = 0; r->nu = 0;
    if (!(Wm > 0) || mu >= Wm) { r->u = 0; r->f3 = 0; r->fst = 0; return; }
    double xs = lamf * exp(-V3max[c]), ss = 1 / (1 + xs);
    if (mu >= ss * Wm) { r->u = log(Wm / mu); r->f3 = Wm - mu; r->fst = r->f3 - mu * r->u; r->dudmu = -1 / mu; return; }
    double hi = 0; for (int j = 0; j < r->ng; j++) if (Wmax1[r->gc[j]] > hi) hi = Wmax1[r->gc[j]];
    hi *= 1.0000001; hi += 1e-300;
    double lo = 0, nu = (nug > 0 && nug < hi) ? nug : 0.3 * mu;
    double V3, W3, dV3, x = 0, s = 0, dQ = -1;
    for (int it = 0; it < 200; it++) {
        w3fill(c, nu, r->gp, &V3, &W3, &dV3);
        x = lamf * exp(-V3); s = 1 / (1 + x);
        double Q = W3 * s - nu;
        dQ = dV3 * s * (nu + W3 * x * s) - 1;
        if (Q > mu) lo = nu; else hi = nu;
        double nn = nu - (Q - mu) / dQ;
        if (!(nn > lo && nn < hi)) nn = lo > 0 ? sqrt(lo * hi) : 0.5 * (lo + hi);
        if (fabs(nn - nu) <= TOLM * nu || hi - lo <= 1e-15 * hi) break;   /* keep the evaluated nu */
        nu = nn;
    }
    r->nu = nu; r->u = log1p(x); r->f3 = x * s * W3; r->fst = r->f3 - mu * r->u;
    r->dudmu = (-x * s * dV3) / dQ;
}

/* Gam(c) = sup_{U>=0} g(U)(U+c) in float, with maximiser */
static double Gamf(double c, double *Ustar) {
    double S0 = c - 2 - 2 * lamf;
    double U = 0;
    if (S0 < 0) {
        double lo = 0, hi = 2 + 2 * lamf - c + 1;
        U = fmax(0, 2 - c);
        for (int it = 0; it < 200; it++) {
            double ex = exp(-U), S = U + c - 2 - 2 * lamf * ex, dS = 1 + 2 * lamf * ex;
            if (S > 0) hi = U; else lo = U;
            double Un = U - S / dS;
            if (!(Un > lo && Un < hi)) Un = 0.5 * (lo + hi);
            if (fabs(Un - U) < 1e-15 * (1 + fabs(U))) { U = Un; break; }
            U = Un;
        }
    }
    *Ustar = U;
    double F = lamf * exp(-U);
    return sqrt(F / (1 + F)) * (U + c);
}

typedef struct { int nc; uint64_t c[MAXT]; double m[MAXT]; L2r ch[MAXT]; double nug[MAXT]; } Par;

/* evaluate the parent dual at mu: D = mu Gam(C/mu), h = U* - sum u (D' has the sign of h) */
static double Deval(Par *P, double mu, double *h, double *dh, double *prim) {
    CNT_D++;
    double C = 0, Su = 0, Sd = 0, Sf = 0;
    for (int i = 0; i < P->nc; i++) {
        l2_solve(P->c[i], mu, P->nug[i], &P->ch[i]);
        if (P->ch[i].nu > 0) P->nug[i] = P->ch[i].nu;
        C += P->m[i] * P->ch[i].fst; Su += P->m[i] * P->ch[i].u; Sd += P->m[i] * P->ch[i].dudmu;
        Sf += P->m[i] * P->ch[i].f3;
    }
    double Us, G = Gamf(C / mu, &Us);
    *h = Us - Su;
    double dUdc = Us > 0 ? 1 / (1 + 2 * lamf * exp(-Us)) : 0;
    *dh = dUdc * (Su * mu + C) / (mu * mu) - Sd;    /* >= 0 */
    double F = lamf * exp(-Su);
    *prim = sqrt(F / (1 + F)) * Sf;                  /* value of an explicit configuration */
    return mu * G;
}

/* minimise D(mu) over mu > 0 (convex; root of the nondecreasing h in log mu): safeguarded
   Newton from x0, bracket by expansion when Newton is unavailable. Returns best D, mu, primal. */
static double opt_mu(Par *P, double x0, double step, double *mu_out, double *prim_out) {
    double h, dh, pr, x = x0;
    double D = Deval(P, exp(x), &h, &dh, &pr);
    double best = D, bx = x, bp = pr;
    double xlo = -INFINITY, xhi = INFINITY;
    for (int it = 0; it < 200; it++) {
        if (h < 0) xlo = x; else xhi = x;
        double g = dh * exp(x);                     /* dh/dlog mu >= 0 */
        double xn = (g > 0 && isfinite(g)) ? x - h / g : NAN;
        if (!(xn > xlo && xn < xhi) || fabs(xn - x) > 4 * step + 1) {
            if (isfinite(xlo) && isfinite(xhi)) xn = 0.5 * (xlo + xhi);
            else { xn = h < 0 ? x + step : x - step; step *= 2; }
        }
        if (xn > 60) xn = 60;
        if (xn < -300) xn = -300;
        double dx = fabs(xn - x);
        if (dx <= TOLM || xhi - xlo <= TOLM) break;
        x = xn;
        D = Deval(P, exp(x), &h, &dh, &pr);
        if (D < best) { best = D; bx = x; } if (pr > bp) bp = pr;
    }
    *mu_out = exp(bx); *prim_out = bp;
    return best;
}

/* ============================ rigorous part ============================ */
static I LAM, LL, SQG;

static void setup_lambda(long p, long q) {
    lamf = (double)p / q;
    if (!(lamf > 0 && lamf <= 1.0)) { fprintf(stderr, "need 0 < lam <= 1\n"); exit(1); }
    if (p <= 0 || q <= 0 || p > (1L << 52) || q > (1L << 52)) { fprintf(stderr, "P, Q must be positive integers < 2^52\n"); exit(1); }
    LAM = idiv(ip((double)p), ip((double)q));
    I onepl = iadd(ip(1.0), LAM);
    LL = ilog(onepl);
    SQG = isqrt(idiv(LAM, onepl));
    Lf = log1p(lamf); sqGf = sqrt(lamf / (1 + lamf)); yLf = 1 / (1 + lamf);
    hpLf = yLf / (2 * sqrt(1 - yLf));
}

/* upper bound of H(r') for every real r' >= r >= 0, H(r) = max_{v in [0,L]} h(v) - r v */
static double H_ub(double r) {
    if (r <= 0) return SQG.hi;                      /* H(0) = h(L) = sqrt(G(lam)) */
    if (r >= 1e4) return up(0.25 / r);              /* h(v) <= sqrt(v) */
    double y0 = 2 * r / (sqrt(r * r + 1) + r);
    if (y0 < yLf) y0 = yLf;
    if (y0 >= 1.0) y0 = 1.0 - 0x1p-53;
    if (!(y0 >= 0.5)) { fprintf(stderr, "H_ub: y0 < 1/2\n"); exit(9); }
    double om; I sq, hp, del;
    for (int it = 0; ; it++) {
        om = 1.0 - y0;                              /* exact (Sterbenz) */
        sq = isqrt(ip(om));                         /* h(v0), v0 = -log y0 */
        hp = idiv(ip(y0), imul(ip(2.0), sq));       /* h'(v0) */
        del = isub(hp, ip(r));
        if (del.hi <= 0 || y0 <= yLf || it >= 200) break;
        y0 = fmin(dn(y0), y0 - (1.0 - y0) * fmin(1e-3, 0.5 * del.hi / (hp.lo + 1e-300)));
        if (y0 < yLf) y0 = yLf;
    }
    I v0 = ineg(ilog1(y0));
    I t1 = imul(del, ineg(v0));
    I t2 = imul(del, isub(LL, v0));
    double mx = fmax(t1.hi, t2.hi);
    I rv = imul(ip(r), v0);
    return up(up(sq.hi - rv.lo) + mx);              /* h concave: tangent at v0, max at an end */
}

/* upper bound of Gam(c') for every 0 <= c' <= c */
static double Gam_ub(double c) {
    if (!isfinite(c)) return INFINITY;              /* fail safe */
    if (c < 0) c = 0;
    I S0 = isub(isub(ip(c), ip(2.0)), imul(ip(2.0), LAM));
    if (S0.lo >= 0) {                               /* maximiser U = 0 */
        I g = isqrt(idiv(LAM, iadd(ip(1.0), LAM)));
        return imul(g, ip(c)).hi;
    }
    double Us; Gamf(c, &Us);
    double eps = 1e-12 * (1 + fabs(Us));
    for (int tries = 0; tries < 40; tries++, eps *= 4) {
        double a = Us - eps, b = Us + eps;
        if (a < 0) a = 0;
        I Sb = isub(isub(iadd(ip(b), ip(c)), ip(2.0)), imul(imul(ip(2.0), LAM), iexp1(-b)));
        int okb = Sb.lo > 0, oka;
        if (a == 0) oka = 1;
        else { I Sa = isub(isub(iadd(ip(a), ip(c)), ip(2.0)), imul(imul(ip(2.0), LAM), iexp1(-a))); oka = Sa.hi < 0; }
        if (oka && okb) {                           /* U* in [a,b]: Gam <= g(a)(b+c) */
            I R = imul(LAM, iexp1(-a));
            I g = isqrt(idiv(R, iadd(ip(1.0), R)));
            return imul(g, ip(iadd(ip(b), ip(c)).hi)).hi;
        }
    }
    fprintf(stderr, "Gam_ub: bracket failed c=%g\n", c); exit(9);
}

/* upper bound of max(0, sup_{u in (0,L]} t(u)(A + p V(u)) - nu u) for doubles A, p, nu >= 0 */
static double tangent_ub(double A, double p, double nu) {
    if (!(isfinite(A) && isfinite(p) && isfinite(nu))) return INFINITY;    /* fail safe */
    if (A < 0 || p < 0 || nu < 0) { fprintf(stderr, "tangent_ub: negative argument\n"); exit(9); }
    if (p == 0 && A <= nu) return 0.0;              /* psi' = e^-u A - nu <= 0, psi(0+) = 0 */
    /* float maximiser in V: F(V) = (A + pV)/(1 + lam e^-V) - p - nu, increasing in V */
    double V1;
    double F0 = A / (1 + lamf) - p - nu;
    if (F0 >= 0) V1 = 0;
    else {
        double lo = 0, hi = 1;
        for (;;) { double F = (A + p * hi) / (1 + lamf * exp(-hi)) - p - nu; if (F > 0 || hi >= 690) break; lo = hi; hi *= 2; }
        if (hi > 690) hi = 690;
        double V = 0.5 * (lo + hi);
        for (int it = 0; it < 200; it++) {
            double x = lamf * exp(-V), s = 1 / (1 + x);
            double F = (A + p * V) * s - p - nu;
            double dF = p * s + (A + p * V) * x * s * s;
            if (F > 0) hi = V; else lo = V;
            double Vn = V - F / dF;
            if (!(Vn > lo && Vn < hi)) Vn = 0.5 * (lo + hi);
            if (fabs(Vn - V) <= 1e-15 * (1 + V)) { V = Vn; break; }
            V = Vn;
        }
        V1 = V;
    }
    if (V1 < 0) V1 = 0;
    if (V1 > 690) V1 = 690;
    I R1 = imul(LAM, iexp1(-V1));                   /* R = lam e^-V1, u1 = log(1+R) */
    I opR = iadd(ip(1.0), R1);
    I t1 = idiv(R1, opR);
    I s1 = idiv(ip(1.0), opR);
    I u1 = ilog(opR);
    if (u1.lo < 0) u1.lo = 0;
    I lin = iadd(ip(A), imul(ip(p), ip(V1)));
    I psi = isub(imul(t1, lin), imul(ip(nu), u1));
    I d1 = isub(isub(imul(s1, lin), ip(p)), ip(nu));
    I du = {dn(-u1.hi), up(LL.hi - u1.lo)};         /* u - u1 for u in (0, L] */
    double b = up(psi.hi + imul(d1, du).hi);
    if (!(b == b)) return INFINITY;                 /* NaN: fail safe */
    return b > 0 ? b : 0.0;
}

/* rigorous kap*_{c}(nu) upper bound using leaf multiplier p */
static double kst_ub(uint64_t c, double nu, double p) {
    double A = 0; int npos = 0;
    for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++) {
        double zz = Z[col[e]]; if (!(zz > 0)) continue;     /* z = 0 leaves contribute 0 */
        npos++;
        double r = p > 0 ? dn(p / zz) : 0.0; if (r < 0) r = 0;
        A = up(A + imul(ip((double)mul[e]), imul(ip(zz), ip(H_ub(r)))).hi);
    }
    if (npos == 0) return 0.0;                       /* no positive leaf: W_c == 0, kap == 0 */
    return tangent_ub(A, p, nu);
}
/* rigorous f3*_c(mu) upper bound, using nu and the grandchildren multipliers stored in r */
static double f3st_ub(const L2r *r, double mu) {
    double A3 = 0;
    for (int j = 0; j < r->ng; j++) {
        double k = kst_ub(r->gc[j], r->nu, r->gp[j]);
        A3 = up(A3 + imul(ip(r->gm[j]), ip(k)).hi);
    }
    return tangent_ub(A3, r->nu, mu);               /* (A3 = 0 and nu = 0 gives 0 inside) */
}

static int has_leaf3(uint64_t s) {   /* is some positive z reachable at depth 3? */
    for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) if (W3max[col[e]] > 0) return 1;
    return 0;
}

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

/* per-state result */
typedef struct { double B, D, prim, mu; } Res;

static void eval_state(uint64_t s, const double *lmu, Res *o) {
    o->B = o->D = o->prim = o->mu = 0;
    if (!has_leaf3(s)) return;                        /* Phi3_s = 0 exactly */
    Par P; P.nc = 0;
    double zm = 0;
    for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) {
        P.c[P.nc] = col[e]; P.m[P.nc] = mul[e]; P.nug[P.nc] = 0; P.nc++;
        if (W3max[col[e]] > zm) zm = W3max[col[e]];
    }
    double x0, step;
    if (lmu && isfinite(lmu[s])) { x0 = lmu[s]; step = 0.02; } else { x0 = log(0.5 * zm); step = 0.5; }
    double mu, prim;
    double D = opt_mu(&P, x0, step, &mu, &prim);
    double h, dh, pr;
    if (!(mu > 0 && isfinite(mu))) { o->B = INFINITY; o->D = D; o->prim = prim; o->mu = mu; return; }   /* fail safe */
    Deval(&P, mu, &h, &dh, &pr);                      /* children solved at the chosen mu */
    double C = 0;
    for (int i = 0; i < P.nc; i++) {
        double f = f3st_ub(&P.ch[i], mu);
        C = up(C + imul(ip(P.m[i]), ip(f)).hi);
    }
    double c = idiv(ip(C), ip(mu)).hi;
    o->B = imul(ip(mu), ip(Gam_ub(c))).hi;
    o->D = D; o->prim = prim; o->mu = mu;
}

static void precompute(void) {
    sp1 = malloc(8 * nst); up1 = malloc(8 * nst);
    Wmax1 = malloc(8 * nst); pL1 = malloc(8 * nst); u01 = malloc(8 * nst); k01 = malloc(8 * nst);
    p01 = malloc(8 * nst); W3max = malloc(8 * nst); V3max = malloc(8 * nst);
    for (uint64_t c = 0; c < nst; c++) {
        double w = 0, pl = INFINITY;
        for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++) {
            double zz = Z[col[e]]; if (!(zz > 0)) continue;
            w += mul[e] * zz * sqGf; if (zz * hpLf < pl) pl = zz * hpLf;
        }
        Wmax1[c] = w; pL1[c] = w > 0 ? pl : 0;
        sp1[c] = 1; up1[c] = 0;
        if (w > 0) { double V, W, dV; wfill(c, 0.5 * pl, &V, &W, &dV);   /* all positive leaves at L */
                     double xp = lamf * exp(-V); sp1[c] = 1 / (1 + xp); up1[c] = log1p(xp); }
    }
    for (uint64_t c = 0; c < nst; c++) {
        L1r r; l1_solve(c, 0.0, 0, &r);
        u01[c] = r.u; k01[c] = r.kap; p01[c] = r.p;
    }
    for (uint64_t c = 0; c < nst; c++) {
        double a = 0, b = 0;
        for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++) { a += mul[e] * k01[col[e]]; b += mul[e] * u01[col[e]]; }
        W3max[c] = a; V3max[c] = b;
    }
}

/* ============================ threads ============================ */
static const double *LMU;
static Res *RES;
static int NTH = 1;
static volatile long progress;
static volatile int ndone;
static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
typedef struct { int id; } TA;
static void *worker(void *arg) {
    int id = ((TA *)arg)->id;
    for (uint64_t s = id; s < nst; s += NTH) {
        if (dg[s] == 0 || dg[s] == 6 || !(Z[s] > 0)) continue;
        eval_state(s, LMU, &RES[s]);
        if (id == 0) progress = s;
    }
    pthread_mutex_lock(&mtx); ndone++; pthread_mutex_unlock(&mtx);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: see header\n"); return 1; }
    if (fegetround() != FE_TONEAREST) { fprintf(stderr, "need round-to-nearest\n"); return 1; }
    double t0 = now();
    const double theta = 1.0 - ldexp(1.0, -20);

    if (!strcmp(argv[1], "testT") && argc >= 4) {
        setup_lambda(atol(argv[2]), atol(argv[3]));
        double A, p, nu;
        while (scanf("%la %la %la", &A, &p, &nu) == 3) printf("%a\n", tangent_ub(A, p, nu));
        return 0;
    }
    if (!strcmp(argv[1], "testHG") && argc >= 4) {
        setup_lambda(atol(argv[2]), atol(argv[3]));
        char kind[8]; double a;
        while (scanf("%7s %la", kind, &a) == 2) printf("%a\n", kind[0] == 'H' ? H_ub(a) : Gam_ub(a));
        return 0;
    }
    if ((!strcmp(argv[1], "check") || !strcmp(argv[1], "eval")) && argc >= 6) {
        int evalmode = !strcmp(argv[1], "eval");
        load_dump(argv[2]);
        long p = atol(argv[4]), q = atol(argv[5]);
        setup_lambda(p, q);
        size_t zl; Z = map_file(argv[3], &zl);
        if (zl != 8 * nst) { fprintf(stderr, "z size %zu != %lu\n", zl, (unsigned long)(8 * nst)); return 1; }
        LMU = NULL; int verbose = 0, ai = 6;
        if (argc > 6 && argv[6][0] != '-' ) { size_t ll; LMU = map_file(argv[6], &ll); if (ll != 8 * nst) { fprintf(stderr, "lmu size\n"); return 1; } ai = 7; }
        else if (argc > 6 && !strcmp(argv[6], "-")) ai = 7;
        const char *listf = NULL, *outf = NULL;
        for (int i = ai; i < argc; i++) {
            if (!strcmp(argv[i], "-v")) verbose = 1;
            else if (!strcmp(argv[i], "-t") && i + 1 < argc) NTH = atoi(argv[++i]);
            else if (!listf) listf = argv[i]; else outf = argv[i];
        }
        if (NTH < 1) NTH = 1;
        if (NTH > 16) NTH = 16;
        printf("lam = %ld/%ld  LAM=[%.17g,%.17g]  L=[%.17g,%.17g]  theta=1-2^-20  hint=%s threads=%d\n",
               p, q, LAM.lo, LAM.hi, LL.lo, LL.hi, LMU ? "yes" : "no", NTH);
        long badz = 0;
        for (uint64_t s = 0; s < nst; s++) if (!(Z[s] >= 0) || !isfinite(Z[s])) badz++;
        if (badz) { printf("z has %ld negative/nonfinite entries\nVERDICT FAIL\n", badz); return 3; }
        precompute();
        printf("precompute %.2f s\n", now() - t0);
        if (evalmode) {
            if (!listf || !outf) { fprintf(stderr, "eval needs LIST OUT\n"); return 1; }
            FILE *fl = fopen(listf, "r"), *fo = fopen(outf, "w");
            unsigned long s;
            while (fscanf(fl, "%lu", &s) == 1) {
                Res r; eval_state(s, LMU, &r);
                fprintf(fo, "%lu %d %.17g %.17g %.17g %.17g %.17g\n", s, dg[s], Z[s], r.B, r.D, r.prim, r.mu);
            }
            fclose(fo); printf("eval done %.1f s\n", now() - t0);
            return 0;
        }
        RES = calloc(nst, sizeof(Res));
        double t1 = now();
        pthread_t th[16]; TA ta[16];
        for (int i = 0; i < NTH; i++) { ta[i].id = i; pthread_create(&th[i], NULL, worker, &ta[i]); }
        if (verbose) { int k = 0; while (1) { sleep(1); pthread_mutex_lock(&mtx); int nd = ndone; pthread_mutex_unlock(&mtx);
            if (nd == NTH) break;
            if (++k % 60 == 0) { printf("  .. state %ld / %lu  %.0f s\n", progress, (unsigned long)nst, now() - t0); fflush(stdout); } } }
        for (int i = 0; i < NTH; i++) pthread_join(th[i], NULL);
        double tcheck = now() - t1;
        long ncond = 0, nfail = 0, nzero = 0, nnull = 0;
        double maxr = 0, maxD = 0, maxP = 0, maxgap = 0, maxdg = 0; uint64_t argmax = 0, argD = 0;
        long hist[8] = {0};
        for (uint64_t s = 0; s < nst; s++) {
            int d = dg[s];
            if (d == 0 || d == 6) continue;
            ncond++;
            if (!(Z[s] > 0)) { nfail++; nzero++; if (verbose) printf("FAIL z_s = 0 at state %lu (deg %d)\n", (unsigned long)s, d); continue; }
            Res *r = &RES[s];
            double rhs = imul(ip(theta), ip(Z[s])).lo;          /* <= theta z_s */
            if (r->B == 0) nnull++;
            if (!(r->B <= rhs)) { nfail++; if (verbose && nfail < 30) printf("FAIL state %lu deg %d bound/z %.12f dual/z %.12f\n", (unsigned long)s, d, r->B / Z[s], r->D / Z[s]); }
            double rr = r->B / Z[s];
            if (rr > maxr || !(rr == rr)) { maxr = rr; argmax = s; }
            if (r->D / Z[s] > maxD) { maxD = r->D / Z[s]; argD = s; }
            if (r->prim / Z[s] > maxP) maxP = r->prim / Z[s];
            if (r->D > 0) { double g1 = (r->B - r->D) / r->D, g2 = (r->D - r->prim) / r->D; if (g1 > maxgap) maxgap = g1; if (g2 > maxdg) maxdg = g2; }
            int hb = rr < 0.9 ? 0 : rr < 0.99 ? 1 : rr < 0.999 ? 2 : rr < 0.9999 ? 3 : rr < 0.99999 ? 4 : rr < theta ? 5 : 6;
            hist[hb]++;
        }
        printf("condition states %ld (deg 1..5)  fails %ld  (z_s<=0: %ld)  Phi3=0 exactly (no positive z at depth 3): %ld\n", ncond, nfail, nzero, nnull);
        printf("max rigorous bound/z_s = %.12f at state %lu (deg %d)\n", maxr, (unsigned long)argmax, dg[argmax]);
        printf("max float dual Phi3/z_s = %.12f at state %lu ; max float primal/z_s = %.12f\n", maxD, (unsigned long)argD, maxP);
        printf("max (rigorous - float dual)/dual = %.3g ; max (float dual - float primal)/dual = %.3g\n", maxgap, maxdg);
        printf("ratio histogram: <.9 %ld | <.99 %ld | <.999 %ld | <.9999 %ld | <.99999 %ld | <theta %ld | >=theta %ld\n",
               hist[0], hist[1], hist[2], hist[3], hist[4], hist[5], hist[6]);
        printf("counts per state: Deval %.1f l2 %.1f l1 %.1f wfill %.1f\n", (double)CNT_D/ncond, (double)CNT_l2/ncond, (double)CNT_l1/ncond, (double)CNT_wf/ncond);
        printf("check time %.1f s (%.1f us/state, %d threads)\n", tcheck, 1e6 * tcheck / (ncond ? ncond : 1), NTH);
        int pass = (nfail == 0);
        printf("VERDICT %s   runtime %.1f s\n", pass ? "PASS" : "FAIL", now() - t0);
        return pass ? 0 : 3;
    }
    fprintf(stderr, "usage: see header\n"); return 1;
}
