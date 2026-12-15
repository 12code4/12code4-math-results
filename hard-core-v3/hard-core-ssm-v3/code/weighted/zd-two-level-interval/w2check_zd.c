/* w2check_zd.c -- independent exact checker for the two-level criterion on Z^d automata,
 * plain (Theorem W2) and lambda-interval (Theorem W2-I of notes/two-level-zd-interval.md).
 * Generalisation of src/indep_w2/w2check.c (independent checker, 2026-12-12, refereed), made on
 * 2026-12-13 by the independent checker from the two notes only; no lead code under src/zdpush/
 * (outside indep/) or src/z3push/ was read.
 *
 * CHANGES w.r.t. w2check.c
 *  (1) Degrees up to MAXD = 12.  The root is the unique state of maximal degree (DROOT, taken from the
 *      data; the dump is rejected if that state is not unique or if any transition enters it).  Every
 *      other state of positive degree is a condition state.  All arrays sized by MAXD.
 *  (2) Optional  -lo PLO QLO  (lam_lo = PLO/QLO; lam_hi = P/Q).  All functions (L, h on [0,L], g, Gam,
 *      t(V), u(V), H) are taken at lam_hi exactly as before.  The only change: the u-range of a child c
 *      of degree n is {0} U [a_n, L] with a_n = log(1 + R_min(n)), R_min(n) = min(q_n(lam_lo), q_n(lam_hi)),
 *      q_n(x) = x (1+x)^-n, i.e. its V-range is [0, V_end], V_end = log(lam_hi/R_min) >= nL.  The checker
 *      uses a rigorous LOWER bound alo_rig[n] of a_n (q_n enclosed by interval products, then ilog),
 *      equivalently an upper bound of V_end.  Without -lo: lam_lo = lam_hi, a_n = log(1 + q_n(lam)) = u(nL),
 *      the plain W2 checker (regression: per-state bounds agree with w2check.c to 1e-15).
 *  SOUNDNESS OF THE EXTENSION (see REPORT.md):
 *   - Tangent bound on the extended range: W-bar_c(V) = W_c(min(V, nL)) <= A + nu min(V, nL) <= A + nu V
 *     for all V >= 0 since nu >= 0 and the tangent bound holds on [0, nL].  So t W-bar - mu u <= psi.
 *   - KEY LEMMA still applies: psi(u) = t(u)(A + nu V(u)) - mu u has psi'' = -s(A + nu V + nu/(1-s)) <= 0
 *     (s = e^-u) wherever V(u) >= 0, i.e. on all of (0, L]; the extended range [a_n, L] with a_n > 0 lies
 *     in (0, L].  Hence the two-tangent bound over [a_lo, L] (a_lo <= a_n only enlarges the range) is valid.
 *   - Absent option (u = 0, f = 0), Lemma D2 and the pattern branch-and-bound are unchanged; forced-present
 *     copies use U >= sum a_lo.  Children with no positive-weight grandchild have f-bar = 0 identically and
 *     are dominated by "absent" (g decreasing), as before.
 *  (3) Rigour devices unchanged: outward-rounded interval arithmetic, own exp/log series, theta = 1 - 2^-20,
 *      test bound.hi <= dn(theta z_s).
 *
 * Header of w2check.c follows (lam means lam_hi; "deg(c) L" means V_end(c) in interval mode).
 * ---------------------------------------------------------------------------------
 * w2check.c -- independent checker for the two-level criterion (Theorem W2, Lemma D2)
 * of notes/sup-potential-z3.md §5.  Written from the note only (independent checker,
 * 2026-12-12); no builder/lead two-level code was read.
 *
 * Build: gcc -O2 -fno-fast-math -ffp-contract=off -o w2check_zd w2check_zd.c -lm
 *
 * ---------------------------------------------------------------------------------
 * MATHEMATICS USED (all [proved] in the header, cf. the report):
 *   L = log(1+lam), h(v) = sqrt(1-e^-v), g(U) = sqrt(G(lam e^-U)), G(F) = F/(1+F).
 *   For a state c with transitions e' (multiplicity m, target weight z'):
 *     W_c(V) = sup{ sum z' h(v_e') : v in [0,L]^E(c), sum v = V },  V in [0, deg(c) L].
 *   Child function, in the variable V (u = u(V) = log(1+lam e^-V), t(V) = G(lam e^-V)):
 *     f_c(u(V)) = t(V) W_c(V),  plus the "absent" point u = 0, f = 0.
 *   Phi2_s = sup g(sum_e u_e) sum_e f_{c(e)}(u_e).
 *   Lemma D2:  Phi2_s <= mu * Gam(C/mu),  C = sum_e f*_{c(e)}(mu),
 *     f*_c(mu) = max(0, sup_{V in [0, deg c L]} ( t(V) W_c(V) - mu u(V) )),
 *     Gam(c) = sup_{U>=0} g(U)(U+c)   (nondecreasing in c).
 *   Tangent bound (concavity of h):  W_c(V) <= A + nu V for every nu >= 0, V >= 0, where
 *     A >= A_c(nu) = sum m z' H(nu/z'),  H(r) = max_{v in [0,L]} (h(v) - r v).
 *   KEY LEMMA (proved in the report): for fixed doubles A >= 0, nu >= 0, mu > 0, the function
 *     psi(u) = t (A + nu V) - mu u     (V = V(u) = log(lam/(e^u - 1)))
 *   is CONCAVE in u on u in (0, L] (i.e. V >= 0), because
 *     d psi / du = (1-t)(A + nu V) - nu - mu
 *   and (1-t)(A+nu V) is nondecreasing in V, i.e. nonincreasing in u.
 *   Hence for any V1 in [0, deg L] with u1 = u(V1):
 *     sup_{u in [a, L]} psi(u) <= psi(u1) + sup_{u in [a,L]} psi'(u1)(u - u1),
 *   a = u(deg L).  This needs psi(u1), psi'(u1), u1, a, L only, all by interval arithmetic.
 *   Since t W_c - mu u <= psi pointwise, f*_c(mu) <= max(0, that bound).
 *   (W_c is never evaluated rigorously; only A_c(nu) upper bounds are.)
 *   H(r) upper bound: h concave on (0,inf) => h(v) <= h(v0) + h'(v0)(v - v0) for any v0>0, so
 *     H(r) <= h(v0) - r v0 + max( (h'(v0)-r)(0-v0), (h'(v0)-r)(L-v0) ); for r >= 1e4, H(r) <= 1/(4r)
 *     (h(v) <= sqrt(v) and sup sqrt(v) - r v = 1/(4r)).  H nonincreasing, so a LOWER bound of
 *     the true r = nu/z' is used.
 *   Gam upper bound: log(g(U)(U+c)) is concave with derivative 1/(U+c) - 1/(2(1+lam e^-U)),
 *     whose sign is that of -S(U), S(U) = U + c - 2 - 2 lam e^-U (increasing).  If S(0) >= 0:
 *     Gam(c) = g(0) c.  Otherwise, if S(a) < 0 (or a = 0) and S(b) > 0 then the maximiser
 *     U* lies in [a,b] and Gam(c) = g(U*)(U*+c) <= g(a)(b+c) (g decreasing).
 *
 * RIGOUR / ROUNDING.  All rigorous quantities are closed intervals [lo,hi] of doubles that
 * contain the exact real value.  Each elementary operation (+,-,*,/,sqrt) is performed in the
 * default round-to-nearest mode; the result q is the double nearest the exact x, so x lies in
 * [dn(q), up(q)] where up/dn step one ulp (bit manipulation; no fesetround).  exp and log are
 * NOT taken from libm on the rigorous path: they are evaluated by Taylor / atanh series in
 * interval arithmetic with explicit truncation bounds (see iexp1, ilog1).  lam = p/q enters as
 * the interval [dn(p/q), up(p/q)].  -ffp-contract=off forbids fused ops (one rounding each).
 * The certificate test is  bound.hi <= dn(theta * z_s)  with theta = 1 - 2^-20 exact.
 * ---------------------------------------------------------------------------------
 * Modes (any mode accepts  -lo PLO QLO ; write w2check_zd for w2check):
 *   w2check check DUMP Z P Q [LMU] [-v]      rigorous verdict for every condition state
 *   w2check iter  DUMP P Q NIT ZOUT [-exact] float two-level power iteration (not rigorous); -exact uses
 *                                            the pattern-exact value where the single-mu dual has a gap
 *   w2check eval  DUMP Z P Q LIST OUT        per-state float dual/primal and rigorous bound
 *                                            for the states listed (one per line) in LIST
 *   w2check selftest                         interval exp/log against libm (sanity only)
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

/* ============================ interval arithmetic ============================ */
typedef struct { double lo, hi; } I;

/* one ulp toward +inf / -inf (finite arguments).  For q = RN(x): x <= up(q), dn(q) <= x. */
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
static inline I ip(double x) { I r = {x, x}; return r; }        /* exact point */
static inline I iadd(I a, I b) { I r = {dn(a.lo + b.lo), up(a.hi + b.hi)}; return r; }
static inline I isub(I a, I b) { I r = {dn(a.lo - b.hi), up(a.hi - b.lo)}; return r; }
static inline I ineg(I a) { I r = {-a.hi, -a.lo}; return r; }   /* exact */
static inline I imul(I a, I b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    double mn = fmin(fmin(p1, p2), fmin(p3, p4)), mx = fmax(fmax(p1, p2), fmax(p3, p4));
    I r = {dn(mn), up(mx)}; return r;    /* each corner product is RN; widen by one ulp */
}
static inline I idiv(I a, I b) {        /* requires b.lo > 0 */
    if (!(b.lo > 0)) { fprintf(stderr, "idiv: nonpositive denominator\n"); exit(9); }
    double p1 = a.lo / b.lo, p2 = a.lo / b.hi, p3 = a.hi / b.lo, p4 = a.hi / b.hi;
    double mn = fmin(fmin(p1, p2), fmin(p3, p4)), mx = fmax(fmax(p1, p2), fmax(p3, p4));
    I r = {dn(mn), up(mx)}; return r;
}
static inline I isqrt(I a) {            /* IEEE sqrt is correctly rounded */
    double lo = a.lo <= 0 ? 0.0 : dn(sqrt(a.lo));
    if (lo < 0) lo = 0;
    if (a.hi < 0) { fprintf(stderr, "isqrt of negative\n"); exit(9); }
    I r = {lo, up(sqrt(a.hi))}; return r;
}
static inline I ihull(I a, I b) { I r = {fmin(a.lo, b.lo), fmax(a.hi, b.hi)}; return r; }

/* ln 2 bracketed by exact doubles (checked with mpmath at 200 bits):
   0x1.62e42fefa39efp-1 < ln 2 < 0x1.62e42fefa39f0p-1 */
static const I LN2 = {0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1};

/* enclosure of exp(x) for a double x, |x| <= 700.
   x = k ln2 + r, r in an interval of width ~1e-16 with |r| <= 0.36;
   e^r = sum_{n<=20} r^n/n! + R, |R| <= |r|^21/21! e^|r| < 1e-28 (0.36^21/21! * 1.44 = 1.3e-29).
   Horner: P = 1 + (r/1)(1 + (r/2)(1 + ... (1 + r/20))), each step in interval arithmetic
   (division by an exact small integer, rounded outward). Then multiply by 2^k exactly (ldexp,
   no under/overflow for |x| <= 700 since the result stays normal). */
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
    I R = {ldexp(P.lo, k), ldexp(P.hi, k)};     /* exact scaling by a power of 2 */
    return R;
}
static I iexp(I x) { I a = iexp1(x.lo), b = iexp1(x.hi); I r = {a.lo, b.hi}; return r; }  /* exp increasing */

/* enclosure of log(x), x > 0 normal double.
   x = m 2^e, m in [sqrt(1/2), sqrt 2) (exact frexp/scaling); s = (m-1)/(m+1): m-1 exact
   (Sterbenz, m in [1/2, 2]), the division rounded outward; |s| <= 0.1716, w = s^2 <= 0.02944.
   log m = 2 atanh s = 2 s Q(w), Q(w) = sum_{j>=0} w^j/(2j+1).  Truncation after j = 14:
   tail <= w^15 / (31 (1-w)) < 1.1e-25.  Q by interval Horner, 1/(2j+1) enclosed outward.
   log x = 2 s Q + e ln2 (interval). */
static I ilog1(double x) {
    if (!(x > 0) || !isfinite(x) || x < 1e-300) { fprintf(stderr, "ilog1 arg %g\n", x); exit(9); }
    int e; double m = frexp(x, &e);           /* m in [0.5, 1) */
    if (m < 0.70710678118654752) { m *= 2.0; e -= 1; }   /* exact */
    double num = m - 1.0;                      /* exact by Sterbenz */
    I s = idiv(ip(num), iadd(ip(m), ip(1.0)));
    I w = imul(s, s); if (w.lo < 0) w.lo = 0;
    I Q = idiv(ip(1.0), ip(29.0));
    for (int j = 13; j >= 0; j--) Q = iadd(idiv(ip(1.0), ip(2.0 * j + 1)), imul(w, Q));
    Q.hi = up(Q.hi + 1.1e-25);
    I l = imul(ip(2.0), imul(s, Q));
    return iadd(l, imul(ip((double)e), LN2));
}
static I ilog(I x) { I a = ilog1(x.lo), b = ilog1(x.hi); I r = {a.lo, b.hi}; return r; }   /* log increasing */

/* ============================ data ============================ */
static uint64_t nst, ntr;
static const uint64_t *rowp;
static const uint32_t *col;
static const uint8_t *mul;
static int *dg;
#define MAXD 12                 /* maximal degree accepted (Z^6: root degree 12) */
static int DROOT = -1;          /* root degree = maximal degree in the dump */
static uint64_t ROOT = 0;       /* the unique state of degree DROOT */
static inline int is_cond(uint64_t s) { return dg[s] > 0 && s != ROOT; }   /* condition state */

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
    long hist[MAXD + 1] = {0}, roots = 0;
    for (uint64_t s = 0; s < nst; s++) {
        if (rowp[s + 1] < rowp[s]) { fprintf(stderr, "rowp not monotone\n"); exit(2); }
        int d = 0;
        for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) {
            if (col[e] >= nst || mul[e] == 0) { fprintf(stderr, "bad edge at state %lu\n", (unsigned long)s); exit(2); }
            d += mul[e];
            if (d > MAXD) { fprintf(stderr, "degree > %d at %lu\n", MAXD, (unsigned long)s); exit(2); }
        }
        dg[s] = d; hist[d]++;
        if (d > DROOT) { DROOT = d; ROOT = s; }
    }
    for (uint64_t s = 0; s < nst; s++) if (dg[s] == DROOT) roots++;
    if (roots != 1 || DROOT < 1) { printf("STRUCTURE FAIL: %ld states of maximal degree %d (need exactly one root)\n", roots, DROOT); exit(2); }
    long bad = 0;
    for (uint64_t e = 0; e < ntr; e++) if (col[e] == ROOT) bad++;
    printf("dump %s: states %lu transitions %lu root state %lu (degree %d, unique) edges-into-root %ld  deg hist:", fn,
           (unsigned long)nst, (unsigned long)ntr, (unsigned long)ROOT, DROOT, bad);
    for (int d = 0; d <= DROOT; d++) printf(" %d:%ld", d, hist[d]);
    printf("\n");
    if (bad || roots < 1) { printf("STRUCTURE FAIL\n"); exit(2); }
}

/* ============================ float model (not rigorous) ============================ */
static double lamf, Lf, sqrtGf, yLf, hpLf;   /* lam, L, sqrt(G(lam)), 1/(1+lam), h'(L) */

typedef struct {
    int n;               /* grandchild transitions with z > 0 */
    double z[MAXD], m[MAXD];
    int deg;             /* deg(c) = sum of multiplicities over all transitions */
    double Wmax, Vpos;   /* sum m z sqrtG ; sum m L over positive ones */
    double nuL;          /* min z h'(L): for nu <= nuL every positive v sits at L */
    /* float solution at current mu */
    double fstar, uopt, Vopt, nuopt, Wopt, val;   /* val = sup over present (may be < 0) */
} Child;

/* Theorem W2-I: for a child of degree n the u-range is {0} U [a_n, L], a_n = log(1 + R_min(n)),
   R_min(n) = min(q_n(lam_lo), q_n(lam_hi)), q_n(x) = x (1+x)^-n;  V-range [0, Vend_n], Vend_n = log(lam_hi/R_min).
   Plain W2: lam_lo = lam_hi.  Filled by setup_lambda. */
static double Vendf[MAXD + 1], af[MAXD + 1];   /* float (hints only) */
static double alo_rig[MAXD + 1];               /* rigorous LOWER bound of a_n (= u at an UPPER bound of Vend_n) */
static inline double tf(double V) { double R = lamf * exp(-V); return R / (1 + R); }
static inline double uf(double V) { return log1p(lamf * exp(-V)); }

static void build_child(Child *ch, uint64_t c, const double *z) {
    ch->n = 0; ch->deg = dg[c]; ch->Wmax = 0; ch->Vpos = 0; ch->nuL = INFINITY;
    for (uint64_t e = rowp[c]; e < rowp[c + 1]; e++) {
        double zz = z[col[e]];
        if (zz > 0) {
            int k = ch->n++; ch->z[k] = zz; ch->m[k] = mul[e];
            ch->Wmax += mul[e] * zz * sqrtGf; ch->Vpos += mul[e] * Lf;
            double nl = zz * hpLf; if (nl < ch->nuL) ch->nuL = nl;
        }
    }
}

/* water-filling at multiplier nu > 0: V(nu), W(nu), dV/dnu */
static void vw(const Child *ch, double nu, double *V, double *W, double *dV) {
    double sV = 0, sW = 0, sd = 0;
    for (int k = 0; k < ch->n; k++) {
        double r = nu / ch->z[k];
        double y = 2 * r / (sqrt(r * r + 1) + r);
        if (y <= yLf) { sV += ch->m[k] * Lf; sW += ch->m[k] * ch->z[k] * sqrtGf; }
        else {
            double om = 1 - y, so = sqrt(om);
            sV += ch->m[k] * (-log(y)); sW += ch->m[k] * ch->z[k] * so;
            sd += ch->m[k] * (-4 * om * so / (ch->z[k] * y * (2 - y)));
        }
    }
    *V = sV; *W = sW; *dV = sd;
}

/* maximise phi(V) = t(V) W(V) - mu u(V) over V in [0, deg L]; phi is unimodal
   (phi' = t (nu + mu - (1-t) W), bracket nonincreasing in V). */
static void solve_child(Child *ch, double mu) {
    if (ch->n == 0) { ch->fstar = 0; ch->uopt = 0; ch->Vopt = 0; ch->nuopt = 0; ch->Wopt = 0; ch->val = -1; return; }
    double Vmax = Vendf[ch->deg];               /* extended range (W-bar constant = Wmax beyond Vpos) */
    double P0 = mu - (1 - tf(ch->Vpos)) * ch->Wmax;
    double V, W, nu;
    if (P0 >= 0) {          /* increasing up to Vpos; then nu = 0 */
        nu = 0; W = ch->Wmax;
        if (W <= mu) V = Vmax;
        else {
            double x = W / mu - 1;            /* lam e^-V = x */
            V = log(lamf / x);
            if (V < ch->Vpos) V = ch->Vpos;
            if (V > Vmax) V = Vmax;
        }
    } else if (ch->nuL + P0 >= 0) {
        nu = -P0; V = ch->Vpos; W = ch->Wmax;
    } else {
        double xlo = log(ch->nuL), xhi = log(ch->Wmax + mu);
        double x = 0.5 * (xlo + xhi);
        double dV;
        for (int it = 0; it < 100; it++) {
            nu = exp(x);
            vw(ch, nu, &V, &W, &dV);
            double t = tf(V);
            double Psi = nu + mu - (1 - t) * W;
            if (Psi > 0) xhi = x; else xlo = x;
            /* dPsi/dx = nu * (1 - dV*(t(1-t)W + (1-t) nu)) */
            double dPsi = nu * (1 - dV * (t * (1 - t) * W + (1 - t) * nu));
            double xn = x - Psi / dPsi;
            if (!(xn > xlo && xn < xhi) || !isfinite(xn)) xn = 0.5 * (xlo + xhi);
            if (fabs(xn - x) < 1e-13 || xhi - xlo < 1e-13) { x = xn; break; }
            x = xn;
        }
        nu = exp(x); vw(ch, nu, &V, &W, &dV);
        if (V > Vmax) V = Vmax;
    }
    double val = tf(V) * W - mu * uf(V);
    ch->Vopt = V; ch->nuopt = nu; ch->Wopt = W; ch->val = val;
    if (val > 0) { ch->fstar = val; ch->uopt = uf(V); } else { ch->fstar = 0; ch->uopt = 0; }
}

/* Gam_lim(c, Ulo) = sup_{U >= Ulo} g(U)(U + c) and its maximiser (float).  Ulo = 0 gives Gam(c). */
static double Gamf(double c, double Ulo, double *Ustar) {
    double S0 = Ulo + c - 2 - 2 * lamf * exp(-Ulo);
    double U;
    if (S0 >= 0) U = Ulo;
    else {
        double lo = Ulo, hi = Ulo + 2 + 2 * lamf - c + 1;   /* S(hi) > 0 */
        if (hi < lo) hi = lo + 1;
        U = fmax(Ulo, 2 - c);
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

#define MAXCH MAXD
/* A state with its distinct children.  Branch-and-bound node over presence patterns:
   pc[i] copies of child i are forced PRESENT (u in [a_i, L]), ac[i] forced ABSENT (u = 0),
   the remaining m[i]-pc[i]-ac[i] copies are UNDECIDED (u in {0} U [a_i, L]). */
typedef struct {
    int nc; Child ch[MAXCH]; double m[MAXCH];
    int pc[MAXCH], ac[MAXCH];
    double zs;
} StateP;

static void build_state(StateP *P, uint64_t s, const double *z) {
    P->nc = 0; P->zs = z[s];
    for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) {
        build_child(&P->ch[P->nc], col[e], z); P->m[P->nc] = mul[e];
        P->pc[P->nc] = 0; P->ac[P->nc] = 0; P->nc++;
    }
}
static inline double af_child(const Child *ch) { return af[ch->deg]; }

/* node dual D(mu) = mu Gam_lim(C/mu, Ulo) and subgradient h = U* - sum u_e (D convex in mu) */
static double Dval(StateP *P, double mu, double *hval) {
    double C = 0, Su = 0, Ulo = 0;
    for (int i = 0; i < P->nc; i++) {
        Child *ch = &P->ch[i];
        solve_child(ch, mu);
        if (ch->n == 0) continue;                    /* f == 0: treated as absent (dominates) */
        double und = P->m[i] - P->pc[i] - P->ac[i];
        C += und * ch->fstar; Su += und * ch->uopt;
        if (P->pc[i]) { C += P->pc[i] * ch->val; double up_ = uf(ch->Vopt); Su += P->pc[i] * up_; Ulo += P->pc[i] * af_child(ch); }
    }
    double Us; double G = Gamf(C / mu, Ulo, &Us);
    *hval = Us - Su;
    return mu * G;
}
/* float primal value at the current child solutions (a feasible point: lower estimate) */
static double primal_now(StateP *P) {
    double U = 0, S = 0;
    for (int i = 0; i < P->nc; i++) {
        Child *ch = &P->ch[i]; if (ch->n == 0) continue;
        double und = P->m[i] - P->pc[i] - P->ac[i];
        double k = P->pc[i] + (ch->uopt > 0 ? und : 0);
        if (k > 0) { U += k * uf(ch->Vopt); S += k * tf(ch->Vopt) * ch->Wopt; }
    }
    double F = lamf * exp(-U);
    return sqrt(F / (1 + F)) * S;
}

static int any_positive(StateP *P) { for (int i = 0; i < P->nc; i++) if (P->ch[i].n) return 1; return 0; }

/* minimise the convex D(mu) over log mu: root of the nondecreasing h.  Returns min D found,
   *mu_out the corresponding mu, primal lower estimate in *prim. */
static double opt_step0 = 1.0;   /* initial bracket step in log mu (smaller when a good start is known) */
static double optimise_mu(StateP *P, double x0, double *mu_out, double *prim) {
    double hv, x = x0;
    double D = Dval(P, exp(x), &hv);
    double best = D, bestx = x0, bestprim = primal_now(P);
    double xlo, xhi, step = opt_step0;
    if (hv < 0) { xlo = x; for (;;) { x += step; step *= 2; D = Dval(P, exp(x), &hv); if (D < best) { best = D; bestx = x; } if (hv >= 0 || x > 50) break; xlo = x; } xhi = x; }
    else        { xhi = x; for (;;) { x -= step; step *= 2; D = Dval(P, exp(x), &hv); if (D < best) { best = D; bestx = x; } if (hv < 0 || x < -80) break; xhi = x; } xlo = x; }
    for (int it = 0; it < 60 && xhi - xlo > 1e-10; it++) {
        double xm = 0.5 * (xlo + xhi);
        double Dm = Dval(P, exp(xm), &hv);
        double pr = primal_now(P); if (pr > bestprim) bestprim = pr;
        if (Dm < best) { best = Dm; bestx = xm; }
        if (hv < 0) xlo = xm; else xhi = xm;
    }
    *mu_out = exp(bestx); *prim = bestprim;
    return best;
}

/* ============================ rigorous part ============================ */
static I LAM, LL, SQG, YL;     /* enclosures of lam(=lam_hi), L, sqrt(G(lam)), 1/(1+lam) */
static I LAMLO;                /* enclosure of lam_lo */
static long PLO = 0, QLO = 0;  /* lam_lo = PLO/QLO from the command line (0: plain W2) */
static double VEND_UB[MAXD + 1];

static void setup_lambda(long p, long q) {
    lamf = (double)p / q;
    LAM = idiv(ip((double)p), ip((double)q));     /* p, q exact integers < 2^53 */
    I onepl = iadd(ip(1.0), LAM);
    LL = ilog(onepl);
    SQG = isqrt(idiv(LAM, onepl));                  /* lam/(1+lam): dependency only widens */
    YL = idiv(ip(1.0), onepl);
    Lf = log1p(lamf); sqrtGf = sqrt(lamf / (1 + lamf)); yLf = 1 / (1 + lamf);
    hpLf = yLf / (2 * sqrt(1 - yLf));
    if (!(lamf <= 1.0)) { fprintf(stderr, "need lam <= 1 (Sterbenz for 1-y0)\n"); exit(1); }
    /* lam_lo (Theorem W2-I); without it lam_lo = lam_hi (plain W2) */
    long pl = PLO > 0 ? PLO : p, ql = PLO > 0 ? QLO : q;
    if (!(pl > 0 && ql > 0) || (double)pl * q > (double)p * ql) { fprintf(stderr, "need 0 < lam_lo <= lam_hi\n"); exit(1); }
    if ((double)pl * q != (double)p * ql) { /* exact for our small integers */ }
    LAMLO = idiv(ip((double)pl), ip((double)ql));
    double llf = (double)pl / ql;
    I opH = iadd(ip(1.0), LAM), opL = iadd(ip(1.0), LAMLO);
    I powH = ip(1.0), powL = ip(1.0);
    double pfH = 1.0, pfL = 1.0;
    for (int n = 0; n <= MAXD; n++) {
        if (n > 0) { powH = imul(powH, opH); powL = imul(powL, opL); pfH *= 1 + lamf; pfL *= 1 + llf; }
        I qH = idiv(LAM, powH), qL = idiv(LAMLO, powL);        /* q_n(lam_hi), q_n(lam_lo) enclosures */
        double Rlo = fmin(qH.lo, qL.lo);                         /* <= R_min(n) = min(q_n(lam_lo), q_n(lam_hi)) */
        if (!(Rlo > 0)) { fprintf(stderr, "R_min underflow\n"); exit(9); }
        alo_rig[n] = ilog(iadd(ip(1.0), ip(Rlo))).lo;            /* <= log(1 + R_min) = a_n */
        if (alo_rig[n] < 0) alo_rig[n] = 0;
        double Rf = fmin(lamf / pfH, llf / pfL);
        Vendf[n] = log(lamf / Rf); af[n] = log1p(Rf);
        VEND_UB[n] = ilog(idiv(LAM, ip(Rlo))).hi;               /* rigorous UPPER bound of V_end(n), reported only */
    }
}

/* rigorous upper bound of H(r_true) for every r_true >= r (r >= 0 double) */
static double H_ub(double r) {
    if (r <= 0) return SQG.hi;                      /* H(0) = h(L) = sqrt(G(lam)); H nonincreasing */
    if (r >= 1e4) return up(0.25 / r);              /* h(v) <= sqrt(v) => H(r) <= 1/(4r) */
    double y0 = 2 * r / (sqrt(r * r + 1) + r);      /* float maximiser; any y0 in (0,1) is valid */
    if (y0 < yLf) y0 = yLf;
    if (y0 >= 1.0) y0 = 1.0 - 0x1p-53;
    if (!(y0 >= 0.5)) { fprintf(stderr, "H_ub: y0 < 1/2\n"); exit(9); }
    double om; I sq, hp, del;
    /* any y0 gives a valid bound; step y0 down (v0 up) until h'(v0) <= r, so that the slope
       error multiplies v0 (small) rather than L - v0 (tightness only) */
    for (int it = 0; ; it++) {
        om = 1.0 - y0;                              /* exact (Sterbenz, y0 in [1/2,1]) */
        sq = isqrt(ip(om));                         /* h(v0) = sqrt(1 - y0) */
        hp = idiv(ip(y0), imul(ip(2.0), sq));       /* h'(v0) = y0 / (2 sqrt(1-y0)) */
        del = isub(hp, ip(r));
        if (del.hi <= 0 || y0 <= yLf || it >= 200) break;
        y0 = fmin(dn(y0), y0 - (1.0 - y0) * fmin(1e-3, 0.5 * del.hi / (hp.lo + 1e-300)));   /* at least one ulp */
        if (y0 < yLf) y0 = yLf;
    }
    I v0 = ineg(ilog1(y0));                         /* v0 = -log y0 > 0 */
    I t1 = imul(del, ineg(v0));                     /* (h'-r)(0 - v0) */
    I t2 = imul(del, isub(LL, v0));                 /* (h'-r)(L - v0), L as interval */
    double mx = fmax(t1.hi, t2.hi);
    I rv = imul(ip(r), v0);                         /* r v0 */
    /* h(v) - r v <= [h(v0) - r v0] + (h'(v0) - r)(v - v0) for all v > 0; max of the affine
       part over v in [0, L] is at an endpoint; endpoints enclosed by 0 and LL */
    return up(up(sq.hi - rv.lo) + mx);
}

/* rigorous upper bound of A_c(nu) = sum m z H(nu/z) over positive-weight grandchildren */
static double A_ub(const Child *ch, double nu) {
    double s = 0;
    for (int k = 0; k < ch->n; k++) {
        double r = nu > 0 ? dn(nu / ch->z[k]) : 0.0;   /* <= true nu/z; H nonincreasing */
        if (r < 0) r = 0;
        double term = imul(ip(ch->m[k] * 1.0), imul(ip(ch->z[k]), ip(H_ub(r)))).hi;
        s = up(s + term);
    }
    return s;
}

/* rigorous upper bound of sup_{u in [a_c, L]} (f_c(u) - mu u)   (may be negative),
   using the float optimum (V1, nu0) only as a hint.  Also returns a lower bound of a_c. */
static double fpres_ub(const Child *ch, double mu, double *alo) {
    double Vmax = Vendf[ch->deg];
    double V1 = ch->Vopt; if (!(V1 >= 0)) V1 = 0; if (V1 > Vmax) V1 = Vmax;
    if (V1 < 1e-300) V1 = 0;
    double nu0 = ch->nuopt; if (!(nu0 >= 0) || !isfinite(nu0)) nu0 = 0;
    double A = A_ub(ch, nu0);                        /* W_c(V) <= A + nu0 V  for all V in [0, deg L] */
    I R1 = imul(LAM, iexp1(-V1));                    /* R(V1) = lam e^-V1 */
    I t1 = idiv(R1, iadd(ip(1.0), R1));              /* t(V1) */
    I u1 = ilog(iadd(ip(1.0), R1));                  /* u(V1) */
    I lin = iadd(ip(A), imul(ip(nu0), ip(V1)));      /* A + nu0 V1 */
    I psi = isub(imul(t1, lin), imul(ip(mu), u1));   /* psi(u1) */
    I d1 = isub(isub(imul(isub(ip(1.0), t1), lin), ip(nu0)), ip(mu));   /* psi'(u1) = (1-t)(A+nu0 V) - nu0 - mu */
    /* left end a = log(1 + R_min(deg)) of the (extended) u-range: rigorous lower bound from the table */
    double a_lo = alo_rig[ch->deg];
    *alo = a_lo;
    I du = {dn(a_lo - u1.hi), up(LL.hi - u1.lo)};   /* u - u1 over u in [a, L] (a_lo <= a only widens) */
    I lin2 = imul(d1, du);
    /* psi concave in u (proved): sup_{[a,L]} psi <= psi(u1) + sup psi'(u1)(u - u1) */
    return up(psi.hi + lin2.hi);
}

/* rigorous upper bound of sup_{U >= Ulo} g(U)(U + c_true) for all c_true <= c, given that
   U + c_true >= 0 on the true range (see report).  Ulo = 0 gives Gam(c). */
static double Gam_ub(double c, double Ulo) {
    /* S(U) = U + c - 2 - 2 lam e^-U is increasing in U; d/dU log(g(U)(U+c)) has the sign of -S(U).
       If S(Ulo) >= 0 for every lam in LAM: the sup is at Ulo. */
    I SUlo = isub(isub(iadd(ip(Ulo), ip(c)), ip(2.0)), imul(imul(ip(2.0), LAM), iexp1(-Ulo)));
    if (SUlo.lo >= 0) {
        I R = imul(LAM, iexp1(-Ulo));
        I g = isqrt(idiv(R, iadd(ip(1.0), R)));
        return imul(g, iadd(ip(Ulo), ip(c))).hi;     /* U+c >= S + 2 > 0 here */
    }
    double Us; Gamf(c, Ulo, &Us);
    double eps = 1e-12 * (1 + fabs(Us));
    for (int tries = 0; tries < 40; tries++, eps *= 4) {
        double a = Us - eps, b = Us + eps;
        if (a < Ulo) a = Ulo;
        int okb, oka;
        I Sb = isub(isub(iadd(ip(b), ip(c)), ip(2.0)), imul(imul(ip(2.0), LAM), iexp1(-b)));
        okb = Sb.lo > 0;                                /* U* <= b */
        if (a == Ulo) oka = 1;                          /* U* >= Ulo trivially */
        else { I Sa = isub(isub(iadd(ip(a), ip(c)), ip(2.0)), imul(imul(ip(2.0), LAM), iexp1(-a))); oka = Sa.hi < 0; }
        if (oka && okb) {
            I R = imul(LAM, iexp1(-a));
            I g = isqrt(idiv(R, iadd(ip(1.0), R)));     /* g(a) >= g(U*) */
            double bc = iadd(ip(b), ip(c)).hi;          /* >= U* + c > 0 */
            if (bc < 0) bc = 0;
            return imul(g, ip(bc)).hi;
        }
    }
    fprintf(stderr, "Gam_ub: bracket failed c=%g Ulo=%g\n", c, Ulo); exit(9);
}

/* rigorous bound for the current node at mu (children must have been solved at mu in float):
   every pattern compatible with the node satisfies
     Phi2_P <= sup_{U >= Ulo} g(U) (mu U + sum_undecided f*_e(mu) + sum_present fpres_e(mu)). */
static double bound_at(StateP *P, double mu) {
    double C = 0, Ulo = 0;
    for (int i = 0; i < P->nc; i++) {
        Child *ch = &P->ch[i]; if (ch->n == 0) continue;   /* f == 0: contributes 0 (absent dominates) */
        double und = P->m[i] - P->pc[i] - P->ac[i];
        if (und == 0 && P->pc[i] == 0) continue;
        double alo; double fp = fpres_ub(ch, mu, &alo);
        double fs = fp > 0 ? fp : 0.0;               /* f*_c = max(0, ...) for undecided copies */
        if (und > 0) C = up(C + imul(ip(und), ip(fs)).hi);
        if (P->pc[i]) { C = up(C + imul(ip((double)P->pc[i]), ip(fp)).hi); Ulo = dn(Ulo + dn(P->pc[i] * alo)); }
    }
    if (Ulo < 0) Ulo = 0;
    double c = idiv(ip(C), ip(mu)).hi;
    return imul(ip(mu), ip(Gam_ub(c, Ulo))).hi;
}

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

/* one node: optimise mu in float, then rigorous bound at that mu */
static double node_bound(StateP *P, double x0, double *Dout, double *prim, double *muo) {
    double mu;
    *Dout = optimise_mu(P, x0, &mu, prim);
    double hv; Dval(P, mu, &hv);
    *muo = mu;
    return bound_at(P, mu);
}

/* branch and bound over presence patterns.  Returns 1 if every pattern below the node is
   certified <= thr.  *maxacc = max over accepted node bounds (a rigorous upper bound of the
   sup over the node's patterns when it returns 1); *maxleaf = max rigorous bound over failing leaves. */
static long bb_nodes;
static int bb(StateP *P, double x0, double thr, double *maxacc, double *maxleaf, double *primbest) {
    double D, prim, mu;
    double B = node_bound(P, x0, &D, &prim, &mu);
    bb_nodes++;
    if (prim > *primbest) *primbest = prim;
    if (B <= thr) { if (B > *maxacc) *maxacc = B; return 1; }
    /* pick an undecided child (with n > 0): the one whose present optimum is closest to 0 */
    int bi = -1; double bs = INFINITY;
    for (int i = 0; i < P->nc; i++) {
        Child *ch = &P->ch[i]; if (ch->n == 0) continue;
        int und = (int)P->m[i] - P->pc[i] - P->ac[i]; if (und <= 0) continue;
        double sc = fabs(ch->val) / (mu * af_child(ch) + 1e-300);
        if (sc < bs) { bs = sc; bi = i; }
    }
    if (bi < 0) { if (B > *maxleaf) *maxleaf = B; return 0; }   /* leaf: exact up to rounding */
    int und = (int)P->m[bi] - P->pc[bi] - P->ac[bi];
    int ok = 1;
    for (int k = 0; k <= und; k++) {                /* k more present, und-k more absent */
        P->pc[bi] += k; P->ac[bi] += und - k;
        double sv = opt_step0; opt_step0 = 0.05;
        ok &= bb(P, log(mu), thr, maxacc, maxleaf, primbest);
        opt_step0 = sv;
        P->pc[bi] -= k; P->ac[bi] -= und - k;
    }
    return ok;
}

/* full per-state evaluation.  thr: certification threshold (use -1 to enumerate all patterns,
   which then yields the pattern-exact rigorous value in *Bex).  Returns 1 if certified. */
static int eval_state(uint64_t s, const double *z, double x0, double thr,
                      double *Dout, double *prim, double *B1, double *Bcert, double *Bex, double *muo) {
    static StateP P;
    build_state(&P, s, z);
    *Dout = *prim = *B1 = *Bcert = *Bex = *muo = 0;
    if (!any_positive(&P)) return 0 <= thr;          /* Phi2_s = 0 exactly */
    *B1 = node_bound(&P, x0, Dout, prim, muo);       /* plain Lemma D2 (single mu) */
    if (*B1 <= thr) { *Bcert = *B1; return 1; }
    double maxacc = 0, maxleaf = 0, pb = *prim;
    int ok = bb(&P, log(*muo), thr, &maxacc, &maxleaf, &pb);
    *prim = pb;
    *Bcert = ok ? maxacc : NAN;
    *Bex = fmax(maxacc, maxleaf);
    return ok;
}

static double default_x0(const double *z, uint64_t s) {
    double zm = 0;
    for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) { uint64_t c = col[e];
        for (uint64_t e2 = rowp[c]; e2 < rowp[c + 1]; e2++) if (z[col[e2]] > zm) zm = z[col[e2]]; }
    return log(zm > 0 ? 0.3 * zm : 1.0);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: see header\n"); return 1; }
    /* strip the option  -lo PLO QLO  (lam_lo for Theorem W2-I) from argv */
    { int j = 1;
      for (int i = 1; i < argc; i++) {
          if (!strcmp(argv[i], "-lo") && i + 2 < argc) { PLO = atol(argv[i + 1]); QLO = atol(argv[i + 2]); i += 2; continue; }
          argv[j++] = argv[i];
      }
      argc = j; argv[argc] = NULL; }
    if (fegetround() != FE_TONEAREST) { fprintf(stderr, "need round-to-nearest\n"); return 1; }
    double t0 = now();
    const double theta = 1.0 - ldexp(1.0, -20);

    if (!strcmp(argv[1], "selftest")) {
        srand(1); double worst = 0; long bad = 0;
        for (int i = 0; i < 2000000; i++) {
            double x = ((double)rand() / RAND_MAX - 0.5) * 60;
            I e = iexp1(x); double ref = exp(x);
            if (!(e.lo <= ref && ref <= e.hi)) bad++;
            double w = (e.hi - e.lo) / ref; if (w > worst) worst = w;
            double y = exp(((double)rand() / RAND_MAX - 0.5) * 60);
            I l = ilog1(y); double rl = log(y);
            if (!(l.lo <= rl && rl <= l.hi)) bad++;
        }
        printf("selftest: libm outside enclosure %ld times (libm is not exact; should be 0 or tiny), max rel width exp %.3g\n", bad, worst);
        return 0;
    }


    if (!strcmp(argv[1], "encl")) {   /* read doubles (hex) from stdin, print exp and log enclosures */
        char buf[256];
        while (fgets(buf, sizeof buf, stdin)) { double x = strtod(buf, NULL);
            I e = iexp1(x); I l = ilog1(fabs(x) + 1e-300 > 1e-300 ? fabs(x) : 1.0);
            printf("%a %a %a %a %a\n", x, e.lo, e.hi, l.lo, l.hi); }
        return 0;
    }

    if (!strcmp(argv[1], "debug") && argc >= 7) {   /* debug one state */
        load_dump(argv[2]); setup_lambda(atol(argv[4]), atol(argv[5]));
        size_t zl; const double *z = map_file(argv[3], &zl);
        uint64_t s = atol(argv[6]);
        static StateP P; build_state(&P, s, z);
        double mu, prim; double D = optimise_mu(&P, default_x0(z, s), &mu, &prim);
        double hv; Dval(&P, mu, &hv);
        printf("state %lu z %.12g D %.12g prim %.12g mu %.12g h %.3g\n", (unsigned long)s, z[s], D, prim, mu, hv);
        for (int i = 0; i < P.nc; i++) { Child *c = &P.ch[i];
            double A = A_ub(c, c->nuopt);
            printf(" child m=%g n=%d deg=%d V1=%.10g nu0=%.10g W=%.10g  A_ub=%.10g (W-nuV=%.10g) fstar=%.10g ub=%.10g\n",
              P.m[i], c->n, c->deg, c->Vopt, c->nuopt, c->Wopt, A, c->Wopt - c->nuopt*c->Vopt, c->fstar, ({double al; fpres_ub(c, mu, &al);}));
            for (int k = 0; k < c->n; k++) { double r = c->nuopt / c->z[k]; printf("   z=%.6g r=%.6g Hub=%.10g\n", c->z[k], r, H_ub(r)); }
        }
        printf("bound %.12g\n", bound_at(&P, mu));
        return 0;
    }

    if (!strcmp(argv[1], "testHG") && argc >= 4) {  /* stdin: "H r" or "G c Ulo"; prints bound in hex */
        setup_lambda(atol(argv[2]), atol(argv[3]));
        char kind[8]; double a, b;
        while (scanf("%7s", kind) == 1) {
            if (kind[0] == 'H') { if (scanf("%la", &a) != 1) break; printf("%a\n", H_ub(a)); }
            else { if (scanf("%la %la", &a, &b) != 2) break; printf("%a\n", Gam_ub(a, b)); }
        }
        return 0;
    }
    if (!strcmp(argv[1], "check") && argc >= 6) {
        load_dump(argv[2]);
        long p = atol(argv[4]), q = atol(argv[5]);
        setup_lambda(p, q);
        size_t zl; const double *z = map_file(argv[3], &zl);
        if (zl != 8 * nst) { fprintf(stderr, "z size %zu != %lu\n", zl, (unsigned long)(8 * nst)); return 1; }
        const double *lmu = NULL;
        int verbose = 0;
        for (int i = 6; i < argc; i++) {
            if (!strcmp(argv[i], "-v")) verbose = 1;
            else { size_t ll; lmu = map_file(argv[i], &ll); if (ll != 8 * nst) { fprintf(stderr, "lmu size\n"); return 1; } }
        }
        printf("lam_hi = %ld/%ld  LAM=[%.17g,%.17g]  L=[%.17g,%.17g]  theta=1-2^-20  hint=%s\n", p, q, LAM.lo, LAM.hi, LL.lo, LL.hi, lmu ? "yes" : "no");
        if (PLO > 0) printf("lam_lo = %ld/%ld  LAMLO=[%.17g,%.17g]  (Theorem W2-I, interval mode)\n", PLO, QLO, LAMLO.lo, LAMLO.hi);
        else printf("plain W2 at lam_hi (lam_lo = lam_hi)\n");
        printf("per child degree n: rigorous a_n lower bound | rigorous V_end upper bound | n*L.hi\n");
        for (int n = 1; n < DROOT; n++) printf("  n=%2d  a_lo=%.17g  Vend_ub=%.17g  nL=%.17g\n", n, alo_rig[n], VEND_UB[n], up(n * LL.hi));
        /* every z must be finite and >= 0; z_s > 0 at every condition state (positive degree, not the root) */
        long badz = 0;
        for (uint64_t s = 0; s < nst; s++) if (!(z[s] >= 0) || !isfinite(z[s])) badz++;
        long ncond = 0, nfail = 0, nzero = 0, nallzero = 0, nretry = 0;
        double maxr = 0, maxD = 0, maxgap = 0, maxdual = 0; uint64_t argmax = 0, argdual = 0;
        double ratio_hist[8] = {0};
        /* lead's addition (2026-12-13): W2SHARD=i/n checks only states [i*nst/n, (i+1)*nst/n) so that n single-thread
         * processes can split a large automaton; the certificate holds iff every shard passes (badz is global). */
        uint64_t s_lo = 0, s_hi = nst; { const char *sh = getenv("W2SHARD"); if (sh) { unsigned si, sn;
            if (sscanf(sh, "%u/%u", &si, &sn) != 2 || sn == 0 || si >= sn) { fprintf(stderr, "bad W2SHARD\n"); return 1; }
            s_lo = (uint64_t)((unsigned __int128)nst * si / sn); s_hi = (uint64_t)((unsigned __int128)nst * (si + 1) / sn);
            printf("SHARD %u/%u: states [%lu, %lu) of %lu\n", si, sn, (unsigned long)s_lo, (unsigned long)s_hi, (unsigned long)nst); } }
        for (uint64_t s = s_lo; s < s_hi; s++) {
            int d = dg[s];
            if (!is_cond(s)) continue;
            ncond++;
            if (!(z[s] > 0) || !isfinite(z[s])) { nfail++; nzero++; continue; }
            double x0 = lmu && isfinite(lmu[s]) ? lmu[s] : default_x0(z, s);
            opt_step0 = (lmu && isfinite(lmu[s])) ? 0.02 : 1.0;
            double rhs = dn(theta * z[s]);                  /* <= theta z_s */
            double D, prim, B1, Bc, Bex, mu;
            int ok = eval_state(s, z, x0, rhs, &D, &prim, &B1, &Bc, &Bex, &mu);
            if (B1 == 0 && D == 0) nallzero++;
            if (B1 > rhs) nretry++;                          /* needed the pattern branch-and-bound */
            double B = ok ? Bc : Bex;
            if (!ok) { nfail++; if (verbose && nfail < 50) printf("FAIL state %lu deg %d z %.17g exact-pattern bound %.17g ratio %.12f floatD %.17g primal %.17g\n", (unsigned long)s, d, z[s], Bex, Bex / z[s], D, prim); }
            double r = B / z[s];
            if (r > maxr) { maxr = r; argmax = s; }
            if (D / z[s] > maxD) maxD = D / z[s];
            if (D > 0) { double gap = (B1 - D) / D; if (gap > maxgap) maxgap = gap;
                         double dg2 = (D - prim) / D; if (dg2 > maxdual) { maxdual = dg2; argdual = s; } }
            int hb = r < 0.99 ? 0 : r < 0.999 ? 1 : r < 0.9999 ? 2 : r < 0.99999 ? 3 : r < theta ? 4 : 5;
            ratio_hist[hb]++;
            if (verbose && ncond % 500000 == 0) { printf("  .. %ld states, %.0f s\n", ncond, now() - t0); fflush(stdout); }
        }
        printf("condition states %ld  fails %ld  (z<=0 or nonfinite at condition state: %ld; nonfinite/negative z anywhere: %ld)  Phi2=0 exactly: %ld  states needing pattern B&B %ld (nodes %ld)\n",
               ncond, nfail, nzero, badz, nallzero, nretry, bb_nodes);
        printf("max rigorous ratio bound/z_s = %.12f at state %lu ; max float single-mu dual ratio = %.12f ; max rel (rigorous-float)/float (single mu) = %.3g\n",
               maxr, (unsigned long)argmax, maxD, maxgap);
        printf("max float (single-mu dual - best primal feasible)/dual = %.3g at state %lu\n", maxdual, (unsigned long)argdual);
        printf("ratio histogram: <.99 %.0f | <.999 %.0f | <.9999 %.0f | <.99999 %.0f | <theta %.0f | >=theta %.0f\n",
               ratio_hist[0], ratio_hist[1], ratio_hist[2], ratio_hist[3], ratio_hist[4], ratio_hist[5]);
        int pass = (nfail == 0 && badz == 0);
        printf("VERDICT %s   runtime %.1f s\n", pass ? "PASS" : "FAIL", now() - t0);
        return pass ? 0 : 3;
    }

    if (!strcmp(argv[1], "eval") && argc >= 8) {
        load_dump(argv[2]);
        setup_lambda(atol(argv[4]), atol(argv[5]));
        size_t zl; const double *z = map_file(argv[3], &zl);
        FILE *fl = fopen(argv[6], "r"), *fo = fopen(argv[7], "w");
        unsigned long s;
        while (fscanf(fl, "%lu", &s) == 1) {
            double D, prim, B1, Bc, Bex, mu;
            eval_state(s, z, default_x0(z, s), -1.0, &D, &prim, &B1, &Bc, &Bex, &mu);
            /* columns: s z floatD(single mu) primal rigorous-single-mu rigorous-pattern-exact mu */
            fprintf(fo, "%lu %.17g %.17g %.17g %.17g %.17g %.17g\n", s, z[s], D, prim, B1, Bex, mu);
        }
        fclose(fo);
        printf("eval done %.1f s\n", now() - t0);
        return 0;
    }

    if (!strcmp(argv[1], "iter") && argc >= 7) {
        load_dump(argv[2]);
        setup_lambda(atol(argv[3]), atol(argv[4]));
        int nit = atoi(argv[5]);
        int exact = argc >= 8 && !strcmp(argv[7], "-exact"); long nexact = 0;
        double *z = malloc(8 * nst), *y = malloc(8 * nst), *xm = malloc(8 * nst);
        for (uint64_t s = 0; s < nst; s++) { z[s] = is_cond(s) ? 1.0 : 0.0; xm[s] = NAN; }
        double rmax = 0;
        for (int it = 0; it <= nit; it++) {
            double rmin = 1e300; rmax = 0;
            for (uint64_t s = 0; s < nst; s++) {
                y[s] = 0;
                if (!is_cond(s)) continue;
                static StateP P; build_state(&P, s, z);
                if (!any_positive(&P)) continue;
                double mu, prim;
                double x0 = isfinite(xm[s]) ? xm[s] : default_x0(z, s);
                y[s] = optimise_mu(&P, x0, &mu, &prim);
                xm[s] = log(mu);
                if (exact && y[s] - prim > 1e-11 * y[s]) {   /* kink: use the pattern-exact value */
                    double D, pr, B1, Bc, Bex, mu2;
                    eval_state(s, z, xm[s], -1.0, &D, &pr, &B1, &Bc, &Bex, &mu2);
                    y[s] = Bex; nexact++;
                }
                double r = y[s] / z[s]; if (r > rmax) rmax = r; if (r < rmin) rmin = r;
            }
            if (it % 5 == 0 || it == nit) { printf("it %d CW-upper %.10f  min-ratio %.10f  exact-evals %ld (%.0f s)\n", it, rmax, rmin, nexact, now() - t0); fflush(stdout); }
            if (it == nit) break;
            double zmx = 0;
            for (uint64_t s = 0; s < nst; s++) if (is_cond(s)) { z[s] = 0.5 * z[s] + 0.5 * y[s] / rmax; if (z[s] > zmx) zmx = z[s]; }
            for (uint64_t s = 0; s < nst; s++) if (is_cond(s)) { z[s] /= zmx; if (z[s] < 0x1p-24) z[s] = 0x1p-24; }
        }
        FILE *f = fopen(argv[6], "wb"); fwrite(z, 8, nst, f); fclose(f);
        char fn[4096]; snprintf(fn, sizeof fn, "%s.lmu", argv[6]);
        f = fopen(fn, "wb"); fwrite(xm, 8, nst, f); fclose(f);
        printf("wrote %s (+.lmu)  CW-upper(last) %.10f  runtime %.1f s\n", argv[6], rmax, now() - t0);
        return 0;
    }
    fprintf(stderr, "usage: see header\n"); return 1;
}
