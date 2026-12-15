/* w2cert.c -- exact checker for the TWO-LEVEL sup-potential criterion (Theorem W2, Lemma D2,
 * notes/sup-potential-z3.md §5).  Lead's checker, 2026-12-13.  (The independent checker
 * src/indep_w2/w2check.c was written separately and was not used here.)
 *
 * Build: gcc -O2 -fopenmp -fno-fast-math -ffp-contract=off -o w2cert w2cert.c -lm
 * Usage: OMP_NUM_THREADS=4 ./w2cert DUMP Z LMU HTAB TUVTAB P Q [maxstates]
 *   (lambda = P/Q; the tables must carry lam_hi = the double just above-or-equal P/Q)
 *   DUMP   automaton (u64 nst, u64 ntr, u64 rowp[nst+1], u32 col[ntr], u8 mul[ntr])
 *   Z      doubles, one per state (the certificate vector, checked exactly as given)
 *   LMU    doubles, log mu per state (a hint only; any mu > 0 is valid)
 *   HTAB   H / Gamma upper tables in the format of src/indep_w/tables.py (refereed 2026-12-12)
 *   TUVTAB t(V) upper / u(V) lower tables from tuv_tables.py (same lambda)
 *
 * MATHEMATICS.  For a condition state s (non-root, deg 1..5) and any mu > 0 (Lemma D2):
 *     Phi2_s(z) <= mu * Gam(C/mu),   C = sum_{e in E(s)} f*_{c(e)}(mu)   (multiset: copies counted),
 *     f*_c(mu) = max(0, sup_{V in [0, deg(c) L]} ( t(V) W_c(V) - mu u(V) )),
 *   t(V) = G(lam e^{-V}), u(V) = log(1 + lam e^{-V}) (both decreasing in V), plus the absent option 0.
 *   For any nu >= 0:  W_c(V) <= A + nu V,  A >= sum_{e'} z_{e'} H(nu/z_{e'})   (Lagrangian; z = 0 terms
 *   contribute sup_v(-nu v) = 0).  A + nu V is nondecreasing in V.  On a cell V in [Va, Vb]:
 *     t(V)(A + nu V) - mu u(V) <= t(Va)(A + nu Vb) - mu u(Vb)      (monotone bounds)
 *   so the max over the cells of any partition of [0, V_N'] (V_N' >= deg(c) L) bounds f*_c(mu) - absent.
 *   The partition is refined best-first (branch and bound); the returned value is the largest cell bound
 *   of the final partition, hence a valid upper bound whatever the refinement does.
 *   nu and mu are chosen by floating-point heuristics; they affect tightness only.
 * ROUNDING.  Every +,-,*,/ is done in round-to-nearest and then stepped one ulp outward (up()/dn(), bit
 * manipulation, no fesetround -- the same device as iwcheck.c, refereed).  Grid points V_i = i 2^-S are
 * exact doubles.  Table entries are outward-rounded arb values.  Quantities rounded down are only ever
 * subtracted or used as lower bounds of H's argument (H nonincreasing).  Final test:
 *     up(mu * Gam_up(up(C/mu))) <= dn(theta * z_s),   theta = 1 - 2^-20 (exact).
 * A state where every child c has W_c == 0 (deg c = 0 or all grandchildren with z = 0) has Phi2_s = 0.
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

static uint64_t nst, ntr; static const uint64_t *rowp; static const uint32_t *col; static const uint8_t *mul;
static const double *z, *lmu; static uint8_t *dg;
static double *HT, *GT; static long NH, NG; static double sqrtG_up, lam_hi;
static const double *TT, *UU, *THI, *TLO, *UL, *UH; static long NTUV; static double SCL, Llo, Lhi, lamf;
static double DLR = 0, L0hi = 0; static int INTERVAL = 0, ROOTDEG = 0;   /* interval version (notes/two-level-zd-interval.md) */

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
    if (r >= 128.0) return up(0.25 / r);
    double x = r * 8192.0; long i = (long)x; double w = x - (double)i;
    double d = up(HT[i] - HT[i + 1]); double om = up(1.0 - w);
    return up(HT[i + 1] + up(d * om));
}
/* Gamma upper bound for true argument <= c */
static inline double Gam_up(double c) {
    double x = c * 65536.0;
    if (x >= (double)(NG - 1)) return up(sqrtG_up * c);
    long i = (long)x; double w = x - (double)i;
    double d = up(GT[i + 1] - GT[i]); return up(GT[i] + up(d * w));
}

#define MAXD 12
typedef struct { int n; double zz[MAXD], mm[MAXD]; int dc; } Kid;   /* grandchildren with z > 0; dc = deg(c) */

static inline void kid_prep(Kid *k, uint32_t c) {
    k->n = 0; k->dc = dg[c];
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
    double m = up(plo * dlo), x;
    x = up(plo * dhi); if (x > m) m = x;
    x = up(phi * dlo); if (x > m) m = x;
    x = up(phi * dhi); if (x > m) m = x;
    return up(psi + m);
}
static double kid_fstar(const Kid *k, double mu, double nu_unused, long *nodes) {
    (void)nu_unused;
    if (k->n == 0) return 0.0;                            /* W_c == 0  =>  f_c == 0 */
    double lzmin = 1e300, lzmax = -1e300;
    for (int j = 0; j < k->n; j++) { double l = log(k->zz[j]); if (l < lzmin) lzmin = l; if (l > lzmax) lzmax = l; }
    /* float: minimise the convex dual D(nu) = sup_u psi_nu by bisection on log nu using
     * D'(nu) = t* (V* - Vtan(nu)), Vtan(nu) = -A'(nu) = tangency point of nu. */
    /* domain u in [u(deg(c) L), L]; rigorous left end: U_lo at the grid point Nd >= deg(c) L 2^S */
    double Vend = up((double)k->dc * Lhi);
    if (INTERVAL) { double v2 = up(up((double)k->dc * L0hi) + DLR); if (v2 > Vend) Vend = v2; }   /* V_end(c) >= max(nL, log(lam_hi/lam_lo) + n log(1+lam_lo)) */
    double dLs = up(Vend * SCL);
    long Nd = (long)ceil(dLs); if (Nd > NTUV) { fprintf(stderr, "tuv table too short\n"); exit(2); }
    double umin = UL[Nd];
    double a = lzmin - 12, b = lzmax + 6, Vs;
    for (int it = 0; it < 56; it++) {
        double m = 0.5 * (a + b), nu = exp(m), Vt, Wt; kid_VW(k, nu, &Vt, &Wt);
        psi_max(A_fl(k, nu), nu, mu, umin, &Vs);
        if (Vs > Vt) b = m; else a = m;      /* D'(nu) = t* (V* - Vtan(nu)) >= 0  =>  minimiser lies left */
        (*nodes)++;
    }
    double nu = exp(0.5 * (a + b));
    /* also try nu = 0 (plateau) and take the smaller rigorous bound */
    double best = 1e300;
    for (int pass = 0; pass < 2; pass++) {
        double nn = pass ? 0.0 : nu;
        double Ap = A_up(k, nn), Af = pass ? Ap : A_fl(k, nn);
        double Vstar; psi_max(Af, nn, mu, umin, &Vstar);
        double uc = log1p(lamf * exp(-Vstar));
        long ia = (long)floor(Vstar * SCL); if (ia < 0) ia = 0; if (ia > NTUV - 1) ia = NTUV - 1;
        long ib = ia + 1;
        /* u_ib <= u_ia; left part [0, uc] uses the line at ib (u_ib <= uc), right part [uc, Lhi] the line at ia */
        double B = line_up(Ap, nn, mu, ib, umin), x;
        x = line_up(Ap, nn, mu, ib, uc); if (x > B) B = x;
        double B2 = line_up(Ap, nn, mu, ia, uc); x = line_up(Ap, nn, mu, ia, Lhi); if (x > B2) B2 = x;
        if (B2 > B) B = B2;
        if (getenv("W2DBG2")) fprintf(stderr, "    pass %d nu %.9g Ap %.9g Af %.9g V* %.9g uc %.9g ia %ld B %.9g\n", pass, nn, Ap, Af, Vstar, uc, ia, B);
        if (B < best) best = B;
    }
    return best > 0 ? best : 0.0;
}

/* rigorous bound for state s at mu; zeroflag set if every child has W == 0 */
static double state_bound(uint64_t s, double mu, int *zeroflag, long *nodes) {
    double C = 0.0; int allzero = 1;
    for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) {
        Kid k; kid_prep(&k, col[e]); if (k.n == 0) continue;
        allzero = 0;
        double nu = kid_nu(&k, mu);
        double f = kid_fstar(&k, mu, nu, nodes);
        if (getenv("W2DBG")) fprintf(stderr, "  s %lu child %u n %d dc %d mu %.6g nu %.6g f* %.12g\n", (unsigned long)s, col[e], k.n, k.dc, mu, nu, f);
        C = up(C + up((double)mul[e] * f));
    }
    *zeroflag = allzero;
    if (allzero) return 0.0;
    return up(mu * Gam_up(up(C / mu)));
}

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage: w2cert DUMP Z LMU HTAB TUVTAB P Q [maxstates]\n"); return 1; }
    size_t len; const uint8_t *p = map_file(argv[1], &len);
    memcpy(&nst, p, 8); memcpy(&ntr, p + 8, 8);
    if (len != 16 + 8 * (nst + 1) + 4 * ntr + ntr) { fprintf(stderr, "dump size\n"); return 1; }
    rowp = (const uint64_t *)(p + 16); col = (const uint32_t *)(p + 16 + 8 * (nst + 1)); mul = p + 16 + 8 * (nst + 1) + 4 * ntr;
    size_t lz; z = map_file(argv[2], &lz); if (lz != 8 * nst) { fprintf(stderr, "z size\n"); return 1; }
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
    if (tu[5] != 5.0 || lu != 8 * (8 + 4 * (NTUV + 1))) { fprintf(stderr, "bad tuv table (need format 5 from tuv_tables_zd.py)\n"); return 1; }
    DLR = tu[6]; L0hi = tu[7]; INTERVAL = (DLR > 0 || L0hi > 0);
    if (!(DLR >= 0 && L0hi >= 0 && isfinite(DLR) && isfinite(L0hi))) { fprintf(stderr, "bad interval header\n"); return 1; }
    TT = tu + 8; TLO = tu + 8 + (NTUV + 1); UU = tu + 8 + 2 * (NTUV + 1); UH = tu + 8 + 3 * (NTUV + 1); THI = TT; UL = UU; lamf = lam_hi;
    /* the tables carry lambda_hi; lam is P/Q of the table generators (same P/Q checked by the header) */
    {   /* lambda = P/Q: lam_hi must be the smallest double >= P/Q (sign of fma is exact) */
        double P = strtod(argv[6], 0), Q = strtod(argv[7], 0);
        if (!(P > 0 && Q > 0) || P != floor(P) || Q != floor(Q) || P > 1e15 || Q > 1e15) { fprintf(stderr, "bad P Q\n"); return 1; }
        if (!(fma(lam_hi, Q, -P) >= 0) || !(fma(nextafter(lam_hi, 0), Q, -P) < 0)) { fprintf(stderr, "lam_hi %.17g is not up(P/Q)\n", lam_hi); return 1; }
    }
    uint64_t lim = argc > 8 ? strtoull(argv[8], 0, 10) : nst;
    if (lim > nst) lim = nst;
    /* W2Z_RANGE="LO HI" (2026-12-13): check only the states s in [LO, HI) so a long run can be split into
       checkpointed parts.  A part's PASS is a certificate only together with parts covering [0, nst). */
    uint64_t lo0 = 0; const char *rg = getenv("W2Z_RANGE");
    if (rg) { unsigned long long a, b; if (sscanf(rg, "%llu %llu", &a, &b) != 2 || a > b) { fprintf(stderr, "bad W2Z_RANGE\n"); return 1; }
              lo0 = a; if (b < lim) lim = b; if (lo0 > lim) lo0 = lim; }

    /* structure */
    dg = malloc(nst); long roots = 0, bad = 0;
    if (rowp[0] != 0 || rowp[nst] != ntr) { fprintf(stderr, "rowp ends\n"); return 1; }   /* before any col/mul read */
    for (uint64_t s = 0; s < nst; s++) { if (rowp[s + 1] < rowp[s] || rowp[s + 1] > ntr || rowp[s + 1] - rowp[s] > MAXD) { fprintf(stderr, "bad row %lu\n", (unsigned long)s); return 1; }
        int d = 0; for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) { d += mul[e]; if (mul[e] == 0 || col[e] >= nst) bad++; }
        if (d > MAXD) { fprintf(stderr, "degree > %d\n", MAXD); return 1; } dg[s] = d; if (d > ROOTDEG) ROOTDEG = d; }
    for (uint64_t s = 0; s < nst; s++) if (dg[s] == ROOTDEG) roots++;
    if (roots != 1) { fprintf(stderr, "expected one root state of maximal degree %d, found %ld\n", ROOTDEG, roots); return 1; }
    for (uint64_t e = 0; e < ntr; e++) if (dg[col[e]] == ROOTDEG) bad++;
    long badz = 0; for (uint64_t s = 0; s < nst; s++) { if (!isfinite(z[s]) || z[s] < 0) badz++; if (dg[s] > 0 && dg[s] < ROOTDEG && !(z[s] > 0)) badz++; }
    printf("dump %s: states %lu transitions %lu roots %ld bad-edges(incl. into roots) %ld bad-z %ld\n", argv[1], (unsigned long)nst, (unsigned long)ntr, roots, bad, badz);
    printf("root degree %d; interval: %s (log(lam_hi/lam_lo) <= %.17g, log(1+lam_lo) <= %.17g)\n", ROOTDEG, INTERVAL ? "yes" : "no", DLR, L0hi);
    printf("lambda_hi %.17g L [%.17g, %.17g] grid 2^-%d (%ld points) theta = 1-2^-20\n", lam_hi, Llo, Lhi, (int)tu[3], NTUV);
    if (bad || badz) { printf("VERDICT FAIL (structure)\n"); return 2; }
    const double theta = 1.0 - ldexp(1.0, -20);

    long nfail = 0, ncond = 0, nzero = 0, nretry = 0, nodes = 0; double maxr = 0; uint64_t argmax = 0;
    long hist[6] = {0};
    double t0 = omp_get_wtime();
#pragma omp parallel for schedule(dynamic, 4096) reduction(+:nfail, ncond, nzero, nretry, nodes)
    for (uint64_t s = lo0; s < lim; s++) {
        if (dg[s] == 0 || dg[s] == ROOTDEG) continue;
        ncond++;
        double zs = z[s], thr = dnpos(theta * zs);
        double mu = exp(lmu[s]); if (!(mu > 0) || !isfinite(mu)) mu = zs;
        int zf; long nd = 0; double B = state_bound(s, mu, &zf, &nd);
        if (zf) { nzero++; nodes += nd; continue; }
        if (!(B <= thr)) {                                  /* retry: golden search over log mu, rigorous each time */
            nretry++;
            double a = log(mu) - 3, b = log(mu) + 3; const double gr = 0.6180339887498949;
            double x1 = b - gr * (b - a), x2 = a + gr * (b - a);
            double f1 = state_bound(s, exp(x1), &zf, &nd), f2 = state_bound(s, exp(x2), &zf, &nd);
            if (f1 < B) B = f1;
            if (f2 < B) B = f2;
            for (int it = 0; it < 40 && !(B <= thr); it++) {
                if (f1 <= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a); f1 = state_bound(s, exp(x1), &zf, &nd); if (f1 < B) B = f1; }
                else          { a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a); f2 = state_bound(s, exp(x2), &zf, &nd); if (f2 < B) B = f2; }
            }
        }
        nodes += nd;
        double r = B / zs; if (isnan(r)) r = INFINITY;      /* a NaN bound counts as the worst ratio */
        if (!(B <= thr)) nfail++;
        int hb = r < 0.99 ? 0 : r < 0.999 ? 1 : r < 0.9999 ? 2 : r < 0.99999 ? 3 : (B <= thr) ? 4 : 5;
#pragma omp atomic
        hist[hb]++;
        if (r > maxr) {
#pragma omp critical
            { if (r > maxr) { maxr = r; argmax = s; } }
        }
        if (omp_get_thread_num() == 0 && (s & 0xFFFFF) == 0) { fprintf(stderr, "  .. state %lu, %.0f s\n", (unsigned long)s, omp_get_wtime() - t0); }
    }
    printf("condition states %ld  Phi2 = 0 exactly %ld  mu-retries %ld  B&B nodes %ld\n", ncond, nzero, nretry, nodes);
    printf("ratio histogram: <.99 %ld | <.999 %ld | <.9999 %ld | <.99999 %ld | <=theta %ld | FAIL %ld\n", hist[0], hist[1], hist[2], hist[3], hist[4], hist[5]);
    printf("max rigorous bound/z_s = %.12f at state %lu\n", maxr, (unsigned long)argmax);
    if (rg) printf("state range [%lu, %lu) of %lu\n", (unsigned long)lo0, (unsigned long)lim, (unsigned long)nst);
    printf("VERDICT %s  failing states %ld  (wall %.1f s)\n", nfail ? "FAIL" : rg ? "RANGE-PASS (certificate only with parts covering all states)" : lim < nst ? "PARTIAL (maxstates set; not a certificate)" : "PASS", nfail, omp_get_wtime() - t0);
    return nfail ? 2 : 0;
}
