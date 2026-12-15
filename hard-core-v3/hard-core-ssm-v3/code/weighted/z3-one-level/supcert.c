/* supcert.c -- exact per-state checker of the Theorem W certificate through Lemma D (notes/sup-potential-z3.md),
 * hard-core Z^3 push, 2026-12-12.
 *
 *   Check, for every non-root state s of positive degree:  mu_s * Gamma( (1/mu_s) sum_e m_e z_c H(mu_s/z_c) ) <= theta z_s
 *   which by Lemma D gives Phi_s(z) <= theta z_s, i.e. the hypothesis of Theorem W (with the INTEGER vector Z below).
 *
 * Usage:  supcert DUMP ZFILE LMUFILE TABLES [-k K] [-f] [-s] [-r 0|1] [-R x] [-o OUT]
 *   DUMP    automaton (CSR: u64 nst, u64 ntr, u64 rowp[nst+1], u32 col[ntr], u8 mul[ntr])
 *   ZFILE   z (doubles, one per state), LMUFILE  log(mu) per state (doubles), e.g. from linf_eig
 *   TABLES  output of supcert_tables.py (lambda = P/Q is read from it)
 *   -k K    theta = 1 - 2^-K (default K = 20, 1 <= K <= 24)
 *   -f      also compute the same bound in doubles ("float dual") and the float primal value of Phi_s
 *           (linf_eig's Lagrange parametrisation + golden section) for comparison
 *   -r 0    disable mu-refinement (default 1: if a state fails with mu from LMUFILE, mu is re-chosen by a float
 *           golden-section minimisation of the float dual bound and the state is re-checked EXACTLY; any mu > 0 is
 *           valid in Lemma D, so this does not affect rigour)
 *   -s      step lookup instead of chords (H at the grid point <= r, Gamma at the grid point >= C); valid but
 *           looser, for comparison only
 *   -R x    also refine mu (as for -r) on passing states whose ratio exceeds x (default 1: failures only);
 *           only tightens the reported max ratio
 *   -o OUT  per-state doubles [rig_bound, float_dual, float_primal] in the units of ZFILE (NaN where not checked)
 * Build:  gcc -O2 -fopenmp -o supcert supcert.c -lm      Run: OMP_NUM_THREADS=2 ./supcert ...
 *
 * ---------------------------------------------------------------------------------------------------- rigour
 * The certificate vector.  Let zmax = max z over all states, zmax < 2^e (frexp).  Z_s = rint(ldexp(z_s, 48-e)), an
 * integer in [0, 2^48].  This conversion is deterministic but need not be "exact": Theorem W is applied to the
 * vector Z (equivalently Z * 2^(e-48)), which is the vector that is checked on both sides of every inequality.
 * Homogeneity: Phi_s(alpha z) = alpha Phi_s(z), so the scale is irrelevant.  Theorem W needs Z >= 0, Z_s > 0 for
 * every non-root state of positive degree (checked; FAIL otherwise), and transitions never targeting root states
 * (checked; FAIL otherwise).  Root states: deg == 6 (no condition).  deg > 6: FAIL (cannot occur on Z^3).
 * mu_s.  M_s = max(1, rint(ldexp(exp(lmu_s), 48-e))) is an integer, mu_s = M_s in the units of Z.  Any mu > 0 is
 * admissible in Lemma D; libm's exp only affects tightness, not validity.
 * H.  r_e = mu/Z_c = M/Z_c.  R_e = floor(M 2^40 / Z_c) (exact u128 division), so R_e/2^40 <= r_e and, H being
 * nonincreasing, H(r_e) <= H(R_e/2^40).  If Z_c = 0 the term is 0 (H(inf) = 0, as in the note).
 *   R_e < R_last: binary search R_i <= R_e < R_{i+1}; the chord of the table at R_e is an upper bound (H convex,
 *     table entries Hv >= 2^48 H at the grid points); we use Hv_i - floor((Hv_i - Hv_{i+1})(R_e - R_i)/(R_{i+1}-R_i))
 *     which is >= the exact chord value.
 *   R_e >= R_last: H <= min(Hv_last, 1/(4 r)) <= min(Hv_last, ceil(2^86 / R_e)) / 2^48.
 * S = sum_e m_e Z_c Hval_e (exact u128), and C = (1/mu) sum m z H <= S / (M 2^48).
 * Gamma.  Grid c_j = j / 2^CS.  D = M 2^(48-CS), j = floor(S/D), rem = S - jD (so C <= c_j + rem/D * 2^-CS).
 *   j < nG-1: chord (Gamma convex, table nondecreasing): Gval = Gv_j + ceil((Gv_{j+1}-Gv_j) f / 2^32),
 *     f = ceil(rem 2^32 / D) >= 2^32 rem/D.
 *   j >= nG-1: then C >= c_{nG-1} >= 2(1+lambda) (checked from the header), where Gamma(c) = c sqrt(lam/(1+lam))
 *     exactly; with Pq = ceil(S/2^40), C <= Pq/(M 2^8), Gval = ceil(G0 Pq / (M 2^8)) >= 2^48 Gamma(C).
 * If S = 0 (all targets have Z_c = 0) then Phi_s(Z) = 0 by definition and the state passes without Lemma D.
 * Final test (exact): X = M Gval >= 2^48 mu Gamma(C);  Y = Z_s 2^48;  PASS_s iff X 2^K <= Y (2^K - 1).
 * Every product/sum is computed with __builtin_*_overflow on unsigned __int128; an overflow makes the state FAIL.
 * Reported ratio max_s X/(theta Y) is a double, for information only (the verdict is the integer comparison).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef unsigned __int128 u128;
static uint64_t nst, ntr, *rowp; static uint32_t *col; static uint8_t *mul; static int *deg;
static uint64_t P, Q, HS, RF, nH, *Rt, *Hv, CS, nG, *Gv, G0;
static double lam, L, g0f;
static int K = 20, stepmode = 0;

static void die(const char *m) { fprintf(stderr, "error: %s\n", m); exit(2); }
static void *rd(FILE *f, size_t sz, size_t n) { void *p = malloc(sz*n + 1); if (fread(p, sz, n, f) != n) die("short read"); return p; }

/* ---------------------------------------------------------------------- exact per-state check */
/* returns 1 pass, 0 fail, -1 overflow (counted as fail); *ratio = X/(theta Y) (info), *bound = mu*Gamma_ub/2^48 in Z units */
static int cert_state(uint64_t s, const uint64_t *Z, uint64_t M, double *ratio, double *bound) {
    u128 S = 0, t1, t2;
    if (M == 0 || M >= ((uint64_t)1 << 56)) return -1;
    for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) {
        uint64_t Zc = Z[col[t]];
        if (Zc == 0) continue;
        u128 R = (((u128)M) << RF) / Zc;           /* floor(r 2^40) */
        u128 Hval;
        if (R >= Rt[nH-1]) {
            u128 two86 = ((u128)1) << (HS + RF - 2);
            u128 tb = (two86 + R - 1) / R;            /* ceil(2^86/R) */
            Hval = tb < Hv[nH-1] ? tb : Hv[nH-1];
        } else {
            uint64_t r64 = (uint64_t)R; size_t lo = 0, hi = nH - 1;   /* Rt[lo] <= R < Rt[hi] */
            while (hi - lo > 1) { size_t md = (lo + hi) / 2; if (Rt[md] <= r64) lo = md; else hi = md; }
            u128 dH = (u128)(Hv[lo] - Hv[lo+1]);       /* >= 0: table checked nonincreasing */
            if (__builtin_mul_overflow(dH, (u128)(r64 - Rt[lo]), &t1)) return -1;
            Hval = (u128)Hv[lo] - t1 / (u128)(Rt[lo+1] - Rt[lo]);
            if (stepmode) Hval = Hv[lo];             /* -s: H_ub at the largest grid point <= r */
        }
        if (__builtin_mul_overflow((u128)Zc * mul[t], Hval, &t2)) return -1;
        if (__builtin_add_overflow(S, t2, &S)) return -1;
    }
    if (S == 0) {   /* every target has Z_c = 0: Phi_s(Z) = 0 directly from the definition (empty sum) */
        *ratio = 0; *bound = 0; return 1;
    }
    u128 D = ((u128)M) << (HS - CS);
    u128 j = S / D, Gval;
    if (j >= nG - 1) {
        u128 Pq = (S + (((u128)1) << 40) - 1) >> 40;
        if (__builtin_mul_overflow((u128)G0, Pq, &t1)) return -1;
        u128 den = ((u128)M) << 8;
        Gval = (t1 + den - 1) / den;
    } else {
        u128 rem = S - j * D;
        if (rem >= (((u128)1) << 95)) return -1;
        u128 f = ((rem << 32) + D - 1) / D;
        u128 dG = (u128)(Gv[j+1] - Gv[j]);         /* >= 0: table checked nondecreasing */
        if (__builtin_mul_overflow(dG, f, &t1)) return -1;
        Gval = (u128)Gv[j] + ((t1 + (((u128)1) << 32) - 1) >> 32);
        if (stepmode) Gval = Gv[j+1];            /* -s: Gamma_ub at the smallest grid point >= C */
    }
    u128 X, Y = ((u128)Z[s]) << HS, XK, YK;
    if (__builtin_mul_overflow((u128)M, Gval, &X)) return -1;
    if (__builtin_mul_overflow(X, ((u128)1) << K, &XK)) return -1;
    if (__builtin_mul_overflow(Y, (((u128)1) << K) - 1, &YK)) return -1;
    double th = 1.0 - ldexp(1.0, -K);
    *ratio = (double)X / ((double)Y * th);
    *bound = (double)X / ldexp(1.0, HS);
    return XK <= YK ? 1 : 0;
}

/* ---------------------------------------------------------------------- float versions (comparison only) */
static double Hf(double r) {
    if (r <= 0) return sqrt(lam/(1+lam));
    double y = 2*r/(sqrt(r*r+1)+r), u = -log(y);
    if (u > L) u = L;
    return sqrt(-expm1(-u)) - r*u;
}
static double Gammaf(double c) {
    if (c >= 2*(1+lam)) return c*g0f;
    double lo = 0, hi = 1;
    while (1.0/(hi+c) - 0.5/(1+lam*exp(-hi)) > 0) hi *= 2;
    for (int i = 0; i < 100; i++) { double m = 0.5*(lo+hi); if (1.0/(m+c) - 0.5/(1+lam*exp(-m)) > 0) lo = m; else hi = m; }
    double U = 0.5*(lo+hi);
    return sqrt(lam/(exp(U)+lam))*(U+c);
}
static double dualf(uint64_t s, const double *z, double mu) {
    double C = 0; int any = 0;
    for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) { double zc = z[col[t]]; if (zc > 0) { any = 1; C += mul[t]*zc*Hf(mu/zc); } }
    return any ? mu*Gammaf(C/mu) : 0.0;
}
static double primal_obj(uint64_t s, const double *z, double lmu) {   /* = linf_eig's obj */
    double mu = exp(lmu), U = 0, V = 0;
    for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) {
        double ze = z[col[t]]; if (ze <= 0) continue;
        double y = 2*mu*(sqrt(mu*mu+ze*ze)-mu)/(ze*ze), u = -log(y);
        if (u > L) { u = L; y = 1/(1+lam); } if (u < 0) { u = 0; y = 1; }
        U += mul[t]*u; V += mul[t]*ze*sqrt(1-y);
    }
    double F = lam*exp(-U); return sqrt(F/(1+F))*V;
}
static double golden(double (*fn)(uint64_t, const double*, double, int), uint64_t s, const double *z, double a, double b, int sgn, double *xbest) {
    double gr = 0.3819660112501051, x1 = a+gr*(b-a), x2 = b-gr*(b-a), f1 = fn(s,z,x1,sgn), f2 = fn(s,z,x2,sgn);
    for (int k = 0; k < 60; k++) {
        if (f1 > f2) { b = x2; x2 = x1; f2 = f1; x1 = a+gr*(b-a); f1 = fn(s,z,x1,sgn); }
        else { a = x1; x1 = x2; f1 = f2; x2 = b-gr*(b-a); f2 = fn(s,z,x2,sgn); }
    }
    *xbest = f1 > f2 ? x1 : x2; return f1 > f2 ? f1 : f2;
}
static double w_primal(uint64_t s, const double *z, double lmu, int sgn) { (void)sgn; return primal_obj(s, z, lmu); }
static double w_negdual(uint64_t s, const double *z, double lmu, int sgn) { (void)sgn; return -dualf(s, z, exp(lmu)); }

int main(int argc, char **argv) {
    if (argc < 5) die("usage: supcert DUMP ZFILE LMUFILE TABLES [-k K] [-f] [-s] [-r 0|1] [-R x] [-o OUT]");
    int fl = 0, refine = 1; double Rthr = 1.0; const char *outp = NULL;
    for (int i = 5; i < argc; i++) {
        if (!strcmp(argv[i], "-k") && i+1 < argc) K = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-f")) fl = 1;
        else if (!strcmp(argv[i], "-s")) stepmode = 1;
        else if (!strcmp(argv[i], "-r") && i+1 < argc) refine = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-o") && i+1 < argc) outp = argv[++i];
        else if (!strcmp(argv[i], "-R") && i+1 < argc) Rthr = atof(argv[++i]);
        else die("bad option");
    }
    if (K < 1 || K > 24) die("K out of range");
    double t0 = omp_get_wtime();
    FILE *f = fopen(argv[1], "rb"); if (!f) die("dump");
    if (fread(&nst,8,1,f) != 1 || fread(&ntr,8,1,f) != 1) die("dump header");
    rowp = rd(f, 8, nst+1); col = rd(f, 4, ntr); mul = rd(f, 1, ntr); fclose(f);
    if (rowp[0] != 0 || rowp[nst] != ntr) die("bad rowp");
    for (uint64_t s = 0; s < nst; s++) if (rowp[s+1] < rowp[s]) die("bad rowp");
    for (uint64_t t = 0; t < ntr; t++) if (col[t] >= nst) die("bad col");
    deg = calloc(nst, sizeof(int));
    for (uint64_t s = 0; s < nst; s++) for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) deg[s] += mul[t];
    double *z = malloc(8*nst), *lmu = malloc(8*nst);
    f = fopen(argv[2], "rb"); if (!f || fread(z,8,nst,f) != nst) die("z file"); fclose(f);
    f = fopen(argv[3], "rb"); if (!f || fread(lmu,8,nst,f) != nst) die("lmu file"); fclose(f);
    /* tables */
    f = fopen(argv[4], "rb"); if (!f) die("tables"); char mg[8];
    if (fread(mg,1,8,f) != 8 || memcmp(mg, "SUPCERT1", 8)) die("tables magic");
    uint64_t hd[5]; if (fread(hd,8,5,f) != 5) die("tables"); P = hd[0]; Q = hd[1]; HS = hd[2]; RF = hd[3]; nH = hd[4];
    if (HS != 48 || RF != 40 || nH < 2) die("table constants");
    Rt = rd(f, 8, nH); Hv = rd(f, 8, nH);
    uint64_t h2[2]; if (fread(h2,8,2,f) != 2) die("tables"); CS = h2[0]; nG = h2[1];
    if (CS > 40 || nG < 2) die("table constants");
    Gv = rd(f, 8, nG); if (fread(&G0,8,1,f) != 1) die("tables"); fclose(f);
    if (Rt[0] != 0) die("R[0] != 0");
    for (uint64_t i = 1; i < nH; i++) { if (Rt[i] <= Rt[i-1]) die("R not increasing"); if (Hv[i] > Hv[i-1]) die("Hv not nonincreasing"); }
    for (uint64_t i = 1; i < nG; i++) if (Gv[i] < Gv[i-1]) die("Gv not nondecreasing");
    if (Rt[nH-1] >= ((uint64_t)1 << 62)) die("R range");
    /* tail validity: c_{nG-1} = (nG-1)/2^CS >= 2(1+P/Q)  <=>  (nG-1) Q >= 2(P+Q) 2^CS */
    if ((u128)(nG-1) * Q < ((u128)(2*(P+Q))) << CS) die("Gamma table does not reach 2(1+lambda)");
    lam = (double)P / (double)Q; L = log1p(lam); g0f = sqrt(lam/(1+lam));
    printf("supcert: lambda = %llu/%llu = %.10f, theta = 1 - 2^-%d, nst = %llu, ntr = %llu, H grid %llu pts, Gamma grid %llu pts (step 2^-%llu)\n",
        (unsigned long long)P, (unsigned long long)Q, lam, K, (unsigned long long)nst, (unsigned long long)ntr,
        (unsigned long long)nH, (unsigned long long)nG, (unsigned long long)CS);

    /* integer certificate vector */
    double zmax = 0; long bad = 0;
    for (uint64_t s = 0; s < nst; s++) { if (!(z[s] >= 0) || isinf(z[s])) bad++; else if (z[s] > zmax) zmax = z[s]; }
    if (bad) { printf("FAIL: %ld entries of z are negative or not finite\n", bad); return 1; }
    if (zmax <= 0) { printf("FAIL: z == 0\n"); return 1; }
    int e; frexp(zmax, &e);
    uint64_t *Z = malloc(8*nst);
    for (uint64_t s = 0; s < nst; s++) Z[s] = (uint64_t)rint(ldexp(z[s], 48 - e));
    long nroot_target = 0, ndeg_bad = 0;
    for (uint64_t t = 0; t < ntr; t++) if (deg[col[t]] >= 6) nroot_target++;
    for (uint64_t s = 0; s < nst; s++) if (deg[s] > 6) ndeg_bad++;
    uint64_t zmin_pos = UINT64_MAX, zmax_i = 0;
    for (uint64_t s = 0; s < nst; s++) if (deg[s] < 6) { if (Z[s] > 0 && Z[s] < zmin_pos) zmin_pos = Z[s]; if (Z[s] > zmax_i) zmax_i = Z[s]; }

    long nchk = 0, nfail = 0, nzero = 0, nover = 0, nref = 0, nref_ok = 0;
    double rmax = 0, rraw = 0, fdmax = 0, fpmax = 0, gap_fd = 0, gap_fp = -1e300;
    double *outv = outp ? malloc(24*nst) : NULL;
    #pragma omp parallel for schedule(dynamic, 1024) reduction(+:nchk,nfail,nzero,nover,nref,nref_ok) reduction(max:rmax,fdmax,fpmax,gap_fd,gap_fp)
    for (long long ss = 0; ss < (long long)nst; ss++) {
        uint64_t s = ss;
        if (outv) { outv[3*s] = outv[3*s+1] = outv[3*s+2] = NAN; }
        if (deg[s] == 0 || deg[s] == 6) continue;
        nchk++;
        if (Z[s] == 0) { nzero++; nfail++; continue; }
        double mu = exp(lmu[s]);
        uint64_t M = (uint64_t)rint(ldexp(mu, 48 - e)); if (M == 0) M = 1;
        double ratio = 1e300, bnd = NAN;
        int ok = cert_state(s, Z, M, &ratio, &bnd);
        if (refine && (ok != 1 || ratio > Rthr)) {
            nref++;
            double lb, a = lmu[s] - 1.5, b = lmu[s] + 1.5;
            golden(w_negdual, s, z, a, b, 0, &lb);
            uint64_t M2 = (uint64_t)rint(ldexp(exp(lb), 48 - e)); if (M2 == 0) M2 = 1;
            double ratio2 = 1e300, bnd2 = NAN; int ok2 = cert_state(s, Z, M2, &ratio2, &bnd2);
            /* keep the better of the two certificates: a pass beats a fail/overflow, then the smaller ratio */
            if ((ok2 == 1 && (ok != 1 || ratio2 < ratio)) || (ok2 == 0 && ok != 1 && ratio2 < ratio)) { ok = ok2; ratio = ratio2; bnd = bnd2; M = M2; mu = exp(lb); }
            if (ok == 1) nref_ok++;
        }
        if (ok == -1) { nover++; nfail++; }
        else if (ok == 0) nfail++;
        if (ok != -1 && ratio > rmax) rmax = ratio;
        if (outv) outv[3*s] = ldexp(bnd, e - 48);
        if (fl) {
            double fd = dualf(s, z, mu) / z[s];
            double lb, fp = golden(w_primal, s, z, lmu[s] - 1.5, lmu[s] + 1.5, 0, &lb) / z[s];
            if (fd > fdmax) fdmax = fd;
            if (fp > fpmax) fpmax = fp;
            double rr = ratio * (1.0 - ldexp(1.0, -K));      /* mu Gamma_ub / z_s */
            if (ok != -1) { if ((rr - fd)/fd > gap_fd) gap_fd = (rr - fd)/fd; if ((rr - fp)/fp > gap_fp) gap_fp = (rr - fp)/fp; }
            if (outv) { outv[3*s+1] = fd * z[s]; outv[3*s+2] = fp * z[s]; }
        }
    }
    rraw = rmax * (1.0 - ldexp(1.0, -K));
    /* worst state (serial, for the report) */
    if (outp) { f = fopen(outp, "wb"); fwrite(outv, 8, 3*nst, f); fclose(f); }
    printf("integer vector: Z = rint(z * 2^%d), max Z = %llu, min positive Z (non-root) = %llu, max/min+ = %.6f\n",
        48 - e, (unsigned long long)zmax_i, (unsigned long long)zmin_pos, (double)zmax_i / (double)zmin_pos);
    printf("checked states: %ld   zero-Z failures: %ld   overflow failures: %ld   mu-refined: %ld (passed after refinement: %ld)\n",
        nchk, nzero, nover, nref, nref_ok);
    printf("max_s mu*Gamma_ub/(theta z_s) = %.9f    max_s mu*Gamma_ub/z_s = %.9f\n", rmax, rraw);
    if (fl) printf("float: max_s dual(mu)/z_s = %.9f   max_s primal Phi_s/z_s = %.9f   max rel (rig-dual)/dual = %.3e   max rel (rig-primal)/primal = %.3e\n",
        fdmax, fpmax, gap_fd, gap_fp);
    if (fl) printf("float: (max_s rigorous mu*Gamma_ub/z_s) / (max_s primal Phi_s/z_s) - 1 = %.3e   (grid+rounding+mu loss at the worst state)\n", rraw/fpmax - 1);
    if (nroot_target) printf("FAIL: %ld transitions target root (deg >= 6) states\n", nroot_target);
    if (ndeg_bad) printf("FAIL: %ld states have degree > 6\n", ndeg_bad);
    int pass = (nfail == 0 && nroot_target == 0 && ndeg_bad == 0);
    printf("%s: %ld failing states   (wall %.1f s)\n", pass ? "PASS" : "FAIL", nfail, omp_get_wtime() - t0);
    return pass ? 0 : 1;
}
