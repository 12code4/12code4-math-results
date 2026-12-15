/* Build: gcc -O2 -fno-fast-math -ffp-contract=off -o iwcheck iwcheck.c -lm
   (referee note 2026-12-12: reject any degree > 6; ze[] has room for 8) */
/* iwcheck.c -- independent checker for the weighted sup-potential criterion
 * (Theorem W + Lemma D of notes/sup-potential-z3.md).  Written from the note
 * only; supcert.c / supcert_tables.py / supcert_eig.c were not read.
 *
 * For every non-root state s of positive degree (root = degree 6) we certify
 *      Phi_s(z) <= theta z_s,   theta = 1 - 2^-20,
 * through Lemma D:  Phi_s(z) <= B_s(mu) := mu * Gam( (1/mu) sum_e mul_e z_e H(mu/z_e) )
 * for any mu > 0 (targets with z_e = 0 contribute 0).  mu is chosen by a golden
 * section search on log mu; EVERY evaluated B_s(mu) is a rigorous upper bound, and we
 * keep the smallest one.
 *
 * Rigour.  All quantities are >= 0.  Every arithmetic result is followed by up() or
 * dn() (see below), so monotone combinations of upper bounds stay upper bounds.  The tables H~, Gam~ (tables.py) hold upper bounds at
 * exact grid points r_j = j 2^-13, c_j = j 2^-16, made monotone here (taking running
 * maxima keeps them upper bounds).  Since H and Gam are convex, the chord through
 * upper-bounded endpoint values is an upper bound on the whole cell.
 *   H(r):  r is a LOWER bound of the true mu/z_e; H nonincreasing => H(true) <= H(r).
 *          r >= 128:  H(r) <= sup_u (sqrt(u) - r u) = 1/(4r)   (since 1-e^{-u} <= u).
 *   Gam(c): c is an UPPER bound of the true argument; Gam nondecreasing.
 *          c beyond the table (>= 2(1+lam)):  Gam(c) = sqrt(G(lam)) c  exactly.
 * Final test:  B_up <= (theta * z_s) rounded down.
 *
 * Modes:
 *   iwcheck check DUMP Z TAB            rigorous check, verdict
 *   iwcheck iter  DUMP TAB NIT ZOUT     float power iteration (to build own z; not rigorous)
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


static uint64_t nst, ntr;
static const uint64_t *rowp;
static const uint32_t *col;
static const uint8_t *mul;
static double *HT, *GT;          /* tables */
static long NH, NG;
static double sqrtG_up, lam_hi;

static void *map_file(const char *fn, size_t *len) {
    int fd = open(fn, O_RDONLY);
    if (fd < 0) { perror(fn); exit(1); }
    struct stat st; fstat(fd, &st); *len = st.st_size;
    void *p = mmap(NULL, *len, PROT_READ, MAP_PRIVATE, fd, 0);
    if (p == MAP_FAILED) { perror("mmap"); exit(1); }
    close(fd);
    return p;
}

static void load_dump(const char *fn) {
    size_t len; const uint8_t *p = map_file(fn, &len);
    memcpy(&nst, p, 8); memcpy(&ntr, p + 8, 8);
    size_t need = 16 + 8 * (nst + 1) + 4 * ntr + ntr;
    if (len != need) { fprintf(stderr, "dump size %zu != %zu\n", len, need); exit(1); }
    rowp = (const uint64_t *)(p + 16);
    col = (const uint32_t *)(p + 16 + 8 * (nst + 1));
    mul = p + 16 + 8 * (nst + 1) + 4 * ntr;
}

static void load_tab(const char *fn) {
    size_t len; const double *p = map_file(fn, &len);
    lam_hi = p[0]; sqrtG_up = p[1];
    NH = (long)p[4]; NG = (long)p[6];
    if (p[3] != 128.0 || p[5] != 65536.0 || NH != 128L * 8192) { fprintf(stderr, "bad table header\n"); exit(1); }
    if (len != 8 * (8 + NH + 1 + NG + 1)) { fprintf(stderr, "bad table size\n"); exit(1); }
    HT = malloc(8 * (NH + 1)); GT = malloc(8 * (NG + 1));
    memcpy(HT, p + 8, 8 * (NH + 1)); memcpy(GT, p + 8 + NH + 1, 8 * (NG + 1));
    /* monotone envelopes: running maxima keep upper bounds */
    for (long j = NH - 1; j >= 0; j--) if (HT[j] < HT[j + 1]) HT[j] = HT[j + 1];
    for (long j = 1; j <= NG; j++) if (GT[j] < GT[j - 1]) GT[j] = GT[j - 1];
    for (long j = 0; j <= NH; j++) if (!(HT[j] >= 0)) { fprintf(stderr, "neg H\n"); exit(1); }
}

/* Directed rounding WITHOUT changing the FPU mode (GCC does not reliably keep FP ops
 * on the right side of fesetround, even with -frounding-math; tested).  Every +,*,/,-
 * below is done in the default round-to-nearest mode, so the computed value q is the
 * double nearest the exact result x; hence x lies strictly between the neighbours of q,
 * and up(q) = next double above q is >= x, dn(q) = next double below q is <= x.
 * All quantities are finite and >= 0.  -ffp-contract=off keeps one rounding per op. */
static inline double up(double q) {
    if (q == 0.0) return 4.9406564584124654e-324;     /* least subnormal */
    uint64_t b; memcpy(&b, &q, 8); b++; memcpy(&q, &b, 8); return q;   /* q > 0 */
}
static inline double dn(double q) {
    if (q <= 0.0) return 0.0;
    uint64_t b; memcpy(&b, &q, 8); b--; memcpy(&q, &b, 8); return q;
}

/* upper bound of H(r_true) given 0 <= r <= r_true */
static inline double H_up(double r) {
    if (r >= 128.0) return up(0.25 / r);           /* H(r) <= 1/(4r) */
    double x = r * 8192.0;                          /* exact (power of 2) */
    long i = (long)x;                               /* floor, x >= 0 */
    double w = x - (double)i;                       /* exact (Sterbenz, or i = 0) */
    double d = up(HT[i] - HT[i + 1]);               /* >= exact diff >= 0 (monotone table) */
    double om = up(1.0 - w);                        /* >= 1-w */
    return up(HT[i + 1] + up(d * om));              /* >= chord >= H(r) */
}

/* upper bound of Gam(c_true) given c >= c_true >= 0 */
static inline double Gam_up(double c) {
    double x = c * 65536.0;                         /* exact */
    if (x >= (double)(NG - 1)) return up(sqrtG_up * c);  /* linear region: table end > 2(1+lam) */
    long i = (long)x;
    double w = x - (double)i;                       /* exact */
    double d = up(GT[i + 1] - GT[i]);               /* >= 0 */
    return up(GT[i] + up(d * w));
}

/* rigorous upper bound B_s(mu); ze[k] > 0 */
static inline double Bmu(double mu, int n, const double *ze, const double *me) {
    double sum = 0.0;
    for (int k = 0; k < n; k++) {
        double r = dn(mu / ze[k]);                  /* <= mu/z */
        sum = up(sum + up(up(me[k] * ze[k]) * H_up(r)));
    }
    double c = up(sum / mu);
    return up(mu * Gam_up(c));
}

static long nbound_lo, nbound_hi;

/* min over golden-section-evaluated mu of the rigorous bound */
static double phi_bound(int n, const double *ze, const double *me, double *mu_out) {
    double zmax = 0; for (int k = 0; k < n; k++) if (ze[k] > zmax) zmax = ze[k];
    double a = log(zmax) - 12 * M_LN2, b = log(zmax) + 3 * M_LN2;
    const double gr = 0.6180339887498949;
    double x1 = b - gr * (b - a), x2 = a + gr * (b - a);
    double f1 = Bmu(exp(x1), n, ze, me), f2 = Bmu(exp(x2), n, ze, me);
    double best = f1 < f2 ? f1 : f2, bestx = f1 < f2 ? x1 : x2;
    for (int it = 0; it < 48; it++) {
        if (f1 <= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a); f1 = Bmu(exp(x1), n, ze, me); if (f1 < best) { best = f1; bestx = x1; } }
        else          { a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a); f2 = Bmu(exp(x2), n, ze, me); if (f2 < best) { best = f2; bestx = x2; } }
    }
    double lo = log(zmax) - 12 * M_LN2, hi = log(zmax) + 3 * M_LN2;
    if (bestx < lo + 0.01) nbound_lo++;
    if (bestx > hi - 0.01) nbound_hi++;
    if (mu_out) *mu_out = exp(bestx);
    return best;
}

static int deg(uint64_t s) { int d = 0; for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) d += mul[e]; return d; }

static void structure(void) {
    long hist[16] = {0}; uint64_t msum = 0; long roots = 0, bad = 0;
    for (uint64_t s = 0; s < nst; s++) {
        if (rowp[s + 1] < rowp[s]) { fprintf(stderr, "rowp not monotone\n"); exit(1); }
        if (rowp[s + 1] - rowp[s] > 6) { fprintf(stderr, "state %lu has more than 6 transitions\n", (unsigned long)s); exit(1); }
        int d = deg(s); if (d > 6) { fprintf(stderr, "state %lu has degree %d > 6\n", (unsigned long)s, d); exit(1); } hist[d]++; if (d == 6) roots++;
    }
    if (rowp[0] != 0 || rowp[nst] != ntr) { fprintf(stderr, "rowp ends wrong\n"); exit(1); }
    char *isr = calloc(nst, 1);
    for (uint64_t s = 0; s < nst; s++) if (deg(s) == 6) isr[s] = 1;
    for (uint64_t e = 0; e < ntr; e++) {
        msum += mul[e];
        if (col[e] >= nst || mul[e] == 0) bad++;
        else if (isr[col[e]]) bad++;
    }
    free(isr);
    printf("states %lu transitions(distinct) %lu sum(mul) %lu roots(deg6) %ld bad-edges %ld\n",
           (unsigned long)nst, (unsigned long)ntr, (unsigned long)msum, roots, bad);
    printf("degree histogram:"); for (int d = 0; d < 16; d++) if (hist[d]) printf(" %d:%ld", d, hist[d]); printf("\n");
    if (bad || roots < 1 || hist[7] || hist[8] || hist[15]) { printf("STRUCTURE FAIL\n"); exit(2); }
}

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage\n"); return 1; }
    double t0 = now();
    if (!strcmp(argv[1], "check") && argc >= 5) {
        load_dump(argv[2]); load_tab(argv[4]);
        structure();
        size_t zl; const double *z = map_file(argv[3], &zl);
        if (zl != 8 * nst) { fprintf(stderr, "z size\n"); return 1; }
        /* optional: give every degree-0 state the value eps0 > 0 (if its z is smaller), so that
           z > 0 on ALL non-root states (the variant needed by the proof of Thm W as written) */
        double eps0 = argc >= 6 ? atof(argv[5]) : 0.0;
        if (eps0 > 0) printf("variant: z(deg-0 states) := max(z, %g)\n", eps0);
        if (fegetround() != FE_TONEAREST) { fprintf(stderr, "need round-to-nearest\n"); return 1; }
        const double theta = 1.0 - ldexp(1.0, -20);
        long ncond = 0, nfail = 0, nzero = 0, nallzero = 0;
        double maxratio = 0; uint64_t argmax = 0;
        double ze[8], me[8];
        for (uint64_t s = 0; s < nst; s++) {
            int d = deg(s);
            if (d == 0 || d == 6) continue;
            ncond++;
            double zs = z[s];
            if (!(zs > 0) || !isfinite(zs)) { nfail++; nzero++; continue; }
            int n = 0; int badz = 0;
            for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) {
                double zt = z[col[e]];
                if (eps0 > 0 && rowp[col[e] + 1] == rowp[col[e]] && zt < eps0) zt = eps0;
                if (!(zt >= 0) || !isfinite(zt)) badz = 1;
                else if (zt > 0) { ze[n] = zt; me[n] = mul[e]; n++; }
            }
            if (badz) { nfail++; continue; }
            double B;
            if (n == 0) { B = 0; nallzero++; }       /* Phi_s = 0 exactly */
            else B = phi_bound(n, ze, me, NULL);
            double rhs = dn(theta * zs);               /* <= theta*z_s */
            if (!(B <= rhs)) nfail++;
            double ratio = B / zs;
            if (ratio > maxratio) { maxratio = ratio; argmax = s; }
        }
        printf("lam_hi %.17g  condition states %ld  fails %ld (z<=0 at deg>0: %ld)  all-targets-zero %ld\n",
               lam_hi, ncond, nfail, nzero, nallzero);
        printf("max ratio Bound/z_s = %.12f at state %lu   (theta = 1-2^-20 = %.12f)\n", maxratio, (unsigned long)argmax, theta);
        printf("golden minimiser at bracket ends: lo %ld hi %ld\n", nbound_lo, nbound_hi);
        printf("VERDICT %s   runtime %.1f s\n", nfail ? "FAIL" : "PASS", now() - t0);
        return nfail ? 3 : 0;
    }
    if (!strcmp(argv[1], "iter") && argc >= 6) {
        load_dump(argv[2]); load_tab(argv[3]);
        int nit = atoi(argv[4]);
        double *z = malloc(8 * nst), *y = malloc(8 * nst);
        int *dg = malloc(sizeof(int) * nst);
        for (uint64_t s = 0; s < nst; s++) { dg[s] = deg(s); z[s] = (dg[s] > 0 && dg[s] != 6) ? 1.0 : 0.0; }
        double ze[8], me[8];
        for (int it = 0; it <= nit; it++) {
            double rmax = 0, rmin = 1e300;
            for (uint64_t s = 0; s < nst; s++) {
                y[s] = 0;
                if (dg[s] == 0 || dg[s] == 6) continue;
                int n = 0;
                for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) { double zt = z[col[e]]; if (zt > 0) { ze[n] = zt; me[n] = mul[e]; n++; } }
                y[s] = n ? phi_bound(n, ze, me, NULL) : 0;
                double r = y[s] / z[s]; if (r > rmax) rmax = r; if (r < rmin) rmin = r;
            }
            if (it % 10 == 0 || it == nit) printf("it %d CW-upper %.9f  min-ratio %.9f\n", it, rmax, rmin);
            double zm = 0;
            for (uint64_t s = 0; s < nst; s++) if (dg[s] > 0 && dg[s] != 6) { z[s] = 0.5 * z[s] + 0.5 * y[s] / rmax; if (z[s] > zm) zm = z[s]; }
            for (uint64_t s = 0; s < nst; s++) if (dg[s] > 0 && dg[s] != 6) { z[s] /= zm; if (z[s] < 1e-9) z[s] = 1e-9; }
        }
        FILE *f = fopen(argv[5], "wb"); fwrite(z, 8, nst, f); fclose(f);
        printf("wrote %s  runtime %.1f s\n", argv[5], now() - t0);
        return 0;
    }
    if (!strcmp(argv[1], "paths") && argc >= 4) {   /* number of automaton paths of length n from the root */
        load_dump(argv[2]); int N = atoi(argv[3]);
        double *a = calloc(nst, 8), *b = calloc(nst, 8);
        for (uint64_t s = 0; s < nst; s++) if (deg(s) == 6) a[s] = 1;
        printf("a_n:");
        for (int n = 1; n <= N; n++) {
            memset(b, 0, 8 * nst);
            for (uint64_t s = 0; s < nst; s++) if (a[s] != 0) for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) b[col[e]] += a[s] * mul[e];
            double t = 0; for (uint64_t s = 0; s < nst; s++) t += b[s];
            printf(" %.0f", t); fflush(stdout);
            double *x = a; a = b; b = x;
        }
        printf("\n"); return 0;
    }
    if (!strcmp(argv[1], "struct") && argc >= 3) { load_dump(argv[2]); structure(); return 0; }
    if (!strcmp(argv[1], "bounds") && argc >= 5) {   /* print s, B_s, mu_s for all condition states */
        load_dump(argv[2]); load_tab(argv[4]);
        size_t zl; const double *z = map_file(argv[3], &zl);
        double ze[8], me[8];
        for (uint64_t s = 0; s < nst; s++) {
            int d = deg(s); if (d == 0 || d == 6) continue;
            if (argc >= 6 && s % (uint64_t)atol(argv[5]) != 7) continue;   /* optional stride sample */
            int n = 0; double mu = 0, B = 0;
            for (uint64_t e = rowp[s]; e < rowp[s + 1]; e++) { double zt = z[col[e]]; if (zt > 0) { ze[n] = zt; me[n] = mul[e]; n++; } }
            if (n) B = phi_bound(n, ze, me, &mu);
            printf("%lu %.17g %.17g %.17g\n", (unsigned long)s, z[s], B, mu);
        }
        return 0;
    }
    fprintf(stderr, "usage\n"); return 1;
}
