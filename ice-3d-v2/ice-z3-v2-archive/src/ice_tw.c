/* ice_sec.c -- same layer transfer matrix as ice_tm.c (Eulerian orientations of the
 * cubic-lattice torus Z_m x Z_k x Z_N, transfer along axis 3), but working one
 * popcount sector at a time with ranked (combinadic) indexing, so that 4x6 fits.
 *
 * T(a,b) = #orientations of the m x k layer torus (Cayley multigraph) with horizontal
 * in-degree 2 - a_s + b_s at every site s.  T is block diagonal in popcount(a) and
 * T(~a,~b) = T(a,b), so sectors p and S-p have the same spectrum; a certificate
 * (v, CW bound) for sector p gives one for S-p with v'(~a) = v(a).
 *
 * Sweep: row-major, row length m; work state = (S slot bits, m frontier bits, x bit,
 * wrap bit), outer sum over the m seam edges.  Conserved along the sweep (fixed seam):
 *   popcount(slots) - popcount(frontier) - x + w = p - popcount(seam).
 *
 * Usage: ice_sec m k p ITERS [vecfile [gaptol [target]]]
 *   power iteration on sector p (resumes from vecfile if present, saves to it),
 *   then a certified pass in FE_UPWARD: prints max_a (Tv)(a)/v(a) rounded up.
 *
 * Changes of 2026-12-04 (4x6 run; the certified pass and matvec are unchanged):
 *   - each iteration also prints cw_approx = max_a y(a)/v(a) for y = Tv computed in
 *     round-to-nearest (NOT certified, only used to decide when to stop), the gap
 *     cw_approx/cwmin_approx - 1 with cwmin_approx = min_a y(a)/v(a) (the two-sided
 *     Collatz-Wielandt sandwich; the double-precision Rayleigh sum is too noisy for
 *     this at ~1e-13), and the relative change of the Rayleigh quotient.
 *   - optional early stop (ITERS is then a maximum): stop after the iteration in which
 *     gap <= gaptol (if gaptol > 0), or cw_approx <= target (if target > 0; used for the
 *     lower sectors, which only need to be bounded below the top sector).  The vector
 *     then saved and certified is the next iterate y/max(y); Collatz-Wielandt max ratios
 *     do not increase under T, and the certified pass decides anyway.
 *   - the vector file is written to vecfile.tmp and renamed, so a kill during the
 *     write cannot corrupt the checkpoint.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <fenv.h>
#include <math.h>
#include <omp.h>
#pragma STDC FENV_ACCESS ON

static int m, k, S, P, TW;
static uint64_t binom[65][65];
static uint64_t rtab[4][256][33];   /* colex rank contribution of byte B given t lower set bits */

static void init_tables(void) {
    for (int n = 0; n <= 64; n++) { binom[n][0] = 1; for (int r = 1; r <= n; r++) binom[n][r] = binom[n-1][r-1] + (r <= n-1 ? binom[n-1][r] : 0); }
    for (int B = 0; B < 4; B++) for (int x = 0; x < 256; x++) for (int t = 0; t <= 32; t++) {
        uint64_t r = 0; int idx = t;
        for (int q = 0; q < 8; q++) if (x >> q & 1) { int pos = 8*B + q; idx++; r += (idx <= pos) ? binom[pos][idx] : 0; }
        rtab[B][x][t] = r;
    }
}
static inline uint64_t rank_of(uint32_t x) {
    uint32_t b0 = x & 255, b1 = (x >> 8) & 255, b2 = (x >> 16) & 255, b3 = x >> 24;
    int t1 = __builtin_popcount(b0), t2 = t1 + __builtin_popcount(b1), t3 = t2 + __builtin_popcount(b2);
    return rtab[0][b0][0] + rtab[1][b1][t1] + rtab[2][b2][t2] + rtab[3][b3][t3];
}
static uint32_t unrank(uint64_t r, int q) {   /* colex: greedy from the top */
    uint32_t x = 0;
    for (int j = q; j >= 1; j--) { int pos = j - 1; while (binom[pos+1][j] <= r) pos++; r -= binom[pos][j]; x |= 1u << pos; }
    return x;
}
static inline uint32_t next_comb(uint32_t v) { uint32_t t = v | (v - 1); return (t + 1) | (((~t & -~t) - 1) >> (__builtin_ctz(v) + 1)); }

#define NG(m) (1 << ((m) + 2))
static int Qcur;                    /* conserved charge for the current seam */
static uint64_t goff[1 << 10], gsz[1 << 10]; static int gq[1 << 10];
static uint64_t TOT;
/* group g = f | x<<m | w<<(m+1) */
static void layout(void) {
    TOT = 0;
    for (int g = 0; g < NG(m); g++) {
        int f = g & ((1 << m) - 1), x = (g >> m) & 1, w = (g >> (m+1)) & 1;
        int q = Qcur + __builtin_popcount(f) + x - w;
        gq[g] = q; goff[g] = TOT;
        gsz[g] = (q >= 0 && q <= S) ? binom[S][q] : 0;
        TOT += gsz[g];
    }
}

static void site_step(const double *F, double *G, int s, int i, int upward) {
    const int ng = NG(m);
    const uint32_t sb = 1u << s;
    for (int g = 0; g < ng; g++) {
        if (!gsz[g]) continue;
        int f = g & ((1 << m) - 1), X = (g >> m) & 1, Wo = (g >> (m+1)) & 1;
        int U = (f >> i) & 1;
        int fclr = f & ~(1 << i);
        double *Gg = G + goff[g];
        if (i == m - 1 && (X || Wo)) { memset(Gg, 0, gsz[g] * sizeof(double)); continue; }
        int q = gq[g];
        #pragma omp parallel
        {
            if (upward) fesetround(FE_UPWARD); else fesetround(FE_TONEAREST);
            int nt = omp_get_num_threads(), id = omp_get_thread_num();
            uint64_t lo = gsz[g] * id / nt, hi = gsz[g] * (id + 1) / nt;
            uint32_t pat = lo < hi ? unrank(lo, q) : 0;
            for (uint64_t r = lo; r < hi; r++) {
                int a = (pat >> s) & 1;
                uint32_t base = pat & ~sb;
                double acc = 0.0;
                for (int b = 0; b < 2; b++) {
                    uint32_t ip = base | (b ? sb : 0);
                    uint64_t irank = rank_of(ip);
                    for (int D = 0; D < 2; D++) {
                        int fin = fclr | (D << i);
                        if (i == 0) {
                            int L = Wo, R = X;
                            if (a != b + R + U - L - D) continue;
                            int gi = fin;  /* x=0, w=0 */
                            if (gsz[gi] && __builtin_popcount(ip) == gq[gi]) acc += F[goff[gi] + irank];
                        } else if (i < m - 1) {
                            int R = X;
                            for (int L = 0; L < 2; L++) {
                                if (a != b + R + U - L - D) continue;
                                int gi = fin | (L << m) | (Wo << (m+1));
                                if (gsz[gi] && __builtin_popcount(ip) == gq[gi]) acc += F[goff[gi] + irank];
                            }
                        } else {
                            for (int L = 0; L < 2; L++) for (int R = 0; R < 2; R++) {
                                if (a != b + R + U - L - D) continue;
                                int gi = fin | (L << m) | (R << (m+1));
                                if (gsz[gi] && __builtin_popcount(ip) == gq[gi]) acc += F[goff[gi] + irank];
                            }
                        }
                    }
                }
                Gg[r - 0] = acc;
                if (r + 1 < hi) pat = next_comb(pat);
            }
        }
    }
}

static double *bufA, *bufB; static uint64_t BUFSZ;
static void matvec(const double *v, double *y, int upward) {
    uint64_t NS = binom[S][P];
    memset(y, 0, NS * sizeof(double));
    for (int c = 0; c < (1 << m); c++) {
        Qcur = P - __builtin_popcount(c);
        layout();
        if (TOT > BUFSZ) { fprintf(stderr, "buffer too small\n"); exit(3); }
        memset(bufA, 0, TOT * sizeof(double));
        int g0 = c;   /* frontier = seam, x = w = 0 ; q = P */
        memcpy(bufA + goff[g0], v, NS * sizeof(double));
        double *F = bufA, *G = bufB;
        for (int j = 0; j < k; j++) for (int i = 0; i < m; i++) {
            site_step(F, G, i + m * j, i, upward);
            double *t = F; F = G; G = t;
        }
        if (upward) fesetround(FE_UPWARD);
        int gend = 0; for (int x = 0; x < m; x++) if ((c >> (((x - TW) % m + m) % m)) & 1) gend |= 1 << x;
        const double *Fc = F + goff[gend];
        for (uint64_t r = 0; r < NS; r++) y[r] += Fc[r];
        fesetround(FE_TONEAREST);
    }
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: ice_sec m k p iters [vecfile]\n"); return 1; }
    m = atoi(argv[1]); k = atoi(argv[2]); P = atoi(argv[3]); int iters = atoi(argv[4]);
    TW = getenv("TWIST") ? atoi(getenv("TWIST")) : 0;
    S = m * k; if (S > 32 || m < 2 || k < 2 || m > 8) { fprintf(stderr, "bad size\n"); return 1; }
    init_tables();
    uint64_t NS = binom[S][P];
    /* max buffer over seams */
    BUFSZ = 0; for (int c = 0; c < (1 << m); c++) { Qcur = P - __builtin_popcount(c); layout(); if (TOT > BUFSZ) BUFSZ = TOT; }
    fprintf(stderr, "m=%d k=%d p=%d sector size %llu, buffer %llu doubles\n", m, k, P, (unsigned long long)NS, (unsigned long long)BUFSZ);
    bufA = malloc(BUFSZ * sizeof(double)); bufB = malloc(BUFSZ * sizeof(double));
    double *v = malloc(NS * sizeof(double)), *y = malloc(NS * sizeof(double));
    if (!bufA || !bufB || !v || !y) { fprintf(stderr, "oom\n"); return 1; }
    const char *vecfile = argc > 5 ? argv[5] : NULL;
    int loaded = 0;
    if (vecfile) { FILE *f = fopen(vecfile, "rb"); if (f) { loaded = fread(v, sizeof(double), NS, f) == NS; fclose(f); } }
    if (!loaded) for (uint64_t r = 0; r < NS; r++) v[r] = 1.0;
    fprintf(stderr, "start vector %s\n", loaded ? "loaded" : "ones");
    double gaptol = argc > 6 ? atof(argv[6]) : 0, target = argc > 7 ? atof(argv[7]) : 0;
    double lam = 0, lamprev = 0;
    for (int it = 0; it < iters; it++) {
        double t0 = omp_get_wtime();
        matvec(v, y, 0);
        double num = 0, den = 0, mx = 0, cwa = 0, cwm = INFINITY;
        for (uint64_t r = 0; r < NS; r++) { num += y[r] * v[r]; den += v[r] * v[r]; if (y[r] > mx) mx = y[r]; double q = y[r] / v[r]; if (q > cwa) cwa = q; if (q < cwm) cwm = q; }
        lamprev = lam; lam = num / den;
        double gap = cwa / cwm - 1, drq = lamprev > 0 ? fabs(lam - lamprev) / lam : 1;
        for (uint64_t r = 0; r < NS; r++) v[r] = y[r] / mx;
        fprintf(stderr, "it %d  rayleigh %.15g  cw_approx %.17g  gap %.3e  drq %.3e  (%.1f s)\n",
                it, lam, cwa, gap, drq, omp_get_wtime() - t0); fflush(stderr);
        if (vecfile) {
            char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.tmp", vecfile);
            FILE *f = fopen(tmp, "wb"); int ok = 0;
            if (f) { ok = fwrite(v, sizeof(double), NS, f) == NS; ok = (fclose(f) == 0) && ok; }
            if (!ok || rename(tmp, vecfile) != 0) { fprintf(stderr, "vector save failed\n"); return 4; }
        }
        if (gaptol > 0 && gap <= gaptol) { fprintf(stderr, "stop: gap <= %g\n", gaptol); break; }
        if (target > 0 && cwa <= target) { fprintf(stderr, "stop: cw_approx <= target %.17g\n", target); break; }
    }
    for (uint64_t r = 0; r < NS; r++) if (!(v[r] > 0)) { fprintf(stderr, "nonpositive entry\n"); return 2; }
    matvec(v, y, 1);
    fesetround(FE_UPWARD);
    double cw = 0, cwlo = INFINITY;
    for (uint64_t r = 0; r < NS; r++) { double q = y[r] / v[r]; if (q > cw) cw = q; }
    fesetround(FE_DOWNWARD);
    for (uint64_t r = 0; r < NS; r++) { double q = y[r] / v[r]; if (q < cwlo) cwlo = q; }
    fesetround(FE_TONEAREST);
    printf("tw=%d m=%d k=%d p=%d rayleigh=%.15g\nCW_LOWER_approx %.17g\nCW_UPPER_HEX %a\nCW_UPPER %.17g\nW_le_approx %.10f\n",
           TW, m, k, P, lam, cwlo, cw, cw, pow(cw, 1.0 / S));
    return 0;
}
