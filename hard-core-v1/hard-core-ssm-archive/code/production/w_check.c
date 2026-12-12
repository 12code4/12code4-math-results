/* w_check.c -- hard-core project (2026-12-04): degree-weighted SSM criterion on a dumped automaton.
 * Reads a CSR dump (written by pt_kill_w.c / pt_auto_w.c / pt_lattice_w.c with DUMP=file):
 *   u64 nst, u64 ntr, u64 rowp[nst+1], u32 col[ntr], u8 mul[ntr].
 * deg(s) = sum of multiplicities of the out-edges of s (>= number of children of any walk in state s).
 * Criterion: rho(diag(alpha_q(deg s)) M) < 1 for some q in (1,2)  =>  SSM at lam (Theorem 2 of
 * notes/free-tree-proof.md with per-node factors; alpha_q(d) = per-node factor for d children).
 * Modes (env):
 *   WOPT="q lo hi"           float secant for lam* with rho = 1 at fixed q, alpha = max_{k<=d} xi_q(k)  [heuristic]
 *   WSCAN="q1 q2 nq lo hi"   WOPT for nq values of q in [q1,q2]                                         [heuristic]
 *   WCERT="P1 P2 ... PD"     exact check: integer x > 0 with P_{deg i} (Mx)_i <= (1 - 2^-20) 2^40 x_i on all
 *                            states, where P_d / 2^40 are rigorous upper bounds for the per-node factor.
 *                            Degree-0 rows are trivially fine.  States of degree > number of given P's fail.
 * Usage: w_check DUMPFILE      Build: gcc -O2 -fopenmp -o w_check w_check.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned __int128 u128;
#define MAXD 12
static uint64_t nst, ntr, *rowp; static uint32_t *col; static uint8_t *mul, *DEG; static double *WV, *WW;
static int maxdeg = 0;

static double xiq(double q, int k, double lam) {
    double best = 0, bt = 0.5;
    for (int i = 1; i < 4000; i++) { double t = i / 4000.0, F = lam * pow(1 - t, k), g = pow(t * F / (1 + F), q / 2);
        if (g > best) { best = g; bt = t; } }
    double a = fmax(1e-12, bt - 1.0 / 4000), b = fmin(1 - 1e-12, bt + 1.0 / 4000);
    for (int it = 0; it < 100; it++) {
        double m1 = a + 0.381966 * (b - a), m2 = b - 0.381966 * (b - a);
        double F1 = lam * pow(1 - m1, k), F2 = lam * pow(1 - m2, k);
        double g1 = pow(m1 * F1 / (1 + F1), q / 2), g2 = pow(m2 * F2 / (1 + F2), q / 2);
        if (g1 > g2) b = m2; else a = m1;
    }
    double t = (a + b) / 2, F = lam * pow(1 - t, k), g = pow(t * F / (1 + F), q / 2);
    if (g < best) g = best;
    return pow(k, q - 1) * g;
}
static double power(const double *al, double tol) {     /* Perron root of diag(al[deg]) M via M' + I */
    for (uint64_t i = 0; i < nst; i++) WV[i] = 1;
    double r = 0, rold = -1;
    for (int it = 0; it < 100000; it++) {
        double mx = 0;
        #pragma omp parallel for schedule(static) reduction(max:mx)
        for (long long i = 0; i < (long long)nst; i++) {
            double acc = 0;
            for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += mul[t] * WV[col[t]];
            acc = al[DEG[i]] * acc + WV[i]; WW[i] = acc; if (acc > mx) mx = acc;
        }
        #pragma omp parallel for schedule(static)
        for (long long i = 0; i < (long long)nst; i++) WW[i] /= mx;
        double *z = WV; WV = WW; WW = z; r = mx - 1;
        if (fabs(r - rold) < tol && it > 50) break;
        rold = r;
    }
    return r;
}
static double rho_w(double q, double lam, double *al) {
    al[0] = 0;
    for (int d = 1; d <= maxdeg; d++) al[d] = fmax(al[d - 1], xiq(q, d, lam));
    return power(al, 1e-13);
}
static double lamstar(double q, double lo, double hi, int verbose) {
    double al[MAXD + 1];
    double rlo = rho_w(q, lo, al), rhi = rho_w(q, hi, al);
    if (verbose) { printf("q %.6f lam %.6f rho %.10f | lam %.6f rho %.10f\n", q, lo, rlo, hi, rhi); fflush(stdout); }
    if (rlo >= 1 || rhi <= 1) { if (verbose) printf("  bracket fails\n"); return rlo >= 1 ? -1 : 1e9; }
    double flo = rlo - 1, fhi = rhi - 1; int side = 0;            /* Illinois regula falsi */
    for (int it = 0; it < 60 && hi - lo > 1e-9 * hi; it++) {
        double m = lo - flo * (hi - lo) / (fhi - flo);
        if (m <= lo || m >= hi) m = (lo + hi) / 2;
        double rm = rho_w(q, m, al);
        if (verbose) { printf("  lam %.8f rho %.10f alpha", m, rm); for (int d = 1; d <= maxdeg; d++) printf(" %.6f", al[d]); printf("\n"); fflush(stdout); }
        if (rm < 1) { lo = m; flo = rm - 1; if (side == -1) fhi /= 2; side = -1; }
        else { hi = m; fhi = rm - 1; if (side == 1) flo /= 2; side = 1; }
    }
    return lo;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: w_check DUMPFILE\n"); return 1; }
    FILE *f = fopen(argv[1], "rb"); if (!f) { perror("dump"); return 1; }
    if (fread(&nst, 8, 1, f) != 1 || fread(&ntr, 8, 1, f) != 1) return 1;
    rowp = malloc((nst + 1) * 8); col = malloc(ntr * 4); mul = malloc(ntr);
    if (fread(rowp, 8, nst + 1, f) != nst + 1 || fread(col, 4, ntr, f) != ntr || fread(mul, 1, ntr, f) != ntr) { fprintf(stderr, "short dump\n"); return 1; }
    fclose(f);
    DEG = malloc(nst); WV = malloc(nst * 8); WW = malloc(nst * 8);
    uint64_t hist[MAXD + 2] = {0};
    for (uint64_t i = 0; i < nst; i++) { int d = 0; for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) d += mul[t];
        if (d > MAXD) { fprintf(stderr, "degree %d > MAXD\n", d); return 6; }
        DEG[i] = (uint8_t)d; hist[d]++; if (d > maxdeg) maxdeg = d; }
    printf("dump %s: states %llu transitions %llu, states by degree:", argv[1], (unsigned long long)nst, (unsigned long long)ntr);
    for (int d = 0; d <= maxdeg; d++) printf(" %d:%llu", d, (unsigned long long)hist[d]);
    printf("\n"); fflush(stdout);

    if (getenv("WOPT")) {
        double q, lo, hi; sscanf(getenv("WOPT"), "%lf %lf %lf", &q, &lo, &hi);
        printf("weighted criterion at q %.6f: rho<1 at lambda %.8f (largest tested)\n", q, lamstar(q, lo, hi, 1));
    }
    if (getenv("WSCAN")) {
        double q1, q2, lo, hi; int nq; sscanf(getenv("WSCAN"), "%lf %lf %d %lf %lf", &q1, &q2, &nq, &lo, &hi);
        for (int i = 0; i < nq; i++) { double q = nq > 1 ? q1 + (q2 - q1) * i / (nq - 1) : q1;
            printf("scan q %.6f lam* %.8f\n", q, lamstar(q, lo, hi, 0)); fflush(stdout); }
    }
    if (getenv("WCERT")) {
        uint64_t P[MAXD + 1] = {0}; int np = 0; char *s = getenv("WCERT"), *e;
        while (np < MAXD) { unsigned long long v = strtoull(s, &e, 10); if (e == s) break; P[++np] = v; s = e; }
        if (np < maxdeg) { printf("WCERT: need %d weights, got %d: FAIL\n", maxdeg, np); return 7; }
        double al[MAXD + 1]; al[0] = 0; for (int d = 1; d <= maxdeg; d++) al[d] = P[d] / 1099511627776.0;
        double r = power(al, 1e-14);
        printf("weighted float rho %.12f\n", r); fflush(stdout);
        uint64_t *x = (uint64_t *)WW;
        for (uint64_t i = 0; i < nst; i++) x[i] = (uint64_t)floor(WV[i] * 1099511627776.0) + 1;
        u128 CN = (u128)ceil(r * (1 + 1e-9) * 1048576.0);
        int pass, changed = 1;
        for (pass = 0; pass < 10000 && changed; pass++) {
            changed = 0;
            for (uint64_t i = 0; i < nst; i++) {
                u128 S = 0; for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) S += (u128)mul[t] * x[col[t]];
                u128 num = (u128)P[DEG[i]] * S, den = CN << 20, need = (num + den - 1) / den;
                if (need > ((u128)1 << 58)) { pass = 10000; changed = 0; break; }
                if (need > x[i]) { x[i] = (uint64_t)need; changed = 1; }
            }
        }
        printf("refine_passes %d%s\n", pass, changed ? " (not converged)" : "");
        int ok = 1; double worst = 0;
        for (uint64_t i = 0; i < nst; i++) {
            if (x[i] == 0) { ok = 0; break; }
            u128 S = 0; for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) S += (u128)mul[t] * x[col[t]];
            u128 lhs = (u128)P[DEG[i]] * S * 1048576u, rhs = (u128)1048575u * (((u128)x[i]) << 40);
            if (lhs > rhs) ok = 0;
            double rr = (double)P[DEG[i]] * (double)S / (1099511627776.0 * (double)x[i]);
            if (rr > worst) worst = rr;
        }
        printf("max_i (A M x)_i / x_i ~ %.12f ; exact check A M x <= (1 - 2^-20) x on ALL states: %s\n", worst, ok ? "PASS" : "FAIL");
        return ok ? 0 : 7;
    }
    return 0;
}
