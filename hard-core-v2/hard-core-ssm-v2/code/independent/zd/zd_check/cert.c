/* cert.c -- Collatz-Wielandt growth bound and exact weighted certificate on a zdaut dump.
 * usage: cert dump growth
 *        cert dump weighted Pfile        (Pfile lines "d P_d"; comment lines start with #)
 * Non-root states are 1..N-1 (state 0 = root; no transition enters it).
 * growth  : integer x > 0, exact max_s (M'x)_s / x_s  (>= spectral radius of M').
 * weighted: integer x > 0 with P_{deg s} (M'x)_s <= (2^40 - 2^20) x_s for all non-root s (exact u128);
 *           also reports the float spectral radius of diag(P/2^40) M' and an exact-integer
 *           Collatz-Wielandt LOWER bound min_s P(M'y)_s/(2^40 y_s) over the support of a vector y >= 0.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef unsigned __int128 u128;

static uint64_t N, M; static uint64_t *offs; static uint32_t *tg;
static double *w;  /* row weights */

static void matvec(const double *x, double *y) {
    #pragma omp parallel for schedule(static)
    for (int64_t s = 1; s < (int64_t)N; s++) {
        double acc = 0; for (uint64_t k = offs[s]; k < offs[s + 1]; k++) acc += x[tg[k]];
        y[s] = w[s] * acc;
    }
    y[0] = 0;
}

static void print_u128(u128 v) { char b[64]; int i = 63; b[i] = 0; if (!v) b[--i] = '0'; while (v) { b[--i] = '0' + (int)(v % 10); v /= 10; } printf("%s", b + i); }

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
    FILE *f = fopen(argv[1], "rb"); if (!f) { perror("dump"); return 1; }
    char mg[8]; int32_t hd[2];
    if (fread(mg, 1, 8, f) != 8 || memcmp(mg, "ZDCK1", 5)) { fprintf(stderr, "bad dump\n"); return 1; }
    if (fread(hd, 4, 2, f) != 2 || fread(&N, 8, 1, f) != 1 || fread(&M, 8, 1, f) != 1) return 1;
    offs = malloc((N + 1) * 8); tg = malloc(M * 4);
    if (fread(offs, 8, N + 1, f) != N + 1 || fread(tg, 4, M, f) != M) { fprintf(stderr, "short dump\n"); return 1; }
    fclose(f);
    int weighted = !strcmp(argv[2], "weighted");
    uint64_t P[64] = {0}; int Pmax = 0;
    if (weighted) {
        FILE *pf = fopen(argv[3], "r"); char line[512];
        while (fgets(line, sizeof line, pf)) { if (line[0] == '#') continue; int d; unsigned long long v;
            if (sscanf(line, "%d %llu", &d, &v) == 2) { P[d] = v; if (d > Pmax) Pmax = d; } }
        fclose(pf);
    }
    for (uint64_t s = 0; s < M; s++) if (tg[s] == 0) { fprintf(stderr, "transition into root!\n"); return 1; }
    w = malloc(N * 8); w[0] = 0;
    int maxdeg = 0;
    for (uint64_t s = 1; s < N; s++) {
        int dg = (int)(offs[s + 1] - offs[s]); if (dg > maxdeg) maxdeg = dg;
        if (weighted) { if (dg > 0 && (dg > Pmax || P[dg] == 0)) { fprintf(stderr, "missing P_%d\n", dg); return 1; }
            w[s] = dg ? (double)P[dg] / 1099511627776.0 : 0.0; }
        else w[s] = 1.0;
    }
    printf("dump d=%d K=%d states=%llu transitions=%llu max non-root degree=%d threads=%d\n", hd[0], hd[1],
           (unsigned long long)N, (unsigned long long)M, maxdeg, omp_get_max_threads());
    /* float power iteration with shift c*x (aperiodicity) */
    double *x = malloc(N * 8), *y = malloc(N * 8);
    for (uint64_t s = 0; s < N; s++) x[s] = (s == 0) ? 0 : 1.0;
    double rho = 0, prev = -1; int stable = 0, it;
    for (it = 0; it < 20000; it++) {
        matvec(x, y);
        double sx = 0, sy = 0, mx = 0;
        for (uint64_t s = 1; s < N; s++) { sx += x[s]; sy += y[s]; }
        rho = sy / sx;
        double c = 0.25 * rho;
        for (uint64_t s = 1; s < N; s++) { y[s] += c * x[s]; if (y[s] > mx) mx = y[s]; }
        for (uint64_t s = 1; s < N; s++) x[s] = y[s] / mx;
        if (fabs(rho - prev) < 1e-15 * rho) { if (++stable > 30) break; } else stable = 0;
        prev = rho;
    }
    printf("float power iteration: rho = %.12f after %d iterations\n", rho, it);
    double *v = malloc(N * 8); memcpy(v, x, N * 8);   /* Perron approximation, kept for the CW lower bound */
    const double theta = 1.0 - ldexp(1.0, -20);
    double r;
    if (!weighted) r = rho * (1 + 2e-10);
    else r = rho < theta ? 0.5 * (rho + theta) : rho * (1 + 1e-9);
    /* x <- eps + B x / r  (keeps transient states positive); x currently ~ Perron vector, max 1 */
    for (int k = 0; k < 400; k++) {
        matvec(x, y);
        double mx = 0;
        for (uint64_t s = 1; s < N; s++) { y[s] = 1e-14 + y[s] / r; if (y[s] > mx) mx = y[s]; }
        for (uint64_t s = 1; s < N; s++) x[s] = y[s] / mx;
    }
    uint64_t *xi = malloc(N * 8); xi[0] = 0;
    for (uint64_t s = 1; s < N; s++) xi[s] = (uint64_t)ceil(x[s] * 1152921504606846976.0) + 1; /* 2^60 */
    if (!weighted) {
        u128 bn = 0, bd = 1; uint64_t arg = 0;
        for (uint64_t s = 1; s < N; s++) {
            u128 sum = 0; for (uint64_t k = offs[s]; k < offs[s + 1]; k++) sum += xi[tg[k]];
            if (sum * bd > bn * (u128)xi[s]) { bn = sum; bd = xi[s]; arg = s; }
        }
        printf("EXACT Collatz-Wielandt bound: growth <= "); print_u128(bn); printf(" / "); print_u128(bd);
        printf(" = %.12Lf (attained at state %llu)\n", (long double)bn / (long double)bd, (unsigned long long)arg);
        return 0;
    }
    const u128 TH = ((u128)1 << 40) - ((u128)1 << 20);
    int round;
    uint64_t nfail = 0;
    long double maxratio = 0;
    int maxrounds = rho < theta ? 30 : 2;
    for (round = 0; round < maxrounds; round++) {
        nfail = 0; maxratio = 0;
        for (uint64_t s = 1; s < N; s++) {
            int dg = (int)(offs[s + 1] - offs[s]); if (!dg) continue;
            u128 sum = 0; for (uint64_t k = offs[s]; k < offs[s + 1]; k++) sum += xi[tg[k]];
            u128 lhs = (u128)P[dg] * sum, rhs = TH * (u128)xi[s];
            long double rt = (long double)lhs / ((long double)xi[s] * 1099511627776.0L);
            if (rt > maxratio) maxratio = rt;
            if (lhs > rhs) { nfail++; u128 need = lhs / TH + 1; if (need >> 61) { fprintf(stderr, "overflow\n"); return 1; } xi[s] = (uint64_t)need; }
        }
        if (!nfail) break;
        printf("round %d: %llu rows failed, raised\n", round, (unsigned long long)nfail);
    }
    if (!nfail) {
        /* final full exact re-check of the final vector, independent of the loop above */
        uint64_t bad = 0; uint64_t xmin = UINT64_MAX, xmax = 0; maxratio = 0;
        for (uint64_t s = 1; s < N; s++) {
            if (xi[s] == 0) bad++;
            if (xi[s] < xmin) xmin = xi[s];
            if (xi[s] > xmax) xmax = xi[s];
            int dg = (int)(offs[s + 1] - offs[s]); if (!dg) continue;
            u128 sum = 0; for (uint64_t k = offs[s]; k < offs[s + 1]; k++) sum += xi[tg[k]];
            u128 lhs = (u128)P[dg] * sum, rhs = TH * (u128)xi[s];
            if (lhs > rhs) bad++;
            long double rt = (long double)lhs / ((long double)xi[s] * 1099511627776.0L); if (rt > maxratio) maxratio = rt;
        }
        printf("EXACT CERTIFICATE %s: P_deg (M'x)_s <= (2^40-2^20) x_s on all %llu non-root states; max ratio %.9Lf; x in [%llu, %llu]\n",
               bad ? "FAIL" : "PASS", (unsigned long long)(N - 1), maxratio, (unsigned long long)xmin, (unsigned long long)xmax);
    } else {
        printf("EXACT CERTIFICATE NOT FOUND after %d rounds (%llu rows failing, max ratio %.9Lf)\n", round, (unsigned long long)nfail, maxratio);
    }
    /* Collatz-Wielandt lower bound from the Perron approximation (support where v > 1e-9) */
    for (uint64_t s = 1; s < N; s++) x[s] = v[s];
    for (uint64_t s = 1; s < N; s++) xi[s] = x[s] > 1e-9 ? (uint64_t)floor(x[s] * 1152921504606846976.0) : 0;
    long double lo = 1e30L; uint64_t supp = 0;
    for (uint64_t s = 1; s < N; s++) {
        if (!xi[s]) continue;
        supp++;
        int dg = (int)(offs[s + 1] - offs[s]);
        u128 sum = 0; for (uint64_t k = offs[s]; k < offs[s + 1]; k++) sum += xi[tg[k]];
        long double rt = dg ? (long double)((u128)P[dg] * sum) / ((long double)xi[s] * 1099511627776.0L) : 0;
        if (rt < lo) lo = rt;
    }
    printf("Collatz-Wielandt LOWER bound on rho(diag(P/2^40)M'): %.9Lf (support %llu states)\n", lo, (unsigned long long)supp);
    return 0;
}
