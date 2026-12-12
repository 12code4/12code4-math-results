/* Independent checker for the layer transfer matrix T_{m,k} of Z^3 ice.
 * Method: build the table N(d) = #orientations of the m x k layer torus
 * (multigraph when a side is 2) with in-degree sequence d in {1,2,3}^n,
 * n = m*k, as  N = (product of row-cycle operators) applied to the
 * product tensor of column-cycle counts.  Then T(a,b) = N(2 - a + b),
 * i.e. T(a,b) = N[c0 - A3(a) + A3(b)] with A3(x) = sum x_s 3^s.
 * Per popcount sector: double power iteration for the Perron vector, then
 * an EXACT (int128) Collatz-Wielandt evaluation with an integer vector.
 * Usage: ice_check m k [dumpN]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <omp.h>

typedef __int128 i128;
static int n, m, k;
static int64_t P3[40];

static void pr128(i128 x, char *buf) {
    char t[64]; int l = 0; int neg = x < 0; if (neg) x = -x;
    if (x == 0) t[l++] = '0';
    while (x > 0) { t[l++] = '0' + (int)(x % 10); x /= 10; }
    int p = 0; if (neg) buf[p++] = '-';
    while (l) buf[p++] = t[--l];
    buf[p] = 0;
}

/* cyc[h] for h in {0,1,2}^L (base-3 index): # orientations of the L-cycle
 * (edges i -- i+1 mod L, distinct edges even when L = 2) with in-degree h. */
static int64_t *cycle_table(int L) {
    int64_t sz = 1; for (int i = 0; i < L; i++) sz *= 3;
    int64_t *c = calloc(sz, sizeof(int64_t));
    for (int o = 0; o < (1 << L); o++) {
        int deg[32] = {0};
        for (int i = 0; i < L; i++) {
            if ((o >> i) & 1) deg[(i + 1) % L]++; else deg[i]++;
        }
        int64_t idx = 0, p = 1;
        for (int i = 0; i < L; i++) { idx += deg[i] * p; p *= 3; }
        c[idx]++;
    }
    return c;
}

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: m k [dumpN]\n"); return 1; }
    m = atoi(argv[1]); k = atoi(argv[2]); n = m * k;
    int dump = argc > 3;
    double t0 = now();
    P3[0] = 1; for (int i = 1; i < 40; i++) P3[i] = 3 * P3[i - 1];
    int64_t S3 = P3[n];
    int64_t *N = malloc(S3 * sizeof(int64_t));
    int64_t *cm = cycle_table(m), *ck = cycle_table(k);
    /* column tensor: site s = x + m*y ; column x has digits s = x + m*y, y=0..k-1 */
    #pragma omp parallel for schedule(static)
    for (int64_t i = 0; i < S3; i++) {
        int dig[40]; int64_t t = i;
        for (int s = 0; s < n; s++) { dig[s] = t % 3; t /= 3; }
        int64_t prod = 1;
        for (int x = 0; x < m && prod; x++) {
            int64_t h = 0;
            for (int y = 0; y < k; y++) h += dig[x + m * y] * P3[y];
            prod *= ck[h];
        }
        N[i] = prod;
    }
    /* row operators: row y = digits m*y .. m*y+m-1 ; maps w-digits to e = w + h - 1 */
    int64_t B = P3[m];
    int ntrip = 0; int64_t *te = NULL, *tw = NULL, *tc = NULL;
    for (int64_t e = 0; e < B; e++) for (int64_t h = 0; h < B; h++) {
        if (!cm[h]) continue;
        int64_t w = 0; int ok = 1;
        for (int i = 0; i < m; i++) {
            int ed = (e / P3[i]) % 3, hd = (h / P3[i]) % 3, wd = ed + 1 - hd;
            if (wd < 0 || wd > 2) { ok = 0; break; }
            w += wd * P3[i];
        }
        if (!ok) continue;
        te = realloc(te, (ntrip + 1) * sizeof(int64_t)); tw = realloc(tw, (ntrip + 1) * sizeof(int64_t)); tc = realloc(tc, (ntrip + 1) * sizeof(int64_t));
        te[ntrip] = e; tw[ntrip] = w; tc[ntrip] = cm[h]; ntrip++;
    }
    for (int y = 0; y < k; y++) {
        int64_t S = P3[m * y], nhi = S3 / (S * B);
        #pragma omp parallel
        {
            int64_t *g = malloc(B * sizeof(int64_t)), *out = malloc(B * sizeof(int64_t));
            #pragma omp for schedule(static) collapse(2)
            for (int64_t hi = 0; hi < nhi; hi++) for (int64_t lo = 0; lo < S; lo++) {
                int64_t base = hi * S * B + lo;
                for (int64_t l = 0; l < B; l++) { g[l] = N[base + l * S]; out[l] = 0; }
                for (int t = 0; t < ntrip; t++) out[te[t]] += tc[t] * g[tw[t]];
                for (int64_t l = 0; l < B; l++) N[base + l * S] = out[l];
            }
            free(g); free(out);
        }
    }
    double tbuild = now() - t0;
    /* checks: handshake (N(d)=0 unless sum d = 2n), reversal symmetry N(e) = N(2-e) => T symmetric */
    int64_t bad_sym = 0, bad_hs = 0; i128 tot = 0, z2 = 0;
    #pragma omp parallel for reduction(+:bad_sym,bad_hs)
    for (int64_t i = 0; i < S3; i++) {
        if (N[i] != N[S3 - 1 - i]) bad_sym++;
        if (N[i]) { int64_t t = i; int sd = 0; for (int s = 0; s < n; s++) { sd += t % 3; t /= 3; } if (sd != n) bad_hs++; }
    }
    for (int64_t i = 0; i < S3; i++) if (N[i]) {
        int64_t t = i; int ones = 0; for (int s = 0; s < n; s++) { ones += (t % 3 == 1); t /= 3; }
        tot += N[i]; z2 += ((i128)N[i] * N[i]) << ones;
    }
    char b1[64], b2[64]; pr128(tot, b1); pr128(z2, b2);
    printf("m=%d k=%d n=%d build=%.2fs sym_violations=%lld handshake_violations=%lld sumN=%s Z(m,k,2)=tr(T^2)=%s\n",
           m, k, n, tbuild, (long long)bad_sym, (long long)bad_hs, b1, b2);
    if (dump) {
        FILE *f = fopen(argv[3], "w");
        for (int64_t i = 0; i < S3; i++) fprintf(f, "%lld\n", (long long)N[i]);
        fclose(f);
    }
    /* sectors */
    int64_t c0 = (S3 - 1) / 2, NS = 1LL << n;
    i128 gnum = 0, gden = 1; double grho = 0; int gsec = -1;
    for (int j = 0; j <= n; j++) {
        double ts = now();
        int64_t cnt = 0;
        for (int64_t a = 0; a < NS; a++) if (__builtin_popcountll(a) == j) cnt++;
        int64_t *A3 = malloc(cnt * sizeof(int64_t));
        cnt = 0;
        for (int64_t a = 0; a < NS; a++) if (__builtin_popcountll(a) == j) {
            int64_t v = 0; for (int s = 0; s < n; s++) if ((a >> s) & 1) v += P3[s];
            A3[cnt++] = v;
        }
        double *v = malloc(cnt * sizeof(double)), *w = malloc(cnt * sizeof(double));
        for (int64_t i = 0; i < cnt; i++) v[i] = 1.0;
        double rmax = 0, rmin = 0; int it;
        for (it = 0; it < 20000; it++) {
            #pragma omp parallel for schedule(dynamic, 64)
            for (int64_t i = 0; i < cnt; i++) {
                const int64_t *Nb = N + (c0 - A3[i]);
                double s = 0; for (int64_t q = 0; q < cnt; q++) s += (double)Nb[A3[q]] * v[q];
                w[i] = s;
            }
            rmax = 0; rmin = 1e300; double mx = 0;
            for (int64_t i = 0; i < cnt; i++) { double r = w[i] / v[i]; if (r > rmax) rmax = r; if (r < rmin) rmin = r; if (w[i] > mx) mx = w[i]; }
            for (int64_t i = 0; i < cnt; i++) v[i] = w[i] / mx;
            if ((rmax - rmin) <= 2e-14 * rmax) break;
        }
        /* exact CW with integer vector */
        double vmx = 0; for (int64_t i = 0; i < cnt; i++) if (v[i] > vmx) vmx = v[i];
        int64_t *vi = malloc(cnt * sizeof(int64_t));
        for (int64_t i = 0; i < cnt; i++) { double x = llround(v[i] / vmx * 1099511627776.0); vi[i] = x < 1 ? 1 : (int64_t)x; }
        i128 *tv = malloc(cnt * sizeof(i128));
        #pragma omp parallel for schedule(dynamic, 64)
        for (int64_t i = 0; i < cnt; i++) {
            const int64_t *Nb = N + (c0 - A3[i]);
            i128 s = 0; for (int64_t q = 0; q < cnt; q++) s += (i128)Nb[A3[q]] * vi[q];
            tv[i] = s;
        }
        int64_t imax = 0, imin = 0;
        for (int64_t i = 1; i < cnt; i++) {
            if (tv[i] * vi[imax] > tv[imax] * vi[i]) imax = i;
            if (tv[i] * vi[imin] < tv[imin] * vi[i]) imin = i;
        }
        char sn[64], sd[64], ln[64], ld[64];
        pr128(tv[imax], sn); pr128((i128)vi[imax], sd); pr128(tv[imin], ln); pr128((i128)vi[imin], ld);
        printf("sector %2d size %8lld iters %5d rho~%.15g CWupper %s/%s CWlower %s/%s time %.2fs\n",
               j, (long long)cnt, it + 1, 0.5 * (rmax + rmin), sn, sd, ln, ld, now() - ts);
        fflush(stdout);
        if (tv[imax] * gden > gnum * vi[imax]) { gnum = tv[imax]; gden = vi[imax]; gsec = j; grho = 0.5 * (rmax + rmin); }
        free(A3); free(v); free(w); free(vi); free(tv);
    }
    char gn[64], gd[64]; pr128(gnum, gn); pr128(gden, gd);
    printf("GLOBAL rho~%.15g sector %d CWupper_all_sectors %s/%s total_time %.2fs\n", grho, gsec, gn, gd, now() - t0);
    return 0;
}
