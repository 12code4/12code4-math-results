/* Certified Perron root of T_k (proper q-colourings of P_k, T(a,b)=prod[a_i!=b_i]).
 *
 * Independent audit code. Matvec by a sweep over positions:
 *   h_j(a_1..a_j ; b_j..b_k) = [b_j != a_j] * sum_{b_1..b_{j-1}} [b proper, b_i != a_i, i<j] v(b)
 *   h_{j+1}(a_1..a_{j+1}; b_{j+1}..) = [b_{j+1}!=a_{j+1}] sum_{b_j != a_j, b_j != b_{j+1}} h_j(...)
 *   (Tv)(a) = sum_{b_k != a_k} h_k(a; b_k)
 * Outputs only for a_1=0, a_2=1 (colour symmetry). The iterate is a function of the
 * first-appearance canonical form, hence exactly S_q-invariant, so (Tv) is exactly S_q-invariant
 * and canonical outputs suffice for Collatz-Wielandt.
 *
 * Rounding: all terms are nonnegative; every output is a sum computed by at most
 * n = (k-1)(q-3) + (q-2) sequential additions along any path, so the computed value c satisfies
 * c in X[(1-u)^n, (1+u)^n] (X exact).  Ratio r = fl(c/w).  Then X/w in r*[1-f, 1+f], f = 2(n+2)u.
 *
 * usage: lam q k maxit tol shift [vecfile_in] [vecfile_out]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <omp.h>

static int q, k, D;
static int64_t pw[64];

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
    q = atoi(argv[1]); k = atoi(argv[2]);
    long maxit = atol(argv[3]); double tol = atof(argv[4]); double shift = atof(argv[5]);
    const char *fin = argc > 6 ? argv[6] : NULL;
    const char *fout = argc > 7 ? argv[7] : NULL;
    D = q - 1;
    if (k < 3) { fprintf(stderr, "k>=3 required\n"); return 1; }
    pw[0] = 1; for (int i = 1; i < 64; i++) pw[i] = pw[i-1] * D;
    int64_t NS = (int64_t)q * pw[k-1];      /* |S_k| */
    int64_t NB = pw[k-1];                    /* buffer size for h_j, j>=2 */
    int64_t NPk = pw[k-2];                   /* prefixes of length k with a1=0,a2=1 */
    fprintf(stderr, "q=%d k=%d |S_k|=%lld NPk=%lld threads=%d\n", q, k, (long long)NS, (long long)NPk, omp_get_max_threads());

    double *v = malloc(sizeof(double) * NS);
    double *hA = malloc(sizeof(double) * NB), *hB = malloc(sizeof(double) * NB);
    double *out = malloc(sizeof(double) * NPk), *w = malloc(sizeof(double) * NPk);
    uint32_t *map = malloc(sizeof(uint32_t) * NS);
    unsigned char *lastA = malloc(NPk), *lastB = malloc(NPk);
    unsigned char *iscan = malloc(NPk);
    if (!v || !hA || !hB || !out || !w || !map || !lastA || !lastB || !iscan) { fprintf(stderr, "oom\n"); return 1; }

    /* canonical map: for each full string b, index (prefix-table) of its first-appearance canonical form */
    #pragma omp parallel for schedule(static)
    for (int64_t idx = 0; idx < NS; idx++) {
        int b[64]; int64_t t = idx;
        for (int i = k - 1; i >= 1; i--) { b[i] = (int)(t % D); t /= D; } /* temp: diffs */
        b[0] = (int)t;
        for (int i = 1; i < k; i++) b[i] = (b[i-1] + 1 + b[i]) % q;
        int perm[16]; for (int c = 0; c < q; c++) perm[c] = -1;
        int nxt = 0; int c[64];
        for (int i = 0; i < k; i++) { if (perm[b[i]] < 0) perm[b[i]] = nxt++; c[i] = perm[b[i]]; }
        int64_t P = 0;
        for (int i = 2; i < k; i++) P = P * D + ((c[i] - c[i-1] - 1 + 2*q) % q);
        map[idx] = (uint32_t)P;
    }
    /* canonical prefixes: string with a1=0,a2=1 and given diffs is canonical iff map of it equals itself */
    for (int64_t P = 0; P < NPk; P++) {
        int64_t full = 0 * pw[k-1] + 0 * pw[k-2] + P;          /* b1=0, d2=0 -> b2=1 */
        iscan[P] = (map[full] == (uint32_t)P);
    }
    int64_t ncan = 0; for (int64_t P = 0; P < NPk; P++) ncan += iscan[P];
    fprintf(stderr, "canonical classes: %lld\n", (long long)ncan);

    /* initial w */
    if (fin) {
        FILE *f = fopen(fin, "rb");
        if (!f || fread(w, sizeof(double), NPk, f) != (size_t)NPk) { fprintf(stderr, "bad vec in\n"); return 1; }
        fclose(f);
    } else for (int64_t P = 0; P < NPk; P++) w[P] = 1.0;

    const double u = ldexp(1.0, -53);
    const int nadd = (k - 1) * (q - 3) + (q - 2);
    const double f = 2.0 * (nadd + 2) * u;
    double best_lo = 0, best_hi = INFINITY;

    for (long it = 1; it <= maxit; it++) {
        /* v(b) = w[map b] */
        #pragma omp parallel for schedule(static)
        for (int64_t i = 0; i < NS; i++) v[i] = w[map[i]];
        /* h_1 = v + D^{k-1} (a1 = 0, b1 = 1+e) */
        const double *src = v + pw[k-1];
        double *dst = hA;
        lastA[0] = 0;
        int64_t NP = 1; /* prefixes of length j */
        for (int j = 1; j <= k - 1; j++) {
            int64_t L = pw[k-j-1];            /* block length */
            int nd = (j == 1) ? 1 : D;        /* choices for a_{j+1} */
            int64_t nblocks = NP * nd * D;
            unsigned char *lastS = (j % 2) ? lastA : lastB, *lastD = (j % 2) ? lastB : lastA;
            #pragma omp parallel for schedule(dynamic, 1) if (nblocks >= 8)
            for (int64_t blk = 0; blk < nblocks; blk++) {
                int64_t P = blk / (nd * D); int rem = (int)(blk % (nd * D));
                int dp = rem / D, ep = rem % D;
                int aj = lastS[P];
                int aj1 = (j == 1) ? 1 : (aj + 1 + dp) % q;
                int64_t Pn = (j == 1) ? 0 : P * D + dp;
                int bj1 = (aj1 + 1 + ep) % q;
                double *o = dst + (Pn * D + ep) * L;
                const double *s[16]; int ns = 0;
                for (int bj = 0; bj < q; bj++) {
                    if (bj == aj || bj == bj1) continue;
                    int e = (bj - aj - 1 + 2*q) % q, dd = (bj1 - bj - 1 + 2*q) % q;
                    s[ns++] = src + P * pw[k-j+1] + (int64_t)e * pw[k-j] + (int64_t)dd * L;
                }
                if (ep == 0) lastD[Pn] = (unsigned char)aj1;
                if (nblocks >= 8) {
                    for (int64_t r = 0; r < L; r++) { double acc = s[0][r]; for (int m = 1; m < ns; m++) acc += s[m][r]; o[r] = acc; }
                } else {
                    #pragma omp parallel for schedule(static)
                    for (int64_t r = 0; r < L; r++) { double acc = s[0][r]; for (int m = 1; m < ns; m++) acc += s[m][r]; o[r] = acc; }
                }
            }
            NP = (j == 1) ? 1 : NP * D;
            src = dst; dst = (dst == hA) ? hB : hA;
        }
        /* final: out[P] = sum_e h_k[P*D+e] */
        #pragma omp parallel for schedule(static)
        for (int64_t P = 0; P < NPk; P++) { double acc = src[P*D]; for (int e = 1; e < D; e++) acc += src[P*D+e]; out[P] = acc; }

        /* Collatz-Wielandt over canonical classes */
        double rmin = INFINITY, rmax = 0, wmin = INFINITY, wmax = 0;
        #pragma omp parallel for reduction(min:rmin,wmin) reduction(max:rmax,wmax)
        for (int64_t P = 0; P < NPk; P++) if (iscan[P]) {
            double r = out[P] / w[P];
            if (r < rmin) rmin = r; if (r > rmax) rmax = r;
            if (w[P] < wmin) wmin = w[P]; if (w[P] > wmax) wmax = w[P];
        }
        double lo = nextafter(rmin * (1.0 - f), 0.0), hi = nextafter(rmax * (1.0 + f), INFINITY);
        int valid = (wmin > 1e-290) && (rmin > 0);
        if (valid && lo > best_lo) best_lo = lo;
        if (valid && hi < best_hi) best_hi = hi;
        if (it % 10 == 0 || it == 1 || (best_hi - best_lo) < tol * best_lo)
            fprintf(stderr, "it %ld lo %.17g hi %.17g rel %.3e best_rel %.3e wmin/wmax %.3e\n", it, lo, hi, (hi-lo)/lo, (best_hi-best_lo)/best_lo, wmin/wmax);
        if ((best_hi - best_lo) < tol * best_lo) break;
        /* next iterate: w <- (out + shift*w) / max */
        double mx = 0;
        #pragma omp parallel for reduction(max:mx)
        for (int64_t P = 0; P < NPk; P++) if (iscan[P]) { double t = out[P] + shift * w[P]; if (t > mx) mx = t; }
        #pragma omp parallel for schedule(static)
        for (int64_t P = 0; P < NPk; P++) w[P] = iscan[P] ? (out[P] + shift * w[P]) / mx : 0.0;
    }
    printf("q=%d k=%d lo=%.17g hi=%.17g relwidth=%.3e nadd=%d\n", q, k, best_lo, best_hi, (best_hi-best_lo)/best_lo, nadd);
    if (fout) { FILE *fo = fopen(fout, "wb"); fwrite(w, sizeof(double), NPk, fo); fclose(fo); }
    return 0;
}
