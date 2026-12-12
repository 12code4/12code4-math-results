/* rv7_mf_harness.c -- referee test of the C implementation of Lemma MF (build_patterns in
 * g7f_window.c) against brute force.  notes/review-g7-2026-11-claude.md §3.
 *   gcc -O2 -o rv7_mf_harness rv7_mf_harness.c && ./rv7_mf_harness MMAX QMAX
 * For every M <= MMAX, prime p <= M and 1 <= c <= floor(log_p M) + 1 with p^c <= QMAX it compares
 * the list built by g7f_window.c with the set of pointwise-minimal patterns of
 *   { x -> min(v_p(r + x), c) (0 <= x < M; value c when p^c | r + x) : r mod p^c },
 * computed here by direct comparison of all p^c patterns (own code).  Reports any pattern missing
 * from the list, any listed pattern that is not minimal, and any duplicate in the list. */
#define main g7f_window_main
#include "g7f_window.c"
#undef main

static int myv(long y, int p, int c) { int v = 0; while (v < c && y % p == 0) { y /= p; v++; } return v; }

int main(int argc, char **argv) {
    int MMAX = argc > 1 ? atoi(argv[1]) : 64, QMAX = argc > 2 ? atoi(argv[2]) : 5000;
    long cases = 0, bad = 0, pats_total = 0;
    for (int m = 2; m <= MMAX; m++) {
        for (int p = 2; p <= m; p++) {
            int ip = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) ip = 0;
            if (!ip) continue;
            int fl = 0; long pw = 1; while (pw * p <= m) { pw *= p; fl++; }
            for (int c = 1; c <= fl + 1; c++) {
                long q = 1; for (int j = 0; j < c; j++) q *= p;
                if (q > QMAX) break;
                /* brute force: all patterns, as level bitsets (m <= 256: 4 words) */
                int W = (m + 63) / 64;
                unsigned long long *lev = calloc((size_t)q * (c + 1) * W, 8);
                for (long r = 0; r < q; r++) for (int x = 0; x < m; x++) {
                    int v = myv(r + x, p, c);   /* r + x >= 0; 0 mod p^c counts as c */
                    for (int w = 1; w <= v; w++) lev[((size_t)r * (c + 1) + w) * W + x / 64] |= 1ULL << (x % 64);
                }
                char *isMin = malloc(q), *firstCopy = malloc(q);
                for (long a = 0; a < q; a++) {
                    isMin[a] = 1; firstCopy[a] = 1;
                    for (long b = 0; b < q && (isMin[a] || firstCopy[a]); b++) {
                        if (a == b) continue;
                        int le = 1, eq = 1;
                        for (int w = 1; w <= c && le; w++) for (int k = 0; k < W; k++) {
                            unsigned long long A1 = lev[((size_t)a * (c + 1) + w) * W + k], B1 = lev[((size_t)b * (c + 1) + w) * W + k];
                            if (B1 & ~A1) { le = 0; break; }
                            if (A1 != B1) eq = 0;
                        }
                        if (le && !eq) isMin[a] = 0;
                        if (le && eq && b < a) firstCopy[a] = 0;
                    }
                }
                long nmin = 0; for (long a = 0; a < q; a++) if (isMin[a] && firstCopy[a]) nmin++;
                /* the pipeline's list */
                M = m; P[0] = p; C[0] = c; Q[0] = (int)q;
                build_patterns(0);
                int nl = npat[0];
                /* each listed pattern: find its brute-force class */
                char *hit = calloc(q, 1);
                for (int k = 0; k < nl; k++) {
                    long r0 = patr[0][k];
                    /* check the stored pattern equals the pattern of r0 computed here */
                    for (int x = 0; x < m; x++) if (pat[0][(long)k * m + x] != myv(r0 + x, p, c)) { bad++; printf("BAD value M=%d p=%d c=%d r=%ld\n", m, p, c, r0); break; }
                    if (!isMin[r0]) { bad++; printf("BAD not minimal M=%d p=%d c=%d r=%ld\n", m, p, c, r0); }
                    /* representative = first copy of its equality class */
                    long rep = r0;
                    for (long b = 0; b < q; b++) {
                        int eq = 1;
                        for (int w = 1; w <= c && eq; w++) for (int kk = 0; kk < W; kk++)
                            if (lev[((size_t)b * (c + 1) + w) * W + kk] != lev[((size_t)r0 * (c + 1) + w) * W + kk]) { eq = 0; break; }
                        if (eq) { rep = b; break; }
                    }
                    if (hit[rep]) { bad++; printf("BAD duplicate M=%d p=%d c=%d r=%ld\n", m, p, c, r0); }
                    hit[rep] = 1;
                }
                for (long a = 0; a < q; a++) if (isMin[a] && firstCopy[a] && !hit[a]) { bad++; printf("BAD missing M=%d p=%d c=%d r=%ld\n", m, p, c, a); }
                if (nl != nmin) printf("count M=%d p=%d c=%d list %d brute %ld\n", m, p, c, nl, nmin);
                pats_total += nl; cases++;
                free(patr[0]); free(pat[0]); free(hit); free(lev); free(isMin); free(firstCopy);
            }
        }
    }
    printf("# cases %ld, minimal patterns %ld, BAD %ld\n", cases, pats_total, bad);
    return bad != 0;
}
