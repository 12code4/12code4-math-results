/* cox_verify.c -- independent check of a coxeter_pt.c certificate for SAWs on the Cayley graph of the
 * affine Coxeter group G2~ (= the 4.6.12 lattice) or B2~ (= 4.8^2).
 * Written 2026-12-08 (Claude, overnight SAW lead) as a second implementation of the same specification,
 * with a different model of the group: elements are 3x3 integer matrices of the reflection representation
 * on the root lattice (generalised Cartan matrix of affine type, faithful), word length is computed by
 * descents (l(g s_i) < l(g) iff g(alpha_i) < 0), not by a BFS table, and vertex sets are compared as
 * group elements.  It shares no code with coxeter_pt.c.
 * Proof obligation checked for every state s of the automaton it builds (discovery order, as specified):
 *   x_s >= 1;  each child of each allowed step in each mode remembers only vertices of the extended walk
 *   (sets of group elements relative to the endpoint);  the allowed steps are exactly those whose new vertex
 *   is not remembered;  Q * sum_steps min_mode x[child] <= P * x_s  (exact).
 * Then the min-x automaton is a Lemma U automaton on a closed set containing the root, and mu <= P/Q.
 * Usage: cox_verify G2|B2 K DMAX P/Q xfile
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef unsigned __int128 u128;
typedef struct { int64_t a[9]; } Mat;   /* row-major, column j = image of alpha_j */
static Mat GS[3]; static int K, DMAX;
static inline Mat mul(const Mat *x, const Mat *y) { Mat z; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { int64_t s = 0; for (int k = 0; k < 3; k++) s += x->a[3 * i + k] * y->a[3 * k + j]; z.a[3 * i + j] = s; } return z; }
static inline int meq(const Mat *x, const Mat *y) { return !memcmp(x->a, y->a, sizeof x->a); }
static Mat I3 = {{1, 0, 0, 0, 1, 0, 0, 0, 1}};
static inline int neg_col(const Mat *g, int j) { int neg = 0, pos = 0; for (int i = 0; i < 3; i++) { if (g->a[3 * i + j] < 0) neg = 1; if (g->a[3 * i + j] > 0) pos = 1; } if (neg && pos) { fprintf(stderr, "mixed-sign root?\n"); exit(9); } return neg; }
static int ell(Mat g) { int l = 0; for (;;) { int i; for (i = 0; i < 3; i++) if (neg_col(&g, i)) break; if (i == 3) return l; g = mul(&g, &GS[i]); l++; if (l > 200) { fprintf(stderr, "ell runaway\n"); exit(9); } } }
static void setup(const int A[3][3]) {   /* s_i(alpha_j) = alpha_j - A[i][j] alpha_i */
    for (int i = 0; i < 3; i++) { Mat m = I3; for (int j = 0; j < 3; j++) m.a[3 * i + j] -= A[i][j]; GS[i] = m; }
}
/* prefix elements p_j = s_{w0} ... s_{w(j-1)}, j = 0..n */
static inline void prefixes(const int8_t *w, int n, Mat *p) { p[0] = I3; for (int j = 1; j <= n; j++) p[j] = mul(&p[j - 1], &GS[w[j - 1]]); }
/* relative-to-end element of vertex j: r_j = p_j^{-1} p_n = s_{wj} ... s_{w(n-1)} */
static inline void rel(const int8_t *w, int n, Mat *r) { r[n] = I3; for (int j = n - 1; j >= 0; j--) r[j] = mul(&GS[w[j]], &r[j + 1]); }

static int childv(const int8_t *w, int L, int t, int m, int8_t *e) {
    Mat p[64];
    prefixes(w, L, p);
    Mat nv = mul(&p[L], &GS[t]);
    for (int j = 0; j < L; j++) if (meq(&p[j], &nv)) return -1;
    int n = L + 1; memcpy(e, w, L); e[L] = (int8_t)t;
    for (;;) {
        prefixes(e, n, p);
        if (n + ell(p[n]) <= K) return n;    /* p_0 = 1, so d(v_0, v_n) = l(p_n) */
        if (m) {
            int done = 0;
            for (int jj = 0; jj < n && !done; jj++) for (int mm = 2; mm <= DMAX && !done; mm++) {
                int j = m == 1 ? jj : n - mm - jj; if (j < 0 || j + mm > n) continue;
                for (int u = 0; u < 3; u++) { Mat q = mul(&p[j], &GS[u]); if (meq(&q, &p[j + mm])) { e[j] = (int8_t)u; memmove(e + j + 1, e + j + mm, n - j - mm); n -= mm - 1; done = 1; break; } }
            }
            if (done) continue;
        }
        memmove(e, e + 1, n - 1); n--;
    }
}
/* own key: 2 bits per step + length; up to 28 steps in 64 bits is not enough for K=36 -> use 128-bit */
static inline u128 key(const int8_t *w, int n) { u128 k = (u128)n; for (int i = 0; i < n; i++) k = (k << 2) | (u128)w[i]; return k; }
static inline int unkey(u128 k, int8_t *w, int n) { for (int i = n - 1; i >= 0; i--) { w[i] = (int8_t)(k & 3); k >>= 2; } return n; }
static u128 *KY; static uint8_t *KL; static uint64_t NS, CAP; static uint32_t *HT; static uint64_t HM;
static inline uint64_t hk(u128 k) { uint64_t x = (uint64_t)k * 0x9E3779B97F4A7C15ULL ^ (uint64_t)(k >> 64) * 0xD6E8FEB86659FD93ULL; x ^= x >> 32; x *= 0xD6E8FEB86659FD93ULL; x ^= x >> 32; return x; }
static uint32_t ins(u128 k, int n) { uint64_t h = hk(k) & HM; while (HT[h] != 0xffffffffu) { if (KY[HT[h]] == k) return HT[h]; h = (h + 1) & HM; }
    if (NS >= CAP) { fprintf(stderr, "more states than the certificate\n"); exit(4); } KY[NS] = k; KL[NS] = (uint8_t)n; HT[h] = (uint32_t)NS; return (uint32_t)NS++; }
static uint32_t look(u128 k) { uint64_t h = hk(k) & HM; while (HT[h] != 0xffffffffu) { if (KY[HT[h]] == k) return HT[h]; h = (h + 1) & HM; } fprintf(stderr, "miss\n"); exit(6); }

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: cox_verify G2|B2 K DMAX P/Q xfile\n"); return 1; }
    if (!strcmp(argv[1], "G2")) { int A[3][3] = {{2, 0, -1}, {0, 2, -1}, {-1, -3, 2}}; setup(A); }   /* m01=2, m02=3, m12=6 */
    else if (!strcmp(argv[1], "B2")) { int A[3][3] = {{2, 0, -1}, {0, 2, -1}, {-2, -2, 2}}; setup(A); }   /* m01=2, m02=4, m12=4 */
    else return 1;
    K = atoi(argv[2]); DMAX = atoi(argv[3]); unsigned long long P, Q; sscanf(argv[4], "%llu/%llu", &P, &Q);
    double t0 = omp_get_wtime();
    for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++) { Mat a = mul(&GS[i], &GS[j]), b = a; int o = 1; while (!meq(&b, &I3) && o < 30) { b = mul(&b, &a); o++; } printf("m%d%d=%d ", i, j, o); }
    printf("K %d DMAX %d claim %llu/%llu\n", K, DMAX, P, Q);
    FILE *f = fopen(argv[5], "rb"); uint64_t nx; if (!f || fread(&nx, 8, 1, f) != 1) return 1;
    uint64_t *x = malloc(nx * 8); if (fread(x, 8, nx, f) != nx || fgetc(f) != EOF) { fprintf(stderr, "x size\n"); return 1; } fclose(f);
    CAP = nx; KY = malloc(CAP * 16); KL = malloc(CAP); int hb = 20; while ((1ULL << hb) < CAP * 3 / 2) hb++; HM = (1ULL << hb) - 1; HT = malloc((HM + 1) * 4); memset(HT, 0xff, (HM + 1) * 4);
    ins(0, 0);
    for (uint64_t q = 0; q < NS; q++) {         /* phase 1: discovery order */
        int8_t w[64], e[64]; int L = unkey(KY[q], w, KL[q]) ; (void)L;
        for (int t = 0; t < 3; t++) for (int m = 0; m < 3; m++) { int n = childv(w, KL[q], t, m, e); if (n < 0) break; ins(key(e, n), n); }
    }
    printf("phase 1: states %llu (certificate %llu) [%.0fs]\n", (unsigned long long)NS, (unsigned long long)nx, omp_get_wtime() - t0); fflush(stdout);
    if (NS != nx) { printf("FAIL: state count\n"); return 4; }
    uint64_t bad = 0, zero = 0, unsound = 0, badallow = 0, bn = 0, bd = 1;
    #pragma omp parallel reduction(+:bad,zero,unsound,badallow)
    {
        uint64_t ln = 0, ld = 1;
        #pragma omp for schedule(dynamic, 4096)
        for (uint64_t q = 0; q < NS; q++) {
            int8_t w[64], e[64], ex[64]; int L = KL[q]; unkey(KY[q], w, L);
            if (!x[q]) zero++;
            Mat rw[64]; rel(w, L, rw);
            u128 s = 0;
            for (int t = 0; t < 3; t++) {
                /* allowed iff the new vertex (relative element s_t seen from the old end) is not remembered */
                int hit = 0; for (int j = 0; j < L; j++) if (meq(&rw[j], &GS[t])) hit = 1;
                int n0 = childv(w, L, t, 0, e);
                if ((n0 < 0) != hit) badallow++;
                if (hit) continue;
                memcpy(ex, w, L); ex[L] = (int8_t)t; Mat rx[64]; rel(ex, L + 1, rx);
                uint64_t mn = UINT64_MAX;
                for (int m = 0; m < 3; m++) {
                    int n = childv(w, L, t, m, e); Mat rc[64]; rel(e, n, rc);
                    for (int i = 0; i <= n; i++) { int f2 = 0; for (int j = 0; j <= L + 1; j++) if (meq(&rc[i], &rx[j])) { f2 = 1; break; } if (!f2) { unsound++; break; } }
                    uint64_t xv = x[look(key(e, n))]; if (xv < mn) mn = xv;
                }
                s += mn;
            }
            if (s * Q > (u128)P * x[q]) bad++;
            if (s * ld > (u128)ln * x[q]) { ln = (uint64_t)s; ld = x[q]; }
        }
        #pragma omp critical
        if ((u128)ln * bd > (u128)bn * ld) { bn = ln; bd = ld; }
    }
    printf("rows %llu: zero x %llu, unsound children %llu, allowed-step mismatches %llu, violating rows %llu\nmax (Mx)_s/x_s = %llu/%llu\n",
           (unsigned long long)NS, (unsigned long long)zero, (unsigned long long)unsound, (unsigned long long)badallow, (unsigned long long)bad, (unsigned long long)bn, (unsigned long long)bd);
    int pass = !bad && !zero && !unsound && !badallow;
    printf("RESULT: %s mu <= %llu/%llu [wall %.0fs]\n", pass ? "CERTIFIED" : "NOT CERTIFIED", P, Q, omp_get_wtime() - t0);
    return pass ? 0 : 3;
}
