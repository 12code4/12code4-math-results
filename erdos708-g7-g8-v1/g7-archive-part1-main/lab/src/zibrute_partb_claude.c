/* zibrute_partb_claude.c -- lane "g(7) part B set lemma" (Claude Opus 5.5 agent), 2026-11-27.
 * Brute-force validation of Lemma ZK, of the pair-peel step and of Theorem ZI on small M
 * (notes/g7-partb-setlemma-2026-11-claude.md).  Written from the definitions (Entry 0 sec. 1).
 *
 * h(S, I) = min |B|, B subset of I, prod S | prod B, I = {x+1, ..., x+L}.  Exact, by a 0/1 DP over capped
 * valuation vectors (mixed radix over the primes of prod A with caps e_p(A); each t in I used at most once).
 * For a subset S of A the same window and the caps e_p(S) are used.
 *
 * Checks, for random A (n = 3..7, L = max A in [LLO, LHI]) and windows x (random, plus adversarial starts
 * next to multiples of high prime powers):
 *   (K1) Lemma ZK:  for every S subset of A, a in S:  h(S) <= h(S\a) + max(1, kappa(r_S(a), h(S\a)))
 *   (K2) pair peel: for every S, T subset S, |T| = 2: h(S) <= h(S\T) + kappa(prod T, h(S\T))   (Peeling Lemma)
 *   (K3) Theorem ZI with NO base bounds (only H(empty) = 0, ZK steps and pair peels): h(A) <= H0(A)
 *   (K4) Theorem ZI with the base bounds g = 1, 2, 4, 5, 6, 8 (n <= 6): h(A) <= H(A)
 * kappa(G, h) = least k with G W'-packable at (h, k) for window length L (refenum's definition: composite
 * pieces, sorted descending, q_(i) <= L/(h+i); any number of prime pieces, one element each).
 * Negative controls: (N1) the ZK bound with kappa computed at h(S\a) - 1 (caps one step larger);
 * (N2) ZK with r replaced by 1 (cost 1 always).  Both must show violations, so the test has teeth.
 * Usage: ./zib SEED NSETS LLO LHI NWIN
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int spf[100000];
static unsigned long long rs;
static unsigned long long rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static long long L;

typedef struct { int np; int p[16]; int e[16]; } fac_t;
static void factor(long long x, fac_t *f) { f->np = 0; while (x > 1) { int p = spf[x], e = 0; while (x % p == 0) { x /= p; e++; } f->p[f->np] = p; f->e[f->np] = e; f->np++; } }
static void fmul(fac_t *a, const fac_t *b) {
    for (int i = 0; i < b->np; i++) { int j; for (j = 0; j < a->np; j++) if (a->p[j] == b->p[i]) { a->e[j] += b->e[i]; break; }
        if (j == a->np) { a->p[a->np] = b->p[i]; a->e[a->np] = b->e[i]; a->np++; } }
}
static int fomega(const fac_t *f) { int s = 0; for (int i = 0; i < f->np; i++) s += f->e[i]; return s; }

/* W'-packable (copied semantics of refenum's pk_rec, re-implemented) */
static int pk(int *e, const int *p, int np, int r, int i, int kleft, long long prevmax) {
    int om = 0; for (int j = 0; j < np; j++) om += e[j];
    if (om <= kleft) return 1;
    if (kleft == 0) return 0;
    long long cap = L / (r + i); if (cap > prevmax) cap = prevmax;
    if (cap < 4) return 0;
    int d[16] = {0};
    while (1) {
        int j = 0; while (j < np) { d[j]++; if (d[j] <= e[j]) break; d[j] = 0; j++; }
        if (j == np) break;
        long long v = 1; int od = 0, ok = 1;
        for (int t = 0; t < np && ok; t++) for (int u = 0; u < d[t]; u++) { v *= p[t]; od++; if (v > cap) { ok = 0; break; } }
        if (!ok || od < 2) continue;
        for (int t = 0; t < np; t++) e[t] -= d[t];
        int res = pk(e, p, np, r, i + 1, kleft - 1, v);
        for (int t = 0; t < np; t++) e[t] += d[t];
        if (res) return 1;
    }
    return 0;
}
static int kappa(const fac_t *G, int h) {
    int e[16], p[16]; for (int j = 0; j < G->np; j++) { e[j] = G->e[j]; p[j] = G->p[j]; }
    for (int k = 0; k < 40; k++) if (pk(e, p, G->np, h, 1, k, (long long)4e18)) return k;
    return 99;
}

/* ---- exact h on a window ---- */
#define MAXST (1 << 20)
static int A[8], n;
static fac_t F[8];
static int P[16], np_, cap[16];     /* primes of prod A, caps e_p(A) */
static unsigned char dist[MAXST], nd[MAXST];
static int vt[200][16];             /* capped valuations of the window elements */

static int exact_h(int mask) {      /* h(S, I) for S = elements in mask, on the current window */
    int c[16], rad[16], st = 1;
    for (int j = 0; j < np_; j++) { c[j] = 0; for (int i = 0; i < n; i++) if (mask >> i & 1) for (int t = 0; t < F[i].np; t++) if (F[i].p[t] == P[j]) c[j] += F[i].e[t]; }
    for (int j = 0; j < np_; j++) { rad[j] = st; st *= (c[j] + 1); }
    if (st > MAXST) return -1;
    memset(dist, 255, st); dist[0] = 0;
    for (int t = 0; t < L; t++) {
        int any = 0; for (int j = 0; j < np_; j++) if (vt[t][j] && c[j]) any = 1;
        if (!any) continue;
        memcpy(nd, dist, st);
        for (int s = 0; s < st; s++) if (dist[s] != 255) {
            int s2 = 0;
            for (int j = 0; j < np_; j++) { int cur = (s / rad[j]) % (c[j] + 1), v = vt[t][j] < c[j] ? vt[t][j] : c[j]; int nv = cur + v; if (nv > c[j]) nv = c[j]; s2 += nv * rad[j]; }
            if (nd[s2] > dist[s] + 1) nd[s2] = dist[s] + 1;
        }
        memcpy(dist, nd, st);
    }
    return dist[st - 1];
}

static const int gb[8] = {0, 1, 2, 4, 5, 6, 8, 99};
static int shared_part(int mask, int i, fac_t *r) {   /* r_S(a_i), S = mask */
    r->np = 0;
    for (int j = 0; j < F[i].np; j++) { int p = F[i].p[j], s = 0;
        for (int t = 0; t < n; t++) if (t != i && (mask >> t & 1) && A[t] % p == 0) s = 1;
        if (s) { r->p[r->np] = p; r->e[r->np] = F[i].e[j]; r->np++; } }
    return fomega(r);
}
static int Hdp(int usebase) {   /* Theorem ZI bound, window-free */
    int H[256]; H[0] = 0;
    for (int mask = 1; mask < (1 << n); mask++) {
        int best = usebase ? gb[__builtin_popcount(mask)] : 99;
        for (int i = 0; i < n; i++) if (mask >> i & 1) {
            int rest = mask & ~(1 << i); fac_t r; shared_part(mask, i, &r);
            int k = kappa(&r, H[rest]); if (k < 1) k = 1;
            if (H[rest] + k < best) best = H[rest] + k;
        }
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if ((mask >> i & 1) && (mask >> j & 1) && __builtin_popcount(mask) >= 3) {
            int rest = mask & ~(1 << i) & ~(1 << j); fac_t G = F[i]; fmul(&G, &F[j]);
            int k = kappa(&G, H[rest]); if (H[rest] + k < best) best = H[rest] + k;
        }
        H[mask] = best;
    }
    return H[(1 << n) - 1];
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: zib SEED NSETS LLO LHI NWIN\n"); return 1; }
    rs = strtoull(argv[1], 0, 10) * 2654435761ULL + 99; int nsets = atoi(argv[2]), llo = atoi(argv[3]), lhi = atoi(argv[4]), nwin = atoi(argv[5]);
    for (int i = 2; i < 100000; i++) if (!spf[i]) for (int j = i; j < 100000; j += i) if (!spf[j]) spf[j] = i;
    long long k1 = 0, k1v = 0, k1k2 = 0, k1tight = 0, k2 = 0, k2v = 0, k3 = 0, k3v = 0, k4 = 0, k4v = 0, n1v = 0, n2v = 0, skip = 0, k3tight = 0;
    for (int it = 0; it < nsets; it++) {
        L = llo + rnd() % (lhi - llo + 1);
        n = 3 + rnd() % 5;
        int smooth = rnd() % 2;
        /* random distinct elements in [4, L-1], max = L */
        int ok = 1; A[n - 1] = (int)L;
        for (int i = 0; i < n - 1; i++) {
            int x, tries = 0;
            do { x = 4 + rnd() % (L - 4); tries++; int big = 0; fac_t f; factor(x, &f); for (int t = 0; t < f.np; t++) if (f.p[t] > 13) big = 1;
                 if (smooth && big && tries < 200) continue;
                 int dup = 0; for (int j = 0; j < i; j++) if (A[j] == x) dup = 1; if (!dup) break; } while (tries < 400);
            A[i] = x; for (int j = 0; j < i; j++) if (A[j] == x) ok = 0;
        }
        if (!ok) { skip++; continue; }
        for (int i = 0; i < n; i++) factor(A[i], &F[i]);
        fac_t PA; PA.np = 0; for (int i = 0; i < n; i++) fmul(&PA, &F[i]);
        np_ = PA.np; for (int j = 0; j < np_; j++) { P[j] = PA.p[j]; cap[j] = PA.e[j]; }
        int H0 = Hdp(0), H = Hdp(1);
        for (int w = 0; w < nwin; w++) {
            long long x;
            if (w % 2 == 0) x = rnd() % 1000000000000LL;
            else { /* adversarial: start just after / end just before a multiple of a high power */
                int j = rnd() % np_; long long q = 1; for (int u = 0; u < cap[j]; u++) q *= P[j];
                long long base = (rnd() % 1000000LL) * q; x = (rnd() % 2) ? base : base - L; if (x < 0) x += q; }
            for (int t = 0; t < L; t++) { long long v = x + 1 + t; for (int j = 0; j < np_; j++) { int e = 0; long long u = v; while (e < cap[j] && u % P[j] == 0) { u /= P[j]; e++; } vt[t][j] = e; } }
            int hm[256]; int bad = 0;
            for (int mask = 0; mask < (1 << n); mask++) { hm[mask] = exact_h(mask); if (hm[mask] < 0) bad = 1; }
            if (bad) { skip++; continue; }
            for (int mask = 1; mask < (1 << n); mask++) {
                for (int i = 0; i < n; i++) if (mask >> i & 1) {
                    int rest = mask & ~(1 << i); fac_t r; shared_part(mask, i, &r);
                    int k = kappa(&r, hm[rest]); int kk = k < 1 ? 1 : k;
                    k1++; if (k >= 2) k1k2++;
                    if (hm[mask] > hm[rest] + kk) { k1v++; printf("K1 VIOLATION L %lld x %lld mask %d a %d h %d h' %d k %d\n", L, x, mask, A[i], hm[mask], hm[rest], k); }
                    if (k >= 2 && hm[mask] == hm[rest] + kk) k1tight++;
                    if (hm[rest] >= 1) { int kn = kappa(&r, hm[rest] - 1); if (kn < 1) kn = 1; if (hm[mask] > hm[rest] + kn) n1v++; }
                    if (hm[mask] > hm[rest] + 1) n2v++;
                }
                for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if ((mask >> i & 1) && (mask >> j & 1)) {
                    int rest = mask & ~(1 << i) & ~(1 << j); fac_t G = F[i]; fmul(&G, &F[j]);
                    int k = kappa(&G, hm[rest]); k2++;
                    if (hm[mask] > hm[rest] + k) { k2v++; printf("K2 VIOLATION L %lld x %lld mask %d pair %d %d h %d h'' %d k %d\n", L, x, mask, A[i], A[j], hm[mask], hm[rest], k); }
                }
            }
            int full = (1 << n) - 1;
            k3++; if (hm[full] > H0) { k3v++; printf("K3 VIOLATION L %lld x %lld h %d H0 %d\n", L, x, hm[full], H0); }
            if (hm[full] == H0) k3tight++;
            k4++; if (hm[full] > H) { k4v++; printf("K4 VIOLATION L %lld x %lld h %d H %d\n", L, x, hm[full], H); }
        }
    }
    printf("SUMMARY K1 %lld (kappa>=2 %lld, tight %lld) viol %lld | K2 %lld viol %lld | K3 %lld (tight %lld) viol %lld | K4 %lld viol %lld | controls N1 %lld N2 %lld | skipped %lld\n",
           k1, k1k2, k1tight, k1v, k2, k2v, k3, k3tight, k3v, k4, k4v, n1v, n2v, skip);
    return 0;
}
