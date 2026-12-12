/* refg7m_f3cover_m2_claude.c -- referee R35 (Entry 169, Theorem F3 coverage), machine 2. Own code.
 *
 * Hint-free coverage check of Theorem F3 at one M.  Reads
 *   argv[1]  the DISTINCT fine vectors of all sets of A(M) (raw int8 records of R = 9 bytes, written by
 *            refg7m_enum_m2_claude, the R29 stage-1 enumeration): exponents of prod A at 2,3,5,7,11,13,17,19
 *            and k_23 = number of prime factors >= 23 with multiplicity;
 *   argv[2]  K lines, text "src M0 t e2 e3 e5 e7 e11 e13 e17 e19" (src = file index, for usage counts);
 *   argv[3]  M;  argv[4] output file for the Pareto maxima (text, 9 ints per line).
 * Computes the exact Pareto maxima Phi (own code) and, for every f in Phi, searches for a Theorem F3
 * certificate WITHOUT reading the authors' F/G lines:
 *   level P0 in {11,13,17,19,23}; c = c_P0(f) (coords p < P0); kappa = f_23 + sum_{P0<=p<23} f_p; need kappa <= 9;
 *   (i)  plain (s = 0, Theorem F2): c = 1, or a K line with M0 <= M, t + kappa <= 9 and c <= core;
 *   (ii) pieces: t = 0 with gamma = 1 (all of c absorbed), or a K line (M0 <= M, t + kappa <= 9) and pieces
 *        absorbing delta = (c - core)^+ : an ordered list (p_j, m_j), j = 1..s, p_j a prime in [P0, 23) used at
 *        most f_p times, m_j >= 2 a product of primes < P0, sum of the exponent vectors of the m_j = delta,
 *        (t + j) * p_j * m_j <= M.  Then gamma = c - delta = min(c, core) <= core, so H_M(gamma) <= t by
 *        Lemmas LCM and WL, and Theorem F3 applies with that t.  (Taking sum m_j = delta exactly and m_j >= 2 is
 *        no loss: lowering exponents of m_j keeps every room condition, and deleting a piece with m_j = 1 only
 *        lowers the index of the later pieces.)  The absorption search is exhaustive over all orders.
 * K lines are reduced first, per level and per exact t, to the Pareto maxima of their projections onto the
 * coords p < P0 (sound and complete: (i) and (ii) are monotone in the core for fixed t).
 * A point is reported in the first of: plain at any level (11, 13, 17, 19, 23), else pieces at any level.
 * R35b (2026-11-27): also records (source file, M0) of the representative K line of every certificate (USE line);
 * NSRC = 8 sources (the five of R35 plus close119/parta, partb, partc).  Search logic unchanged.
 * Build: gcc -O2 -o refg7m_f3cover_m2_claude refg7m_f3cover_m2_claude.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define R 9
#define T 9
#define NSRC 8      /* number of K-line source files (index from the driver) */
#define MAXM0 256
static const int PR[8] = {2, 3, 5, 7, 11, 13, 17, 19};
static const int LEV[5] = {11, 13, 17, 19, 23};
static const int LIX[5] = {4, 5, 6, 7, 8};   /* number of core coordinates at that level */
static int M;

typedef struct { int8_t c[R]; int s; } vec;
static int cmps(const void *a, const void *b) { return ((const vec *)b)->s - ((const vec *)a)->s; }

typedef struct { int t, src, M0; int8_t c[8]; } kl;
/* reduced K sets: per level L, per t (1..9): array of cores (projected) + src of one representative */
typedef struct { int n; int8_t (*c)[8]; int *src; int *m0; } kset;
static kset KS[5][10];

/* ---------- Pareto maxima of the fine vectors ---------- */
static long pareto(vec *v, long n, vec *fr) {
    qsort(v, n, sizeof(vec), cmps);
    long nf = 0;
    for (long i = 0; i < n; i++) {
        int dom = 0;
        for (long k = 0; k < nf; k++) {
            if (fr[k].s <= v[i].s) continue;      /* distinct vectors: a dominator has a strictly larger sum */
            int ge = 1;
            for (int j = 0; j < R; j++) if (fr[k].c[j] < v[i].c[j]) { ge = 0; break; }
            if (ge) { dom = 1; if (k > 0) { vec t = fr[k]; memmove(fr + 1, fr, k * sizeof(vec)); fr[0] = t; } break; }
        }
        if (!dom) fr[nf++] = v[i];
    }
    return nf;
}

/* ---------- K reduction ---------- */
static int geq(const int8_t *a, const int8_t *b, int d) { for (int j = 0; j < d; j++) if (a[j] < b[j]) return 0; return 1; }
static void build_kset(kl *K, int nk, int L, int t) {
    int d = LIX[L];
    int8_t (*c)[8] = malloc((nk + 1) * sizeof *c); int *src = malloc((nk + 1) * sizeof(int)); int *sm = malloc((nk + 1) * sizeof(int));
    int *m0 = malloc((nk + 1) * sizeof(int));
    int n = 0;
    /* collect, sorted by projected sum descending (simple insertion via qsort on index) */
    int *idx = malloc((nk + 1) * sizeof(int)); int m = 0;
    for (int i = 0; i < nk; i++) if (K[i].t == t && K[i].M0 <= M) idx[m++] = i;
    /* sort idx by projected sum desc */
    int *ps = malloc((nk + 1) * sizeof(int));
    for (int i = 0; i < nk; i++) { ps[i] = 0; for (int j = 0; j < d; j++) ps[i] += K[i].c[j]; }
    for (int a = 1; a < m; a++) { int x = idx[a], b = a - 1; while (b >= 0 && ps[idx[b]] < ps[x]) { idx[b + 1] = idx[b]; b--; } idx[b + 1] = x; }
    for (int a = 0; a < m; a++) {
        int i = idx[a], dom = 0;
        for (int k = 0; k < n && !dom; k++) if (geq(c[k], K[i].c, d)) dom = 1;
        if (!dom) { memset(c[n], 0, 8); memcpy(c[n], K[i].c, d); src[n] = K[i].src; m0[n] = K[i].M0; sm[n] = ps[i]; n++; }
    }
    KS[L][t].n = n; KS[L][t].c = c; KS[L][t].src = src; KS[L][t].m0 = m0;
    free(idx); free(ps); free(sm);
}

/* ---------- absorption search ---------- */
static int absorb(int8_t *dl, int d, int t, int j, int *cnt /* per index 4..7 */, int P0ix) {
    int z = 1; for (int i = 0; i < d; i++) if (dl[i]) { z = 0; break; }
    if (z) return 1;
    if ((long)(t + j) * LEV[P0ix] * 2 > M) return 0;     /* no piece with m >= 2 fits at position j */
    for (int pi = LIX[P0ix]; pi < 8; pi++) {           /* large prime p = PR[pi] in [P0, 23) */
        if (!cnt[pi]) continue;
        int cap = M / ((t + j) * PR[pi]);              /* m_j <= cap */
        if (cap < 2) continue;
        /* enumerate nonzero e <= dl (coords < d) with value <= cap */
        int8_t e[8] = {0};
        for (;;) {
            /* increment e like an odometer with value bound */
            int i = 0;
            for (; i < d; i++) {
                if (e[i] < dl[i]) {
                    e[i]++;
                    long v = 1; for (int k = 0; k < d && v <= cap; k++) for (int r = 0; r < e[k] && v <= cap; r++) v *= PR[k];
                    if (v <= cap) break;
                }
                e[i] = 0;
            }
            if (i == d) break;
            int8_t nd[8]; for (int k = 0; k < d; k++) nd[k] = dl[k] - e[k];
            cnt[pi]--;
            int ok = absorb(nd, d, t, j + 1, cnt, P0ix);
            cnt[pi]++;
            if (ok) return 1;
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc >= 2 && !strcmp(argv[1], "--test")) {   /* unit test of absorb(): lines "M L t c11 c13 c17 c19 d2 .. d19" */
        int L, tt, cn[4], dd[8];
        while (scanf("%d %d %d %d %d %d %d %d %d %d %d %d %d %d %d", &M, &L, &tt, cn, cn + 1, cn + 2, cn + 3,
                     dd, dd + 1, dd + 2, dd + 3, dd + 4, dd + 5, dd + 6, dd + 7) == 15) {
            int cnt[8] = {0}; int8_t dl[8] = {0};
            for (int j = LIX[L]; j < 8; j++) cnt[j] = cn[j - 4];
            for (int j = 0; j < LIX[L]; j++) dl[j] = (int8_t)dd[j];
            printf("%d\n", absorb(dl, LIX[L], tt, 1, cnt, L));
        }
        return 0;
    }
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    M = atoi(argv[3]);
    FILE *f = fopen(argv[1], "rb"); if (!f) return 2;
    fseek(f, 0, SEEK_END); long n = ftell(f) / R; fseek(f, 0, SEEK_SET);
    vec *v = malloc((n + 1) * sizeof(vec)), *fr = malloc((n + 1) * sizeof(vec));
    for (long i = 0; i < n; i++) {
        if (fread(v[i].c, 1, R, f) != R) return 2;
        v[i].s = 0; for (int j = 0; j < R; j++) v[i].s += v[i].c[j];
    }
    fclose(f);
    long nf = pareto(v, n, fr);
    FILE *o = fopen(argv[4], "w");
    for (long k = 0; k < nf; k++) { for (int j = 0; j < R; j++) fprintf(o, j ? " %d" : "%d", fr[k].c[j]); fputc('\n', o); }
    fclose(o);

    FILE *kf = fopen(argv[2], "r"); if (!kf) return 3;
    int cap = 1 << 16, nk = 0, src, M0, t, e[8]; kl *K = malloc(cap * sizeof(kl));
    while (fscanf(kf, "%d %d %d %d %d %d %d %d %d %d %d", &src, &M0, &t, e, e + 1, e + 2, e + 3, e + 4, e + 5, e + 6, e + 7) == 11) {
        if (t < 1 || t > T || M0 > M) continue;
        if (src < 0 || src >= NSRC || M0 < 0 || M0 >= MAXM0) { fprintf(stderr, "bad K record\n"); return 3; }     /* t >= 1 for every K line (nonempty core); M0 <= M (Lemma WL) */
        if (nk == cap) { cap *= 2; K = realloc(K, cap * sizeof(kl)); }
        K[nk].t = t; K[nk].src = src; K[nk].M0 = M0; for (int j = 0; j < 8; j++) K[nk].c[j] = (int8_t)e[j];
        nk++;
    }
    fclose(kf);
    for (int L = 0; L < 5; L++) for (int tt = 1; tt <= T; tt++) build_kset(K, nk, L, tt);

    long plain[5] = {0}, piec[5] = {0}, piec0 = 0, empty = 0, unc = 0, nsrc_plain[NSRC] = {0}, nsrc_piece[NSRC] = {0};
    long maxs = 0, hist_s[10] = {0};
    static long use[NSRC][MAXM0];   /* (src, M0) of the representative K line of each certificate (R35b) */
    for (long k = 0; k < nf; k++) {
        const int8_t *x = fr[k].c;
        int done = 0;
        /* (i) plain at every level */
        for (int L = 0; L < 5 && !done; L++) {
            int d = LIX[L], kap = x[8], nz = 0;
            for (int j = d; j < 8; j++) kap += x[j];
            if (kap > T) continue;
            for (int j = 0; j < d; j++) nz |= x[j];
            if (!nz) { done = 1; plain[L]++; empty++; break; }
            for (int tt = 1; tt + kap <= T && !done; tt++) {
                kset *S = &KS[L][tt];
                for (int i = 0; i < S->n; i++) if (geq(S->c[i], x, d)) { done = 1; plain[L]++; nsrc_plain[S->src[i]]++; use[S->src[i]][S->m0[i]]++; break; }
            }
        }
        /* (ii) pieces at every level (compile with -DNOPIECES for the Theorem-F2-only control) */
#ifndef NOPIECES
        for (int L = 0; L < 5 && !done; L++) {
            int d = LIX[L], kap = x[8];
            for (int j = d; j < 8; j++) kap += x[j];
            if (kap > T) continue;
            int cnt[8] = {0}; for (int j = d; j < 8; j++) cnt[j] = x[j];
            int8_t dl[8];
            memcpy(dl, x, 8);
            if (absorb(dl, d, 0, 1, cnt, L)) { done = 1; piec[L]++; piec0++; break; }   /* gamma = 1, t = 0 */
            for (int tt = 1; tt + kap <= T && !done; tt++) {
                if ((long)(tt + 1) * LEV[L] * 2 > M) break;  /* no piece fits for this or larger t */
                kset *S = &KS[L][tt];
                for (int i = 0; i < S->n; i++) {
                    for (int j = 0; j < d; j++) dl[j] = x[j] > S->c[i][j] ? x[j] - S->c[i][j] : 0;
                    int c2[8]; memcpy(c2, cnt, sizeof c2);
                    if (absorb(dl, d, tt, 1, c2, L)) { done = 1; piec[L]++; nsrc_piece[S->src[i]]++; use[S->src[i]][S->m0[i]]++; break; }
                }
            }
        }
#endif
        if (!done) {
            unc++;
            printf("UNCOVERED"); for (int j = 0; j < R; j++) printf(" %d", x[j]); printf("\n");
        }
    }
    (void)maxs; (void)hist_s;
    printf("M %d distinct %ld maxima %ld klines_used_pool %d", M, n, nf, nk);
    printf(" plain");
    for (int L = 0; L < 5; L++) printf(" %ld", plain[L]);
    printf(" (empty %ld) pieces", empty);
    for (int L = 0; L < 5; L++) printf(" %ld", piec[L]);
    printf(" (t0 %ld) uncovered %ld\n", piec0, unc);
    printf("SRC plain");
    for (int s = 0; s < NSRC; s++) printf(" %ld", nsrc_plain[s]);
    printf(" pieces");
    for (int s = 0; s < NSRC; s++) printf(" %ld", nsrc_piece[s]);
    printf("\n");
    printf("USE");
    for (int s = 0; s < NSRC; s++) for (int m = 0; m < MAXM0; m++) if (use[s][m]) printf(" %d:%d:%ld", s, m, use[s][m]);
    printf("\n");
    return 0;
}
