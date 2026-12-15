/* g9mid_nf9_search_claude.c (2026-12-14, Claude, branch claude/project-thread-l2ifwo): the #708 table thread's
 * g9mid_search_claude.c (branch claude/project-thread-dzrrsq) extended to 539 <= M <= 25,599 with the NF9 rules
 * (-nf9: notes sec. 7, referee Entry 277 on branch claude/project-thread-11mjr3, fixes F3/F4 applied) and
 * speed-only changes (divisor enumeration in pack_rec and build_improvers, candidate-indexed pair tables,
 * sparse memo keys, 15-bit tuple keys). Production code of the Section 5.1 search (stage-1 runs, 539 <= M <= 9449);
 * before production its output matched the unchanged rules at M = 608, 1160, 1250. Comment updated 2026-12-14 (no code change).
 * Entry 279 additions: NF2' as a feasibility bound also caps the primes >= 11 of B at 6 (18 incidences);
 * PROG=1 prints progress; -nog2 keeps only sets with an element of beta <= 1 (beta = band primes with
 * multiplicity), i.e. it EXCLUDES the pure two-band class Gamma2(9), which must then be closed separately.
 * Build: cc -O2 -march=native -o g9nf9 g9mid_nf9_search_claude.c ; run: ./g9nf9 M M -nf9 [-nog2] */
/* g9mid_search_claude.c -- Erdos #708, own exact search for the middle band of g(9) <= 12
 * (165 <= M <= 538), 2026-12-13, Claude.  Proofs: results/g9-g11/mid-search/NOTES.txt.
 *
 * Same problem and output format as g9small_search_claude.c (small-search/NOTES.txt): for every M
 * list every n-set B (n = 9) of distinct integers in [2, M], max B = M, that is SATURATED (Lemma SAT)
 * and survives the necessary conditions for "h(B, I) >= T+1 on some window I of length M" (T = 12).
 * A printed leaf is NOT claimed to be a counterexample; it is decided by the exact checkers.
 *
 * Rules inherited from g9small (small-search/NOTES.txt): SAT1, SAT2, ELEM (C1), GRP2 (pair graph),
 * RELAY (C2), Lemma OPT, Lemma CERT at the leaf.  New here (proofs in mid-search/NOTES.txt, sec. 1):
 *   F      (Lemma F)   SAT2 with three-valued knowledge (in B / undecided / out): an improver of an
 *          in-B pair with both ends out kills; with one end out it FORCES the other end into B
 *          (forced set closed under SAT1, pairwise GRP2-adjacent, size <= free slots); improvers
 *          with both ends undecided need a vertex cover <= free slots (greedy matching bound).
 *   PC     (Lemma PC)  static pair consistency: a pair whose forced consequences are inconsistent
 *          is removed from the pair graph (iterated).
 *   OPT'   (Lemma OPT') top-r valuation sum sum_j min(r, #{y in K : p^j | y}) in Lemma OPT.
 *   FR     (Lemma FR)  if the free slots exceed the not-good undecided candidates, some future
 *          element is good: relay conditions for B minus that element.
 *   RQ     (Lemma RQ)  ELEM / relay(i) failing without future help => a future element lies in a
 *          requirement set; disjoint requirement sets need distinct future elements.
 *   H3     (Lemma H3)  a prime p > g(n-2) all of whose multiples are good divides 0 or >= 3
 *          elements of B (needs #not-good in [2,M] <= n-2 and T-2-g(n-2) >= 1).
 *   SF     (Lemma SF)  y undecided is removed if an improver of {y, x} (x just chosen) has both
 *          ends out.
 *   PCERT  (Lemma PCERT) CERT for a partial set; at the leaf (r = 0) it is Lemma CERT, run by
 *          iterative deepening gmax = 2, 3, 4 (any subfamily of valid steps is sound).
 *   KT     integer kappa table kappa_M(g; u) for g <= M (exact, same routine) -- speed only.
 *   DF     (domain filter) implemented, OFF by default (-nodf is the default; not used).
 *
 * usage: g9mid_search_claude Mlo Mhi [-n N] [-T T] [-g g1,..] [options]   > leaves.txt
 *   -g: proven bounds g(1),..,g(n-1) (default 1,2,4,5,6,8,9,11).
 *   -nosat: drop SAT1/SAT2/F/PC/SF (validation only).  -noforce -noopt2 -nofr -norq -noh3 -nosf:
 *   drop single rules.  -nocert: no leaf certificate.  -oldcert: old CERT routine at the leaf.
 *   -leafsat2: exact SAT2 test at the leaf (redundant with F).  -pclevel k: PCERT also at nodes
 *   with <= k slots left (default 0).  -dumpleaf: print every pre-certificate leaf as "P M ...".
 *   -mut1 / -muth3 / -mutfr: deliberately UNSOUND variants (GAP-1 slot cap; four holders in H3;
 *   FR without its hypothesis), for mutation tests only.
 * Output: "L M a_1 ... a_n" (increasing).  "S M=.. nodes=.. ..." per M on stderr.
 * Build: cc -O2 -o g9mid g9mid_search_claude.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXM 25600
#define MAXP 2900
#define MAXN 12
#define MAXT 16
#define W ((MAXM + 64) / 64)     /* 64-bit words for bitsets over [0, MAXM] */

typedef struct { uint64_t w[W]; } bs;
static int Wd = W;   /* words in use for the current M (bits above M are always 0) */
static inline void bs_set(bs *b, int i) { b->w[i >> 6] |= 1ULL << (i & 63); }
static inline void bs_clr(bs *b, int i) { b->w[i >> 6] &= ~(1ULL << (i & 63)); }
static inline int bs_get(const bs *b, int i) { return (b->w[i >> 6] >> (i & 63)) & 1; }
static inline void bs_and(bs *r, const bs *a, const bs *b) { for (int k = 0; k < Wd; k++) r->w[k] = a->w[k] & b->w[k]; }
static inline int bs_cnt(const bs *b) { int c = 0; for (int k = 0; k < Wd; k++) c += __builtin_popcountll(b->w[k]); return c; }
static inline int bs_cnt_and(const bs *a, const bs *b) { int c = 0; for (int k = 0; k < Wd; k++) c += __builtin_popcountll(a->w[k] & b->w[k]); return c; }
static inline int bs_sub(const bs *a, const bs *b) { for (int k = 0; k < Wd; k++) if (a->w[k] & ~b->w[k]) return 0; return 1; }

static int n = 9, T = 12, gt[MAXN + 1] = {0, 1, 2, 4, 5, 6, 8, 9, 11, 99, 99, 99, 99};
static int use_cert = 1, use_sat = 1, gmax = 4, use_c1 = 1, use_c2 = 1, use_force = 1, use_opt2 = 1, mut1 = 0;
static int M;
static int np, primes[MAXP];
static int nf[MAXM + 1], fp[MAXM + 1][10], fe[MAXM + 1][10], Om[MAXM + 1];
static int isprime[MAXM + 1];

/* ---------------- kappa_M(G; u) <= k  (Definition W'), identical to g9small ------------------ */
static int ncomp, comp[MAXM];
static int maxOm[MAXM + 1];
static int nzp_g[64], nnz_g;   /* nonzero prime indices of the top-level G (pieces only shrink G) */
static int pack_rec(uint8_t *G, int om, int u, int rank, int qlim, int k) {
    if (om <= k) return 1;
    if (k == 0) return 0;
    int cap = M / (u + (mut1 ? 1 : rank));        /* i-th composite piece: floor(M/q) >= u + i */
    if (cap > qlim) cap = qlim;
    if (cap < 4) return 0;
    if (k * (maxOm[cap] - 1) < om - k) return 0;
    /* DIVISOR ENUMERATION (speed only, same result): the pieces q tried are exactly the composites
     * q <= cap dividing G (q | G is required below in the original loop over all composites). */
    int nzp[64], nnz = 0;
    for (int i = 0; i < nnz_g; i++) if (G[nzp_g[i]]) nzp[nnz++] = nzp_g[i];
    int dv[4096], nd = 1; dv[0] = 1;
    for (int t = 0; t < nnz && nd < 4096; t++) {
        int pi = nzp[t], p = primes[pi], cur = nd;
        for (int i = 0; i < cur; i++) { long v = dv[i]; for (int e = 1; e <= G[pi]; e++) { v *= p; if (v > cap || nd >= 4096) break; dv[nd++] = (int)v; } }
    }
    if (nd >= 4096) {  /* fallback: original loop */
        for (int j = ncomp - 1; j >= 0; j--) {
            int q = comp[j];
            if (q > cap) continue;
            int ok = 1;
            for (int t = 0; t < nf[q]; t++) if (G[fp[q][t]] < fe[q][t]) { ok = 0; break; }
            if (!ok) continue;
            for (int t = 0; t < nf[q]; t++) G[fp[q][t]] -= fe[q][t];
            int r = pack_rec(G, om - Om[q], u, rank + 1, q, k - 1);
            for (int t = 0; t < nf[q]; t++) G[fp[q][t]] += fe[q][t];
            if (r) return 1;
        }
        return 0;
    }
    /* descending order, like the original loop */
    for (int i = 1; i < nd; i++) { int v = dv[i], j = i - 1; while (j >= 0 && dv[j] < v) { dv[j + 1] = dv[j]; j--; } dv[j + 1] = v; }
    for (int j = 0; j < nd; j++) {
        int q = dv[j];
        if (q < 4 || Om[q] < 2) continue;
        for (int t = 0; t < nf[q]; t++) G[fp[q][t]] -= fe[q][t];
        int r = pack_rec(G, om - Om[q], u, rank + 1, q, k - 1);
        for (int t = 0; t < nf[q]; t++) G[fp[q][t]] += fe[q][t];
        if (r) return 1;
    }
    return 0;
}
static int pack_le(const uint8_t *G0, int u, int k) {
    if (k < 0) return 0;
    uint8_t G[MAXP]; int om = 0;
    nnz_g = 0;
    for (int i = 0; i < np; i++) { G[i] = G0[i]; om += G0[i]; if (G0[i]) { if (nnz_g >= 64) { fprintf(stderr, "nnz>64\n"); exit(3); } nzp_g[nnz_g++] = i; } }
    if (om <= k) return 1;
    return pack_rec(G, om, u, 1, MAXM, k);
}
#define HSZ (1 << 20)
#define KW 32            /* sparse key: (prime index << 8 | exponent) for <= 30 nonzero primes, then (u, k) */
typedef struct { uint32_t key[KW]; int8_t used, res; } hent;
static hent *htab;
static int pack_le_memo(const uint8_t *G, int u, int k) {
    if (k < 0) return 0;
    uint32_t key[KW]; memset(key, 0, sizeof key);
    int c = 0;
    for (int i = 0; i < np; i++) if (G[i]) {
        if (c >= KW - 2) return pack_le(G, u, k);
        key[c++] = ((uint32_t)i << 8) | G[i];
    }
    key[KW - 1] = ((uint32_t)u << 16) | (uint32_t)k | 0x80000000u;
    uint64_t h = 1469598103934665603ULL;
    for (int w = 0; w < KW; w++) h = (h ^ key[w]) * 1099511628211ULL, h ^= h >> 29;
    uint64_t slot = h & (HSZ - 1);
    for (int probe = 0; probe < 16; probe++) {
        hent *e = &htab[(slot + probe) & (HSZ - 1)];
        if (!e->used) { int r = pack_le(G, u, k); memcpy(e->key, key, sizeof key); e->used = 1; e->res = r; return r; }
        if (!memcmp(e->key, key, sizeof key)) return e->res;
    }
    return pack_le(G, u, k);
}
/* integer table: kt[u][g] = kappa_M(g; u) (capped at 15) for 1 <= g <= M */
static uint8_t kt[MAXT + 1][MAXM + 1];
static void build_kt(void) {
    for (int u = 0; u <= T && u <= MAXT; u++) for (int g = 1; g <= M; g++) {
        uint8_t G[MAXP]; memset(G, 0, np);
        for (int s = 0; s < nf[g]; s++) G[fp[g][s]] = fe[g][s];
        int k = 0; while (k < 15 && !pack_le(G, u, k)) k++;
        kt[u][g] = k;
    }
}
static inline int kle(int g, int u, int k) { return k >= 0 && kt[u][g] <= k; }   /* kappa(g;u) <= k */

/* ---------------- Theorem TV ----------------------------------------------------------------- */
static int Hp[MAXP][256];
static void build_tv(void) {
    for (int i = 0; i < np; i++) {
        int p = primes[i], gk[MAXM + 2];
        for (int k = 1; k <= M; k++) { int j = 0; long pj = p; while (M / pj >= k) { j++; pj *= p; } gk[k] = j; }
        int s = 0, m = 0;
        Hp[i][0] = 0;
        for (int e = 1; e < 256; e++) {
            while (s < e && m < M) { m++; s += gk[m]; }
            Hp[i][e] = (s >= e) ? m : 999;
        }
    }
}

/* ---------------- Lemma CERT (identical to g9small) ----------------------------------------- */
static int Bv[MAXN], Bn;
static int8_t memo[1 << MAXN][24];
static void vec_of(int mask, uint8_t *v) {
    memset(v, 0, np);
    for (int i = 0; i < Bn; i++) if (mask >> i & 1) { int x = Bv[i]; for (int t = 0; t < nf[x]; t++) v[fp[x][t]] += fe[x][t]; }
}
static int cert(int mask, int t) {
    if (t < 0) return 0;
    int sz = __builtin_popcount(mask);
    if (sz == 0) return 1;
    if (gt[sz] <= t) return 1;
    if (t >= 24) { fprintf(stderr, "cert: t = %d out of range\n", t); exit(2); }
    int8_t *m = &memo[mask][t];
    if (*m) return *m > 0;
    uint8_t v[MAXP];
    vec_of(mask, v);
    int tv = 0;
    for (int i = 0; i < np; i++) if (v[i]) tv += Hp[i][v[i]];
    if (tv <= t) { *m = 1; return 1; }
    for (int i = 0; i < Bn; i++) if (mask >> i & 1) {
        int a = Bv[i]; uint8_t g[MAXP]; memset(g, 0, np);
        for (int s = 0; s < nf[a]; s++) { int pi = fp[a][s], e = fe[a][s], rest = v[pi] - e; g[pi] = e < rest ? e : rest; }
        for (int j = 1; j <= t; j++) {
            if (!cert(mask & ~(1 << i), t - j)) break;
            if (pack_le_memo(g, t - j, j)) { *m = 1; return 1; }
        }
    }
    for (int sub = (mask - 1) & mask; sub > 0; sub = (sub - 1) & mask) {
        int k = __builtin_popcount(sub);
        if (k < 2 || k > gmax) continue;
        uint8_t g[MAXP]; vec_of(sub, g);
        for (int j = 1; j <= t; j++) {
            if (!cert(mask & ~sub, t - j)) break;
            if (pack_le_memo(g, t - j, j)) { *m = 1; return 1; }
        }
    }
    *m = -1;
    return 0;
}

/* ---------------- search state --------------------------------------------------------------- */
static bs mult[MAXM + 1];        /* strict multiples of x in (x, M] */
static bs adj[MAXM + 1];         /* GRP2 pair graph */
static bs adjB[MAXM + 1];        /* adjB[b] has c iff {b,c} SATISFIES relay (ii): kappa(bc; g(n-3)) > T-2-g(n-3) */
static bs candset;
static int cidx[MAXM + 1], NC;   /* candidate (and M) index for the pair tables (NF9 large-M build) */
#define NCMAX 6000
static int npp, ppi[MAXM], ppe[MAXM];      /* prime powers p^j <= M: prime index, exponent */
static bs ppm[MAXM];                        /* multiples of each prime power in [2, M] */
static int ppstart[MAXP], ppcnt[MAXP];      /* prime index -> its prime powers p, p^2, ... */
static int sel[MAXN], nsel;
static bs chosen;
static long long nodes, leaves_dfs, leaves_out, killed_sat2, killed_cert, killed_force, killed_c1n, killed_c2n, killed_adj;
static long long dnodes[MAXN + 1];

/* SAT2 improver lists for candidate pairs a < b < M (adjacent): all {c, d}, c < d in [2, M-1] \ {a,b},
 * ab | cd, c + d > a + b.  Terminated by 0. */
static int *impstart;
static unsigned short *imp; static long nimp, impcap;
static inline int imp_at(int a, int b) { if (a < 2 || b < 2 || a > M || b > M || cidx[a] < 0 || cidx[b] < 0) return -1; return impstart[(long)cidx[a] * NC + cidx[b]]; }
static void build_improvers(void) {
    static int first = 1;
    if (first) { impstart = malloc(sizeof(int) * (size_t)NCMAX * NCMAX); impcap = 1 << 22; imp = malloc(sizeof(unsigned short) * impcap); first = 0; }
    nimp = 0;
    for (long t = 0; t < (long)NC * NC; t++) impstart[t] = -1;
    for (int a = 2; a < M; a++) for (int b = a + 1; b < M; b++) {
        if (!bs_get(&candset, a) || !bs_get(&candset, b) || !bs_get(&adj[a], b)) continue;
        impstart[(long)cidx[a] * NC + cidx[b]] = (int)nimp;
        long ab = (long)a * b; int s = a + b;
        /* Same (c, d) list as the plain loop over c in [2, M), in the same order (c up, d down), but
         * c is enumerated through g = gcd(ab, c): g | ab, need = ab/g < M, c = g*t, gcd(t, need) = 1. */
        static long dvs[20000]; int ndv = 0;
        {   /* divisors of ab from the factorisations of a and b */
            int pp[24], ee[24], npf = 0;
            for (int t = 0; t < nf[a]; t++) { pp[npf] = primes[fp[a][t]]; ee[npf++] = fe[a][t]; }
            for (int t = 0; t < nf[b]; t++) { int q = primes[fp[b][t]], f = 0; for (int r = 0; r < npf; r++) if (pp[r] == q) { ee[r] += fe[b][t]; f = 1; } if (!f) { pp[npf] = q; ee[npf++] = fe[b][t]; } }
            dvs[ndv++] = 1;
            for (int r = 0; r < npf; r++) { int cur = ndv; for (int i = 0; i < cur; i++) { long v = dvs[i]; for (int e = 1; e <= ee[r]; e++) { v *= pp[r]; dvs[ndv++] = v; } } }
        }
        static long cl[1 << 20], dl[1 << 20]; long nl = 0;
        for (int i = 0; i < ndv; i++) {
            long g = dvs[i], need = ab / g;
            if (need >= M || g >= M) continue;
            for (long c = g; c < M; c += g) {
                if (c == a || c == b) continue;
                long t = c / g, x = t, y = need; while (y) { long r = x % y; x = y; y = r; }
                if (x != 1) continue;            /* gcd(ab, c) = g exactly */
                for (long d = ((M - 1) / need) * need; d > c && d + c > s; d -= need) {
                    if (d == a || d == b) continue;
                    if (nl >= (1 << 20)) { fprintf(stderr, "improver list overflow\n"); exit(5); }
                    cl[nl] = c; dl[nl++] = d;
                }
            }
        }
        /* sort by c ascending, then d descending (the plain loop's order) */
        {
            long *idx = malloc(sizeof(long) * (nl ? nl : 1));
            for (long i = 0; i < nl; i++) idx[i] = i;
            for (long i = 1; i < nl; i++) { long v = idx[i], j = i - 1; while (j >= 0 && (cl[idx[j]] > cl[v] || (cl[idx[j]] == cl[v] && dl[idx[j]] < dl[v]))) { idx[j + 1] = idx[j]; j--; } idx[j + 1] = v; }
            for (long i = 0; i < nl; i++) {
                if (nimp + 3 > impcap) { impcap *= 2; imp = realloc(imp, sizeof(unsigned short) * impcap); }
                imp[nimp++] = (unsigned short)cl[idx[i]]; imp[nimp++] = (unsigned short)dl[idx[i]];
            }
            free(idx);
        }
        if (nimp + 1 > impcap) { impcap *= 2; imp = realloc(imp, sizeof(unsigned short) * impcap); }
        imp[nimp++] = 0;
    }
}

/* STATIC PAIR CONSISTENCY (Lemma PC).  For an adjacent candidate pair a < b < M put
 *   A(a, b) = candidates adjacent to a, b and M (the only possible other elements of B).
 * In a saturated B containing a, b (and M): the multiples of a and b below M are in B (SAT1), every
 * improver {c, d} of {a, b} has an end in B (SAT2), so an improver with both ends outside A kills the
 * pair, one end outside A forces the other, forced elements bring their multiples (SAT1), must lie in
 * A and be pairwise adjacent, and the forced set plus a matching of the remaining improvers (both ends
 * in A, not forced) must fit in the n - 3 free places.  Dead pairs are removed from the pair graph;
 * repeated until nothing changes (A shrinks when edges go).                                       */
static long long static_dead;
static int sac_rounds;
static int pair_dead(int a, int b) {
    bs A; bs_and(&A, &candset, &adj[a]); bs_and(&A, &A, &adj[b]); bs_and(&A, &A, &adj[M]);
    bs R; memset(&R, 0, sizeof R);
    int el[MAXN + 4], ne = 0;
    /* SAT1 for a and b */
    for (int k = 0; k < Wd; k++) R.w[k] = (mult[a].w[k] | mult[b].w[k]);
    bs_clr(&R, M); bs_clr(&R, a); bs_clr(&R, b);
    for (int k = 0; k < Wd; k++) if (R.w[k] & ~A.w[k]) return 1;
    int st = imp_at(a, b);
    if (st >= 0) for (long q = st; imp[q]; q += 2) {
        int c = imp[q], d = imp[q + 1];
        int ac = bs_get(&A, c), ad = bs_get(&A, d);
        if (!ac && !ad) return 1;
        if (!ad) bs_set(&R, c); else if (!ac) bs_set(&R, d);
    }
    /* closure of R under SAT1 (multiples of forced elements) */
    bs ex; memset(&ex, 0, sizeof ex); bs_set(&ex, M); bs_set(&ex, a); bs_set(&ex, b);
    int changed = 1;
    while (changed) {
        changed = 0;
        for (int k = 0; k < Wd; k++) { uint64_t w = R.w[k]; while (w) { int y = k * 64 + __builtin_ctzll(w); w &= w - 1;
            for (int k2 = 0; k2 < Wd; k2++) { uint64_t m = mult[y].w[k2] & ~R.w[k2] & ~ex.w[k2]; if (m) { R.w[k2] |= m; changed = 1; } } } }
        for (int k = 0; k < Wd; k++) if (R.w[k] & ~A.w[k]) return 1;
        if (bs_cnt(&R) > n - 3) return 1;
    }
    for (int k = 0; k < Wd; k++) { uint64_t w = R.w[k]; while (w) { int y = k * 64 + __builtin_ctzll(w); w &= w - 1; el[ne++] = y; } }
    for (int i = 0; i < ne; i++) for (int j = i + 1; j < ne; j++) if (!bs_get(&adj[el[i]], el[j])) return 1;
    /* matching of the remaining improvers */
    int mm = 0; bs used; memset(&used, 0, sizeof used);
    if (st >= 0) for (long q = st; imp[q]; q += 2) {
        int c = imp[q], d = imp[q + 1];
        if (bs_get(&R, c) || bs_get(&R, d)) continue;
        if (bs_get(&used, c) || bs_get(&used, d)) continue;
        bs_set(&used, c); bs_set(&used, d); mm++;
        if (ne + mm > n - 3) return 1;
    }
    return 0;
}
static void build_sac(void) {
    static_dead = 0; sac_rounds = 0;
    int changed = 1;
    while (changed) {
        changed = 0; sac_rounds++;
        /* element level: x needs its multiples below M as neighbours, and adjacency to M */
        for (int x = 2; x < M; x++) {
            if (!bs_get(&candset, x)) continue;
            int bad = !bs_get(&adj[M], x);
            bs mm = mult[x]; bs_clr(&mm, M);
            if (!bad) for (int k = 0; k < Wd; k++) if (mm.w[k] & ~adj[x].w[k]) { bad = 1; break; }
            if (!bad && bs_cnt(&mm) > n - 2) bad = 1;
            if (bad) { bs_clr(&candset, x); for (int y = 2; y <= M; y++) if (bs_get(&adj[x], y)) { bs_clr(&adj[y], x); } memset(&adj[x], 0, sizeof(bs)); changed = 1; }
        }
        for (int a = 2; a < M; a++) {
            if (!bs_get(&candset, a)) continue;
            for (int b = a + 1; b < M; b++) {
                if (!bs_get(&adj[a], b) || !bs_get(&candset, b)) continue;
                if (pair_dead(a, b)) { bs_clr(&adj[a], b); bs_clr(&adj[b], a); static_dead++; changed = 1; }
            }
        }
    }
}

/* exact SAT2 at a leaf (as in g9small) */
static int sat2_ok(void) {
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
        if (sel[i] == M || sel[j] == M) continue;
        long ab = (long)sel[i] * sel[j]; int s = sel[i] + sel[j];
        for (int c = 2; c <= M; c++) {
            if (bs_get(&chosen, c)) continue;
            long g = ab, cc = c; while (cc) { long r = g % cc; g = cc; cc = r; }
            long need = ab / g;
            if (need > M) continue;
            for (long d = (M / need) * need; d >= 2 && d + c > s; d -= need) {
                if (d == c || bs_get(&chosen, (int)d)) continue;
                return 0;
            }
        }
    }
    return 1;
}

static int dumpleaf = 0, leafsat2 = 0; static int pcleaf;
static int pcert(const bs *Kf, int r, int t);
static int Dv[MAXN * 4], nD;
static void leaf(void) {
    leaves_dfs++;
    if (dumpleaf) { printf("P %d", M); for (int i = n - 1; i >= 0; i--) printf(" %d", sel[i]); printf("\n"); }
    if (use_sat && (leafsat2 || !use_force) && !sat2_ok()) { killed_sat2++; return; }
    if (use_cert && pcleaf) {
        nD = n; for (int i = 0; i < n; i++) Dv[i] = sel[i];
        bs e0; memset(&e0, 0, sizeof e0);
        if (pcert(&e0, 0, T)) { killed_cert++; return; }
    } else if (use_cert) {
        Bn = n; for (int i = 0; i < n; i++) Bv[i] = sel[i];
        memset(memo, 0, sizeof(int8_t) * 24 * (1 << n));
        if (cert((1 << n) - 1, T)) { killed_cert++; return; }
    }
    leaves_out++;
    int s[MAXN]; for (int i = 0; i < n; i++) s[i] = sel[n - 1 - i];
    printf("L %d", M); for (int i = 0; i < n; i++) printf(" %d", s[i]); printf("\n");
}

/* ---------------- node tests ----------------------------------------------------------------
 * Knowledge at a node: D = chosen u F (known in B), K = undecided candidates (F subset K), every
 * other y in [2, M] known outside B.  r = n - |D| free slots, all to be filled from K \ F.       */


/* FORCE (Lemma F), incremental.  Level L = nsel (after the push of x).  State of a node:
 *   Fset[L], Fl[L][0..nFl[L]) : forced elements (known in B, not yet chosen), all in K
 *   pending improvers pc/pd[pst[L] .. pen[L]) : improvers {c, d} of pairs inside D = chosen u F with
 *        both ends in K \ F (undecided).
 * Every improver of a pair inside D is blocked (an end in D), pending, or would have killed/forced.
 * Child: old pairs' improvers can change status only if they were pending at the parent, so only the
 * parent's pending list and the improvers of NEW pairs (x, d) / (f, d) are (re)classified.        */
#define PSTK (1 << 22)
static unsigned short *pc, *pd;
static int pst[MAXN + 2], pen[MAXN + 2];
static bs Fset[MAXN + 2];
static int Fl[MAXN + 2][MAXN + 2], nFl[MAXN + 2];
static long long pend_drop;
/* returns 0 = impossible.  K = undecided set of the child (nc).  *minx_out: lower bound for the next
 * chosen element (max forced element, and min(c, d) of every pending improver).                  */
static int force_inc(const bs *K, int *minx_out) {
    int L = nsel, P = L - 1, x = sel[L - 1];
    int r0 = n - nsel;
    bs inD = chosen;
    nFl[L] = 0; memset(&Fset[L], 0, sizeof(bs));
    /* parent's forced elements: still available (x itself or in K) */
    for (int i = 0; i < nFl[P]; i++) {
        int f = Fl[P][i];
        if (f == x) continue;
        if (!bs_get(K, f)) return 0;
        Fl[L][nFl[L]++] = f; bs_set(&Fset[L], f); bs_set(&inD, f);
    }
    if (nFl[L] > r0) return 0;
    int start = pen[P]; pst[L] = start; int np2 = start;
    /* worklist of elements whose pairs with everything earlier in D are new: x, then forced ones */
    int wl[MAXN * 2 + 4], nwl = 0; wl[nwl++] = x;
    int Dl[MAXN * 2 + 4], nDl = 0;            /* D in order: parent's D (chosen before x, parent F) */
    for (int i = 0; i < L - 1; i++) Dl[nDl++] = sel[i];
    for (int i = 0; i < nFl[L]; i++) Dl[nDl++] = Fl[L][i];
    /* (1) re-examine the parent's pending improvers */
    #define CLASSIFY(c_, d_) do { int c = (c_), d = (d_); \
        if (bs_get(&inD, c) || bs_get(&inD, d)) break; \
        int kc = bs_get(K, c), kd = bs_get(K, d); \
        if (!kc && !kd) return 0; \
        if (kc && kd) { if (np2 < PSTK) { pc[np2] = c; pd[np2] = d; np2++; } else pend_drop++; break; } \
        int f = kc ? c : d; \
        bs_set(&inD, f); bs_set(&Fset[L], f); Fl[L][nFl[L]++] = f; wl[nwl++] = f; \
        if (nFl[L] > r0) return 0; \
        for (int k_ = 0; k_ < Wd; k_++) { uint64_t w_ = mult[f].w[k_] & ~inD.w[k_]; \
            while (w_) { int y_ = k_ * 64 + __builtin_ctzll(w_); w_ &= w_ - 1; \
                if (!bs_get(K, y_)) return 0; \
                bs_set(&inD, y_); bs_set(&Fset[L], y_); Fl[L][nFl[L]++] = y_; wl[nwl++] = y_; \
                if (nFl[L] > r0) return 0; } } \
    } while (0)
    for (int t = pst[P]; t < pen[P]; t++) CLASSIFY(pc[t], pd[t]);
    /* (2) new pairs: each worklist element w against every element of D before it */
    for (int iw = 0; iw < nwl; iw++) {
        int w = wl[iw];
        if (w != x) {               /* forced element: adjacency with all forced elements so far */
            for (int i = 0; i < nDl; i++) if (Dl[i] != M && !bs_get(&adj[w], Dl[i])) return 0;
        }
        for (int i = 0; i < nDl; i++) {
            int b = Dl[i];
            if (b == M || b == w) continue;
            int lo = w < b ? w : b, hi = w < b ? b : w;
            int st = imp_at(lo, hi);
            if (st < 0) continue;
            for (long q = st; imp[q]; q += 2) CLASSIFY(imp[q], imp[q + 1]);
        }
        Dl[nDl++] = w;
    }
    #undef CLASSIFY
    /* (3) filter pending (ends may have been forced later), matching bound, minx */
    int rfree = r0 - nFl[L];
    int mx = 0;
    for (int i = 0; i < nFl[L]; i++) if (Fl[L][i] > mx) mx = Fl[L][i];
    int out = start, mm = 0;
    bs used; memset(&used, 0, sizeof used);
    for (int t = start; t < np2; t++) {
        int c = pc[t], d = pd[t];
        if (bs_get(&inD, c) || bs_get(&inD, d)) continue;
        pc[out] = c; pd[out] = d; out++;
        int lo = c < d ? c : d; if (lo > mx) mx = lo;
        if (!bs_get(&used, c) && !bs_get(&used, d)) { bs_set(&used, c); bs_set(&used, d); mm++; if (mm > rfree) return 0; }
    }
    pen[L] = out;
    *minx_out = mx;
    return 1;
}

/* plain SAT2 node test of g9small (-noforce): kill iff some improver has both ends known outside */
static int sat2_plain(const bs *K) {
    for (int i = 0; i < nsel; i++) for (int j = 0; j < nsel; j++) {
        int a = sel[i], b = sel[j];
        if (a >= b || b == M) continue;
        int st = imp_at(a, b);
        if (st < 0) continue;
        for (long q = st; imp[q]; q += 2) {
            int c = imp[q], d = imp[q + 1];
            if (!bs_get(&chosen, c) && !bs_get(K, c) && !bs_get(&chosen, d) && !bs_get(K, d)) return 0;
        }
    }
    return 1;
}

/* future valuation bound: sum of the r largest v_p over Kf = sum_j min(r, #{y in Kf : p^j | y}) */
static int fut[MAXP]; static long long futstamp[MAXP], stamp;   /* 64-bit: no wrap on long runs (code referee, 2026-12-14) */
static const bs *futK; static int futr;
static inline int futp(int pi) {
    if (futstamp[pi] == stamp) return fut[pi];
    int s = 0;
    if (futr > 0) {
        if (use_opt2) { for (int j = 0; j < ppcnt[pi]; j++) { int c = bs_cnt_and(futK, &ppm[ppstart[pi] + j]); if (!c) break; s += c < futr ? c : futr; } }
        else { int mx = 0; for (int j = 0; j < ppcnt[pi]; j++) { if (!bs_cnt_and(futK, &ppm[ppstart[pi] + j])) break; mx = j + 1; } s = futr * mx; }
    }
    fut[pi] = s; futstamp[pi] = stamp;
    return s;
}

/* C1 (ELEM with OPT') and C2 (RELAY with OPT') over the elements known in B.
 * tot[] = e_p(D); for a in D: g+(a) = prod p^min(v_p(a), tot_p - v_p(a) + fut_p).                */
static int use_fr = 1; static bs notgood; static long long killed_fr;
static int tot[MAXP], hcnt[MAXP], goodD[MAXN * 4];
static inline int sharepf(int x, int y) { while (y) { int t = x % y; x = y; y = t; } return x > 1; }   /* gcd(x, y) > 1 */
static int use_h3 = 1, h3ok, allgood[MAXP], mut_h3 = 0, mut_fr = 0;   /* mut_*: deliberately unsound, validation only */
static int use_rq = 1, rq_minx, rq_has_inter; static bs rq_inter; static long long killed_rq;
static int ctest(const bs *Kf, int r) {
    stamp++; futK = Kf; futr = r;
    rq_minx = 0; rq_has_inter = 0;
    for (int i = 0; i < nD; i++) goodD[i] = 0;
    for (int i = 0; i < nD; i++) { int x = Dv[i]; for (int t = 0; t < nf[x]; t++) tot[fp[x][t]] = hcnt[fp[x][t]] = 0; }
    for (int i = 0; i < nD; i++) { int x = Dv[i]; for (int t = 0; t < nf[x]; t++) { tot[fp[x][t]] += fe[x][t]; hcnt[fp[x][t]]++; } }
    int kmax = T - gt[n - 1], k1 = T - 2 - gt[n - 2];
    int gp[MAXN * 4], g0[MAXN * 4];
    /* gp = g+ with the future (r slots); g0 = without any future contribution */
    for (int i = 0; i < nD; i++) {
        int a = Dv[i], g = 1, h = 1;
        for (int t = 0; t < nf[a]; t++) { int pi = fp[a][t], e = fe[a][t], rest = tot[pi] - e;
            int m0 = e < rest ? e : rest; for (int q = 0; q < m0; q++) h *= primes[pi];
            if (rest < e) rest += futp(pi);
            int m = e < rest ? e : rest; while (m--) g *= primes[pi]; }
        gp[i] = g; g0[i] = h;
        if (use_c1 && kmax >= 1 && kle(g, gt[n - 1], kmax)) { killed_c1n++; return 0; }
    }
    if (!use_c2) goto rq;
    {
    /* share[i] = bitmask of j sharing a prime with i */
    int share[MAXN * 4];
    for (int i = 0; i < nD; i++) { share[i] = 0; for (int j = 0; j < nD; j++) if (j != i && sharepf(Dv[i], Dv[j])) share[i] |= 1 << j; }
    int basefail = 0;      /* j with kappa(gp[j]; g(n-2)) <= k1 */
    for (int j = 0; j < nD; j++) if (k1 >= 1 && kle(gp[j], gt[n - 2], k1)) basefail |= 1 << j;
    /* relay (ii) bad pairs */
    int nbp = 0, bpi[64], bpj[64];
    for (int j = 0; j < nD; j++) for (int l = j + 1; l < nD; l++) if (!bs_get(&adjB[Dv[j]], Dv[l]) && nbp < 64) { bpi[nbp] = j; bpj[nbp] = l; nbp++; }
    for (int i = 0; i < nD; i++) {
        goodD[i] = kle(gp[i], T - 2, 2);
        if (!goodD[i]) continue;
        /* (ii) */
        for (int t = 0; t < nbp; t++) if (bpi[t] != i && bpj[t] != i) { killed_c2n++; return 0; }
        /* (i): j not sharing with i uses gp[j]; sharing j recomputed with tot - v(a) */
        if (basefail & ~share[i] & ~(1 << i)) { killed_c2n++; return 0; }
        int a = Dv[i];
        for (int j = 0; j < nD; j++) if (share[i] >> j & 1) {
            int b = Dv[j], g = 1;
            for (int t = 0; t < nf[b]; t++) { int pi = fp[b][t], e = fe[b][t], va = 0;
                for (int q = 0; q < nf[a]; q++) if (fp[a][q] == pi) va = fe[a][q];
                int rest = tot[pi] - va - e; if (rest < e) rest += futp(pi); int m = e < rest ? e : rest; while (m--) g *= primes[pi]; }
            if (k1 >= 1 && kle(g, gt[n - 2], k1)) { killed_c2n++; return 0; }
        }
    }
    /* FUTURE RELAY (Lemma FR): if more free slots than not-good undecided candidates, some future
     * element y is good, so h(B \ y) >= T - 1 and B \ y = D u (r - 1 elements of Kf).            */
    if (use_fr && r >= 1 && (mut_fr || r > bs_cnt_and(Kf, &notgood))) {
        if (nbp) { killed_fr++; return 0; }
        stamp++; futr = r - 1;                          /* futK unchanged */
        for (int j = 0; j < nD; j++) {
            int b = Dv[j], g = 1;
            for (int t = 0; t < nf[b]; t++) { int pi = fp[b][t], e = fe[b][t], rest = tot[pi] - e; if (rest < e) rest += futp(pi); int m = e < rest ? e : rest; while (m--) g *= primes[pi]; }
            if (k1 >= 1 && kle(g, gt[n - 2], k1)) { killed_fr++; return 0; }
        }
    }
    }
rq:
    /* REQUIREMENT PACKING (Lemma RQ).  If the ELEM (or the relay (i) through a good a) condition of
     * b in D fails with NO future contribution, some future element must share a deficient prime of
     * b: it lies in R = Kf n U{ multiples of p : p | b, e_p(D \ b [\ a]) < v_p(b) }.  Pairwise
     * disjoint requirement sets need distinct future elements (> r kills); for r = 1 the future
     * element lies in their intersection; in general the next chosen element is >= min R for each R. */
    if ((use_rq || use_h3) && r >= 1) {
        static bs Rq[64]; static int Rk[64]; int nR = 0;
        int anygood = 0; for (int i = 0; i < nD; i++) anygood |= goodD[i];
        if (use_rq) for (int j = 0; j < nD; j++) {
            int b = Dv[j], need = 0;
            if (use_c1 && kmax >= 1 && kle(g0[j], gt[n - 1], kmax)) need = 1;
            /* relay through a good a not sharing a prime with b: same g0 */
            if (!need && use_c2 && k1 >= 1 && kle(g0[j], gt[n - 2], k1)) {
                for (int i = 0; i < nD; i++) if (i != j && goodD[i] && !sharepf(Dv[i], b)) { need = 1; break; }
            }
            if (need && nR < 64) {
                bs R; memset(&R, 0, sizeof R);
                for (int t = 0; t < nf[b]; t++) { int pi = fp[b][t], e = fe[b][t]; if (tot[pi] - e < e) for (int k = 0; k < Wd; k++) R.w[k] |= ppm[ppstart[pi]].w[k]; }
                for (int k = 0; k < Wd; k++) R.w[k] &= Kf->w[k];
                Rq[nR++] = R;
            }
            /* relay through good a sharing a prime with b */
            if (use_c2 && k1 >= 1 && anygood) for (int i = 0; i < nD; i++) if (i != j && goodD[i]) {
                int a = Dv[i];
                if (!sharepf(a, b)) continue;
                int g = 1;
                for (int t = 0; t < nf[b]; t++) { int pi = fp[b][t], e = fe[b][t], va = 0;
                    for (int q = 0; q < nf[a]; q++) if (fp[a][q] == pi) va = fe[a][q];
                    int rest = tot[pi] - va - e; int m = e < rest ? e : rest; if (m < 0) m = 0; while (m--) g *= primes[pi]; }
                if (!kle(g, gt[n - 2], k1) || nR >= 64) continue;
                bs R; memset(&R, 0, sizeof R);
                for (int t = 0; t < nf[b]; t++) { int pi = fp[b][t], e = fe[b][t], va = 0;
                    for (int q = 0; q < nf[a]; q++) if (fp[a][q] == pi) va = fe[a][q];
                    if (tot[pi] - va - e < e) for (int k = 0; k < Wd; k++) R.w[k] |= ppm[ppstart[pi]].w[k]; }
                for (int k = 0; k < Wd; k++) R.w[k] &= Kf->w[k];
                Rq[nR++] = R;
            }
        }
        for (int i = 0; i < nR; i++) Rk[i] = 1;
        /* THREE HOLDERS (Lemma H3): a prime p > g(n-2) all of whose multiples <= M are good, dividing
         * an element of B, divides at least 3 elements of B: need 3 - #(holders in D) from Kf.     */
        if (use_h3 && h3ok && r >= 1) {
            int seen[MAXN * 8], ns = 0;
            for (int i = 0; i < nD; i++) { int x = Dv[i]; for (int t = 0; t < nf[x]; t++) {
                int pi = fp[x][t]; if (primes[pi] <= gt[n - 2] || !allgood[pi]) continue;
                int dup = 0; for (int q = 0; q < ns; q++) if (seen[q] == pi) dup = 1;
                if (dup) continue; seen[ns++] = pi;
                int h = hcnt[pi];
                int need3 = mut_h3 ? 4 : 3;
                if (h >= need3 || nR >= 64) continue;
                bs R; bs_and(&R, &ppm[ppstart[pi]], Kf);
                Rq[nR] = R; Rk[nR] = need3 - h; nR++;
            } }
        }
        if (nR) {
            int mr = 0;
            for (int i = 0; i < nR; i++) {
                if (Rk[i] > r) { killed_rq++; return 0; }
                /* the next chosen element is >= the Rk[i]-th smallest element of Rq[i] */
                int need = Rk[i], lo = -1;
                for (int k = 0; k < Wd && lo < 0; k++) { uint64_t w = Rq[i].w[k]; while (w) { int y = k * 64 + __builtin_ctzll(w); w &= w - 1; if (--need == 0) { lo = y; break; } } }
                if (lo < 0) { killed_rq++; return 0; }
                if (lo > mr) mr = lo;
            }
            if (mr > rq_minx) rq_minx = mr;
            if (r == 1) {
                bs I = Rq[0]; for (int i = 1; i < nR; i++) bs_and(&I, &I, &Rq[i]);
                if (!bs_cnt(&I)) { killed_rq++; return 0; }
                rq_inter = I; rq_has_inter = 1;
            } else {
                /* greedy packing of pairwise disjoint requirement sets: sum of multiplicities <= r */
                int alive[64], cnt[64], picked = 0;
                for (int i = 0; i < nR; i++) { alive[i] = 1; cnt[i] = bs_cnt(&Rq[i]); }
                while (1) {
                    int bi = -1; for (int i = 0; i < nR; i++) if (alive[i] && (bi < 0 || Rk[i] > Rk[bi] || (Rk[i] == Rk[bi] && cnt[i] < cnt[bi]))) bi = i;
                    if (bi < 0) break;
                    picked += Rk[bi]; alive[bi] = 0;
                    if (picked > r) { killed_rq++; return 0; }
                    for (int i = 0; i < nR; i++) if (alive[i]) { for (int k = 0; k < Wd; k++) if (Rq[i].w[k] & Rq[bi].w[k]) { alive[i] = 0; break; } }
                }
            }
        }
    }
    return 1;
}

/* ---------------- Lemma PCERT: CERT for a partial set with r unknown elements ------------------
 * D = Dv[0..nD) known in B, Y = the r further elements (from Kf).  pc(S, t) for S subset D means
 * "h(S u Y) <= t for every admissible Y".  Transitions (r = 0: exactly Lemma CERT):
 *   base  gt[|S| + r] <= t (|S| + r >= 1), or S = Y = empty;
 *   TV    (r = 0 only) sum_p H_p(e_p(S)) <= t;
 *   ZK    a in S, j >= 1: pc(S \ a, t - j) and kappa(g+(a); t - j) <= j, g+(a) = prod_p
 *         p^min(v_p(a), e_p(S \ a) + fut_p) (fut_p = top-r valuation sum over Kf; g_{S u Y}(a) | g+);
 *   PEEL  T' subset S, 2 <= |T'| <= gmax (T' = S allowed when r > 0), j >= 1:
 *         pc(S \ T', t - j) and kappa(prod T'; t - j) <= j.                                       */
/* DOMAIN FILTER (Lemma DF).  Remove y from the free candidates Kf when y in B is impossible:
 *  (E)  ELEM for y:  g_B(y) | prod p^min(v_p(y), e_p(D) + fut'_p), fut' over Kf with r - 1;
 *  (R)  relay through a good a in D: g_{B\a}(y) | prod p^min(v_p(y), e_p(D \ a) + fut'_p) must have
 *       kappa(.; g(n-2)) > T-2-g(n-2), and {y, b} must satisfy relay (ii) for b in D \ a;
 *  (Y)  y itself good (kappa(y; T-2) <= 2): then h(B \ y) >= T-1 with B \ y = D u (r-1 of Kf), so every
 *       b in D needs kappa(g+_{r-1}(b); g(n-2)) > T-2-g(n-2) and every pair of D relay (ii);
 *  (FR) if r - 1 > #(not-good in Kf \ y), another future element is good: g_{B\y'}(y) with r - 2.
 * Requires ctest() just before (tot[], goodD[]).  Returns 0 if fewer than r candidates remain.     */
static int use_df = 0; static long long killed_df, filtered_df;
static int fA[MAXP], fB[MAXP]; static long long fAs[MAXP], fBs[MAXP], fst;
static inline int futq(int pi, const bs *K, int r, int *arr, long long *st) {
    if (st[pi] == fst) return arr[pi];
    int s = 0;
    if (r > 0) for (int j = 0; j < ppcnt[pi]; j++) { int c = bs_cnt_and(K, &ppm[ppstart[pi] + j]); if (!c) break; s += c < r ? c : r; }
    arr[pi] = s; st[pi] = fst; return s;
}
static int kfilter(bs *Kf, int r) {
    if (r <= 0) return 1;
    fst++;
    int kmax = T - gt[n - 1], k1 = T - 2 - gt[n - 2];
    int ngK = bs_cnt_and(Kf, &notgood);
    bs K0 = *Kf;                       /* fut computed over the unfiltered set (an upper bound) */
    int removed = 0;
    for (int k = 0; k < Wd; k++) { uint64_t w = K0.w[k]; while (w) { int y = k * 64 + __builtin_ctzll(w); w &= w - 1;
        int dead = 0;
        /* (E) */
        { long g = 1; for (int t = 0; t < nf[y]; t++) { int pi = fp[y][t], e = fe[y][t], rest = tot[pi] + futq(pi, &K0, r - 1, fA, fAs); int m = e < rest ? e : rest; while (m--) g *= primes[pi]; }
          if (kmax >= 1 && kle(g, gt[n - 1], kmax)) dead = 1; }
        /* (R) */
        for (int i = 0; i < nD && !dead; i++) if (goodD[i]) {
            int a = Dv[i]; long g = 1;
            for (int t = 0; t < nf[y]; t++) { int pi = fp[y][t], e = fe[y][t], va = 0;
                for (int q = 0; q < nf[a]; q++) if (fp[a][q] == pi) va = fe[a][q];
                int rest = tot[pi] - va + futq(pi, &K0, r - 1, fA, fAs); int m = e < rest ? e : rest; while (m--) g *= primes[pi]; }
            if (k1 >= 1 && kle(g, gt[n - 2], k1)) dead = 1;
            for (int j = 0; j < nD && !dead; j++) if (j != i && !bs_get(&adjB[y], Dv[j])) dead = 1;
        }
        /* (Y) */
        if (!dead && kle(y, T - 2, 2)) {
            for (int j = 0; j < nD && !dead; j++) {
                int b = Dv[j]; long g = 1;
                for (int t = 0; t < nf[b]; t++) { int pi = fp[b][t], e = fe[b][t], rest = tot[pi] - e + futq(pi, &K0, r - 1, fA, fAs); int m = e < rest ? e : rest; while (m--) g *= primes[pi]; }
                if (k1 >= 1 && kle(g, gt[n - 2], k1)) dead = 1;
                for (int l = j + 1; l < nD && !dead; l++) if (!bs_get(&adjB[b], Dv[l])) dead = 1;
            }
        }
        /* (FR) */
        if (!dead && r >= 2 && r - 1 > ngK - bs_get(&notgood, y)) {
            long g = 1; for (int t = 0; t < nf[y]; t++) { int pi = fp[y][t], e = fe[y][t], rest = tot[pi] + futq(pi, &K0, r - 2, fB, fBs); int m = e < rest ? e : rest; while (m--) g *= primes[pi]; }
            if (k1 >= 1 && kle(g, gt[n - 2], k1)) dead = 1;
            for (int j = 0; j < nD && !dead; j++) if (!bs_get(&adjB[y], Dv[j])) dead = 1;
        }
        if (dead) { bs_clr(Kf, y); removed++; }
    } }
    filtered_df += removed;
    if (bs_cnt(Kf) < r) { killed_df++; return 0; }
    return removed ? 2 : 1;
}

static int pcgmax = 2;
static int pc_r, pc_nl, pc_lp[64], pc_fut[64]; static uint8_t pc_ev[MAXN * 2][64];
static int pc_lmap[MAXP]; static long long pc_lstamp[MAXP], pc_call;
static long long pc_vstamp[1 << MAXN]; static uint8_t pc_vec[1 << MAXN][64];
static long long pc_mstamp[1 << MAXN][24]; static int8_t pc_mval[1 << MAXN][24];
static uint8_t *kpair;
/* kappa(prod T'; u) <= k for |T'| = 3, 4, cached by the exact key (sorted elements, u): lo = largest k
 * known to fail, hi = smallest k known to succeed.                                                 */
#define TSZ (1 << 22)
typedef struct { uint64_t key, key2; int8_t lo, hi; } tent;
static tent *ttab;
static int tuple_le(const int *el, int ne, int u, int k) {
    /* 2026-12-14 fix (Entry 283): the packed key holds at most 4 elements of 15 bits, and e[] had size 4.
     * With -gmax >= 5 this overflowed e[] and made distinct tuples share a key (unsound cache hits).
     * Tuples of 5+ elements now bypass this cache and use the exact-key pack_le_memo.               */
    if (ne > 4) {
        uint8_t G[MAXP]; memset(G, 0, np);
        for (int i = 0; i < ne; i++) { int x = el[i]; for (int q = 0; q < nf[x]; q++) G[fp[x][q]] += fe[x][q]; }
        return pack_le_memo(G, u, k);
    }
    int e[4]; for (int i = 0; i < ne; i++) e[i] = el[i];
    for (int i = 1; i < ne; i++) for (int j = i; j > 0 && e[j - 1] > e[j]; j--) { int t = e[j]; e[j] = e[j - 1]; e[j - 1] = t; }
    uint64_t key = 1; for (int i = 0; i < ne; i++) key = (key << 15) | (uint64_t)e[i];
    uint64_t key2 = (uint64_t)u + 1;
    uint64_t h = (key ^ (key2 << 59)) * 0x9E3779B97F4A7C15ULL; h ^= h >> 31;
    tent *slot = NULL;
    for (int pr = 0; pr < 32; pr++) {
        tent *t = &ttab[(h + pr) & (TSZ - 1)];
        if (t->key == key && t->key2 == key2) { slot = t; break; }
        if (t->key == 0) { slot = t; t->key = key; t->key2 = key2; t->lo = -1; t->hi = 99; break; }
    }
    if (slot) { if (k >= slot->hi) return 1; if (k <= slot->lo) return 0; }
    uint8_t G[MAXP]; memset(G, 0, np);
    for (int i = 0; i < ne; i++) { int x = e[i]; for (int q = 0; q < nf[x]; q++) G[fp[x][q]] += fe[x][q]; }
    int r = pack_le(G, u, k);
    if (slot) { if (r) { if (k < slot->hi) slot->hi = k; } else { if (k > slot->lo) slot->lo = k; } }
    return r;
}           /* kappa(ab; u) for candidate pairs, 255 = unknown */
static long long pc_calls, pc_kills;
static inline int kpair_le(int a, int b, int u, int k) {
    if (a > b) { int t = a; a = b; b = t; }
    uint8_t tmp = 255, *e = (cidx[a] >= 0 && cidx[b] >= 0) ? &kpair[((size_t)u * NC + cidx[a]) * NC + cidx[b]] : &tmp;
    if (*e == 255) {
        uint8_t G[MAXP]; memset(G, 0, np);
        for (int s = 0; s < nf[a]; s++) G[fp[a][s]] += fe[a][s];
        for (int s = 0; s < nf[b]; s++) G[fp[b][s]] += fe[b][s];
        int kk = 0; while (kk < 15 && !pack_le_memo(G, u, kk)) kk++;
        *e = kk;
    }
    return *e <= k;
}
static uint8_t *pc_v(int mask) {
    if (pc_vstamp[mask] == pc_call) return pc_vec[mask];
    uint8_t *v = pc_vec[mask]; memset(v, 0, pc_nl);
    for (int i = 0; i < nD; i++) if (mask >> i & 1) for (int l = 0; l < pc_nl; l++) v[l] += pc_ev[i][l];
    pc_vstamp[mask] = pc_call;
    return v;
}
static int pcert_rec(int mask, int t) {
    if (t < 0) return 0;
    int sz = __builtin_popcount(mask);
    if (sz + pc_r == 0) return 1;
    if (gt[sz + pc_r] <= t) return 1;
    if (sz == 0) return 0;
    if (t >= 24) { fprintf(stderr, "pcert: t = %d out of range\n", t); exit(2); }
    if (pc_mstamp[mask][t] == pc_call) return pc_mval[mask][t];
    int res = 0;
    uint8_t *v = pc_v(mask);
    if (pc_r == 0) {
        int tv = 0;
        for (int l = 0; l < pc_nl; l++) if (v[l]) tv += Hp[pc_lp[l]][v[l]];
        if (tv <= t) { res = 1; goto done; }
    }
    for (int i = 0; i < nD; i++) if (mask >> i & 1) {
        int a = Dv[i]; long g = 1;
        for (int l = 0; l < pc_nl; l++) if (pc_ev[i][l]) {
            int e = pc_ev[i][l], rest = v[l] - e + pc_fut[l]; int m = e < rest ? e : rest;
            while (m--) g *= primes[pc_lp[l]];
        }
        for (int j = 1; j <= t; j++) {
            if (!pcert_rec(mask & ~(1 << i), t - j)) break;
            if (kt[t - j][g] <= j) { res = 1; goto done; }
        }
    }
    for (int sub = mask; sub > 0; sub = (sub - 1) & mask) {
        int k = __builtin_popcount(sub);
        if (k < 2 || k > (pc_r ? pcgmax : gmax)) continue;
        if (sub == mask && pc_r == 0) continue;
        int i1 = -1, i2 = -1;
        if (k == 2) { i1 = __builtin_ctz(sub); i2 = __builtin_ctz(sub & (sub - 1)); }
        int tel[MAXN]; int built = 0;
        for (int j = 1; j <= t; j++) {
            if (!pcert_rec(mask & ~sub, t - j)) break;
            int okk;
            if (k == 2) okk = kpair_le(Dv[i1], Dv[i2], t - j, j);
            else {
                if (!built) { int ne2 = 0; for (int i = 0; i < nD; i++) if (sub >> i & 1) tel[ne2++] = Dv[i]; built = 1; }
                okk = tuple_le(tel, k, t - j, j);
            }
            if (okk) { res = 1; goto done; }
        }
    }
done:
    pc_mstamp[mask][t] = pc_call; pc_mval[mask][t] = res;
    return res;
}
/* certify h(D u Y) <= t for every completion; Kf, r as in ctest (fut over Kf) */
static int pcert1(const bs *Kf, int r, int t);
static int pcert(const bs *Kf, int r, int t) {
    /* iterative deepening on the peel size (cheap transitions first); any subfamily is sound and
     * the last pass (gmax) is the full CERT, so the outcome equals a single full pass.            */
    int gsave = gmax, res = 0;
    for (int g = 2; g <= gsave && !res; g++) { gmax = g; res = pcert1(Kf, r, t); }
    if (gsave < 2) res = pcert1(Kf, r, t);
    gmax = gsave;
    if (res) pc_kills++;
    pc_calls++;
    return res;
}
static int pcert1(const bs *Kf, int r, int t) {
    pc_call++;
    pc_r = r; pc_nl = 0;
    for (int i = 0; i < nD; i++) { int x = Dv[i]; for (int q = 0; q < nf[x]; q++) { int pi = fp[x][q];
        if (pc_lstamp[pi] != pc_call) { pc_lstamp[pi] = pc_call; pc_lmap[pi] = pc_nl; pc_lp[pc_nl++] = pi; } } }
    for (int i = 0; i < nD; i++) { memset(pc_ev[i], 0, pc_nl); int x = Dv[i]; for (int q = 0; q < nf[x]; q++) pc_ev[i][pc_lmap[fp[x][q]]] = fe[x][q]; }
    stamp++; futK = Kf; futr = r;
    for (int l = 0; l < pc_nl; l++) pc_fut[l] = r ? futp(pc_lp[l]) : 0;
    return pcert_rec((1 << nD) - 1, t);
}

static int pclevel = 0; static int pcleaf = 1;
static int use_sf = 1; static long long killed_sf, filtered_sf;
static int use_nf9; static long long killed_nf9; static int getenv_prog; static int no_g2, M_;
static int betaM(int x) { int nb = 0; for (int t = 0; t < nf[x]; t++) { long p = primes[fp[x][t]]; if (p * p * 10 > M_ && p * p < 10L * M_) nb += fe[x][t]; } return nb; }
static void dfs(int last, int minx, bs *cand) {
    nodes++; dnodes[nsel]++;
    if (getenv_prog && (nodes & 1023) == 0) { fprintf(stderr, "P nodes=%lld nf9kill=%lld sel=", nodes, killed_nf9); for (int i = 0; i < nsel; i++) fprintf(stderr, " %d", sel[i]); fprintf(stderr, " | depth"); for (int d = 1; d <= n; d++) fprintf(stderr, " %lld", dnodes[d]); fprintf(stderr, "\n"); }
    if (nsel == n) { leaf(); return; }
    int need = n - nsel;
    if (bs_cnt(cand) < need) return;
    int L = nsel + 1;
    for (int x = last - 1; x >= minx && x >= 2; x--) {
        if (!bs_get(cand, x)) continue;
        if (use_sat && !bs_sub(&mult[x], &chosen)) continue;          /* SAT1 */
        bs nc; bs_and(&nc, cand, &adj[x]);
        { int wq = x >> 6; nc.w[wq] &= (1ULL << (x & 63)) - 1; for (int k = wq + 1; k < Wd; k++) nc.w[k] = 0; }
        int need2 = need - 1;
        if (bs_cnt(&nc) < need2) { killed_adj++; continue; }
        if (use_nf9) {   /* NF2' as a feasibility bound (referee F3): every prime p >= 11 of the chosen set
                          * D = sel + {x} needs >= 3 holders in B; the missing ones are future elements,
                          * all taken from nc, and each element has <= 2 distinct primes >= 11.          */
            int pl[64], hl[64], npl = 0, bad = 0, def = 0;
            for (int i = 0; i <= nsel && !bad; i++) {
                int y = (i < nsel) ? sel[i] : x;
                for (int t = 0; t < nf[y]; t++) {
                    int p = primes[fp[y][t]]; if (p < 11) continue;
                    int f = -1; for (int r = 0; r < npl; r++) if (pl[r] == p) { f = r; break; }
                    if (f < 0) { if (npl >= 64) { bad = 0; break; } pl[npl] = p; hl[npl++] = 1; } else hl[f]++;
                }
            }
            for (int r = 0; r < npl && !bad; r++) {
                if (hl[r] >= 3) continue;
                int miss = 3 - hl[r]; def += miss;
                int c = 0;
                for (int y = (pl[r] * ((x - 1) / pl[r])); y >= 2 && c < miss; y -= pl[r]) if (y > 0 && bs_get(&nc, y)) c++;
                if (c < miss) bad = 1;
            }
            if (!bad && def > 2 * need2) bad = 1;
            /* at most 6 distinct primes >= 11 in B: 9 elements x <= 2 primes each, every prime >= 3 holders */
            if (!bad) { int inc = 0; for (int r = 0; r < npl; r++) inc += hl[r] > 3 ? hl[r] : 3; if (inc > 2 * n || npl > (2 * n) / 3) bad = 1; }
            if (!bad && no_g2) {   /* EXPERIMENT: only sets with some element of beta <= 1 (Gamma2 sets left to the type programme) */
                int has = 0; M_ = M;
                for (int i = 0; i <= nsel && !has; i++) { int y = (i < nsel) ? sel[i] : x; if (betaM(y) <= 1) has = 1; }
                if (!has) { has = 0; for (int y = x - 1; y >= 2 && !has; y--) if (bs_get(&nc, y) && betaM(y) <= 1) has = 1; if (!has) bad = 1; }
            }
            if (bad) { killed_nf9++; continue; }
        }
        sel[nsel++] = x; bs_set(&chosen, x);
        int ok = 1, mxn = 0;
        if (use_sat && use_force) ok = force_inc(&nc, &mxn);
        else { nFl[L] = 0; memset(&Fset[L], 0, sizeof(bs)); pst[L] = pen[L] = pen[L - 1]; if (use_sat) ok = sat2_plain(&nc); }
        if (!ok) killed_force++;
        else {
            nD = 0; for (int i = 0; i < nsel; i++) Dv[nD++] = sel[i];
            for (int i = 0; i < nFl[L]; i++) Dv[nD++] = Fl[L][i];
            bs Kf = nc; for (int k = 0; k < Wd; k++) Kf.w[k] &= ~Fset[L].w[k];
            int rr = need2 - nFl[L], okc = 1;
            /* SAT2 DOMAIN FILTER (Lemma SF): y in Kf with an improver of {y, x} whose two ends are
             * known outside B cannot be in B.                                                     */
            if (use_sat && use_force && use_sf && rr > 0) {
                bs inD = chosen; for (int k = 0; k < Wd; k++) inD.w[k] |= Fset[L].w[k];
                bs K0 = Kf; int rem = 0;
                for (int k = 0; k < Wd; k++) { uint64_t w = K0.w[k]; while (w) { int y = k * 64 + __builtin_ctzll(w); w &= w - 1;
                    int st = imp_at(y, x);
                    if (st < 0) continue;
                    for (long q = st; imp[q]; q += 2) {
                        int c = imp[q], d = imp[q + 1];
                        if (bs_get(&inD, c) || bs_get(&inD, d) || bs_get(&nc, c) || bs_get(&nc, d)) continue;
                        bs_clr(&Kf, y); bs_clr(&nc, y); rem++; break;
                    } } }
                filtered_sf += rem;
                if (rem && bs_cnt(&Kf) < rr) { okc = 0; killed_sf++; }
            }
            if (okc) okc = ctest(&Kf, rr);
            if (okc && use_df) {
                int fr = kfilter(&Kf, rr);
                if (!fr) okc = 0;
                else if (fr == 2) {
                    for (int k = 0; k < Wd; k++) nc.w[k] = Kf.w[k] | Fset[L].w[k];
                    okc = ctest(&Kf, rr);
                }
            }
            if (okc) {
                if (rq_minx > mxn) mxn = rq_minx;
                if (rq_has_inter) for (int k = 0; k < Wd; k++) nc.w[k] &= rq_inter.w[k] | Fset[L].w[k];
                if (use_cert && need2 > 0 && need2 <= pclevel && pcert(&Kf, rr, T)) { /* PCERT kill */ }
                else dfs(x, mxn, &nc);
            }
        }
        nsel--; bs_clr(&chosen, x);
    }
}


/* NF9 (Entry 276, notes sec. 7; valid for M >= 539): every element x of a 9-set with h >= 13 is
 * composite, x > M/10, every prime >= 11 of x is < sqrt(10M); for M >= 539 (ST9; referee F4: for M < 1210 every prime >= 11 is band) x = s*b with s
 * 11-smooth, b a product of <= 2 band primes (primes in (sigma, 10 sigma), sigma = sqrt(M/10)),
 * and s <= 9 when b has two.  Applies to M itself too.                                           */
static int use_nf9 = 0, nf9_dead = 0;
static int nf9_pool(int x) {
    if (10 * x <= M) return 0;
    int om = 0, y = x, nb = 0;
    long s = 1;
    for (int t = 0; t < nf[x]; t++) {
        int p = primes[fp[x][t]], e = fe[x][t];
        om += e;
        if (p >= 11 && (long)p * p >= 10L * M) return 0;
        if (M >= 539) {
            if ((long)p * p * 10 > M && (long)p * p < 10L * M) nb += e;            /* band prime: sigma < p < 10 sigma */
            else { if (p > 11) return 0; for (int k = 0; k < e; k++) s *= p; }
        }
    }
    (void)y;
    if (om < 2) return 0;
    if (M >= 539) { if (nb > 2) return 0; if (nb == 2 && s > 9) return 0; }
    return 1;
}
static void setup_M(void) {
    Wd = (M + 64) / 64;
    np = 0;
    for (int x = 2; x <= M; x++) isprime[x] = 1;
    for (int x = 2; x <= M; x++) if (isprime[x]) { for (int y = 2 * x; y <= M; y += x) isprime[y] = 0; primes[np++] = x; }
    if (np > MAXP) { fprintf(stderr, "too many primes\n"); exit(2); }
    ncomp = 0;
    for (int x = 2; x <= M; x++) {
        int y = x; nf[x] = 0; Om[x] = 0;
        for (int i = 0; i < np && y > 1; i++) { int p = primes[i]; if (y % p) continue; int e = 0; while (y % p == 0) { y /= p; e++; } fp[x][nf[x]] = i; fe[x][nf[x]] = e; nf[x]++; Om[x] += e; }
        if (!isprime[x]) comp[ncomp++] = x;
    }
    nf[1] = 0; Om[1] = 0;
    for (int x = 0; x <= M; x++) { maxOm[x] = 0; if (x >= 4) { maxOm[x] = maxOm[x - 1]; if (!isprime[x] && Om[x] > maxOm[x]) maxOm[x] = Om[x]; } }
    build_tv();
    memset(htab, 0, sizeof(hent) * HSZ);
    build_kt();
    memset(ttab, 0, sizeof(tent) * TSZ);
    npp = 0;
    for (int i = 0; i < np; i++) {
        ppstart[i] = npp; ppcnt[i] = 0;
        for (long q = primes[i]; q <= M; q *= primes[i]) {
            memset(&ppm[npp], 0, sizeof(bs));
            for (long y = q; y <= M; y += q) bs_set(&ppm[npp], (int)y);
            ppi[npp] = i; ppe[npp] = ppcnt[i] + 1; npp++; ppcnt[i]++;
        }
    }
    for (int x = 2; x <= M; x++) { memset(&mult[x], 0, sizeof(bs)); for (int y = 2 * x; y <= M; y += x) bs_set(&mult[x], y); }
    memset(&candset, 0, sizeof(bs));
    int kmax = T - gt[n - 1];
    for (int x = 2; x < M; x++) {
        if (isprime[x] && kmax >= 1) continue;
        if (kle(x, gt[n - 1], kmax)) continue;
        if (use_nf9 && !nf9_pool(x)) continue;
        bs_set(&candset, x);
    }
    if (use_nf9) {   /* NF2': every prime >= 11 of B lies in >= 3 elements; iterate on the candidate pool (+ M) */
        int changed = 1;
        while (changed) {
            changed = 0;
            for (int i = 0; i < np; i++) {
                int p = primes[i]; if (p < 11) continue;
                int c = (M % p == 0);
                for (int y = p; y < M; y += p) if (bs_get(&candset, y)) c++;
                if (c >= 3) continue;
                if (M % p == 0) nf9_dead = 1;
                for (int y = p; y < M; y += p) if (bs_get(&candset, y)) { bs_clr(&candset, y); changed = 1; }
            }
        }
    }
    if (use_nf9) {   /* RESTRICT TO NEIGHBOURS OF M (speed; sound: every element of B is GRP2-adjacent to M,
                      * and the dfs only ever picks from candset & adj[M]); then redo NF2'.             */
        int u2 = gt[n - 2], k2 = T - gt[n - 2];
        for (int b = 2; b < M; b++) {
            if (!bs_get(&candset, b)) continue;
            uint8_t g[MAXP]; memset(g, 0, np);
            for (int s = 0; s < nf[M]; s++) g[fp[M][s]] += fe[M][s];
            for (int s = 0; s < nf[b]; s++) g[fp[b][s]] += fe[b][s];
            if (pack_le(g, u2, k2)) bs_clr(&candset, b);
        }
        int changed = 1;
        while (changed) {
            changed = 0;
            for (int i = 0; i < np; i++) {
                int p = primes[i]; if (p < 11) continue;
                int c = (M % p == 0);
                for (int y = p; y < M; y += p) if (bs_get(&candset, y)) c++;
                if (c >= 3) continue;
                if (M % p == 0 && c > 0) nf9_dead = 1;
                for (int y = p; y < M; y += p) if (bs_get(&candset, y)) { bs_clr(&candset, y); changed = 1; }
            }
        }
        if (bs_cnt(&candset) < n - 1) nf9_dead = 1;
        if (nf9_dead) return;
    }
    NC = 0;
    for (int x = 0; x <= M; x++) cidx[x] = (x == M || (x >= 2 && bs_get(&candset, x))) ? NC++ : -1;
    if (NC > NCMAX) { fprintf(stderr, "NC=%d > NCMAX at M=%d\n", NC, M); exit(4); }
    memset(kpair, 255, (size_t)(MAXT + 1) * NC * NC);
    memset(&notgood, 0, sizeof(bs));
    for (int x = 2; x <= M; x++) if (!kle(x, T - 2, 2)) bs_set(&notgood, x);
    h3ok = (bs_cnt(&notgood) <= n - 2) && (T - 2 - gt[n - 2] >= 1);
    for (int i = 0; i < np; i++) allgood[i] = (bs_cnt_and(&ppm[ppstart[i]], &notgood) == 0);
    int u2 = gt[n - 2], k2 = T - gt[n - 2];
    for (int a = 2; a <= M; a++) memset(&adj[a], 0, sizeof(bs));
    for (int a = 2; a <= M; a++) {
        if (a < M && !bs_get(&candset, a)) continue;
        for (int b = 2; b < a; b++) {
            if (!bs_get(&candset, b)) continue;
            uint8_t g[MAXP]; memset(g, 0, np);
            for (int s = 0; s < nf[a]; s++) g[fp[a][s]] += fe[a][s];
            for (int s = 0; s < nf[b]; s++) g[fp[b][s]] += fe[b][s];
            if (pack_le(g, u2, k2)) continue;
            bs_set(&adj[a], b); bs_set(&adj[b], a);
        }
    }
    for (int a = 2; a <= M; a++) memset(&adjB[a], 0, sizeof(bs));
    for (int a = 2; a <= M; a++) {
        if (a < M && !bs_get(&candset, a)) continue;
        for (int b = 2; b < a; b++) {
            if (!bs_get(&candset, b)) continue;
            uint8_t g[MAXP]; memset(g, 0, np);
            for (int s = 0; s < nf[a]; s++) g[fp[a][s]] += fe[a][s];
            for (int s = 0; s < nf[b]; s++) g[fp[b][s]] += fe[b][s];
            if (T - 2 - gt[n - 3] >= 1 && pack_le(g, gt[n - 3], T - 2 - gt[n - 3])) continue;
            bs_set(&adjB[a], b); bs_set(&adjB[b], a);
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s Mlo Mhi [options]\n", argv[0]); return 1; }
    int Mlo = atoi(argv[1]), Mhi = atoi(argv[2]);
    for (int a = 3; a < argc; a++) {
        if (!strcmp(argv[a], "-n")) n = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-T")) T = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-g")) { char *s = argv[++a]; int k = 1; while (*s) { gt[k++] = (int)strtol(s, &s, 10); if (*s == ',') s++; } for (; k <= MAXN; k++) gt[k] = 99; }
        else if (!strcmp(argv[a], "-noc1")) use_c1 = 0;
        else if (!strcmp(argv[a], "-noc2")) use_c2 = 0;
        else if (!strcmp(argv[a], "-gmax")) gmax = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-nocert")) use_cert = 0;
        else if (!strcmp(argv[a], "-nosat")) use_sat = 0;
        else if (!strcmp(argv[a], "-noforce")) use_force = 0;
        else if (!strcmp(argv[a], "-noopt2")) use_opt2 = 0;
        else if (!strcmp(argv[a], "-mut1")) mut1 = 1;
        else if (!strcmp(argv[a], "-dumpleaf")) dumpleaf = 1;
        else if (!strcmp(argv[a], "-oldcert")) pcleaf = 0;
        else if (!strcmp(argv[a], "-nofr")) use_fr = 0;
        else if (!strcmp(argv[a], "-nodf")) use_df = 0;
        else if (!strcmp(argv[a], "-norq")) use_rq = 0;
        else if (!strcmp(argv[a], "-noh3")) use_h3 = 0;
        else if (!strcmp(argv[a], "-nosf")) use_sf = 0;
        else if (!strcmp(argv[a], "-nf9")) use_nf9 = 1;
        else if (!strcmp(argv[a], "-nog2")) no_g2 = 1;
        else if (!strcmp(argv[a], "-muth3")) mut_h3 = 1;
        else if (!strcmp(argv[a], "-mutfr")) mut_fr = 1;
        else if (!strcmp(argv[a], "-leafsat2")) leafsat2 = 1;
        else if (!strcmp(argv[a], "-pclevel")) pclevel = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-pcgmax")) pcgmax = atoi(argv[++a]);
        else { fprintf(stderr, "bad option %s\n", argv[a]); return 1; }
    }
    if (Mhi > MAXM || n > MAXN || n < 3 || T > MAXT) { fprintf(stderr, "range\n"); return 1; }
    gt[0] = 0; getenv_prog = getenv("PROG") != NULL;
    htab = calloc(HSZ, sizeof(hent));
    ttab = calloc(TSZ, sizeof(tent));
    kpair = malloc((size_t)(MAXT + 1) * NCMAX * NCMAX);
    pc = malloc(sizeof(unsigned short) * PSTK); pd = malloc(sizeof(unsigned short) * PSTK);
    for (M = Mlo; M <= Mhi; M++) {
        clock_t t0 = clock();
        setup_M();
        killed_nf9 = 0; pend_drop = pc_kills = pc_calls = killed_fr = killed_df = filtered_df = killed_rq = killed_sf = filtered_sf = 0; nodes = leaves_dfs = leaves_out = killed_sat2 = killed_cert = killed_force = killed_c1n = killed_c2n = killed_adj = 0;
        memset(dnodes, 0, sizeof dnodes);
        int kmax = T - gt[n - 1];
        if (use_nf9 && (M < 539 || !nf9_pool(M) || nf9_dead)) { fprintf(stderr, "S M=%d NF9 kills all (M not in pool or a prime of M has < 3 holders)\n", M); nf9_dead = 0; continue; }
        if ((isprime[M] && kmax >= 1) || kle(M, gt[n - 1], kmax)) { fprintf(stderr, "S M=%d ELEM(M) kills all\n", M); continue; }
        build_improvers();
        nsel = 0; memset(&chosen, 0, sizeof(bs));
        sel[nsel++] = M; bs_set(&chosen, M);
        if (use_sat && use_force) build_sac();
        bs c0; bs_and(&c0, &candset, &adj[M]);
        nFl[1] = 0; memset(&Fset[1], 0, sizeof(bs)); pst[1] = pen[1] = 0;
        dfs(M, 2, &c0);
        fprintf(stderr, "S nf9kill=%lld M=%d sdead=%lld/%d nodes=%lld adj=%lld force=%lld c1=%lld c2=%lld fr=%lld rq=%lld sf=%lld/%lld df=%lld/%lld leaves_dfs=%lld sat2=%lld cert=%lld out=%lld secs=%.2f drop=%lld pc=%lld/%lld depth",
                killed_nf9, M, static_dead, sac_rounds, nodes, killed_adj, killed_force, killed_c1n, killed_c2n, killed_fr, killed_rq, killed_sf, filtered_sf, killed_df, filtered_df, leaves_dfs, killed_sat2, killed_cert, leaves_out, (double)(clock() - t0) / CLOCKS_PER_SEC, pend_drop, pc_kills, pc_calls);
        for (int d = 1; d <= n; d++) fprintf(stderr, " %lld", dnodes[d]);
        fprintf(stderr, "\n");
        fflush(stdout); fflush(stderr);
    }
    return 0;
}
