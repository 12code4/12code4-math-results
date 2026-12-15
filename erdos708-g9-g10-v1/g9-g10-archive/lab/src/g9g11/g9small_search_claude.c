/* g9small_search_claude.c -- Erdos #708, own exact search for the small range of g(9) <= 12
 * (2026-12-13, Claude).  Proofs of every rule: results/g9-g11/small-search/NOTES.txt.
 *
 * Task.  For every M in [Mlo, Mhi] list every n-set B (n = 9 by default) of distinct integers in
 * [2, M] with max B = M that survives the necessary conditions for "h(B, I) >= T+1 on some window
 * I of length M" (T = 12 by default), restricted to SATURATED sets (Lemma SAT: if a counterexample
 * exists, one with maximal element sum among the n-sets B' with max B' = M and prod B | prod B'
 * exists, and it is closed under multiples in [2, M] and has no improving pair replacement).
 *
 * Rules (all [proved] in NOTES.txt; gt[] = proven upper bounds for g(k), k < n):
 *   SAT1  x in B, y = kx <= M (k >= 2)  =>  y in B.                         (saturation)
 *   SAT2  no a < b in B, c != d not in B, 2 <= c, d <= M, ab | cd, c + d > a + b.
 *   ELEM  every element x is composite with floor(M/x) <= T - gt[n-1] ... (special case of ZK)
 *   GRP   for every T' subset B with 1 <= |T'| < n:  kappa_M(prod T'; gt[n-|T'|]) > T - gt[n-|T'|]
 *         (Lemma peel + eq. (sub)); used for |T'| = 2 (and 3 with -t3) during the DFS.
 *   CERT  at a leaf: the ZK/peel/TV dynamic programme cert(B, T) (NOTES.txt, Lemma CERT) fails.
 * A printed leaf is NOT claimed to be a counterexample; it must be decided by an exact
 * all-window program (hexact dec T, g7fw2 T).
 *
 * usage: g9small_search_claude Mlo Mhi [-n N] [-T T] [-g g1,g2,...] [-t3] [-nocert] [-nosat]
 *                                [-allpairs] > leaves.txt      (stderr: per-M statistics)
 *   -g: proven bounds g(1),..,g(n-1) (default 1,2,4,5,6,8,9,11).
 *   -nosat: drop SAT1/SAT2 (then every surviving set is listed; for validation only).
 * Output: "L M a_1 ... a_n" (increasing).  "S M nodes leaves_dfs leaves_out secs" per M on stderr.
 * Build: cc -O2 -o g9small g9small_search_claude.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXM 400
#define MAXP 80
#define MAXN 12
#define W 7                      /* 64-bit words for bitsets over [0, MAXM) */

typedef struct { uint64_t w[W]; } bs;
static inline void bs_set(bs *b, int i) { b->w[i >> 6] |= 1ULL << (i & 63); }
static inline int bs_get(const bs *b, int i) { return (b->w[i >> 6] >> (i & 63)) & 1; }
static inline void bs_and(bs *r, const bs *a, const bs *b) { for (int k = 0; k < W; k++) r->w[k] = a->w[k] & b->w[k]; }
static inline int bs_cnt(const bs *b) { int c = 0; for (int k = 0; k < W; k++) c += __builtin_popcountll(b->w[k]); return c; }
static inline int bs_sub(const bs *a, const bs *b) { for (int k = 0; k < W; k++) if (a->w[k] & ~b->w[k]) return 0; return 1; }

static int n = 9, T = 12, gt[MAXN + 1] = {0, 1, 2, 4, 5, 6, 8, 9, 11, 99, 99, 99, 99};
static int use_t3 = 0, use_cert = 1, use_sat = 1, gmax = 4, use_c1 = 1, use_c2 = 1;
static int M;
static int np, primes[MAXP], pidx[MAXM + 1];
static int nf[MAXM + 1], fp[MAXM + 1][10], fe[MAXM + 1][10], Om[MAXM + 1];   /* factorisations */
static int isprime[MAXM + 1];

/* ---------------- kappa_M(G; u) <= k : W'-packability (Definition W') ------------------------
 * G given as an exponent vector over prime indices.  Composite pieces are chosen in decreasing
 * order; the i-th (i = rank) must satisfy floor(M/q) >= u + i, i.e. q <= M/(u+i).  Pieces may be
 * taken to divide G jointly (replace a piece by its gcd with what is left: caps only get easier).
 * Free prime pieces cover the rest one prime factor at a time.                                */
static int ncomp, comp[MAXM];                 /* composites <= M, increasing */
static int maxOm[MAXM + 1];                   /* max Omega(q) over composite q <= x */
static int pack_rec(uint8_t *G, int om, int u, int rank, int qlim, int k) {
    if (om <= k) return 1;
    if (k == 0) return 0;
    int cap = M / (u + rank);
    if (cap > qlim) cap = qlim;
    if (cap < 4) return 0;
    if (k * (maxOm[cap] - 1) < om - k) return 0;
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
static int pack_le(const uint8_t *G0, int u, int k) {
    if (k < 0) return 0;
    uint8_t G[MAXP]; int om = 0;
    for (int i = 0; i < np; i++) { G[i] = G0[i]; om += G0[i]; }
    if (om <= k) return 1;
    return pack_rec(G, om, u, 1, MAXM, k);
}
/* memoised version keyed exactly by (exponent vector, u, k); exponents < 64 (6 bits each) */
#define HSZ (1 << 20)
#define KW 9
typedef struct { uint64_t key[KW]; int8_t used, res; } hent;
static hent *htab;
static long long hhit, hmiss;
static int pack_le_memo(const uint8_t *G, int u, int k) {
    if (k < 0) return 0;
    uint64_t key[KW]; memset(key, 0, sizeof key);
    for (int i = 0; i < np; i++) {
        if (G[i] >= 64) return pack_le(G, u, k);
        key[i / 10] |= (uint64_t)G[i] << (6 * (i % 10));
    }
    key[KW - 1] = (uint64_t)u << 32 | (uint32_t)k;
    uint64_t h = 1469598103934665603ULL;
    for (int w = 0; w < KW; w++) h = (h ^ key[w]) * 1099511628211ULL, h ^= h >> 29;
    uint64_t slot = h & (HSZ - 1);
    for (int probe = 0; probe < 16; probe++) {
        hent *e = &htab[(slot + probe) & (HSZ - 1)];
        if (!e->used) { hmiss++; int r = pack_le(G, u, k); memcpy(e->key, key, sizeof key); e->used = 1; e->res = r; return r; }
        if (!memcmp(e->key, key, sizeof key)) { hhit++; return e->res; }
    }
    hmiss++;
    return pack_le(G, u, k);    /* table crowded: compute without storing */
}

/* ---------------- Theorem TV: h <= sum_p H_p(e_p) -------------------------------------------- */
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

/* ---------------- Lemma CERT: the ZK / peel / TV dynamic programme on subsets of B --------- */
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
    /* ZK, gcd form: h(S) <= h(S\a) + max(1, kappa(g_a; h(S\a))), g_a = prod p^min(v_p(a), v_p(prod S\a)) */
    for (int i = 0; i < Bn; i++) if (mask >> i & 1) {
        int a = Bv[i]; uint8_t g[MAXP]; memset(g, 0, np);
        for (int s = 0; s < nf[a]; s++) { int pi = fp[a][s], e = fe[a][s], rest = v[pi] - e; g[pi] = e < rest ? e : rest; }
        /* cert(.,t-j) gets harder and kappa(.;t-j) <= j easier as j grows (both monotone) */
        for (int j = 1; j <= t; j++) {
            if (!cert(mask & ~(1 << i), t - j)) break;      /* need h(S\a) <= t-j */
            if (pack_le_memo(g, t - j, j)) { *m = 1; return 1; }
        }
    }
    /* group peel, 2 <= |T'| <= 4, T' != S: h(S) <= h(S\T') + kappa(prod T'; h(S\T')) */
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

/* ---------------- search ---------------------------------------------------------------------- */
static bs mult[MAXM + 1];        /* strict multiples of x in (x, M] */
static bs adj[MAXM + 1];         /* pair graph: b adjacent to a iff {a,b} survives GRP for |T'|=2 */
static bs candset;               /* candidates for elements below M */
static int sel[MAXN], nsel;
static bs chosen;
static long long nodes, leaves_dfs, leaves_out, killed_sat2, killed_cert;
static int u2, k2, u3, k3;       /* GRP parameters for pairs and triples */

/* SAT2 improver lists: for a < b < M (both candidates), all {c, d}, c < d, c, d in [2, M-1] \ {a, b},
 * with ab | cd and c + d > a + b.  During the DFS every y in [2, M] that is neither chosen nor a
 * remaining candidate is known to be outside the final B, so an improver with both c, d known to
 * be outside kills the node (SAT2 for the final set).                                           */
static int *impstart;            /* index a*(MAXM+1)+b -> offset, -1 if none built */
static unsigned short *imp; static long nimp, impcap;
static void build_improvers(void) {
    static int first = 1;
    if (first) { impstart = malloc(sizeof(int) * (MAXM + 1) * (MAXM + 1)); impcap = 1 << 20; imp = malloc(sizeof(unsigned short) * impcap); first = 0; }
    nimp = 0;
    for (int a = 2; a < M; a++) for (int b = a + 1; b < M; b++) {
        impstart[a * (MAXM + 1) + b] = -1;
        if (!bs_get(&candset, a) || !bs_get(&candset, b) || !bs_get(&adj[a], b)) continue;
        impstart[a * (MAXM + 1) + b] = (int)nimp;
        long ab = (long)a * b; int s = a + b;
        for (int c = 2; c < M; c++) {
            if (c == a || c == b) continue;
            long g = ab, cc = c; while (cc) { long r = g % cc; g = cc; cc = r; }
            long need = ab / g;
            if (need >= M) continue;
            for (long d = ((M - 1) / need) * need; d > c && d + c > s; d -= need) {
                if (d == a || d == b) continue;
                if (nimp + 3 > impcap) { impcap *= 2; imp = realloc(imp, sizeof(unsigned short) * impcap); }
                imp[nimp++] = (unsigned short)c; imp[nimp++] = (unsigned short)d;
            }
        }
        if (nimp + 1 > impcap) { impcap *= 2; imp = realloc(imp, sizeof(unsigned short) * impcap); }
        imp[nimp++] = 0;   /* terminator */
    }
}
static long long killed_sat2n;
static int sat2_node(const bs *cand) {
    /* returns 0 if some chosen pair (both < M) has an improver with both entries known outside */
    for (int i = 0; i < nsel; i++) for (int j = 0; j < nsel; j++) {
        int a = sel[i], b = sel[j];
        if (a >= b || b == M) continue;
        int st = impstart[a * (MAXM + 1) + b];
        if (st < 0) continue;
        for (long q = st; imp[q]; q += 2) {
            int c = imp[q], d = imp[q + 1];
            if (!bs_get(&chosen, c) && !bs_get(cand, c) && !bs_get(&chosen, d) && !bs_get(cand, d)) return 0;
        }
    }
    return 1;
}

static int sat2_ok(void) {
    /* SAT2: a<b in B, c != d in [2,M] \ B, ab | cd, c + d > a + b  => not maximal */
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
        if (sel[i] == M || sel[j] == M) continue;   /* B' must keep its maximum M */
        long ab = (long)sel[i] * sel[j]; int s = sel[i] + sel[j];
        for (int c = 2; c <= M; c++) {
            if (bs_get(&chosen, c)) continue;
            long g = ab, cc = c; while (cc) { long r = g % cc; g = cc; cc = r; }   /* gcd(ab, c) */
            long need = ab / g;                     /* d must be a multiple of need */
            if (need > M) continue;
            for (long d = (M / need) * need; d >= 2 && d + c > s; d -= need) {
                if (d == c || bs_get(&chosen, (int)d)) continue;
                return 0;
            }
        }
    }
    return 1;
}

static void leaf(void) {
    leaves_dfs++;
    if (use_sat && !sat2_ok()) { killed_sat2++; return; }
    if (use_cert) {
        Bn = n; for (int i = 0; i < n; i++) Bv[i] = sel[i];
        memset(memo, 0, sizeof(int8_t) * 24 * (1 << n));
        if (cert((1 << n) - 1, T)) { killed_cert++; return; }
    }
    leaves_out++;
    int s[MAXN]; for (int i = 0; i < n; i++) s[i] = sel[n - 1 - i];
    printf("L %d", M); for (int i = 0; i < n; i++) printf(" %d", s[i]); printf("\n");
}

static int triple_ok(int x) {
    /* GRP for |T'| = 3 with the new element x */
    for (int i = 0; i < nsel; i++) for (int j = i + 1; j < nsel; j++) {
        uint8_t g[MAXP]; memset(g, 0, np);
        int t3[3] = {sel[i], sel[j], x};
        for (int a = 0; a < 3; a++) for (int s = 0; s < nf[t3[a]]; s++) g[fp[t3[a]][s]] += fe[t3[a]][s];
        if (pack_le_memo(g, u3, k3)) return 0;
    }
    return 1;
}

/* ELEM-ZK with optimistic completion: for chosen a, g_a divides
 *   g+_a = prod_p p^min(v_p(a), v_p(prod chosen \ a) + fut_p),
 * fut_p = (slots left) * max v_p over remaining candidates >= what the rest of B can add.
 * kappa(g_a; gt[n-1]) <= kappa(g+_a; gt[n-1]) (divisibility), so kappa(g+_a; gt[n-1]) <= T-gt[n-1]
 * kills (Lemma ZK with h(B\a) <= g(n-1)).                                                  */
static long long killed_c1n;
static int c1_node(const bs *cand, int need) {
    int kmax = T - gt[n - 1];
    if (kmax < 1) return 1;
    uint8_t tot[MAXP], mx[MAXP]; memset(tot, 0, np); memset(mx, 0, np);
    for (int i = 0; i < nsel; i++) { int x = sel[i]; for (int t = 0; t < nf[x]; t++) tot[fp[x][t]] += fe[x][t]; }
    if (need > 0) for (int k = 0; k < W; k++) { uint64_t w = cand->w[k]; while (w) { int y = k * 64 + __builtin_ctzll(w); w &= w - 1;
        for (int t = 0; t < nf[y]; t++) if (fe[y][t] > mx[fp[y][t]]) mx[fp[y][t]] = fe[y][t]; } }
    for (int i = 0; i < nsel; i++) {
        int a = sel[i]; uint8_t g[MAXP]; memset(g, 0, np);
        for (int t = 0; t < nf[a]; t++) { int pi = fp[a][t], e = fe[a][t], rest = tot[pi] - e + need * mx[pi]; g[pi] = e < rest ? e : rest; }
        if (pack_le_memo(g, gt[n - 1], kmax)) return 0;
    }
    return 1;
}

/* Relay at depth 2 with optimistic completion.  If kappa(g+_a; T-2) <= 2 then a is "good":
 * h(B\a) <= T-2 would give h(B) <= T (ZK), so h(B\a) >= T-1.  Then inside B\a:
 *  (i)  b != a with kappa(g+(a)_b; gt[n-2]) <= T-2-gt[n-2] gives h(B\a) <= T-2 (ZK in B\a),
 *       g(a)_b = prod p^min(v_p(b), v_p(prod B\{a,b})) divides g+(a)_b;
 *  (ii) b, c != a with kappa(bc; gt[n-3]) <= T-2-gt[n-3] gives h(B\a) <= T-2 (peel in B\a).  */
static long long killed_c2n;
static bs adjB[MAXM + 1];        /* adjB[b] has c iff {b,c} does NOT satisfy (ii) */
static int c2_node(const bs *cand, int need) {
    int k1 = T - 2 - gt[n - 2];
    uint8_t tot[MAXP], mx[MAXP]; memset(tot, 0, np); memset(mx, 0, np);
    for (int i = 0; i < nsel; i++) { int x = sel[i]; for (int t = 0; t < nf[x]; t++) tot[fp[x][t]] += fe[x][t]; }
    if (need > 0) for (int k = 0; k < W; k++) { uint64_t w = cand->w[k]; while (w) { int y = k * 64 + __builtin_ctzll(w); w &= w - 1;
        for (int t = 0; t < nf[y]; t++) if (fe[y][t] > mx[fp[y][t]]) mx[fp[y][t]] = fe[y][t]; } }
    for (int i = 0; i < nsel; i++) {
        int a = sel[i]; uint8_t g[MAXP]; memset(g, 0, np);
        for (int t = 0; t < nf[a]; t++) { int pi = fp[a][t], e = fe[a][t], rest = tot[pi] - e + need * mx[pi]; g[pi] = e < rest ? e : rest; }
        if (!pack_le_memo(g, T - 2, 2)) continue;                    /* a not known to be good */
        for (int j = 0; j < nsel; j++) if (j != i) {
            int b = sel[j];
            for (int t = 0; t < nf[a]; t++) tot[fp[a][t]] -= fe[a][t];
            memset(g, 0, np);
            for (int t = 0; t < nf[b]; t++) { int pi = fp[b][t], e = fe[b][t], rest = tot[pi] - e + need * mx[pi]; g[pi] = e < rest ? e : rest; }
            for (int t = 0; t < nf[a]; t++) tot[fp[a][t]] += fe[a][t];
            if (k1 >= 1 && pack_le_memo(g, gt[n - 2], k1)) return 0;
            for (int l = j + 1; l < nsel; l++) if (l != i && !bs_get(&adjB[b], sel[l])) return 0;
        }
    }
    return 1;
}

static void dfs(int last, bs *cand) {
    nodes++;
    if (nsel == n) { leaf(); return; }
    int need = n - nsel;
    if (bs_cnt(cand) < need) return;
    for (int x = last - 1; x >= 2; x--) {
        if (!bs_get(cand, x)) continue;
        /* the elements still to be chosen are <= x: at least need-1 candidates below x */
        if (use_sat && !bs_sub(&mult[x], &chosen)) continue;          /* SAT1 */
        if (use_t3 && nsel >= 2 && !triple_ok(x)) continue;
        bs nc; bs_and(&nc, cand, &adj[x]);
        /* only candidates < x remain */
        { int wq = x >> 6; nc.w[wq] &= (1ULL << (x & 63)) - 1; for (int k = wq + 1; k < W; k++) nc.w[k] = 0; }
        sel[nsel++] = x; bs_set(&chosen, x);
        if (use_sat && !sat2_node(&nc)) { killed_sat2n++; nsel--; chosen.w[x >> 6] &= ~(1ULL << (x & 63)); continue; }
        if (use_c1 && !c1_node(&nc, n - nsel)) { killed_c1n++; nsel--; chosen.w[x >> 6] &= ~(1ULL << (x & 63)); continue; }
        if (use_c2 && !c2_node(&nc, n - nsel)) { killed_c2n++; nsel--; chosen.w[x >> 6] &= ~(1ULL << (x & 63)); continue; }
        dfs(x, &nc);
        nsel--; chosen.w[x >> 6] &= ~(1ULL << (x & 63));
    }
}

static void setup_M(void) {
    np = 0;
    for (int x = 2; x <= M; x++) isprime[x] = 1;
    for (int x = 2; x <= M; x++) if (isprime[x]) { for (int y = 2 * x; y <= M; y += x) isprime[y] = 0; pidx[x] = np; primes[np++] = x; }
    ncomp = 0;
    for (int x = 2; x <= M; x++) {
        int y = x; nf[x] = 0; Om[x] = 0;
        for (int i = 0; i < np && y > 1; i++) { int p = primes[i]; if (y % p) continue; int e = 0; while (y % p == 0) { y /= p; e++; } fp[x][nf[x]] = i; fe[x][nf[x]] = e; nf[x]++; Om[x] += e; }
        if (!isprime[x]) comp[ncomp++] = x;
    }
    for (int x = 0; x <= M; x++) { maxOm[x] = 0; if (x >= 4) { maxOm[x] = maxOm[x - 1]; if (!isprime[x] && Om[x] > maxOm[x]) maxOm[x] = Om[x]; } }
    build_tv();
    memset(htab, 0, sizeof(hent) * HSZ);   /* keys depend on M */
    for (int x = 2; x <= M; x++) { memset(&mult[x], 0, sizeof(bs)); for (int y = 2 * x; y <= M; y += x) bs_set(&mult[x], y); }
    /* candidates: composite x < M with floor(M/x) <= T - gt[n-1]   (ELEM; g_x | x) */
    memset(&candset, 0, sizeof(bs));
    int kmax = T - gt[n - 1];               /* kappa(g; gt[n-1]) <= kmax kills; for kmax = 1: g composite, M/g >= gt+1 */
    for (int x = 2; x < M; x++) {
        if (isprime[x] && kmax >= 1) continue;          /* g_x in {1, x}: kappa <= 1 */
        uint8_t g[MAXP]; memset(g, 0, np);
        for (int s = 0; s < nf[x]; s++) g[fp[x][s]] = fe[x][s];
        if (pack_le(g, gt[n - 1], kmax)) continue;      /* even g_x = x would be packable */
        bs_set(&candset, x);
    }
    /* pair graph (GRP, |T'| = 2): kills if kappa(ab; gt[n-2]) <= T - gt[n-2] */
    u2 = gt[n - 2]; k2 = T - gt[n - 2];
    u3 = gt[n - 3]; k3 = T - gt[n - 3];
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
    /* depth-2 pair graph (relay rule (ii)) */
    for (int a = 2; a <= M; a++) memset(&adjB[a], 0, sizeof(bs));
    for (int a = 2; a <= M; a++) for (int b = 2; b < a; b++) {
        uint8_t g[MAXP]; memset(g, 0, np);
        for (int s = 0; s < nf[a]; s++) g[fp[a][s]] += fe[a][s];
        for (int s = 0; s < nf[b]; s++) g[fp[b][s]] += fe[b][s];
        if (T - 2 - gt[n - 3] >= 1 && pack_le(g, gt[n - 3], T - 2 - gt[n - 3])) continue;
        bs_set(&adjB[a], b); bs_set(&adjB[b], a);
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s Mlo Mhi [-n N] [-T T] [-g g1,..] [-t3] [-nocert] [-nosat]\n", argv[0]); return 1; }
    int Mlo = atoi(argv[1]), Mhi = atoi(argv[2]);
    for (int a = 3; a < argc; a++) {
        if (!strcmp(argv[a], "-n")) n = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-T")) T = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-g")) { char *s = argv[++a]; int k = 1; while (*s) { gt[k++] = (int)strtol(s, &s, 10); if (*s == ',') s++; } for (; k <= MAXN; k++) gt[k] = 99; }
        else if (!strcmp(argv[a], "-t3")) use_t3 = 1;
        else if (!strcmp(argv[a], "-noc1")) use_c1 = 0;
        else if (!strcmp(argv[a], "-noc2")) use_c2 = 0;
        else if (!strcmp(argv[a], "-gmax")) gmax = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-nocert")) use_cert = 0;
        else if (!strcmp(argv[a], "-nosat")) use_sat = 0;
        else { fprintf(stderr, "bad option %s\n", argv[a]); return 1; }
    }
    if (Mhi >= MAXM || n > MAXN || n < 3) { fprintf(stderr, "range\n"); return 1; }
    gt[0] = 0;
    htab = calloc(HSZ, sizeof(hent));
    for (M = Mlo; M <= Mhi; M++) {
        clock_t t0 = clock();
        setup_M();
        nodes = leaves_dfs = leaves_out = killed_sat2 = killed_cert = killed_sat2n = killed_c1n = killed_c2n = 0;
        build_improvers();
        /* M itself is always in B */
        {   /* ELEM for M itself */
            uint8_t g[MAXP]; memset(g, 0, np);
            for (int s = 0; s < nf[M]; s++) g[fp[M][s]] = fe[M][s];
            int kmax = T - gt[n - 1];
            if ((isprime[M] && kmax >= 1) || pack_le(g, gt[n - 1], kmax)) {
                fprintf(stderr, "S M=%d ELEM(M) kills all\n", M); continue; }
        }
        nsel = 0; memset(&chosen, 0, sizeof(bs));
        sel[nsel++] = M; bs_set(&chosen, M);
        bs c0; bs_and(&c0, &candset, &adj[M]);
        dfs(M, &c0);
        fprintf(stderr, "S M=%d nodes=%lld sat2node=%lld c1node=%lld c2node=%lld leaves_dfs=%lld sat2=%lld cert=%lld out=%lld secs=%.2f\n",
                M, nodes, killed_sat2n, killed_c1n, killed_c2n, leaves_dfs, killed_sat2, killed_cert, leaves_out, (double)(clock() - t0) / CLOCKS_PER_SEC);
        fflush(stdout); fflush(stderr);
    }
    return 0;
}
