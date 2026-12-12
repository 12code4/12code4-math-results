/* referee_bridges.c -- C port of the independent referee checker src/referee_bridges.py
 * (Opus referee of JOURNAL Entries 3, 6, 8; 2026-10-15).  Shares NO code, encoding or arithmetic
 * with bridges_tm.{c,py}:
 *   - full-ROW transfer matrix: per source row state, a DFS over columns chooses (right edge,
 *     up edge) at each vertex with only a degree filter (interior degree 0 or 2; degree 1 only in
 *     column 0 = the start and column L-1 = the end, at most one each);
 *   - connectivity by union-find on {row vertices} + {labels of the incoming row state}; a loop
 *     is a redundant union.  No parenthesis encoding, no planarity assumption (Lemma 3 unused);
 *   - labels per slot (4 bits): 0 empty, 1 start strand, 2 end strand, 3.. arcs, canonical by
 *     first appearance;
 *   - kink-position state sets are recorded as the prefixes of the column DFS (after columns
 *     0..c-1: up edges of 0..c-1, the edge entering column c, the down edges of c..L-1), so they
 *     can be compared with bridges_tm.c's V_c;
 *   - point evaluation in x87 long double (64-bit mantissa, round to nearest), ONE pass, with an
 *     a-priori error bound (nonnegative data: every row multiplies each component by a factor in
 *     [1-g, 1+g], g = gamma_{M+L}, M = max number of terms per target).  The raw long doubles are
 *     printed EXACTLY (integer mantissa * 2^exp) and the bounds, the Lemma-4 tail and the
 *     comparison are done in exact rationals by `referee_bridges.py cmp`.
 * Usage: rb LMAX XHEX        (spans 2..LMAX at x; prints KINK, PASS lines)
 * Build: gcc -O2 -Wall -o rb referee_bridges.c -lm      (no -ffast-math!)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <time.h>

#define MAXL 15
static int L;

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void die(const char *m) { printf("FATAL %s\n", m); fflush(stdout); exit(1); }
static void *xrealloc(void *p, size_t n) { p = realloc(p, n ? n : 1); if (!p) die("oom"); return p; }

/* ---------------------------------------------------------------- hash map uint64 -> uint32 */
typedef struct { uint64_t *k; uint32_t *v; size_t cap, n; } Map;
#define EMPTYK UINT64_MAX
static uint64_t mix(uint64_t x) { x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27; x *= 0x94d049bb133111ebULL; x ^= x >> 31; return x; }
static void map_init(Map *m, size_t cap) {
    m->cap = cap; m->n = 0; m->k = xrealloc(NULL, cap * 8); m->v = xrealloc(NULL, cap * 4);
    for (size_t i = 0; i < cap; i++) m->k[i] = EMPTYK;
}
static void map_free(Map *m) { free(m->k); free(m->v); m->k = NULL; m->v = NULL; }
static uint32_t map_get_or_add(Map *m, uint64_t key, uint32_t val, int *added);
static void map_grow(Map *m) {
    Map t; map_init(&t, m->cap * 2);
    for (size_t i = 0; i < m->cap; i++) if (m->k[i] != EMPTYK) { int a; map_get_or_add(&t, m->k[i], m->v[i], &a); }
    map_free(m); *m = t;
}
static uint32_t map_get_or_add(Map *m, uint64_t key, uint32_t val, int *added) {
    if (2 * (m->n + 1) > m->cap) map_grow(m);
    size_t mask = m->cap - 1, h = mix(key) & mask;
    while (m->k[h] != EMPTYK) { if (m->k[h] == key) { *added = 0; return m->v[h]; } h = (h + 1) & mask; }
    m->k[h] = key; m->v[h] = val; m->n++; *added = 1; return val;
}

/* ---------------------------------------------------------------- row TM by DFS */
static Map rows;                  /* row state key -> index */
static uint64_t *rkey; static size_t nrow, rcap;
static Map kink[MAXL];            /* kink c = 1..L-1 prefix states (sets) */
static uint32_t *tdst; static uint8_t *tk; static size_t ntr, tcap;
static uint64_t *toff;
static uint32_t *csrc; static uint8_t *ck; static size_t ncp, ccap;

static int lab[MAXL];             /* labels of down edges into columns of the current source */
static uint32_t cur_src;

static int find(int8_t *p, int u) { while (p[u] != u) { p[u] = p[p[u]]; u = p[u]; } return u; }
static int unite(int8_t *p, int a, int b) { a = find(p, a); b = find(p, b); if (a == b) return 0; p[a] = b; return 1; }

/* key of the cut after columns 0..c-1 have been processed (c = 1..L):
   slot i < c: up edge of column i (node: vertex i); slot c: edge from column c-1 to c (vertex c-1);
   slot i+1 (i >= c): down edge into column i (node: label node). */
static uint64_t cut_key(int8_t *p, int c, unsigned ups, int hr, int snode, int enode) {
    int node[MAXL + 1], ns = L + 1;
    for (int s = 0; s < ns; s++) node[s] = -1;
    for (int i = 0; i < c; i++) if (ups >> i & 1) node[i] = i;
    if (hr) node[c] = c - 1;
    for (int i = c; i < L; i++) if (lab[i]) node[i + 1] = L + lab[i];
    int rs = snode >= 0 ? find(p, snode) : -2, re = enode >= 0 ? find(p, enode) : -2;
    int roots[MAXL + 1], ids[MAXL + 1], nr = 0, next = 3;
    uint64_t key = 0;
    for (int s = 0; s < ns; s++) {
        if (node[s] < 0) continue;
        int r = find(p, node[s]), v;
        if (r == rs) v = 1;
        else if (r == re) v = 2;
        else {
            int j; for (j = 0; j < nr; j++) if (roots[j] == r) break;
            if (j == nr) { roots[nr] = r; ids[nr] = next++; nr++; }
            v = ids[j];
        }
        if (v > 15) die("label overflow");
        key |= (uint64_t)v << (4 * s);
    }
    return key;
}

static void add_trans(uint64_t key, int k) {
    int added;
    uint32_t d = map_get_or_add(&rows, key, (uint32_t)nrow, &added);
    if (added) { if (nrow == rcap) { rcap = rcap ? 2 * rcap : 1024; rkey = xrealloc(rkey, rcap * 8); } rkey[nrow++] = key; }
    if (ntr == tcap) { tcap = tcap ? 2 * tcap : 1 << 16; tdst = xrealloc(tdst, tcap * 4); tk = xrealloc(tk, tcap); }
    tdst[ntr] = d; tk[ntr] = (uint8_t)k; ntr++;
}
static void add_comp(int k) {
    if (ncp == ccap) { ccap = ccap ? 2 * ccap : 1024; csrc = xrealloc(csrc, ccap * 4); ck = xrealloc(ck, ccap); }
    csrc[ncp] = cur_src; ck[ncp] = (uint8_t)k; ncp++;
}

static void dfs(int j, const int8_t *par, int hl, unsigned ups, int k, int snode, int enode) {
    int d = lab[j] != 0;
    for (int hr = 0; hr <= (j < L - 1); hr++)
        for (int uj = 0; uj <= 1; uj++) {
            int deg = d + hl + hr + uj, sn = snode, en = enode;
            if (deg == 1) {
                if (j == 0 && sn < 0) sn = 0;                   /* the start vertex w_1 */
                else if (j == L - 1 && en < 0) en = L - 1;      /* the end vertex w_n */
                else continue;
            } else if (deg != 0 && deg != 2) continue;
            int8_t p[2 * MAXL + 20];
            memcpy(p, par, sizeof p);
            if (d && !unite(p, j, L + lab[j])) continue;       /* loop */
            if (hl && !unite(p, j, j - 1)) continue;           /* loop */
            unsigned u2 = ups | ((unsigned)uj << j);
            int k2 = k + (deg > 0);
            if (deg > 0 && sn >= 0 && en >= 0 && find(p, sn) == find(p, en)) {   /* walk closed */
                int empty = (u2 == 0) && !hr;
                for (int i = j + 1; i < L; i++) if (lab[i]) empty = 0;
                if (empty) add_comp(k2);
                continue;
            }
            if (j < L - 1) {
                int a; map_get_or_add(&kink[j + 1], cut_key(p, j + 1, u2, hr, sn, en), 0, &a);
                dfs(j + 1, p, hr, u2, k2, sn, en);
            } else {
                uint64_t key = cut_key(p, L, u2, 0, sn, en) << 4;  /* slot i -> i+1: row state */
                if (key == 0) { if (k2) die("empty successor of an occupied row"); continue; }
                add_trans(key, k2);
            }
        }
}

static void build(int l) {
    L = l;
    map_init(&rows, 1 << 10); nrow = 0; ntr = 0; ncp = 0;
    for (int c = 1; c < L; c++) map_init(&kink[c], 1 << 10);
    int a; map_get_or_add(&rows, 0, 0, &a);
    if (rcap == 0) { rcap = 1024; rkey = xrealloc(NULL, rcap * 8); }
    rkey[nrow++] = 0;
    toff = NULL;
    size_t offcap = 0;
    for (size_t i = 0; i < nrow; i++) {
        if (i + 1 >= offcap) { offcap = offcap ? 2 * offcap : 1024; toff = xrealloc(toff, offcap * 8); }
        toff[i] = ntr;
        uint64_t key = rkey[i];
        int hasS = 0, hasE = 0;
        for (int j = 0; j < L; j++) { lab[j] = (int)(key >> (4 * (j + 1)) & 15); hasS |= lab[j] == 1; hasE |= lab[j] == 2; }
        int8_t p[2 * MAXL + 20];
        for (int u = 0; u < (int)sizeof p; u++) p[u] = (int8_t)u;
        cur_src = (uint32_t)i;
        dfs(0, p, 0, 0u, 0, hasS ? L + 1 : -1, hasE ? L + 2 : -1);
    }
    toff = xrealloc(toff, (nrow + 1) * 8);
    toff[nrow] = ntr;
}

/* exact print of a long double: M * 2^E */
static void pld(const char *name, long double v) {
    if (v == 0) { printf(" %s=0*2^0", name); return; }
    int e; long double m = frexpl(v, &e);
    uint64_t M = (uint64_t)ldexpl(m, 64);
    printf(" %s=%llu*2^%d", name, (unsigned long long)M, e - 64);
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IOLBF, 0);
    if (argc < 3) { fprintf(stderr, "usage: rb LMAX XHEX\n"); return 2; }
    int LMAX = atoi(argv[1]);
    double xd = strtod(argv[2], NULL);
    if (LMAX < 2 || LMAX > 13) die("LMAX in 2..13 (4-bit labels, memory)");
    /* the error model needs IEEE extended, 64-bit mantissa, round to nearest */
    volatile long double one = 1.0L, t1 = ldexpl(1.0L, -63), t2 = ldexpl(1.0L, -64);
    if (LDBL_MANT_DIG != 64 || one + t1 == one || one + t2 != one) die("long double is not 64-bit-mantissa round-to-nearest");
    printf("# referee_bridges.c LMAX=%d x=%a LDBL_MANT_DIG=%d\n", LMAX, xd, LDBL_MANT_DIG);
    long double x = xd;
    for (int l = 2; l <= LMAX; l++) {
        double t0 = now();
        build(l);
        printf("KINK %d %zu", l, nrow);
        for (int c = 1; c < l; c++) printf(" %zu", kink[c].n);
        printf("   # row transitions %zu completions %zu build %.1fs\n", ntr, ncp, now() - t0);
        for (int c = 1; c < l; c++) map_free(&kink[c]);
        map_free(&rows);
        /* max number of terms per target */
        uint32_t *indeg = calloc(nrow, 4); uint32_t M = 0;
        for (size_t t = 0; t < ntr; t++) if (++indeg[tdst[t]] > M) M = indeg[tdst[t]];
        free(indeg);
        /* one long-double pass */
        double t1s = now();
        long double w[MAXL + 2]; w[0] = 1; for (int k = 1; k <= l + 1; k++) w[k] = w[k - 1] * x;
        long double *f = calloc(nrow, sizeof(long double)), *g = calloc(nrow, sizeof(long double)), P = 0, c = 0, th = 0;
        f[0] = 1;
        int R, ok = 0;
        for (R = 0; R < 5000; R++) {
            memset(g, 0, nrow * sizeof(long double));
            for (size_t s = 0; s < nrow; s++) {
                long double v = f[s];
                if (v == 0) continue;
                for (uint64_t t = toff[s]; t < toff[s + 1]; t++) g[tdst[t]] += w[tk[t]] * v;
            }
            c = 0;
            for (size_t q = 0; q < ncp; q++) c += w[ck[q]] * f[csrc[q]];
            P += c;
            g[0] = 0;                                   /* lowest row occupied */
            if (R >= 1) {
                int bad = 0; th = 0;
                for (size_t s = 0; s < nrow; s++) if (g[s] > 0) { if (f[s] == 0) { bad = 1; break; } long double r = g[s] / f[s]; if (r > th) th = r; }
                if (!bad && th < 1 && c * th / (1 - th) < 1e-16L * P) { ok = 1; break; }
            }
            long double *tmp = f; f = g; g = tmp;
        }
        if (!ok) die("no tail certificate");
        /* in iteration R: f = f^_R, c = c^_{R+1}, g = f^_{R+1}; P = sum of R+1 rows' completions */
        printf("PASS %d rows=%d M=%u L=%d Nc=%zu", l, R + 1, M, l, ncp);
        pld("P", P); pld("c", c); pld("th", th);
        printf("   # P~%.17Lg theta~%.6Lf %.1fs\n", P, th, now() - t1s);
        free(f); free(g); free(toff);
    }
    free(tdst); free(tk); free(csrc); free(ck); free(rkey);
    printf("# done\n");
    return 0;
}
