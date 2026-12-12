/* bridges_tm.c -- Kesten lower bound for mu(Z^2) from irreducible bridges evaluated at a
 * point (spec S3', notes/lower-bound-opus.md §5).  Reference implementation: bridges_tm.py.
 *
 * Theorem 1 (notes §1): if F_L(x) = sum_{l<=L} A_l(x) >= 1 then mu >= 1/x.  B_l(x) (bridges of
 * span l) is computed at the point x by the cell-by-cell strip transfer matrix (notes §2, the
 * CellTM of the prototype: same cut encoding, same cell table, same BFS numbering); A_l follows
 * from the renewal recursion (R) B_l = A_l + sum_j B_{l-j} A_j.
 *
 * Layout.  States are uint64 keys (3 bits per slot, L+1 slots).  The state sets V_0..V_{L-1}
 * (one per kink position) are found once by BFS with an open-addressing hash; then every cell
 * stage is stored as a *pull* CSR (for each target: in-degree (uint8) and its sources, each
 * source index with the occupancy bit in bit 31; completions as a separate source list).  One row
 * is then L sparse mat-vecs, with no hashing at evaluation time.  Each target is summed by one
 * thread in a fixed order, so results do not depend on the thread count.
 *
 * Rigour.  All data are >= 0 and the only operations are + and * by x (or by 1), so a pass run
 * entirely under FE_DOWNWARD (FE_UPWARD) yields a lower (upper) bound of the exact value, in any
 * summation order.  Every OpenMP region sets its own rounding mode in every thread.  Scalar
 * bookkeeping in the main thread is done in round-to-nearest followed by one nextafter outward.
 * x_c is a double, so the weight x per occupied vertex is exact.
 *   - spans l < L: lower and upper passes in lockstep, Lemma 4 tail certificate
 *     (f_{R+1}^hi <= theta f_R^lo componentwise, theta < 1 => B_l <= P^hi + c^hi theta/(1-theta));
 *   - span L: lower pass only (B_L is needed only from below; any truncation is rigorous).
 * The final check is redone in exact rationals by bridges_post.py from the printed hex floats.
 *
 * Usage:
 *   bt --series LMAX NMAX         exact b_{n,l} (uint64) for l <= LMAX, n <= NMAX
 *   bt --bounds LMAX              certified bounds for L = 1..LMAX (the prototype protocol)
 *   bt --validate                 = --series 6 19 then --bounds 11
 *   bt --run L --pred P [--eps E] [--recheck T2] [--newton]
 *                                 production, one span matrix in memory at a time: one float pass
 *                                 with second-order dual numbers at x0 = 1/P, one Halley step
 *                                 (--newton: Newton step) -> x1; x_c = x1 (1+E) (E = 1e-9); the
 *                                 lower pass of span L; certified passes for l < L (rebuilt);
 *                                 --recheck rebuilds span L with another hash seed, sorted
 *                                 state numbering and T2 threads, and redoes the lower pass.
 *   (v2, 2026-10-15: staged state generation -- V_0 closure, then two adjacent stage sets live;
 *    hash load <= 0.75; spans built/freed one at a time in --run; Halley step.)
 *   bt --cert L X                 certified passes at the given x (decimal or hex float)
 *   options: --threads T  --seed S  --sortkeys  --rtol R (default 1e-14)
 * Build: gcc -O2 -fopenmp -frounding-math -o bt bridges_tm.c -lm
 * (Claude, 2026-10-15.)
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <time.h>
#include <sys/resource.h>
#ifdef _OPENMP
#include <omp.h>
#else
static int omp_get_thread_num(void) { return 0; }
static int omp_get_num_threads(void) { return 1; }
static int omp_get_max_threads(void) { return 1; }
static void omp_set_num_threads(int n) { (void)n; }
#endif

enum { EMPTY = 0, OPEN = 1, CLOSE = 2, SS = 3, EE = 4 };
#define MAXL 20
#define BLK 256
#define OCC 0x80000000u
#define IDX 0x7fffffffu

static uint64_t SEED = 0x9E3779B97F4A7C15ULL;
static int SORTKEYS = 0;
static double RTOL = 1e-14;

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static long maxrss_mb(void) { struct rusage r; getrusage(RUSAGE_SELF, &r); return r.ru_maxrss / 1024; }
static void die(const char *m) { printf("FATAL: %s\n", m); fflush(stdout); fprintf(stderr, "FATAL: %s\n", m); exit(1); }
static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) die("out of memory"); return p; }
static void *xcalloc(size_t n, size_t s) { void *p = calloc(n ? n : 1, s); if (!p) die("out of memory"); return p; }
static void *xrealloc(void *p, size_t n) { p = realloc(p, n); if (!p) die("out of memory"); return p; }

/* outward rounding of a round-to-nearest result (error < 1 ulp) */
static double up(double v) { return nextafter(v, INFINITY); }
static double dn(double v) { return nextafter(v, -INFINITY); }
static double dn0(double v) { return v <= 0 ? 0.0 : nextafter(v, 0.0); }   /* for quantities >= 0 */

/* ------------------------------------------------------------------ cut states and the cell */
static inline int GET(uint64_t k, int j) { return (int)((k >> (3 * j)) & 7u); }
static inline uint64_t SETS(uint64_t k, int j, int v) { return (k & ~((uint64_t)7 << (3 * j))) | ((uint64_t)v << (3 * j)); }

typedef struct { uint64_t key; int occ, complete; } Move;

static int partner(uint64_t t, int i, int ns) {
    int d = 0;
    if (GET(t, i) == OPEN) {
        for (int j = i; j < ns; j++) { int w = GET(t, j); if (w == OPEN) d++; else if (w == CLOSE) { if (--d == 0) return j; } }
    } else {
        for (int j = i; j >= 0; j--) { int w = GET(t, j); if (w == CLOSE) d++; else if (w == OPEN) { if (--d == 0) return j; } }
    }
    die("unmatched arc end");
    return -1;
}
static int has(uint64_t t, int lab, int ns) { for (int j = 0; j < ns; j++) if (GET(t, j) == lab) return 1; return 0; }
static int only(uint64_t t, int i1, int i2, int ns) {
    for (int j = 0; j < ns; j++) if (j != i1 && j != i2 && GET(t, j)) return 0;
    return 1;
}

/* Vertex in column c (0-based) of the current row; exact port of bridges_tm.py:cell(). */
static int cell(uint64_t t, int c, int L, Move *out) {
    int ns = L + 1, a = GET(t, c), b = GET(t, c + 1), last = (c == L - 1), n = 0;
    int hasS = has(t, SS, ns), hasE = has(t, EE, ns);
#define PUT(u_, r_, o_) do { out[n].key = SETS(SETS(t, c, u_), c + 1, r_); out[n].occ = (o_); out[n].complete = 0; n++; } while (0)
#define PUTX(u_, r_, p_, v_) do { out[n].key = SETS(SETS(SETS(t, c, u_), c + 1, r_), p_, v_); out[n].occ = 1; out[n].complete = 0; n++; } while (0)
#define DONE() do { out[n].key = 0; out[n].occ = 1; out[n].complete = 1; n++; } while (0)
    if (a == EMPTY && b == EMPTY) {
        PUT(EMPTY, EMPTY, 0);
        if (!last) PUT(OPEN, CLOSE, 1);
        if (c == 0 && !hasS) { PUT(SS, EMPTY, 1); PUT(EMPTY, SS, 1); }
        if (last && !hasE) PUT(EE, EMPTY, 1);
        return n;
    }
    if (a == EMPTY || b == EMPTY) {
        int v, i;
        if (a != EMPTY) { v = a; i = c; } else { v = b; i = c + 1; }
        PUT(v, EMPTY, 1);
        if (!last) PUT(EMPTY, v, 1);
        if (v == OPEN || v == CLOSE) {
            int p = partner(t, i, ns);
            if (c == 0 && !hasS) PUTX(EMPTY, EMPTY, p, SS);
            if (last && !hasE) PUTX(EMPTY, EMPTY, p, EE);
        } else if (v == SS && last && !hasE) {
            if (only(t, i, i, ns)) DONE();
        } else if (v == EE && c == 0 && !hasS) {
            if (only(t, i, i, ns)) DONE();
        }
        return n;
    }
    if (a == OPEN && b == CLOSE) return 0;                       /* would close a loop */
    if ((a == SS && b == EE) || (a == EE && b == SS)) {
        if (only(t, c, c + 1, ns)) DONE();
        return n;
    }
    if (a == SS || a == EE || b == SS || b == EE) {
        int fr, i;
        if (a == SS || a == EE) { fr = a; i = c + 1; } else { fr = b; i = c; }
        PUTX(EMPTY, EMPTY, partner(t, i, ns), fr);
        return n;
    }
    int pa = partner(t, c, ns), pb = partner(t, c + 1, ns);
    if (a == OPEN && b == OPEN) PUTX(EMPTY, EMPTY, pb, OPEN);
    else if (a == CLOSE && b == CLOSE) PUTX(EMPTY, EMPTY, pa, CLOSE);
    else PUT(EMPTY, EMPTY, 1);                                   /* ')' '(' */
    return n;
}

/* Lemma 3: '(' ')' well nested, S/E at depth 0, at most one each, S left of E */
static int valid_state(uint64_t t, int ns) {
    int d = 0, nS = 0, nE = 0;
    for (int j = 0; j < ns; j++) {
        int v = GET(t, j);
        if (v == OPEN) d++;
        else if (v == CLOSE) { if (--d < 0) return 0; }
        else if (v == SS) { if (d || nS || nE) return 0; nS++; }
        else if (v == EE) { if (d || nE) return 0; nE++; }
        else if (v != EMPTY) return 0;
    }
    return d == 0;
}

/* ------------------------------------------------------------------ hash set of keys */
typedef struct { uint64_t *keys; uint32_t n, kcap; uint32_t *tab; int bits; } Set;

static inline uint64_t hslot(uint64_t k, int bits) {
    k ^= SEED; k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL; k ^= k >> 33;
    return k >> (64 - bits);
}
static void set_init(Set *s) { s->n = 0; s->kcap = 1024; s->keys = xmalloc(1024 * 8); s->bits = 11; s->tab = xcalloc((size_t)1 << 11, 4); }
static void set_free(Set *s) { free(s->keys); free(s->tab); s->keys = NULL; s->tab = NULL; }
static void set_rehash(Set *s, int bits) {
    free(s->tab);
    s->bits = bits;
    uint64_t mask = ((uint64_t)1 << bits) - 1;
    s->tab = xcalloc((size_t)1 << bits, 4);
    for (uint32_t i = 0; i < s->n; i++) {
        uint64_t h = hslot(s->keys[i], bits);
        while (s->tab[h]) h = (h + 1) & mask;
        s->tab[h] = i + 1;
    }
}
static uint32_t set_find(const Set *s, uint64_t k) {
    uint64_t mask = ((uint64_t)1 << s->bits) - 1, h = hslot(k, s->bits);
    for (;;) {
        uint32_t v = s->tab[h];
        if (!v) return UINT32_MAX;
        if (s->keys[v - 1] == k) return v - 1;
        h = (h + 1) & mask;
    }
}
static void set_insert(Set *s, uint64_t k) {
    if (set_find(s, k) != UINT32_MAX) return;
    if (s->n == s->kcap) {
        if (s->kcap >= (1u << 30)) die("state set too large");
        s->kcap *= 2;
        s->keys = xrealloc(s->keys, (size_t)s->kcap * 8);
    }
    s->keys[s->n++] = k;
    if ((uint64_t)s->n * 4 > ((uint64_t)3 << s->bits)) set_rehash(s, s->bits + 1);   /* load <= 0.75 */
    else {
        uint64_t mask = ((uint64_t)1 << s->bits) - 1, h = hslot(k, s->bits);
        while (s->tab[h]) h = (h + 1) & mask;
        s->tab[h] = s->n;
    }
}
static int cmpu64(const void *a, const void *b) { uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b; return x < y ? -1 : x > y; }

/* ------------------------------------------------------------------ transfer matrix */
typedef struct {
    uint32_t nin, nout, nblk, ncomp;
    uint8_t *indeg; uint64_t *boff; uint32_t *edges; uint32_t *comp; uint64_t nnz;
} Stage;
typedef struct { int L; Stage *st; uint32_t size[MAXL]; uint32_t zero, maxsize; uint64_t nnz; double secs; long invalid; size_t bytes; } TM;

static uint64_t shift_key(uint64_t k, int L) { if (GET(k, L)) die("slot L occupied at end of row"); return k << 3; }

/* Pull CSR of cell stage c: sources = keys of Sc in index order, targets looked up in T. */
static void build_stage(TM *tm, int c, const Set *Sc, const Set *T) {
    int L = tm->L;
    Move mv[8];
    {
        Stage *s = &tm->st[c];
        s->nin = Sc->n; s->nout = T->n;
        s->indeg = xcalloc(s->nout, 1);
        uint64_t nnz = 0; uint32_t ncomp = 0;
        for (uint32_t i = 0; i < s->nin; i++) {
            int m = cell(Sc->keys[i], c, L, mv);
            for (int j = 0; j < m; j++) {
                if (mv[j].complete) { if (!mv[j].occ) die("completion without vertex"); ncomp++; continue; }
                uint32_t d = set_find(T, c == L - 1 ? shift_key(mv[j].key, L) : mv[j].key);
                if (d == UINT32_MAX) die("target state missing");
                if (s->indeg[d] == 255) die("in-degree > 255");
                s->indeg[d]++; nnz++;
            }
        }
        if (nnz >= ((uint64_t)1 << 32)) die("stage too large for 32-bit offsets");
        s->nblk = (s->nout + BLK - 1) / BLK;
        s->boff = xmalloc(((size_t)s->nblk + 1) * 8);
        uint32_t *cur = xmalloc((size_t)s->nout * 4 + 4);
        uint64_t acc = 0;
        for (uint32_t b = 0; b < s->nblk; b++) {
            s->boff[b] = acc;
            uint32_t d1 = (b + 1) * BLK < s->nout ? (b + 1) * BLK : s->nout;
            for (uint32_t d = b * BLK; d < d1; d++) { cur[d] = (uint32_t)acc; acc += s->indeg[d]; }
        }
        s->boff[s->nblk] = acc;
        s->edges = xmalloc(nnz * 4 + 4);
        s->comp = xmalloc((size_t)ncomp * 4 + 4);
        s->nnz = nnz; s->ncomp = ncomp;
        uint32_t nc = 0;
        for (uint32_t i = 0; i < s->nin; i++) {     /* sources in index order: fixed summation order */
            int m = cell(Sc->keys[i], c, L, mv);
            for (int j = 0; j < m; j++) {
                if (mv[j].complete) { s->comp[nc++] = i; continue; }
                uint32_t d = set_find(T, c == L - 1 ? shift_key(mv[j].key, L) : mv[j].key);
                s->edges[cur[d]++] = i | (mv[j].occ ? OCC : 0u);
            }
        }
        free(cur);
        tm->nnz += nnz + ncomp;
        tm->bytes += (size_t)s->nout + ((size_t)s->nblk + 1) * 8 + nnz * 4 + (size_t)ncomp * 4;
    }
}

static void set_shrink(Set *s) { if (s->n) { s->keys = xrealloc(s->keys, (size_t)s->n * 8); s->kcap = s->n; } }

/* Staged state generation (memory: V_0 + two adjacent stage sets + the CSR built so far).
   Phase A: closure of the row-boundary set V_0: every V_0 state is pushed through one full row
   exactly once (frontier rows), with temporary stage sets for the frontier only.
   Phase B: for c = 0..L-1, V_{c+1} = image of V_c (V_L = V_0, already closed), CSR of stage c,
   then V_c is freed.  The sets V_c are exactly those of the all-stages BFS of CellTM (the states
   reachable from the empty cut), so S, transitions and B_l are unchanged; only the numbering
   (hence the summation order) can differ. */
static TM *tm_build(int L) {
    double t0 = now();
    TM *tm = xcalloc(1, sizeof(TM));
    tm->L = L;
    Move mv[8];
    static Set SS[MAXL];
    Set *V0 = &SS[0];
    set_init(V0);
    set_insert(V0, 0);
    uint32_t done = 0;
    int iters = 0;
    while (done < V0->n) {                          /* Phase A */
        uint32_t lo = done, hi = V0->n;
        done = hi; iters++;
        Set cur, nxt;
        for (int c = 0; c < L; c++) {
            uint32_t nsrc = c == 0 ? hi - lo : cur.n;
            if (c < L - 1) set_init(&nxt);
            for (uint32_t i = 0; i < nsrc; i++) {
                uint64_t t = c == 0 ? V0->keys[lo + i] : cur.keys[i];
                int m = cell(t, c, L, mv);
                for (int j = 0; j < m; j++) {
                    if (mv[j].complete) continue;
                    if (c == L - 1) set_insert(V0, shift_key(mv[j].key, L));
                    else set_insert(&nxt, mv[j].key);
                }
            }
            if (c > 0) set_free(&cur);
            if (c < L - 1) cur = nxt;
        }
    }
    set_shrink(V0);
    if (SORTKEYS) { qsort(V0->keys, V0->n, 8, cmpu64); set_rehash(V0, V0->bits); }
    tm->zero = set_find(V0, 0);
    tm->st = xcalloc(L, sizeof(Stage));
    tm->nnz = 0; tm->bytes = 0; tm->invalid = 0; tm->maxsize = 0;
    for (int c = 0; c < L; c++) {                   /* Phase B */
        Set *src = &SS[c], *tgt = V0;
        if (c < L - 1) {
            tgt = &SS[c + 1];
            set_init(tgt);
            for (uint32_t i = 0; i < src->n; i++) {
                int m = cell(src->keys[i], c, L, mv);
                for (int j = 0; j < m; j++) if (!mv[j].complete) set_insert(tgt, mv[j].key);
            }
            set_shrink(tgt);
            if (SORTKEYS) { qsort(tgt->keys, tgt->n, 8, cmpu64); set_rehash(tgt, tgt->bits); }
        }
        if (L <= 12) for (uint32_t i = 0; i < src->n; i++) tm->invalid += !valid_state(src->keys[i], L + 1);
        tm->size[c] = src->n;
        if (src->n > tm->maxsize) tm->maxsize = src->n;
        build_stage(tm, c, src, tgt);
        if (c >= 1) set_free(src);
    }
    set_free(V0);
    tm->secs = now() - t0;
    printf("# build L=%d: closure in %d frontier rows, %.1fs, rss=%ldMB\n", L, iters, tm->secs, maxrss_mb());
    return tm;
}

static void tm_free(TM *tm) {
    for (int c = 0; c < tm->L; c++) {
        Stage *s = &tm->st[c];
        free(s->indeg); free(s->boff); free(s->edges); free(s->comp);
    }
    free(tm->st); free(tm);
}

static void print_struct(const TM *tm) {
    printf("STRUCT %d S=%u mid=%u nnz=%llu invalid=%ld build=%.1fs mem=%.0fMB rss=%ldMB\n", tm->L, tm->size[0],
           tm->maxsize, (unsigned long long)tm->nnz, tm->invalid, tm->secs, tm->bytes / 1e6, maxrss_mb());
    fflush(stdout);
}

/* ------------------------------------------------------------------ kernels */
static double PART[2][1024];

#define SETROUND(m) do { fesetround(m); __asm__ volatile("" ::: "memory"); } while (0)
volatile double ST_A = 1.0, ST_B = 3.0;
static double __attribute__((noinline)) st_div(void) { return ST_A / ST_B; }
static void k_pass(const Stage *s, const double *fin, double *fout, double x, int rmode, double *csum);

/* fout[d] = sum_{edges} w * fin[src] (w = 1 or x), csum = x * sum_{completions} fin[src],
   everything in rounding mode rmode (all values >= 0, so the result is a directed bound). */
static void k_pass(const Stage *s, const double *fin, double *fout, double x, int rmode, double *csum) {
#pragma omp parallel
    {
        SETROUND(rmode);
        const double w[2] = {1.0, x};
#pragma omp for schedule(dynamic, 16)
        for (int64_t b = 0; b < (int64_t)s->nblk; b++) {
            uint64_t e = s->boff[b];
            uint32_t d0 = (uint32_t)b * BLK, d1 = d0 + BLK < s->nout ? d0 + BLK : s->nout;
            for (uint32_t d = d0; d < d1; d++) {
                double acc = 0.0;
                for (int k = s->indeg[d]; k > 0; k--) { uint32_t u = s->edges[e++]; acc += w[u >> 31] * fin[u & IDX]; }
                fout[d] = acc;
            }
        }
        double cs = 0.0;
#pragma omp for schedule(static)
        for (int64_t j = 0; j < (int64_t)s->ncomp; j++) cs += fin[s->comp[j]];
        PART[0][omp_get_thread_num()] = cs;
#pragma omp barrier
#pragma omp single
        {
            double t = 0.0;
            for (int i = 0; i < omp_get_num_threads(); i++) t += PART[0][i];
            *csum = x * t;
        }
        SETROUND(FE_TONEAREST);
    }
}

/* second-order dual numbers (f, f', f'') in round-to-nearest; occ in {0,1}:
   (x^o f)' = x^o f' + o f,   (x^o f)'' = x^o f'' + 2 o f'  (used for one Halley step) */
static double PART3[3][1024];
static void k_dual(const Stage *s, const double *f, const double *df, const double *ddf, double *g, double *dg, double *ddg,
                   double x, double *cs, double *dcs, double *ddcs) {
#pragma omp parallel
    {
        SETROUND(FE_TONEAREST);
        const double w[2] = {1.0, x};
#pragma omp for schedule(dynamic, 16)
        for (int64_t b = 0; b < (int64_t)s->nblk; b++) {
            uint64_t e = s->boff[b];
            uint32_t d0 = (uint32_t)b * BLK, d1 = d0 + BLK < s->nout ? d0 + BLK : s->nout;
            for (uint32_t d = d0; d < d1; d++) {
                double a = 0.0, da = 0.0, dda = 0.0;
                for (int k = s->indeg[d]; k > 0; k--) {
                    uint32_t u = s->edges[e++], o = u >> 31, i = u & IDX;
                    double v = f[i], dv = df[i];
                    a += w[o] * v;
                    da += w[o] * dv + (double)o * v;
                    dda += w[o] * ddf[i] + (double)(2 * o) * dv;
                }
                g[d] = a; dg[d] = da; ddg[d] = dda;
            }
        }
        double c1 = 0.0, c2 = 0.0, c3 = 0.0;
#pragma omp for schedule(static)
        for (int64_t j = 0; j < (int64_t)s->ncomp; j++) { c1 += f[s->comp[j]]; c2 += df[s->comp[j]]; c3 += ddf[s->comp[j]]; }
        int tid = omp_get_thread_num();
        PART3[0][tid] = c1; PART3[1][tid] = c2; PART3[2][tid] = c3;
#pragma omp barrier
#pragma omp single
        {
            double t1 = 0.0, t2 = 0.0, t3 = 0.0;
            for (int i = 0; i < omp_get_num_threads(); i++) { t1 += PART3[0][i]; t2 += PART3[1][i]; t3 += PART3[2][i]; }
            *cs = x * t1; *dcs = x * t2 + t1; *ddcs = x * t3 + 2 * t2;
        }
    }
}

/* max_i fn[i]/fp[i] over fn[i] > 0, in mode rmode; *bad = 1 if some fn[i] > 0 has fp[i] = 0 */
static double k_theta(const double *fn, const double *fp, uint32_t n, int rmode, int *bad) {
    double th = 0.0; int b = 0;
#pragma omp parallel
    {
        SETROUND(rmode);
        double t = 0.0; int bb = 0;
#pragma omp for schedule(static)
        for (int64_t i = 0; i < (int64_t)n; i++) {
            double v = fn[i];
            if (v > 0) { double p = fp[i]; if (p > 0) { double r = v / p; if (r > t) t = r; } else bb = 1; }
        }
#pragma omp critical
        { if (t > th) th = t; if (bb) b = 1; }
        SETROUND(FE_TONEAREST);
    }
    *bad = b;
    return th;
}

/* Directed rounding must be effective in every OpenMP thread and in the real kernel:
   (1) a scalar division in every thread; (2) k_pass on a span-6 stage with irrational-ish inputs
   in the three modes: dn <= near <= up everywhere, with strict inequality somewhere. */
static TM *tm_build(int L);
static void tm_free(TM *tm);
static void rounding_selftest(void) {
    int bad = 0;
#pragma omp parallel
    {
        SETROUND(FE_DOWNWARD); double lo = st_div();
        SETROUND(FE_UPWARD); double hi = st_div();
        SETROUND(FE_TONEAREST);
        if (!(lo < hi)) {
#pragma omp atomic write
            bad = 1;
        }
    }
    TM *tm = tm_build(6);
    long strict = 0, viol = 0;
    for (int c = 0; c < tm->L; c++) {
        const Stage *s = &tm->st[c];
        double *fin = xmalloc((size_t)s->nin * 8), *o1 = xmalloc((size_t)s->nout * 8), *o2 = xmalloc((size_t)s->nout * 8),
               *o3 = xmalloc((size_t)s->nout * 8), c1, c2, c3;
        for (uint32_t i = 0; i < s->nin; i++) fin[i] = 1.0 / (3.0 + i) + 1e-3 * sqrt((double)i + 2);
        k_pass(s, fin, o1, 0.3819, FE_DOWNWARD, &c1);
        k_pass(s, fin, o2, 0.3819, FE_TONEAREST, &c2);
        k_pass(s, fin, o3, 0.3819, FE_UPWARD, &c3);
        for (uint32_t d = 0; d < s->nout; d++) { viol += !(o1[d] <= o2[d] && o2[d] <= o3[d]); strict += o1[d] < o3[d]; }
        viol += !(c1 <= c2 && c2 <= c3);
        free(fin); free(o1); free(o2); free(o3);
    }
    tm_free(tm);
    printf("# rounding self-test (%d threads): scalar %s; kernel: %ld strict dn<up, %ld order violations\n",
           omp_get_max_threads(), bad ? "FAILED" : "ok", strict, viol);
    if (bad || viol || strict == 0) die("directed rounding not effective");
}

/* ------------------------------------------------------------------ row iterations */
typedef struct { double Plo, Phi, chi, theta, tail, minlo, secs; int rows; long zerolo; } Res;
#define SWAP(p, q) do { double *t_ = p; p = q; q = t_; } while (0)

/* certified interval pass with the Lemma 4 tail */
static Res eval_cert(const TM *tm, double x, double rtol) {
    double t0 = now();
    Res r; memset(&r, 0, sizeof r);
    uint32_t n0 = tm->size[0], M = tm->maxsize, z = tm->zero;
    double *a = xcalloc(M, 8), *b = xcalloc(M, 8), *c = xcalloc(M, 8), *d = xcalloc(M, 8), *prev = xmalloc((size_t)n0 * 8);
    a[z] = 1.0; c[z] = 1.0;
    double Plo = 0.0, Phi = 0.0;
    for (int R = 0; R < 100000; R++) {
        memcpy(prev, a, (size_t)n0 * 8);
        double clo = 0.0, chi = 0.0;
        for (int s = 0; s < tm->L; s++) {
            double cl, ch;
            k_pass(&tm->st[s], a, b, x, FE_DOWNWARD, &cl);
            k_pass(&tm->st[s], c, d, x, FE_UPWARD, &ch);
            clo = dn0(clo + cl); chi = up(chi + ch);
            SWAP(a, b); SWAP(c, d);
        }
        a[z] = 0.0; c[z] = 0.0;                      /* the lowest row is occupied */
        Plo = dn0(Plo + clo); Phi = up(Phi + chi);
        if (R >= 1) {
            int bad;
            double th = k_theta(c, prev, n0, FE_UPWARD, &bad);
            if (!bad && th < 1) {
                double tail = up(up(chi * th) / dn0(1.0 - th));
                if (tail < rtol * Plo) {
                    r.Plo = Plo; r.Phi = Phi; r.chi = chi; r.theta = th; r.tail = tail; r.rows = R + 1;
                    break;
                }
            }
        }
        if (R == 99999) die("no certificate within 100000 rows");
    }
    r.minlo = INFINITY; r.zerolo = 0;
    for (uint32_t i = 0; i < n0; i++) {
        if (a[i] > 0 && a[i] < r.minlo) r.minlo = a[i];
        if (c[i] > 0 && a[i] == 0) r.zerolo++;
    }
    free(a); free(b); free(c); free(d); free(prev);
    r.secs = now() - t0;
    return r;
}

/* lower pass only (top span); stop when the float-estimated tail < rtol * P (not needed for rigour) */
static Res eval_lo(const TM *tm, double x, double rtol) {
    double t0 = now();
    Res r; memset(&r, 0, sizeof r);
    uint32_t n0 = tm->size[0], M = tm->maxsize, z = tm->zero;
    double *a = xcalloc(M, 8), *b = xcalloc(M, 8), *prev = xmalloc((size_t)n0 * 8);
    a[z] = 1.0;
    double Plo = 0.0;
    int R;
    for (R = 0; R < 100000; R++) {
        memcpy(prev, a, (size_t)n0 * 8);
        double clo = 0.0;
        for (int s = 0; s < tm->L; s++) {
            double cl;
            k_pass(&tm->st[s], a, b, x, FE_DOWNWARD, &cl);
            clo = dn0(clo + cl);
            SWAP(a, b);
        }
        a[z] = 0.0;
        Plo = dn0(Plo + clo);
        if (R > 2) {
            int bad;
            double th = k_theta(a, prev, n0, FE_TONEAREST, &bad);
            r.theta = th;
            if (th < 1 && clo * th / (1 - th) < rtol * Plo) break;
        }
    }
    r.Plo = Plo; r.rows = R + 1;
    r.minlo = INFINITY;
    for (uint32_t i = 0; i < n0; i++) if (a[i] > 0 && a[i] < r.minlo) r.minlo = a[i];
    free(a); free(b); free(prev);
    r.secs = now() - t0;
    return r;
}

/* float value and first two derivatives of B_l at x (round to nearest), for Newton / Halley */
typedef struct { double B, dB, d2B; int rows; double secs; } Tri;
static Tri eval_dual(const TM *tm, double x, double rtol) {
    double t0 = now();
    uint32_t n0 = tm->size[0], M = tm->maxsize, z = tm->zero;
    double *f = xcalloc(M, 8), *g = xcalloc(M, 8), *df = xcalloc(M, 8), *dg = xcalloc(M, 8), *ddf = xcalloc(M, 8),
           *ddg = xcalloc(M, 8), *prev = xmalloc((size_t)n0 * 8);
    f[z] = 1.0;
    double P = 0.0, dP = 0.0, ddP = 0.0;
    int R;
    for (R = 0; R < 5000; R++) {
        memcpy(prev, f, (size_t)n0 * 8);
        double c = 0.0, dc = 0.0, ddc = 0.0;
        for (int s = 0; s < tm->L; s++) {
            double c1, c2, c3;
            k_dual(&tm->st[s], f, df, ddf, g, dg, ddg, x, &c1, &c2, &c3);
            c += c1; dc += c2; ddc += c3;
            SWAP(f, g); SWAP(df, dg); SWAP(ddf, ddg);
        }
        f[z] = 0.0; df[z] = 0.0; ddf[z] = 0.0;
        P += c; dP += dc; ddP += ddc;
        if (R > 2) {
            int bad;
            double th = k_theta(f, prev, n0, FE_TONEAREST, &bad);
            if (th < 1 && c * th / (1 - th) < rtol * P * 1e-2) break;
        }
    }
    Tri t;
    if (R >= 5000) { P = dP = ddP = INFINITY; }
    t.B = P; t.dB = dP; t.d2B = ddP; t.rows = R + 1; t.secs = now() - t0;
    free(f); free(g); free(df); free(dg); free(ddf); free(ddg); free(prev);
    return t;
}

/* ------------------------------------------------------------------ Kesten sum */
static int VERB_FLOAT = 0;

/* F = sum_{l<=L} A_l and its first two derivatives from B_l (l >= 2 in T[], B_1 in closed form) */
static void kesten_from(Tri *T, int L, double x, double *F, double *dF, double *d2F) {
    double B[MAXL + 1], dB[MAXL + 1], ddB[MAXL + 1], A[MAXL + 1], dA[MAXL + 1], ddA[MAXL + 1];
    B[1] = x * (1 + x) / (1 - x);
    dB[1] = (1 + 2 * x - x * x) / ((1 - x) * (1 - x));
    ddB[1] = 4 / ((1 - x) * (1 - x) * (1 - x));
    for (int l = 2; l <= L; l++) { B[l] = T[l].B; dB[l] = T[l].dB; ddB[l] = T[l].d2B; }
    double s = 0.0, ds = 0.0, dds = 0.0;
    for (int l = 1; l <= L; l++) {
        A[l] = B[l]; dA[l] = dB[l]; ddA[l] = ddB[l];
        for (int k = 1; k < l; k++) {
            A[l] -= A[l - k] * B[k];
            dA[l] -= dA[l - k] * B[k] + A[l - k] * dB[k];
            ddA[l] -= ddA[l - k] * B[k] + 2 * dA[l - k] * dB[k] + A[l - k] * ddB[k];
        }
        s += A[l]; ds += dA[l]; dds += ddA[l];
    }
    *F = s; *dF = ds; *d2F = dds;
}

static void kesten_float(TM **tms, int L, double x, double *F, double *dF) {
    Tri T[MAXL + 1];
    double d2F;
    for (int l = 2; l <= L; l++) {
        T[l] = eval_dual(tms[l], x, RTOL);
        if (VERB_FLOAT) { printf("  float l=%d B=%.15g dB=%.15g rows=%d %.1fs\n", l, T[l].B, T[l].dB, T[l].rows, T[l].secs); fflush(stdout); }
    }
    kesten_from(T, L, x, F, dF, &d2F);
}

static double kesten_root(TM **tms, int L, double x0, int maxit) {
    double x = x0;
    for (int it = 0; it < maxit; it++) {
        double F, dF;
        kesten_float(tms, L, x, &F, &dF);
        if (!isfinite(F)) { x *= 0.999; continue; }
        double step = (F - 1) / dF;
        x -= step;
        if (fabs(step) < 1e-15 * x) break;
    }
    return x;
}

/* certified pass for one span l of the problem with top span L; prints the CERT / LOW line */
static void cert_one(const TM *tm, int l, int L, double x, int full, double *Blo, double *Bhi) {
    if (full) {
        Res r = eval_cert(tm, x, RTOL);
        Blo[l] = r.Plo; Bhi[l] = up(r.Phi + r.tail);
        printf("CERT %d %d %a %a %a %a %d   # lo=%.15e relwidth=%.2e theta=%.6f minlo=%.2e zerolo=%ld %.1fs rss=%ldMB\n",
               L, l, r.Plo, r.Phi, r.chi, r.theta, r.rows, r.Plo, (Bhi[l] - Blo[l]) / Blo[l], r.theta, r.minlo,
               r.zerolo, r.secs, maxrss_mb());
    } else {
        Res r = eval_lo(tm, x, RTOL);
        Blo[l] = r.Plo; Bhi[l] = INFINITY;
        printf("LOW %d %d %a %d   # lo=%.15e theta_est=%.6f minlo=%.2e %.1fs rss=%ldMB\n", L, l, r.Plo, r.rows, r.Plo,
               r.theta, r.minlo, r.secs, maxrss_mb());
    }
    fflush(stdout);
}

/* directed-rounding interval recursion (R); returns a lower bound for sum_l A_l(x) (redone exactly
   by bridges_post.py).  topfull: Bhi[L] is finite. */
static double csum_report(int L, double x, double *Blo, double *Bhi, int topfull) {
    double Alo[MAXL + 1], Ahi[MAXL + 1];
    Blo[1] = dn0(dn0(x * dn0(1 + x)) / up(1 - x));
    Bhi[1] = up(up(x * up(1 + x)) / dn0(1 - x));
    double sum = 0.0;
    for (int l = 1; l <= L; l++) {
        double S = 0.0;
        for (int k = 1; k < l; k++) S = up(S + up(Ahi[l - k] * Bhi[k]));
        Alo[l] = dn(Blo[l] - S);
        if (l < L || topfull) {
            S = 0.0;
            for (int k = 1; k < l; k++) S = dn0(S + dn0((Alo[l - k] > 0 ? Alo[l - k] : 0.0) * Blo[k]));
            Ahi[l] = up(Bhi[l] - S);
        }
        sum = dn(sum + Alo[l]);
    }
    printf("CSUM %d sumAlo=%.17g ok=%d A_L>=%.6e 1/x=%.12f\n", L, sum, sum >= 1.0, Alo[L], 1.0 / x);
    fflush(stdout);
    return sum;
}

/* all spans kept in memory (small L: --bounds, --cert) */
static double certify_all(TM **tms, int L, double x, int topfull) {
    double Blo[MAXL + 1], Bhi[MAXL + 1];
    printf("XC %d %a %.17g\n", L, x, x);
    fflush(stdout);
    for (int l = 2; l <= L; l++) cert_one(tms[l], l, L, x, l < L || topfull, Blo, Bhi);
    return csum_report(L, x, Blo, Bhi, topfull);
}

/* ------------------------------------------------------------------ modes */
static void run_series(int lmax, int N) {
    printf("SERIES 1");
    for (int n = 1; n <= N; n++) printf(" %d", n == 1 ? 1 : 2);
    printf("\n");
    for (int l = 2; l <= lmax; l++) {
        TM *tm = tm_build(l);
        print_struct(tm);
        size_t W = N + 1;
        uint64_t *f = xcalloc((size_t)tm->maxsize * W, 8), *g = xcalloc((size_t)tm->maxsize * W, 8);
        uint64_t *b = xcalloc(W + 1, 8);
        f[(size_t)tm->zero * W] = 1;
        for (int R = 0; R <= N + 1; R++) {
            for (int c = 0; c < l; c++) {
                const Stage *s = &tm->st[c];
                memset(g, 0, (size_t)s->nout * W * 8);
                uint64_t e = 0;
                for (uint32_t d = 0; d < s->nout; d++)
                    for (int k = s->indeg[d]; k > 0; k--) {
                        uint32_t u = s->edges[e++], o = u >> 31, i = u & IDX;
                        for (size_t n = 0; n + o <= (size_t)N; n++) g[d * W + n + o] += f[i * W + n];
                    }
                for (uint32_t j = 0; j < s->ncomp; j++)
                    for (size_t n = 0; n < (size_t)N; n++) b[n + 1] += f[(size_t)s->comp[j] * W + n];
                uint64_t *t = f; f = g; g = t;
            }
            memset(&f[(size_t)tm->zero * W], 0, W * 8);
        }
        printf("SERIES %d", l);
        for (int n = 1; n <= N; n++) printf(" %llu", (unsigned long long)b[n]);
        printf("\n");
        fflush(stdout);
        free(f); free(g); free(b);
        tm_free(tm);
    }
}

static void run_bounds(int Lmax) {
    TM *tms[MAXL + 1] = {0};
    double x = sqrt(2.0) - 1 + 1e-3;
    for (int L = 1; L <= Lmax; L++) {
        double t0 = now();
        if (L >= 2) { tms[L] = tm_build(L); print_struct(tms[L]); }
        double xr = kesten_root(tms, L, x, 60), xc = xr, s = 0;
        if (L <= 10) {                       /* prototype protocol: x_c = root (1+4e-13)^k */
            for (int it = 0; it < 40; it++) { xc = xc * (1 + 4e-13); s = certify_all(tms, L, xc, 1); if (s >= 1) break; }
        } else {                             /* prototype protocol for L = 11: root (1+1e-9) */
            xc = xr * (1 + 1e-9);
            s = certify_all(tms, L, xc, 1);
        }
        printf("BOUND %d mu>=%.9f (C-side, floor9 approx) xroot=%a ok=%d %.1fs rss=%ldMB\n", L,
               floor(1e9 / xc) / 1e9, xr, s >= 1, now() - t0, maxrss_mb());
        fflush(stdout);
        x = xr;
    }
}

/* Production (memory-lean): one span matrix in memory at a time.
   Sweep 1: B_l, B_l', B_l'' at x0 = 1/pred for l < L (build, evaluate, free), then span L.
   One Halley step (cubic convergence) gives x1; x_c = x1 (1 + eps).  The lower pass of span L runs
   while its matrix is still in memory; then it is freed.  Sweep 2: certified passes for l < L
   (build, evaluate, free).  Nothing here is needed for rigour except the certified passes. */
static void run_prod(int L, double pred, double eps, int recheck_threads, int halley) {
    double t0 = now(), t1;
    double Blo[MAXL + 1], Bhi[MAXL + 1];
    Tri T[MAXL + 1];
    double x0 = 1.0 / pred, F, dF, d2F;
    printf("NEWTON x0=%a (1/x0=%.9f) %s step\n", x0, 1 / x0, halley ? "Halley" : "Newton");
    fflush(stdout);
    for (int l = 2; l <= L; l++) {
        TM *tm = tm_build(l);
        print_struct(tm);
        T[l] = eval_dual(tm, x0, RTOL);
        printf("  float l=%d B=%.15g dB=%.15g d2B=%.15g rows=%d %.1fs rss=%ldMB\n", l, T[l].B, T[l].dB, T[l].d2B, T[l].rows,
               T[l].secs, maxrss_mb());
        fflush(stdout);
        if (l < L) { tm_free(tm); continue; }
        kesten_from(T, L, x0, &F, &dF, &d2F);
        double G = F - 1, xN = x0 - G / dF, xH = x0 - 2 * G * dF / (2 * dF * dF - G * d2F);
        printf("NEWTON F(x0)-1=%.6e F'=%.6e F''=%.6e -> Newton x=%a (1/x=%.12f), Halley x=%a (1/x=%.12f) %.1fs\n", G, dF,
               d2F, xN, 1 / xN, xH, 1 / xH, now() - t0);
        double x1 = halley ? xH : xN, xc = x1 * (1 + eps);
        printf("XC %d %a %.17g\n", L, xc, xc);
        fflush(stdout);
        t1 = now();
        cert_one(tm, L, L, xc, 0, Blo, Bhi);
        tm_free(tm);
        for (int k = 2; k < L; k++) {
            TM *tk = tm_build(k);
            cert_one(tk, k, L, xc, 1, Blo, Bhi);
            tm_free(tk);
        }
        double s = csum_report(L, xc, Blo, Bhi, 0);
        printf("CERTIFIED L=%d sumAlo(C-side)=%.15f ok=%d mu>=%.9f (approx; exact in bridges_post.py) %.1fs total %.1fs rss=%ldMB\n",
               L, s, s >= 1, floor(1e9 / xc) / 1e9, now() - t1, now() - t0, maxrss_mb());
        fflush(stdout);
        if (recheck_threads > 0) {
            /* independent re-check of the span-L lower pass (validation item 5): new hash seed, the
               other state numbering (BFS order <-> sorted keys, hence another summation order),
               another thread count.  bridges_post.py compares RECHECK with the LOW line. */
            uint64_t oldseed = SEED;
            SEED = 0xD1B54A32D192ED03ULL;
            SORTKEYS = !SORTKEYS;
            omp_set_num_threads(recheck_threads);
            t1 = now();
            TM *tr = tm_build(L);
            print_struct(tr);
            Res r = eval_lo(tr, xc, RTOL);
            printf("RECHECK %d %a %d   # seed %llx->%llx sortkeys=%d threads=%d lo=%.15e rows=%d %.1fs\n", L, r.Plo, r.rows,
                   (unsigned long long)oldseed, (unsigned long long)SEED, SORTKEYS, recheck_threads, r.Plo, r.rows,
                   now() - t1);
            fflush(stdout);
            tm_free(tr);
        }
    }
    printf("DONE total %.1fs rss=%ldMB\n", now() - t0, maxrss_mb());
}

static void run_cert(int L, double x) {
    TM *tms[MAXL + 1] = {0};
    for (int l = 2; l <= L; l++) { tms[l] = tm_build(l); print_struct(tms[l]); }
    certify_all(tms, L, x, 1);
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IOLBF, 0);
    int mode = 0, A1 = 0, A2 = 0, recheck = 0, halley = 1;
    double pred = 0, eps = 1e-9, xarg = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--series") && i + 2 < argc) { mode = 1; A1 = atoi(argv[++i]); A2 = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "--bounds") && i + 1 < argc) { mode = 2; A1 = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "--validate")) mode = 3;
        else if (!strcmp(argv[i], "--run") && i + 1 < argc) { mode = 4; A1 = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "--cert") && i + 2 < argc) { mode = 5; A1 = atoi(argv[++i]); xarg = strtod(argv[++i], NULL); }
        else if (!strcmp(argv[i], "--pred") && i + 1 < argc) pred = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eps") && i + 1 < argc) eps = atof(argv[++i]);
        else if (!strcmp(argv[i], "--rtol") && i + 1 < argc) RTOL = atof(argv[++i]);
        else if (!strcmp(argv[i], "--recheck") && i + 1 < argc) recheck = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) omp_set_num_threads(atoi(argv[++i]));
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) SEED = strtoull(argv[++i], NULL, 0);
        else if (!strcmp(argv[i], "--sortkeys")) SORTKEYS = 1;
        else if (!strcmp(argv[i], "--newton")) halley = 0;
        else { fprintf(stderr, "bad argument %s (see header of bridges_tm.c)\n", argv[i]); return 2; }
    }
    if (A1 > MAXL || (mode && A1 < 1)) die("span out of range (1..20)");
    printf("# bridges_tm.c threads=%d seed=%llx sortkeys=%d rtol=%g\n", omp_get_max_threads(), (unsigned long long)SEED,
           SORTKEYS, RTOL);
    rounding_selftest();
    double t0 = now();
    switch (mode) {
    case 1: run_series(A1, A2); break;
    case 2: run_bounds(A1); break;
    case 3: run_series(6, 19); run_bounds(11); break;
    case 4: if (pred <= 0) die("--run needs --pred"); run_prod(A1, pred, eps, recheck, halley); break;
    case 5: run_cert(A1, xarg); break;
    default: fprintf(stderr, "no mode given (see header of bridges_tm.c)\n"); return 2;
    }
    printf("# finished in %.1fs, peak rss %ld MB\n", now() - t0, maxrss_mb());
    return 0;
}
