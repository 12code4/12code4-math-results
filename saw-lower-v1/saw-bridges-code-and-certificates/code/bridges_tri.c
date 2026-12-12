/* bridges_tri.c -- Kesten lower bound for mu(triangular lattice) from irreducible bridges evaluated
 * at a point (notes/tri-lower-opus.md).  Reference implementation: bridges_tri.py (CellTM: same cut
 * encoding, same cell table, same move order, hence the same BFS numbering).  Derived from
 * bridges_tm.c v2 (Z^2; staged state generation, one span matrix in memory at a time, Halley step).
 *
 * Lattice: Z^2 plus the diagonal (1,1); bridges w.r.t. the first coordinate.  Two stubs (first step
 * (1,0) or (1,1)), so B_l = 2 * (strip generating function), B_1 = 2x(1+x)/(1-x).
 * Cut: the L+1 frontier vertices U_0..U_c = (0..c, y+1), D_c..D_{L-1} = (c..L-1, y); labels
 * 0 ( ) S E X (X = the vertex already has two path edges).  Vertex (c,y) is slot c+1; its later
 * edges go up (slot c), diagonal (slot c+1, new) and right (slot c+2); an edge reaching a strand
 * joins it at once and the slot becomes X.  Ordinary transitions carry x^0 or x^1; a completion
 * carries 2 x^k with k = 1 + (number of X still on the cut), stored per completion (compk).
 *
 * Rigour (unchanged from bridges_tm.c): all data >= 0, only + and * by x (or by 1, or by 2), so a
 * pass run entirely under FE_DOWNWARD (FE_UPWARD) is a lower (upper) bound; x^k is formed by
 * repeated multiplication in the same rounding mode (monotone).  Spans l < L: lower and upper passes
 * with the Lemma 4 tail certificate; span L: lower pass only.  Exact check in bridges_tri_post.py.
 *
 * Usage:
 *   btri --brute LMAX NMAX         independent DFS: b_{n,l} and a_{n,l} (irreducible by definition)
 *   btri --series LMAX NMAX        exact b_{n,l} (uint64) from the transfer matrix
 *   btri --bounds LMAX             certified bounds for L = 1..LMAX (prototype protocol)
 *   btri --validate                = --brute 6 15, --series 6 15, --bounds 10
 *   btri --run L --pred P [--eps E] [--recheck T2] [--newton]   production (as in bridges_tm.c)
 *   btri --cert L X                certified passes at the given x
 *   options: --threads T  --seed S  --sortkeys  --rtol R (default 1e-14)
 * Build: gcc -O2 -fopenmp -frounding-math -o btri bridges_tri.c -lm
 * (Opus, 2026-10-15.)
 *
 * BEAM additions (2026-11-26, Claude; port of bridges_beam.c, refereed in SAW Entry 30; the section
 * "BEAM" below; every exact pass above it is unchanged):
 *   btri --brun L --pred P --keep K [--eps E] [--brtol R]
 *       production with a beam-truncated top span: beam dual pass of span L at x0 = 1/P; exact dual
 *       passes l < L; Halley -> x1; x_c = x1 (1+E); beam FE_DOWNWARD pass of span L at x_c (LOW line
 *       "# BEAM K=..."); certified two-sided passes l < L at x_c.  K = 0: no pruning.
 *   btri --bcert L X --keep K1,K2,... [--brows N]   exact two-sided spans l <= L at X, then BEAMLOW lines
 *   btri --bpass L X --keep K1,K2,... [--brows N]   beam passes of span L at X only (BEAMPASS lines)
 *   btri --low L X                 the exact lower pass of span L at X (LOW line of --run)
 *   Lemma B (notes/entry-draft-beam.md): deleting states and stopping early only lowers B_L, which
 *   enters the certificate only from below; bridges_tri_post.py accepts exactly one lower-only span,
 *   the top one.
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

enum { EMPTY = 0, OPEN = 1, CLOSE = 2, SS = 3, EE = 4, XX = 5 };
#define KM 32            /* completion exponents k < KM */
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

typedef struct { uint64_t key; int occ, complete; } Move;   /* occ = exponent of x (0/1; completions: k) */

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
static int isstrand(int v) { return v >= OPEN && v <= EE; }
/* no strand outside slots i1, i2 (EMPTY and X allowed) */
static int nostrand(uint64_t t, int i1, int i2, int ns) {
    for (int j = 0; j < ns; j++) if (j != i1 && j != i2 && isstrand(GET(t, j))) return 0;
    return 1;
}
static int countX(uint64_t t, int ns) { int n = 0; for (int j = 0; j < ns; j++) n += GET(t, j) == XX; return n; }

/* Join the strand ends in slots p < q of t (adjacent in strand order).  Returns 0 (loop / not
   allowed), 2 (S met E with nothing else open: walk complete) or 1 with *r = t, slots p, q cleared
   and the partner relabelled.  Port of bridges_tri.py:_join. */
static int join2(uint64_t t, int p, int q, int ns, uint64_t *r) {
    int u = GET(t, p), w = GET(t, q);
    if (!isstrand(u) || !isstrand(w)) die("join of a non-strand");
    for (int j = p + 1; j < q; j++) if (isstrand(GET(t, j))) die("join of non-adjacent ends");
    if (u == OPEN && w == CLOSE) return 0;
    if ((u == SS && w == EE) || (u == EE && w == SS)) return nostrand(t, p, q, ns) ? 2 : 0;
    if (u == w && (u == SS || u == EE)) die("two S or two E strands");
    uint64_t s = SETS(SETS(t, p, EMPTY), q, EMPTY);
    if (u == SS || u == EE) s = SETS(s, partner(t, q, ns), u);
    else if (w == SS || w == EE) s = SETS(s, partner(t, p, ns), w);
    else if (u == OPEN && w == OPEN) s = SETS(s, partner(t, q, ns), OPEN);
    else if (u == CLOSE && w == CLOSE) s = SETS(s, partner(t, p, ns), CLOSE);
    /* ')' '(' : labels unchanged */
    *r = s;
    return 1;
}

/* Vertex (c, y) = slot c+1; exact port of bridges_tri.py:cell() (same move order). */
static int cell(uint64_t t, int c, int L, Move *out) {
    int ns = L + 1, v = GET(t, c + 1), last = (c == L - 1), n = 0;
    int tg[3] = {c, c + 1, c + 2}, ntg = last ? 1 : 3;
    int hasS = has(t, SS, ns), hasE = has(t, EE, ns);
    uint64_t base = SETS(t, c + 1, EMPTY), r;
    int nX = countX(base, ns), z;
#define EMIT(s_, k_) do { out[n].key = (s_); out[n].occ = (k_); out[n].complete = 0; n++; } while (0)
#define DONEK(k_) do { out[n].key = 0; out[n].occ = (k_); out[n].complete = 1; n++; } while (0)
    if (v == XX) { EMIT(base, 1); return n; }
    if (v == EMPTY) {
        EMIT(base, 0);
        for (int ii = 0; ii < ntg; ii++)
            for (int jj = ii + 1; jj < ntg; jj++) {
                int i = tg[ii], j = tg[jj], bi = GET(base, i), bj = GET(base, j);
                if (bi == XX || bj == XX) continue;
                if (bi == EMPTY && bj == EMPTY) EMIT(SETS(SETS(base, i, OPEN), j, CLOSE), 1);
                else if (bj == EMPTY) EMIT(SETS(SETS(base, j, bi), i, XX), 1);
                else if (bi == EMPTY) EMIT(SETS(SETS(base, i, bj), j, XX), 1);
                else {
                    z = join2(base, i, j, ns, &r);
                    if (z == 2) DONEK(1 + nX + 2);
                    else if (z == 1) EMIT(SETS(SETS(r, i, XX), j, XX), 1);
                }
            }
        for (int pass = 0; pass < 2; pass++) {
            int lab = pass == 0 ? SS : EE, ok = pass == 0 ? (c == 0 && !hasS) : (last && !hasE);
            if (!ok) continue;
            for (int ii = 0; ii < ntg; ii++) {
                int i = tg[ii], bi = GET(base, i);
                if (bi == XX) continue;
                if (bi == EMPTY) { EMIT(SETS(base, i, lab), 1); continue; }
                uint64_t t2 = SETS(base, c + 1, lab);
                z = join2(t2, c + 1 < i ? c + 1 : i, c + 1 < i ? i : c + 1, ns, &r);
                if (z == 2) DONEK(1 + nX + 1);
                else if (z == 1) EMIT(SETS(r, i, XX), 1);
            }
        }
        return n;
    }
    /* one incoming strand v: continue it ... */
    for (int ii = 0; ii < ntg; ii++) {
        int i = tg[ii];
        if (i == c + 1) { EMIT(t, 1); continue; }
        int bi = GET(t, i);
        if (bi == XX) continue;
        if (bi == EMPTY) { EMIT(SETS(base, i, v), 1); continue; }
        z = join2(t, c + 1 < i ? c + 1 : i, c + 1 < i ? i : c + 1, ns, &r);
        if (z == 2) DONEK(1 + nX + 1);
        else if (z == 1) EMIT(SETS(r, i, XX), 1);
    }
    /* ... or end it here */
    if (v == OPEN || v == CLOSE) {
        int p = partner(t, c + 1, ns);
        if (c == 0 && !hasS) EMIT(SETS(base, p, SS), 1);
        if (last && !hasE) EMIT(SETS(base, p, EE), 1);
    } else if ((v == SS && last && !hasE) || (v == EE && c == 0 && !hasS)) {
        if (nostrand(t, c + 1, c + 1, ns)) DONEK(1 + nX);
    }
    return n;
#undef EMIT
#undef DONEK
}

/* planar invariants: '(' ')' well nested, S/E at depth 0, at most one each, S left of E; X ignored */
static int valid_state(uint64_t t, int ns) {
    int d = 0, nS = 0, nE = 0;
    for (int j = 0; j < ns; j++) {
        int v = GET(t, j);
        if (v == OPEN) d++;
        else if (v == CLOSE) { if (--d < 0) return 0; }
        else if (v == SS) { if (d || nS || nE) return 0; nS++; }
        else if (v == EE) { if (d || nE) return 0; nE++; }
        else if (v != EMPTY && v != XX) return 0;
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
    uint8_t *indeg; uint64_t *boff; uint32_t *edges; uint32_t *comp; uint8_t *compk; uint64_t nnz;
} Stage;
typedef struct { int L; Stage *st; uint32_t size[MAXL]; uint32_t zero, maxsize; uint64_t nnz; double secs; long invalid; size_t bytes; } TM;

static uint64_t shift_key(uint64_t k, int L) { if (GET(k, L)) die("slot L occupied at end of row"); return k << 3; }

/* Pull CSR of cell stage c: sources = keys of Sc in index order, targets looked up in T. */
static void build_stage(TM *tm, int c, const Set *Sc, const Set *T) {
    int L = tm->L;
    Move mv[16];
    {
        Stage *s = &tm->st[c];
        s->nin = Sc->n; s->nout = T->n;
        s->indeg = xcalloc(s->nout, 1);
        uint64_t nnz = 0; uint32_t ncomp = 0;
        for (uint32_t i = 0; i < s->nin; i++) {
            int m = cell(Sc->keys[i], c, L, mv);
            for (int j = 0; j < m; j++) {
                if (mv[j].complete) { if (mv[j].occ < 1 || mv[j].occ >= KM) die("completion exponent out of range"); ncomp++; continue; }
                if (mv[j].occ != 0 && mv[j].occ != 1) die("transition exponent not 0/1");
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
        s->compk = xmalloc((size_t)ncomp + 1);
        s->nnz = nnz; s->ncomp = ncomp;
        uint32_t nc = 0;
        for (uint32_t i = 0; i < s->nin; i++) {     /* sources in index order: fixed summation order */
            int m = cell(Sc->keys[i], c, L, mv);
            for (int j = 0; j < m; j++) {
                if (mv[j].complete) { s->compk[nc] = (uint8_t)mv[j].occ; s->comp[nc++] = i; continue; }
                uint32_t d = set_find(T, c == L - 1 ? shift_key(mv[j].key, L) : mv[j].key);
                s->edges[cur[d]++] = i | (mv[j].occ ? OCC : 0u);
            }
        }
        free(cur);
        tm->nnz += nnz + ncomp;
        tm->bytes += (size_t)s->nout + ((size_t)s->nblk + 1) * 8 + nnz * 4 + (size_t)ncomp * 5;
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
    Move mv[16];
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
        free(s->indeg); free(s->boff); free(s->edges); free(s->comp); free(s->compk);
    }
    free(tm->st); free(tm);
}

static void print_struct(const TM *tm) {
    printf("STRUCT %d S=%u mid=%u nnz=%llu invalid=%ld build=%.1fs mem=%.0fMB rss=%ldMB\n", tm->L, tm->size[0],
           tm->maxsize, (unsigned long long)tm->nnz, tm->invalid, tm->secs, tm->bytes / 1e6, maxrss_mb());
    fflush(stdout);
}

/* ------------------------------------------------------------------ kernels */
static double PARTK[1024][KM];

#define SETROUND(m) do { fesetround(m); __asm__ volatile("" ::: "memory"); } while (0)
volatile double ST_A = 1.0, ST_B = 3.0;
static double __attribute__((noinline)) st_div(void) { return ST_A / ST_B; }
static void k_pass(const Stage *s, const double *fin, double *fout, double x, int rmode, double *csum);

/* fout[d] = sum_{edges} w * fin[src] (w = 1 or x), csum = 2 sum_{completions} x^k fin[src],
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
        double cs[KM];
        for (int k = 0; k < KM; k++) cs[k] = 0.0;
#pragma omp for schedule(static)
        for (int64_t j = 0; j < (int64_t)s->ncomp; j++) cs[s->compk[j]] += fin[s->comp[j]];
        memcpy(PARTK[omp_get_thread_num()], cs, sizeof cs);
#pragma omp barrier
#pragma omp single
        {   /* csum = 2 sum_k x^k t_k; x^k by repeated multiplication in mode rmode (monotone, >= 0) */
            double tot = 0.0, xp = 1.0;
            for (int k = 0; k < KM; k++) {
                double t = 0.0;
                for (int i = 0; i < omp_get_num_threads(); i++) t += PARTK[i][k];
                tot += xp * t;
                xp *= x;
            }
            *csum = 2.0 * tot;
        }
        SETROUND(FE_TONEAREST);
    }
}

/* second-order dual numbers (f, f', f'') in round-to-nearest; occ in {0,1}:
   (x^o f)' = x^o f' + o f,   (x^o f)'' = x^o f'' + 2 o f'  (used for one Halley step) */
static double PART3[3][1024][KM];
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
        double c1[KM], c2[KM], c3[KM];
        for (int k = 0; k < KM; k++) c1[k] = c2[k] = c3[k] = 0.0;
#pragma omp for schedule(static)
        for (int64_t j = 0; j < (int64_t)s->ncomp; j++) {
            int k = s->compk[j]; uint32_t i = s->comp[j];
            c1[k] += f[i]; c2[k] += df[i]; c3[k] += ddf[i];
        }
        int tid = omp_get_thread_num();
        memcpy(PART3[0][tid], c1, sizeof c1); memcpy(PART3[1][tid], c2, sizeof c2); memcpy(PART3[2][tid], c3, sizeof c3);
#pragma omp barrier
#pragma omp single
        {   /* (x^k f)' = x^k f' + k x^(k-1) f;  (x^k f)'' = x^k f'' + 2k x^(k-1) f' + k(k-1) x^(k-2) f */
            double xp[KM], v = 0.0, dv = 0.0, ddv = 0.0;
            xp[0] = 1.0;
            for (int k = 1; k < KM; k++) xp[k] = xp[k - 1] * x;
            for (int k = 1; k < KM; k++) {
                double t1 = 0.0, t2 = 0.0, t3 = 0.0;
                for (int i = 0; i < omp_get_num_threads(); i++) { t1 += PART3[0][i][k]; t2 += PART3[1][i][k]; t3 += PART3[2][i][k]; }
                v += xp[k] * t1;
                dv += xp[k] * t2 + k * xp[k - 1] * t1;
                ddv += xp[k] * t3 + 2.0 * k * xp[k - 1] * t2 + (k >= 2 ? (double)k * (k - 1) * xp[k - 2] * t1 : 0.0);
            }
            *cs = 2.0 * v; *dcs = 2.0 * dv; *ddcs = 2.0 * ddv;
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
    B[1] = 2 * x * (1 + x) / (1 - x);                      /* two stubs */
    dB[1] = 2 * (1 + 2 * x - x * x) / ((1 - x) * (1 - x));
    ddB[1] = 8 / ((1 - x) * (1 - x) * (1 - x));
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
    Blo[1] = 2.0 * dn0(dn0(x * dn0(1 + x)) / up(1 - x));     /* B_1 = 2x(1+x)/(1-x); *2 is exact */
    Bhi[1] = 2.0 * up(up(x * up(1 + x)) / dn0(1 - x));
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

/* ================================================================== BEAM: on-the-fly top span
 * (2026-11-26, Claude; port of the BEAM section of bridges_beam.c, refereed in SAW Entry 30.)
 * Additive: every function above is unchanged; this section only adds functions and modes.
 * Row iteration of span L over hashed cut states, one cell stage at a time, cell() as above.
 * Stage c maps the vector `in` (states at kink position c) to `out` (kink position c+1; after the
 * last column the keys are shifted and the empty state is dropped, exactly as eval_lo's a[z] = 0).
 *   Phase 1 (parallel over fixed blocks of BB consecutive sources): generate the moves of every
 *     active source in index order; products w*f (w = 1 or x) in the pass's rounding mode; the
 *     moves of a block are bucketed by hash partition (stable); completions are summed per block
 *     and per exponent k (completion weight 2 x^k, as in k_pass).
 *   Phase 2 (parallel over NPART partitions): every target is accumulated in a partition-local
 *     hash, visiting the blocks in order, so each target is summed in source-index order.
 *   Phase 3 (beam, only if more than K states are active): keep exactly K states: all states whose
 *     value has a larger 32-bit IEEE prefix than the boundary prefix b32, and among the states with
 *     prefix b32 those of lowest index.  Pruned states are only marked inactive; no value of a kept
 *     state is ever modified.
 * Every operation is + or *x on values >= 0 in one rounding mode (set in every thread), x^k by
 * repeated multiplication in that mode, *2 exact, and states are only ever dropped, so under
 * FE_DOWNWARD the result is a lower bound of B_L(x) (Lemma B, notes/entry-draft-beam.md; Entry 30).
 * Blocks and partitions are fixed, so the result does not depend on the number of threads or the
 * schedule (the partition hash depends on --seed). */
#define BB (1u << 15)
#define PBITS 10
#define NPART (1u << PBITS)
#define MAXTHR 1024
#define MVMAX 16                                        /* cell() emits <= 10 moves (EMPTY: 1+3+3+3) */
static double BRTOL = 1e-11;                            /* beam stopping tolerance (heuristic) */
static int BROWS = 0;                                   /* --brows N: fixed number of rows (--bcert, --bpass) */

typedef struct { uint64_t *key; double *v; size_t n, cap; uint32_t b32; size_t tiecut; } BVec;
typedef struct { uint64_t *key; double *v; size_t cap; } BBlk;
typedef struct { double P[3]; int rows; size_t maxD, maxE, maxkept; long npruned; double secs; } BRes;
static double BT1, BT2, BT3;                            /* phase timers (diagnostics only) */

static int BND = 1;                                     /* values per state: 1 (f) or 3 (f, f', f'') */
static BBlk *BBLK; static size_t BNB;
static uint32_t *BSEG; static double *BCOMP;            /* BCOMP[b][j][k]: block b, derivative j, exponent k */
static size_t BCNTP[NPART], BOFF[NPART], BDIST[NPART];
static uint64_t *SCR_KEY[MAXTHR]; static uint16_t *SCR_PART[MAXTHR]; static double *SCR_V[MAXTHR];
static uint32_t *HTAB[MAXTHR]; static size_t HCAP[MAXTHR];
static uint64_t *HIST[MAXTHR];

static inline uint64_t bmix(uint64_t k) {
    k ^= SEED; k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL; k ^= k >> 33;
    return k;
}
static inline uint32_t hi32(double f) { uint64_t u; memcpy(&u, &f, 8); return (uint32_t)(u >> 32); }
static inline int bactive(const BVec *a, size_t i) {
    double f = a->v[i * BND];
    if (!(f > 0)) return 0;
    uint32_t h = hi32(f);
    return h > a->b32 || (h == a->b32 && i <= a->tiecut);
}
static void bvec_reserve(BVec *a, size_t n) {
    if (a->cap >= n) return;
    free(a->key); free(a->v);
    a->cap = n + n / 8 + 1024;
    a->key = xmalloc(a->cap * 8);
    a->v = xmalloc(a->cap * 8 * BND);
}

static void beam_ws_free(void) {
    for (size_t b = 0; b < BNB; b++) { free(BBLK[b].key); free(BBLK[b].v); }
    free(BBLK); free(BSEG); free(BCOMP);
    BBLK = NULL; BSEG = NULL; BCOMP = NULL; BNB = 0;
    for (int t = 0; t < MAXTHR; t++) {
        free(SCR_KEY[t]); free(SCR_PART[t]); free(SCR_V[t]); free(HTAB[t]); free(HIST[t]);
        SCR_KEY[t] = NULL; SCR_PART[t] = NULL; SCR_V[t] = NULL; HTAB[t] = NULL; HIST[t] = NULL; HCAP[t] = 0;
    }
}

/* one cell stage; cs[] = completion weight 2 sum_k x^k t_k (and its derivatives); returns the number
   of distinct targets; *E = size of out (with inactive slots); *kept = active states after the beam */
static size_t beam_stage(const BVec *in, BVec *out, int c, int L, double x, int rmode, size_t K, double cs[3],
                         size_t *Eout, size_t *kept) {
    const int nd = BND;
    const size_t n = in->n, nb = (n + BB - 1) / BB;
    const int dropzero = (c == L - 1);
    if (nb > BNB) {
        BBLK = xrealloc(BBLK, nb * sizeof(BBlk));
        memset(BBLK + BNB, 0, (nb - BNB) * sizeof(BBlk));
        BSEG = xrealloc(BSEG, nb * (NPART + 1) * 4);
        BCOMP = xrealloc(BCOMP, nb * 3 * KM * 8);
        BNB = nb;
    }
    if (omp_get_max_threads() > MAXTHR) die("too many threads");
    double tp = now();
    /* Phase 1 */
#pragma omp parallel
    {
        SETROUND(rmode);
        int tid = omp_get_thread_num();
        if (!SCR_KEY[tid]) {
            SCR_KEY[tid] = xmalloc((size_t)MVMAX * BB * 8);
            SCR_PART[tid] = xmalloc((size_t)MVMAX * BB * 2);
            SCR_V[tid] = xmalloc((size_t)MVMAX * BB * 8 * 3);
        }
        uint64_t *skey = SCR_KEY[tid]; uint16_t *spart = SCR_PART[tid]; double *sv = SCR_V[tid];
        const double w[2] = {1.0, x};
        Move mv[MVMAX];
        uint32_t cur[NPART];
#pragma omp for schedule(dynamic, 1)
        for (int64_t b = 0; b < (int64_t)nb; b++) {
            size_t i0 = (size_t)b * BB, i1 = i0 + BB < n ? i0 + BB : n;
            uint32_t m = 0;
            double cc[3][KM];
            for (int k = 0; k < KM; k++) cc[0][k] = cc[1][k] = cc[2][k] = 0.0;
            uint32_t *sg = BSEG + (size_t)b * (NPART + 1);
            memset(cur, 0, sizeof cur);
            for (size_t i = i0; i < i1; i++) {
                if (!bactive(in, i)) continue;
                const double *fv = in->v + i * nd;
                int mm = cell(in->key[i], c, L, mv);
                if (mm > MVMAX) die("beam: too many moves from one state");
                for (int j = 0; j < mm; j++) {
                    if (mv[j].complete) {
                        int k = mv[j].occ;
                        if (k < 1 || k >= KM) die("completion exponent out of range");
                        cc[0][k] += fv[0];
                        if (nd == 3) { cc[1][k] += fv[1]; cc[2][k] += fv[2]; }
                        continue;
                    }
                    int o = mv[j].occ;
                    if (o != 0 && o != 1) die("transition exponent not 0/1");
                    uint64_t tk = c == L - 1 ? shift_key(mv[j].key, L) : mv[j].key;
                    uint16_t p = (uint16_t)(bmix(tk) >> (64 - PBITS));
                    skey[m] = tk; spart[m] = p; cur[p]++;
                    if (nd == 1) sv[m] = w[o] * fv[0];
                    else {
                        sv[3 * m] = w[o] * fv[0];
                        sv[3 * m + 1] = w[o] * fv[1] + (double)o * fv[0];
                        sv[3 * m + 2] = w[o] * fv[2] + (double)(2 * o) * fv[1];
                    }
                    m++;
                }
            }
            uint32_t acc = 0;
            for (uint32_t p = 0; p < NPART; p++) { sg[p] = acc; acc += cur[p]; cur[p] = sg[p]; }
            sg[NPART] = acc;
            BBlk *B = &BBLK[b];
            if (B->cap < m) {
                free(B->key); free(B->v);
                B->cap = m + m / 4 + 64;
                B->key = xmalloc(B->cap * 8);
                B->v = xmalloc(B->cap * 8 * nd);
            }
            for (uint32_t t = 0; t < m; t++) {           /* stable bucketing by partition */
                uint32_t d = cur[spart[t]]++;
                B->key[d] = skey[t];
                for (int k = 0; k < nd; k++) B->v[(size_t)d * nd + k] = sv[(size_t)t * nd + k];
            }
            memcpy(BCOMP + (size_t)b * 3 * KM, cc, sizeof cc);
        }
        SETROUND(FE_TONEAREST);
    }
    /* completions, in block order, in the pass's rounding mode: t_k = sum over blocks, then
       2 sum_k x^k t_k with x^k by repeated multiplication (as k_pass); derivatives as k_dual */
    SETROUND(rmode);
    {
        double t[3][KM];
        for (int k = 0; k < KM; k++) t[0][k] = t[1][k] = t[2][k] = 0.0;
        for (size_t b = 0; b < nb; b++) {
            const double *cb = BCOMP + b * 3 * KM;
            for (int k = 0; k < KM; k++) { t[0][k] += cb[k]; t[1][k] += cb[KM + k]; t[2][k] += cb[2 * KM + k]; }
        }
        if (nd == 1) {
            double tot = 0.0, xp = 1.0;
            for (int k = 0; k < KM; k++) { tot += xp * t[0][k]; xp *= x; }
            cs[0] = 2.0 * tot; cs[1] = 0.0; cs[2] = 0.0;
        } else {
            double xp[KM], v = 0.0, dv = 0.0, ddv = 0.0;
            xp[0] = 1.0;
            for (int k = 1; k < KM; k++) xp[k] = xp[k - 1] * x;
            for (int k = 1; k < KM; k++) {
                v += xp[k] * t[0][k];
                dv += xp[k] * t[1][k] + k * xp[k - 1] * t[0][k];
                ddv += xp[k] * t[2][k] + 2.0 * k * xp[k - 1] * t[1][k] + (k >= 2 ? (double)k * (k - 1) * xp[k - 2] * t[0][k] : 0.0);
            }
            cs[0] = 2.0 * v; cs[1] = 2.0 * dv; cs[2] = 2.0 * ddv;
        }
    }
    SETROUND(FE_TONEAREST);
    /* partition sizes and output regions */
#pragma omp parallel for schedule(static)
    for (int64_t p = 0; p < (int64_t)NPART; p++) {
        size_t s = 0;
        for (size_t b = 0; b < nb; b++) { const uint32_t *sg = BSEG + b * (NPART + 1); s += sg[p + 1] - sg[p]; }
        BCNTP[p] = s;
    }
    size_t E = 0;
    for (uint32_t p = 0; p < NPART; p++) { BOFF[p] = E; E += BCNTP[p]; }
    bvec_reserve(out, E);
    out->n = E;
    const int prune = K > 0;
    BT1 += now() - tp; tp = now();
    /* Phase 2 */
#pragma omp parallel
    {
        SETROUND(rmode);
        int tid = omp_get_thread_num();
        if (prune) {
            if (!HIST[tid]) HIST[tid] = xmalloc(65536 * 8);
            memset(HIST[tid], 0, 65536 * 8);
        }
        uint64_t *hist = HIST[tid];
#pragma omp for schedule(dynamic, 4)
        for (int64_t p = 0; p < (int64_t)NPART; p++) {
            size_t base = BOFF[p], cp = BCNTP[p];
            int tb = 6;
            while (((size_t)1 << tb) < 2 * cp) tb++;
            if (HCAP[tid] < ((size_t)1 << tb)) { free(HTAB[tid]); HCAP[tid] = (size_t)1 << tb; HTAB[tid] = xmalloc(HCAP[tid] * 4); }
            uint32_t *tab = HTAB[tid];
            memset(tab, 0, ((size_t)1 << tb) * 4);
            const uint64_t mask = ((uint64_t)1 << tb) - 1;
            uint64_t *ok = out->key + base;
            double *ov = out->v + base * nd;
            uint32_t d = 0;
            for (size_t b = 0; b < nb; b++) {
                const uint32_t *sg = BSEG + b * (NPART + 1);
                const BBlk *B = &BBLK[b];
                for (uint32_t t = sg[p]; t < sg[p + 1]; t++) {
                    uint64_t k = B->key[t];
                    if (dropzero && k == 0) continue;      /* the lowest row is occupied */
                    const double *bv = B->v + (size_t)t * nd;
                    uint64_t h = (bmix(k) << PBITS) >> (64 - tb);
                    for (;;) {
                        uint32_t q = tab[h];
                        if (!q) {
                            tab[h] = ++d; ok[d - 1] = k;
                            for (int j = 0; j < nd; j++) ov[(size_t)(d - 1) * nd + j] = bv[j];
                            break;
                        }
                        if (ok[q - 1] == k) { for (int j = 0; j < nd; j++) ov[(size_t)(q - 1) * nd + j] += bv[j]; break; }
                        h = (h + 1) & mask;
                    }
                }
            }
            for (size_t j = d; j < cp; j++) ov[j * nd] = 0.0;   /* inactive slots */
            BDIST[p] = d;
            if (prune) for (uint32_t j = 0; j < d; j++) { double f = ov[(size_t)j * nd]; if (f > 0) hist[hi32(f) >> 16]++; }
        }
        SETROUND(FE_TONEAREST);
    }
    BT2 += now() - tp; tp = now();
    size_t D = 0;
    for (uint32_t p = 0; p < NPART; p++) D += BDIST[p];
    out->b32 = 0; out->tiecut = SIZE_MAX;
    *Eout = E;
    *kept = D;
    if (!prune) return D;
    /* Phase 3: the beam */
    static uint64_t H[65536];
    memset(H, 0, sizeof H);
    size_t pos = 0;
    int nt = omp_get_max_threads();
    for (int t = 0; t < nt; t++) if (HIST[t]) for (int i = 0; i < 65536; i++) H[i] += HIST[t][i];
    for (int i = 0; i < 65536; i++) pos += H[i];
    if (pos <= K) { *kept = pos; return D; }
    uint64_t G = 0; int hb = 65535;
    while (G + H[hb] < K) { G += H[hb]; hb--; }
    memset(H, 0, sizeof H);                               /* second level: bits 16..31 of the prefix */
#pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t *hist = HIST[tid] ? HIST[tid] : (HIST[tid] = xmalloc(65536 * 8));
        memset(hist, 0, 65536 * 8);
#pragma omp for schedule(static)
        for (int64_t i = 0; i < (int64_t)E; i++) {
            double f = out->v[(size_t)i * nd];
            if (f > 0) { uint32_t h = hi32(f); if ((int)(h >> 16) == hb) hist[h & 0xffff]++; }
        }
    }
    for (int t = 0; t < nt; t++) if (HIST[t]) for (int i = 0; i < 65536; i++) H[i] += HIST[t][i];
    int lb = 65535;
    while (G + H[lb] < K) { G += H[lb]; lb--; }
    uint32_t b32 = ((uint32_t)hb << 16) | (uint32_t)lb;
    size_t need = K - G;                                 /* >= 1 states with prefix b32, lowest index */
    size_t ncb = (E + BB - 1) / BB;
    size_t *bc = xcalloc(ncb + 1, sizeof(size_t));
#pragma omp parallel for schedule(static)
    for (int64_t b = 0; b < (int64_t)ncb; b++) {
        size_t i0 = (size_t)b * BB, i1 = i0 + BB < E ? i0 + BB : E, s = 0;
        for (size_t i = i0; i < i1; i++) { double f = out->v[i * nd]; if (f > 0 && hi32(f) == b32) s++; }
        bc[b] = s;
    }
    size_t acc = 0, cut = SIZE_MAX;
    for (size_t b = 0; b < ncb && cut == SIZE_MAX; b++) {
        if (acc + bc[b] >= need) {
            size_t i0 = b * BB, i1 = i0 + BB < E ? i0 + BB : E;
            for (size_t i = i0; i < i1; i++) {
                double f = out->v[i * nd];
                if (f > 0 && hi32(f) == b32 && ++acc == need) { cut = i; break; }
            }
        } else acc += bc[b];
    }
    free(bc);
    if (cut == SIZE_MAX) die("beam selection inconsistent");
    out->b32 = b32; out->tiecut = cut;
    *kept = K;
    BT3 += now() - tp;
    return D;
}

/* B_L(x) (and derivatives if nd = 3) by the beam row iteration.  rmode FE_DOWNWARD with nd = 1 gives
   a rigorous lower bound P[0] (FE_UPWARD with K = 0: an upper bound of the first rows, self-test
   only).  rows_fixed > 0: exactly that many rows; else stop when the estimated tail c_R theta/(1-theta)
   (theta = c_R / c_{R-1}) is < rtol * P (a float heuristic; stopping early is always rigorous for a
   lower bound).  verbose: 1 = every 25 rows and a summary, 0 = summary only, -1 = silent. */
static BRes beam_eval(int L, double x, int nd, int rmode, size_t K, int rows_fixed, double rtol, int verbose) {
    double t0 = now();
    BRes r; memset(&r, 0, sizeof r);
    BND = nd;
    BVec a, b;
    memset(&a, 0, sizeof a); memset(&b, 0, sizeof b);
    bvec_reserve(&a, 1);
    a.n = 1; a.key[0] = 0; a.v[0] = 1.0;
    if (nd == 3) { a.v[1] = 0.0; a.v[2] = 0.0; }
    a.b32 = 0; a.tiecut = SIZE_MAX;
    double P[3] = {0, 0, 0}, cprev = 0.0;
    int R;
    for (R = 0; R < 100000; R++) {
        double cr[3] = {0, 0, 0};
        size_t rowD = 0, rowE = 0;
        for (int c = 0; c < L; c++) {
            double cs[3];
            size_t E, kept;
            size_t D = beam_stage(&a, &b, c, L, x, rmode, K, cs, &E, &kept);
            if (rmode == FE_DOWNWARD) cr[0] = dn0(cr[0] + cs[0]);
            else if (rmode == FE_UPWARD) cr[0] = up(cr[0] + cs[0]);
            else for (int k = 0; k < 3; k++) cr[k] += cs[k];
            if (D > r.maxD) r.maxD = D;
            if (E > r.maxE) r.maxE = E;
            if (kept > r.maxkept) r.maxkept = kept;
            if (kept < D) r.npruned += (long)(D - kept);
            if (D > rowD) rowD = D;
            if (E > rowE) rowE = E;
            BVec t = a; a = b; b = t;
        }
        if (rmode == FE_DOWNWARD) P[0] = dn0(P[0] + cr[0]);
        else if (rmode == FE_UPWARD) P[0] = up(P[0] + cr[0]);
        else for (int k = 0; k < 3; k++) P[k] += cr[k];
        if (verbose > 0 && (R % 25 == 0)) {
            printf("  beam row %d: maxD=%zu maxE=%zu c=%.6e P=%.15e %.1fs rss=%ldMB\n", R, rowD, rowE, cr[0], P[0], now() - t0,
                   maxrss_mb());
            fflush(stdout);
        }
        if (rows_fixed > 0) { if (R + 1 >= rows_fixed) break; }
        else if (R > 2 && cprev > 0) {
            double th = cr[0] / cprev;
            if (th < 1 && cr[0] * th / (1 - th) < rtol * P[0]) break;
        }
        /* tiny K can leave a self-sustaining set with theta >= 1 or no completions: stop (any stop is
           rigorous for a lower bound; the Entry 30 nit on bridges_beam.c's 100000-row cap) */
        if (rows_fixed <= 0 && R + 1 >= 20000) break;
        cprev = cr[0];
    }
    if (R >= 100000) die("beam: no stop within 100000 rows");
    for (int k = 0; k < 3; k++) r.P[k] = P[k];
    r.rows = R + 1;
    free(a.key); free(a.v); free(b.key); free(b.v);
    beam_ws_free();
    r.secs = now() - t0;
    if (verbose >= 0)
        printf("# beam pass L=%d nd=%d K=%zu rows=%d: %.1fs (generate %.1fs, reduce %.1fs, select %.1fs) maxD=%zu maxE=%zu rss=%ldMB\n",
               L, nd, K, r.rows, r.secs, BT1, BT2, BT3, r.maxD, r.maxE, maxrss_mb());
    BT1 = BT2 = BT3 = 0;
    return r;
}

/* Directed rounding in the beam kernels (beam_stage in every thread, completion sums), span 6, 40 rows:
   K = 0 and K = 300 in the three modes give dn <= near <= up with dn < up; B^beam(300) <= B^beam(0)
   in FE_DOWNWARD with a real loss (pruning active); and for K = 0 the FE_DOWNWARD beam value agrees
   to 1e-13 relative with 40 rows of k_pass (the exact kernel) under FE_DOWNWARD.  A line of its own;
   the exact kernels' self-test line above is unchanged. */
static void beam_selftest(void) {
    const double xs = 0.2425;
    BRes d0 = beam_eval(6, xs, 1, FE_DOWNWARD, 0, 40, BRTOL, -1), n0 = beam_eval(6, xs, 1, FE_TONEAREST, 0, 40, BRTOL, -1),
         u0 = beam_eval(6, xs, 1, FE_UPWARD, 0, 40, BRTOL, -1), dk = beam_eval(6, xs, 1, FE_DOWNWARD, 300, 40, BRTOL, -1),
         nk = beam_eval(6, xs, 1, FE_TONEAREST, 300, 40, BRTOL, -1), uk = beam_eval(6, xs, 1, FE_UPWARD, 300, 40, BRTOL, -1);
    TM *tm = tm_build(6);
    uint32_t M = tm->maxsize, z = tm->zero;
    double *a = xcalloc(M, 8), *b = xcalloc(M, 8), P = 0.0;
    a[z] = 1.0;
    for (int R = 0; R < 40; R++) {
        double clo = 0.0;
        for (int s = 0; s < tm->L; s++) { double cl; k_pass(&tm->st[s], a, b, xs, FE_DOWNWARD, &cl); clo = dn0(clo + cl); SWAP(a, b); }
        a[z] = 0.0;
        P = dn0(P + clo);
    }
    free(a); free(b); tm_free(tm);
    int ok = d0.P[0] <= n0.P[0] && n0.P[0] <= u0.P[0] && d0.P[0] < u0.P[0] && dk.P[0] <= nk.P[0] && nk.P[0] <= uk.P[0] &&
             dk.P[0] < uk.P[0] && dk.P[0] < 0.999 * d0.P[0] && fabs(d0.P[0] - P) <= 1e-13 * P;
    printf("# beam rounding self-test (%d threads): K=0 (up-dn)/dn %.2e, K=300 (up-dn)/dn %.2e, K=300/K=0 %.6f, "
           "|beam-k_pass|/k_pass %.2e: %s\n", omp_get_max_threads(), (u0.P[0] - d0.P[0]) / d0.P[0],
           (uk.P[0] - dk.P[0]) / dk.P[0], dk.P[0] / d0.P[0], fabs(d0.P[0] - P) / P, ok ? "ok" : "FAILED");
    if (!ok) die("beam rounding self-test failed");
}

/* production with a beamed top span (as bridges_beam.c --brun) */
static void run_brun(int L, double pred, double eps, size_t K, int halley) {
    double t0 = now();
    double Blo[MAXL + 1], Bhi[MAXL + 1], F, dF, d2F;
    Tri T[MAXL + 1];
    double x0 = 1.0 / pred;
    if (L < 3) die("--brun needs L >= 3");
    printf("BEAMINFO L=%d K=%zu brtol=%g eps=%g BB=%u NPART=%u seed=%llx\n", L, K, BRTOL, eps, BB, NPART,
           (unsigned long long)SEED);
    printf("NEWTON x0=%a (1/x0=%.9f) %s step\n", x0, 1 / x0, halley ? "Halley" : "Newton");
    fflush(stdout);
    BRes bd = beam_eval(L, x0, 3, FE_TONEAREST, K, 0, BRTOL, 1);
    T[L].B = bd.P[0]; T[L].dB = bd.P[1]; T[L].d2B = bd.P[2]; T[L].rows = bd.rows; T[L].secs = bd.secs;
    printf("  beam float l=%d B=%.15g dB=%.15g d2B=%.15g rows=%d K=%zu maxD=%zu maxE=%zu pruned=%ld %.1fs rss=%ldMB\n", L,
           bd.P[0], bd.P[1], bd.P[2], bd.rows, K, bd.maxD, bd.maxE, bd.npruned, bd.secs, maxrss_mb());
    fflush(stdout);
    for (int l = 2; l < L; l++) {
        TM *tm = tm_build(l);
        print_struct(tm);
        T[l] = eval_dual(tm, x0, RTOL);
        printf("  float l=%d B=%.15g dB=%.15g d2B=%.15g rows=%d %.1fs rss=%ldMB\n", l, T[l].B, T[l].dB, T[l].d2B, T[l].rows,
               T[l].secs, maxrss_mb());
        fflush(stdout);
        tm_free(tm);
    }
    kesten_from(T, L, x0, &F, &dF, &d2F);
    double G = F - 1, xN = x0 - G / dF, xH = x0 - 2 * G * dF / (2 * dF * dF - G * d2F);
    printf("NEWTON F(x0)-1=%.6e F'=%.6e F''=%.6e -> Newton x=%a (1/x=%.12f), Halley x=%a (1/x=%.12f) %.1fs\n", G, dF, d2F,
           xN, 1 / xN, xH, 1 / xH, now() - t0);
    double x1 = halley ? xH : xN, xc = x1 * (1 + eps);
    /* As in bridges_beam.c: the beam keeps different states at x0 and x_c, so estimate F(x_c) after
       the beam lower pass (spans l < L by second-order Taylor from x0) and, if the margin is below a
       quarter of the eps-margin, take a Newton step and redo the beam pass (at most twice).  None of
       this affects rigour: the certificate is checked at the final x_c by bridges_tri_post.py. */
    BRes bl;
    for (int attempt = 0;; attempt++) {
        printf("XCTRY %d %a %.17g attempt %d\n", L, xc, xc, attempt);
        fflush(stdout);
        bl = beam_eval(L, xc, 1, FE_DOWNWARD, K, bd.rows, BRTOL, 1);
        Tri U[MAXL + 1];
        double h = xc - x0, Fe, dFe, d2Fe;
        for (int l = 2; l < L; l++) { U[l] = T[l]; U[l].B = T[l].B + T[l].dB * h + 0.5 * T[l].d2B * h * h; }
        U[L] = T[L]; U[L].B = bl.P[0];
        kesten_from(U, L, xc, &Fe, &dFe, &d2Fe);
        double target = 0.25 * eps * xc * dF;
        printf("LOWTRY %d %a   # F_est(x_c)-1=%.6e (target >= %.3e) beam lower pass %.1fs rss=%ldMB\n", L, bl.P[0], Fe - 1, target,
               bl.secs, maxrss_mb());
        fflush(stdout);
        if (Fe - 1 >= target || attempt == 2) break;
        xc = xc * (1 + (1 - Fe) / (xc * dF) + eps);
    }
    printf("XC %d %a %.17g\n", L, xc, xc);
    printf("LOW %d %d %a %d   # BEAM K=%zu lo=%.15e maxD=%zu maxE=%zu pruned=%ld %.1fs rss=%ldMB\n", L, L, bl.P[0], bl.rows, K,
           bl.P[0], bl.maxD, bl.maxE, bl.npruned, bl.secs, maxrss_mb());
    fflush(stdout);
    Blo[L] = bl.P[0]; Bhi[L] = INFINITY;
    double t1 = now();
    for (int k = 2; k < L; k++) {
        TM *tk = tm_build(k);
        print_struct(tk);
        cert_one(tk, k, L, xc, 1, Blo, Bhi);
        tm_free(tk);
    }
    double s = csum_report(L, xc, Blo, Bhi, 0);
    printf("CERTIFIED L=%d sumAlo(C-side)=%.15f ok=%d mu>=%.9f (approx; exact in bridges_tri_post.py) beam K=%zu %.1fs total %.1fs rss=%ldMB\n",
           L, s, s >= 1, floor(1e9 / xc) / 1e9, K, now() - t1, now() - t0, maxrss_mb());
    printf("DONE total %.1fs rss=%ldMB\n", now() - t0, maxrss_mb());
    fflush(stdout);
}

/* validation: exact two-sided passes for l <= L at x, then a beam lower pass of span L for every K */
static void run_bcert(int L, double x, const size_t *Ks, int nK) {
    double Blo[MAXL + 1], Bhi[MAXL + 1];
    printf("XC %d %a %.17g\n", L, x, x);
    fflush(stdout);
    for (int l = 2; l <= L; l++) {
        TM *tm = tm_build(l);
        print_struct(tm);
        cert_one(tm, l, L, x, 1, Blo, Bhi);
        tm_free(tm);
    }
    csum_report(L, x, Blo, Bhi, 1);
    for (int i = 0; i < nK; i++) {
        BRes r = beam_eval(L, x, 1, FE_DOWNWARD, Ks[i], BROWS, BRTOL, 0);
        printf("BEAMLOW %d %zu %a %d   # lo=%.15e exact_lo=%.15e rel_deficit=%.3e beam<=exact_hi:%d maxD=%zu maxE=%zu pruned=%ld %.1fs rss=%ldMB\n",
               L, Ks[i], r.P[0], r.rows, r.P[0], Blo[L], (Blo[L] - r.P[0]) / Blo[L], r.P[0] <= Bhi[L], r.maxD, r.maxE,
               r.npruned, r.secs, maxrss_mb());
        double bl2[MAXL + 1], bh2[MAXL + 1];
        memcpy(bl2, Blo, sizeof bl2); memcpy(bh2, Bhi, sizeof bh2);
        bl2[L] = r.P[0]; bh2[L] = INFINITY;
        csum_report(L, x, bl2, bh2, 0);
    }
}

/* calibration: beam lower passes of span L at x only, no exact spans (BEAMPASS lines; combined with
   the CERT lines of an existing certificate at the same x by bridges_tri_post.py calib) */
static void run_bpass(int L, double x, const size_t *Ks, int nK) {
    printf("XB %d %a %.17g\n", L, x, x);
    for (int i = 0; i < nK; i++) {
        BRes r = beam_eval(L, x, 1, FE_DOWNWARD, Ks[i], BROWS, BRTOL, 0);
        printf("BEAMPASS %d %zu %a %d   # lo=%.15e maxD=%zu maxE=%zu maxkept=%zu pruned=%ld %.1fs rss=%ldMB\n", L, Ks[i], r.P[0],
               r.rows, r.P[0], r.maxD, r.maxE, r.maxkept, r.npruned, r.secs, maxrss_mb());
        fflush(stdout);
    }
}

/* the exact lower pass of one span at x (eval_lo, unchanged): reproduces the LOW line of --run */
static void run_low(int L, double x) {
    double Blo[MAXL + 1], Bhi[MAXL + 1];
    TM *tm = tm_build(L);
    print_struct(tm);
    cert_one(tm, L, L, x, 0, Blo, Bhi);
    tm_free(tm);
}

/* ------------------------------------------------------------------ modes */
static void run_series(int lmax, int N) {
    printf("SERIES 1");
    for (int n = 1; n <= N; n++) printf(" %d", n == 1 ? 2 : 4);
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
                for (uint32_t j = 0; j < s->ncomp; j++) {
                    size_t k = s->compk[j];
                    for (size_t n = 0; n + k <= (size_t)N; n++) b[n + k] += 2 * f[(size_t)s->comp[j] * W + n];
                }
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
    double x = (sqrt(17.0) - 3) / 4 + 1e-3;          /* right of the L = 1 root */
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

/* Independent DFS on the triangular lattice (no transfer matrix): b_{n,l} and a_{n,l} for
   l <= lmax, n <= N, with irreducibility tested from the definition (every split point). */
static int BR_L, BR_N, BR_H, BR_px[64], BR_py[64];
static char *BR_vis;
static uint64_t BR_b[MAXL + 1][64], BR_a[MAXL + 1][64];
static int br_reducible(int n) {
    int suf[65];
    suf[n] = BR_px[n];
    for (int i = n - 1; i >= 0; i--) suf[i] = BR_px[i] < suf[i + 1] ? BR_px[i] : suf[i + 1];
    int pre = BR_px[0];
    for (int j = 1; j < n; j++) {
        if (BR_px[j] > pre) pre = BR_px[j];
        if (pre <= BR_px[j] && BR_px[j] < suf[j + 1]) return 1;
    }
    return 0;
}
static void br_rec(int n, int maxx) {
    static const int DX[6] = {1, -1, 0, 0, 1, -1}, DY[6] = {0, 0, 1, -1, 1, -1};
    int x = BR_px[n], y = BR_py[n];
    if (n >= 1 && x == maxx) { BR_b[x][n]++; if (!br_reducible(n)) BR_a[x][n]++; }
    if (n == BR_N) return;
    for (int d = 0; d < 6; d++) {
        int nx = x + DX[d], ny = y + DY[d];
        if (nx < 1 || nx > BR_L) continue;
        size_t ci = (size_t)nx * BR_H + (size_t)(ny + BR_N + 1);
        if (BR_vis[ci]) continue;
        BR_vis[ci] = 1; BR_px[n + 1] = nx; BR_py[n + 1] = ny;
        br_rec(n + 1, nx > maxx ? nx : maxx);
        BR_vis[ci] = 0;
    }
}
static void run_brute(int lmax, int N) {
    if (N > 62) die("brute: N <= 62");
    BR_L = lmax; BR_N = N; BR_H = 2 * N + 3;
    BR_vis = xcalloc((size_t)(lmax + 2) * BR_H, 1);
    memset(BR_b, 0, sizeof BR_b); memset(BR_a, 0, sizeof BR_a);
    BR_px[0] = 0; BR_py[0] = 0;
    BR_vis[(size_t)0 * BR_H + (N + 1)] = 1;
    double t0 = now();
    br_rec(0, 0);
    for (int l = 1; l <= lmax; l++) {
        printf("BRUTE %d", l);
        for (int n = 1; n <= N; n++) printf(" %llu", (unsigned long long)BR_b[l][n]);
        printf("\nBRUTEA %d", l);
        for (int n = 1; n <= N; n++) printf(" %llu", (unsigned long long)BR_a[l][n]);
        printf("\n");
    }
    printf("# brute l<=%d n<=%d: %.1fs\n", lmax, N, now() - t0);
    fflush(stdout);
    free(BR_vis);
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
    size_t Ks[16] = {0}; int nK = 0;                                  /* BEAM */
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--brute") && i + 2 < argc) { mode = 6; A1 = atoi(argv[++i]); A2 = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "--series") && i + 2 < argc) { mode = 1; A1 = atoi(argv[++i]); A2 = atoi(argv[++i]); }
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
        else if (!strcmp(argv[i], "--brun") && i + 1 < argc) { mode = 7; A1 = atoi(argv[++i]); }            /* BEAM */
        else if (!strcmp(argv[i], "--bcert") && i + 2 < argc) { mode = 8; A1 = atoi(argv[++i]); xarg = strtod(argv[++i], NULL); }
        else if (!strcmp(argv[i], "--bpass") && i + 2 < argc) { mode = 9; A1 = atoi(argv[++i]); xarg = strtod(argv[++i], NULL); }
        else if (!strcmp(argv[i], "--low") && i + 2 < argc) { mode = 10; A1 = atoi(argv[++i]); xarg = strtod(argv[++i], NULL); }
        else if (!strcmp(argv[i], "--brtol") && i + 1 < argc) BRTOL = atof(argv[++i]);
        else if (!strcmp(argv[i], "--brows") && i + 1 < argc) BROWS = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--keep") && i + 1 < argc) {
            char *q = argv[++i];
            nK = 0;
            while (*q && nK < 16) {
                char *e; double v = strtod(q, &e);
                if (e == q || v < 0) die("bad --keep");
                Ks[nK++] = (size_t)v;
                q = *e == ',' ? e + 1 : e;
            }
        }
        else { fprintf(stderr, "bad argument %s (see header of bridges_tri.c)\n", argv[i]); return 2; }
    }
    if (A1 > MAXL || (mode && A1 < 1)) die("span out of range (1..20)");
    printf("# bridges_tri.c threads=%d seed=%llx sortkeys=%d rtol=%g\n", omp_get_max_threads(), (unsigned long long)SEED,
           SORTKEYS, RTOL);
    rounding_selftest();
    beam_selftest();                                                  /* BEAM */
    double t0 = now();
    switch (mode) {
    case 1: run_series(A1, A2); break;
    case 2: run_bounds(A1); break;
    case 3: run_brute(6, 15); run_series(6, 15); run_bounds(10); break;
    case 6: run_brute(A1, A2); break;
    case 4: if (pred <= 0) die("--run needs --pred"); run_prod(A1, pred, eps, recheck, halley); break;
    case 5: run_cert(A1, xarg); break;
    case 7: if (pred <= 0 || nK < 1) die("--brun needs --pred and --keep"); run_brun(A1, pred, eps, Ks[0], halley); break;   /* BEAM */
    case 8: if (nK < 1) die("--bcert needs --keep"); run_bcert(A1, xarg, Ks, nK); break;
    case 9: if (nK < 1) die("--bpass needs --keep"); run_bpass(A1, xarg, Ks, nK); break;
    case 10: run_low(A1, xarg); break;
    default: fprintf(stderr, "no mode given (see header of bridges_tri.c)\n"); return 2;
    }
    printf("# finished in %.1fs, peak rss %ld MB\n", now() - t0, maxrss_mb());
    return 0;
}
