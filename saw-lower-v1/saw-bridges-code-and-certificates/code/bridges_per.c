/* bridges_per.c -- Kesten lower bounds for the SAW connective constant of a PERIODIC planar lattice
 * with several vertex classes (Archimedean lattices), from irreducible bridges evaluated at a point.
 * Theory: notes/arch-lower-opus.md (matrix renewal theorem: rho(sum_{W<=Wmax} A_W(x)) >= 1 => mu >= 1/x).
 *
 * Lattice: a .lat file (src/lattices/, format of pt_lattice.c): "N C" then per class "px py deg dx dy ...";
 * vertices are the points (px + N m, py + N n); translation group N Z^2; class = position mod N.
 * Height: h(v) = HA*x + HB*y + HOFF[class(v)] (any translation-equivariant integer height; the class
 * offsets are free parameters).  Sweep: s(v) = SC*x + SD*y, with HA*SD - HB*SC != 0.
 *
 * Bridge from v_i (class i, height h0 = h(v_i)) of span W: SAW w_0 = v_i, h0 < h(w_j) <= h(w_n) = h0 + W.
 * B_W^{ij}(x) = sum over such bridges ending in class j of x^n.  We count them as SAWs in the strip
 * {h0 < h <= h0+W} plus the class-i vertices at height h0 ("S candidates"; exactly one of them is the
 * start), modulo the translation t0 (the primitive translation with h(t0) = 0, s(t0) > 0): the strip is
 * cut into blocks of one t0-period, vertices are processed in (s, h, x) order, and every walk is counted
 * once by asking that its first occupied vertex lies in block 0.
 *
 * Transfer matrix: generic vertex frontier (processed vertices with an unprocessed strip neighbour);
 * slot codes 0 FREE (deg 0), 1 BLK (cannot take an edge), 2 end of the fragment whose other end is S,
 * 3 end of the fragment whose other end is E, 4+k open fragment with both ends on the frontier (label k,
 * canonical first-appearance numbering, no planarity assumed); bits 120..123: class of E.  An edge is
 * added (weight x) when its later endpoint is processed.  A vertex whose degree becomes 1 may be closed
 * as S (S candidate, mandatory) or as E (top height, optional).  Completion = the S-fragment meets the
 * E-fragment with nothing else open.
 *
 * Rigour: all weights >= 0, operations + and * only; a pass run under FE_DOWNWARD (FE_UPWARD) is a lower
 * (upper) bound; x^2 is formed in the pass's mode.  Spans W < Wmax: lower and upper passes in lockstep,
 * tail by the block-ratio certificate f_{R+1} <= theta f_R (Lemma 4 of notes/lower-bound-opus.md);
 * top span: lower pass only.  Exact post-processing: bridges_per_post.py.
 *
 * Usage:
 *   bper LAT HA HB SC SD [--off o_0,..,o_{C-1}] MODE ...
 *   MODE: --struct WMAX           strip geometry and state counts
 *         --series WMAX NMAX      exact b_{n,W}^{ij} (uint64, n <= NMAX)
 *         --dual WMAX X           float B and dB/dx at x (no rigour)
 *         --run WMAX PRED [--eps E] [--newton K] [--starts i,j,..]   production: K Newton steps + certified pass
 *         --cert WMAX X           certified pass at the given x
 *   options: --threads T --rtol R (default 1e-13)  --selftest
 *            --topskip i,j,..  (--cert) skip the top span for these start classes: lower bound 0 (round 2)
 *            --beam K [--beamcls i,..] [--beammem M]  (--cert) beam-truncated top span (see BEAM section; 2026-11-26)
 *            --lean [--leansweeps N] [--leancap M]   (--cert, --beamval) the same top span from memory-lean tables
 *         --beamval WMAX X K1,K2,..  validation: CERT lines for W <= WMAX, BEAMLOW i W j K Plo rows per K
 *            --dbtoo  (--cert) also print float "DB i W j B dB/dx" lines at the same x (exact spans: eval_dual on the
 *                     same matrix; lean top span: lean_dual on the same tables); for a Newton step only, never
 *                     read by the checkers (2026-11-26, machine 3)
 *            --lean2 W0  (--cert) spans W0 <= W < WMAX two-sided from the lean tables (lean_cert = eval_cert
 *                     transcribed; needs S0 closed, no dropped move; 2026-11-26, machine 3)
 *            --leansave DIR / --leanload DIR  (--cert --lean) store / reuse the top-span lean tables (header and
 *                     checksum verified on load) so that another x costs the passes only
 *            --certfrom W0  (--cert) evaluate only the spans W >= W0 (split one start class into two runs)
 *            --lean2load DIR  (--lean2) a two-sided lean span reads DIR/lean_i<ci>_W<W>.bin (a top span saved by
 *                     --leansave in a run with smaller WMAX) instead of building it, if the file exists (2026-11-27)
 * Build: gcc -O2 -fopenmp -frounding-math -o bper bridges_per.c -lm
 * (Opus, 2026-10-15.)
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#else
static int omp_get_thread_num(void) { return 0; }
static int omp_get_num_threads(void) { return 1; }
static int omp_get_max_threads(void) { return 1; }
static void omp_set_num_threads(int n) { (void)n; }
#endif

typedef unsigned __int128 u128;
#define MAXC 16
#define MAXDEG 8
#define MAXSLOT 30
#define MAXF 32
#define MAXW 256
#define FREE 0
#define BLK 1
#define END 2
#define MS (-1)
#define ME (-2)

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void die(const char *m) { printf("FATAL: %s\n", m); fflush(stdout); fprintf(stderr, "FATAL: %s\n", m); exit(1); }
static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) die("out of memory"); return p; }
static void *xcalloc(size_t n, size_t s) { void *p = calloc(n ? n : 1, s); if (!p) die("out of memory"); return p; }
static void *xrealloc(void *p, size_t n) { p = realloc(p, n ? n : 1); if (!p) die("out of memory"); return p; }
#define SETROUND(m) do { fesetround(m); __asm__ volatile("" ::: "memory"); } while (0)

/* ------------------------------------------------------------------ lattice */
static int N, C;
static long PX[MAXC], PY[MAXC], DX[MAXC][MAXDEG], DY[MAXC][MAXDEG];
static int DEG[MAXC];
static int CLS[64][64];
static long HA, HB, SC, SD, HOFF[MAXC];
static double RTOL = 1e-13;

static inline long fmodl_(long a, long m) { long r = a % m; return r < 0 ? r + m : r; }
static inline long floordiv_(long a, long m) { return (a - fmodl_(a, m)) / m; }
static inline int clsxy(long x, long y) { return CLS[fmodl_(x, N)][fmodl_(y, N)]; }
static inline long hval(long x, long y) { return HA * x + HB * y + HOFF[clsxy(x, y)]; }
static inline long sval(long x, long y) { return SC * x + SD * y; }
static long gcdl(long a, long b) { a = labs(a); b = labs(b); while (b) { long t = a % b; a = b; b = t; } return a; }

static void read_lat(const char *fn) {
    FILE *f = fopen(fn, "r");
    if (!f) die("cannot open lattice file");
    if (fscanf(f, "%d %d", &N, &C) != 2 || N < 1 || N > 64 || C < 1 || C > MAXC) die("bad lattice header");
    for (int a = 0; a < 64; a++) for (int b = 0; b < 64; b++) CLS[a][b] = -1;
    for (int c = 0; c < C; c++) {
        if (fscanf(f, "%ld %ld %d", &PX[c], &PY[c], &DEG[c]) != 3 || DEG[c] > MAXDEG) die("bad class line");
        for (int k = 0; k < DEG[c]; k++) if (fscanf(f, "%ld %ld", &DX[c][k], &DY[c][k]) != 2) die("bad edge");
        if (CLS[PX[c]][PY[c]] != -1) die("duplicate class position");
        CLS[PX[c]][PY[c]] = c;
    }
    fclose(f);
    /* symmetry of the edge lists: v -> v+d must have the edge back */
    for (int c = 0; c < C; c++)
        for (int k = 0; k < DEG[c]; k++) {
            long x = PX[c] + DX[c][k], y = PY[c] + DY[c][k];
            int c2 = clsxy(x, y), ok = 0;
            if (c2 < 0) die("edge to a non-vertex");
            for (int k2 = 0; k2 < DEG[c2]; k2++) if (DX[c2][k2] == -DX[c][k] && DY[c2][k2] == -DY[c][k]) ok = 1;
            if (!ok) die("edge lists not symmetric");
        }
}

/* ------------------------------------------------------------------ strip geometry */
typedef struct {
    int n;                 /* slots */
    int g[MAXSLOT];        /* global index (relative to the block start) */
    unsigned char sc[MAXSLOT], top[MAXSLOT], cls[MAXSLOT], rem[MAXSLOT];
} Front;

typedef struct {
    int ci, W, P, D;
    long h0, t0x, t0y, S0;
    long *bx, *by, *bh, *bs; int *bc;
    int *nn, *nb;          /* nb[q*MAXDEG+k] = delta g */
    Front *F;              /* F[0..P] */
    /* per vertex p: earlier-neighbour slots in F[p], later count; map F[p+1] slot -> working index */
    int *nearly, (*early)[MAXDEG], *nlater, (*map)[MAXSLOT];
    unsigned char *vsc, *vtop, *vcls;
} Strip;

static int instrip(const Strip *st, long x, long y) {
    int c = clsxy(x, y);
    if (c < 0) return 0;
    long h = HA * x + HB * y + HOFF[c];
    return (h > st->h0 && h <= st->h0 + st->W) || (h == st->h0 && c == st->ci);
}

static const Strip *SORTST;
static int cmpv(const void *a, const void *b) {
    int i = *(const int *)a, j = *(const int *)b; const Strip *s = SORTST;
    if (s->bs[i] != s->bs[j]) return s->bs[i] < s->bs[j] ? -1 : 1;
    if (s->bh[i] != s->bh[j]) return s->bh[i] < s->bh[j] ? -1 : 1;
    if (s->bx[i] != s->bx[j]) return s->bx[i] < s->bx[j] ? -1 : 1;
    return 0;
}

static Strip *strip_build(int ci, int W) {
    Strip *st = xcalloc(1, sizeof(Strip));
    st->ci = ci; st->W = W; st->h0 = hval(PX[ci], PY[ci]);
    long g = gcdl(HA, HB);
    st->t0x = -N * (HB / g); st->t0y = N * (HA / g);
    st->S0 = sval(st->t0x, st->t0y);
    if (st->S0 < 0) { st->t0x = -st->t0x; st->t0y = -st->t0y; st->S0 = -st->S0; }
    if (st->S0 == 0) die("sweep functional vanishes on t0");
    /* enumerate vertices with s in [0,S0), h in [h0, h0+W]: invert (h - off, s) -> (x, y) */
    double det = (double)(HA * SD - HB * SC);
    if (det == 0) die("height and sweep functionals are dependent");
    long omin = 0, omax = 0;
    for (int c = 0; c < C; c++) { if (HOFF[c] < omin) omin = HOFF[c]; if (HOFF[c] > omax) omax = HOFF[c]; }
    double hs[2] = {(double)(st->h0 - omax), (double)(st->h0 + W - omin)}, ss[2] = {0.0, (double)st->S0};
    double xmn = 1e18, xmx = -1e18, ymn = 1e18, ymx = -1e18;
    for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) {
        double xx = (SD * hs[a] - HB * ss[b]) / det, yy = (-SC * hs[a] + HA * ss[b]) / det;
        if (xx < xmn) xmn = xx; if (xx > xmx) xmx = xx; if (yy < ymn) ymn = yy; if (yy > ymx) ymx = yy;
    }
    long x0 = (long)floor(xmn) - 2, x1 = (long)ceil(xmx) + 2, y0 = (long)floor(ymn) - 2, y1 = (long)ceil(ymx) + 2;
    int cap = 64, P = 0;
    long *tx = xmalloc(cap * 8), *ty = xmalloc(cap * 8);
    for (long x = x0; x <= x1; x++) for (long y = y0; y <= y1; y++) {
        if (clsxy(x, y) < 0 || !instrip(st, x, y)) continue;
        long s = sval(x, y);
        if (s < 0 || s >= st->S0) continue;
        if (P == cap) { cap *= 2; tx = xrealloc(tx, cap * 8); ty = xrealloc(ty, cap * 8); }
        tx[P] = x; ty[P] = y; P++;
    }
    if (P == 0) die("empty block");
    st->P = P;
    st->bx = xmalloc(P * 8); st->by = xmalloc(P * 8); st->bh = xmalloc(P * 8); st->bs = xmalloc(P * 8); st->bc = xmalloc(P * 4);
    int *ord = xmalloc(P * 4);
    long *ux = xmalloc(P * 8), *uy = xmalloc(P * 8), *uh = xmalloc(P * 8), *us = xmalloc(P * 8);
    for (int q = 0; q < P; q++) { ord[q] = q; ux[q] = tx[q]; uy[q] = ty[q]; uh[q] = hval(tx[q], ty[q]); us[q] = sval(tx[q], ty[q]); }
    Strip tmp = *st; tmp.bx = ux; tmp.bh = uh; tmp.bs = us; SORTST = &tmp;
    qsort(ord, P, sizeof(int), cmpv);
    for (int q = 0; q < P; q++) {
        int o = ord[q];
        st->bx[q] = ux[o]; st->by[q] = uy[o]; st->bh[q] = uh[o]; st->bs[q] = us[o]; st->bc[q] = clsxy(ux[o], uy[o]);
    }
    for (int q = 1; q < P; q++) if (st->bs[q] == st->bs[q - 1] && st->bh[q] == st->bh[q - 1] && st->bx[q] == st->bx[q - 1]) die("duplicate vertex");
    free(ord); free(ux); free(uy); free(uh); free(us); free(tx); free(ty);
    /* neighbours */
    st->nn = xcalloc(P, 4); st->nb = xcalloc((size_t)P * MAXDEG, 4);
    int D = 0;
    for (int q = 0; q < P; q++) {
        int c = st->bc[q];
        for (int k = 0; k < DEG[c]; k++) {
            long wx = st->bx[q] + DX[c][k], wy = st->by[q] + DY[c][k];
            if (!instrip(st, wx, wy)) continue;
            long r = floordiv_(sval(wx, wy), st->S0);
            long bx = wx - r * st->t0x, by = wy - r * st->t0y;
            int q2 = -1;
            for (int t = 0; t < P; t++) if (st->bx[t] == bx && st->by[t] == by) { q2 = t; break; }
            if (q2 < 0) die("neighbour not found in block");
            long dg = r * P + q2 - q;
            if (dg == 0) die("self loop");
            st->nb[q * MAXDEG + st->nn[q]++] = (int)dg;
            if (labs(dg) > D) D = (int)labs(dg);
        }
    }
    st->D = D;
    /* frontiers */
    st->F = xcalloc(P + 1, sizeof(Front));
    for (int p = 0; p <= P; p++) {
        Front *F = &st->F[p];
        for (int gg = p - D; gg < p; gg++) {
            int q = (int)fmodl_(gg, P), rem = 0;
            for (int k = 0; k < st->nn[q]; k++) if (gg + st->nb[q * MAXDEG + k] >= p) rem++;
            if (!rem) continue;
            if (F->n == MAXSLOT) die("frontier too large (MAXSLOT)");
            F->g[F->n] = gg; F->sc[F->n] = st->bh[q] == st->h0; F->top[F->n] = st->bh[q] == st->h0 + W;
            F->cls[F->n] = (unsigned char)st->bc[q]; F->rem[F->n] = (unsigned char)rem; F->n++;
        }
    }
    if (st->F[P].n != st->F[0].n) die("frontier not periodic");
    for (int j = 0; j < st->F[0].n; j++) if (st->F[P].g[j] != st->F[0].g[j] + P || st->F[P].rem[j] != st->F[0].rem[j]) die("frontier not periodic");
    st->nearly = xcalloc(P, 4); st->early = xcalloc(P, sizeof(*st->early)); st->nlater = xcalloc(P, 4);
    st->map = xcalloc(P, sizeof(*st->map));
    st->vsc = xcalloc(P, 1); st->vtop = xcalloc(P, 1); st->vcls = xcalloc(P, 1);
    for (int p = 0; p < P; p++) {
        const Front *F = &st->F[p], *G = &st->F[p + 1];
        st->vsc[p] = st->bh[p] == st->h0; st->vtop[p] = st->bh[p] == st->h0 + W; st->vcls[p] = (unsigned char)st->bc[p];
        for (int k = 0; k < st->nn[p]; k++) {
            int dg = st->nb[p * MAXDEG + k];
            if (dg > 0) { st->nlater[p]++; continue; }
            int j = -1;
            for (int t = 0; t < F->n; t++) if (F->g[t] == p + dg) j = t;
            if (j < 0) die("earlier neighbour not on the frontier");
            st->early[p][st->nearly[p]++] = j;
        }
        for (int t = 0; t < G->n; t++) {
            if (G->g[t] == p) { st->map[p][t] = F->n; continue; }
            int j = -1;
            for (int u = 0; u < F->n; u++) if (F->g[u] == G->g[t]) j = u;
            if (j < 0) die("frontier slot appears from nowhere");
            st->map[p][t] = j;
        }
    }
    return st;
}

static void strip_free(Strip *st) {
    free(st->bx); free(st->by); free(st->bh); free(st->bs); free(st->bc); free(st->nn); free(st->nb); free(st->F);
    free(st->nearly); free(st->early); free(st->nlater); free(st->map); free(st->vsc); free(st->vtop); free(st->vcls);
    free(st);
}

static int maxslots(const Strip *st) { int m = 0; for (int p = 0; p <= st->P; p++) if (st->F[p].n > m) m = st->F[p].n; return m; }

/* ------------------------------------------------------------------ transitions */
static inline int KGET(u128 k, int j) { return (int)((k >> (4 * j)) & 15u); }
#define KECLS(k) ((int)(((k) >> 120) & 15u))

typedef struct { int type[MAXSLOT + 1], fr[MAXSLOT + 1], fe[MAXF][2], alive[MAXF], nf, ecls; } Work;
typedef struct { u128 key; int e, comp, j; } Out;

static int other_end(const Work *w, int f, int a) { return w->fe[f][0] == a ? w->fe[f][1] : w->fe[f][0]; }
static void set_end(Work *w, int f, int a, int b) { if (w->fe[f][0] == a) w->fe[f][0] = b; else w->fe[f][1] = b; }

/* add the path edge a-b (a, b working indices, neither BLK); newly[] marks vertices whose degree is now 1
   and was 0 before this step; returns 0 if a cycle would close */
static int add_edge(Work *w, int a, int b, int *newly) {
    int ta = w->type[a], tb = w->type[b];
    if (ta == FREE && tb == FREE) {
        int f = w->nf++;
        if (f >= MAXF) die("MAXF");
        w->fe[f][0] = a; w->fe[f][1] = b; w->alive[f] = 1;
        w->type[a] = w->type[b] = END; w->fr[a] = w->fr[b] = f; newly[a] = newly[b] = 1;
    } else if (ta == FREE || tb == FREE) {
        if (ta != FREE) { int t = a; a = b; b = t; }      /* a FREE, b END */
        int f = w->fr[b];
        set_end(w, f, b, a);
        w->type[b] = BLK; newly[b] = 0;
        w->type[a] = END; w->fr[a] = f; newly[a] = 1;
    } else {
        int f = w->fr[a], g = w->fr[b];
        if (f == g) return 0;
        int oa = other_end(w, f, a), ob = other_end(w, g, b);
        w->fe[f][0] = oa; w->fe[f][1] = ob; w->alive[g] = 0;
        if (ob >= 0) w->fr[ob] = f;
        w->type[a] = w->type[b] = BLK; newly[a] = newly[b] = 0;
    }
    return 1;
}

/* all transitions from key at stage p (vertex p) */
static int gen(const Strip *st, int p, u128 key, Out *out) {
    const Front *F = &st->F[p], *G = &st->F[p + 1];
    int n = F->n, no = 0;
    Work w0;
    memset(&w0, 0, sizeof w0);
    int lab2f[16];
    for (int i = 0; i < 16; i++) lab2f[i] = -1;
    w0.ecls = KECLS(key);
    for (int j = 0; j < n; j++) {
        int c = KGET(key, j);
        if (c == 0) w0.type[j] = FREE;
        else if (c == 1) w0.type[j] = BLK;
        else {
            w0.type[j] = END;
            if (c == 2 || c == 3) {
                int f = w0.nf++;
                w0.fe[f][0] = j; w0.fe[f][1] = c == 2 ? MS : ME; w0.alive[f] = 1; w0.fr[j] = f;
            } else if (lab2f[c - 4] < 0) {
                int f = w0.nf++;
                w0.fe[f][0] = j; w0.fe[f][1] = -9; w0.alive[f] = 1; w0.fr[j] = f; lab2f[c - 4] = f;
            } else {
                int f = lab2f[c - 4];
                if (w0.fe[f][1] != -9) die("label used three times");
                w0.fe[f][1] = j; w0.fr[j] = f;
            }
        }
    }
    for (int f = 0; f < w0.nf; f++) if (w0.fe[f][1] == -9) die("unpaired label");
    w0.type[n] = FREE;
    int vsc = st->vsc[p], vtop = st->vtop[p], cap = vsc ? 1 : 2;
    int el[MAXDEG], ne = 0;
    for (int k = 0; k < st->nearly[p]; k++) if (w0.type[st->early[p][k]] != BLK) el[ne++] = st->early[p][k];
    /* subsets Q of el with |Q| <= cap */
    int nsub = 0, sub[64][2], subn[64];
    subn[nsub] = 0; nsub++;
    for (int a = 0; a < ne; a++) { sub[nsub][0] = el[a]; subn[nsub] = 1; nsub++; }
    if (cap == 2) for (int a = 0; a < ne; a++) for (int b = a + 1; b < ne; b++) { sub[nsub][0] = el[a]; sub[nsub][1] = el[b]; subn[nsub] = 2; nsub++; }
    for (int si = 0; si < nsub; si++) {
        Work w = w0;
        int newly[MAXSLOT + 1];
        memset(newly, 0, sizeof newly);
        int ok = 1;
        for (int t = 0; t < subn[si] && ok; t++) ok = add_edge(&w, n, sub[si][t], newly);
        if (!ok) continue;
        int nl[4], nnl = 0;
        for (int j = 0; j <= n; j++) if (newly[j]) { if (nnl == 4) die("too many new ends"); nl[nnl++] = j; }
        /* options per new end: 0 open, 1 close S, 2 close E */
        int opt[4][2], nopt[4];
        for (int t = 0; t < nnl; t++) {
            int j = nl[t], sc = j == n ? vsc : F->sc[j], tp = j == n ? vtop : F->top[j];
            if (sc) { opt[t][0] = 1; nopt[t] = 1; }
            else if (tp) { opt[t][0] = 0; opt[t][1] = 2; nopt[t] = 2; }
            else { opt[t][0] = 0; nopt[t] = 1; }
        }
        int ncomb = 1;
        for (int t = 0; t < nnl; t++) ncomb *= nopt[t];
        for (int cb = 0; cb < ncomb; cb++) {
            Work z = w;
            int cc = cb, bad = 0;
            for (int t = 0; t < nnl; t++) {
                int o = opt[t][cc % nopt[t]]; cc /= nopt[t];
                if (o == 0) continue;
                int j = nl[t], f = z.fr[j];
                set_end(&z, f, j, o == 1 ? MS : ME);
                z.type[j] = BLK;
                if (o == 2) z.ecls = j == n ? st->vcls[p] : F->cls[j];
            }
            int nS = 0, nE = 0, nalive = 0, done = 0;
            for (int f = 0; f < z.nf; f++) {
                if (!z.alive[f]) continue;
                nalive++;
                for (int e = 0; e < 2; e++) { nS += z.fe[f][e] == MS; nE += z.fe[f][e] == ME; }
                if (z.fe[f][0] < 0 && z.fe[f][1] < 0) {
                    if (z.fe[f][0] + z.fe[f][1] != MS + ME) bad = 1;   /* S-S or E-E */
                    else done = 1;
                }
            }
            if (bad || nS > 1 || nE > 1) continue;
            if (done) {
                if (nalive != 1) continue;
                out[no].key = 0; out[no].e = subn[si]; out[no].comp = 1; out[no].j = z.ecls; no++;
                continue;
            }
            /* finalisation: working vertices leaving the frontier must not be open ends */
            int keep[MAXSLOT + 1];
            memset(keep, 0, sizeof keep);
            for (int t = 0; t < G->n; t++) keep[st->map[p][t]] = 1;
            for (int j = 0; j <= n; j++) if (!keep[j] && z.type[j] == END) bad = 1;
            if (bad) continue;
            /* encode */
            u128 k = 0;
            int f2l[MAXF], nl2 = 0, anyend = 0;
            for (int f = 0; f < MAXF; f++) f2l[f] = -1;
            for (int t = 0; t < G->n; t++) {
                int o = st->map[p][t], code;
                if (z.type[o] == FREE) {
                    int rem = G->rem[t], useful;
                    if (G->sc[t]) useful = !nS && rem >= 1;
                    else if (G->top[t]) useful = rem >= 2 || (!nE && rem >= 1);
                    else useful = rem >= 2;
                    code = useful ? 0 : 1;
                } else if (z.type[o] == BLK) code = 1;
                else {
                    int f = z.fr[o], oe = other_end(&z, f, o);
                    anyend = 1;
                    if (oe == MS) code = 2;
                    else if (oe == ME) code = 3;
                    else {
                        if (f2l[f] < 0) { f2l[f] = nl2++; if (nl2 > 12) die("too many open fragments"); }
                        code = 4 + f2l[f];
                    }
                }
                k |= (u128)code << (4 * t);
            }
            if (nE) k |= (u128)z.ecls << 120;
            if (p == st->P - 1 && !anyend) continue;   /* walk must have started in block 0 */
            out[no].key = k; out[no].e = subn[si]; out[no].comp = 0; out[no].j = 0; no++;
        }
    }
    return no;
}

/* ------------------------------------------------------------------ state sets */
typedef struct { uint32_t n, cap; u128 *keys; uint32_t *tab; int bits; } Set;
static inline uint64_t hk(u128 k) {
    uint64_t a = (uint64_t)k, b = (uint64_t)(k >> 64);
    uint64_t h = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL;
    h ^= h >> 31; h *= 0x94D049BB133111EBULL; h ^= h >> 29;
    return h;
}
static void set_init(Set *s) { s->n = 0; s->cap = 256; s->keys = xmalloc(256 * 16); s->bits = 10; s->tab = xcalloc((size_t)1 << 10, 4); }
static void set_free(Set *s) { free(s->keys); free(s->tab); }
static void set_rehash(Set *s, int bits) {
    free(s->tab); s->bits = bits; s->tab = xcalloc((size_t)1 << bits, 4);
    uint64_t m = ((uint64_t)1 << bits) - 1;
    for (uint32_t i = 0; i < s->n; i++) { uint64_t h = hk(s->keys[i]) & m; while (s->tab[h]) h = (h + 1) & m; s->tab[h] = i + 1; }
}
static int64_t set_find(const Set *s, u128 k) {
    uint64_t m = ((uint64_t)1 << s->bits) - 1, h = hk(k) & m;
    while (s->tab[h]) { if (s->keys[s->tab[h] - 1] == k) return s->tab[h] - 1; h = (h + 1) & m; }
    return -1;
}
static int set_insert(Set *s, u128 k) {   /* 1 if new */
    if (set_find(s, k) >= 0) return 0;
    if (s->n == s->cap) { s->cap *= 2; s->keys = xrealloc(s->keys, (size_t)s->cap * 16); }
    s->keys[s->n++] = k;
    if ((uint64_t)s->n * 2 > ((uint64_t)1 << s->bits)) set_rehash(s, s->bits + 1);
    else { uint64_t m = ((uint64_t)1 << s->bits) - 1, h = hk(k) & m; while (s->tab[h]) h = (h + 1) & m; s->tab[h] = s->n; }
    return 1;
}

/* pull CSR for stage p: targets in stage p+1 (stage 0 for p = P-1) */
typedef struct {
    uint32_t nin, nout; uint64_t nedge, ncomp;
    uint32_t *off; uint32_t *src; unsigned char *ex;   /* edges into target t: off[t]..off[t+1] */
    uint32_t *csrc; unsigned char *cex, *cj;          /* completions */
} Stage;
typedef struct { Strip *st; int P; Set *S; Stage *sg; uint32_t init; uint64_t nstates, nedges; } TM;
typedef struct { uint64_t n, cap; uint32_t *s, *t; unsigned char *e; } EBuf;

static int64_t set_insert_idx(Set *s, u128 k) { set_insert(s, k); return set_find(s, k); }

static TM *tm_build(int ci, int W) {
    TM *tm = xcalloc(1, sizeof(TM));
    Strip *st = strip_build(ci, W);
    tm->st = st; int P = tm->P = st->P;
    tm->S = xcalloc(P, sizeof(Set));
    for (int p = 0; p < P; p++) set_init(&tm->S[p]);
    /* initial state: no edge has been added before block 0, so every frontier vertex has degree 0
       (FREE, or BLK if it can never usefully take an edge) */
    u128 k0 = 0;
    for (int j = 0; j < st->F[0].n; j++) {
        const Front *F = &st->F[0];
        int useful = F->sc[j] ? F->rem[j] >= 1 : F->top[j] ? F->rem[j] >= 1 : F->rem[j] >= 2;
        if (!useful) k0 |= (u128)1 << (4 * j);
    }
    set_insert(&tm->S[0], k0); tm->init = 0;
    tm->sg = xcalloc(P, sizeof(Stage));
    EBuf *eb = xcalloc(P, sizeof(EBuf));
    uint64_t *ccap = xcalloc(P, 8);
    for (int p = 0; p < P; p++) {
        eb[p].cap = 1024; eb[p].s = xmalloc(1024 * 4); eb[p].t = xmalloc(1024 * 4); eb[p].e = xmalloc(1024);
        ccap[p] = 256; tm->sg[p].csrc = xmalloc(256 * 4); tm->sg[p].cex = xmalloc(256); tm->sg[p].cj = xmalloc(256);
    }
    uint32_t *done = xcalloc(P, 4);
    Out *out = xmalloc(4096 * sizeof(Out));
    /* single-pass closure: every state is expanded exactly once and its transitions recorded */
    for (int changed = 1; changed;) {
        changed = 0;
        for (int p = 0; p < P; p++) {
            Set *A = &tm->S[p], *B = &tm->S[(p + 1) % P];
            Stage *sg = &tm->sg[p]; EBuf *E = &eb[p];
            for (; done[p] < A->n; done[p]++) {
                uint32_t i = done[p];
                int no = gen(st, p, A->keys[i], out);
                changed = 1;
                for (int t = 0; t < no; t++) {
                    if (out[t].comp) {
                        if (sg->ncomp == ccap[p]) { ccap[p] *= 2; sg->csrc = xrealloc(sg->csrc, ccap[p] * 4); sg->cex = xrealloc(sg->cex, ccap[p]); sg->cj = xrealloc(sg->cj, ccap[p]); }
                        sg->csrc[sg->ncomp] = i; sg->cex[sg->ncomp] = (unsigned char)out[t].e; sg->cj[sg->ncomp] = (unsigned char)out[t].j; sg->ncomp++;
                    } else {
                        int64_t d = set_insert_idx(B, out[t].key);
                        if (d > 0x7fffffff) die("too many states");
                        if (E->n == E->cap) { E->cap *= 2; E->s = xrealloc(E->s, E->cap * 4); E->t = xrealloc(E->t, E->cap * 4); E->e = xrealloc(E->e, E->cap); }
                        E->s[E->n] = i; E->t[E->n] = (uint32_t)d; E->e[E->n] = (unsigned char)out[t].e; E->n++;
                    }
                }
            }
        }
    }
    free(done); free(out); free(ccap);
    for (int p = 0; p < P; p++) { free(tm->S[p].tab); tm->S[p].tab = NULL; free(tm->S[p].keys); tm->S[p].keys = NULL; }
    for (int p = 0; p < P; p++) {
        Stage *sg = &tm->sg[p]; EBuf *E = &eb[p];
        sg->nin = tm->S[p].n; sg->nout = tm->S[(p + 1) % P].n;
        uint64_t ne = E->n;
        if (ne >= 0xffffffffULL) die("too many edges in a stage");
        sg->nedge = ne;
        sg->off = xcalloc((size_t)sg->nout + 1, 4); sg->src = xmalloc(ne * 4 + 4); sg->ex = xmalloc(ne + 1);
        for (uint64_t e = 0; e < ne; e++) sg->off[E->t[e] + 1]++;
        for (uint32_t t = 0; t < sg->nout; t++) sg->off[t + 1] += sg->off[t];
        uint32_t *pos = xmalloc(((size_t)sg->nout + 1) * 4);
        memcpy(pos, sg->off, ((size_t)sg->nout + 1) * 4);
        for (uint64_t e = 0; e < ne; e++) { uint32_t q = pos[E->t[e]]++; sg->src[q] = E->s[e]; sg->ex[q] = E->e[e]; }
        free(pos); free(E->s); free(E->t); free(E->e);
        tm->nstates += sg->nin; tm->nedges += ne;
    }
    free(eb);
    return tm;
}
static void tm_free(TM *tm) {
    for (int p = 0; p < tm->P; p++) {
        Stage *s = &tm->sg[p];
        free(s->off); free(s->src); free(s->ex); free(s->csrc); free(s->cex); free(s->cj);
    }
    free(tm->sg); free(tm->S); strip_free(tm->st); free(tm);
}
static uint32_t tm_maxsize(const TM *tm) { uint32_t m = 0; for (int p = 0; p < tm->P; p++) if (tm->S[p].n > m) m = tm->S[p].n; return m; }

/* ------------------------------------------------------------------ kernels */
static uint32_t PARMIN = 4096;   /* stages with fewer target states run single-threaded (0 in the self-test) */
/* fout = sum w[e] fin[src]; comp[j] += w[e] fin[src]; all in rounding mode rmode */
static void k_pass(const Stage *s, const double *fin, double *fout, double x, int rmode, double *comp) {
#pragma omp parallel if (s->nout > PARMIN)
    {
        SETROUND(rmode);
        double w[3]; w[0] = 1.0; w[1] = x; w[2] = x * x;
#pragma omp for schedule(dynamic, 256)
        for (int64_t t = 0; t < (int64_t)s->nout; t++) {
            double acc = 0.0;
            for (uint32_t e = s->off[t]; e < s->off[t + 1]; e++) acc += w[s->ex[e]] * fin[s->src[e]];
            fout[t] = acc;
        }
#pragma omp single
        {
            for (uint64_t c = 0; c < s->ncomp; c++) comp[s->cj[c]] += w[s->cex[c]] * fin[s->csrc[c]];
        }
        SETROUND(FE_TONEAREST);
    }
}
/* dual numbers (f, f'), round to nearest: (x^e f)' = x^e f' + e x^(e-1) f */
static void k_dual(const Stage *s, const double *f, const double *df, double *g, double *dg, double x, double *comp, double *dcomp) {
    double w[3] = {1.0, x, x * x}, dw[3] = {0.0, 1.0, 2.0 * x};
#pragma omp parallel for schedule(dynamic, 256) if (s->nout > PARMIN)
    for (int64_t t = 0; t < (int64_t)s->nout; t++) {
        double a = 0.0, da = 0.0;
        for (uint32_t e = s->off[t]; e < s->off[t + 1]; e++) { uint32_t i = s->src[e]; int o = s->ex[e]; a += w[o] * f[i]; da += w[o] * df[i] + dw[o] * f[i]; }
        g[t] = a; dg[t] = da;
    }
    for (uint64_t c = 0; c < s->ncomp; c++) { uint32_t i = s->csrc[c]; int o = s->cex[c]; comp[s->cj[c]] += w[o] * f[i]; dcomp[s->cj[c]] += w[o] * df[i] + dw[o] * f[i]; }
}

#define MAXROWS 20000
typedef struct { double Plo[MAXC], Phi[MAXC], chi[MAXC], theta; int rows, certified; } Res;

/* certified lockstep lower/upper pass with the block-ratio tail certificate */
static Res eval_cert(const TM *tm, double x, int full) {
    Res r; memset(&r, 0, sizeof r);
    int P = tm->P; uint32_t M = tm_maxsize(tm);
    double *lo = xcalloc(M, 8), *hi = xcalloc(M, 8), *lo2 = xcalloc(M, 8), *hi2 = xcalloc(M, 8);
    double *plo = xcalloc(tm->S[0].n, 8);
    lo[tm->init] = hi[tm->init] = 1.0;
    double slo[MAXC] = {0}, shi[MAXC] = {0}, lastsum = -1;
    int stable = 0;
    for (int row = 0; row < MAXROWS; row++) {
        memcpy(plo, lo, tm->S[0].n * 8);
        double clo[MAXC] = {0}, chi[MAXC] = {0};
        for (int p = 0; p < P; p++) {
            k_pass(&tm->sg[p], lo, lo2, x, FE_DOWNWARD, clo);
            if (full) k_pass(&tm->sg[p], hi, hi2, x, FE_UPWARD, chi);
            double *t = lo; lo = lo2; lo2 = t; t = hi; hi = hi2; hi2 = t;
        }
        SETROUND(FE_DOWNWARD); for (int j = 0; j < C; j++) slo[j] += clo[j];
        SETROUND(FE_UPWARD); for (int j = 0; j < C; j++) shi[j] += chi[j];
        SETROUND(FE_TONEAREST);
        r.rows = row + 1;
        double tot = 0; for (int j = 0; j < C; j++) tot += slo[j];
        if (!full) {   /* lower bound only: stop when the partial sum has stalled */
            if (tot > 0 && lastsum >= 0 && tot - lastsum <= RTOL * 1e-2 * tot) { if (++stable >= 3) break; } else stable = 0;
            if (tot == 0 && row >= 200) break;   /* any truncation is a valid lower bound */
            lastsum = tot;
            continue;
        }
        if (row < 1) continue;   /* (tot may be 0: no completions; then chi = 0 and the tail is 0) */
        /* theta = max hi_{R+1}/plo_R (upward) */
        double th = 0; int bad = 0;
        SETROUND(FE_UPWARD);
        for (uint32_t i = 0; i < tm->S[0].n; i++) if (hi[i] > 0) { if (plo[i] > 0) { double q = hi[i] / plo[i]; if (q > th) th = q; } else bad = 1; }
        double tl[MAXC], tmax = 0;
        if (!bad && th < 1) for (int j = 0; j < C; j++) { tl[j] = chi[j] * th / (1.0 - th); if (tl[j] > RTOL * slo[j] && tl[j] > tmax) tmax = tl[j]; }
        SETROUND(FE_TONEAREST);
        if (!bad && th < 1 && tmax == 0) {
            r.theta = th; r.certified = 1;
            for (int j = 0; j < C; j++) r.chi[j] = chi[j];
            break;
        }
    }
    for (int j = 0; j < C; j++) { r.Plo[j] = slo[j]; r.Phi[j] = shi[j]; }
    free(lo); free(hi); free(lo2); free(hi2); free(plo);
    return r;
}

static void eval_dual(const TM *tm, double x, double *B, double *dB) {
    int P = tm->P; uint32_t M = tm_maxsize(tm);
    double *f = xcalloc(M, 8), *df = xcalloc(M, 8), *g = xcalloc(M, 8), *dg = xcalloc(M, 8);
    f[tm->init] = 1.0;
    for (int j = 0; j < C; j++) B[j] = dB[j] = 0;
    double last = -1; int stable = 0;
    for (int row = 0; row < MAXROWS; row++) {
        for (int p = 0; p < P; p++) {
            k_dual(&tm->sg[p], f, df, g, dg, x, B, dB);
            double *t = f; f = g; g = t; t = df; df = dg; dg = t;
        }
        double tot = 0; for (int j = 0; j < C; j++) tot += B[j];
        if (tot > 0 && last >= 0 && tot - last <= 1e-16 * tot) { if (++stable >= 3) break; } else stable = 0;
        if (tot == 0 && row >= 200) break;
        last = tot;
    }
    free(f); free(df); free(g); free(dg);
}

/* ------------------------------------------------------------------ matrix renewal (float) */
static int STARTS[MAXC], NSTART;   /* start classes used (default all) */
/* --topskip i,j,..: do not evaluate the top span W = Wmax for these start classes (round 2, 2026-11-26).
   Rigorous because B_Wmax enters A_Wmax = B_Wmax - sum A B only from below and B_Wmax >= 0. */
static int TOPSKIP[MAXC];
/* optional lattice involution sigma(v) = R v (integer matrix, R^2 = I) that maps the graph to itself and
   preserves the height up to a constant; then B_W^{sigma(i) sigma(j)} = B_W^{ij} (bridges from v_i are
   mapped bijectively onto bridges from sigma(v_i), a class-sigma(i) vertex, i.e. onto translates of
   bridges from v_{sigma(i)}).  Only one start class per sigma-orbit is computed. */
static int SYM = 0, SIG[MAXC];
static long SR[2][2];
static void sym_setup(void) {
    long a = SR[0][0], b = SR[0][1], c = SR[1][0], d = SR[1][1];
    if (a * a + b * c != 1 || a * b + b * d != 0 || c * a + d * c != 0 || c * b + d * d != 1) die("sym: R^2 != I");
    if (HA * a + HB * c != HA || HA * b + HB * d != HB) die("sym: R does not preserve the height functional");
    long kappa = 0;
    for (int k = 0; k < C; k++) {
        long x = a * PX[k] + b * PY[k], y = c * PX[k] + d * PY[k];
        int k2 = clsxy(x, y);
        if (k2 < 0) die("sym: image of a vertex is not a vertex");
        SIG[k] = k2;
        long dk = HOFF[k2] - HOFF[k];
        if (k == 0) kappa = dk; else if (dk != kappa) die("sym: offsets not preserved up to a constant");
        if (DEG[k2] != DEG[k]) die("sym: degree mismatch");
        for (int e = 0; e < DEG[k]; e++) {
            long ex = a * DX[k][e] + b * DY[k][e], ey = c * DX[k][e] + d * DY[k][e];
            int ok = 0;
            for (int f = 0; f < DEG[k2]; f++) if (DX[k2][f] == ex && DY[k2][f] == ey) ok = 1;
            if (!ok) die("sym: edge not mapped to an edge");
        }
    }
    for (int k = 0; k < C; k++) if (SIG[SIG[k]] != k) die("sym: not an involution on classes");
    printf("# symmetry R = [[%ld,%ld],[%ld,%ld]] verified; class map:", a, b, c, d);
    for (int k = 0; k < C; k++) printf(" %d->%d", k, SIG[k]);
    printf("\n");
}
static int sym_skip(int i) { return SYM && SIG[i] < i; }
static double Bf[MAXW + 1][MAXC][MAXC], dBf[MAXW + 1][MAXC][MAXC];

/* rho of At = sum_{W<=Wmax} A_W and d rho/dx, A_W = B_W - sum A_W' B_{W-W'} (restricted to STARTS) */
static void renewal_float(int Wmax, double *rho, double *drho) {
    static double A[MAXW + 1][MAXC][MAXC], dA[MAXW + 1][MAXC][MAXC];
    double At[MAXC][MAXC], dAt[MAXC][MAXC];
    memset(At, 0, sizeof At); memset(dAt, 0, sizeof dAt);
    for (int W = 1; W <= Wmax; W++)
        for (int a = 0; a < NSTART; a++) for (int b = 0; b < NSTART; b++) {
            int i = STARTS[a], j = STARTS[b];
            double v = Bf[W][i][j], dv = dBf[W][i][j];
            for (int W1 = 1; W1 < W; W1++) for (int c = 0; c < NSTART; c++) {
                int k = STARTS[c];
                v -= A[W1][i][k] * Bf[W - W1][k][j];
                dv -= dA[W1][i][k] * Bf[W - W1][k][j] + A[W1][i][k] * dBf[W - W1][k][j];
            }
            A[W][i][j] = v; dA[W][i][j] = dv;
            At[a][b] += v; dAt[a][b] += dv;
        }
    /* Perron vectors by power iteration (shifted) */
    int n = NSTART;
    double u[MAXC], v[MAXC], t[MAXC], lam = 0;
    for (int a = 0; a < n; a++) u[a] = v[a] = 1.0;
    for (int it = 0; it < 20000; it++) {
        double s = 0;
        for (int a = 0; a < n; a++) { t[a] = v[a]; for (int b = 0; b < n; b++) t[a] += At[a][b] * v[b]; s += t[a]; }
        for (int a = 0; a < n; a++) v[a] = t[a] / s;
        s = 0;
        for (int a = 0; a < n; a++) { t[a] = u[a]; for (int b = 0; b < n; b++) t[a] += At[b][a] * u[b]; s += t[a]; }
        for (int a = 0; a < n; a++) u[a] = t[a] / s;
    }
    double num = 0, den = 0, dn = 0;
    for (int a = 0; a < n; a++) {
        double Av = 0, dAv = 0;
        for (int b = 0; b < n; b++) { Av += At[a][b] * v[b]; dAv += dAt[a][b] * v[b]; }
        num += u[a] * Av; den += u[a] * v[a]; dn += u[a] * dAv;
    }
    lam = num / den;
    *rho = lam; *drho = dn / den;
}

/* ------------------------------------------------------------------ drivers */
static int has_top(int ci, int W) {   /* is there a vertex at height h0+W at all? (cheap test) */
    long h0 = hval(PX[ci], PY[ci]);
    for (int c = 0; c < C; c++) {
        long d = h0 + W - HOFF[c] - (HA * PX[c] + HB * PY[c]);
        long g = gcdl(HA * N, HB * N);
        if (d % g == 0) return 1;
    }
    return 0;
}

static int WMIN = 1;
static void run_struct(int Wmax) {
    for (int a = 0; a < NSTART; a++) for (int W = WMIN; W <= Wmax; W++) {
        int i = STARTS[a];
        if (!has_top(i, W)) continue;
        double t0 = now();
        TM *tm = tm_build(i, W);
        printf("STRUCT i=%d W=%d P=%d D=%d slots=%d states=%llu maxstage=%u edges=%llu (%.2fs)\n", i, W, tm->P, tm->st->D,
               maxslots(tm->st), (unsigned long long)tm->nstates, tm_maxsize(tm), (unsigned long long)tm->nedges, now() - t0);
        fflush(stdout);
        tm_free(tm);
    }
}

static void run_series(int Wmax, int NMAX) {
    for (int a = 0; a < NSTART; a++) for (int W = 1; W <= Wmax; W++) {
        int i = STARTS[a];
        if (!has_top(i, W)) continue;
        TM *tm = tm_build(i, W);
        int P = tm->P, L = NMAX + 1; uint32_t M = tm_maxsize(tm);
        uint64_t *f = xcalloc((size_t)M * L, 8), *g = xcalloc((size_t)M * L, 8);
        uint64_t cnt[MAXC][64]; memset(cnt, 0, sizeof cnt);
        if (L > 64) die("NMAX too large");
        f[(size_t)tm->init * L] = 1;
        for (int row = 0; row < 100000; row++) {
            int any = 0;
            for (int p = 0; p < P; p++) {
                const Stage *s = &tm->sg[p];
                memset(g, 0, (size_t)s->nout * L * 8);
                for (uint32_t t = 0; t < s->nout; t++)
                    for (uint32_t e = s->off[t]; e < s->off[t + 1]; e++) {
                        int o = s->ex[e]; uint64_t *src = f + (size_t)s->src[e] * L, *dst = g + (size_t)t * L;
                        for (int n = 0; n + o < L; n++) dst[n + o] += src[n];
                    }
                for (uint64_t c = 0; c < s->ncomp; c++) {
                    int o = s->cex[c]; uint64_t *src = f + (size_t)s->csrc[c] * L;
                    for (int n = 0; n + o < L; n++) cnt[s->cj[c]][n + o] += src[n];
                }
                uint64_t *t = f; f = g; g = t;
                for (size_t z = 0; z < (size_t)s->nout * L; z++) if (f[z]) { any = 1; break; }
            }
            if (!any) break;
        }
        for (int j = 0; j < C; j++) {
            int nz = 0; for (int n = 0; n < L; n++) nz |= cnt[j][n] != 0;
            if (!nz) continue;
            printf("SER %d %d %d", i, W, j);
            for (int n = 0; n < L; n++) printf(" %llu", (unsigned long long)cnt[j][n]);
            printf("\n");
        }
        fflush(stdout);
        free(f); free(g); tm_free(tm);
    }
}

static void dual_all(int Wmax, double x, int verbose) {
    memset(Bf, 0, sizeof Bf); memset(dBf, 0, sizeof dBf);
    for (int a = 0; a < NSTART; a++) for (int W = 1; W <= Wmax; W++) {
        int i = STARTS[a];
        if (!has_top(i, W) || sym_skip(i)) continue;
        double t0 = now();
        TM *tm = tm_build(i, W);
        double B[MAXC], dB[MAXC];
        eval_dual(tm, x, B, dB);
        for (int j = 0; j < C; j++) {
            Bf[W][i][j] = B[j]; dBf[W][i][j] = dB[j];
            if (B[j] != 0) printf("DB %d %d %d %.17g %.17g\n", i, W, j, B[j], dB[j]);
            if (SYM && SIG[i] != i) {
                Bf[W][SIG[i]][SIG[j]] = B[j]; dBf[W][SIG[i]][SIG[j]] = dB[j];
                if (B[j] != 0) printf("DB %d %d %d %.17g %.17g\n", SIG[i], W, SIG[j], B[j], dB[j]);
            }
        }
        if (verbose) {
            printf("DUAL %d %d states=%llu edges=%llu (%.1fs)", i, W, (unsigned long long)tm->nstates, (unsigned long long)tm->nedges, now() - t0);
            for (int j = 0; j < C; j++) if (B[j] != 0) printf(" j%d:%.12g", j, B[j]);
            printf("\n"); fflush(stdout);
        }
        tm_free(tm);
    }
}

/* ================================================================== BEAM (2026-11-26, Claude): beam-truncated top span
 * --beam K [--beamcls i,j,..] [--beammem M]   (with --cert): the top span W = Wmax of the listed start classes
 * (default: all) is evaluated by a beam-truncated row iteration instead of the full transfer matrix;
 * --beamval WMAX X K1,K2,..: validation (CERT lines for every W <= WMAX, then BEAMLOW lines at every K).
 * Theory: Lemma B of notes/entry-draft-beam.md (refereed in Entry 30), applied per start class i to the strip
 * transfer matrix of this file; the multi-class statement is in notes/kagome-beam-2026-11-claude.md, Section 1.
 *   States are generated on the fly with gen() (the same transitions as tm_build) and memoised: stage p keeps a
 *   hash table of the states met so far and, for every state that has ever been active, its moves (target index
 *   in stage p+1 or completion class, and the edge count e).  One cell stage p -> p+1 (one vertex):
 *     1. expansion: every active (value > 0) state of stage p without moves is expanded with gen() (in parallel
 *        over states; the results are inserted sequentially in state-index order, so the numbering of the states
 *        does not depend on the thread count).  With --beammem M, a target that is new while the stage tables
 *        already hold M million states in total is not inserted: that move is dropped (a projection);
 *     2. accumulation (main thread, in the pass's rounding mode): for every active source in index order and
 *        every move in gen() order, v = w[e]*f (w = 1, x, x*x, formed in the mode); completions are added to
 *        clo[j], other moves to next[t]; so every target is summed in source-index order;
 *     3. beam (if K > 0 and more than K targets are active): exactly K are kept, by the rule of bridges_beam.c:
 *        all states whose value has a larger 32-bit IEEE prefix than the boundary prefix b32, and among those with
 *        prefix b32 the ones of lowest index.  The others are set to 0 (a coordinate projection); no kept value
 *        is changed.
 *   Rows and stopping rule: those of eval_cert's lower-only pass (stop when the partial sum stalls; stopping
 *   early is always rigorous for a lower bound).  The "walk started in block 0" rule is inside gen().
 *   Rigour: all values >= 0, only * by w in {1, x, x*x} and +, in one directed mode (FE_DOWNWARD for LOW), and
 *   coordinates are only ever zeroed; so the result is <= the beamed recursion in exact arithmetic, which is
 *   <= B_Wmax^{ij}(x) by Lemma B.  The result is deterministic (independent of the thread count). */
#define BUNEXP 0xffffffffu
#define BDROP 0xffffffffu
#define BMAXTHR 256
typedef struct {
    uint32_t n, cap; u128 *keys; uint32_t *tab; int bits;
    uint32_t *moff; uint8_t *nmv;                   /* moves of state s: pool[moff[s] .. moff[s]+nmv[s]); BUNEXP: not expanded */
    uint32_t *mt; uint8_t *me; uint64_t nm, mcap;   /* target index (BDROP: dropped) or completion class; e, | 0x80 if completion */
} BStage;
typedef struct {
    const Strip *st; int P; BStage *S; double *cur; uint64_t known, capknown;
    uint64_t nexp, ndropmoves, npruned; uint32_t maxactive, maxn;
} BCtx;
static size_t BEAMK = 0; static int BEAMON = 0, BEAMCLS[MAXC], BEAMCLSSET = 0; static double BEAMMEM = 0;
static uint32_t BPARMIN = 1024;   /* expansions of fewer states run single-threaded (0 in the self-test) */

static void bst_rehash(BStage *s, int bits) {
    free(s->tab); s->bits = bits; s->tab = xcalloc((size_t)1 << bits, 4);
    uint64_t m = ((uint64_t)1 << bits) - 1;
    for (uint32_t i = 0; i < s->n; i++) { uint64_t h = hk(s->keys[i]) & m; while (s->tab[h]) h = (h + 1) & m; s->tab[h] = i + 1; }
}
static void bst_init(BStage *s) {
    memset(s, 0, sizeof *s);
    s->cap = 1024; s->keys = xmalloc(1024 * 16); s->moff = xmalloc(1024 * 4); s->nmv = xmalloc(1024);
    s->bits = 11; s->tab = xcalloc((size_t)1 << 11, 4);
    s->mcap = 4096; s->mt = xmalloc(4096 * 4); s->me = xmalloc(4096);
}
static void bst_free(BStage *s) { free(s->keys); free(s->tab); free(s->moff); free(s->nmv); free(s->mt); free(s->me); }
static int64_t bst_find(const BStage *s, u128 k) {
    uint64_t m = ((uint64_t)1 << s->bits) - 1, h = hk(k) & m;
    while (s->tab[h]) { if (s->keys[s->tab[h] - 1] == k) return s->tab[h] - 1; h = (h + 1) & m; }
    return -1;
}
static uint32_t bst_add(BStage *s, u128 k) {   /* k must be new */
    if (s->n >= 0xfffffff0u) die("beam: too many states in a stage");
    if (s->n == s->cap) {
        uint64_t c = (uint64_t)s->cap + s->cap / 4 + 1024; if (c > 0xfffffff0ULL) c = 0xfffffff0ULL;
        s->cap = (uint32_t)c;
        s->keys = xrealloc(s->keys, (size_t)s->cap * 16); s->moff = xrealloc(s->moff, (size_t)s->cap * 4); s->nmv = xrealloc(s->nmv, s->cap);
    }
    uint32_t i = s->n++;
    s->keys[i] = k; s->moff[i] = BUNEXP; s->nmv[i] = 0;
    if ((uint64_t)s->n * 4 > ((uint64_t)3 << s->bits)) bst_rehash(s, s->bits + 1);
    else { uint64_t m = ((uint64_t)1 << s->bits) - 1, h = hk(k) & m; while (s->tab[h]) h = (h + 1) & m; s->tab[h] = i + 1; }
    return i;
}
static void bst_push(BStage *s, uint32_t t, uint8_t code) {
    if (s->nm == s->mcap) { s->mcap = s->mcap + s->mcap / 4 + 4096; s->mt = xrealloc(s->mt, s->mcap * 4); s->me = xrealloc(s->me, s->mcap); }
    s->mt[s->nm] = t; s->me[s->nm] = code; s->nm++;
}

static BCtx *bctx_new(int ci, int W) {
    BCtx *c = xcalloc(1, sizeof(BCtx));
    Strip *st = strip_build(ci, W);
    c->st = st; c->P = st->P;
    if (c->P < 2) die("beam: block with fewer than 2 vertices");
    c->S = xcalloc(c->P, sizeof(BStage));
    for (int p = 0; p < c->P; p++) bst_init(&c->S[p]);
    /* initial state: exactly as in tm_build */
    u128 k0 = 0;
    for (int j = 0; j < st->F[0].n; j++) {
        const Front *F = &st->F[0];
        int useful = F->sc[j] ? F->rem[j] >= 1 : F->top[j] ? F->rem[j] >= 1 : F->rem[j] >= 2;
        if (!useful) k0 |= (u128)1 << (4 * j);
    }
    bst_add(&c->S[0], k0); c->known = 1;
    c->cur = xcalloc(1, 8); c->cur[0] = 1.0;
    c->capknown = BEAMMEM > 0 ? (uint64_t)(BEAMMEM * 1e6) : UINT64_MAX;
    return c;
}
static void bctx_free(BCtx *c) {
    for (int p = 0; p < c->P; p++) bst_free(&c->S[p]);
    free(c->S); free(c->cur); strip_free((Strip *)c->st); free(c);
}

/* step 1: expand the active, not yet expanded states of stage p */
static Out *BTB[BMAXTHR]; static size_t BTBCAP[BMAXTHR];
static void beam_expand(BCtx *c, int p) {
    BStage *A = &c->S[p], *B = &c->S[(p + 1) % c->P];
    uint32_t nnew = 0;
    for (uint32_t i = 0; i < A->n; i++) if (c->cur[i] > 0 && A->moff[i] == BUNEXP) nnew++;
    if (!nnew) return;
    uint32_t *list = xmalloc((size_t)nnew * 4), *cnt = xmalloc((size_t)nnew * 4);
    size_t *off = xmalloc((size_t)nnew * 8);
    unsigned char *who = xmalloc(nnew);
    nnew = 0;
    for (uint32_t i = 0; i < A->n; i++) if (c->cur[i] > 0 && A->moff[i] == BUNEXP) list[nnew++] = i;
    if (omp_get_max_threads() > BMAXTHR) die("beam: too many threads");
#pragma omp parallel if (nnew > BPARMIN)
    {
        int tid = omp_get_thread_num();
        size_t used = 0;
#pragma omp for schedule(static)
        for (int64_t k = 0; k < (int64_t)nnew; k++) {
            if (BTBCAP[tid] < used + 4096) { BTBCAP[tid] = used + used / 2 + 65536; BTB[tid] = xrealloc(BTB[tid], BTBCAP[tid] * sizeof(Out)); }
            int no = gen(c->st, p, A->keys[list[k]], BTB[tid] + used);
            cnt[k] = (uint32_t)no; off[k] = used; who[k] = (unsigned char)tid; used += (size_t)no;
        }
    }
    for (uint32_t k = 0; k < nnew; k++) {   /* sequential, in state-index order */
        uint32_t s = list[k];
        const Out *o = BTB[who[k]] + off[k];
        if (cnt[k] > 255) die("beam: more than 255 moves from one state");
        if (A->nm > 0xffffffffULL - 256) die("beam: move pool overflow");
        A->moff[s] = (uint32_t)A->nm; A->nmv[s] = (uint8_t)cnt[k];
        for (uint32_t t = 0; t < cnt[k]; t++) {
            if (o[t].e < 0 || o[t].e > 2) die("beam: bad edge count");
            if (o[t].comp) { bst_push(A, (uint32_t)o[t].j, (uint8_t)(0x80 | o[t].e)); continue; }
            int64_t d = bst_find(B, o[t].key);
            if (d < 0) {
                if (c->known >= c->capknown) { bst_push(A, BDROP, (uint8_t)o[t].e); c->ndropmoves++; continue; }
                d = bst_add(B, o[t].key); c->known++;
            }
            bst_push(A, (uint32_t)d, (uint8_t)o[t].e);
        }
    }
    c->nexp += nnew;
    free(list); free(cnt); free(off); free(who);
}

/* step 3: keep exactly K of the active entries of v[0..n) (rule of bridges_beam.c); returns the number kept */
static inline uint32_t bhi32(double f) { uint64_t u; memcpy(&u, &f, 8); return (uint32_t)(u >> 32); }
static uint64_t BH[65536];
static uint32_t beam_select(double *v, uint32_t n, size_t K, uint64_t *npruned) {
    uint32_t act = 0;
    for (uint32_t i = 0; i < n; i++) act += v[i] > 0;
    if (K == 0 || act <= K) return act;
    memset(BH, 0, sizeof BH);
    for (uint32_t i = 0; i < n; i++) if (v[i] > 0) BH[bhi32(v[i]) >> 16]++;
    uint64_t G = 0; int hb = 65535;
    while (G + BH[hb] < K) { G += BH[hb]; hb--; }
    memset(BH, 0, sizeof BH);
    for (uint32_t i = 0; i < n; i++) if (v[i] > 0) { uint32_t h = bhi32(v[i]); if ((int)(h >> 16) == hb) BH[h & 0xffff]++; }
    int lb = 65535;
    while (G + BH[lb] < K) { G += BH[lb]; lb--; }
    uint32_t b32 = ((uint32_t)hb << 16) | (uint32_t)lb;
    uint64_t need = K - G, got = 0, kept = 0;   /* need >= 1 states with prefix b32: lowest index first */
    for (uint32_t i = 0; i < n; i++) {
        if (!(v[i] > 0)) continue;
        uint32_t h = bhi32(v[i]);
        if (h > b32) { kept++; continue; }
        if (h == b32 && got < need) { got++; kept++; continue; }
        v[i] = 0.0;
    }
    if (kept != K || got != need) die("beam selection inconsistent");
    *npruned += act - K;
    return (uint32_t)K;
}

/* one cell stage p -> p+1 in mode rmode: expansion, accumulation, beam; completions added to clo[] */
static void beam_stage(BCtx *c, int p, double x, int rmode, size_t K, double *clo) {
    beam_expand(c, p);
    BStage *A = &c->S[p], *B = &c->S[(p + 1) % c->P];
    double *next = xcalloc((size_t)B->n + 1, 8);
    SETROUND(rmode);
    {
        double w[3]; w[0] = 1.0; w[1] = x; w[2] = x * x;
        const double *f = c->cur;
        for (uint32_t i = 0; i < A->n; i++) {
            double fi = f[i];
            if (!(fi > 0)) continue;
            uint32_t m0 = A->moff[i], m1 = m0 + A->nmv[i];
            for (uint32_t m = m0; m < m1; m++) {
                uint8_t code = A->me[m]; uint32_t t = A->mt[m];
                double val = w[code & 3] * fi;
                if (code & 0x80) clo[t] += val;
                else if (t != BDROP) next[t] += val;
            }
        }
    }
    SETROUND(FE_TONEAREST);
    uint32_t act = beam_select(next, B->n, K, &c->npruned);
    if (act > c->maxactive) c->maxactive = act;
    if (B->n > c->maxn) c->maxn = B->n;
    free(c->cur); c->cur = next;
}

static long rss_mb(void) {
    FILE *f = fopen("/proc/self/status", "r"); char line[256]; long v = -1;
    if (!f) return -1;
    while (fgets(line, sizeof line, f)) if (!strncmp(line, "VmHWM:", 6)) { v = atol(line + 6) / 1024; break; }
    fclose(f); return v;
}

/* the beamed lower bound of B_W^{ci,j}(x), j = 0..C-1, in Plo[] (rows and stopping rule of eval_cert, full = 0) */
static Res beam_top(int ci, int W, double x, size_t K, int verbose) {
    Res r; memset(&r, 0, sizeof r);
    double t0 = now();
    BCtx *c = bctx_new(ci, W);
    int P = c->P;
    double slo[MAXC] = {0}, lastsum = -1;
    int stable = 0;
    for (int row = 0; row < MAXROWS; row++) {
        double clo[MAXC] = {0};
        for (int p = 0; p < P; p++) beam_stage(c, p, x, FE_DOWNWARD, K, clo);
        SETROUND(FE_DOWNWARD); for (int j = 0; j < C; j++) slo[j] += clo[j];
        SETROUND(FE_TONEAREST);
        r.rows = row + 1;
        double tot = 0; for (int j = 0; j < C; j++) tot += slo[j];
        if (verbose && row % 20 == 0) {
            printf("#   beam i=%d W=%d row %d: known=%llu expanded=%llu maxactive=%u tot=%.15e %.1fs rss=%ldMB\n", ci, W, row,
                   (unsigned long long)c->known, (unsigned long long)c->nexp, c->maxactive, tot, now() - t0, rss_mb());
            fflush(stdout);
        }
        if (tot > 0 && lastsum >= 0 && tot - lastsum <= RTOL * 1e-2 * tot) { if (++stable >= 3) break; } else stable = 0;
        if (tot == 0 && row >= 200) break;
        lastsum = tot;
    }
    for (int j = 0; j < C; j++) r.Plo[j] = slo[j];
    uint64_t nm = 0; for (int p = 0; p < P; p++) nm += c->S[p].nm;
    printf("# beam i=%d W=%d K=%zu mem=%g rows=%d known=%llu expanded=%llu moves=%llu maxstage=%u maxactive=%u pruned=%llu dropped_moves=%llu (%.1fs, rss=%ldMB)\n",
           ci, W, K, BEAMMEM, r.rows, (unsigned long long)c->known, (unsigned long long)c->nexp, (unsigned long long)nm, c->maxn,
           c->maxactive, (unsigned long long)c->npruned, (unsigned long long)c->ndropmoves, now() - t0, rss_mb());
    fflush(stdout);
    bctx_free(c);
    return r;
}

/* self-test of the beam kernel: three contexts in lockstep (FE_DOWNWARD, nearest, FE_UPWARD) without pruning,
   a few rows on the self-test strip; after every stage dn <= near <= up entrywise (same supports), strict
   somewhere; the completion sums likewise */
static void beam_selftest(int ci, int W, long *strict, long *viol) {
    BCtx *c[3]; int modes[3] = {FE_DOWNWARD, FE_TONEAREST, FE_UPWARD};
    for (int m = 0; m < 3; m++) c[m] = bctx_new(ci, W);
    uint32_t sp = BPARMIN; BPARMIN = 0;   /* exercise every OpenMP thread in the expansion */
    for (int row = 0; row < 6; row++) {
        double clo[3][MAXC]; memset(clo, 0, sizeof clo);
        for (int p = 0; p < c[0]->P; p++) {
            for (int m = 0; m < 3; m++) beam_stage(c[m], p, 0.3819, modes[m], 0, clo[m]);
            uint32_t n = c[0]->S[(p + 1) % c[0]->P].n;
            if (c[1]->S[(p + 1) % c[1]->P].n != n || c[2]->S[(p + 1) % c[2]->P].n != n) { (*viol)++; continue; }
            for (uint32_t i = 0; i < n; i++) {
                double a = c[0]->cur[i], b = c[1]->cur[i], d = c[2]->cur[i];
                *viol += !(a <= b && b <= d); *strict += a < d;
            }
        }
        for (int j = 0; j < C; j++) { *viol += !(clo[0][j] <= clo[1][j] && clo[1][j] <= clo[2][j]); *strict += clo[0][j] < clo[2][j]; }
    }
    BPARMIN = sp;
    for (int m = 0; m < 3; m++) bctx_free(c[m]);
}

/* --beamval WMAX X K1,K2,..: for every start class and W <= WMAX, the certified two-sided pass (CERT lines, as
   in --cert) and a beamed FE_DOWNWARD pass at every K (BEAMLOW i W j K Plo rows) */
/* ---- BEAM, memory-lean variant (--lean, 2026-11-26, Claude): the top span with the states of all stages but
 * without their keys.  Stage tables are built by rolling sweeps that hold the keys of S[0], S[p] and S[p+1] only:
 *   closure sweeps: from the current S[0], generate S[1], .., S[P-1] completely (gen(), as tm_build) and add the
 *     stage-0 targets to S[0]; repeat until S[0] is closed (or --leansweeps N sweeps: then the stage-0 targets
 *     outside S[0] are dropped, a projection);
 *   final sweep: the same from the closed S[0], storing for every source (in index order) its moves as packed
 *     uint32 (target index or completion class | e << 29 | completion << 31) and a uint8 count; keys are freed
 *     stage by stage.  With --leancap N, a stage-(p+1) target that would be the (N+1)-th state of its stage is
 *     dropped (a projection).
 * Then the lower pass of beam_top (same accumulation order rule, same stopping rule, optional --beam K selection,
 * FE_DOWNWARD).  With S[0] closed and no cap, the matrix is exactly tm_build's (up to the numbering of the
 * states), so the LOW value equals eval_cert's lower-only value up to the summation order.  Rigour as for the
 * beam: Lemma B with fixed (non-adaptive) projections, plus the value beam if K > 0. */
#define LKB 20                                   /* keys are stored in blocks of 2^20 */
typedef struct { uint32_t n; u128 **blk; uint32_t nblk; uint32_t *tab; int bits; } LSet;
static inline u128 *lkey(const LSet *s, uint32_t i) { return &s->blk[i >> LKB][i & ((1u << LKB) - 1)]; }
static void lset_init(LSet *s) { memset(s, 0, sizeof *s); s->bits = 10; s->tab = xcalloc((size_t)1 << 10, 4); }
static void lset_freetab(LSet *s) { free(s->tab); s->tab = NULL; }
static void lset_freeblk(LSet *s, uint32_t b) { free(s->blk[b]); s->blk[b] = NULL; }
static void lset_free(LSet *s) { for (uint32_t b = 0; b < s->nblk; b++) free(s->blk[b]); free(s->blk); free(s->tab); memset(s, 0, sizeof *s); }
static void lset_rehash(LSet *s, int bits) {
    free(s->tab); s->bits = bits; s->tab = xcalloc((size_t)1 << bits, 4);
    uint64_t m = ((uint64_t)1 << bits) - 1;
    for (uint32_t i = 0; i < s->n; i++) { uint64_t h = hk(*lkey(s, i)) & m; while (s->tab[h]) h = (h + 1) & m; s->tab[h] = i + 1; }
}
static int64_t lset_find(const LSet *s, u128 k) {
    uint64_t m = ((uint64_t)1 << s->bits) - 1, h = hk(k) & m;
    while (s->tab[h]) { if (*lkey(s, s->tab[h] - 1) == k) return s->tab[h] - 1; h = (h + 1) & m; }
    return -1;
}
static uint32_t lset_add(LSet *s, u128 k) {   /* k must be new */
    if (s->n >= (1u << 29)) die("lean: stage larger than 2^29 states");
    uint32_t i = s->n, b = i >> LKB;
    if (b >= s->nblk) { s->blk = xrealloc(s->blk, (size_t)(b + 1) * sizeof(u128 *)); s->blk[b] = xmalloc(((size_t)1 << LKB) * 16); s->nblk = b + 1; }
    s->n++;
    *lkey(s, i) = k;
    if ((uint64_t)s->n * 10 > ((uint64_t)7 << s->bits)) lset_rehash(s, s->bits + 1);
    else { uint64_t m = ((uint64_t)1 << s->bits) - 1, h = hk(k) & m; while (s->tab[h]) h = (h + 1) & m; s->tab[h] = i + 1; }
    return i;
}

typedef struct { uint32_t n; uint8_t *cnt; uint32_t *mv; uint64_t nm, cap; } LStage;
static int LEANON = 0, LEANSWEEPS = 1000; static double LEANCAP = 0;

/* the lower pass over the lean tables in mode rmode (rows and stopping rule of eval_cert's lower-only pass, or
   exactly maxrows rows if maxrows > 0); slo[] = completion sums; *last = the final stage-0 vector (or NULL) */
static int lean_pass(const LStage *L, int P, double x, int rmode, size_t K, int maxrows, double *slo, uint64_t *npruned, double **lastv) {
    double *cur = xcalloc((size_t)L[0].n + 1, 8); cur[0] = 1.0;
    double lastsum = -1;
    int stable = 0, rows = 0;
    for (int j = 0; j < C; j++) slo[j] = 0;
    for (int row = 0; row < MAXROWS; row++) {
        double clo[MAXC] = {0};
        for (int p = 0; p < P; p++) {
            const LStage *A = &L[p];
            uint32_t nn = L[(p + 1) % P].n;
            double *next = xcalloc((size_t)nn + 1, 8);
            SETROUND(rmode);
            {
                double w[3]; w[0] = 1.0; w[1] = x; w[2] = x * x;
                uint64_t m = 0;
                for (uint32_t i = 0; i < A->n; i++) {
                    uint32_t c = A->cnt[i];
                    double fi = cur[i];
                    if (!(fi > 0)) { m += c; continue; }
                    for (uint32_t k = 0; k < c; k++, m++) {
                        uint32_t code = A->mv[m];
                        double val = w[(code >> 29) & 3] * fi;
                        if (code & 0x80000000u) clo[code & 0x1fffffffu] += val;
                        else next[code & 0x1fffffffu] += val;
                    }
                }
            }
            SETROUND(FE_TONEAREST);
            beam_select(next, nn, K, npruned);
            free(cur); cur = next;
        }
        SETROUND(rmode); for (int j = 0; j < C; j++) slo[j] += clo[j];
        SETROUND(FE_TONEAREST);
        rows = row + 1;
        if (maxrows > 0) { if (rows >= maxrows) break; continue; }
        double tot = 0; for (int j = 0; j < C; j++) tot += slo[j];
        if (tot > 0 && lastsum >= 0 && tot - lastsum <= RTOL * 1e-2 * tot) { if (++stable >= 3) break; } else stable = 0;
        if (tot == 0 && row >= 200) break;
        lastsum = tot;
    }
    if (lastv) *lastv = cur; else free(cur);
    return rows;
}

typedef struct { Strip *st; int P, sweeps, closed; uint64_t dropped, total, nmoves; uint32_t maxn; double secs; } LInfo;
static LStage *lean_build(int ci, int W, int verbose, LInfo *li) {
    double t0 = now();
    Strip *st = strip_build(ci, W);
    int P = st->P;
    if (P < 2) die("lean: block with fewer than 2 vertices");
    uint32_t cap = LEANCAP > 0 ? (uint32_t)(LEANCAP * 1e6) : (1u << 29);
    LSet S0; lset_init(&S0);
    u128 k0 = 0;
    for (int j = 0; j < st->F[0].n; j++) {   /* initial state: exactly as in tm_build */
        const Front *F = &st->F[0];
        int useful = F->sc[j] ? F->rem[j] >= 1 : F->top[j] ? F->rem[j] >= 1 : F->rem[j] >= 2;
        if (!useful) k0 |= (u128)1 << (4 * j);
    }
    lset_add(&S0, k0);
    Out *out = xmalloc(4096 * sizeof(Out));
    LStage *L = xcalloc(P, sizeof(LStage));
    uint64_t dropped = 0, total = 0, nmoves = 0; uint32_t maxn = 0; int sw, closed = 0;
    for (sw = 0; ; sw++) {
        int final = closed || sw >= LEANSWEEPS;
        dropped = 0;
        uint32_t n0 = S0.n;
        /* A = stage 0 (S0 itself; its keys are kept) */
        LSet A = S0; int Aown = 0;
        total = S0.n; maxn = S0.n;
        for (int p = 0; p < P; p++) {
            int last = p == P - 1;
            LSet B; if (!last) lset_init(&B);
            LStage *Ls = &L[p];
            if (final) { Ls->n = A.n; Ls->cnt = xmalloc((size_t)A.n + 1); Ls->cap = (uint64_t)A.n + A.n / 2 + 1024; Ls->mv = xmalloc(Ls->cap * 4); }
            for (uint32_t i = 0; i < A.n; i++) {
                int no = gen(st, p, *lkey(&A, i), out);
                if (final && no > 255) die("lean: more than 255 moves from one state");
                uint32_t c = 0;
                for (int t = 0; t < no; t++) {
                    uint32_t code;
                    if (out[t].comp) code = (uint32_t)out[t].j | ((uint32_t)out[t].e << 29) | 0x80000000u;
                    else {
                        int64_t d;
                        if (last) {
                            d = lset_find(&S0, out[t].key);
                            if (d < 0) {
                                if (!final) { d = lset_add(&S0, out[t].key); continue; }
                                dropped++; continue;   /* S0 not closed (--leansweeps): dropped */
                            }
                        } else {
                            d = lset_find(&B, out[t].key);
                            if (d < 0) { if (B.n >= cap) { dropped++; continue; } d = lset_add(&B, out[t].key); }
                        }
                        code = (uint32_t)d | ((uint32_t)out[t].e << 29);
                    }
                    if (final) {
                        if (Ls->nm == Ls->cap) { Ls->cap += Ls->cap / 4 + 4096; Ls->mv = xrealloc(Ls->mv, Ls->cap * 4); }
                        Ls->mv[Ls->nm++] = code; c++;
                    }
                }
                if (final) Ls->cnt[i] = (uint8_t)c;
                if (Aown && (i & ((1u << LKB) - 1)) == (1u << LKB) - 1) lset_freeblk(&A, i >> LKB);   /* keys no longer needed */
            }
            if (final) { Ls->mv = xrealloc(Ls->mv, (Ls->nm + 1) * 4); Ls->cap = Ls->nm; nmoves += Ls->nm; }
            if (Aown) lset_free(&A);
            if (last) break;
            lset_freetab(&B);
            A = B; Aown = 1;
            total += A.n; if (A.n > maxn) maxn = A.n;
        }
        if (verbose) {
            printf("#   lean i=%d W=%d sweep %d%s: |S0| %u -> %u, states %llu, maxstage %u (%.1fs, rss=%ldMB)\n", ci, W, sw, final ? " (final)" : "", n0, S0.n,
                   (unsigned long long)total, maxn, now() - t0, rss_mb());
            fflush(stdout);
        }
        if (final) break;
        if (S0.n == n0) closed = 1;
    }
    lset_free(&S0); free(out);
    li->st = st; li->P = P; li->sweeps = sw + 1; li->closed = closed; li->dropped = dropped; li->total = total; li->nmoves = nmoves;
    li->maxn = maxn; li->secs = now() - t0;
    return L;
}
static void lean_free(LStage *L, LInfo *li) {
    for (int p = 0; p < li->P; p++) { free(L[p].cnt); free(L[p].mv); }
    free(L); strip_free(li->st);
}

/* ---- DBTOO (2026-11-26, Claude, machine 3): float B and dB/dx on the lean tables (no rigour; used only to
 * choose the next x by a Newton step).  Same recursion as lean_pass in round-to-nearest, with the derivative
 * carried alongside (w = x^e, dw/dx = e x^(e-1)); stopping rule of eval_dual. */
static int DBTOO = 0;
static double LDB[MAXC], LDDB[MAXC];
static void lean_dual(const LStage *L, int P, double x, double *B, double *dB) {
    double *f = xcalloc((size_t)L[0].n + 1, 8), *df = xcalloc((size_t)L[0].n + 1, 8); f[0] = 1.0;
    double w[3] = {1.0, x, x * x}, dw[3] = {0.0, 1.0, 2.0 * x}, last = -1;
    int stable = 0;
    for (int j = 0; j < C; j++) B[j] = dB[j] = 0;
    for (int row = 0; row < MAXROWS; row++) {
        for (int p = 0; p < P; p++) {
            const LStage *A = &L[p];
            uint32_t nn = L[(p + 1) % P].n;
            double *g = xcalloc((size_t)nn + 1, 8), *dg = xcalloc((size_t)nn + 1, 8);
            uint64_t m = 0;
            for (uint32_t i = 0; i < A->n; i++) {
                uint32_t c = A->cnt[i];
                double fi = f[i], dfi = df[i];
                if (!(fi > 0) && !(dfi > 0)) { m += c; continue; }
                for (uint32_t k = 0; k < c; k++, m++) {
                    uint32_t code = A->mv[m], e = (code >> 29) & 3;
                    double v = w[e] * fi, dv = w[e] * dfi + dw[e] * fi;
                    uint32_t t = code & 0x1fffffffu;
                    if (code & 0x80000000u) { B[t] += v; dB[t] += dv; } else { g[t] += v; dg[t] += dv; }
                }
            }
            free(f); free(df); f = g; df = dg;
        }
        double tot = 0; for (int j = 0; j < C; j++) tot += B[j];
        if (tot > 0 && last >= 0 && tot - last <= 1e-16 * tot) { if (++stable >= 3) break; } else stable = 0;
        if (tot == 0 && row >= 200) break;
        last = tot;
    }
    free(f); free(df);
}

/* ---- LEAN2 (2026-11-26, Claude, machine 3): two-sided pass on the lean tables, for spans W < Wmax
 * (--lean2 W0: every span W0 <= W < Wmax of every start class).  It is eval_cert(full = 1) transcribed to the
 * lean tables: lower pass under FE_DOWNWARD and upper pass under FE_UPWARD in lockstep (w = 1, x, x*x formed in
 * each pass's mode), row sums added in the pass's mode, and after every row R >= 1 the block-ratio test
 * theta = max_i hi_{R+1}[i] / lo_R[i] over the stage-0 states (computed upward; any i with hi > 0 = lo fails),
 * tail chi*theta/(1-theta) <= RTOL*slo for every end class (Lemma 4 of notes/lower-bound-opus.md, block form).
 * Rigour needs the lean tables to be the full transfer matrix: S[0] closed and no dropped move (checked; the
 * run dies otherwise), so the matrix equals tm_build's up to the numbering of the states, and Lemma 4 is
 * invariant under a renumbering.  Summation order differs from k_pass (push by source instead of pull by
 * target), so the brackets agree with eval_cert's up to rounding, and each is a valid bracket. */
static int LEAN2W = 0;
static void lean_stage(const LStage *A, const double *cur, double *next, double x, int rmode, double *comp) {
    SETROUND(rmode);
    double w[3]; w[0] = 1.0; w[1] = x; w[2] = x * x;
    uint64_t m = 0;
    for (uint32_t i = 0; i < A->n; i++) {
        uint32_t c = A->cnt[i];
        double fi = cur[i];
        if (!(fi > 0)) { m += c; continue; }
        for (uint32_t k = 0; k < c; k++, m++) {
            uint32_t code = A->mv[m];
            double val = w[(code >> 29) & 3] * fi;
            if (code & 0x80000000u) comp[code & 0x1fffffffu] += val;
            else next[code & 0x1fffffffu] += val;
        }
    }
    SETROUND(FE_TONEAREST);
}
static Res lean_cert(const LStage *L, int P, double x) {
    Res r; memset(&r, 0, sizeof r);
    uint32_t n0 = L[0].n;
    double *lo = xcalloc((size_t)n0 + 1, 8), *hi = xcalloc((size_t)n0 + 1, 8), *plo = xcalloc((size_t)n0 + 1, 8);
    lo[0] = hi[0] = 1.0;   /* the initial state is index 0 of S[0] (lean_build) */
    double slo[MAXC] = {0}, shi[MAXC] = {0};
    for (int row = 0; row < MAXROWS; row++) {
        memcpy(plo, lo, (size_t)n0 * 8);
        double clo[MAXC] = {0}, chi[MAXC] = {0};
        for (int p = 0; p < P; p++) {
            uint32_t nn = L[(p + 1) % P].n;
            double *nlo = xcalloc((size_t)nn + 1, 8), *nhi = xcalloc((size_t)nn + 1, 8);
            lean_stage(&L[p], lo, nlo, x, FE_DOWNWARD, clo);
            lean_stage(&L[p], hi, nhi, x, FE_UPWARD, chi);
            free(lo); free(hi); lo = nlo; hi = nhi;
        }
        SETROUND(FE_DOWNWARD); for (int j = 0; j < C; j++) slo[j] += clo[j];
        SETROUND(FE_UPWARD); for (int j = 0; j < C; j++) shi[j] += chi[j];
        SETROUND(FE_TONEAREST);
        r.rows = row + 1;
        if (row < 1) continue;
        double th = 0; int bad = 0;
        SETROUND(FE_UPWARD);
        for (uint32_t i = 0; i < n0; i++) if (hi[i] > 0) { if (plo[i] > 0) { double q = hi[i] / plo[i]; if (q > th) th = q; } else bad = 1; }
        double tl[MAXC], tmax = 0;
        if (!bad && th < 1) for (int j = 0; j < C; j++) { tl[j] = chi[j] * th / (1.0 - th); if (tl[j] > RTOL * slo[j] && tl[j] > tmax) tmax = tl[j]; }
        SETROUND(FE_TONEAREST);
        if (!bad && th < 1 && tmax == 0) {
            r.theta = th; r.certified = 1;
            for (int j = 0; j < C; j++) r.chi[j] = chi[j];
            break;
        }
    }
    for (int j = 0; j < C; j++) { r.Plo[j] = slo[j]; r.Phi[j] = shi[j]; }
    free(lo); free(hi); free(plo);
    return r;
}

/* ---- LEANIO (2026-11-26, Claude, machine 3): --leansave DIR / --leanload DIR keep the top-span lean tables of
 * (start class, W) in DIR/lean_i<ci>_W<W>.bin, so that a second x needs the passes only.  The file holds a header
 * (magic, ci, W, P, N, C, HA, HB, SC, SD, the offsets, the LInfo counters), then per stage n, nm, cnt[n], mv[nm],
 * then an FNV-1a 64-bit checksum of everything before it.  Load verifies the header against the current run
 * and the checksum, and rebuilds the strip (cheap) for P; saving requires S0 closed and no dropped move. */
static const char *LEANSAVE = NULL, *LEANLOAD = NULL;
typedef struct { uint64_t magic; int64_t ci, W, P, N, C, ha, hb, sc, sd, off[MAXC]; uint64_t sweeps, closed, dropped, total, nmoves, maxn;
                 uint64_t lathash; } LHdr;   /* LEANF4: lathash and the new magic added 2026-11-27 */
/* ---- LEANF4 (2026-11-27, Claude, machine 3; referee fix F4 of notes/review-lean2-arch-m3-2026-11-claude.md §8):
 * the header also carries an FNV-1a 64-bit hash of the lattice file's bytes (LATHASH, set in main), and the magic
 * is bumped ("LEAN2027"), so files written before F4 or for another lattice file are refused; lean_load also
 * range-checks every move (target < size of the next stage, completion class < C, weight index <= 2) and the
 * move count, so a damaged file with a valid checksum is refused instead of being undefined behaviour. */
static uint64_t LATHASH = 0;
static void lat_hash(const char *fn) {
    FILE *f = fopen(fn, "rb"); if (!f) die("cannot open lattice file");
    uint64_t h = 14695981039346656037ULL; int ch;
    while ((ch = fgetc(f)) != EOF) { h ^= (unsigned char)ch; h *= 1099511628211ULL; }
    fclose(f); LATHASH = h;
}
static void lean_check_moves(const LStage *L, int P) {
    for (int p = 0; p < P; p++) {
        uint64_t m = 0; uint32_t nn = L[(p + 1) % P].n;
        for (uint32_t i = 0; i < L[p].n; i++) m += L[p].cnt[i];
        if (m != L[p].nm) die("leanload: move count does not match the per-state counts");
        for (uint64_t k = 0; k < L[p].nm; k++) {
            uint32_t code = L[p].mv[k], t = code & 0x1fffffffu;
            if (((code >> 29) & 3) > 2) die("leanload: bad weight index");
            if (code & 0x80000000u) { if (t >= (uint32_t)C) die("leanload: completion class out of range"); }
            else if (t >= nn) die("leanload: target out of range of the next stage");
        }
    }
    if (L[0].n < 1) die("leanload: empty stage 0");
}
static uint64_t fnv(uint64_t h, const void *p, size_t n) { const unsigned char *c = p; for (size_t i = 0; i < n; i++) { h ^= c[i]; h *= 1099511628211ULL; } return h; }
static void lhdr_fill(LHdr *h, int ci, int W, int P) {
    memset(h, 0, sizeof *h);
    h->magic = 0x4c45414e32303237ULL; h->lathash = LATHASH; h->ci = ci;   /* LEANF4: was 0x...3236 ("LEAN2026") */ h->W = W; h->P = P; h->N = N; h->C = C; h->ha = HA; h->hb = HB; h->sc = SC; h->sd = SD;
    for (int c = 0; c < C; c++) h->off[c] = HOFF[c];
}
static void lean_path(char *buf, size_t n, const char *dir, int ci, int W) { snprintf(buf, n, "%s/lean_i%d_W%d.bin", dir, ci, W); }
static void lean_save(const LStage *L, const LInfo *li, int ci, int W) {
    char fn[4096]; lean_path(fn, sizeof fn, LEANSAVE, ci, W);
    if (!li->closed || li->dropped) die("leansave: tables not the full transfer matrix");
    FILE *f = fopen(fn, "wb"); if (!f) die("leansave: cannot open file");
    LHdr h; lhdr_fill(&h, ci, W, li->P);
    h.sweeps = li->sweeps; h.closed = li->closed; h.dropped = li->dropped; h.total = li->total; h.nmoves = li->nmoves; h.maxn = li->maxn;
    uint64_t s = 14695981039346656037ULL;
    if (fwrite(&h, sizeof h, 1, f) != 1) die("leansave: write"); s = fnv(s, &h, sizeof h);
    for (int p = 0; p < li->P; p++) {
        uint64_t a[2] = {L[p].n, L[p].nm};
        if (fwrite(a, 8, 2, f) != 2) die("leansave: write"); s = fnv(s, a, 16);
        if (fwrite(L[p].cnt, 1, L[p].n, f) != L[p].n) die("leansave: write"); s = fnv(s, L[p].cnt, L[p].n);
        if (fwrite(L[p].mv, 4, L[p].nm, f) != L[p].nm) die("leansave: write"); s = fnv(s, L[p].mv, (size_t)L[p].nm * 4);
    }
    if (fwrite(&s, 8, 1, f) != 1 || fclose(f)) die("leansave: write");
    printf("# leansave %s (checksum %016llx)\n", fn, (unsigned long long)s);
}
static LStage *lean_load(int ci, int W, LInfo *li) {
    double t0 = now();
    char fn[4096]; lean_path(fn, sizeof fn, LEANLOAD, ci, W);
    FILE *f = fopen(fn, "rb"); if (!f) die("leanload: cannot open file");
    Strip *st = strip_build(ci, W);
    LHdr h, e; lhdr_fill(&e, ci, W, st->P);
    if (fread(&h, sizeof h, 1, f) != 1) die("leanload: read");
    LHdr hc = h; hc.sweeps = hc.closed = hc.dropped = hc.total = hc.nmoves = hc.maxn = 0;
    if (memcmp(&hc, &e, sizeof e)) die("leanload: header does not match this lattice/height/sweep/class/span");
    if (!h.closed || h.dropped) die("leanload: tables not the full transfer matrix");
    uint64_t s = fnv(14695981039346656037ULL, &h, sizeof h);
    LStage *L = xcalloc(st->P, sizeof(LStage));
    for (int p = 0; p < st->P; p++) {
        uint64_t a[2];
        if (fread(a, 8, 2, f) != 2) die("leanload: read"); s = fnv(s, a, 16);
        L[p].n = (uint32_t)a[0]; L[p].nm = a[1]; L[p].cap = a[1];
        L[p].cnt = xmalloc((size_t)L[p].n + 1); L[p].mv = xmalloc((size_t)L[p].nm * 4 + 4);
        if (fread(L[p].cnt, 1, L[p].n, f) != L[p].n) die("leanload: read"); s = fnv(s, L[p].cnt, L[p].n);
        if (fread(L[p].mv, 4, L[p].nm, f) != L[p].nm) die("leanload: read"); s = fnv(s, L[p].mv, (size_t)L[p].nm * 4);
    }
    uint64_t s2;
    if (fread(&s2, 8, 1, f) != 1 || s2 != s) die("leanload: checksum mismatch");
    fclose(f);
    lean_check_moves(L, st->P);   /* LEANF4 */
    li->st = st; li->P = st->P; li->sweeps = (int)h.sweeps; li->closed = (int)h.closed; li->dropped = h.dropped; li->total = h.total;
    li->nmoves = h.nmoves; li->maxn = (uint32_t)h.maxn; li->secs = now() - t0;
    printf("# leanload %s (checksum %016llx verified, %.1fs)\n", fn, (unsigned long long)s, li->secs);
    return L;
}

/* ---- LEAN2LOAD (2026-11-27, Claude, machine 3): --lean2load DIR lets a two-sided lean span (--lean2) read its tables
 * from DIR/lean_i<ci>_W<W>.bin (written by --leansave as a top span of an earlier run with smaller Wmax) instead of
 * building them; the tables do not depend on x or on Wmax.  The file is read by lean_load unchanged (header, closure
 * counters and checksum verified; dies on mismatch); if DIR has no such file, the tables are built as before. */
static const char *LEAN2LOAD = NULL;
static LStage *lean2_tables(int ci, int W, LInfo *li) {
    if (LEAN2LOAD) {
        char fn[4096]; lean_path(fn, sizeof fn, LEAN2LOAD, ci, W);
        FILE *f = fopen(fn, "rb");
        if (f) {
            fclose(f);
            const char *keep = LEANLOAD; LEANLOAD = LEAN2LOAD;
            LStage *L = lean_load(ci, W, li);
            LEANLOAD = keep;
            return L;
        }
    }
    return lean_build(ci, W, 0, li);
}

static Res lean_top(int ci, int W, double x, size_t K, int verbose) {
    Res r; memset(&r, 0, sizeof r);
    double t0 = now();
    LInfo li; LStage *L = LEANLOAD ? lean_load(ci, W, &li) : lean_build(ci, W, verbose, &li);
    if (LEANSAVE && !LEANLOAD) lean_save(L, &li, ci, W);
    double slo[MAXC]; uint64_t npruned = 0;
    r.rows = lean_pass(L, li.P, x, FE_DOWNWARD, K, 0, slo, &npruned, NULL);
    for (int j = 0; j < C; j++) r.Plo[j] = slo[j];
    if (DBTOO && K == 0) lean_dual(L, li.P, x, LDB, LDDB);   /* DBTOO: float B, dB on the same tables */
    printf("# lean i=%d W=%d K=%zu cap=%g sweeps=%d closed=%d states=%llu maxstage=%u moves=%llu dropped_moves=%llu pruned=%llu rows=%d (build %.1fs, total %.1fs, rss=%ldMB)\n",
           ci, W, K, LEANCAP, li.sweeps, li.closed, (unsigned long long)li.total, li.maxn, (unsigned long long)li.nmoves, (unsigned long long)li.dropped,
           (unsigned long long)npruned, r.rows, li.secs, now() - t0, rss_mb());
    fflush(stdout);
    lean_free(L, &li);
    return r;
}

/* self-test of the lean kernel: the same tables, 6 rows in three modes; dn <= near <= up for the completion sums
   and the final vector, strict somewhere */
static void lean_selftest(int ci, int W, long *strict, long *viol) {
    LInfo li; LStage *L = lean_build(ci, W, 0, &li);
    int modes[3] = {FE_DOWNWARD, FE_TONEAREST, FE_UPWARD};
    double s[3][MAXC], *v[3]; uint64_t np = 0;
    for (int m = 0; m < 3; m++) lean_pass(L, li.P, 0.3819, modes[m], 0, 6, s[m], &np, &v[m]);
    for (uint32_t i = 0; i < L[0].n; i++) { *viol += !(v[0][i] <= v[1][i] && v[1][i] <= v[2][i]); *strict += v[0][i] < v[2][i]; }
    for (int j = 0; j < C; j++) { *viol += !(s[0][j] <= s[1][j] && s[1][j] <= s[2][j]); *strict += s[0][j] < s[2][j]; }
    for (int m = 0; m < 3; m++) free(v[m]);
    lean_free(L, &li);
}
/* LEAN2: lean_stage on every stage of the self-test strip in three modes, from a non-trivial input:
   dn <= near <= up entrywise and on the completion sums, strict somewhere */
static void lean2_selftest(void) {
    int W0 = 0;
    for (int W = 1; W <= MAXW && !W0; W++) {
        if (!has_top(STARTS[0], W)) continue;
        TM *tm = tm_build(STARTS[0], W);
        if (tm->nedges >= 20) W0 = W;
        tm_free(tm);
    }
    if (!W0) die("lean2 self-test: no suitable strip");
    LInfo li; LStage *L = lean_build(STARTS[0], W0, 0, &li);
    int modes[3] = {FE_DOWNWARD, FE_TONEAREST, FE_UPWARD};
    long strict = 0, viol = 0;
    for (int p = 0; p < li.P; p++) {
        uint32_t n = L[p].n, nn = L[(p + 1) % li.P].n;
        double *fin = xmalloc((size_t)n * 8 + 8), *o[3], c[3][MAXC];
        for (uint32_t i = 0; i < n; i++) fin[i] = 1.0 / (3.0 + i) + 1e-3 * sqrt((double)i + 2);
        for (int m = 0; m < 3; m++) { o[m] = xcalloc((size_t)nn + 1, 8); memset(c[m], 0, sizeof c[m]); lean_stage(&L[p], fin, o[m], 0.3819, modes[m], c[m]); }
        for (uint32_t d = 0; d < nn; d++) { viol += !(o[0][d] <= o[1][d] && o[1][d] <= o[2][d]); strict += o[0][d] < o[2][d]; }
        for (int j = 0; j < C; j++) { viol += !(c[0][j] <= c[1][j] && c[1][j] <= c[2][j]); strict += c[0][j] < c[2][j]; }
        for (int m = 0; m < 3; m++) free(o[m]);
        free(fin);
    }
    lean_free(L, &li);
    printf("# lean2 rounding self-test (i=%d W=%d): %ld strict dn<up, %ld order violations\n", STARTS[0], W0, strict, viol);
    if (viol || strict == 0) die("directed rounding not effective in lean_stage");
}
static size_t BVK[32]; static int NBVK = 0;
static void run_beamval(int Wmax, double x) {
    printf("XC %a %.17g\n", x, x);
    for (int a = 0; a < NSTART; a++) for (int W = WMIN; W <= Wmax; W++) {
        int i = STARTS[a];
        if (!has_top(i, W)) continue;
        double t0 = now();
        TM *tm = tm_build(i, W);
        Res r = eval_cert(tm, x, 1);
        if (!r.certified) die("tail certificate failed");
        for (int j = 0; j < C; j++) if (r.Plo[j] != 0 || r.Phi[j] != 0) printf("CERT %d %d %d %a %a %a %a\n", i, W, j, r.Plo[j], r.Phi[j], r.chi[j], r.theta);
        printf("# i=%d W=%d states=%llu maxstage=%u edges=%llu rows=%d (%.1fs)\n", i, W, (unsigned long long)tm->nstates, tm_maxsize(tm),
               (unsigned long long)tm->nedges, r.rows, now() - t0);
        tm_free(tm);
        for (int k = 0; k < NBVK; k++) {
            Res b = LEANON ? lean_top(i, W, x, BVK[k], 0) : beam_top(i, W, x, BVK[k], 0);
            for (int j = 0; j < C; j++) if (b.Plo[j] != 0) printf("BEAMLOW %d %d %d %zu %a %d\n", i, W, j, BVK[k], b.Plo[j], b.rows);
        }
        fflush(stdout);
    }
}

/* CERTFROM (2026-11-26, machine 3): --certfrom W0 evaluates only the spans W >= W0 (e.g. W0 = Wmax: the top span
   alone), so that one start class can be split into two runs whose CERT/LOW lines are merged (merge_certs.py) */
static int CERTFROM = 1;
static void cert_all(int Wmax, double x) {
    printf("XC %a %.17g\n", x, x);
    for (int a = 0; a < NSTART; a++) for (int W = 1; W <= Wmax; W++) {
        int i = STARTS[a];
        if (!has_top(i, W) || sym_skip(i)) continue;
        if (W < CERTFROM) continue;   /* CERTFROM */
        if (W == Wmax && TOPSKIP[i]) {   /* round 2: top span skipped, i.e. the lower bound B_Wmax^{i.} >= 0 is used */
            printf("# i=%d W=%d top span skipped (--topskip): no LOW line, lower bound 0\n", i, W);
            continue;
        }
        if (W == Wmax && BEAMON && BEAMCLS[i]) {   /* BEAM: beam-truncated top span, LOW = beamed FE_DOWNWARD lower bound */
            Res r = LEANON ? lean_top(i, W, x, BEAMK, 1) : beam_top(i, W, x, BEAMK, 1);
            for (int rep = 0; rep < (SYM && SIG[i] != i ? 2 : 1); rep++) {
                int ii = rep ? SIG[i] : i;
                for (int j = 0; j < C; j++) {
                    int jj = rep ? SIG[j] : j;
                    if (r.Plo[j] == 0) continue;
                    printf("LOW %d %d %d %a\n", ii, W, jj, r.Plo[j]);
                }
            }
            if (DBTOO && BEAMK == 0 && LEANON)   /* DBTOO: float values for the next Newton step (not part of the certificate) */
                for (int rep = 0; rep < (SYM && SIG[i] != i ? 2 : 1); rep++)
                    for (int j = 0; j < C; j++) if (LDB[j] != 0) printf("DB %d %d %d %.17g %.17g\n", rep ? SIG[i] : i, W, rep ? SIG[j] : j, LDB[j], LDDB[j]);
            fflush(stdout);
            continue;
        }
        if (LEAN2W > 0 && W >= LEAN2W && W < Wmax) {   /* LEAN2: two-sided span from the lean tables */
            double t1 = now();
            LInfo li; LStage *L = lean2_tables(i, W, &li);   /* LEAN2LOAD: = lean_build(i, W, 0, &li) unless --lean2load has the file */
            if (!li.closed || li.dropped) die("lean2: tables not the full transfer matrix (S0 not closed or moves dropped)");
            Res r = lean_cert(L, li.P, x);
            if (!r.certified) die("lean2: tail certificate failed");
            for (int rep = 0; rep < (SYM && SIG[i] != i ? 2 : 1); rep++)
                for (int j = 0; j < C; j++) {
                    if (r.Plo[j] == 0 && r.Phi[j] == 0) continue;
                    printf("CERT %d %d %d %a %a %a %a\n", rep ? SIG[i] : i, W, rep ? SIG[j] : j, r.Plo[j], r.Phi[j], r.chi[j], r.theta);
                }
            printf("# lean2 i=%d W=%d sweeps=%d states=%llu maxstage=%u moves=%llu rows=%d theta=%.6f (build %.1fs, total %.1fs, rss=%ldMB)\n", i, W,
                   li.sweeps, (unsigned long long)li.total, li.maxn, (unsigned long long)li.nmoves, r.rows, r.theta, li.secs, now() - t1, rss_mb());
            if (DBTOO) {
                double B[MAXC], dB[MAXC];
                lean_dual(L, li.P, x, B, dB);
                for (int rep = 0; rep < (SYM && SIG[i] != i ? 2 : 1); rep++)
                    for (int j = 0; j < C; j++) if (B[j] != 0) printf("DB %d %d %d %.17g %.17g\n", rep ? SIG[i] : i, W, rep ? SIG[j] : j, B[j], dB[j]);
            }
            fflush(stdout);
            lean_free(L, &li);
            continue;
        }
        double t0 = now();
        TM *tm = tm_build(i, W);
        int full = W < Wmax;
        Res r = eval_cert(tm, x, full);
        if (full && !r.certified) die("tail certificate failed (increase MAXROWS / check)");
        for (int rep = 0; rep < (SYM && SIG[i] != i ? 2 : 1); rep++) {
            int ii = rep ? SIG[i] : i;
            for (int j = 0; j < C; j++) {
                int jj = rep ? SIG[j] : j;
                if (r.Plo[j] == 0 && r.Phi[j] == 0) continue;
                if (full) printf("CERT %d %d %d %a %a %a %a\n", ii, W, jj, r.Plo[j], r.Phi[j], r.chi[j], r.theta);
                else printf("LOW %d %d %d %a\n", ii, W, jj, r.Plo[j]);
            }
        }
        printf("# i=%d W=%d states=%llu edges=%llu rows=%d theta=%.6f (%.1fs)\n", i, W, (unsigned long long)tm->nstates,
               (unsigned long long)tm->nedges, r.rows, r.theta, now() - t0);
        if (DBTOO) {   /* DBTOO: float B, dB at the same x on the same matrix (not part of the certificate) */
            double B[MAXC], dB[MAXC];
            eval_dual(tm, x, B, dB);
            for (int rep = 0; rep < (SYM && SIG[i] != i ? 2 : 1); rep++)
                for (int j = 0; j < C; j++) if (B[j] != 0) printf("DB %d %d %d %.17g %.17g\n", rep ? SIG[i] : i, W, rep ? SIG[j] : j, B[j], dB[j]);
        }
        fflush(stdout);
        tm_free(tm);
    }
}

static void rounding_selftest(void) {
    /* the real kernel on a small strip in three modes: dn <= near <= up, strict somewhere */
    TM *tm = NULL;   /* smallest strip with enough transitions to exercise the kernel */
    for (int W = 1; W <= MAXW && !tm; W++) {
        if (!has_top(STARTS[0], W)) continue;
        tm = tm_build(STARTS[0], W);
        if (tm->nedges < 20) { tm_free(tm); tm = NULL; }
    }
    if (!tm) die("self-test: no suitable strip");
    PARMIN = 0;   /* exercise every OpenMP thread */
    long strict = 0, viol = 0;
    for (int p = 0; p < tm->P; p++) {
        const Stage *s = &tm->sg[p];
        double *fin = xmalloc((size_t)s->nin * 8 + 8), *o1 = xmalloc((size_t)s->nout * 8 + 8), *o2 = xmalloc((size_t)s->nout * 8 + 8), *o3 = xmalloc((size_t)s->nout * 8 + 8);
        double c1[MAXC] = {0}, c2[MAXC] = {0}, c3[MAXC] = {0};
        for (uint32_t i = 0; i < s->nin; i++) fin[i] = 1.0 / (3.0 + i) + 1e-3 * sqrt((double)i + 2);
        k_pass(s, fin, o1, 0.3819, FE_DOWNWARD, c1);
        k_pass(s, fin, o2, 0.3819, FE_TONEAREST, c2);
        k_pass(s, fin, o3, 0.3819, FE_UPWARD, c3);
        for (uint32_t d = 0; d < s->nout; d++) { viol += !(o1[d] <= o2[d] && o2[d] <= o3[d]); strict += o1[d] < o3[d]; }
        for (int j = 0; j < C; j++) { viol += !(c1[j] <= c2[j] && c2[j] <= c3[j]); strict += c1[j] < c3[j]; }
        free(fin); free(o1); free(o2); free(o3);
    }
    tm_free(tm);
    PARMIN = 4096;
    printf("# rounding self-test (%d threads): %ld strict dn<up, %ld order violations\n", omp_get_max_threads(), strict, viol);
    if (viol || strict == 0) die("directed rounding not effective");
}

/* BEAM: the beam kernels (expansion, accumulation) on the self-test strip, in three modes */
static void rounding_selftest_beam(void) {
    int W0 = 0;
    for (int W = 1; W <= MAXW && !W0; W++) {
        if (!has_top(STARTS[0], W)) continue;
        TM *tm = tm_build(STARTS[0], W);
        if (tm->nedges >= 20) W0 = W;
        tm_free(tm);
    }
    if (!W0) die("beam self-test: no suitable strip");
    long strict = 0, viol = 0;
    beam_selftest(STARTS[0], W0, &strict, &viol);
    lean_selftest(STARTS[0], W0, &strict, &viol);
    printf("# beam rounding self-test (%d threads, i=%d W=%d): %ld strict dn<up, %ld order violations\n", omp_get_max_threads(), STARTS[0], W0,
           strict, viol);
    if (viol || strict == 0) die("directed rounding not effective in the beam kernels");
}

int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: see header\n"); return 1; }
    read_lat(argv[1]);
    lat_hash(argv[1]);   /* LEANF4 */
    HA = atol(argv[2]); HB = atol(argv[3]); SC = atol(argv[4]); SD = atol(argv[5]);
    NSTART = C; for (int c = 0; c < C; c++) STARTS[c] = c;
    double eps = 1e-9; int newton = 8, selftest = 0;
    const char *mode = NULL; int Wmax = 0, NMAX = 0; double X = 0, PRED = 0;
    for (int a = 6; a < argc; a++) {
        if (!strcmp(argv[a], "--off")) { char *p = argv[++a]; for (int c = 0; c < C; c++) { HOFF[c] = strtol(p, &p, 10); if (*p == ',') p++; } }
        else if (!strcmp(argv[a], "--starts")) { char *p = argv[++a]; NSTART = 0; while (*p) { STARTS[NSTART++] = (int)strtol(p, &p, 10); if (*p == ',') p++; } }
        else if (!strcmp(argv[a], "--threads")) omp_set_num_threads(atoi(argv[++a]));
        else if (!strcmp(argv[a], "--rtol")) RTOL = atof(argv[++a]);
        else if (!strcmp(argv[a], "--eps")) eps = atof(argv[++a]);
        else if (!strcmp(argv[a], "--newton")) newton = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--selftest")) selftest = 1;
        else if (!strcmp(argv[a], "--wmin")) WMIN = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--topskip")) { char *p = argv[++a]; while (*p) { int c = (int)strtol(p, &p, 10); if (c < 0 || c >= MAXC) die("bad --topskip"); TOPSKIP[c] = 1; if (*p == ',') p++; } }
        else if (!strcmp(argv[a], "--beam")) { BEAMON = 1; BEAMK = (size_t)strtod(argv[++a], NULL); }                       /* BEAM */
        else if (!strcmp(argv[a], "--beamcls")) { char *p = argv[++a]; BEAMCLSSET = 1; while (*p) { int c = (int)strtol(p, &p, 10); if (c < 0 || c >= MAXC) die("bad --beamcls"); BEAMCLS[c] = 1; if (*p == ',') p++; } }
        else if (!strcmp(argv[a], "--beammem")) BEAMMEM = atof(argv[++a]);                                                 /* BEAM */
        else if (!strcmp(argv[a], "--lean")) { LEANON = 1; BEAMON = 1; }                                                   /* BEAM */
        else if (!strcmp(argv[a], "--dbtoo")) DBTOO = 1;                                                                   /* DBTOO */
        else if (!strcmp(argv[a], "--lean2")) LEAN2W = atoi(argv[++a]);                                                    /* LEAN2 */
        else if (!strcmp(argv[a], "--leansave")) LEANSAVE = argv[++a];                                                     /* LEANIO */
        else if (!strcmp(argv[a], "--leanload")) LEANLOAD = argv[++a];                                                     /* LEANIO */
        else if (!strcmp(argv[a], "--lean2load")) LEAN2LOAD = argv[++a];                                                   /* LEAN2LOAD */
        else if (!strcmp(argv[a], "--certfrom")) CERTFROM = atoi(argv[++a]);                                               /* CERTFROM */
        else if (!strcmp(argv[a], "--leansweeps")) LEANSWEEPS = atoi(argv[++a]);                                           /* BEAM */
        else if (!strcmp(argv[a], "--leancap")) LEANCAP = atof(argv[++a]);                                                 /* BEAM */
        else if (!strcmp(argv[a], "--beamval")) { mode = "beamval"; Wmax = atoi(argv[++a]); X = strtod(argv[++a], NULL);   /* BEAM */
            char *p = argv[++a]; while (*p) { if (NBVK == 32) die("too many K"); BVK[NBVK++] = (size_t)strtod(p, &p); if (*p == ',') p++; } }
        else if (!strcmp(argv[a], "--sym")) { SYM = 1; SR[0][0] = atol(argv[++a]); SR[0][1] = atol(argv[++a]); SR[1][0] = atol(argv[++a]); SR[1][1] = atol(argv[++a]); }
        else if (!strcmp(argv[a], "--struct")) { mode = "struct"; Wmax = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "--series")) { mode = "series"; Wmax = atoi(argv[++a]); NMAX = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "--dual")) { mode = "dual"; Wmax = atoi(argv[++a]); X = atof(argv[++a]); }
        else if (!strcmp(argv[a], "--cert")) { mode = "cert"; Wmax = atoi(argv[++a]); X = strtod(argv[++a], NULL); }
        else if (!strcmp(argv[a], "--run")) { mode = "run"; Wmax = atoi(argv[++a]); PRED = atof(argv[++a]); }
        else die("unknown option");
    }
    if (Wmax > MAXW) die("Wmax > MAXW");
    printf("# bridges_per: %s N=%d C=%d h=%ldx+%ldy off=", argv[1], N, C, HA, HB);
    for (int c = 0; c < C; c++) printf("%ld%s", HOFF[c], c + 1 < C ? "," : "");
    printf(" s=%ldx+%ldy starts=", SC, SD);
    for (int a = 0; a < NSTART; a++) printf("%d%s", STARTS[a], a + 1 < NSTART ? "," : "");
    printf(" threads=%d\n", omp_get_max_threads());
    if (SYM) sym_setup();
    if (LEAN2W > 0) { printf("# LEAN2: spans %d <= W < Wmax two-sided from lean tables\n", LEAN2W); lean2_selftest(); }
    if (BEAMON || (mode && !strcmp(mode, "beamval"))) {   /* BEAM: banner and kernel self-test (only when the beam is used) */
        if (!BEAMCLSSET) for (int c = 0; c < C; c++) BEAMCLS[c] = 1;
        printf("# BEAM top span: %s K=%zu mem=%g leansweeps=%d leancap=%g classes=", LEANON ? "lean" : "memo", BEAMK, BEAMMEM, LEANSWEEPS, LEANCAP);
        for (int c = 0; c < C; c++) if (BEAMCLS[c]) printf("%d ", c);
        printf("(Lemma B; notes/kagome-beam-2026-11-claude.md)\n");
        rounding_selftest_beam();
    }
    if (selftest) rounding_selftest();
    if (!mode) return 0;
    double t0 = now();
    if (!strcmp(mode, "struct")) run_struct(Wmax);
    else if (!strcmp(mode, "series")) run_series(Wmax, NMAX);
    else if (!strcmp(mode, "dual")) {
        dual_all(Wmax, X, 1);
        double rho, drho; renewal_float(Wmax, &rho, &drho);
        printf("RHO x=%.17g rho=%.15f drho=%.10g\n", X, rho, drho);
    } else if (!strcmp(mode, "cert")) { rounding_selftest(); cert_all(Wmax, X); }
    else if (!strcmp(mode, "beamval")) { rounding_selftest(); run_beamval(Wmax, X); }   /* BEAM */
    else if (!strcmp(mode, "run")) {
        rounding_selftest();
        double x = 1.0 / PRED;
        for (int it = 0; it < newton; it++) {
            dual_all(Wmax, x, it == 0);
            double rho, drho; renewal_float(Wmax, &rho, &drho);
            double xn = x - (rho - 1.0) / drho;
            printf("NEWTON %d x=%.17g rho=%.15f drho=%.10g -> x=%.17g (1/x=%.12f)\n", it, x, rho, drho, xn, 1.0 / xn);
            fflush(stdout);
            int conv = fabs(xn - x) < 1e-12 * x;
            x = xn;
            if (conv) break;   /* quadratic convergence: the next step would change x by < 1e-20 */
        }
        x = x * (1.0 + eps);
        cert_all(Wmax, x);
    }
    printf("# total %.1fs\n", now() - t0);
    return 0;
}
