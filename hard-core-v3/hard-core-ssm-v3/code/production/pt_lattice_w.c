/* pt_lattice_w.c -- hard-core project (2026-12-04): saw-connective/src/pt_lattice.c plus
 *   DUMP=file        CSR automaton for src/w_check.c (degree-weighted SSM criterion);
 *   KILL_RANK=digits hard-core kills (free walks of the history-dependent Weitz tree, as pt_kill.c for Z^2):
 *     at a vertex v (class c) entered along the edge b (v -> previous vertex), the other edges r get the
 *     position pos(r) = (angle index of r - angle index of b) mod deg(c) in 1..deg-1 (counter-clockwise order
 *     of the edge displacement vectors, i.e. the rotation system of the planar embedding), and the rank
 *     RANK[pos] = the pos-th digit of KILL_RANK.  When a new vertex u is adjacent to an earlier v_i
 *     (1 <= i <= n-2, i.e. not the current vertex) whose incoming and outgoing edges are remembered, u is
 *     killed (dropped) iff rank_i(v_{i+1}) < rank_i(u).  Root kills (v_0 has no incoming edge) are never
 *     applied, and kills needing forgotten vertices are skipped: both only enlarge the accepted set.
 *     The brute-force validation (VALN) applies the same rule with the full walk.
 * Without KILL_RANK it is the plain SAW automaton, a superset of the free walks.
 */
/* pt_lattice.c -- finite-memory SAW automaton (Ponitz-Tittmann style) with an exact
 * Collatz-Wielandt certificate, for periodic planar (or any periodic) lattices embedded in Z^2.
 * (Claude, 2026-10-15; generalised to per-class edge lists and 128-bit keys by Opus, 2026-10-15.
 *  Same validity argument as pt_auto.c, see notes/check-automaton-claude.md: remembered vertices are
 *  always visited ones (Lemma U); there is NO symmetry lumping here, only translations, which act
 *  freely, so the automaton counts walks exactly up to translation.)
 *
 * Lattice = vertices at integer points of Z^2, periodic under (N,0),(0,N).  A vertex class is
 * (x mod N, y mod N); each class has a list of edges given as integer displacements.
 *   built-in  kagome : tri host, N = 2, sites with (x,y) mod 2 != (1,1), edges = tri offsets
 *             tri    : tri host, N = 1          sq : sq host, N = 1
 *   file      X.lat  : spec written by archimedean_embed.py ("N V" then "x y deg dx dy ...")
 *
 * State: class of the current vertex + the remembered suffix, stored backwards: step i is the index
 * (in the edge list of the class of v_{i+1}) of the edge v_{i+1} -> v_i.  b = 2 bits per step for
 * degree <= 4, 3 bits for degree <= 8; key = 128 bits (class 8 | length 7 | steps 113).
 * Trimming: pop oldest while (#steps) + d(oldest, current) > K, d = TRUE graph distance (BFS table).
 * POLICY (env PT_POLICY=1|2|3): each transition also offers the child obtained by first contracting
 * (repeatedly, before erasing) the oldest (1) / newest (2) / either (3, two alternatives) detour
 * v_j ~ v_{j+m}, 2 <= m <= PT_DMAX (default 3), i.e. forgetting v_{j+1..j+m-1}; choose
 * per transition by minimal Perron coordinate (policy iteration); certify over states reachable from
 * the roots.  Every choice forgets only visited vertices, so Lemma U applies to every policy.
 *
 * Validation: brute-force SAW counts c_n (n <= VALN) from every class vs the automaton's a_n (PT),
 * and a_n of the FINAL policy automaton (must be >= c_n).
 * Usage: pt_lattice kagome|tri|sq|FILE.lat K [VALN]   Build: gcc -O2 -fopenmp -o pt_lattice pt_lattice.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef unsigned __int128 u128;
#define MAXC 64                       /* vertex classes */
#define MAXD 8                        /* degree */
#define KM 64                         /* max stored steps + slack */
static int K, POLICY = 0, DMAX = 3, N = 1, NCL = 0, BITS = 2, MAXSTEP = 1;
static int CID[16][16];               /* class id of (x mod N, y mod N), -1 if no vertex */
static int RX[MAXC], RY[MAXC], DEG[MAXC], EX[MAXC][MAXD], EY[MAXC][MAXD], NBC[MAXC][MAXD], REV[MAXC][MAXD];
static int RAD;                       /* distance table radius */
static int *DIST;                     /* DIST[cls][dx+RAD][dy+RAD] = graph distance, -1 if unreached */
#define DI(c, dx, dy) DIST[((size_t)(c) * (2 * RAD + 1) + ((dx) + RAD)) * (2 * RAD + 1) + ((dy) + RAD)]

static int md(int a) { int r = a % N; return r < 0 ? r + N : r; }
static int cid(int x, int y) { return CID[md(x)][md(y)]; }

static void add_class(int x, int y) { CID[md(x)][md(y)] = NCL; RX[NCL] = md(x); RY[NCL] = md(y); DEG[NCL] = 0; NCL++; }
static void finish_lattice(void) {      /* neighbour classes, reverse edge indices, bits, sanity */
    int maxdeg = 0;
    for (int c = 0; c < NCL; c++) {
        if (DEG[c] > maxdeg) maxdeg = DEG[c];
        for (int j = 0; j < DEG[c]; j++) {
            int nc = cid(RX[c] + EX[c][j], RY[c] + EY[c][j]);
            if (nc < 0) { fprintf(stderr, "edge to a non-vertex\n"); exit(1); }
            NBC[c][j] = nc; REV[c][j] = -1;
            for (int i = 0; i < DEG[nc]; i++) if (EX[nc][i] == -EX[c][j] && EY[nc][i] == -EY[c][j]) REV[c][j] = i;
            if (REV[c][j] < 0) { fprintf(stderr, "edge list not symmetric\n"); exit(1); }
            if (abs(EX[c][j]) > MAXSTEP) MAXSTEP = abs(EX[c][j]);
            if (abs(EY[c][j]) > MAXSTEP) MAXSTEP = abs(EY[c][j]);
        }
    }
    BITS = maxdeg <= 4 ? 2 : 3;
    if (maxdeg > MAXD) { fprintf(stderr, "degree too large\n"); exit(1); }
}

static void build_dist(void) {
    RAD = (K + 2) * MAXSTEP;
    int W = 2 * RAD + 1;
    DIST = malloc(sizeof(int) * (size_t)NCL * W * W);
    int *qx = malloc(sizeof(int) * (size_t)W * W), *qy = malloc(sizeof(int) * (size_t)W * W);
    if (!DIST || !qx || !qy) { fprintf(stderr, "out of memory (dist)\n"); exit(2); }
    for (int c = 0; c < NCL; c++) {
        for (size_t i = 0; i < (size_t)W * W; i++) DIST[(size_t)c * W * W + i] = -1;
        int h = 0, t = 0; qx[t] = 0; qy[t] = 0; t++; DI(c, 0, 0) = 0;
        while (h < t) {
            int x = qx[h], y = qy[h]; h++;
            int cc = cid(RX[c] + x, RY[c] + y);
            for (int d = 0; d < DEG[cc]; d++) {
                int nx = x + EX[cc][d], ny = y + EY[cc][d];
                if (nx < -RAD || nx > RAD || ny < -RAD || ny > RAD) continue;
                if (DI(c, nx, ny) >= 0) continue;
                DI(c, nx, ny) = DI(c, x, y) + 1; qx[t] = nx; qy[t] = ny; t++;
            }
        }
    }
    free(qx); free(qy);
}
static int gdist(int c, int dx, int dy) {       /* graph distance from class-c vertex to offset */
    if (dx < -RAD || dx > RAD || dy < -RAD || dy > RAD) return 1 << 20;
    int v = DI(c, dx, dy); return v < 0 ? (1 << 20) : v;
}

static int NRANK = 0, RK[MAXC][MAXD][MAXD];   /* RK[c][in][r]: rank of edge r at a class-c vertex entered via in */
static int edge_idx(int c, int dx, int dy) { for (int r = 0; r < DEG[c]; r++) if (EX[c][r] == dx && EY[c][r] == dy) return r; return -1; }
static void setup_rank(const char *str) {
    int dg = (int)strlen(str) + 1;
    for (int c = 0; c < NCL; c++) {
        if (DEG[c] != dg) { fprintf(stderr, "KILL_RANK needs deg-1 digits for every class\n"); exit(1); }
        int ord[MAXD], ai[MAXD];                       /* counter-clockwise order of the edges */
        for (int r = 0; r < dg; r++) ord[r] = r;
        for (int a = 0; a < dg; a++) for (int b = a + 1; b < dg; b++)
            if (atan2(EY[c][ord[b]], EX[c][ord[b]]) < atan2(EY[c][ord[a]], EX[c][ord[a]])) { int z = ord[a]; ord[a] = ord[b]; ord[b] = z; }
        for (int a = 0; a < dg; a++) ai[ord[a]] = a;
        for (int in = 0; in < dg; in++) for (int r = 0; r < dg; r++) {
            int pos = ((ai[r] - ai[in]) % dg + dg) % dg;
            RK[c][in][r] = pos == 0 ? -1 : str[pos - 1] - '0';
        }
    }
    NRANK = 1;
}
/* key: bits 120..127 class of current vertex, 113..119 length, low bits steps (oldest first) */
static u128 enc(int c, const int *s, int L) {
    u128 x = 0;
    for (int i = 0; i < L; i++) x = (x << BITS) | (u128)s[i];
    return x | ((u128)L << 113) | ((u128)c << 120);
}
static int dec(u128 key, int *s, int *c) {
    *c = (int)(key >> 120); int L = (int)((key >> 113) & 127);
    u128 x = key; int m = (1 << BITS) - 1;
    for (int i = L - 1; i >= 0; i--) { s[i] = (int)(x & m); x >>= BITS; }
    return L;
}
/* positions/classes of the vertices of step string t (length n) relative to the current vertex (class c) */
static void positions(int c, const int *t, int n, int *px, int *py, int *pc) {
    px[n] = 0; py[n] = 0; pc[n] = c;
    for (int j = n - 1; j >= 0; j--) {
        int cc = pc[j + 1], e = t[j];
        px[j] = px[j + 1] + EX[cc][e]; py[j] = py[j + 1] + EY[cc][e]; pc[j] = NBC[cc][e];
    }
}

/* child of (c,s,L) along edge e of class c.  Returns 0 if forbidden.  bridge=1: contract oldest
 * detour before erasing. */
static int child(int c, const int *s, int L, int e, int bridge, u128 *out) {
    int px[KM], py[KM], pc[KM];
    positions(c, s, L, px, py, pc);
    int dx = EX[c][e], dy = EY[c][e];
    for (int j = 0; j < L; j++) if (px[j] == dx && py[j] == dy) return 0;
    if (NRANK)                                   /* hard-core kills; vertex i has incoming s[i-1], outgoing rev s[i] */
        for (int i = 1; i <= L - 1; i++) {
            int cc = pc[i], ru = edge_idx(cc, dx - px[i], dy - py[i]);
            if (ru < 0) continue;
            int rin = s[i - 1], rout = REV[pc[i + 1]][s[i]];
            if (RK[cc][rin][rout] < RK[cc][rin][ru]) return 0;
        }
    int t[KM], n = L + 1; memcpy(t, s, sizeof(int) * L); t[L] = REV[c][e];
    int nc = NBC[c][e];
    while (n > 0) {
        int qx[KM], qy[KM], qc[KM];
        positions(nc, t, n, qx, qy, qc);
        if (n + gdist(nc, qx[0], qy[0]) <= K) break;         /* graph distance current -> oldest */
        if (bridge) {                       /* oldest (bridge=1) or newest (bridge=2) detour v_j ~ v_{j+m} */
            int done = 0;
            for (int jj = 0; jj < n && !done; jj++)
                for (int m = 2; m <= DMAX && !done; m++) {
                    int j = bridge == 1 ? jj : n - m - jj;
                    if (j < 0 || j + m > n) continue;
                    int cc = qc[j + m], ddx = qx[j] - qx[j + m], ddy = qy[j] - qy[j + m];
                    for (int r = 0; r < DEG[cc]; r++) if (EX[cc][r] == ddx && EY[cc][r] == ddy) {
                        t[j] = r; memmove(t + j + 1, t + j + m, sizeof(int) * (n - j - m)); n -= m - 1;
                        done = 1; break;
                    }
                }
            if (done) continue;
        }
        memmove(t, t + 1, sizeof(int) * (n - 1)); n--;         /* erase oldest vertex */
    }
    *out = enc(nc, t, n);
    return 1;
}

/* hash: index-only */
static uint32_t *HV; static uint64_t HMASK, *rowp, nst = 0, scap = 1 << 16; static u128 *keys; static int hb = 20;
static uint64_t hmix(u128 k) {
    uint64_t x = (uint64_t)k ^ ((uint64_t)(k >> 64) * 0x9e3779b97f4a7c15ULL);
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x;
}
static uint32_t *lookup(u128 key, int *found) {
    uint64_t h = hmix(key) & HMASK;
    while (HV[h] != 0xFFFFFFFFu && keys[HV[h]] != key) h = (h + 1) & HMASK;
    *found = HV[h] != 0xFFFFFFFFu; return &HV[h];
}
static uint32_t insert_key(u128 ck) {
    int f; uint32_t *sl = lookup(ck, &f);
    if (f) return *sl;
    if (nst == scap) { scap += scap / 2; keys = realloc(keys, scap * sizeof(u128)); rowp = realloc(rowp, (scap + 1) * 8); }
    if (nst >= 0xFFFFFFF0ULL) { fprintf(stderr, "too many states for 32-bit indices\n"); exit(3); }
    if (!keys || !rowp) { fprintf(stderr, "out of memory (keys/rowp)\n"); exit(2); }
    uint32_t idx = (uint32_t)nst; *sl = idx; keys[nst++] = ck;
    if (nst * 10 > HMASK * 7) {
        hb++; HMASK = (1ULL << hb) - 1; free(HV);
        HV = malloc((HMASK + 1) * 4); if (!HV) { fprintf(stderr, "out of memory (hash)\n"); exit(2); }
        memset(HV, 0xFF, (HMASK + 1) * 4);
        for (uint64_t r = 0; r < nst; r++) { uint32_t *z = lookup(keys[r], &f); *z = (uint32_t)r; }
    }
    return idx;
}

/* brute-force SAW counts from a vertex of each class */
static uint64_t bf_cnt[MAXC][48];
static int bfx[48], bfy[48];
static void bf(int cl, int x, int y, int n, int Nmax) {
    bf_cnt[cl][n]++;
    if (n == Nmax) return;
    int c = cid(x, y);
    for (int d = 0; d < DEG[c]; d++) {
        int nx = x + EX[c][d], ny = y + EY[c][d];
        int ok = 1;
        for (int i = 0; i <= n; i++) if (bfx[i] == nx && bfy[i] == ny) { ok = 0; break; }
        if (ok && NRANK)                          /* same kill rule with the full walk (v_0 never kills) */
            for (int i = 1; i <= n - 1 && ok; i++) {
                int cc = cid(bfx[i], bfy[i]), ru = edge_idx(cc, nx - bfx[i], ny - bfy[i]);
                if (ru < 0) continue;
                int rin = edge_idx(cc, bfx[i - 1] - bfx[i], bfy[i - 1] - bfy[i]), rout = edge_idx(cc, bfx[i + 1] - bfx[i], bfy[i + 1] - bfy[i]);
                if (RK[cc][rin][rout] < RK[cc][rin][ru]) ok = 0;
            }
        if (!ok) continue;
        bfx[n + 1] = nx; bfy[n + 1] = ny; bf(cl, nx, ny, n + 1, Nmax);
    }
}

static void host_lattice(const char *name) {
    int tx[6] = {1, 0, -1, -1, 0, 1}, ty[6] = {0, 1, 1, 0, -1, -1};
    int sx[4] = {1, -1, 0, 0}, sy[4] = {0, 0, 1, -1};
    memset(CID, 0xFF, sizeof(CID));
    if (!strcmp(name, "kagome") || !strcmp(name, "tri")) {
        N = strcmp(name, "tri") ? 2 : 1;
        for (int x = 0; x < N; x++) for (int y = 0; y < N; y++) if (N == 1 || !(x == 1 && y == 1)) add_class(x, y);
        for (int c = 0; c < NCL; c++)                         /* host order, edges between sites */
            for (int d = 0; d < 6; d++) if (cid(RX[c] + tx[d], RY[c] + ty[d]) >= 0) {
                EX[c][DEG[c]] = tx[d]; EY[c][DEG[c]] = ty[d]; DEG[c]++; }
    } else if (!strcmp(name, "sq")) {
        N = 1; add_class(0, 0);
        for (int d = 0; d < 4; d++) { EX[0][d] = sx[d]; EY[0][d] = sy[d]; } DEG[0] = 4;
    } else {                                                  /* spec file */
        FILE *f = fopen(name, "r");
        if (!f) { fprintf(stderr, "unknown lattice / cannot open %s\n", name); exit(1); }
        int V;
        if (fscanf(f, "%d %d", &N, &V) != 2 || N < 1 || N > 16 || V < 1 || V > MAXC) { fprintf(stderr, "bad spec\n"); exit(1); }
        for (int i = 0; i < V; i++) {
            int x, y, dg;
            if (fscanf(f, "%d %d %d", &x, &y, &dg) != 3 || dg < 1 || dg > MAXD || cid(x, y) >= 0) { fprintf(stderr, "bad spec\n"); exit(1); }
            add_class(x, y); DEG[NCL - 1] = dg;
            for (int j = 0; j < dg; j++) if (fscanf(f, "%d %d", &EX[NCL - 1][j], &EY[NCL - 1][j]) != 2) { fprintf(stderr, "bad spec\n"); exit(1); }
        }
        fclose(f);
    }
    finish_lattice();
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: pt_lattice kagome|tri|sq|FILE.lat K [VALN]\n"); return 1; }
    K = atoi(argv[2]); int VALN = argc > 3 ? atoi(argv[3]) : 0;
    { const char *ep = getenv("PT_POLICY"); if (ep) POLICY = atoi(ep); }
    { const char *ep = getenv("PT_DMAX"); if (ep) DMAX = atoi(ep); }
    host_lattice(argv[1]);
    { const char *ep = getenv("KILL_RANK"); if (ep) setup_rank(ep); }
    if (NRANK && POLICY) { fprintf(stderr, "pt_lattice_w: PT_POLICY with KILL_RANK is not kill-safe\n"); exit(1); }
    if (K < 1 || K - 1 > 113 / BITS || K + 2 > KM || DMAX < 2 || VALN > 46) { fprintf(stderr, "K/DMAX/VALN out of range\n"); return 1; }
    build_dist();

    HMASK = (1ULL << hb) - 1; HV = malloc((HMASK + 1) * 4); memset(HV, 0xFF, (HMASK + 1) * 4);
    keys = malloc(scap * sizeof(u128)); rowp = malloc((scap + 1) * 8);
    uint64_t ncap = 1 << 18, ntr = 0;
    uint32_t *col = malloc(ncap * 4), *alt = malloc(ncap * 4), *alt2 = POLICY == 3 ? malloc(ncap * 4) : NULL;
    /* roots: one per vertex class (walks start at a vertex of each class) */
    int nroot = 0; uint32_t roots[MAXC];
    for (int c = 0; c < NCL; c++) roots[nroot++] = insert_key(enc(c, NULL, 0));
    int s[KM];
    for (uint64_t q = 0; q < nst; q++) {
        rowp[q] = ntr;
        int c, L = dec(keys[q], s, &c);
        for (int e = 0; e < DEG[c]; e++) {
            u128 ck, ck1;
            if (!child(c, s, L, e, 0, &ck)) continue;
            uint32_t i0 = insert_key(ck), i1 = i0, i2 = i0;
            if (POLICY == 1 || POLICY == 2) { child(c, s, L, e, POLICY, &ck1); i1 = insert_key(ck1); }
            if (POLICY == 3) { child(c, s, L, e, 1, &ck1); i1 = insert_key(ck1); child(c, s, L, e, 2, &ck1); i2 = insert_key(ck1); }
            if (ntr + 1 > ncap) { ncap += ncap / 2; col = realloc(col, ncap * 4); alt = realloc(alt, ncap * 4);
                if (alt2) alt2 = realloc(alt2, ncap * 4);
                if (!col || !alt || (POLICY == 3 && !alt2)) { fprintf(stderr, "out of memory (transitions)\n"); exit(2); } }
            col[ntr] = i0; alt[ntr] = i1; if (alt2) alt2[ntr] = i2; ntr++;
        }
    }
    rowp[nst] = ntr; free(HV); free(keys);
    if (NRANK) printf("kill_rank %s ", getenv("KILL_RANK"));
    printf("lattice %s k %d policy %d dmax %d classes %d bits %d states %llu transitions %llu\n", argv[1], K, POLICY,
           DMAX, NCL, BITS, (unsigned long long)nst, (unsigned long long)ntr);
    if (getenv("DUMP")) {   /* hard-core project: CSR dump (multiplicities 1) for src/w_check.c */
        FILE *fo = fopen(getenv("DUMP"), "wb"); uint8_t one = 1;
        fwrite(&nst, 8, 1, fo); fwrite(&ntr, 8, 1, fo);
        fwrite(rowp, 8, nst + 1, fo); fwrite(col, 4, ntr, fo);
        for (uint64_t t = 0; t < ntr; t++) fwrite(&one, 1, 1, fo);
        fclose(fo); printf("dumped\n"); return 0;
    }

    /* validation: automaton walk counts (PT choice) vs brute force, per root class */
    if (VALN) {
        uint64_t *v = malloc(nst * 8), *w = malloc(nst * 8);
        for (int r = 0; r < nroot; r++) {
            memset(bf_cnt[r], 0, sizeof(bf_cnt[r])); bfx[0] = RX[r]; bfy[0] = RY[r]; bf(r, RX[r], RY[r], 0, VALN);
            for (uint64_t i = 0; i < nst; i++) v[i] = 1;
            printf("class %d: n a_n c_n:", r);
            int ok = 1;
            for (int n = 1; n <= VALN; n++) {
                for (uint64_t i = 0; i < nst; i++) { uint64_t acc = 0;
                    for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += v[col[t]];
                    w[i] = acc; }
                uint64_t *z = v; v = w; w = z;
                printf(" %d:%llu/%llu", n, (unsigned long long)v[roots[r]], (unsigned long long)bf_cnt[r][n]);
                if (n <= K && v[roots[r]] != bf_cnt[r][n]) ok = 0;
                if (v[roots[r]] < bf_cnt[r][n]) ok = -1;
            }
            printf("  %s\n", ok == 1 ? "OK (a_n = c_n for n <= K)" : ok == 0 ? "MISMATCH n<=K" : "INVALID a_n < c_n");
        }
        free(v); free(w);
    }

    /* power iteration (+ policy iteration) */
    double *v = malloc(nst * 8), *w = malloc(nst * 8), lam = 0, lamold;
    if (!v || !w) { fprintf(stderr, "out of memory (vectors)\n"); exit(2); }
    for (uint64_t i = 0; i < nst; i++) v[i] = 1.0;
    int prnd = 0;
    for (;;) {
        lamold = -1;
        for (int it = 0; it < 50000; it++) {
            double mx = 0;
            #pragma omp parallel for schedule(static) reduction(max:mx)
            for (long long i = 0; i < (long long)nst; i++) {
                double acc = v[i];
                for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += v[col[t]];
                w[i] = acc; if (acc > mx) mx = acc;
            }
            for (uint64_t i = 0; i < nst; i++) w[i] /= mx;
            double *z = v; v = w; w = z;
            lam = mx - 1.0;
            if (fabs(lam - lamold) < 1e-14 && it > 50) break;
            lamold = lam;
        }
        if (!POLICY) break;
        uint64_t sw = 0;
        for (uint64_t t = 0; t < ntr; t++) {     /* legal set {col, alt, alt2}: move its argmin into col */
            if (v[alt[t]] < v[col[t]] * (1.0 - 1e-12)) { uint32_t z = col[t]; col[t] = alt[t]; alt[t] = z; sw++; }
            if (alt2 && v[alt2[t]] < v[col[t]] * (1.0 - 1e-12)) { uint32_t z = col[t]; col[t] = alt2[t]; alt2[t] = z; sw++; }
        }
        printf("policy round %d: lam %.12f switched %llu\n", prnd, lam, (unsigned long long)sw);
        if (!sw || ++prnd >= 40) break;
    }
    free(alt); free(alt2);
    /* reachable from any root */
    uint8_t *reach = calloc(nst, 1);
    { uint32_t *st = malloc(nst * 4); uint64_t sp = 0;
      for (int r = 0; r < nroot; r++) { reach[roots[r]] = 1; st[sp++] = roots[r]; }
      while (sp) { uint32_t i = st[--sp];
        for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) if (!reach[col[t]]) { reach[col[t]] = 1; st[sp++] = col[t]; } }
      free(st); }
    { uint64_t nr = 0; for (uint64_t i = 0; i < nst; i++) nr += reach[i];
      printf("reachable states %llu\n", (unsigned long long)nr); }
    if (POLICY && VALN) {        /* walk counts of the FINAL automaton (must be >= c_n) */
        uint64_t *a = (uint64_t *)w, *b = malloc(nst * 8);       /* w is free here */
        if (b) for (int r = 0; r < nroot; r++) {
            for (uint64_t i = 0; i < nst; i++) a[i] = 1;
            int ok = 1, nmax = VALN; printf("class %d a_n_final:", r);
            for (int n = 1; n <= nmax; n++) {
                for (uint64_t i = 0; i < nst; i++) { uint64_t acc = 0;
                    for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += a[col[t]];
                    b[i] = acc; }
                uint64_t *z = a; a = b; b = z;
                printf(" %llu", (unsigned long long)a[roots[r]]);
                if (a[roots[r]] < bf_cnt[r][n]) ok = 0;
            }
            printf("  %s\n", ok ? "OK (>= c_n)" : "INVALID a_n < c_n");
            if (a != (uint64_t *)w) { uint64_t *z = a; a = b; b = z; }   /* keep w's buffer as 'a' */
        }
        free(b);
    }
    /* certificate */
    uint64_t *x = (uint64_t *)w;
    for (uint64_t i = 0; i < nst; i++) x[i] = (uint64_t)floor(v[i] * 1099511627776.0) + 1;
    { uint64_t LPN = (uint64_t)ceil(lam * (1.0 + 1e-10) * 1073741824.0); int pass, ch = 1;
      for (pass = 0; pass < 10000 && ch; pass++) { ch = 0;
        for (uint64_t i = 0; i < nst; i++) { if (!reach[i]) continue; u128 acc = 0;
          for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += x[col[t]];
          u128 need = ((acc << 30) + LPN - 1) / LPN;
          if (need > ((u128)1 << 58)) { ch = 0; pass = 10000; break; }
          if (need > x[i]) { x[i] = (uint64_t)need; ch = 1; } } }
      printf("refine_passes %d\n", pass); }
    uint64_t bn = 0, bd = 1;
    for (uint64_t i = 0; i < nst; i++) { if (!reach[i]) continue; uint64_t acc = 0;
        for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += x[col[t]];
        if ((u128)acc * bd > (u128)bn * x[i]) { bn = acc; bd = x[i]; } }
    u128 p10 = 10000000000ULL, num = (u128)bn * p10, q = num / bd; if (q * bd < num) q++;
    printf("float_lam %.12f\n", lam);
    printf("certified mu <= %llu/%llu = %llu.%010llu (rounded up)\n", (unsigned long long)bn,
           (unsigned long long)bd, (unsigned long long)(q / p10), (unsigned long long)(q % p10));
    return 0;
}
