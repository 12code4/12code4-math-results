/* coxeter_pt.c -- Ponitz-Tittmann memory automaton with detour-contraction choices (policy 3) for SAWs
 * on the Cayley graph of a rank-3 affine Coxeter group with its standard generators:
 *     G2~ (m = 2, 3, 6)  ->  the 4.6.12 lattice (truncated trihexagonal tiling)
 *     B2~ (m = 2, 4, 4)  ->  the 4.8^2 lattice (truncated square tiling)
 *     A2~ (m = 3, 3, 3)  ->  the honeycomb 6^3 (sanity: mu = sqrt(2+sqrt2))
 * Written 2026-12-08 (overnight SAW lead, Claude), new code; no lines shared with pt_lattice.c.
 *
 * Group: the affine Weyl group acting on the plane by integer affine maps in the coordinates
 * (a, b) = (S*alpha1(x), S*alpha2(x)); a vertex g of the Cayley graph is identified with the point g(c),
 * c an interior point of the fundamental alcove (trivial stabiliser, so g -> g(c) is injective).
 * Because the group acts simply transitively on the vertices, a state is just the remembered suffix
 * as a word in the generators (oldest step first), with the walker at the end; this lumps all vertex
 * classes into one (exact: left translations are graph automorphisms).
 * Rules (as in pt_lattice.c, re-implemented): a step s_t is allowed iff the new vertex is not a
 * remembered vertex.  After appending, while  n + d(oldest, current) > K  (d = Cayley-graph distance,
 * from a BFS table): in mode 1 / 2 contract the oldest / newest detour v_j ~ v_{j+m} (adjacent,
 * 2 <= m <= DMAX; search order jj = 0.., m = 2..DMAX, j = jj or n-m-jj), else forget the oldest vertex.
 * Every child remembers only visited vertices: Lemma U.  Policy iteration over modes {0,1,2} per
 * transition (minimal Perron coordinate), exact integer Collatz-Wielandt certificate on the set
 * reachable from the root under the final policy.
 * Usage: coxeter_pt G2|B2|A2 K [DMAX=5]  env: VALN (brute-force check length, default 0), XOUT, CHOICEOUT
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef unsigned __int128 u128;

typedef struct { int64_t m00, m01, m10, m11, t0, t1; } Aff;
static Aff GEN[3]; static int64_t C0 = 1, C1 = 1; static int K, DMAX = 5;
static inline Aff comp(Aff f, Aff g) { /* f o g */
    Aff h; h.m00 = f.m00 * g.m00 + f.m01 * g.m10; h.m01 = f.m00 * g.m01 + f.m01 * g.m11;
    h.m10 = f.m10 * g.m00 + f.m11 * g.m10; h.m11 = f.m10 * g.m01 + f.m11 * g.m11;
    h.t0 = f.m00 * g.t0 + f.m01 * g.t1 + f.t0; h.t1 = f.m10 * g.t0 + f.m11 * g.t1 + f.t1; return h;
}
static inline void app(Aff f, int64_t x, int64_t y, int64_t *ox, int64_t *oy) { *ox = f.m00 * x + f.m01 * y + f.t0; *oy = f.m10 * x + f.m11 * y + f.t1; }
static const Aff ID = {1, 0, 0, 1, 0, 0};

/* ---- point -> distance table (BFS of the Cayley graph from the identity) ---- */
static int64_t *DPX, *DPY; static int *DPD; static uint64_t DPM;
static inline uint64_t pmix(int64_t x, int64_t y) { uint64_t h = (uint64_t)x * 0x9E3779B97F4A7C15ULL ^ ((uint64_t)y + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL; h ^= h >> 31; return h; }
static int dget(int64_t x, int64_t y) { uint64_t h = pmix(x, y) & DPM; while (DPD[h] >= 0) { if (DPX[h] == x && DPY[h] == y) return DPD[h]; h = (h + 1) & DPM; } return -1; }
static void dput(int64_t x, int64_t y, int d) { uint64_t h = pmix(x, y) & DPM; while (DPD[h] >= 0) h = (h + 1) & DPM; DPX[h] = x; DPY[h] = y; DPD[h] = d; }
static void build_dist(int R) {
    DPM = (1ULL << 22) - 1; DPX = malloc((DPM + 1) * 8); DPY = malloc((DPM + 1) * 8); DPD = malloc((DPM + 1) * 4);
    for (uint64_t i = 0; i <= DPM; i++) DPD[i] = -1;
    int64_t *qx = malloc(8 << 20), *qy = malloc(8 << 20); int *qd = malloc(4 << 20); long h = 0, t = 0;
    qx[t] = C0; qy[t] = C1; qd[t] = 0; t++; dput(C0, C1, 0);
    while (h < t) {
        int64_t x = qx[h], y = qy[h]; int d = qd[h]; h++;
        if (d >= R) continue;
        for (int g = 0; g < 3; g++) {       /* neighbour of vertex p=h(c) along generator g is h(s_g(c)); we BFS over */
            /* right multiplication needs h; instead BFS by left action: the set {g(c)} with d = word length is the
               same as BFS over points using x -> s_g(x) (left multiplication), since length(s_g h) differs by 1 */
            int64_t nx, ny; app(GEN[g], x, y, &nx, &ny);
            if (dget(nx, ny) < 0) { dput(nx, ny, d + 1); qx[t] = nx; qy[t] = ny; qd[t] = d + 1; t++; if (t >= (1 << 20)) { fprintf(stderr, "dist queue\n"); exit(2); } }
        }
    }
    free(qx); free(qy); free(qd);
}
/* ell(g) = BFS distance of g(c) from c under left multiplication = word length of g = d(1, g) */
static inline int ell_pt(int64_t x, int64_t y) { int d = dget(x, y); if (d < 0) { fprintf(stderr, "dist table too small\n"); exit(2); } return d; }

/* ---- words: L (6 bits) | first generator (2 bits) | then 1 bit per step: next = the other generator ---- */
static inline uint64_t enc(const int8_t *w, int L) {
    if (L == 0) return 0;
    uint64_t k = ((uint64_t)L << 58) | ((uint64_t)w[0] << 56);
    for (int i = 1; i < L; i++) { int a = w[i - 1], b = w[i]; int lo = a == 0 ? 1 : 0; int bit = (b != lo); k |= (uint64_t)bit << (55 - (i - 1)); }
    return k;
}
static inline int dec(uint64_t k, int8_t *w) {
    int L = (int)(k >> 58); if (!L) return 0; w[0] = (int8_t)((k >> 56) & 3);
    for (int i = 1; i < L; i++) { int a = w[i - 1]; int lo = a == 0 ? 1 : 0, hi = 3 - a - lo; int bit = (int)((k >> (55 - (i - 1))) & 1); w[i] = (int8_t)(bit ? hi : lo); }
    return L;
}

/* frame: g_j = s_{w0}...s_{w(j-1)}, points q_j = g_j(c) */
static inline void frame(const int8_t *w, int n, Aff *g, int64_t *qx, int64_t *qy) {
    g[0] = ID; qx[0] = C0; qy[0] = C1;
    for (int j = 1; j <= n; j++) { g[j] = comp(g[j - 1], GEN[w[j - 1]]); app(g[j], C0, C1, &qx[j], &qy[j]); }
}
/* child of word w (length L) under generator t, mode m; returns -1 if forbidden, else new length (word in e) */
static int child(const int8_t *w, int L, int t, int m, int8_t *e) {
    Aff g[64]; int64_t qx[64], qy[64];
    frame(w, L, g, qx, qy);
    { int64_t sx, sy, nx, ny; app(GEN[t], C0, C1, &sx, &sy); app(g[L], sx, sy, &nx, &ny);
      for (int j = 0; j < L; j++) if (qx[j] == nx && qy[j] == ny) return -1; }
    int n = L + 1; memcpy(e, w, L); e[L] = (int8_t)t;
    for (;;) {
        frame(e, n, g, qx, qy);
        if (n + ell_pt(qx[n], qy[n]) <= K) return n;
        if (m) {
            int done = 0;
            for (int jj = 0; jj < n && !done; jj++)
                for (int mm = 2; mm <= DMAX && !done; mm++) {
                    int j = m == 1 ? jj : n - mm - jj;
                    if (j < 0 || j + mm > n) continue;
                    for (int u = 0; u < 3; u++) {
                        int64_t sx, sy, px, py; app(GEN[u], C0, C1, &sx, &sy); app(g[j], sx, sy, &px, &py);
                        if (px == qx[j + mm] && py == qy[j + mm]) { e[j] = (int8_t)u; memmove(e + j + 1, e + j + mm, n - j - mm); n -= mm - 1; done = 1; break; }
                    }
                }
            if (done) continue;
        }
        memmove(e, e + 1, n - 1); n--;
    }
}

/* ---- hash key -> index ---- */
static uint64_t *KEY, NS = 0, CAP; static uint32_t *HT; static uint64_t HM; static int HB = 20;
static inline uint64_t hh(uint64_t x) { x ^= x >> 31; x *= 0x7fb5d329728ea185ULL; x ^= x >> 27; x *= 0x81dadef4bc2dd44dULL; x ^= x >> 33; return x; }
static void rehash(void) { free(HT); HM = (1ULL << HB) - 1; HT = malloc((HM + 1) * 4); memset(HT, 0xff, (HM + 1) * 4);
    for (uint64_t i = 0; i < NS; i++) { uint64_t h = hh(KEY[i]) & HM; while (HT[h] != 0xffffffffu) h = (h + 1) & HM; HT[h] = (uint32_t)i; } }
static uint32_t getidx(uint64_t k) {
    uint64_t h = hh(k) & HM;
    while (HT[h] != 0xffffffffu) { if (KEY[HT[h]] == k) return HT[h]; h = (h + 1) & HM; }
    if (NS == CAP) { CAP += CAP / 2; KEY = realloc(KEY, CAP * 8); if (!KEY) { fprintf(stderr, "oom keys\n"); exit(2); } }
    KEY[NS] = k; HT[h] = (uint32_t)NS; NS++;
    if (NS * 10 > (HM + 1) * 7) { HB++; rehash(); }
    return (uint32_t)(NS - 1);
}

/* brute-force SAW counts from the identity */
static uint64_t CN[64]; static int VALN = 0;
static int64_t PX[64], PY[64];
static void dfs(Aff g, int n) {
    CN[n]++; if (n == VALN) return;
    for (int t = 0; t < 3; t++) {
        Aff h = comp(g, GEN[t]); int64_t x, y; app(h, C0, C1, &x, &y);
        int ok = 1; for (int j = 0; j <= n; j++) if (PX[j] == x && PY[j] == y) { ok = 0; break; }
        if (!ok) continue; PX[n + 1] = x; PY[n + 1] = y; dfs(h, n + 1);
    }
}

#define NOCH 0xffffffffu
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: coxeter_pt G2|B2|A2 K [DMAX]\n"); return 1; }
    int64_t S;
    if (!strcmp(argv[1], "G2")) { S = 7; GEN[0] = (Aff){1, 0, -3, -1, 0, 7}; GEN[1] = (Aff){-1, 0, 3, 1, 0, 0}; GEN[2] = (Aff){1, 1, 0, -1, 0, 0}; }
    else if (!strcmp(argv[1], "B2")) { S = 4; GEN[0] = (Aff){1, 0, -1, -1, 0, 4}; GEN[1] = (Aff){-1, 0, 1, 1, 0, 0}; GEN[2] = (Aff){1, 2, 0, -1, 0, 0}; }
    else if (!strcmp(argv[1], "A2")) { S = 3; GEN[0] = (Aff){0, -1, -1, 0, 3, 3}; GEN[1] = (Aff){-1, 0, 1, 1, 0, 0}; GEN[2] = (Aff){1, 1, 0, -1, 0, 0}; }
    else { fprintf(stderr, "group?\n"); return 1; }
    (void)S;
    K = atoi(argv[2]); if (argc > 3) DMAX = atoi(argv[3]);
    if (K < 2 || K > 56) { fprintf(stderr, "K range\n"); return 1; }
    VALN = getenv("VALN") ? atoi(getenv("VALN")) : 0;
    double t0 = omp_get_wtime();
    build_dist(K + 4);
    /* sanity: involutions, orders of products, injectivity at small radius */
    for (int i = 0; i < 3; i++) { Aff a = comp(GEN[i], GEN[i]); if (a.m00 != 1 || a.m01 || a.m10 || a.m11 != 1 || a.t0 || a.t1) { fprintf(stderr, "not involution\n"); return 1; } }
    printf("group %s: orders of s_i s_j:", argv[1]);
    for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++) { Aff p = comp(GEN[i], GEN[j]), q = p; int o = 1; while (o < 20) { int64_t x, y; app(q, C0, C1, &x, &y); if (x == C0 && y == C1) break; q = comp(q, p); o++; } printf(" m%d%d=%d", i, j, o); }
    printf("  K %d DMAX %d\n", K, DMAX); fflush(stdout);
    if (VALN) { PX[0] = C0; PY[0] = C1; dfs(ID, 0); printf("c_n(brute):"); for (int i = 1; i <= VALN; i++) printf(" %llu", (unsigned long long)CN[i]); printf("\n"); fflush(stdout); }

    /* ---- build: per state 2 direction slots (the two generators != last; root: 3, handled as 3 slots) ---- */
    CAP = 1 << 20; KEY = malloc(CAP * 8); rehash(); getidx(0);
    uint64_t ccap = 1 << 20; uint32_t *ch = malloc(ccap * 6 * 4);   /* ch[q*6 + d*3 + m] */
    uint32_t rootch[3][3];
    for (uint64_t q = 0; q < NS; q++) {
        int8_t w[64], e[64]; int L = dec(KEY[q], w);
        if (q * 6 + 6 > ccap * 6) { ccap += ccap / 2; ch = realloc(ch, ccap * 6 * 4); if (!ch) { fprintf(stderr, "oom ch\n"); return 2; } }
        int nd = 0;
        for (int t = 0; t < 3; t++) {
            if (L && t == w[L - 1]) continue;       /* immediate reversal: always forbidden (previous vertex remembered) */
            uint32_t c3[3];
            for (int m = 0; m < 3; m++) { int n = child(w, L, t, m, e); c3[m] = n < 0 ? NOCH : getidx(enc(e, n)); }
            if (q == 0) { memcpy(rootch[t], c3, sizeof c3); }
            else { memcpy(&ch[q * 6 + nd * 3], c3, sizeof c3); }
            nd++;
        }
        if (q == 0) for (int i = 0; i < 6; i++) ch[i] = NOCH;
        if ((q & ((1 << 24) - 1)) == 0 && q) { printf("  build q=%llu NS=%llu [%.0fs]\n", (unsigned long long)q, (unsigned long long)NS, omp_get_wtime() - t0); fflush(stdout); }
    }
    uint64_t n = NS;
    free(HT); HT = NULL;
    printf("states %llu build %.1fs\n", (unsigned long long)n, omp_get_wtime() - t0); fflush(stdout);
    uint8_t *md = calloc(n * 2, 1); uint8_t rmd[3] = {0, 0, 0};
    double *v = malloc(n * 8), *u = malloc(n * 8); if (!md || !v || !u) { fprintf(stderr, "oom v\n"); return 2; }
#define CH(q, d) ((q) ? ch[(q) * 6 + (d) * 3 + md[(q) * 2 + (d)]] : rootch[d][rmd[d]])
#define ND(q) ((q) ? 2 : 3)
    /* a_n of the plain automaton */
    {
        uint64_t *f = (uint64_t *)v, *g2 = (uint64_t *)u; for (uint64_t i = 0; i < n; i++) f[i] = 1;
        printf("a_n(plain):");
        for (int s = 1; s <= (K < 30 ? K : 30); s++) {
            #pragma omp parallel for schedule(static)
            for (uint64_t q = 0; q < n; q++) { uint64_t a = 0; for (int d = 0; d < ND(q); d++) { uint32_t c = CH(q, d); if (c != NOCH) a += f[c]; } g2[q] = a; }
            uint64_t *z = f; f = g2; g2 = z; printf(" %llu", (unsigned long long)f[0]);
        }
        printf("\n"); fflush(stdout);
    }
    for (uint64_t i = 0; i < n; i++) v[i] = 1;
    double lam = 0;
    for (int rnd = 0; rnd < 80; rnd++) {
        double old = -1; int it;
        for (it = 0; it < 200000; it++) {
            double mx = 0;
            #pragma omp parallel for schedule(static) reduction(max:mx)
            for (uint64_t q = 0; q < n; q++) { double a = v[q]; for (int d = 0; d < ND(q); d++) { uint32_t c = CH(q, d); if (c != NOCH) a += v[c]; } u[q] = a; if (a > mx) mx = a; }
            #pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < n; i++) v[i] = u[i] / mx;
            lam = mx - 1;
            if (it > 50 && fabs(lam - old) < 1e-14) break;
            old = lam;
        }
        uint64_t sw = 0;
        #pragma omp parallel for schedule(static) reduction(+:sw)
        for (uint64_t q = 1; q < n; q++) for (int d = 0; d < 2; d++) {
            uint32_t *c3 = &ch[q * 6 + d * 3]; if (c3[0] == NOCH) continue;
            int cur = md[q * 2 + d], b = cur;
            for (int m = 0; m < 3; m++) if (v[c3[m]] < v[c3[b]] * (1 - 1e-12)) b = m;
            if (b != cur) { md[q * 2 + d] = (uint8_t)b; sw++; }
        }
        for (int d = 0; d < 3; d++) { int cur = rmd[d], b = cur; for (int m = 0; m < 3; m++) if (v[rootch[d][m]] < v[rootch[d][b]] * (1 - 1e-12)) b = m; if (b != cur) { rmd[d] = b; sw++; } }
        printf("round %d iters %d lam %.12f switched %llu [%.0fs]\n", rnd, it, lam, (unsigned long long)sw, omp_get_wtime() - t0); fflush(stdout);
        if (!sw) break;
    }
    /* reachable set from the root under the final policy */
    uint8_t *R = calloc(n, 1); uint64_t nr = 0;
    { uint32_t *st = (uint32_t *)u; uint64_t sp = 0; st[sp++] = 0; R[0] = 1;
      while (sp) { uint32_t i = st[--sp]; for (int d = 0; d < ND(i); d++) { uint32_t c = CH(i, d); if (c != NOCH && !R[c]) { R[c] = 1; st[sp++] = c; } } }
      for (uint64_t i = 0; i < n; i++) nr += R[i]; }
    printf("reachable %llu\n", (unsigned long long)nr);
    uint64_t *x = (uint64_t *)u;
    for (uint64_t i = 0; i < n; i++) x[i] = (uint64_t)floor(v[i] * 1099511627776.0) + 1;
    { uint64_t LP = (uint64_t)ceil(lam * (1 + 1e-10) * 1073741824.0); int pass, chg = 1;
      for (pass = 0; pass < 20000 && chg; pass++) { chg = 0;
        for (uint64_t i = 0; i < n; i++) { if (!R[i]) continue; u128 a = 0; for (int d = 0; d < ND(i); d++) { uint32_t c = CH(i, d); if (c != NOCH) a += x[c]; }
          u128 need = ((a << 30) + LP - 1) / LP; if (need > ((u128)1 << 60)) { printf("refinement diverged\n"); return 3; } if (need > x[i]) { x[i] = (uint64_t)need; chg = 1; } } }
      printf("refine passes %d\n", pass); }
    uint64_t bn = 0, bd = 1, zero = 0;
    for (uint64_t i = 0; i < n; i++) { if (!R[i]) continue; if (!x[i]) zero++; u128 a = 0; for (int d = 0; d < ND(i); d++) { uint32_t c = CH(i, d); if (c != NOCH) a += x[c]; }
        if (a * bd > (u128)bn * x[i]) { bn = (uint64_t)a; bd = x[i]; } }
    u128 num = (u128)bn * 10000000000ULL, qq = num / bd; if (qq * bd < num) qq++;
    printf("float_lam %.12f\ncertified mu <= %llu/%llu = %llu.%010llu (rounded up)%s\n", lam, (unsigned long long)bn, (unsigned long long)bd,
           (unsigned long long)(qq / 10000000000ULL), (unsigned long long)(qq % 10000000000ULL), zero ? " ZERO X!" : "");
    if (getenv("XOUT")) { FILE *fo = fopen(getenv("XOUT"), "wb"); fwrite(&n, 8, 1, fo); fwrite(x, 8, n, fo); fclose(fo); }
    if (getenv("CHOICEOUT")) { FILE *fo = fopen(getenv("CHOICEOUT"), "wb"); fwrite(&n, 8, 1, fo); fwrite(rmd, 1, 3, fo); fwrite(md, 1, n * 2, fo); fclose(fo); }
    printf("wall %.1fs\n", omp_get_wtime() - t0);
    return 0;
}
