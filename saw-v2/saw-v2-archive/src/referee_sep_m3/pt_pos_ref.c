/* pt_pos_ref.c -- machine-3 referee (2026-11-26) of the pt_lattice.c upper bound for 3^4.6.
 * Written from the specification in pt_lattice.c's header and JOURNAL Entries 4/10/11, with a
 * DIFFERENT state representation and different data structures:
 *   state = (class of the current vertex, list of remembered vertex POSITIONS relative to the current
 *           vertex, oldest first), packed as signed 6-bit coordinates into four 64-bit words;
 *   the class of a remembered vertex is recovered from its absolute position mod N (not from an
 *   edge-index chain); adjacency = "displacement is in the edge list of the class at that position";
 *   graph distance by an unbounded-radius BFS of depth <= K over a hash of positions (no box);
 *   own hash table (64-bit tags, quadratic probing), 32-bit row offsets, explicit capacity checks.
 * Semantics replicated on purpose (so that state numbering and the float iteration are bit-identical
 * and the printed rational can be compared exactly): BFS insertion order (edge order of the .lat, PT
 * child, then oldest-detour child, then newest-detour child), trimming "pop oldest while
 * n + d(current, oldest) > K", detour search order (oldest: min j then min m; newest: max j+m then min
 * m), shifted power iteration, policy switch rule, and the integer Collatz-Wielandt certificate.
 * Usage: pt_pos_ref FILE.lat K POLICY DMAX      Build: gcc -O2 -o pt_pos_ref pt_pos_ref.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define MC 16
#define MD 8
#define ML 24
static int N, NC, K, POL, DMAX, cx[MC], cy[MC], dg[MC], ex[MC][MD], ey[MC][MD], cls_at[16][16];
static int mod(int a) { int r = a % N; return r < 0 ? r + N : r; }
static int clsof(int x, int y) { return cls_at[mod(x)][mod(y)]; }
static int adjacent(int ax, int ay, int bx, int by) {      /* absolute positions a, b */
    int c = clsof(ax, ay);
    for (int e = 0; e < dg[c]; e++) if (ax + ex[c][e] == bx && ay + ey[c][e] == by) return 1;
    return 0;
}

/* ---- distance: per class, open-addressing map (dx,dy) -> d for d <= K ---- */
typedef struct { int32_t x, y, d, used; } DE;
static DE *dmap[MC]; static uint32_t dmask;
static uint32_t ph(int x, int y) { uint32_t h = (uint32_t)x * 2654435761u ^ (uint32_t)y * 40503u; h ^= h >> 15; h *= 2246822519u; h ^= h >> 13; return h; }
static DE *dslot(int c, int x, int y) {
    uint32_t h = ph(x, y) & dmask;
    while (dmap[c][h].used && (dmap[c][h].x != x || dmap[c][h].y != y)) h = (h + 1) & dmask;
    return &dmap[c][h];
}
static void build_dist(void) {
    dmask = (1u << 16) - 1;
    int *qx = malloc(sizeof(int) * 65536), *qy = malloc(sizeof(int) * 65536);
    for (int c = 0; c < NC; c++) {
        dmap[c] = calloc(dmask + 1, sizeof(DE));
        int h = 0, t = 0; DE *s = dslot(c, 0, 0); s->used = 1; s->x = s->y = s->d = 0; qx[t] = 0; qy[t] = 0; t++;
        while (h < t) {
            int x = qx[h], y = qy[h]; h++;
            int d = dslot(c, x, y)->d; if (d >= K) continue;
            int cc = clsof(cx[c] + x, cy[c] + y);
            for (int e = 0; e < dg[cc]; e++) {
                int nx = x + ex[cc][e], ny = y + ey[cc][e]; DE *z = dslot(c, nx, ny);
                if (z->used) continue;
                z->used = 1; z->x = nx; z->y = ny; z->d = d + 1;
                if (t >= 65536 || t * 2 > (int)dmask) { fprintf(stderr, "dist overflow\n"); exit(2); }
                qx[t] = nx; qy[t] = ny; t++;
            }
        }
    }
    free(qx); free(qy);
}
static int dist(int c, int x, int y) { DE *z = dslot(c, x, y); return z->used ? z->d : 1 << 20; }

/* ---- keys: 4 x 64 bit: w0 = class(8) | len(8) | ...; coordinates packed 12 bits per vertex ---- */
typedef struct { uint64_t w[4]; } Key;
static Key mk(int c, const int *px, const int *py, int n) {   /* px,py relative to current, oldest first */
    Key k; memset(&k, 0, sizeof k); k.w[0] = (uint64_t)c | ((uint64_t)n << 8);
    int bit = 16;
    for (int i = 0; i < n; i++) {
        if (px[i] < -32 || px[i] > 31 || py[i] < -32 || py[i] > 31) { fprintf(stderr, "coord range\n"); exit(2); }
        uint64_t v = ((uint64_t)(px[i] & 63)) | ((uint64_t)(py[i] & 63) << 6);
        int w = bit / 64, o = bit % 64;
        k.w[w] |= v << o; if (o > 52) k.w[w + 1] |= v >> (64 - o);
        bit += 12;
    }
    if (bit > 256) { fprintf(stderr, "key too long\n"); exit(2); }
    return k;
}
static int unmk(Key k, int *c, int *px, int *py) {
    *c = (int)(k.w[0] & 255); int n = (int)((k.w[0] >> 8) & 255), bit = 16;
    for (int i = 0; i < n; i++) {
        int w = bit / 64, o = bit % 64; uint64_t v = k.w[w] >> o; if (o > 52) v |= k.w[w + 1] << (64 - o);
        int a = (int)(v & 63), b = (int)((v >> 6) & 63);
        px[i] = a >= 32 ? a - 64 : a; py[i] = b >= 32 ? b - 64 : b; bit += 12;
    }
    return n;
}
static int keq(const Key *a, const Key *b) { return !memcmp(a, b, sizeof(Key)); }
static uint64_t khash(const Key *k) {
    uint64_t h = 0x243f6a8885a308d3ULL;
    for (int i = 0; i < 4; i++) { h ^= k->w[i]; h *= 0x100000001b3ULL; h ^= h >> 29; h *= 0xbf58476d1ce4e5b9ULL; h ^= h >> 32; }
    return h;
}
static Key *KS; static uint64_t ns, kcap; static uint32_t *HT; static uint64_t hcap;
static void rehash(void) {
    hcap *= 2; free(HT); HT = malloc(hcap * 4); if (!HT) { fprintf(stderr, "oom ht\n"); exit(2); }
    memset(HT, 0xff, hcap * 4);
    for (uint64_t i = 0; i < ns; i++) {
        uint64_t h = khash(&KS[i]) & (hcap - 1), step = 1;
        while (HT[h] != 0xffffffffu) { h = (h + step) & (hcap - 1); step++; }
        HT[h] = (uint32_t)i;
    }
}
static uint32_t ins(Key k) {
    uint64_t h = khash(&k) & (hcap - 1), step = 1;
    while (HT[h] != 0xffffffffu) { if (keq(&KS[HT[h]], &k)) return HT[h]; h = (h + step) & (hcap - 1); step++; }
    if (ns >= 0xfffffff0ULL) { fprintf(stderr, "too many states\n"); exit(3); }
    if (ns == kcap) { kcap += kcap / 4; KS = realloc(KS, kcap * sizeof(Key)); if (!KS) { fprintf(stderr, "oom keys\n"); exit(2); } }
    KS[ns] = k; HT[h] = (uint32_t)ns; ns++;
    if (ns * 2 > hcap) rehash();
    return (uint32_t)(ns - 1);
}

/* ---- child ---- */
/* mode 0: PT; 1: contract oldest detour first; 2: newest. Returns 0 if the step is forbidden. */
static int child(int c, const int *rx, const int *ry, int n, int e, int mode, Key *out) {
    int dx = ex[c][e], dy = ey[c][e];
    for (int i = 0; i < n; i++) if (rx[i] == dx && ry[i] == dy) return 0;
    /* path p_0..p_m in coordinates relative to the OLD current vertex (at 0,0); absolute = + (cx[c],cy[c]) */
    int px[ML], py[ML], m = 0;
    for (int i = 0; i < n; i++) { px[m] = rx[i]; py[m] = ry[i]; m++; }
    px[m] = 0; py[m] = 0; m++; px[m] = dx; py[m] = dy; m++;      /* m points, last = new current */
    int ax = cx[c], ay = cy[c];
    int nc = clsof(ax + dx, ay + dy);
    for (;;) {
        int steps = m - 1;
        if (steps == 0) break;
        if (steps + dist(nc, px[0] - dx, py[0] - dy) <= K) break;
        int done = 0;
        if (mode) {
            int bj = -1, bm = -1;
            for (int j = 0; j <= steps; j++) for (int mm = 2; mm <= DMAX && j + mm <= steps; mm++)
                if (adjacent(ax + px[j + mm], ay + py[j + mm], ax + px[j], ay + py[j])) {
                    int better;
                    if (bj < 0) better = 1;
                    else if (mode == 1) better = (j < bj) || (j == bj && mm < bm);
                    else better = (j + mm > bj + bm) || (j + mm == bj + bm && mm < bm);
                    if (better) { bj = j; bm = mm; }
                }
            if (bj >= 0) {           /* drop p_{bj+1} .. p_{bj+bm-1} */
                int w = bj + 1;
                for (int r = bj + bm; r < m; r++) { px[w] = px[r]; py[w] = py[r]; w++; }
                m = w; done = 1;
            }
        }
        if (!done) { for (int r = 1; r < m; r++) { px[r - 1] = px[r]; py[r - 1] = py[r]; } m--; }
    }
    int qx[ML], qy[ML];
    for (int i = 0; i < m - 1; i++) { qx[i] = px[i] - dx; qy[i] = py[i] - dy; }
    *out = mk(nc, qx, qy, m - 1);
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); K = atoi(argv[2]); POL = atoi(argv[3]); DMAX = atoi(argv[4]);
    if (!f || fscanf(f, "%d %d", &N, &NC) != 2 || N > 16 || NC > MC) { fprintf(stderr, "spec\n"); return 1; }
    memset(cls_at, 0xff, sizeof cls_at);
    for (int c = 0; c < NC; c++) {
        if (fscanf(f, "%d %d %d", &cx[c], &cy[c], &dg[c]) != 3 || dg[c] > MD) return 1;
        cx[c] = mod(cx[c]); cy[c] = mod(cy[c]); cls_at[cx[c]][cy[c]] = c;
        for (int e = 0; e < dg[c]; e++) if (fscanf(f, "%d %d", &ex[c][e], &ey[c][e]) != 2) return 1;
    }
    fclose(f);
    if (K + 2 > ML) return 1;
    build_dist();
    kcap = 1 << 20; ns = 0; KS = malloc(kcap * sizeof(Key)); hcap = 1 << 21; HT = malloc(hcap * 4); memset(HT, 0xff, hcap * 4);
    uint64_t tcap = 1 << 20, nt = 0; uint32_t *T = malloc(tcap * 12), *RP = malloc(4 * (kcap + 1)); uint64_t rcap = kcap;
    uint32_t root[MC];
    for (int c = 0; c < NC; c++) root[c] = ins(mk(c, NULL, NULL, 0));
    int rx[ML], ry[ML];
    for (uint64_t q = 0; q < ns; q++) {
        if (q + 1 >= rcap) { rcap += rcap / 4 + 2; RP = realloc(RP, 4 * (rcap + 1)); if (!RP) { fprintf(stderr, "oom rp\n"); return 2; } }
        if (nt > 0xffffff00ULL) { fprintf(stderr, "too many transitions for 32-bit offsets\n"); return 3; }
        RP[q] = (uint32_t)nt;
        int c, n = unmk(KS[q], &c, rx, ry);
        for (int e = 0; e < dg[c]; e++) {
            Key k0, k1, k2;
            if (!child(c, rx, ry, n, e, 0, &k0)) continue;
            uint32_t i0 = ins(k0), i1 = i0, i2 = i0;
            if (POL == 1 || POL == 2) { child(c, rx, ry, n, e, POL, &k1); i1 = ins(k1); }
            if (POL == 3) { child(c, rx, ry, n, e, 1, &k1); i1 = ins(k1); child(c, rx, ry, n, e, 2, &k2); i2 = ins(k2); }
            if (nt == tcap) { tcap += tcap / 4; T = realloc(T, tcap * 12); if (!T) { fprintf(stderr, "oom T\n"); return 2; } }
            T[3 * nt] = i0; T[3 * nt + 1] = i1; T[3 * nt + 2] = i2; nt++;
        }
    }
    if (ns + 1 > rcap) { RP = realloc(RP, 4 * (ns + 1)); }
    RP[ns] = (uint32_t)nt;
    free(HT); free(KS);
    printf("ref lattice %s k %d policy %d dmax %d states %llu transitions %llu\n", argv[1], K, POL, DMAX,
           (unsigned long long)ns, (unsigned long long)nt);
    /* power + policy iteration (same arithmetic as the C under test, in the same order) */
    double *v = malloc(ns * 8), *w = malloc(ns * 8), lam = 0, lamold;
    if (!v || !w) return 2;
    for (uint64_t i = 0; i < ns; i++) v[i] = 1.0;
    int prnd = 0;
    for (;;) {
        lamold = -1;
        for (int it = 0; it < 50000; it++) {
            double mx = 0;
            for (uint64_t i = 0; i < ns; i++) { double a = v[i];
                for (uint32_t t = RP[i]; t < RP[i + 1]; t++) a += v[T[3 * t]];
                w[i] = a; if (a > mx) mx = a; }
            for (uint64_t i = 0; i < ns; i++) w[i] /= mx;
            double *z = v; v = w; w = z; lam = mx - 1.0;
            if (fabs(lam - lamold) < 1e-14 && it > 50) break;
            lamold = lam;
        }
        if (!POL) break;
        uint64_t sw = 0;
        for (uint64_t t = 0; t < nt; t++) {
            if (v[T[3 * t + 1]] < v[T[3 * t]] * (1.0 - 1e-12)) { uint32_t z = T[3 * t]; T[3 * t] = T[3 * t + 1]; T[3 * t + 1] = z; sw++; }
            if (POL == 3 && v[T[3 * t + 2]] < v[T[3 * t]] * (1.0 - 1e-12)) { uint32_t z = T[3 * t]; T[3 * t] = T[3 * t + 2]; T[3 * t + 2] = z; sw++; }
        }
        printf("policy round %d: lam %.12f switched %llu\n", prnd, lam, (unsigned long long)sw);
        if (!sw || ++prnd >= 40) break;
    }
    /* reachability (BFS queue rather than a DFS stack) */
    uint8_t *R = calloc(ns, 1); uint32_t *Q = malloc(ns * 4); uint64_t qh = 0, qt = 0;
    for (int c = 0; c < NC; c++) if (!R[root[c]]) { R[root[c]] = 1; Q[qt++] = root[c]; }
    while (qh < qt) { uint32_t i = Q[qh++]; for (uint32_t t = RP[i]; t < RP[i + 1]; t++) { uint32_t j = T[3 * t]; if (!R[j]) { R[j] = 1; Q[qt++] = j; } } }
    printf("reachable states %llu\n", (unsigned long long)qt); free(Q);
    /* certificate: identical integer recipe; exact max ratio with 128-bit cross products */
    uint64_t *x = (uint64_t *)w;
    for (uint64_t i = 0; i < ns; i++) x[i] = (uint64_t)floor(v[i] * 1099511627776.0) + 1;
    uint64_t LPN = (uint64_t)ceil(lam * (1.0 + 1e-10) * 1073741824.0); int pass, ch = 1;
    for (pass = 0; pass < 10000 && ch; pass++) { ch = 0;
        for (uint64_t i = 0; i < ns; i++) { if (!R[i]) continue; unsigned __int128 a = 0;
            for (uint32_t t = RP[i]; t < RP[i + 1]; t++) a += x[T[3 * t]];
            unsigned __int128 need = ((a << 30) + LPN - 1) / LPN;
            if (need > ((unsigned __int128)1 << 58)) { ch = 0; pass = 10000; break; }
            if (need > x[i]) { x[i] = (uint64_t)need; ch = 1; } } }
    printf("refine_passes %d\n", pass);
    uint64_t bn = 0, bd = 1, minx = UINT64_MAX;
    for (uint64_t i = 0; i < ns; i++) { if (!R[i]) continue; unsigned __int128 a = 0;
        if (x[i] < minx) minx = x[i];
        for (uint32_t t = RP[i]; t < RP[i + 1]; t++) a += x[T[3 * t]];
        if (a >> 64) { fprintf(stderr, "row sum overflow\n"); return 4; }
        if ((unsigned __int128)a * bd > (unsigned __int128)bn * x[i]) { bn = (uint64_t)a; bd = x[i]; } }
    unsigned __int128 p10 = 10000000000ULL, num = (unsigned __int128)bn * p10, qq = num / bd; if (qq * bd < num) qq++;
    printf("min x on reachable %llu (must be > 0)\n", (unsigned long long)minx);
    printf("float_lam %.12f\n", lam);
    printf("certified mu <= %llu/%llu = %llu.%010llu (rounded up)\n", (unsigned long long)bn, (unsigned long long)bd,
           (unsigned long long)(qq / p10), (unsigned long long)(qq % p10));
    return 0;
}
