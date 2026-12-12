/* Independent brute-force bridge counter for the Archimedean lattices (referee of --lean2, machine 3, 2026-11-27).
 * Written from the definitions only (Theorem M of Entry 23: a span-W bridge from start class i is a self-avoiding
 * walk w_0..w_n from a fixed class-i vertex v_i with h(v_i) < h(w_k) <= h(w_n) = h(v_i) + W for k >= 1; its end class
 * is the class of w_n; weight x^n, n = number of edges).  Uses only the .lat format (N C / per class: px py deg, then
 * deg displacements), nothing from bridges_per.c.
 *
 * Usage: brute LAT HA HB START WMAX NMAX [R]
 *   prints  BR i W j b_0 .. b_NMAX      bridges of span W from class i ending in class j, by length
 *           CN i W c_0 .. c_NMAX        all SAWs from v_i that stay in the strip h0 < h <= h0 + W (k >= 1), by length
 *           KT i W K_0 .. K_R           K_t = max over strip vertices u of the number of length-t SAWs from u that
 *                                       stay in h0 < h <= h0 + W  (submultiplicative tail bound: c_{m+t}(v) <= c_m(v) K_t)
 * Height offsets are 0 (as in every run under review).  Counts are exact in unsigned 64-bit (checked for overflow).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int N, C, PXc[16], PYc[16], DEG[16], DX[16][8], DY[16][8], CL[64][64];
static long HA, HB;
static int cls(long x, long y) { long a = ((x % N) + N) % N, b = ((y % N) + N) % N; return CL[a][b]; }
static long hgt(long x, long y) { return HA * x + HB * y; }

#define MAXN 64
static int NMAX, WMAX;
static long h0;
static uint64_t BR[MAXN + 1][16][MAXN + 1];   /* [W][j][n] */
static uint64_t CM[MAXN + 1][MAXN + 1];       /* [max height above h0][n] */
static int SZ, OFF;
static unsigned char *vis;
static inline unsigned char *V(long x, long y) { return &vis[(size_t)(x + OFF) * SZ + (size_t)(y + OFF)]; }

static void add(uint64_t *p) { if (++*p == 0) { fprintf(stderr, "overflow\n"); exit(1); } }

/* walk at (x,y) with n edges, running max height mh (relative), ends here */
static void dfs(long x, long y, int n, long mh) {
    long dh = hgt(x, y) - h0;
    int c = cls(x, y);
    if (n > 0) {
        add(&CM[mh][n]);
        if (dh == mh) add(&BR[dh][c][n]);
    }
    if (n == NMAX) return;
    for (int k = 0; k < DEG[c]; k++) {
        long x2 = x + DX[c][k], y2 = y + DY[c][k];
        long d2 = hgt(x2, y2) - h0;
        if (d2 <= 0 || d2 > WMAX) continue;
        unsigned char *p = V(x2, y2);
        if (*p) continue;
        *p = 1;
        dfs(x2, y2, n + 1, d2 > mh ? d2 : mh);
        *p = 0;
    }
}

/* number of SAWs of each length <= R from u staying in lo < h <= hi */
static uint64_t KC[MAXN + 1];
static long KLO, KHI; static int KR;
static void kdfs(long x, long y, int n) {
    add(&KC[n]);
    if (n == KR) return;
    int c = cls(x, y);
    for (int k = 0; k < DEG[c]; k++) {
        long x2 = x + DX[c][k], y2 = y + DY[c][k];
        long h2 = hgt(x2, y2);
        if (h2 <= KLO || h2 > KHI) continue;
        unsigned char *p = V(x2, y2);
        if (*p) continue;
        *p = 1; kdfs(x2, y2, n + 1); *p = 0;
    }
}

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage: brute LAT HA HB START WMAX NMAX [R]\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); if (!f) { perror("lat"); return 1; }
    if (fscanf(f, "%d %d", &N, &C) != 2) return 1;
    memset(CL, -1, sizeof CL);
    for (int c = 0; c < C; c++) {
        if (fscanf(f, "%d %d %d", &PXc[c], &PYc[c], &DEG[c]) != 3) return 1;
        for (int k = 0; k < DEG[c]; k++) if (fscanf(f, "%d %d", &DX[c][k], &DY[c][k]) != 2) return 1;
        CL[PXc[c]][PYc[c]] = c;
    }
    fclose(f);
    HA = atol(argv[2]); HB = atol(argv[3]);
    int i = atoi(argv[4]); WMAX = atoi(argv[5]); NMAX = atoi(argv[6]);
    int R = argc > 7 ? atoi(argv[7]) : 0;
    if (NMAX > MAXN || WMAX > MAXN) { fprintf(stderr, "too large\n"); return 1; }
    int ext = NMAX > R ? NMAX : R;
    OFF = ext + N * (WMAX + 6) + 8; SZ = 2 * OFF + 1;
    vis = calloc((size_t)SZ * SZ, 1);
    long x0 = PXc[i], y0 = PYc[i];
    h0 = hgt(x0, y0);
    *V(x0, y0) = 1;
    dfs(x0, y0, 0, 0);
    *V(x0, y0) = 0;
    for (int W = 1; W <= WMAX; W++) {
        for (int j = 0; j < C; j++) {
            int nz = 0; for (int n = 0; n <= NMAX; n++) nz |= BR[W][j][n] != 0;
            if (!nz) continue;
            printf("BR %d %d %d", i, W, j);
            for (int n = 0; n <= NMAX; n++) printf(" %llu", (unsigned long long)BR[W][j][n]);
            printf("\n");
        }
        printf("CN %d %d", i, W);
        for (int n = 0; n <= NMAX; n++) {
            uint64_t s = n == 0;
            for (int m = 1; m <= W; m++) s += CM[m][n];
            printf(" %llu", (unsigned long long)s);
        }
        printf("\n");
        if (R > 0) {
            /* K_t: max over all strip vertices u (every class/height orbit under the height-preserving translations
               is met inside the box |a|,|b| <= Q of lattice translates, Q >= WMAX + 4 for |HA|,|HB| <= 1) */
            uint64_t K[MAXN + 1]; memset(K, 0, sizeof K);
            KLO = h0; KHI = h0 + W; KR = R;
            int Q = W + 4, orbits = 0;
            for (int c = 0; c < C; c++) for (long hh = KLO + 1; hh <= KHI; hh++) {
                int found = 0;
                for (int a = -Q; a <= Q && !found; a++) for (int b = -Q; b <= Q && !found; b++) {
                    long ux = PXc[c] + (long)N * a, uy = PYc[c] + (long)N * b;
                    if (hgt(ux, uy) != hh) continue;
                    found = 1; orbits++;
                    memset(KC, 0, sizeof KC);
                    *V(ux, uy) = 1; kdfs(ux, uy, 0); *V(ux, uy) = 0;
                    for (int t = 0; t <= R; t++) if (KC[t] > K[t]) K[t] = KC[t];
                }
                /* a missing orbit is harmless only if no class-c vertex has height hh at all */
                if (!found) {
                    long d = hh - hgt(PXc[c], PYc[c]);
                    long g = (HA ? labs(HA) : 0); long gb = HB ? labs(HB) : 0;
                    long gg = g, t2 = gb; while (t2) { long t3 = gg % t2; gg = t2; t2 = t3; }
                    if (gg && d % (gg * N) == 0) { fprintf(stderr, "orbit not covered: c=%d h=%ld\n", c, hh); return 1; }
                }
            }
            printf("KT %d %d", i, W);
            for (int t = 0; t <= R; t++) printf(" %llu", (unsigned long long)K[t]);
            printf("   # %d orbits\n", orbits);
        }
    }
    return 0;
}
