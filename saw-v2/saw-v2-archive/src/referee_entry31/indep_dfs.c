/* Referee of Entry 31 (Claude, 2026-11-26): independent brute-force bridge counts on a periodic lattice,
 * written from the definitions only (nothing from bridges_per.c is used or included).
 *   Lattice file: "N C", then per class "px py deg dx1 dy1 ...": vertices (px + N m, py + N n), class = position
 *   mod N.  Height h(v) = A x + B y + off[class].
 *   A bridge of span W from v_i (the class-i vertex (px_i, py_i)) is a SAW w_0 = v_i, ..., w_n with
 *   h(w_0) < h(w_t) <= h(w_n) = h(w_0) + W for 0 < t <= n.  b[i][W][j][n] = number of them ending in class j.
 * Depth-first enumeration of all SAWs from v_i that stay in h(w_0) < h <= h(w_0) + WMAX (t >= 1); at each node
 * whose height is >= every earlier height (t >= 1) the walk is a bridge of span h - h0.
 * Output: SER i W j b_0 .. b_NMAX (format of bper --series).
 * Usage: indep_dfs LAT A B WMAX NMAX [off0,off1,..]      Build: gcc -O2 -o indep_dfs indep_dfs.c */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int N, C, PX[16], PY[16], DEG[16], DXY[16][8][2], CL[64][64];
static long A, B, OFF[16];
static int WMAX, NMAX, ci;
static long h0;
static uint64_t cnt[16][64][16][64];   /* [i][W][j][n] */
static int SZ; static unsigned char *occ;
static int ox, oy;                      /* coordinate offset into occ */

static int mod(int a, int m) { int r = a % m; return r < 0 ? r + m : r; }
static int cls(int x, int y) { return CL[mod(x, N)][mod(y, N)]; }
static long hgt(int x, int y) { return A * x + B * y + OFF[cls(x, y)]; }

static void rec(int x, int y, int n, long runmax) {
    long h = hgt(x, y);
    if (n >= 1 && h >= runmax) cnt[ci][h - h0][cls(x, y)][n]++;
    if (n == NMAX) return;
    if (h > runmax) runmax = h;
    int c = cls(x, y);
    for (int k = 0; k < DEG[c]; k++) {
        int x2 = x + DXY[c][k][0], y2 = y + DXY[c][k][1];
        long h2 = hgt(x2, y2);
        if (h2 <= h0 || h2 > h0 + WMAX) continue;
        unsigned char *o = &occ[(size_t)(x2 + ox) * SZ + (y2 + oy)];
        if (*o) continue;
        *o = 1; rec(x2, y2, n + 1, runmax); *o = 0;
    }
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); if (!f) return 1;
    if (fscanf(f, "%d %d", &N, &C) != 2) return 1;
    memset(CL, -1, sizeof CL);
    for (int c = 0; c < C; c++) {
        if (fscanf(f, "%d %d %d", &PX[c], &PY[c], &DEG[c]) != 3) return 1;
        for (int k = 0; k < DEG[c]; k++) if (fscanf(f, "%d %d", &DXY[c][k][0], &DXY[c][k][1]) != 2) return 1;
        CL[PX[c]][PY[c]] = c;
    }
    fclose(f);
    A = atol(argv[2]); B = atol(argv[3]); WMAX = atoi(argv[4]); NMAX = atoi(argv[5]);
    if (WMAX > 63 || NMAX > 63) return 1;
    if (argc > 6) { char *p = argv[6]; for (int c = 0; c < C; c++) { OFF[c] = strtol(p, &p, 10); if (*p == ',') p++; } }
    int maxstep = 1; for (int c = 0; c < C; c++) for (int k = 0; k < DEG[c]; k++) { int a = abs(DXY[c][k][0]), b = abs(DXY[c][k][1]); if (a > maxstep) maxstep = a; if (b > maxstep) maxstep = b; }
    SZ = 2 * (NMAX * maxstep + N + 2) + 1; ox = oy = SZ / 2;
    occ = calloc((size_t)SZ * SZ, 1);
    for (ci = 0; ci < C; ci++) {
        h0 = hgt(PX[ci], PY[ci]);
        occ[(size_t)(PX[ci] + ox) * SZ + (PY[ci] + oy)] = 1;
        rec(PX[ci], PY[ci], 0, h0);
        occ[(size_t)(PX[ci] + ox) * SZ + (PY[ci] + oy)] = 0;
        for (int W = 1; W <= WMAX; W++) for (int j = 0; j < C; j++) {
            int nz = 0; for (int n = 0; n <= NMAX; n++) nz |= cnt[ci][W][j][n] != 0;
            if (!nz) continue;
            printf("SER %d %d %d", ci, W, j); for (int n = 0; n <= NMAX; n++) printf(" %llu", (unsigned long long)cnt[ci][W][j][n]); printf("\n");
        }
        fflush(stdout);
    }
    return 0;
}
