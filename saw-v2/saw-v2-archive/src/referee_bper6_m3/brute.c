/* Independent brute-force bridge counter (referee of the bper6 phase-2 certificates, 2026-11-27).
 * Written from the definitions in notes/arch-lower-opus.md section 1; shares no code with bridges_per.c
 * (it reads only the .lat format: "N C", then per class "px py deg dx1 dy1 ... dxdeg dydeg"; the class of
 * a point (x, y) is the class whose position is (x mod N, y mod N)).
 *
 * Height h(v) = HA*x + HB*y (class offsets 0, as in every certificate under review).  A bridge of span W
 * from class i is a SAW w_0 = (px_i, py_i), h0 = h(w_0), with h0 < h(w_t) <= h0 + W for t >= 1 and
 * h(w_n) = h0 + W; it ends in class j = class(w_n).  Every prefix that reaches height h0 + W is a bridge.
 *
 * Output, for every W in [1, WMAX] and end class j with a nonzero count:
 *   BR i W j b_0 b_1 ... b_NMAX            (b_n = number of bridges of length n)
 *   STRIPSAW i W c_NMAX                     (number of strip SAWs of length NMAX from w_0; for a tail bound)
 * Usage: brute LAT HA HB START WMAX NMAX
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int N, C, PX[16], PY[16], DEG[16], DX[16][8], DY[16][8], CL[64][64];
static long HA, HB, h0;
static int W, NMAX;
static long px[64], py[64];
static unsigned long long cnt[16][64], cN;

static int md(long a, int n) { long r = a % n; return (int)(r < 0 ? r + n : r); }
static int cls(long x, long y) { return CL[md(x, N)][md(y, N)]; }

static void dfs(int n) {
    long x = px[n], y = py[n];
    int c = cls(x, y);
    long h = HA * x + HB * y;
    if (n > 0 && h == h0 + W) cnt[c][n]++;
    if (n == NMAX) { cN++; return; }
    for (int k = 0; k < DEG[c]; k++) {
        long nx = x + DX[c][k], ny = y + DY[c][k], nh = HA * nx + HB * ny;
        if (nh <= h0 || nh > h0 + W) continue;
        int seen = 0;
        for (int t = 0; t <= n; t++) if (px[t] == nx && py[t] == ny) { seen = 1; break; }
        if (seen) continue;
        px[n + 1] = nx; py[n + 1] = ny;
        dfs(n + 1);
    }
}

int main(int argc, char **argv) {
    if (argc != 7) { fprintf(stderr, "usage: brute LAT HA HB START WMAX NMAX\n"); return 1; }
    FILE *f = fopen(argv[1], "r");
    if (!f || fscanf(f, "%d %d", &N, &C) != 2) { fprintf(stderr, "bad lat\n"); return 1; }
    memset(CL, -1, sizeof CL);
    for (int c = 0; c < C; c++) {
        if (fscanf(f, "%d %d %d", &PX[c], &PY[c], &DEG[c]) != 3) return 1;
        for (int k = 0; k < DEG[c]; k++) if (fscanf(f, "%d %d", &DX[c][k], &DY[c][k]) != 2) return 1;
        CL[PX[c]][PY[c]] = c;
    }
    fclose(f);
    HA = atol(argv[2]); HB = atol(argv[3]);
    int ci = atoi(argv[4]), WMAX = atoi(argv[5]);
    NMAX = atoi(argv[6]);
    if (NMAX > 60) return 1;
    for (W = 1; W <= WMAX; W++) {
        memset(cnt, 0, sizeof cnt); cN = 0;
        px[0] = PX[ci]; py[0] = PY[ci]; h0 = HA * px[0] + HB * py[0];
        dfs(0);
        for (int j = 0; j < C; j++) {
            int nz = 0;
            for (int n = 0; n <= NMAX; n++) nz |= cnt[j][n] != 0;
            if (!nz) continue;
            printf("BR %d %d %d", ci, W, j);
            for (int n = 0; n <= NMAX; n++) printf(" %llu", cnt[j][n]);
            printf("\n");
        }
        printf("STRIPSAW %d %d %llu\n", ci, W, cN);
    }
    return 0;
}
