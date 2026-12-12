/* tri_dfs.c -- independent DFS for triangular-lattice bridges (referee, machine 3, 2026-11-26).
 * Written from the definition only; shares no code with bridges_tri.c.
 *
 * Lattice: Z^2 with the extra neighbours (1,1), (-1,-1) (6 neighbours).  A bridge of span L starts
 * at (0,0) with x_0 = 0 < x_i <= x_n = L (i >= 1).  Its first step is (1,0) or (1,1); the rest is a
 * self-avoiding walk w from the stub end, inside the columns 1..L, ending in column L.  Both stubs
 * give translated copies of the same set of w, so b_{n,L} = 2 * #{w : |w| = n - 1}.
 *
 * Output: for every vertical extent e = max y - min y of w (0..H) and every length m = |w|, the
 * number c[e][m] of walks w from (1,0) in columns 1..L that end in column L and have extent e,
 * enumerated completely (finite: extent <= H).  Lines "EXT L e m1:c1 m2:c2 ..." (m = |w|).
 * Usage: tri_dfs L H [MMAX]   (MMAX: also stop at |w| = MMAX; then the counts with m <= MMAX are
 *        complete for every extent if H >= MMAX)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int L, H, W, MMAX = 1 << 30;
static char *vis;
static uint64_t cnt[64][512];
static int maxm = 0;

static void rec(int x, int y, int m, int ymin, int ymax) {
    if (x == L) { cnt[ymax - ymin][m]++; if (m > maxm) maxm = m; }
    if (m >= MMAX) return;
    static const int DX[6] = {1, -1, 0, 0, 1, -1}, DY[6] = {0, 0, 1, -1, 1, -1};
    for (int d = 0; d < 6; d++) {
        int nx = x + DX[d], ny = y + DY[d];
        if (nx < 1 || nx > L) continue;
        int lo = ny < ymin ? ny : ymin, hi = ny > ymax ? ny : ymax;
        if (hi - lo > H) continue;
        size_t c = (size_t)nx * W + (size_t)(ny + H + 1);
        if (vis[c]) continue;
        vis[c] = 1;
        rec(nx, ny, m + 1, lo, hi);
        vis[c] = 0;
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: tri_dfs L H\n"); return 2; }
    L = atoi(argv[1]); H = atoi(argv[2]);
    if (argc > 3) MMAX = atoi(argv[3]);
    if (L < 2 || H < 0 || H > 60) return 2;
    W = 2 * H + 3;
    vis = calloc((size_t)(L + 2) * W, 1);
    vis[(size_t)1 * W + (H + 1)] = 1;
    rec(1, 0, 0, 0, 0);
    if (maxm >= 511) { fprintf(stderr, "m overflow\n"); return 1; }
    for (int e = 0; e <= H; e++) {
        printf("EXT %d %d", L, e);
        for (int m = 0; m <= maxm; m++) if (cnt[e][m]) printf(" %d:%llu", m, (unsigned long long)cnt[e][m]);
        printf("\n");
    }
    return 0;
}
