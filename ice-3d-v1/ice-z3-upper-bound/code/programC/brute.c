/* check3/brute.c -- plain backtracking counts, independent of any transfer matrix.
 *
 * mode 3d:    brute 3d m k n         -> # Eulerian orientations (in=out=3) of Z_m x Z_k x Z_n
 * mode layer: brute layer m k d0d1.. -> # orientations of the m x k layer with in-degree d_s at s
 *
 * Graph rule (both modes): for every vertex x and every generator e_i an edge {x, x+e_i};
 * a side of length 2 gives two parallel edges.  Edges are assigned one at a time
 * (DFS); a vertex is checked exactly when its last incident edge is assigned, and
 * partial assignments with in > target or out > deg - target are pruned.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define MAXV 64
#define MAXE 256
static int nV, nE, eu[MAXE], ev[MAXE], tin[MAXV], tout[MAXV], cin[MAXV], cout_[MAXV];
static int lastE[MAXV];

static uint64_t dfs(int j) {
    if (j == nE) return 1;
    uint64_t c = 0;
    int u = eu[j], v = ev[j];
    for (int o = 0; o < 2; o++) {
        int tail = o ? v : u, head = o ? u : v;
        cout_[tail]++; cin[head]++;
        int ok = cin[head] <= tin[head] && cout_[tail] <= tout[tail];
        if (ok && lastE[u] == j) ok = (cin[u] == tin[u]);
        if (ok && lastE[v] == j) ok = (cin[v] == tin[v]);
        if (ok) c += dfs(j + 1);
        cout_[tail]--; cin[head]--;
    }
    return c;
}

static void finish(void) {
    for (int s = 0; s < nV; s++) lastE[s] = -1;
    for (int j = 0; j < nE; j++) { lastE[eu[j]] = j; lastE[ev[j]] = j; }
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    int m = atoi(argv[2]), k = atoi(argv[3]);
    if (!strcmp(argv[1], "3d")) {
        int n = atoi(argv[4]);
        nV = m * k * n; nE = 0;
        /* vertex index z-major so DFS closes layers early */
#define ID(x, y, z) ((((z) % n) * m + ((x) % m)) * k + ((y) % k))
        for (int z = 0; z < n; z++) for (int x = 0; x < m; x++) for (int y = 0; y < k; y++) {
            int s = ID(x, y, z);
            eu[nE] = s; ev[nE] = ID(x + 1, y, z); nE++;
            eu[nE] = s; ev[nE] = ID(x, y + 1, z); nE++;
            eu[nE] = s; ev[nE] = ID(x, y, z + 1); nE++;
            tin[s] = 3; tout[s] = 3;
        }
    } else {
        const char *d = argv[4];
        nV = m * k; nE = 0;
        if ((int)strlen(d) != nV) { fprintf(stderr, "bad d\n"); return 1; }
        for (int x = 0; x < m; x++) for (int y = 0; y < k; y++) {
            int s = x * k + y;
            eu[nE] = s; ev[nE] = ((x + 1) % m) * k + y; nE++;
            eu[nE] = s; ev[nE] = x * k + (y + 1) % k; nE++;
            tin[s] = d[s] - '0'; tout[s] = 4 - tin[s];
        }
    }
    /* order edges by the larger of their two endpoint indices (stable) so vertices close early */
    for (int a = 1; a < nE; a++) {
        int u = eu[a], v = ev[a], key = u > v ? u : v, b = a - 1;
        while (b >= 0 && (eu[b] > ev[b] ? eu[b] : ev[b]) > key) { eu[b + 1] = eu[b]; ev[b + 1] = ev[b]; b--; }
        eu[b + 1] = u; ev[b + 1] = v;
    }
    finish();
    memset(cin, 0, sizeof cin); memset(cout_, 0, sizeof cout_);
    printf("%llu\n", (unsigned long long)dfs(0));
    return 0;
}
