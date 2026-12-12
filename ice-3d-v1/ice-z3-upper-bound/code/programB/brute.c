/* Generic brute-force count of Eulerian orientations (in = out = 3) of the
 * torus Cayley multigraph G(L1,L2,L3): edges {x, x+e_i} for all x, i.
 * Plain backtracking over edges, no transfer matrix.  Usage: brute L1 L2 L3 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static int E, V, eu[4096], ev[4096], indeg[2048], outdeg[2048], last[2048];
static int64_t cnt;
static void rec(int e) {
    if (e == E) { cnt++; return; }
    int u = eu[e], v = ev[e];
    /* orientation u->v */
    if (outdeg[u] < 3 && indeg[v] < 3) {
        outdeg[u]++; indeg[v]++;
        if (!((last[u] == e && indeg[u] != 3) || (last[v] == e && indeg[v] != 3))) rec(e + 1);
        outdeg[u]--; indeg[v]--;
    }
    if (outdeg[v] < 3 && indeg[u] < 3) {
        outdeg[v]++; indeg[u]++;
        if (!((last[u] == e && indeg[u] != 3) || (last[v] == e && indeg[v] != 3))) rec(e + 1);
        outdeg[v]--; indeg[u]--;
    }
}
int main(int argc, char **argv) {
    int L[3] = {atoi(argv[1]), atoi(argv[2]), atoi(argv[3])};
    V = L[0] * L[1] * L[2]; E = 0;
    for (int z = 0; z < L[2]; z++) for (int y = 0; y < L[1]; y++) for (int x = 0; x < L[0]; x++) {
        int id = x + L[0] * (y + L[1] * z);
        int nb[3] = {(x + 1) % L[0] + L[0] * (y + L[1] * z), x + L[0] * ((y + 1) % L[1] + L[1] * z), x + L[0] * (y + L[1] * ((z + 1) % L[2]))};
        for (int i = 0; i < 3; i++) { eu[E] = id; ev[E] = nb[i]; E++; }
    }
    for (int i = 0; i < V; i++) last[i] = -1;
    for (int e = 0; e < E; e++) { last[eu[e]] = e; last[ev[e]] = e; }
    rec(0);
    printf("Z(%d,%d,%d) = %lld\n", L[0], L[1], L[2], (long long)cnt);
    return 0;
}
