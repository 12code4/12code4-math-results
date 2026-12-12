/* count_is.c -- brute-force number of independent sets of a graph on <= 64 vertices.
 * stdin: n m, then m lines "u v" (u == v marks a vertex that can never be occupied).
 * Branching on the lowest remaining vertex; exact (unsigned __int128 not needed below 2^64). */
#include <stdio.h>
#include <stdint.h>
static uint64_t nb[64];
static uint64_t cnt(uint64_t m) {
    if (!m) return 1;
    int v = __builtin_ctzll(m);
    uint64_t r = m & ~(1ull << v);
    if (!(nb[v] & r)) return 2 * cnt(r);                 /* v isolated in the rest */
    return cnt(r) + cnt(r & ~nb[v]);
}
int main(void) {
    int n, m;
    if (scanf("%d %d", &n, &m) != 2 || n > 64) return 1;
    uint64_t all = n == 64 ? ~0ull : ((1ull << n) - 1), forb = 0;
    for (int i = 0; i < m; i++) {
        int u, v; if (scanf("%d %d", &u, &v) != 2) return 1;
        if (u == v) forb |= 1ull << u; else { nb[u] |= 1ull << v; nb[v] |= 1ull << u; }
    }
    printf("%llu\n", (unsigned long long)cnt(all & ~forb));
    return 0;
}
