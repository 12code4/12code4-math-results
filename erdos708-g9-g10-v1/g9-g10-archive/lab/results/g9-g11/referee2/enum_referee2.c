/* Referee 2: enumerate every n-set A in GS(M; r) with max A = M (own GS/H_p from enum_prep_referee2.py),
   TV(A) = sum_p H_p(e_p); print "M e_2 e_3 ... " (exponent vector over primes <= r) for TV > T.
   Iterative combination enumeration (different from gx_tv's recursion).  usage: enum n T < prep */
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
    int n = atoi(argv[1]), T = atoi(argv[2]), np, M, k;
    if (scanf("%d", &np) != 1) return 1;
    long long tot = 0, res = 0;
    while (scanf("%d %d", &M, &k) == 2) {
        int G[256], V[256][8], H[8][512], pr[8], em[8];
        for (int i = 0; i < k; i++) scanf("%d", &G[i]);
        for (int j = 0; j < np; j++) { scanf("%d %d", &pr[j], &em[j]); if (em[j] >= 512) { fprintf(stderr, "E\n"); return 2; } for (int x = 0; x <= em[j]; x++) scanf("%d", &H[j][x]); }
        if (G[k - 1] != M) { fprintf(stderr, "bad\n"); return 2; }
        for (int i = 0; i < k; i++) for (int j = 0; j < np; j++) { int d = G[i], v = 0; while (d % pr[j] == 0) { d /= pr[j]; v++; } V[i][j] = v; }
        int m = n - 1, K = k - 1;          /* choose m of indices 0..K-1 */
        int c[32]; long long cnt = 0;
        for (int i = 0; i < m; i++) c[i] = i;
        while (1) {
            int e[8];
            for (int j = 0; j < np; j++) e[j] = V[k - 1][j];
            for (int i = 0; i < m; i++) for (int j = 0; j < np; j++) e[j] += V[c[i]][j];
            int tv = 0; for (int j = 0; j < np; j++) tv += H[j][e[j]];
            cnt++;
            if (tv > T) { res++; printf("%d", M); for (int j = 0; j < np; j++) printf(" %d", e[j]); printf("\n"); }
            int i = m - 1;
            while (i >= 0 && c[i] == K - m + i) i--;
            if (i < 0) break;
            c[i]++;
            for (int t = i + 1; t < m; t++) c[t] = c[t - 1] + 1;
        }
        tot += cnt;
        fprintf(stderr, "M %d k %d sets %lld\n", M, k, cnt);
    }
    fprintf(stderr, "total %lld residue %lld\n", tot, res);
    return 0;
}
