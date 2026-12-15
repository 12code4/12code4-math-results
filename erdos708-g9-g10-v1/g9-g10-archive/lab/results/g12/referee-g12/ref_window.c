/* Referee (g12): exact h(A, I_x) at ONE window I_x = {x+1..x+M}, M = max A, by 0/1 knapsack DP
   over capped demand states (true valuations of x+i, capped at e_p).  Input: "x a1 .. an". */
#include <stdio.h>
#include <stdlib.h>
int main(void) {
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        char *s = line, *end; long long x = strtoll(s, &end, 10); if (end == s) continue; s = end;
        long A[64]; int n = 0;
        for (;;) { long v = strtol(s, &end, 10); if (end == s) break; A[n++] = v; s = end; }
        long M = 0; for (int i = 0; i < n; i++) if (A[i] > M) M = A[i];
        int P[32], E[32], np = 0;
        for (int p = 2; p <= M; p++) { int isp = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) isp = 0; if (!isp) continue;
            int e = 0; for (int i = 0; i < n; i++) { long t = A[i]; while (t % p == 0) { t /= p; e++; } }
            if (e) { P[np] = p; E[np] = e; np++; } }
        long rad[32], str[32], S = 1; for (int j = 0; j < np; j++) { rad[j] = E[j] + 1; str[j] = S; S *= rad[j]; }
        int *dp = malloc(sizeof(int) * S);
        for (long q = 0; q < S; q++) dp[q] = 1 << 28;
        dp[0] = 0;
        for (long i = 1; i <= M; i++) {
            long long t = x + i; int v[32], nz = 0;
            for (int j = 0; j < np; j++) { int c = 0; long long u = t; while (u % P[j] == 0 && c < E[j]) { u /= P[j]; c++; } v[j] = c; if (c) nz = 1; }
            if (!nz) continue;
            for (long q = S - 1; q >= 0; q--) {
                if (dp[q] >= (1 << 28)) continue;
                long ns = 0, rem = q;
                for (int j = 0; j < np; j++) { long c = rem % rad[j]; rem /= rad[j]; long nc = c + v[j]; if (nc > E[j]) nc = E[j]; ns += nc * str[j]; }
                if (dp[q] + 1 < dp[ns]) dp[ns] = dp[q] + 1;
            }
        }
        printf("%d\n", dp[S - 1] >= (1 << 28) ? -1 : dp[S - 1]); fflush(stdout);
        free(dp);
    }
    return 0;
}
