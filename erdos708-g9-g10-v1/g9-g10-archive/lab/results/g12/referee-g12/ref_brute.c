/* Referee (g12): lemma-free brute force of max over windows of h(A, I), |I| = M = max A.
   Window I_x = {x+1..x+M}.  min(v_p(t), e_p) is periodic in x with period prod p^{e_p}, and
   sum_t v_p(t) >= e_p iff sum_t min(v_p(t), e_p) >= e_p, so x ranges over [0, prod p^{e_p}).
   For each x the exact min cover is a 0/1 knapsack DP over all M positions (state = capped
   demand vector).  Input: one set per line.  Output: "max h x".  Refuses period > LIM. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define LIM 400000LL
int main(void) {
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        long A[64]; int n = 0; char *s = line, *end;
        for (;;) { long v = strtol(s, &end, 10); if (end == s) break; A[n++] = v; s = end; }
        if (!n) continue;
        long M = 0; for (int i = 0; i < n; i++) if (A[i] > M) M = A[i];
        int P[32], E[32], np = 0;
        for (int p = 2; p <= M; p++) { int isp = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) isp = 0; if (!isp) continue;
            int e = 0; for (int i = 0; i < n; i++) { long t = A[i]; while (t % p == 0) { t /= p; e++; } }
            if (e) { P[np] = p; E[np] = e; np++; } }
        long long per = 1; for (int j = 0; j < np; j++) for (int c = 0; c < E[j]; c++) { per *= P[j]; if (per > LIM) break; }
        if (per > LIM) { printf("SKIP\n"); fflush(stdout); continue; }
        int rad[32], str[32], S = 1; for (int j = 0; j < np; j++) { rad[j] = E[j] + 1; str[j] = S; S *= rad[j]; }
        int *dp = malloc(sizeof(int) * S);
        int best = -1; long long bx = -1;
        for (long long x = 0; x < per; x++) {
            for (int q = 0; q < S; q++) dp[q] = 1 << 28;
            dp[0] = 0;
            for (long i = 1; i <= M; i++) {
                long long t = x + i; int v[32], nz = 0;
                for (int j = 0; j < np; j++) { int c = 0; long long u = t; while (u % P[j] == 0 && c < E[j]) { u /= P[j]; c++; } v[j] = c; if (c) nz = 1; }
                if (!nz) continue;
                for (int q = S - 1; q >= 0; q--) {
                    if (dp[q] >= (1 << 28)) continue;
                    int ns = 0, rem = q;
                    for (int j = 0; j < np; j++) { int c = rem % rad[j]; rem /= rad[j]; int nc = c + v[j]; if (nc > E[j]) nc = E[j]; ns += nc * str[j]; }
                    if (dp[q] + 1 < dp[ns]) dp[ns] = dp[q] + 1;
                }
            }
            int h = dp[S - 1];
            if (h > best) { best = h; bx = x; }
        }
        printf("%d %lld\n", best, bx); fflush(stdout);
        free(dp);
    }
    return 0;
}
