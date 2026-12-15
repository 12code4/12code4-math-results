/* Referee: enumerate every n-set A with max A = M, A subset of GS(M;r) (from a prep file whose GS
 * and H tables were checked equal to the referee's own Python computation, cmp_prep.out),
 * compute e_p = v_p(prod A) and TV = sum_p H_p(e_p).  Print per-M counts to stderr, and for
 * TV > T print "M e_1 .. e_np" (one line per set; caller dedupes).
 * usage: ref_tvenum n T prepfile */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n, T, k, G[64], np, Pr[8], Hn[8], Ht[8][400], val[64][8];
static long long cnt, res;
static int cur[8];
static void rec(int start, int depth) {
    if (depth == n - 1) {
        int tv = 0;
        for (int j = 0; j < np; j++) {
            if (cur[j] >= Hn[j]) { fprintf(stderr, "H table short\n"); exit(1); }
            tv += Ht[j][cur[j]];
        }
        cnt++;
        if (tv > T) {
            res++;
            printf("%d", G[k - 1]);
            for (int j = 0; j < np; j++) printf(" %d", cur[j]);
            printf("\n");
        }
        return;
    }
    for (int i = start; i < k - 1; i++) {
        for (int j = 0; j < np; j++) cur[j] += val[i][j];
        rec(i + 1, depth + 1);
        for (int j = 0; j < np; j++) cur[j] -= val[i][j];
    }
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); T = atoi(argv[2]);
    FILE *f = fopen(argv[3], "r");
    char tag[8]; long long tc = 0, tr = 0;
    while (fscanf(f, "%7s", tag) == 1) {
        if (!strcmp(tag, "M")) {
            int M; if (fscanf(f, "%d %d", &M, &k) != 2) return 1;
            for (int i = 0; i < k; i++) if (fscanf(f, "%d", &G[i]) != 1) return 1;
        } else if (!strcmp(tag, "P")) {
            if (fscanf(f, "%d", &np) != 1) return 1;
            for (int j = 0; j < np; j++) if (fscanf(f, "%d", &Pr[j]) != 1) return 1;
            for (int j = 0; j < np; j++) {
                int E; if (fscanf(f, "%7s %d", tag, &E) != 2) return 1;
                Hn[j] = E + 1;
                for (int e = 0; e <= E; e++) if (fscanf(f, "%d", &Ht[j][e]) != 1) return 1;
            }
            for (int i = 0; i < k; i++) for (int j = 0; j < np; j++) {
                int x = G[i], v = 0; while (x % Pr[j] == 0) { x /= Pr[j]; v++; } val[i][j] = v;
            }
            for (int i = 0; i < k; i++) {
                int x = G[i]; for (int j = 0; j < np; j++) while (x % Pr[j] == 0) x /= Pr[j];
                if (x != 1) { fprintf(stderr, "non-smooth %d\n", G[i]); return 1; }
            }
            cnt = res = 0; memset(cur, 0, sizeof cur);
            for (int j = 0; j < np; j++) cur[j] = val[k - 1][j];
            rec(0, 0);
            fprintf(stderr, "M %d |GS|=%d sets %lld TV>%d %lld\n", G[k - 1], k, cnt, T, res);
            tc += cnt; tr += res;
        }
    }
    fprintf(stderr, "total sets %lld residue %lld\n", tc, tr);
    return 0;
}
