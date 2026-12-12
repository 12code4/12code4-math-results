/* rv7_ub_harness.c -- referee test: print the window-free bound UB(X) of g7f_enum.c (Lemma PB),
 * TV(X) and the pair/triple/5-set peel flags of (L3), for sets read from stdin (one set per line,
 * integers; a trailing "maxh K" from rv7_brute is passed through).  notes/review-g7-2026-11-claude.md.
 *   gcc -O2 -o rv7_ub_harness rv7_ub_harness.c && ./rv7_ub_harness < sets */
#define main g7f_enum_main
#include "g7f_enum.c"
#undef main

int main(void) {
    sieve();
    ukey = (uint64_t *)calloc(USZ, sizeof(uint64_t)); uval = (int8_t *)calloc(USZ, 1);
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        int X[16], n = 0; char *s = line;
        while (*s) { while (*s == ' ') s++; if (*s < '0' || *s > '9') break; X[n++] = atoi(s); while (*s >= '0' && *s <= '9') s++; }
        if (n < 1 || n > 7) continue;
        for (int a = 1; a < n; a++) { int v = X[a], b = a - 1; while (b >= 0 && X[b] > v) { X[b + 1] = X[b]; b--; } X[b + 1] = v; }
        int ub = UB(X, n), tv = TV(X, n);
        line[strcspn(line, "\n")] = 0;
        printf("%s ub %d tv %d\n", line, ub, tv);
    }
    return 0;
}
