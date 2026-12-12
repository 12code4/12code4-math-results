/* rv7_brute.c -- independent referee checker for the g(7) finite-range claim (Entries 97, 99).
 * notes/review-g7-2026-11-claude.md.  Written from the definition of h(A, I); shares no code with
 * src/g7f_*.  No W'-packability, no Theorem TV, no Lemma MF/BB: only the facts proved in §2 of the
 * review note (exact patterns, antitonicity, CRT, per-prime greedy).
 *
 *   gcc -O2 -o rv7_brute rv7_brute.c
 *   ./rv7_brute max  MLO MHI [n]      exact max_I h(A,I) for every n-subset (default n = 7) of
 *                                     [2, M] containing M, MLO <= M <= MHI; one line per set
 *   ./rv7_brute max  < sets           same, for sets read from stdin (any line of integers; lines
 *                                     starting with 'R M' as written by g7f_enum are accepted)
 *   ./rv7_brute dec T < sets          decide max_I h(A, I) <= T (OK / FAIL with the residues)
 *
 * Model (exact, no cap below e_p): h(A, I) = min{|B| : B in I, sum_{b in B} min(v_p(b), e_p) >= e_p
 * for all p | prod A}.  For a prime p with L = floor(log_p M) the window pattern
 * x -> min(v_p(t+x), e_p) (0 <= x < M) is determined by t mod p^(L+1) except for the value at the
 * (at most one, as p^(L+1) > M) offset x0 with p^(L+1) | t + x0, whose valuation can be any value
 * >= L+1; all such patterns are enumerated (capped at e_p), then reduced to the pointwise-minimal
 * ones by direct comparison.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXM 64
#define MAXPR 32
#define MAXPAT 20000

static int M, n, A[16];
static int np, pr[MAXPR], ep[MAXPR];
static int npat[MAXPR];
static unsigned char *pats[MAXPR];   /* npat x M */
static long patres[MAXPR][MAXPAT];   /* one residue (mod p^(L+1) or p^e) per kept pattern */
static int patv0[MAXPR][MAXPAT];     /* chosen top valuation (or -1) */
static int mxp[MAXPR];               /* max over patterns of the single-prime min cover */
static int ord[MAXPR];
static long nodes;

static int vp(long y, int p) { int v = 0; while (y % p == 0) { y /= p; v++; } return v; }

static int single_cover(const unsigned char *pt, int e) {
    /* least number of offsets whose values sum to >= e: greedy by largest value (exact for one prime) */
    int cnt[64]; memset(cnt, 0, sizeof cnt);
    for (int x = 0; x < M; x++) cnt[pt[x]]++;
    int s = 0, k = 0;
    for (int v = 63; v >= 1; v--) for (int c = 0; c < cnt[v]; c++) { if (s >= e) return k; s += v; k++; }
    return s >= e ? k : 1000;
}

static void build(int i) {
    /* Patterns x -> min(v_p(t+x), e) for 0 <= x < M.  t mod p^top fixes every value below top
       (top = min(e, L+1)).  If top = e the pattern is fixed.  If top = L+1 < e, the one offset x0
       with p^top | t + x0 (unique since p^top > M) has value v in [top, e], free by CRT; the
       variant v = top is pointwise below the others with the same t mod p^top, so only it can be
       minimal and only it is generated (review note, Lemma P1). */
    int p = pr[i], e = ep[i];
    int L = 0; long pw = 1; while (pw * p <= M) { pw *= p; L++; }
    int top = (e <= L + 1) ? e : L + 1;
    long q = 1; for (int j = 0; j < top; j++) q *= p;
    int cnt = (int)q;
    unsigned char *all = malloc((size_t)cnt * M);
    unsigned long long *lev = malloc(sizeof(unsigned long long) * (size_t)cnt * (top + 1));
    for (long r = 0; r < q; r++) {
        unsigned char *buf = all + (size_t)r * M;
        unsigned long long *lv = lev + (size_t)r * (top + 1);
        for (int v = 0; v <= top; v++) lv[v] = 0;
        for (int x = 0; x < M; x++) {
            long y = (r + x) % q;
            int v = (y == 0) ? top : vp(y, p);
            buf[x] = (unsigned char)v;
            for (int w = 1; w <= v; w++) lv[w] |= 1ULL << x;
        }
    }
    /* pointwise-minimal, deduplicated: Q <= P iff {Q >= w} subset of {P >= w} for every w */
    char *keep = malloc(cnt); memset(keep, 1, cnt);
    for (int a = 0; a < cnt; a++) {
        const unsigned long long *la = lev + (size_t)a * (top + 1);
        for (int b = 0; b < cnt && keep[a]; b++) {
            if (a == b) continue;
            const unsigned long long *lb = lev + (size_t)b * (top + 1);
            int le = 1, eq = 1;
            for (int w = 1; w <= top; w++) { if (lb[w] & ~la[w]) { le = 0; break; } if (lb[w] != la[w]) eq = 0; }
            if (!le) continue;
            if (!eq) keep[a] = 0;                    /* b strictly below a */
            else if (b < a) keep[a] = 0;             /* duplicate of an earlier pattern */
        }
    }
    int k = 0;
    for (int a = 0; a < cnt; a++) if (keep[a]) k++;
    if (k > MAXPAT) { fprintf(stderr, "too many patterns\n"); exit(3); }
    pats[i] = malloc((size_t)k * M); npat[i] = 0; mxp[i] = 0;
    for (int a = 0; a < cnt; a++) if (keep[a]) {
        memcpy(pats[i] + (size_t)npat[i] * M, all + (size_t)a * M, M);
        patres[i][npat[i]] = a; patv0[i][npat[i]] = top;
        int c = single_cover(all + (size_t)a * M, e);
        if (c > mxp[i]) mxp[i] = c;
        npat[i]++;
    }
    free(all); free(lev); free(keep);
}

/* ---- exact min cover of the assigned primes (include/exclude branching) ---- */
static int na, asg[MAXPR];
static unsigned char val[MAXM][MAXPR];   /* val[x][k] for assigned k */

static int feas(int *rem, int budget, char *used) {
    int pick = -1, best = 1 << 30;
    for (int k = 0; k < na; k++) {
        if (rem[k] <= 0) continue;
        int c = 0, mx = 0;
        for (int x = 0; x < M; x++) if (!used[x] && val[x][k]) { c++; if (val[x][k] > mx) mx = val[x][k]; }
        if (c == 0) return 0;
        if ((rem[k] + mx - 1) / mx > budget) return 0;
        if (c < best) { best = c; pick = k; }
    }
    if (pick < 0) return 1;
    if (budget == 0) return 0;
    int cand[MAXM], nc = 0;
    for (int x = 0; x < M; x++) if (!used[x] && val[x][pick]) cand[nc++] = x;
    int ok = 0;
    for (int c = 0; c < nc && !ok; c++) {
        int x = cand[c];
        for (int k = 0; k < na; k++) rem[k] -= val[x][k];
        used[x] = 1;
        ok = feas(rem, budget - 1, used);
        used[x] = 0;
        for (int k = 0; k < na; k++) rem[k] += val[x][k];
        if (!ok) used[x] = 2;            /* excluded for the later siblings */
    }
    for (int c = 0; c < nc; c++) if (used[cand[c]] == 2) used[cand[c]] = 0;
    return ok;
}

static int mincover(int lo, int hi) {   /* least b in [lo, hi] feasible, or hi+1 */
    for (int x = 0; x < M; x++) for (int k = 0; k < na; k++) {
        int i = ord[k]; val[x][k] = pats[i][(size_t)asg[k] * M + x];
    }
    for (int b = lo; b <= hi; b++) {
        int rem[MAXPR]; char used[MAXM]; memset(used, 0, M);
        for (int k = 0; k < na; k++) rem[k] = ep[ord[k]];
        if (feas(rem, b, used)) return b;
    }
    return hi + 1;
}

static int restm[MAXPR + 1];
static int best, T, failed, failasg[MAXPR];

static void bbmax(int lo) {   /* lo: cover of the parent (lower bound) */
    nodes++;
    int hi = lo + restm[na];
    int c = mincover(lo, 64);
    if (c > best) best = c;
    if (na == np) return;
    if (c + restm[na] <= best) return;
    int i = ord[na];
    for (int k = 0; k < npat[i]; k++) { asg[na] = k; na++; bbmax(c); na--; }
    (void)hi;
}

static void bbdec(int lo) {
    if (failed) return;
    nodes++;
    int c = mincover(lo, T + 1);
    if (c > T) { failed = 1; for (int k = 0; k < na; k++) failasg[k] = asg[k]; for (int k = na; k < np; k++) failasg[k] = 0; return; }
    if (c + restm[na] <= T) return;
    if (na == np) return;   /* c <= T */
    int i = ord[na];
    for (int k = 0; k < npat[i] && !failed; k++) { asg[na] = k; na++; bbdec(c); na--; }
}

static void setup(void) {
    M = A[n - 1]; np = 0;
    if (M > MAXM) { fprintf(stderr, "M > %d not supported\n", MAXM); exit(4); }
    for (int a = 0; a < n; a++) {
        int x = A[a];
        for (int d = 2; d * d <= x; d++) while (x % d == 0) {
            int f = -1; for (int t = 0; t < np; t++) if (pr[t] == d) f = t;
            if (f < 0) { pr[np] = d; ep[np] = 1; np++; } else ep[f]++;
            x /= d;
        }
        if (x > 1) { int f = -1; for (int t = 0; t < np; t++) if (pr[t] == x) f = t;
            if (f < 0) { pr[np] = x; ep[np] = 1; np++; } else ep[f]++; }
    }
    for (int i = 0; i < np; i++) { build(i); ord[i] = i; }
    /* order: larger single-prime worst cover first, ties by more patterns last */
    for (int a = 1; a < np; a++) { int v = ord[a], b = a - 1;
        while (b >= 0 && (mxp[ord[b]] < mxp[v] || (mxp[ord[b]] == mxp[v] && npat[ord[b]] > npat[v]))) { ord[b + 1] = ord[b]; b--; }
        ord[b + 1] = v; }
    restm[np] = 0;
    for (int k = np - 1; k >= 0; k--) restm[k] = restm[k + 1] + mxp[ord[k]];
}
static void teardown(void) { for (int i = 0; i < np; i++) free(pats[i]); }

static void do_set(int mode) {
    for (int a = 1; a < n; a++) { int v = A[a], b = a - 1; while (b >= 0 && A[b] > v) { A[b + 1] = A[b]; b--; } A[b + 1] = v; }
    setup();
    nodes = 0; na = 0;
    for (int a = 0; a < n; a++) printf("%d ", A[a]);
    if (mode == 0) { best = 0; bbmax(0); printf("maxh %d nodes %ld\n", best, nodes); }
    else {
        failed = 0; bbdec(0);
        if (!failed) printf("OK nodes %ld\n", nodes);
        else { printf("FAIL nodes %ld", nodes);
            for (int k = 0; k < np; k++) { int i = ord[k]; printf(" p%d:r%ld:v%d", pr[i], patres[i][failasg[k]], patv0[i][failasg[k]]); }
            printf("\n"); }
    }
    fflush(stdout);
    teardown();
}

static int nn = 7;
static void gen(int start, int depth, int mode) {
    if (depth == nn - 1) { n = nn; A[nn - 1] = M; do_set(mode); return; }
    for (int x = start; x < M; x++) { A[depth] = x; gen(x + 1, depth + 1, mode); }
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    int mode = !strcmp(argv[1], "dec");
    int ai = 2;
    if (mode) { T = atoi(argv[2]); ai = 3; }
    if (!mode && argc >= 4) {
        int lo = atoi(argv[2]), hi = atoi(argv[3]);
        if (argc >= 5) nn = atoi(argv[4]);
        for (int m = lo; m <= hi; m++) { int Mm = m; M = Mm; gen(2, 0, 0); }
        return 0;
    }
    (void)ai;
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        char *s = line;
        if (line[0] == '#' || line[0] == 'M') continue;
        if (line[0] == 'R') { s += 2; while (*s && *s != ' ') s++; }
        else if (line[0] >= 'A' && line[0] <= 'Z') s += 1;
        n = 0;
        while (*s) { while (*s == ' ') s++; if (*s < '0' || *s > '9') break; A[n++] = atoi(s); while (*s >= '0' && *s <= '9') s++; if (n == 15) break; }
        if (n < 1) continue;
        do_set(mode);
    }
    return 0;
}
