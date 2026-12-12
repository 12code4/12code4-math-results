/* refg8_hexact_m2_claude.c -- independent exact max_I h(A, I) (referee of notes/g8-scout-m2-claude.md,
 * see notes/review-g8-m2-claude.md).  Written from the definition (JOURNAL Entry 0 §1); it uses no
 * code, lemma or table from the g7f / g8 / rv7 programs and no value of g.
 *
 * Model.  A = {a_1 < ... < a_n}, M = max A, e_p = v_p(prod A), window I_x = {x+1, ..., x+M}, x >= 0.
 * h(A, I) = min |B|, B subset I, with sum_{t in B} v_p(t) >= e_p for every p | prod A.
 * (R1) h depends on the capped valuations min(v_p(t), e_p) only, and by CRT the residues
 *      x mod p^{e_p} are independent across p (Entry 0 §1(f)).
 * (R2) Let J_p = least j with p^j >= M and K_p = min(e_p, J_p).  x mod p^{K_p} fixes min(v_p(t), K_p)
 *      at every position.  At most one position t* has v_p(t*) >= J_p (p^J >= M), and the p - 1
 *      lifts of x mod p^{J+1} with p^{J+1} not dividing t* give v_p(t*) = J exactly without changing
 *      any other position.  h is nonincreasing in every valuation, so the adversary's best is
 *      v_p(t*) = J; hence  max_x h = max over (r_p mod p^{K_p})_p of h for the valuations
 *      val_p(i) = K_p if p^{K_p} | (r_p + 1 + i), else v_p(r_p + 1 + i)   (all already <= K_p <= e_p,
 *      and when K_p = J_p < e_p the single top position carries exactly J_p).
 * (R3) If two residues give patterns u <= w pointwise, w can be dropped (monotonicity + CRT).
 * Search.  Primes are assigned one at a time (largest e_p first).  At a node with assigned set Q,
 *      c = exact min cover of the Q-demands (0/1 knapsack over positions, grouped by type);
 *      c <= h(any completion)  (lower bound), and
 *      h <= c + sum over unassigned p of cost_p, where
 *      cost_p(e) = least m with sum_{k<=m} g_k >= e, g_k = max{ j : floor(M/p^j) >= k }:
 *      every window has >= floor(M/p^j) multiples of p^j, so the k-th largest v_p in I is >= g_k and
 *      some E_p subset I with |E_p| = cost_p has sum_{E_p} v_p >= e_p.  B = C u (union of the E_p)
 *      covers every prime (sets may overlap; overlap only helps), so |B| <= c + sum cost_p.
 *      (sum_k g_k = sum_j floor(M/p^j) >= e_p by condition (D), so cost_p exists; the code also caps
 *      it by e, which is the same fact.)
 * Modes:  dec T  : decide "h <= T on every window"; prints OK, or FAIL with a witness x.
 *         max    : exact max over windows, with a witness x (CRT of the residues; x < prod p^{K_p}).
 * Input: one set per line, integers (a leading letter token is skipped).  Output: one line per set.
 * Build: gcc -O2 -o refg8_hexact refg8_hexact_m2_claude.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

#define MAXN 16
#define MAXM 1024
#define MAXP 32
#define MAXPAT 4096

typedef struct {
    int p, e, K, mod, J;
    int npat;
    int *res;               /* residue of each kept pattern */
    unsigned char *val;     /* npat * M valuations */
} Prime;

static int M, n, np;
static long A[MAXN];
static Prime P[MAXP];
static int order[MAXP];
static int T;               /* threshold (dec) or current LB (max) */
static int mode_max;
static long long nodes;
static int chosen[MAXP];
static int best_choice[MAXP];
static int failed;

/* knapsack buffers */
static int *dp;
static int dpsize;

static int vp(long t, int p) { int v = 0; while (t % p == 0) { t /= p; v++; } return v; }

static void build_prime(Prime *q) {
    int p = q->p;
    long pj = 1; int J = 0;
    while (pj < M) { pj *= p; J++; }
    q->J = J;
    q->K = q->e < J ? q->e : J;
    long mod = 1; for (int i = 0; i < q->K; i++) mod *= p;
    q->mod = (int)mod;
    unsigned char *all = malloc((size_t)mod * M);
    for (long r = 0; r < mod; r++) {
        for (int i = 0; i < M; i++) {
            long t = (r + 1 + i) % mod;
            all[r * M + i] = (unsigned char)(t == 0 ? q->K : vp(t, p));
        }
    }
    /* drop duplicates and dominated patterns (R3) */
    char *keep = malloc(mod);
    for (long r = 0; r < mod; r++) keep[r] = 1;
    for (long r = 0; r < mod; r++) {
        if (!keep[r]) continue;
        for (long s = 0; s < mod; s++) {
            if (s == r || !keep[s]) continue;
            /* does s dominate-drop r?  r dropped if pattern(s) <= pattern(r) pointwise (and s != r, tie broken by index) */
            int le = 1, eq = 1;
            for (int i = 0; i < M; i++) {
                unsigned char a = all[s * M + i], b = all[r * M + i];
                if (a > b) { le = 0; break; }
                if (a != b) eq = 0;
            }
            if (le && (!eq || s < r)) { keep[r] = 0; break; }
        }
    }
    int cnt = 0; for (long r = 0; r < mod; r++) cnt += keep[r];
    q->npat = cnt;
    q->res = malloc(sizeof(int) * cnt);
    q->val = malloc((size_t)cnt * M);
    int k = 0;
    for (long r = 0; r < mod; r++) if (keep[r]) {
        q->res[k] = (int)r;
        memcpy(q->val + (size_t)k * M, all + r * M, M);
        k++;
    }
    free(all); free(keep);
}

/* exact min cover of the demands of primes order[0..d-1] with the chosen patterns */
static int min_cover(int d) {
    int rad[MAXP], stride[MAXP];
    int S = 1;
    for (int j = 0; j < d; j++) { rad[j] = P[order[j]].e + 1; stride[j] = S; S *= rad[j]; }
    if (S > dpsize) { free(dp); dpsize = S; dp = malloc(sizeof(int) * S); }
    /* group positions into types */
    static int tv[MAXM][MAXP]; static int tc[MAXM]; int nt = 0;
    for (int i = 0; i < M; i++) {
        int v[MAXP]; int nz = 0;
        for (int j = 0; j < d; j++) {
            Prime *q = &P[order[j]];
            int x = q->val[(size_t)chosen[j] * M + i];
            if (x > q->e) x = q->e;
            v[j] = x; if (x) nz = 1;
        }
        if (!nz) continue;
        int f = -1;
        for (int t = 0; t < nt; t++) { int same = 1; for (int j = 0; j < d; j++) if (tv[t][j] != v[j]) { same = 0; break; } if (same) { f = t; break; } }
        if (f < 0) { f = nt++; for (int j = 0; j < d; j++) tv[f][j] = v[j]; tc[f] = 0; }
        tc[f]++;
    }
    const int INF = 1 << 28;
    for (int s = 0; s < S; s++) dp[s] = INF;
    dp[0] = 0;
    for (int t = 0; t < nt; t++) {
        int m = tc[t];
        for (int w = 1; m > 0; w <<= 1) {
            int take = w < m ? w : m; m -= take;
            /* item: weight take, vector take * tv[t] */
            for (int s = S - 1; s >= 0; s--) {
                if (dp[s] >= INF) continue;
                int ns = 0, rem = s;
                for (int j = 0; j < d; j++) {
                    int c = rem % rad[j]; rem /= rad[j];
                    int nc = c + take * tv[t][j];
                    if (nc > rad[j] - 1) nc = rad[j] - 1;
                    ns += nc * stride[j];
                }
                if (ns != s && dp[s] + take < dp[ns]) dp[ns] = dp[s] + take;
            }
        }
    }
    return dp[S - 1];   /* finite by (K) */
}

static int cost_p(int p, int e, int c) {
    int need = e, m = 0, k = 1;
    while (need > 0) {
        /* g_k = max{ j : floor(M/p^j) >= k + c } */
        int g = 0; long pj = p;
        while (M / pj >= k + c) { g++; pj *= p; }
        if (g == 0) break;
        need -= g; m++; k++;
    }
    if (need > 0) return e;
    return m < e ? m : e;
}

static int upper_extra(int d, int c) {
    int extra = 0;
    for (int j = d; j < np; j++) {
        Prime *q = &P[order[j]];
        (void)c;
        int k = cost_p(q->p, q->e, 0);
        extra += k;
    }
    return extra;
}

static void search(int d) {
    nodes++;
    if (failed && !mode_max) return;
    int c = (d == 0) ? 0 : min_cover(d);
    if (d == np) {
        if (mode_max) {
            if (c > T) { T = c; memcpy(best_choice, chosen, sizeof(chosen)); }
        } else if (c > T) { failed = 1; memcpy(best_choice, chosen, sizeof(chosen)); }
        return;
    }
    if (!mode_max && c > T) { failed = 1; memcpy(best_choice, chosen, sizeof(chosen)); return; }
    int ub = c + upper_extra(d, c);
    if (ub <= T) return;   /* every completion has h <= ub <= T */
    Prime *q = &P[order[d]];
    for (int k = 0; k < q->npat; k++) {
        chosen[d] = k;
        search(d + 1);
        if (failed && !mode_max) return;
    }
}

static long long witness_x(void) {
    /* CRT of residues r_p mod p^{K_p} (moduli coprime) */
    long long x = 0, mod = 1;
    for (int j = 0; j < np; j++) {
        Prime *q = &P[order[j]];
        long long r = q->res[best_choice[j]], m = q->mod;
        while (x % m != r) x += mod;   /* moduli small */
        mod *= m;
    }
    return x;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s dec T | max\n", argv[0]); return 1; }
    int T0 = 0;
    if (!strcmp(argv[1], "max")) mode_max = 1;
    else if (!strcmp(argv[1], "dec") && argc >= 3) T0 = atoi(argv[2]);
    else { fprintf(stderr, "bad mode\n"); return 1; }
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        n = 0; char *s = line;
        while (*s) {
            while (*s && !isdigit((unsigned char)*s)) { if (isalpha((unsigned char)*s)) { while (*s && !isspace((unsigned char)*s)) s++; } else s++; }
            if (!*s) break;
            if (n >= MAXN) { fprintf(stderr, "set too large\n"); return 2; }
            A[n++] = strtol(s, &s, 10);
        }
        if (n == 0) continue;
        M = 0; for (int i = 0; i < n; i++) if (A[i] > M) M = (int)A[i];
        /* primes */
        np = 0;
        for (int p = 2; p <= M; p++) {
            int isp = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) { isp = 0; break; }
            if (!isp) continue;
            int e = 0; for (int i = 0; i < n; i++) e += vp(A[i], p);
            if (e == 0) continue;
            if (np >= MAXP) { fprintf(stderr, "too many primes\n"); return 2; }
            P[np].p = p; P[np].e = e; build_prime(&P[np]); np++;
        }
        /* order: largest e first */
        for (int j = 0; j < np; j++) order[j] = j;
        for (int a = 0; a < np; a++) for (int b = a + 1; b < np; b++)
            if (P[order[b]].e > P[order[a]].e) { int t = order[a]; order[a] = order[b]; order[b] = t; }
        nodes = 0; failed = 0;
        memset(chosen, 0, sizeof chosen); memset(best_choice, 0, sizeof best_choice);
        T = mode_max ? 0 : T0;
        search(0);
        for (int i = 0; i < n; i++) printf("%ld ", A[i]);
        if (mode_max) printf("MAX %d x=%lld nodes=%lld\n", T, witness_x(), nodes);
        else if (failed) printf("FAIL x=%lld nodes=%lld\n", witness_x(), nodes);
        else printf("OK nodes=%lld\n", nodes);
        fflush(stdout);
        for (int j = 0; j < np; j++) { free(P[j].res); free(P[j].val); }
    }
    return 0;
}
