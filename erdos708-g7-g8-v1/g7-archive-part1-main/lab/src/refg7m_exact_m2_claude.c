/* refg7m_exact_m2_claude.c -- independent exact all-window checker for demands.
 * Referee of Entry 150 (g(7) lane A), machine 2. Written from the definitions
 * (Entry 0 Sec. 1) without reading the authors' g7f code.
 *
 * Problem: demand D = prod p^e_p, window length M. H_M(D) = max over windows
 * I = {x+1..x+M} (x >= 0) of h(D,I) = min{|B| : B subset I, D | prod B}.
 *
 * Reduction (proved in the review note, Sec. 3): let j*_p = min{j : p^j >= M},
 * J_p = min(e_p, j*_p). The capped valuation c_p(i) = min(v_p(r_p+i), J_p), with
 * r_p = (x+1) mod p^{J_p}, gives h_capped >= h(actual) (actual valuations are
 * pointwise >= capped ones, or capping at e_p is harmless), and every vector
 * (r_p) is realised by a window whose actual valuations equal the capped ones
 * (CRT; lift r_p mod p^{J_p+1} so the unique multiple of p^{J_p} has valuation
 * exactly J_p). Hence H_M(D) = max over (r_p) in prod Z/p^{J_p} of h_capped.
 *
 * Algorithm: enumerate the r_p prime by prime (order: decreasing single-prime
 * worst cost W_p). At a node with assigned set S and unassigned U, the bound
 * h(D_S, pattern) + H(D_U) >= h(D, any completion) (union of covers) prunes:
 * if h(D_S) <= T - H(D_U) the node is OK. H(D_U) is computed exactly by the
 * same routine (memoised by subset). Leaves: exact DFS decision "h <= T".
 * Modes: input lines "M T p e p e ..." -> decide H_M(D) <= T (OK/FAIL+witness);
 *        "max M p e ..." -> exact H_M(D).
 * Build: gcc -O2 -o refg7m_exact_m2_claude refg7m_exact_m2_claude.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXP 8
#define MAXM 512

static int M, np;
static int P[MAXP], E[MAXP], J[MAXP], MOD[MAXP];
static unsigned char *VAL[MAXP];   /* VAL[k][r*M+i] = capped valuation */
static int Wsingle[MAXP];
static int NPAT[MAXP];            /* number of distinct (minimal) patterns kept */
static int *PATR[MAXP];           /* a residue realising each kept pattern */
static int usedom = 1;            /* drop pointwise-dominated patterns (h is antitone) */
static long long nodecap = 4000000000LL;
static int capped;
static int order[MAXP];
static long long nodes;

static int vcap(long long n, int p, int cap) { /* n mod p^cap, n==0 -> cap */
    int v = 0; if (n == 0) return cap;
    while (n % p == 0 && v < cap) { n /= p; v++; }
    return v;
}

/* ---------- exact decision on a fixed pattern ---------- */
/* elements: vectors over a subset of primes (mask). */
static int ne;
static unsigned char ev[MAXM][MAXP];
static int used[MAXM];       /* 0 free, 1 in B, 2 excluded */

static int lb_prime(int k, int need) {
    /* min #free elements to supply `need` units of prime k (greedy by valuation) */
    if (need <= 0) return 0;
    int cnt[16] = {0};
    for (int i = 0; i < ne; i++) if (!used[i] && ev[i][k]) cnt[ev[i][k]]++;
    int c = 0;
    for (int v = 15; v >= 1 && need > 0; v--) {
        while (cnt[v] > 0 && need > 0) { need -= v; cnt[v]--; c++; }
    }
    return need > 0 ? 1000 : c;
}

static int dfs(int *rem, int budget) {
    int kbest = -1, lbmax = 0, any = 0;
    for (int k = 0; k < np; k++) if (rem[k] > 0) {
        any = 1;
        int l = lb_prime(k, rem[k]);
        if (l > budget) return 0;
        if (l > lbmax || kbest < 0) { lbmax = l; kbest = k; }
    }
    if (!any) return 1;
    if (budget <= 0) return 0;
    /* Branch on the elements with ev[.][kbest] > 0 (every cover contains one; after a branch
     * fails, its element is excluded from the later branches).  Elements whose capped
     * contribution vector min(ev, rem) is the same are interchangeable in every deeper node
     * (rem only decreases), so a failed representative excludes its whole group. */
    int cand[MAXM], score[MAXM], nc = 0;
    unsigned long long key[MAXM];
    for (int i = 0; i < ne; i++) if (!used[i] && ev[i][kbest] > 0) {
        unsigned long long kk = 0; int sc = 0;
        for (int k = 0; k < np; k++) {
            int c = rem[k] > 0 ? (ev[i][k] < rem[k] ? ev[i][k] : rem[k]) : 0;
            sc += c; kk |= (unsigned long long)c << (5 * k);
        }
        int j = nc++;
        while (j > 0 && (score[j - 1] < sc || (score[j - 1] == sc && key[j - 1] < kk))) {
            score[j] = score[j - 1]; key[j] = key[j - 1]; cand[j] = cand[j - 1]; j--;
        }
        score[j] = sc; key[j] = kk; cand[j] = i;
    }
    int excl[MAXM], nx = 0, ok = 0;
    for (int c = 0; c < nc && !ok; ) {
        int i = cand[c];
        int r2[MAXP];
        for (int k = 0; k < np; k++) r2[k] = rem[k] - ev[i][k];
        used[i] = 1;
        ok = dfs(r2, budget - 1);
        used[i] = 2; excl[nx++] = i;
        int c2 = c + 1;
        while (c2 < nc && key[c2] == key[c]) { used[cand[c2]] = 2; excl[nx++] = cand[c2]; c2++; }
        c = c2;
    }
    for (int x = 0; x < nx; x++) used[excl[x]] = 0;
    return ok;
}

/* current per-position vectors */
static unsigned char cur[MAXM][MAXP];

static int decide_pattern(unsigned mask, int T) {
    /* h(D restricted to mask, current pattern) <= T ? */
    if (T < 0) return 0;
    ne = 0;
    int rem[MAXP];
    for (int k = 0; k < np; k++) rem[k] = (mask >> k & 1) ? E[k] : 0;
    for (int i = 0; i < M; i++) {
        int nz = 0;
        for (int k = 0; k < np; k++) {
            unsigned char v = (mask >> k & 1) ? cur[i][k] : 0;
            ev[ne][k] = v; if (v) nz = 1;
        }
        if (nz) { used[ne] = 0; ne++; }
    }
    return dfs(rem, T);
}

/* ---------- adversary enumeration ---------- */
static int Hmemo[1 << MAXP];
static int witness[MAXP];

static int Hsub(unsigned mask);

/* enumerate offsets for primes of `mask` in global order; returns 1 if every
 * completion has h <= T. lst = list of primes (indices) of mask in order. */
static int enum_rec(unsigned mask, int *lst, int nl, int depth, unsigned assigned, int T) {
    nodes++;
    if (depth > 0) {
        unsigned un = mask & ~assigned;
        int hu = un ? Hsub(un) : 0;
        if (decide_pattern(assigned, T - hu)) return 1;
        if (!un) { /* leaf and failed */
            return 0;
        }
    }
    if (nodes > nodecap) { capped = 1; return 1; }
    int k = lst[depth];
    for (int q = 0; q < NPAT[k]; q++) {
        int r = PATR[k][q];
        for (int i = 0; i < M; i++) cur[i][k] = VAL[k][(long)r * M + i];
        if (!enum_rec(mask, lst, nl, depth + 1, assigned | (1u << k), T)) {
            witness[k] = r; return 0;
        }
    }
    return 1;
}

static int decide_mask(unsigned mask, int T) {
    int lst[MAXP], nl = 0;
    for (int o = 0; o < np; o++) if (mask >> order[o] & 1) lst[nl++] = order[o];
    unsigned char save[MAXM][MAXP];
    memcpy(save, cur, sizeof(cur));
    int r = enum_rec(mask, lst, nl, 0, 0, T);
    memcpy(cur, save, sizeof(cur));
    return r;
}

static int Hsub(unsigned mask) {
    if (Hmemo[mask] >= 0) return Hmemo[mask];
    int lo = 0, nb = 0;
    for (int k = 0; k < np; k++) if (mask >> k & 1) { nb++; if (Wsingle[k] > lo) lo = Wsingle[k]; }
    int T;
    if (nb == 1) T = lo;
    else for (T = lo; !decide_mask(mask, T); T++) ;
    Hmemo[mask] = T;
    return T;
}

static void setup(void) {
    for (int k = 0; k < np; k++) {
        int js = 0; long long pw = 1;
        while (pw < M) { pw *= P[k]; js++; }
        J[k] = E[k] < js ? E[k] : js;
        long long m = 1; for (int j = 0; j < J[k]; j++) m *= P[k];
        MOD[k] = (int)m;
        free(VAL[k]);
        VAL[k] = malloc((size_t)m * M);
        for (long long r = 0; r < m; r++)
            for (int i = 0; i < M; i++)
                VAL[k][r * M + i] = (unsigned char)vcap((r + i) % m, P[k], J[k]);
        /* single prime worst cost */
        int worst = 0;
        for (long long r = 0; r < m; r++) {
            int cnt[16] = {0}, need = E[k], c = 0;
            for (int i = 0; i < M; i++) cnt[VAL[k][r * M + i]]++;
            for (int v = 15; v >= 1 && need > 0; v--)
                while (cnt[v] > 0 && need > 0) { need -= v; cnt[v]--; c++; }
            if (need > 0) c = 1000;
            if (c > worst) worst = c;
        }
        Wsingle[k] = worst;
        /* distinct patterns, then (optionally) only the pointwise-minimal ones.
           Soundness: h is antitone in the valuation vector at each position, and the residues of
           different primes are independent (CRT), so a pattern Q <= P pointwise gives h >= h(P)
           for every choice at the other primes; dropping P loses no maximum. */
        free(PATR[k]);
        int *keep = malloc(sizeof(int) * m); int nk = 0;
        for (long long r = 0; r < m; r++) {
            const unsigned char *a = VAL[k] + r * M;
            int dup = 0;
            for (int j = 0; j < nk && !dup; j++)
                if (!memcmp(a, VAL[k] + (long)keep[j] * M, M)) dup = 1;
            if (!dup) keep[nk++] = (int)r;
        }
        if (usedom) {
            int *kk = malloc(sizeof(int) * nk); int n2 = 0;
            for (int a = 0; a < nk; a++) {
                const unsigned char *pa = VAL[k] + (long)keep[a] * M;
                int dom = 0;
                for (int b = 0; b < nk && !dom; b++) {
                    if (b == a) continue;
                    const unsigned char *pb = VAL[k] + (long)keep[b] * M;
                    int le = 1;
                    for (int i = 0; i < M; i++) if (pb[i] > pa[i]) { le = 0; break; }
                    if (le) dom = 1;   /* pb <= pa pointwise and pb != pa (distinct patterns) */
                }
                if (!dom) kk[n2++] = keep[a];
            }
            free(keep); keep = kk; nk = n2;
        }
        PATR[k] = keep; NPAT[k] = nk;
    }
    /* order: decreasing Wsingle, ties: larger modulus first */
    for (int k = 0; k < np; k++) order[k] = k;
    for (int a = 0; a < np; a++) for (int b = a + 1; b < np; b++) {
        int ka = order[a], kb = order[b];
        if (Wsingle[kb] > Wsingle[ka] || (Wsingle[kb] == Wsingle[ka] && MOD[kb] > MOD[ka])) {
            order[a] = kb; order[b] = ka;
        }
    }
    for (int m = 0; m < (1 << MAXP); m++) Hmemo[m] = -1;
}

int main(int argc, char **argv) {
    char line[4096];
    for (int a = 1; a < argc; a++) {
        if (!strcmp(argv[a], "--nodom")) usedom = 0;
        else if (!strcmp(argv[a], "--cap") && a + 1 < argc) nodecap = atoll(argv[++a]);
    }
    while (fgets(line, sizeof line, stdin)) {
        char *s = line; while (*s == ' ') s++;
        if (*s == '#' || *s == '\n' || *s == 0) continue;
        int maxmode = 0, T = 0;
        char *tok = strtok(s, " \t\n");
        if (!strcmp(tok, "max")) { maxmode = 1; tok = strtok(NULL, " \t\n"); }
        M = atoi(tok);
        if (!maxmode) T = atoi(strtok(NULL, " \t\n"));
        np = 0;
        while ((tok = strtok(NULL, " \t\n"))) {
            int p = atoi(tok); int e = atoi(strtok(NULL, " \t\n"));
            if (e > 0) { P[np] = p; E[np] = e; np++; }
        }
        clock_t t0 = clock();
        nodes = 0; capped = 0;
        setup();
        unsigned full = (1u << np) - 1;
        if (maxmode) {
            int H = np ? Hsub(full) : 0;
            printf("MAX%s M %d H %d nodes %lld time %.3f\n", capped ? "CAP" : "", M, H, nodes,
                   (double)(clock() - t0) / CLOCKS_PER_SEC);
        } else {
            int ok;
            if (np == 0) ok = (T >= 0);
            else {
                int lo = 0; for (int k = 0; k < np; k++) if (Wsingle[k] > lo) lo = Wsingle[k];
                if (lo > T) { ok = 0; for (int k = 0; k < np; k++) witness[k] = -1; }
                else ok = decide_mask(full, T);
            }
            printf("%s M %d T %d", capped ? "CAP" : ok ? "OK" : "FAIL", M, T);
            for (int k = 0; k < np; k++) printf(" %d^%d", P[k], E[k]);
            if (!ok) { printf(" witness"); for (int k = 0; k < np; k++) printf(" r%d=%d/%d", P[k], witness[k], MOD[k]); }
            printf(" nodes %lld time %.3f\n", nodes, (double)(clock() - t0) / CLOCKS_PER_SEC);
        }
        fflush(stdout);
    }
    return 0;
}
