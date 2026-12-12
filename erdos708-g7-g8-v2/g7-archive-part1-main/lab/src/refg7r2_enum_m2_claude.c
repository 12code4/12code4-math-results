/* refg7r2_enum_m2_claude.c -- independent referee enumerator for Entry 130 (g(7) part B, round 2).
 * Machine 2 referee lane (Claude Opus 5.5 agent), 2026-11-26.  Written from the note's definitions,
 * WITHOUT reading src/g7r*_claude.c.
 *
 * For each M in [MLO, MHI] it enumerates 7-sets A with max A = M that survive a chosen list of
 * necessary conditions for h(A, I) = 10 on some window I of length M (M >= 441):
 *   always (CB-free, refereed inputs only):
 *     L0  M composite; no prime in A (Lemma A(a): prime => h <= g(6)+1 = 9);
 *     L1  every pair {x, y} of A (M allowed) has xy NOT W'-packable at (6,3)
 *         (Peeling Lemma / Lemma PM with g(5) = 6);
 *     L2  every triple of A (M allowed) NOT W'-packable at (5,4) (Lemma PM with g(4) = 5);
 *     L3  A not inside {p, p^2, pq} (Theorem S class maximum 9 for n = 7);
 *   option --tv : TV(A) >= 10, TV(A\x) >= 8, TV(A\{x,y}) >= 6 (non-max x,y)   (Theorem TV + W', GS)
 *   option --cb : N(A) >= 3, N(A\x) >= 2, N(A\{x,y}) >= 1 (non-max)          (Theorem CB, via Lemma HN)
 *   option --oe : drop sets with |A1| = 1 (Theorem OE, the statement under review)
 *   option --en : Proposition EN leaf filter (given CB), implemented from the note's text
 *   option --a1one : keep ONLY sets with |A1| = 1 (A1 = elements not of the form p^2 or pq)
 *   option --list  : print every surviving set
 * The W' decider is exact (no call limit).
 * Build: gcc -O2 -o refenum src/refg7r2_enum_m2_claude.c
 * Usage: ./refenum MLO MHI [--tv] [--cb] [--oe] [--en] [--a1one] [--list] [--count]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 20000
static int spf[MAXN + 1];
static long long MM; /* current M */

typedef struct { int np; int p[12]; int e[12]; } fac_t;

static void factor(long long x, fac_t *f) {
    f->np = 0;
    while (x > 1) {
        int p = spf[x], e = 0;
        while (x % p == 0) { x /= p; e++; }
        f->p[f->np] = p; f->e[f->np] = e; f->np++;
    }
}
static void fmul(fac_t *a, const fac_t *b) { /* a *= b */
    for (int i = 0; i < b->np; i++) {
        int j;
        for (j = 0; j < a->np; j++) if (a->p[j] == b->p[i]) { a->e[j] += b->e[i]; break; }
        if (j == a->np) { a->p[a->np] = b->p[i]; a->e[a->np] = b->e[i]; a->np++; }
    }
}
static int fomega(const fac_t *f) { int s = 0; for (int i = 0; i < f->np; i++) s += f->e[i]; return s; }

/* W'-packable: G | q_1..q_s p_1..p_m, s+m <= k, sorted q_(i) <= M/(r+i), p_j arbitrary primes. */
static int pk_rec(int *e, const int *p, int np, int r, int i, int kleft, long long prevmax) {
    int om = 0; for (int j = 0; j < np; j++) om += e[j];
    if (om <= kleft) return 1;
    if (kleft == 0) return 0;
    long long cap = MM / (r + i); if (cap > prevmax) cap = prevmax;
    if (cap < 4) return 0;
    /* enumerate divisors d of current G with 2 <= Omega(d), d <= cap, then recurse (descending pieces) */
    int d[12]; for (int j = 0; j < np; j++) d[j] = 0;
    /* iterative odometer over exponent vectors */
    while (1) {
        /* advance */
        int j = 0;
        while (j < np) {
            d[j]++;
            if (d[j] <= e[j]) break;
            d[j] = 0; j++;
        }
        if (j == np) break;
        long long v = 1; int od = 0, ok = 1;
        for (int t = 0; t < np && ok; t++) for (int u = 0; u < d[t]; u++) { v *= p[t]; od++; if (v > cap) { ok = 0; break; } }
        if (!ok || od < 2) continue;
        for (int t = 0; t < np; t++) e[t] -= d[t];
        int res = pk_rec(e, p, np, r, i + 1, kleft - 1, v);
        for (int t = 0; t < np; t++) e[t] += d[t];
        if (res) return 1;
    }
    return 0;
}
static int packable(const fac_t *G, int r, int k) {
    int e[12], p[12];
    for (int j = 0; j < G->np; j++) { e[j] = G->e[j]; p[j] = G->p[j]; }
    return pk_rec(e, p, G->np, r, 1, k, (long long)4e18);
}

/* TV(X; L) = sum_p m_p, m_p least m with the m largest p-adic valuations in [1, L] summing to >= e_p */
static int tv_prime(int p, int ep, long long L) {
    if (ep <= 0) return 0;
    /* valuations of 1..L sorted descending: counts c_j = floor(L/p^j) - floor(L/p^{j+1}) with valuation j */
    int jmax = 0; long long pw = 1; while (pw * p <= L) { pw *= p; jmax++; }
    int m = 0, sum = 0;
    for (int j = jmax; j >= 1; j--) {
        long long pj = 1; for (int t = 0; t < j; t++) pj *= p;
        long long cnt = L / pj - L / (pj * p);
        for (long long c = 0; c < cnt; c++) { sum += j; m++; if (sum >= ep) return m; }
    }
    return 1000; /* cannot cover: impossible for admissible sets */
}
static int tv_set(const int *X, int nx, long long L) {
    fac_t P; P.np = 0;
    for (int i = 0; i < nx; i++) { fac_t f; factor(X[i], &f); fmul(&P, &f); }
    int s = 0; for (int i = 0; i < P.np; i++) s += tv_prime(P.p[i], P.e[i], L);
    return s;
}

/* nullity N(X) = sum (omega-1) - (V - c) of the prime-support hypergraph */
static int par[64], prm[64], nprm;
static int fnd(int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; }
static int pidx(int p) { for (int i = 0; i < nprm; i++) if (prm[i] == p) return i; prm[nprm] = p; par[nprm] = nprm; return nprm++; }
static int nullity(const int *X, int nx) {
    nprm = 0; int so = 0;
    for (int i = 0; i < nx; i++) {
        fac_t f; factor(X[i], &f); so += f.np - 1;
        int r0 = pidx(f.p[0]);
        for (int j = 1; j < f.np; j++) { int a = fnd(r0), b = fnd(pidx(f.p[j])); if (a != b) par[a] = b; }
    }
    int c = 0; for (int i = 0; i < nprm; i++) if (fnd(i) == i) c++;
    return so - (nprm - c);
}
static int in_S(int x) { /* p^2 or pq (p != q) */
    fac_t f; factor(x, &f);
    if (f.np == 1 && f.e[0] == 2) return 1;
    if (f.np == 2 && f.e[0] == 1 && f.e[1] == 1) return 1;
    return 0;
}

/* Proposition EN leaf filter, implemented from the note (section 4) */
static int en_excludes(const int *A, int n) {
    for (int ia = 0; ia < n; ia++) {
        int a = A[ia];
        if (in_S(a)) continue;
        int B[8], nb = 0; for (int i = 0; i < n; i++) if (i != ia) B[nb++] = A[i];
        if (nullity(B, nb) != 2) continue;
        fac_t fa; factor(a, &fa);
        int sfok = 1;
        for (int j = 0; j < fa.np && sfok; j++) {
            long long p2 = (long long)fa.p[j] * fa.p[j]; int cnt = 0;
            for (int i = 0; i < n; i++) if (A[i] % p2 == 0) cnt++;
            if (cnt > 1) sfok = 0;
        }
        if (!sfok) continue;
        /* EN applies to a: conclusion must hold for some F among elements of B with 2x > M */
        int sqf = 1; for (int j = 0; j < fa.np; j++) if (fa.e[j] > 1) sqf = 0;
        if (!sqf || 2LL * a <= MM) return 1;
        int big[8], nbig = 0; for (int i = 0; i < nb; i++) if (2LL * B[i] > MM) big[nbig++] = i;
        int found = 0;
        for (int mask = 1; mask < (1 << nbig) && !found; mask++) {
            int F[8], nf = 0, inF[8] = {0};
            for (int t = 0; t < nbig; t++) if (mask >> t & 1) { F[nf++] = B[big[t]]; inF[big[t]] = 1; }
            /* connected: nullity machinery gives components; need 1 component on V(F) */
            nprm = 0;
            for (int i = 0; i < nf; i++) { fac_t f; factor(F[i], &f); int r0 = pidx(f.p[0]);
                for (int j = 1; j < f.np; j++) { int x = fnd(r0), y = fnd(pidx(f.p[j])); if (x != y) par[x] = y; } }
            int c = 0; for (int i = 0; i < nprm; i++) if (fnd(i) == i) c++;
            if (c != 1) continue;
            int VF[64], nvf = nprm; for (int i = 0; i < nprm; i++) VF[i] = prm[i];
            int ok = 1;
            for (int j = 0; j < fa.np && ok; j++) { int in = 0; for (int i = 0; i < nvf; i++) if (VF[i] == fa.p[j]) in = 1; if (!in) ok = 0; }
            for (int i = 0; i < nb && ok; i++) if (!inF[i]) {
                fac_t f; factor(B[i], &f); int m = 0;
                for (int j = 0; j < f.np; j++) for (int t = 0; t < nvf; t++) if (VF[t] == f.p[j]) m++;
                if (m > 1) ok = 0;
            }
            if (ok) found = 1;
        }
        if (!found) return 1;
    }
    return 0;
}

static int opt_tv, opt_cb, opt_oe, opt_en, opt_a1one, opt_list;
static int pool[4000], npool;
static unsigned char *adj; /* npool x npool: pair compatible (not packable at (6,3)) */
static long long residue;
static fac_t pf[4000];
static int isprime_(int x) { return x >= 2 && spf[x] == x; }

static int leaf_ok(int *A) { /* A[0..6], A[6] = M */
    int n = 7;
    int na1 = 0; for (int i = 0; i < n; i++) if (!in_S(A[i])) na1++;
    if (na1 == 0) return 0;                 /* L3: Theorem S class maximum */
    if (opt_a1one && na1 != 1) return 0;
    if (opt_oe && na1 == 1) return 0;
    if (opt_tv) {
        if (tv_set(A, 7, MM) < 10) return 0;
        for (int x = 0; x < 7; x++) { int X[7], m = 0; for (int i = 0; i < 7; i++) if (i != x) X[m++] = A[i]; if (tv_set(X, 6, MM) < 8) return 0; }
        for (int x = 0; x < 6; x++) for (int y = x + 1; y < 6; y++) { int X[7], m = 0; for (int i = 0; i < 7; i++) if (i != x && i != y) X[m++] = A[i]; if (tv_set(X, 5, MM) < 6) return 0; }
    }
    if (opt_cb) {
        if (nullity(A, 7) < 3) return 0;
        for (int x = 0; x < 7; x++) { int X[7], m = 0; for (int i = 0; i < 7; i++) if (i != x) X[m++] = A[i]; if (nullity(X, 6) < 2) return 0; }
        for (int x = 0; x < 6; x++) for (int y = x + 1; y < 6; y++) { int X[7], m = 0; for (int i = 0; i < 7; i++) if (i != x && i != y) X[m++] = A[i]; if (nullity(X, 5) < 1) return 0; }
    }
    if (opt_en && en_excludes(A, 7)) return 0;
    return 1;
}

static int chosen[7];
static fac_t Mf;
static unsigned char *tcache; /* 0 unknown, 1 ok (not packable), 2 packable; only for triples of pool indices */
static int triple_ok_raw(int i, int j, int k);
static int triple_ok(int i, int j, int k) {
    if (k < 0 || !tcache) return triple_ok_raw(i, j, k);
    size_t id = ((size_t)i * npool + j) * npool + k;
    if (!tcache[id]) tcache[id] = triple_ok_raw(i, j, k) ? 1 : 2;
    return tcache[id] == 1;
}
static int triple_ok_raw(int i, int j, int k) { /* indices into pool, or -1 for M */
    fac_t G; G.np = 0;
    int ids[3] = {i, j, k};
    for (int t = 0; t < 3; t++) { if (ids[t] < 0) fmul(&G, &Mf); else fmul(&G, &pf[ids[t]]); }
    return !packable(&G, 5, 4);
}
static void rec(int depth, int start) {
    if (depth == 6) {
        int A[7]; for (int i = 0; i < 6; i++) A[i] = pool[chosen[i]]; A[6] = (int)MM;
        if (leaf_ok(A)) {
            residue++;
            if (opt_list) { printf("SET"); for (int i = 0; i < 7; i++) printf(" %d", A[i]); printf("\n"); }
        }
        return;
    }
    for (int c = start; c < npool; c++) {
        int ok = 1;
        for (int t = 0; t < depth && ok; t++) if (!adj[chosen[t] * npool + c]) ok = 0;
        if (!ok) continue;
        if (npool - c < 6 - depth) return;
        for (int t = 0; t < depth && ok; t++) for (int u = t + 1; u < depth && ok; u++) if (!triple_ok(chosen[t], chosen[u], c)) ok = 0;
        if (!ok) continue;
        chosen[depth] = c;
        rec(depth + 1, c + 1);
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
    int mlo = atoi(argv[1]), mhi = atoi(argv[2]);
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--tv")) opt_tv = 1;
        else if (!strcmp(argv[i], "--cb")) opt_cb = 1;
        else if (!strcmp(argv[i], "--oe")) opt_oe = 1;
        else if (!strcmp(argv[i], "--en")) opt_en = 1;
        else if (!strcmp(argv[i], "--a1one")) opt_a1one = 1;
        else if (!strcmp(argv[i], "--list")) opt_list = 1;
    }
    for (int i = 0; i <= MAXN; i++) spf[i] = 0;
    for (int i = 2; i <= MAXN; i++) if (!spf[i]) for (int j = i; j <= MAXN; j += i) if (!spf[j]) spf[j] = i;
    long long total = 0;
    for (int M = mlo; M <= mhi; M++) {
        MM = M;
        if (isprime_(M)) { printf("M %d prime residue 0\n", M); continue; }
        factor(M, &Mf);
        npool = 0;
        for (int x = 4; x < M; x++) {
            if (isprime_(x)) continue;
            fac_t f; factor(x, &f); fac_t G = f; fmul(&G, &Mf);
            if (packable(&G, 6, 3)) continue;
            pf[npool] = f; pool[npool++] = x;
        }
        adj = calloc((size_t)npool * npool + 1, 1);
        for (int i = 0; i < npool; i++) for (int j = i + 1; j < npool; j++) {
            fac_t G = pf[i]; fmul(&G, &pf[j]);
            int c = !packable(&G, 6, 3) && triple_ok(i, j, -1);
            adj[i * npool + j] = adj[j * npool + i] = (unsigned char)c;
        }
        residue = 0;
        tcache = (npool <= 400) ? calloc((size_t)npool * npool * npool + 1, 1) : NULL;
        if (npool >= 6) rec(0, 0);
        free(adj); free(tcache); tcache = NULL;
        printf("M %d pool %d residue %lld\n", M, npool, residue);
        fflush(stdout);
        total += residue;
    }
    printf("DONE %d %d total %lld\n", mlo, mhi, total);
    return 0;
}
