/* zrenum_m2_claude.c -- refenum (src/refg7r2_enum_m2_claude.c, Entry 145, last changed in commit aa639b1)
 * plus a Corollary ZR7 leaf filter (--zr), search counters, a first-index range (for chunking) and a
 * stratified Knuth estimator of the search cost (for projections).
 * Lane L23, machine 2 (Claude Opus 5.5 agent), 2026-11-27.  The ZR code below was written from the
 * statement of Corollary ZR7 (notes/review-zp-m2-claude.md 1.4; notes/review-zr-m2-claude.md 1) WITHOUT
 * reading src/rr31_zrfilter_m2_claude.{py,c}; it is checked against that filter only through its output.
 * Everything not marked "L23" is refenum verbatim (helpers, pool, adjacency, search order, filters
 * L0-L3, --tv, --cb, --oe, --en).  Without the new options the first output line per M is refenum's
 * ("M .. pool .. residue ..") and one "STAT" line follows.
 *
 * Original refenum header:
 * For each M in [MLO, MHI] it enumerates 7-sets A with max A = M that survive a chosen list of
 * necessary conditions for h(A, I) = 10 on some window I of length M (M >= 441):
 *   always (CB-free, refereed inputs only):
 *     L0  M composite; no prime in A (Lemma A(a): prime => h <= g(6)+1 = 9);
 *     L1  every pair {x, y} of A (M allowed) has xy NOT W'-packable at (6,3)
 *         (Peeling Lemma / Lemma PM with g(5) = 6);
 *     L2  every triple of A (M allowed) NOT W'-packable at (5,4) (Lemma PM with g(4) = 5);
 *     L3  A not inside {p, p^2, pq} (Theorem S class maximum 9 for n = 7)
 *         [L23 note: L3 rests on Theorem C, Entry 66, which is unrefereed];
 *   option --tv : TV(A) >= 10, TV(A\x) >= 8, TV(A\{x,y}) >= 6 (non-max x,y)   (Theorem TV + W', GS)
 *   option --cb : N(A) >= 3, N(A\x) >= 2, N(A\{x,y}) >= 1 (non-max)          (Theorem CB, via Lemma HN)
 *   option --oe : drop sets with |A1| = 1 (Theorem OE)
 *   option --en : Proposition EN leaf filter (given CB), implemented from the note's text
 *   option --a1one : keep ONLY sets with |A1| = 1 (A1 = elements not of the form p^2 or pq)
 *   option --list  : print every surviving set
 * The W' decider is exact (no call limit).
 *
 * L23 additions:
 *   --zr      Corollary ZR7 as a leaf filter, applied right after L3 / OE and before TV, CB, EN.
 *             A set is dropped if some a in A has r(a) = 1, r(a) prime, or 9 r(a) <= M, where
 *             r(a) = prod_{p | a, p | prod(A \ a)} p^{v_p(a)}.  By Corollary ZR7 [proved, given g(6) = 8
 *             and Lemma ZR] such A have h <= 9 on every window.  "residue" is then the ZR7-uncovered part
 *             of the chain's residue (the order of leaf filters does not change the residue).
 *   --zrstat  the same criterion applied LAST, after every other filter: reports how many residue sets of
 *             the chain are ZR7-covered / uncovered, with the best class (r = 1 / r prime / composite r).
 *   --zrcheck (with --zr or --zrstat) recompute r(a) by a second route (gcd stripping); count mismatches.
 *   --first A B  restrict the first (smallest) chosen pool index to [A, B)   (chunks of one M)
 *   --second A B restrict the second chosen pool index to [A, B) (use with --first c c+1 to cut one big branch)
 *   --tcmax N    use the triple cache when pool <= N (refenum's value: 400); npool^3 bytes, lazily touched
 *   --knuth P S  no full search: stratified Knuth estimate (P random probes in each first-level branch,
 *                seed S) of loop iterations, triple tests, leaves and residue, with standard errors
 *   --kdump      with --knuth: print the estimate per first-level branch (for chunk boundaries)
 *   --zrprune    with --zr: also prune interior nodes whose every completion is ZR7-covered (see zr_prunable);
 *                the residue (uncovered count) is unchanged, the search counters are those of the pruned tree
 *   l3_cut / l3_cut_zr_uncovered (printed with --zr): leaves cut by L3, and how many of them ZR7 would not cover
 *   --rawbench N time N uncached triple decisions on random pool triples (cost model only)
 * Build: gcc -O2 -o zrenum src/zrenum_m2_claude.c -lm
 * Usage: ./zrenum MLO MHI [--tv] [--cb] [--oe] [--en] [--zr | --zrstat] [--zrcheck] [--list]
 *                 [--first A B] [--tcmax N] [--knuth P S [--kdump]]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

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

/* ---------------- L23: Corollary ZR7 ---------------- */
static int opt_zr;        /* 0 off, 1 = --zr (early), 2 = --zrstat (last) */
static int opt_zrcheck;
static const fac_t *leafF[7];                 /* factorisations of the 7 elements of the current leaf */
static unsigned long long zr_cut, zr_cov, zr_unc, zr_cls[3], zr_mism, zr_checked, l3_cut, l3_unc;

/* route F: shared part from the factorisation of a and divisibility of the other six elements.
 * Returns Omega(r(a)) and stores r(a) in *rr. */
static int zr_shared(int i, const int *A, long long *rr) {
    const fac_t *f = leafF[i];
    long long r = 1; int om = 0;
    for (int j = 0; j < f->np; j++) {
        int p = f->p[j], sh = 0;
        for (int k = 0; k < 7 && !sh; k++) if (k != i && A[k] % p == 0) sh = 1;
        if (sh) { om += f->e[j]; for (int t = 0; t < f->e[j]; t++) r *= p; }
    }
    *rr = r; return om;
}
static long long gcdll(long long a, long long b) { while (b) { long long t = a % b; a = b; b = t; } return a; }
/* route G: strip from a, for each other element b, gcd(u, b) until coprime; u is then the unshared
 * part and r = a / u.  Omega by trial division. */
static int zr_shared_G(int i, const int *A, long long *rr) {
    long long u = A[i];
    for (int k = 0; k < 7; k++) if (k != i) { long long g; while ((g = gcdll(u, A[k])) > 1) u /= g; }
    long long r = A[i] / u, t = r; int om = 0;
    for (long long d = 2; d * d <= t; d++) while (t % d == 0) { t /= d; om++; }
    if (t > 1) om++;
    *rr = r; return om;
}
/* ZR7 hypothesis for element i: r = 1 (Omega 0), r prime (Omega 1), or 9 r <= M.  Class 0/1/2, or -1. */
static int zr_class_of(int om, long long r) {
    if (om == 0) return 0;
    if (om == 1) return 1;
    if (9 * r <= MM) return 2;
    return -1;
}
static int zr_covered(const int *A, int *best) {
    int b = 3;
    for (int i = 0; i < 7; i++) {
        long long r; int om = zr_shared(i, A, &r);
        int c = zr_class_of(om, r);
        if (opt_zrcheck) {
            long long r2; int om2 = zr_shared_G(i, A, &r2);
            zr_checked++;
            if (r2 != r || om2 != om || zr_class_of(om2, r2) != c) zr_mism++;
        }
        if (c >= 0 && c < b) { b = c; if (b == 0 && !opt_zrcheck && !best) break; }
    }
    if (best) *best = b;
    return b < 3;
}
/* ---------------- end L23 ZR ---------------- */

static int leaf_ok(int *A) { /* A[0..6], A[6] = M */
    int n = 7;
    int na1 = 0; for (int i = 0; i < n; i++) if (!in_S(A[i])) na1++;
    if (na1 == 0) {                         /* L3: Theorem S class maximum */
        /* L23: count L3 cuts, and those that ZR7 would NOT cover (if 0, L3 is not needed at this M) */
        l3_cut++; if (opt_zr && !zr_covered(A, NULL)) l3_unc++;
        return 0;
    }
    if (opt_a1one && na1 != 1) return 0;
    if (opt_oe && na1 == 1) return 0;
    if (opt_zr == 1 && zr_covered(A, NULL)) { zr_cut++; return 0; }   /* L23 */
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
    if (opt_zr == 2) {                       /* L23 */
        int b; if (zr_covered(A, &b)) { zr_cov++; zr_cls[b]++; return 0; }
        zr_unc++;
    }
    return 1;
}

static int chosen[7];
static fac_t Mf;
static unsigned char *tcache; /* 0 unknown, 1 ok (not packable), 2 packable; only for triples of pool indices */
static unsigned long long c_it, c_tc, c_tr, c_lf;   /* L23 counters: loop iterations, triple tests, raw triple decisions, leaves */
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
    c_tr++;
    for (int t = 0; t < 3; t++) { if (ids[t] < 0) fmul(&G, &Mf); else fmul(&G, &pf[ids[t]]); }
    return !packable(&G, 5, 4);
}
static int first_lo = 0, first_hi = 1 << 30;   /* L23 --first */
static int second_lo = 0, second_hi = 1 << 30; /* L23 --second */
static void do_leaf(void) {
    int A[7]; for (int i = 0; i < 6; i++) { A[i] = pool[chosen[i]]; leafF[i] = &pf[chosen[i]]; } A[6] = (int)MM; leafF[6] = &Mf;
    c_lf++;
    if (leaf_ok(A)) {
        residue++;
        if (opt_list) { printf("SET"); for (int i = 0; i < 7; i++) printf(" %d", A[i]); printf("\n"); }
    }
}
/* ---------------- L23: --zrprune (interior ZR7 pruning) ----------------
 * At a node with chosen[0..k-1] (k < 6), last index c, every completion adds only pool elements of index > c.
 * For an element e of the partial set (or M), every prime that can be shared in a completion divides another
 * element of the partial set or some pool element of index > c (lastidx[p] > c).  So r_final(e) divides
 * R(e) = prod of p^{v_p(e)} over those primes.  If Omega(R(e)) <= 1 or 9 R(e) <= M, every divisor of R(e)
 * satisfies the same, so every completion is ZR7-covered and the subtree holds no uncovered leaf. */
static int opt_zrprune;
static int lastidx[MAXN + 1];
static unsigned long long c_pr;
static int zr_prunable(int k, int clast) {
    const fac_t *F[7]; int A[7], n = 0;
    for (int i = 0; i < k; i++) { F[n] = &pf[chosen[i]]; A[n++] = pool[chosen[i]]; }
    F[n] = &Mf; A[n++] = (int)MM;
    for (int i = 0; i < n; i++) {
        long long R = 1; int om = 0;
        for (int j = 0; j < F[i]->np; j++) {
            int p = F[i]->p[j], sh = (lastidx[p] > clast);
            for (int t = 0; t < n && !sh; t++) if (t != i && A[t] % p == 0) sh = 1;
            if (sh) { om += F[i]->e[j]; for (int u = 0; u < F[i]->e[j]; u++) R *= p; }
        }
        if (om <= 1 || 9 * R <= MM) return 1;
    }
    return 0;
}
static void rec(int depth, int start) {
    if (depth == 6) { do_leaf(); return; }
    int hi = npool; if (depth == 0) { if (start < first_lo) start = first_lo; if (hi > first_hi) hi = first_hi; }  /* L23 */
    if (depth == 1) { if (start < second_lo) start = second_lo; if (hi > second_hi) hi = second_hi; }             /* L23 */
    for (int c = start; c < hi; c++) {
        c_it++;
        int ok = 1;
        for (int t = 0; t < depth && ok; t++) if (!adj[chosen[t] * npool + c]) ok = 0;
        if (!ok) continue;
        if (npool - c < 6 - depth) return;
        for (int t = 0; t < depth && ok; t++) for (int u = t + 1; u < depth && ok; u++) { c_tc++; if (!triple_ok(chosen[t], chosen[u], c)) ok = 0; }
        if (!ok) continue;
        chosen[depth] = c;
        if (opt_zrprune && depth + 1 < 6 && zr_prunable(depth + 1, c)) { c_pr++; continue; }   /* L23 */
        rec(depth + 1, c + 1);
    }
}

/* ---------------- L23: stratified Knuth estimator ----------------
 * Mirrors rec() exactly.  For each first-level child c0 (the root loop is counted exactly), P random
 * root-to-leaf probes in the subtree of c0; each probe gives an unbiased estimate of that subtree's
 * iterations, triple tests, leaves and residue (Knuth 1975).  Totals and standard errors are summed
 * over the strata. */
static unsigned long long rng_s;
static unsigned long long rng(void) { rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s; }
static int kch[4000];
/* children of the node (depth, start) with chosen[0..depth-1]; adds the node's own work to *it, *tc */
static int children(int depth, int start, double *it, double *tc) {
    int n = 0;
    for (int c = start; c < npool; c++) {
        (*it)++;
        int ok = 1;
        for (int t = 0; t < depth && ok; t++) if (!adj[chosen[t] * npool + c]) ok = 0;
        if (!ok) continue;
        if (npool - c < 6 - depth) break;
        for (int t = 0; t < depth && ok; t++) for (int u = t + 1; u < depth && ok; u++) { (*tc)++; if (!triple_ok(chosen[t], chosen[u], c)) ok = 0; }
        if (!ok) continue;
        if (opt_zrprune && depth + 1 < 6) { chosen[depth] = c; if (zr_prunable(depth + 1, c)) continue; }   /* L23 */
        kch[n++] = c;
    }
    return n;
}
static void knuth(int P, int kdump, double *E, double *V) {
    /* E[0..3] = estimates of it, tc, lf, res; V = variances.  Root level counted exactly. */
    for (int q = 0; q < 4; q++) E[q] = V[q] = 0;
    double rit = 0, rtc = 0;
    int nroot = children(0, 0, &rit, &rtc);
    int root[4000]; memcpy(root, kch, sizeof(int) * nroot);
    E[0] += rit; E[1] += rtc;
    for (int ir = 0; ir < nroot; ir++) {
        int c0 = root[ir];
        if (c0 < first_lo || c0 >= first_hi) continue;
        double s[4] = {0}, s2[4] = {0};
        for (int pr = 0; pr < P; pr++) {
            double w = 1, x[4] = {0};
            chosen[0] = c0; int depth = 1, start = c0 + 1;
            while (1) {
                if (depth == 6) {
                    int A[7]; for (int i = 0; i < 6; i++) { A[i] = pool[chosen[i]]; leafF[i] = &pf[chosen[i]]; } A[6] = (int)MM; leafF[6] = &Mf;
                    x[2] += w; if (leaf_ok(A)) x[3] += w;
                    break;
                }
                double it = 0, tc = 0;
                int n = children(depth, start, &it, &tc);
                x[0] += w * it; x[1] += w * tc;
                if (n == 0) break;
                int pick = kch[rng() % (unsigned long long)n];
                w *= n; chosen[depth] = pick; depth++; start = pick + 1;
            }
            for (int q = 0; q < 4; q++) { s[q] += x[q]; s2[q] += x[q] * x[q]; }
        }
        double m[4], v[4];
        for (int q = 0; q < 4; q++) {
            m[q] = s[q] / P;
            v[q] = (P > 1) ? (s2[q] / P - m[q] * m[q]) * P / (P - 1) / P : 0;   /* variance of the mean */
            if (v[q] < 0) v[q] = 0;
            E[q] += m[q]; V[q] += v[q];
        }
        if (kdump) printf("KB %lld c0 %d x %d it %.4g tc %.4g lf %.4g res %.4g\n", MM, c0, pool[c0], m[0], m[1], m[2], m[3]);
    }
}
/* ---------------- end L23 Knuth ---------------- */

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
    int mlo = atoi(argv[1]), mhi = atoi(argv[2]);
    int tcmax = 400, kP = 0, kdump = 0, rawbench = 0; unsigned long long kseed = 1;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--tv")) opt_tv = 1;
        else if (!strcmp(argv[i], "--cb")) opt_cb = 1;
        else if (!strcmp(argv[i], "--oe")) opt_oe = 1;
        else if (!strcmp(argv[i], "--en")) opt_en = 1;
        else if (!strcmp(argv[i], "--a1one")) opt_a1one = 1;
        else if (!strcmp(argv[i], "--list")) opt_list = 1;
        else if (!strcmp(argv[i], "--zr")) opt_zr = 1;
        else if (!strcmp(argv[i], "--zrstat")) opt_zr = 2;
        else if (!strcmp(argv[i], "--zrcheck")) opt_zrcheck = 1;
        else if (!strcmp(argv[i], "--zrprune")) opt_zrprune = 1;
        else if (!strcmp(argv[i], "--first") && i + 2 < argc) { first_lo = atoi(argv[i + 1]); first_hi = atoi(argv[i + 2]); i += 2; }
        else if (!strcmp(argv[i], "--second") && i + 2 < argc) { second_lo = atoi(argv[i + 1]); second_hi = atoi(argv[i + 2]); i += 2; }
        else if (!strcmp(argv[i], "--tcmax") && i + 1 < argc) { tcmax = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "--knuth") && i + 2 < argc) { kP = atoi(argv[i + 1]); kseed = strtoull(argv[i + 2], 0, 10); i += 2; }
        else if (!strcmp(argv[i], "--kdump")) kdump = 1;
        else if (!strcmp(argv[i], "--rawbench") && i + 1 < argc) rawbench = atoi(argv[++i]);
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 1; }
    }
    if (opt_zrprune && opt_zr != 1) { fprintf(stderr, "--zrprune needs --zr\n"); return 1; }
    rng_s = kseed * 0x9E3779B97F4A7C15ULL + 12345;
    for (int i = 0; i <= MAXN; i++) spf[i] = 0;
    for (int i = 2; i <= MAXN; i++) if (!spf[i]) for (int j = i; j <= MAXN; j += i) if (!spf[j]) spf[j] = i;
    long long total = 0;
    for (int M = mlo; M <= mhi; M++) {
        MM = M;
        if (isprime_(M)) { printf("M %d prime residue 0\n", M); continue; }
        double t0 = now();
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
        for (int q = 0; q <= M; q++) lastidx[q] = -1;   /* L23: largest pool index divisible by q */
        for (int i = 0; i < npool; i++) for (int j = 0; j < pf[i].np; j++) lastidx[pf[i].p[j]] = i;
        int rootpruned = (opt_zrprune && zr_prunable(0, -1));
        long long rootR = 1; int rootOm = 0;   /* L23: R(M) = prod of p^{v_p(M)} over p | M dividing some pool element */
        for (int j = 0; j < Mf.np; j++) if (lastidx[Mf.p[j]] >= 0) { rootOm += Mf.e[j]; for (int u = 0; u < Mf.e[j]; u++) rootR *= Mf.p[j]; }
        residue = 0; c_pr = 0;
        c_it = c_tc = c_tr = c_lf = 0; zr_cut = zr_cov = zr_unc = zr_mism = zr_checked = l3_cut = l3_unc = 0; zr_cls[0] = zr_cls[1] = zr_cls[2] = 0;
        tcache = (npool <= tcmax) ? calloc((size_t)npool * npool * npool + 1, 1) : NULL;
        double t1 = now();
        if (rawbench > 0 && npool >= 3) {   /* L23: cost of one raw triple decision (uncached) at this M */
            int ok = 0;
            for (int q = 0; q < rawbench; q++) {
                int i = rng() % npool, j = rng() % npool, k = rng() % npool;
                ok += triple_ok_raw(i, j, k);
            }
            double t2 = now();
            printf("RB %d pool %d calls %d ok %d us_per_call %.3f\n", M, npool, rawbench, ok, 1e6 * (t2 - t1) / rawbench);
            free(adj); free(tcache); tcache = NULL; fflush(stdout);
            continue;
        }
        if (kP > 0) {
            double E[4] = {0}, V[4] = {0};
            if (npool >= 6 && !rootpruned) knuth(kP, kdump, E, V);
            double t2 = now();
            printf("KN %d pool %d P %d it %.6g se %.3g tc %.6g se %.3g lf %.6g se %.3g res %.6g se %.3g build %.3f est %.3f\n",
                   M, npool, kP, E[0], sqrt(V[0]), E[1], sqrt(V[1]), E[2], sqrt(V[2]), E[3], sqrt(V[3]), t1 - t0, t2 - t1);
            free(adj); free(tcache); tcache = NULL; fflush(stdout);
            continue;
        }
        if (npool >= 6 && !rootpruned) rec(0, 0);
        double t2 = now();
        free(adj); free(tcache); tcache = NULL;
        printf("M %d pool %d residue %lld\n", M, npool, residue);
        printf("STAT M %d pool %d build %.3f search %.3f it %llu tc %llu traw %llu leaves %llu", M, npool, t1 - t0, t2 - t1, c_it, c_tc, c_tr, c_lf);
        if (opt_zr) printf(" l3_cut %llu l3_cut_zr_uncovered %llu", l3_cut, l3_unc);
        if (opt_zr == 1) printf(" zr_cut %llu uncovered %lld", zr_cut, residue);
        if (opt_zr == 2) printf(" chain_residue %llu zr_covered %llu uncovered %llu cls_r1 %llu cls_prime %llu cls_comp %llu", zr_cov + zr_unc, zr_cov, zr_unc, zr_cls[0], zr_cls[1], zr_cls[2]);
        if (opt_zrprune) printf(" pruned_nodes %llu rootpruned %d rootR %lld rootOmega %d", c_pr, rootpruned, rootR, rootOm);
        if (opt_zrcheck) printf(" zrcheck_elems %llu mismatches %llu", zr_checked, zr_mism);
        if (first_lo > 0 || first_hi < (1 << 30)) printf(" first %d %d", first_lo, first_hi);
        if (second_lo > 0 || second_hi < (1 << 30)) printf(" second %d %d", second_lo, second_hi);
        printf("\n");
        fflush(stdout);
        total += residue;
    }
    printf("DONE %d %d total %lld\n", mlo, mhi, total);
    return 0;
}
