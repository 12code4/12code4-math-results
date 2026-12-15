/* g7f_window2.c -- g7f_window.c with one change: the exact cover search forbids a failed class of
 * candidates in the later branches (exact; same decisions, same B&B tree and node counts;
 * notes/g7-cheapcores-2026-11-claude.md, Section 3).  Original header of g7f_window.c:
 * g7f_window.c -- exact window stage of the J41 finite-range computation (notes/g7-2026-11-claude.md §4).
 * Own code.  C port of src/g7f_window.py (WindowBB) plus the W'-tail bound (Lemma BB').
 *
 *   gcc -O2 -o g7f_window g7f_window.c
 *   ./g7f_window T [--noW] [--max] [--cap NODES] [--part K N] < sets.txt
 * --part K N: process only the input sets with index = K mod N (0-based, counting every parsed set
 *   line); used to split one M over independent jobs (notes §8).
 *
 * Input lines: "R M a1 ... an ..." or "S a1 ... an" (n <= 8); other lines are ignored.
 * For each set A (max M) it decides, by branch and bound over the per-prime residue patterns
 * (Lemma R antichains, computed by Lemma F of the note), whether
 *     h(A, I) <= T for every window I of length M.
 * Node bound (Lemma BB): with the assigned primes' demand covered by an exact minimum cover C
 * (capped valuations), for every completion
 *     h <= |C| + min( sum_{p unassigned} m_p ,  k_W'( prod_{p unassigned} p^{e_p} ; |C| ) )
 * (Theorem TV's level domination, resp. Lemma W' with R = C).  --noW drops the W' term, and then
 * the procedure decides max_t h_cap(t) <= T exactly (used for the acceptance tests).
 * Output per set: "OK nodes" (certified), "FAIL nodes p:r ..." (a full residue assignment whose
 * capped cover number exceeds T; the window start is the CRT lift), or "CAP nodes" (node cap hit).
 * --max: print the exact max_t h_cap (implies --noW), by increasing T.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

typedef unsigned __int128 u128;
#define MAXV 4096
#define MAXP 24
#define MAXM 1300

static int npf[MAXV], pf[MAXV][14];

static void sieve(void) {
    for (int n = 2; n < MAXV; n++) {
        int x = n, c = 0, tmp[14];
        for (int d = 2; d * d <= x; d++) while (x % d == 0) { tmp[c++] = d; x /= d; }
        if (x > 1) tmp[c++] = x;
        npf[n] = c;
        for (int i = 0; i < c; i++) pf[n][i] = tmp[c - 1 - i];
    }
}

/* ---------------- W' packability (same as g7f_enum.c, no memo) ---------------- */
static int b_nr, b_s, b_r[256], b_cap[256], b_prod[256];
static u128 b_suf[257];
static long bin_calls;
static int binrec(int i, int jmin) {
    if (i == b_nr) return 1;
    if (++bin_calls > 200000) return 0;     /* give up: "not packable" is the safe answer */
    u128 room = 1;
    for (int j = 0; j < b_s; j++) room *= (u128)(b_cap[j] / b_prod[j]);
    if (room < b_suf[i]) return 0;
    int p = b_r[i];
    int start = (i > 0 && b_r[i - 1] == p) ? jmin : 0;
    for (int j = start; j < b_s; j++) {
        int dup = 0;
        for (int jj = start; jj < j; jj++) if (b_prod[jj] == b_prod[j] && b_cap[jj] == b_cap[j]) { dup = 1; break; }
        if (dup) continue;
        if (b_prod[j] * p <= b_cap[j]) {
            b_prod[j] *= p;
            if (binrec(i + 1, j)) { b_prod[j] /= p; return 1; }
            b_prod[j] /= p;
        }
    }
    return 0;
}
static int packable(const int *ps, int n, int M, int u, int k) {
    if (k < 0) return 0;
    for (int m = 0; m <= k && m <= n; m++) {
        int nr = n - m, s = k - m;
        if (nr == 0) return 1;
        if (s == 0) continue;
        if (s > nr) s = nr;
        if (ps[m] > M / (u + 1)) continue;
        u128 vol = 1, x = 1;
        for (int i = 1; i <= s; i++) vol *= (u128)(M / (u + i));
        for (int i = m; i < n; i++) x *= (u128)ps[i];
        if (x > vol) continue;
        b_nr = nr; b_s = s;
        for (int i = 0; i < nr; i++) b_r[i] = ps[m + i];
        for (int j = 0; j < s; j++) { b_cap[j] = M / (u + 1 + j); b_prod[j] = 1; }
        b_suf[nr] = 1;
        for (int i = nr - 1; i >= 0; i--) b_suf[i] = b_suf[i + 1] * (u128)b_r[i];
        bin_calls = 0;
        if (binrec(0, 0)) return 1;
    }
    return 0;
}

/* ---------------- per-set data ---------------- */
static int M, np, P[MAXP], E[MAXP], C[MAXP], Q[MAXP], MP[MAXP];
static int npat[MAXP];
static int *patr[MAXP];            /* residues of minimal patterns */
static unsigned char *pat[MAXP];   /* npat x M valuations */
static int order[MAXP];
static int T_target, useW = 1;
/* --refl (g7f_window2.c only; notes/g7-cheapcores-2026-11-claude.md, Lemma RF): refl0[k] = index of
   the reversed pattern x -> pattern_k(M-1-x) of the first prime in the order (-1 if not listed). */
static int useRefl = 0, refl0[MAXM * 64];
static long nodes, node_cap = 2000000000L;

static int m_p(int Mx, int p, int e) {
    int jmax = 0; long pw = 1;
    while (pw * p <= Mx) { pw *= p; jmax++; }
    int m = 0, s = 0;
    for (int j = jmax; j >= 1; j--) {
        long pj = 1; for (int t = 0; t < j; t++) pj *= p;
        int cnt = (int)(Mx / pj - Mx / (pj * p));
        for (int t = 0; t < cnt; t++) { s += j; m++; if (s >= e) return m; }
    }
    return 1000;
}

static int vcap(long x, int p, int c, long q) {   /* x in [0, q) */
    if (x == 0) return c;
    int v = 0;
    while (x % p == 0 && v < c) { x /= p; v++; }
    return v;
}

/* Lemma F: minimal patterns.  For residue r mod q = p^c let a_j = (-r) mod p^j and
   J(r) = max{j <= c : a_j < M}.  P_r is pointwise-minimal iff a_j + (p-1) p^j < M for every
   1 <= j < J(r); distinct minimal patterns are indexed by (J, r mod p^J). */
static void build_patterns(int i) {
    int p = P[i], c = C[i]; long q = Q[i];
    long pw[16]; pw[0] = 1; for (int j = 1; j <= c; j++) pw[j] = pw[j - 1] * p;
    int cap = 64, n = 0;
    int *rs = (int *)malloc(sizeof(int) * cap);
    /* dedupe key: (J, r mod p^J) */
    char *seen = (char *)calloc((size_t)(c + 1) * q, 1);
    for (long r = 0; r < q; r++) {
        int J = 0;
        for (int j = 1; j <= c; j++) { long a = ((-r) % pw[j] + pw[j]) % pw[j]; if (a < M) J = j; else break; }
        int minimal = 1;
        for (int j = 1; j < J; j++) { long a = ((-r) % pw[j] + pw[j]) % pw[j]; if (a + (long)(p - 1) * pw[j] >= M) { minimal = 0; break; } }
        if (!minimal) continue;
        long key = (long)J * q + (r % pw[J]);
        if (seen[key]) continue;
        seen[key] = 1;
        if (n == cap) { cap *= 2; rs = (int *)realloc(rs, sizeof(int) * cap); }
        rs[n++] = (int)r;
    }
    free(seen);
    npat[i] = n; patr[i] = rs;
    pat[i] = (unsigned char *)malloc((size_t)n * M);
    for (int k = 0; k < n; k++) for (int x = 0; x < M; x++) pat[i][(long)k * M + x] = (unsigned char)vcap((rs[k] + x) % q, p, c, q);
}

/* ---------------- exact cover with budget ---------------- */
static int na;                       /* number of assigned primes (order[0..na-1]) */
static int asg[MAXP];                /* pattern index for order[k] */
static int npos;
static unsigned char vec[MAXM][MAXP];
#define WMAX ((MAXM + 63) / 64)
static int nw;
static uint64_t lv[MAXP][16][WMAX];  /* lv[k][v]: positions with vec[.][k] >= v */
static int cmaxk[MAXP];

/* exact: is there a set of <= budget unused positions covering rem?  Bitset DFS, branching on the
   coordinate with fewest candidates; candidates with identical capped contribution vectors are
   tried once (they are interchangeable for the rest of the search). */
/* g7f_window2.c: the positions of the last cover found (for the leaf shortcut in bb) */
static int cstack[256], csp, csel[256], ncsel, xpos[MAXM];
/* enumeration mode: record up to enum_max covers found by the search (each a genuine cover) */
#define NCOV 8
static int enum_max = 0, enum_n, ecov[NCOV][256], necov[NCOV];
static int cover_rec(const int *rem, int budget, uint64_t *used) {
    int besti = -1, bestcnt = 1 << 30, lb = 0, any = 0;
    for (int i = 0; i < na; i++) {
        if (rem[i] <= 0) continue;
        any = 1;
        int cnt = 0, mx = 0;
        for (int w = 0; w < nw; w++) cnt += __builtin_popcountll(lv[i][1][w] & ~used[w]);
        if (cnt == 0) return 0;
        for (int v = cmaxk[i]; v >= 1; v--) {
            int nz = 0;
            for (int w = 0; w < nw; w++) if (lv[i][v][w] & ~used[w]) { nz = 1; break; }
            if (nz) { mx = v; break; }
        }
        int need = (rem[i] + mx - 1) / mx;
        if (need > lb) lb = need;
        if (cnt < bestcnt) { bestcnt = cnt; besti = i; }
    }
    if (!any) {
        if (enum_max) {
            for (int a = 0; a < csp; a++) ecov[enum_n][a] = cstack[a];
            necov[enum_n++] = csp;
            return enum_n >= enum_max;   /* 0 = keep searching for further covers */
        }
        for (int a = 0; a < csp; a++) csel[a] = cstack[a]; ncsel = csp; return 1;
    }
    if (lb > budget) return 0;
    /* candidates = unused positions with v_besti >= 1, grouped into classes of equal capped
       contribution vector min(vec, rem) (interchangeable for the rest of the search).  Classes are
       tried in the same order as in g7f_window.c (score descending, stable).  NEW (g7f_window2.c):
       after class K_j fails, all its members are forbidden in the branches of the later classes.
       Exact: if S is any cover within budget and K_j is the first class (in this order) that S
       meets, swapping its member of K_j for the representative of K_j gives a cover of the same
       size that avoids K_1..K_{j-1}, i.e. one that branch j can find. */
    int cpos[MAXM], ccls[MAXM], ncand = 0;
    int crep[MAXM], cscore[MAXM], ord[MAXM], nc = 0;
    uint64_t ck0[MAXM], ck1[MAXM];
    for (int w = 0; w < nw; w++) {
        uint64_t m = lv[besti][1][w] & ~used[w];
        while (m) {
            int b = __builtin_ctzll(m); m &= m - 1;
            int k = w * 64 + b;
            int sc = 0; uint64_t k0 = 0, k1 = 0;
            for (int i = 0; i < na; i++) {
                int c = rem[i] > 0 ? (vec[k][i] < rem[i] ? vec[k][i] : rem[i]) : 0;
                sc += c;
                if (i < 16) k0 |= (uint64_t)c << (4 * i); else k1 |= (uint64_t)c << (4 * (i - 16));
            }
            int id = -1;
            for (int j = 0; j < nc; j++) if (ck0[j] == k0 && ck1[j] == k1) { id = j; break; }
            if (id < 0) {
                id = nc++;
                ck0[id] = k0; ck1[id] = k1; crep[id] = k; cscore[id] = sc;
                int j = id;
                while (j > 0 && cscore[ord[j - 1]] < sc) { ord[j] = ord[j - 1]; j--; }
                ord[j] = id;
            }
            cpos[ncand] = k; ccls[ncand] = id; ncand++;
        }
    }
    int nrem[MAXP], ok = 0, nforb = 0;
    for (int ci = 0; ci < nc && !ok; ci++) {
        int id = ord[ci], k = crep[id];
        for (int i = 0; i < na; i++) nrem[i] = rem[i] - vec[k][i];
        used[k >> 6] |= 1ULL << (k & 63);
        cstack[csp++] = k;
        ok = cover_rec(nrem, budget - 1, used);
        csp--;
        used[k >> 6] &= ~(1ULL << (k & 63));
        if (!ok) {   /* forbid the whole class for the later branches */
            for (int a = 0; a < ncand; a++) if (ccls[a] == id) used[cpos[a] >> 6] |= 1ULL << (cpos[a] & 63);
            nforb++;
        }
    }
    if (nforb)       /* restore: every candidate was unused on entry */
        for (int a = 0; a < ncand; a++) used[cpos[a] >> 6] &= ~(1ULL << (cpos[a] & 63));
    return ok;
}

static void build_vec(void) {
    npos = 0;
    for (int x = 0; x < M; x++) {
        int any = 0;
        for (int k = 0; k < na; k++) { int i = order[k]; unsigned char v = pat[i][(long)asg[k] * M + x]; vec[npos][k] = v; if (v) any = 1; }
        if (any) { xpos[npos] = x; npos++; }
    }
    nw = (npos + 63) / 64;
    for (int k = 0; k < na; k++) {
        cmaxk[k] = C[order[k]];
        for (int v = 1; v <= cmaxk[k]; v++) for (int w = 0; w < nw; w++) lv[k][v][w] = 0;
        for (int x = 0; x < npos; x++) for (int v = 1; v <= vec[x][k]; v++) lv[k][v][x >> 6] |= 1ULL << (x & 63);
    }
}
static int cover_le_built(int budget) {
    int rem[MAXP];
    uint64_t used[WMAX];
    for (int w = 0; w < WMAX; w++) used[w] = 0;
    for (int k = 0; k < na; k++) rem[k] = E[order[k]];
    if (budget < 0) return 0;
    csp = 0;
    return cover_rec(rem, budget, used);
}

/* tail bound for unassigned primes order[na..np-1], given |C| = c */
static int rest_tv[MAXP + 1];
static int tail_bound(int c) {
    int best = rest_tv[na];
    if (useW && na < np) {
        int ps[256], n = 0;
        for (int k = na; k < np; k++) { int i = order[k]; for (int t = 0; t < E[i]; t++) ps[n++] = P[i]; }
        for (int a = 1; a < n; a++) { int v = ps[a], b = a - 1; while (b >= 0 && ps[b] < v) { ps[b + 1] = ps[b]; b--; } ps[b + 1] = v; }
        int kmax = best - 1;
        if (kmax >= 0 && packable(ps, n, M, c, kmax)) {
            int k = 0; while (!packable(ps, n, M, c, k)) k++;
            if (k < best) best = k;
        }
    }
    return best;
}

/* memo of tail_bound(c) per number of assigned primes (a function of na and c only) */
static int tmemo[MAXP + 1][64];
static int tail_memo(int c) {
    if (c >= 64) return tail_bound(c);
    if (tmemo[na][c] < 0) tmemo[na][c] = tail_bound(c);
    return tmemo[na][c];
}
static int fail_found;
static int fail_asg[MAXP];

static void bb(int clo) {
    int Rx[NCOV][256], nR[NCOV], ncov = 0;   /* covers of the assigned demand with <= c* elements (window positions) */
    nodes++;
    if (nodes > node_cap) return;
    int cstar;
    {
        /* c* = exact min cover of the assigned demand (capped); the tail bound is nondecreasing
           in |C|, so the subtree is certified iff c* + tail(c*) <= T (for this bound).
           c* is nondecreasing down the tree, so the search starts at the parent's value clo. */
        build_vec();
        cstar = clo;
        while (cstar <= T_target && !cover_le_built(cstar)) cstar++;
        if (cstar <= T_target) { nR[0] = ncsel; for (int a = 0; a < ncsel; a++) Rx[0][a] = xpos[csel[a]]; ncov = 1; }
        if (cstar <= T_target && cstar + tail_memo(cstar) <= T_target) return;
        if (na == np && cstar <= T_target) {   /* cannot happen: tail = 0 at a leaf */
            fprintf(stderr, "internal error\n"); exit(2);
        }
    }
    if (cstar > T_target && na < np) {
        /* the assigned demand alone needs > T elements: every completion has h_cap > T */
        fail_found = 1;
        for (int k = 0; k < np; k++) fail_asg[k] = (k < na) ? asg[k] : 0;
        return;
    }
    if (na == np) {   /* leaf: h_cap > T */
        fail_found = 1;
        for (int k = 0; k < np; k++) fail_asg[k] = asg[k];
        return;
    }
    int i = order[na];
    if (ncov) {   /* more covers of the assigned demand with c* elements, for the child shortcut */
        int rem[MAXP]; uint64_t used[WMAX];
        for (int w = 0; w < WMAX; w++) used[w] = 0;
        for (int k = 0; k < na; k++) rem[k] = E[order[k]];
        enum_max = NCOV; enum_n = 0; csp = 0;
        cover_rec(rem, cstar, used);
        enum_max = 0;
        for (int c = 0; c < enum_n && ncov < NCOV; c++) {
            nR[ncov] = necov[c];
            for (int a = 0; a < necov[c]; a++) Rx[ncov][a] = xpos[ecov[c][a]];
            ncov++;
        }
    }
    for (int k = 0; k < npat[i] && !fail_found && nodes <= node_cap; k++) {
        /* Lemma RF: the window reflection maps the subtree of first-prime pattern k onto that of
           refl0[k] with the same h_cap at every leaf; a smaller index was decided already. */
        if (useRefl && na == 0 && refl0[k] >= 0 && refl0[k] < k) continue;
        /* child shortcut (g7f_window2.c, exact): the cover Rx of the assigned demand plus the
           fewest further positions with the largest capped values of pattern k is a cover of the
           child's assigned demand, of size ub >= the child's exact c*.  The tail bound is
           nondecreasing in |C|, so ub + tail(ub) <= T implies c* + tail(c*) <= T: bb() of the
           child would certify it at once.  Count the node as the child would. */
        if (ncov) {
            const unsigned char *pk = pat[i] + (long)k * M;
            int ub = 1 << 20;
            for (int c = 0; c < ncov; c++) {
                int s = 0, cv[16] = {0};
                unsigned char inR[MAXM]; memset(inR, 0, M);
                for (int a = 0; a < nR[c]; a++) { inR[Rx[c][a]] = 1; s += pk[Rx[c][a]]; }
                int extra = 0;
                if (s < E[i]) {
                    for (int x = 0; x < M; x++) if (!inR[x] && pk[x]) cv[pk[x]]++;
                    for (int v = C[i]; v >= 1 && s < E[i]; v--) while (cv[v] > 0 && s < E[i]) { cv[v]--; s += v; extra++; }
                }
                if (s >= E[i] && nR[c] + extra < ub) ub = nR[c] + extra;
            }
            if (ub <= T_target) {
                int tl;
                na++; tl = tail_memo(ub); na--;
                if (ub + tl <= T_target) { nodes++; continue; }
            }
        }
        asg[na] = k; na++;
        bb(cstar);
        na--;
    }
}

static void setup_core(void);
static void setup(const int *A, int n) {
    M = A[n - 1];
    np = 0;
    for (int a = 0; a < n; a++) for (int j = 0; j < npf[A[a]]; j++) {
        int p = pf[A[a]][j], f = -1;
        for (int t = 0; t < np; t++) if (P[t] == p) { f = t; break; }
        if (f < 0) { P[np] = p; E[np] = 1; np++; } else E[f]++;
    }
    setup_core();
}
/* demand mode (notes/g7-range440-2026-11-claude.md, Lemma LCM): window length Mx, demand prod p_i^{e_i}.
   The caller guarantees inequality (K) (e_p <= sum_{t in I} v_p(t) on every window), e.g. because the
   demand divides lcm of products of admissible 7-sets with max Mx. */
static void setup_dem(int Mx, const int *ps, const int *es, int n) {
    M = Mx; np = 0;
    for (int i = 0; i < n; i++) if (es[i] > 0) { P[np] = ps[i]; E[np] = es[i]; np++; }
    setup_core();
}
static void setup_core(void) {
    for (int i = 0; i < np; i++) {
        int fl = 0; long pw = 1; while (pw * P[i] <= M) { pw *= P[i]; fl++; }
        C[i] = E[i] < fl + 1 ? E[i] : fl + 1;
        long q = 1; for (int j = 0; j < C[i]; j++) q *= P[i];
        Q[i] = (int)q;
        MP[i] = m_p(M, P[i], E[i]);
        build_patterns(i);
        order[i] = i;
    }
    /* order: m_p desc, then p desc */
    for (int a = 1; a < np; a++) { int v = order[a], b = a - 1;
        while (b >= 0 && (MP[order[b]] < MP[v] || (MP[order[b]] == MP[v] && P[order[b]] < P[v]))) { order[b + 1] = order[b]; b--; }
        order[b + 1] = v; }
    rest_tv[np] = 0;
    for (int k = np - 1; k >= 0; k--) rest_tv[k] = rest_tv[k + 1] + MP[order[k]];
    if (useRefl && np > 0) {
        int i0 = order[0];
        if (npat[i0] > MAXM * 64) { fprintf(stderr, "refl table too small\n"); exit(2); }
        for (int k = 0; k < npat[i0]; k++) {
            refl0[k] = -1;
            const unsigned char *a = pat[i0] + (long)k * M;
            for (int k2 = 0; k2 < npat[i0] && refl0[k] < 0; k2++) {
                const unsigned char *b = pat[i0] + (long)k2 * M;
                int same = 1;
                for (int x = 0; x < M; x++) if (a[M - 1 - x] != b[x]) { same = 0; break; }
                if (same) refl0[k] = k2;
            }
        }
    }
}

static void teardown(void) { for (int i = 0; i < np; i++) { free(patr[i]); free(pat[i]); } }

/* returns 1 certified, 0 fail, -1 cap */
static int run_check(int T) {
    T_target = T; nodes = 0; na = 0; fail_found = 0;
    for (int a = 0; a <= MAXP; a++) for (int c = 0; c < 64; c++) tmemo[a][c] = -1;
    bb(0);
    if (fail_found) return 0;
    if (nodes > node_cap) return -1;
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s T [--noW] [--max] [--cap N] [--part K N] < sets\n", argv[0]); return 1; }
    int T = atoi(argv[1]), domax = 0;
    long part_k = 0, part_n = 1, setidx = -1;
    for (int a = 2; a < argc; a++) {
        if (!strcmp(argv[a], "--noW")) useW = 0;
        else if (!strcmp(argv[a], "--refl")) useRefl = 1;
        else if (!strcmp(argv[a], "--max")) { domax = 1; useW = 0; }
        else if (!strcmp(argv[a], "--cap") && a + 1 < argc) node_cap = atol(argv[++a]);
        else if (!strcmp(argv[a], "--part") && a + 2 < argc) { part_k = atol(argv[a + 1]); part_n = atol(argv[a + 2]); a += 2; }
    }
    if (part_n < 1 || part_k < 0 || part_k >= part_n) { fprintf(stderr, "bad --part\n"); return 1; }
    sieve();
    char line[4096];
    long nsets = 0, nok = 0, nfail = 0, ncap = 0; double tot = 0;
    while (fgets(line, sizeof line, stdin)) {
        int A[16], n = 0; char *s = line;
        long long tw = -1;
        if (line[0] == 'R') { s += 2; int Mx; sscanf(s, "%d", &Mx); while (*s && *s != ' ') s++; }
        else if (line[0] == 'S') s += 1;
        else if (line[0] == 'W') { s += 2; tw = atoll(s); while (*s && *s != ' ') s++; }   /* "W t a1 .. an": h_cap at start t */
        else if (line[0] == 'D') {   /* "D M p1 e1 p2 e2 ... [# tag]": demand vector, window length M */
            int Mx, ps[MAXP], es[MAXP], nd = 0, off;
            s += 2;
            if (sscanf(s, "%d%n", &Mx, &off) != 1) continue;
            s += off;
            while (nd < MAXP && sscanf(s, "%d %d%n", &ps[nd], &es[nd], &off) == 2) { s += off; nd++; }
            setidx++;
            if (setidx % part_n != part_k) continue;
            clock_t t0 = clock();
            setup_dem(Mx, ps, es, nd);
            nsets++;
            printf("D %d", Mx);
            for (int i = 0; i < np; i++) printf(" %d %d", P[i], E[i]);
            if (domax) { int t = 1; while (run_check(t) != 1) t++; printf(" max_hcap %d", t); }
            else {
                int r = run_check(T);
                if (r == 1) { nok++; printf(" OK %ld", nodes); }
                else if (r == -1) { ncap++; printf(" CAP %ld", nodes); }
                else { nfail++; printf(" FAIL %ld", nodes);
                    for (int k = 0; k < np; k++) printf(" %d:%d:%d", P[order[k]], Q[order[k]], patr[order[k]][fail_asg[k]]); }
            }
            double dt = (double)(clock() - t0) / CLOCKS_PER_SEC; tot += dt;
            printf(" t=%.4f\n", dt); fflush(stdout);
            teardown();
            continue;
        }
        else continue;
        while (*s) { while (*s == ' ') s++; if (*s < '0' || *s > '9') break; if (n == 8) { n = 99; break; } A[n++] = atoi(s); while (*s >= '0' && *s <= '9') s++; }
        if (n == 99) { fprintf(stderr, "set line with more than 8 elements: use demand (D) lines\n"); printf("ERROR >8 elements\n"); fflush(stdout); continue; }   /* 2026-12-13 referee2 P4: was a silent cut to 8 */
        if (n < 2) continue;
        setidx++;
        if (setidx % part_n != part_k) continue;
        int big = 0; for (int a = 0; a < n; a++) if (A[a] >= MAXV) big = 1;
        if (big) { fprintf(stderr, "element >= %d skipped\n", MAXV); printf("SKIP\n"); fflush(stdout); continue; }
        /* sort */
        for (int a = 1; a < n; a++) { int v = A[a], b = a - 1; while (b >= 0 && A[b] > v) { A[b + 1] = A[b]; b--; } A[b + 1] = v; }
        clock_t t0 = clock();
        setup(A, n);
        nsets++;
        printf("S");
        for (int a = 0; a < n; a++) printf(" %d", A[a]);
        if (tw >= 0) {
            /* exact h_cap at window start tw: all primes "assigned" with their actual residues */
            na = np; npos = 0;
            for (int x = 0; x < M; x++) {
                int any = 0;
                for (int k = 0; k < np; k++) { int i = order[k]; long q = Q[i]; unsigned char v = (unsigned char)vcap((long)((tw + x) % q), P[i], C[i], q); vec[npos][k] = v; if (v) any = 1; }
                if (any) npos++;
            }
            nw = (npos + 63) / 64;
            for (int k = 0; k < na; k++) {
                cmaxk[k] = C[order[k]];
                for (int v = 1; v <= cmaxk[k]; v++) for (int w = 0; w < nw; w++) lv[k][v][w] = 0;
                for (int x = 0; x < npos; x++) for (int v = 1; v <= vec[x][k]; v++) lv[k][v][x >> 6] |= 1ULL << (x & 63);
            }
            int b = 0; while (!cover_le_built(b)) b++;
            printf(" hcap_at %lld = %d", tw, b);
        } else if (domax) {
            int t = 1;
            while (run_check(t) != 1) t++;
            printf(" max_hcap %d", t);
        } else {
            int r = run_check(T);
            if (r == 1) { nok++; printf(" OK %ld", nodes); }
            else if (r == -1) { ncap++; printf(" CAP %ld", nodes); }
            else {
                nfail++;
                printf(" FAIL %ld", nodes);
                for (int k = 0; k < np; k++) printf(" %d:%d:%d", P[order[k]], Q[order[k]], patr[order[k]][fail_asg[k]]);
            }
        }
        double dt = (double)(clock() - t0) / CLOCKS_PER_SEC; tot += dt;
        printf(" t=%.4f\n", dt);
        fflush(stdout);
        teardown();
    }
    fprintf(stderr, "# sets %ld ok %ld fail %ld cap %ld time %.2f\n", nsets, nok, nfail, ncap, tot);
    return 0;
}
