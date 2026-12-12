/* g7f_enum.c -- window-free stage of the J41 finite-range computation for g(7) (Erdos #708).
 * notes/g7-2026-11-claude.md, §3.  Own code; mirrors src/g7f_core.py (UBCalc, packable) and
 * src/g7f_enum_ref.py's search, which it must reproduce exactly with --no5 (acceptance test).
 *
 *   gcc -O2 -o g7f_enum g7f_enum.c
 *   ./g7f_enum MLO MHI [STEP OFFSET] [--g3] [--no5] [--keepS] [--progress] > out.txt
 *
 * For each composite M in [MLO, MHI] (M = OFFSET mod STEP if given) it enumerates every 7-set
 * A = G u O u {M} with
 *   (L1)  every non-max element composite in (M/9, M)                     [Lemma A(a),(b)]
 *   (L2)  at most one non-max element in (M/9, M/7]                         [Lemma A(e)]
 *   (L3)  no S subset of A (M allowed) with prod S W'-packable at (g(7-|S|), 9-g(7-|S|)),
 *         checked for |S| = 2 (6,3), 3 (5,4), 5 (2,7)                       [Peeling Lemma, Lemma PM]
 *   (L4)  UB(X) >= 10 - 2|A \ X| for every X = A \ R, R subset of O         [Lemma N of the note]
 *         (G = elements of A \ {M} in GS(M;8), O = the others), in particular UB(A) >= 10
 *   (L5)  A not inside S = {primes, p^2, pq}                                 [Theorem C]
 * and prints every such A (the residue: the only 7-sets with max M that can have h = 10).
 * UB(X): Theorem TV, proved g(|X|), and recursive peels UB(X\S) + k(prod S; UB(X\S)).
 * --g3 additionally uses g(3) <= 4 [literature, Erdos-Suranyi]; default off.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXV 4096
typedef unsigned __int128 u128;

static int npf[MAXV], pf[MAXV][14];      /* prime factors with multiplicity, descending */
static int isprm[MAXV];
static int GK[8] = {0, 1, 2, 99, 5, 6, 8, 10};   /* proved g(n); 99 = not used */
static int use5 = 1;
static int keepS = 0;   /* --keepS: also output sets inside class S (drops the dependence on Theorem C) */   /* (L3) 5-subsets at (2,7); --no5 disables (for the cross-check with Python) */

static void sieve(void) {
    for (int n = 2; n < MAXV; n++) {
        int x = n, c = 0, tmp[14];
        for (int d = 2; d * d <= x; d++) while (x % d == 0) { tmp[c++] = d; x /= d; }
        if (x > 1) tmp[c++] = x;
        npf[n] = c;
        for (int i = 0; i < c; i++) pf[n][i] = tmp[c - 1 - i];
        isprm[n] = (c == 1);
    }
}

/* ---------------- packability ---------------- */
/* bins: assign primes r[0..nr-1] (descending) to s bins with caps cap[0..s-1]; memo of failures */
#define HSZ (1 << 16)
static uint64_t hkeyA[HSZ], hkeyB[HSZ];
static unsigned hstamp[HSZ];
static unsigned curstamp = 1;
static int g_nr, g_s, g_r[128], g_cap[128], g_prod[128], g_memo;
static u128 g_suf[129];

static uint64_t mix(uint64_t x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x; }

static int memo_has(uint64_t a, uint64_t b) {
    uint64_t h = mix(a ^ mix(b)) & (HSZ - 1);
    for (int t = 0; t < 32; t++) {
        uint64_t i = (h + t) & (HSZ - 1);
        if (hstamp[i] != curstamp) return 0;
        if (hkeyA[i] == a && hkeyB[i] == b) return 1;
    }
    return 0;
}
static void memo_put(uint64_t a, uint64_t b) {
    uint64_t h = mix(a ^ mix(b)) & (HSZ - 1);
    for (int t = 0; t < 32; t++) {
        uint64_t i = (h + t) & (HSZ - 1);
        if (hstamp[i] != curstamp) { hstamp[i] = curstamp; hkeyA[i] = a; hkeyB[i] = b; return; }
    }
}

static int binrec(int i, int jmin) {
    if (i == g_nr) return 1;
    /* key: i, jmin, bin products (each < 4096: 12 bits; up to 10 bins) */
    uint64_t a = 0, b = 0;
    if (g_memo) {   /* key: i (7 bits), jmin (4 bits), bin products (< 512: 9 bits each, <= 12 bins) */
        a = (uint64_t)i | ((uint64_t)jmin << 7);
        for (int j = 0; j < g_s; j++) {
            if (j < 5) a |= (uint64_t)g_prod[j] << (11 + 9 * j);
            else b |= (uint64_t)g_prod[j] << (9 * (j - 5));
        }
        if (memo_has(a, b)) return 0;
    }
    u128 room = 1;
    for (int j = 0; j < g_s; j++) room *= (u128)(g_cap[j] / g_prod[j]);
    if (room < g_suf[i]) { if (g_memo) memo_put(a, b); return 0; }
    int p = g_r[i];
    int start = (i > 0 && g_r[i - 1] == p) ? jmin : 0;
    for (int j = start; j < g_s; j++) {
        int dup = 0;
        for (int jj = start; jj < j; jj++) if (g_prod[jj] == g_prod[j] && g_cap[jj] == g_cap[j]) { dup = 1; break; }
        if (dup) continue;
        if (g_prod[j] * p <= g_cap[j]) {
            g_prod[j] *= p;
            if (binrec(i + 1, j)) { g_prod[j] /= p; return 1; }
            g_prod[j] /= p;
        }
    }
    if (g_memo) memo_put(a, b);
    return 0;
}

/* ps descending, n primes: W'-packable at (u, k) relative to M? */
static int packable(const int *ps, int n, int M, int u, int k) {
    if (k < 0) return 0;
    for (int m = 0; m <= k && m <= n; m++) {
        int nr = n - m, s = k - m;
        if (nr == 0) return 1;
        if (s == 0) continue;
        if (s > nr) s = nr;            /* extra bins are useless: exact */
        int cap0 = M / (u + 1);
        if (ps[m] > cap0) continue;
        u128 vol = 1, x = 1;
        for (int i = 1; i <= s; i++) vol *= (u128)(M / (u + i));
        for (int i = m; i < n; i++) x *= (u128)ps[i];
        if (x > vol) continue;
        g_nr = nr; g_s = s; g_memo = (s <= 12 && nr < 128 && M < 512);
        for (int i = 0; i < nr; i++) g_r[i] = ps[m + i];
        for (int j = 0; j < s; j++) { g_cap[j] = M / (u + 1 + j); g_prod[j] = 1; }
        g_suf[nr] = 1;
        for (int i = nr - 1; i >= 0; i--) g_suf[i] = g_suf[i + 1] * (u128)g_r[i];
        curstamp++;
        if (curstamp == 0) { memset(hstamp, 0, sizeof hstamp); curstamp = 1; }
        if (binrec(0, 0)) return 1;
    }
    return 0;
}

static int merge_ps(const int *els, int n, int *out) {
    int c = 0;
    for (int i = 0; i < n; i++) for (int j = 0; j < npf[els[i]]; j++) out[c++] = pf[els[i]][j];
    /* sort descending (insertion) */
    for (int i = 1; i < c; i++) { int v = out[i], j = i - 1; while (j >= 0 && out[j] < v) { out[j + 1] = out[j]; j--; } out[j + 1] = v; }
    return c;
}

static int packable_set(const int *els, int n, int M, int u, int k) {
    int ps[128]; int c = merge_ps(els, n, ps);
    return packable(ps, c, M, u, k);
}

/* ---------------- TV ---------------- */
static int m_p(int M, int p, int e) {
    /* least m with sum of the m largest p-valuations in [1, M] >= e */
    int jmax = 0; long pw = 1;
    while (pw * p <= M) { pw *= p; jmax++; }
    int m = 0, s = 0;
    for (int j = jmax; j >= 1; j--) {
        long pj = 1; for (int t = 0; t < j; t++) pj *= p;
        int cnt = (int)(M / pj - M / (pj * p));
        for (int t = 0; t < cnt; t++) { s += j; m++; if (s >= e) return m; }
    }
    return 1000;   /* infeasible (cannot happen for admissible sets) */
}

static int TV(const int *X, int n) {
    int M = X[n - 1];
    int pr[64], ex[64], np = 0;
    for (int i = 0; i < n; i++) for (int j = 0; j < npf[X[i]]; j++) {
        int p = pf[X[i]][j], f = -1;
        for (int t = 0; t < np; t++) if (pr[t] == p) { f = t; break; }
        if (f < 0) { pr[np] = p; ex[np] = 1; np++; } else ex[f]++;
    }
    int tot = 0;
    for (int t = 0; t < np; t++) tot += m_p(M, pr[t], ex[t]);
    return tot;
}

/* ---------------- UB with memo ---------------- */
#define USZ (1 << 24)
static uint64_t *ukey; static int8_t *uval;
static long ub_new = 0;

static uint64_t packkey(const int *X, int n) { uint64_t k = 0; for (int i = 0; i < n; i++) k = (k << 9) | (uint64_t)X[i]; return k; }

static int UB(const int *X, int n);

static int ub_lookup(uint64_t key, int *val) {
    uint64_t h = mix(key) & (USZ - 1);
    for (;;) {
        if (ukey[h] == 0) return 0;
        if (ukey[h] == key) { *val = uval[h]; return 1; }
        h = (h + 1) & (USZ - 1);
    }
}
static long ufill = 0;
static void ub_store(uint64_t key, int val) {
    uint64_t h = mix(key) & (USZ - 1);
    while (ukey[h] != 0 && ukey[h] != key) h = (h + 1) & (USZ - 1);
    if (ukey[h] == 0) ufill++;
    ukey[h] = key; uval[h] = (int8_t)val;
}
static void ub_clear(void) { memset(ukey, 0, sizeof(uint64_t) * USZ); ufill = 0; }

static int UB(const int *X, int n) {
    if (n == 0) return 0;
    uint64_t key = packkey(X, n);
    int v;
    if (ub_lookup(key, &v)) return v;
    int M = X[n - 1];
    int best = TV(X, n);
    if (GK[n] < best) best = GK[n];
    int S[8], R[8];
    for (int mask = 1; mask < (1 << n) && best > 1; mask++) {
        int ns = 0, nr = 0;
        for (int i = 0; i < n; i++) { if (mask >> i & 1) S[ns++] = X[i]; else R[nr++] = X[i]; }
        int u = UB(R, nr);
        int kmax = best - 1 - u;
        if (kmax < 0) continue;
        int ps[128]; int c = merge_ps(S, ns, ps);
        if (!packable(ps, c, M, u, kmax)) continue;
        int k = 0;
        while (!packable(ps, c, M, u, k)) k++;
        best = u + k;
    }
    ub_store(key, best);
    ub_new++;
    if (ufill > USZ * 0.7) { ub_clear(); }   /* memory guard: correctness unaffected */
    return best;
}

/* ---------------- Omega / class S ---------------- */
static int in_S(int n) {
    if (npf[n] == 1) return 1;
    if (npf[n] == 2) return 1;      /* p^2 or pq */
    return 0;
}

/* ---------------- search ---------------- */
static int Mcur, gsz, Gs[8], f0;
static int opool[MAXV], nop;
static unsigned char *pairok;     /* pairok[i*nop+j] for opool indices */
static int low_of[MAXV];
static long nodes, cutUB, cutL3, residue, allS;
static FILE *out;

static int sorted_ins(int *X, int n, int v) { /* insert v into sorted X (len n), return n+1 */
    int i = n; while (i > 0 && X[i - 1] > v) { X[i] = X[i - 1]; i--; } X[i] = v; return n + 1;
}

static void emit(const int *O, int no) {
    int A[8], n = 0;
    for (int i = 0; i < gsz; i++) n = sorted_ins(A, n, Gs[i]);
    for (int i = 0; i < no; i++) n = sorted_ins(A, n, opool[O[i]]);
    n = sorted_ins(A, n, Mcur);
    int nonS = 0;
    for (int i = 0; i < n; i++) if (!in_S(A[i])) nonS = 1;
    if (!nonS) { allS++; if (!keepS) return; }
    residue++;
    int ub = UB(A, n), tv = TV(A, n);
    fprintf(out, "R %d", Mcur);
    for (int i = 0; i < n; i++) fprintf(out, " %d", A[i]);
    fprintf(out, " ub=%d tv=%d%s\n", ub, tv, nonS ? "" : " inS");
}

/* check (L3) for the new element d against current T = G u O u {M}: triples (5,4), 5-sets (2,7) */
static int l3_ok(const int *T, int nt, int d) {
    int S[6];
    for (int a = 0; a < nt; a++) for (int b = a + 1; b < nt; b++) {
        S[0] = T[a]; S[1] = T[b]; S[2] = d;
        if (packable_set(S, 3, Mcur, 5, 4)) return 0;
    }
    if (use5 && nt >= 4) {
        for (int a = 0; a < nt; a++) for (int b = a + 1; b < nt; b++) for (int c = b + 1; c < nt; c++) for (int e = c + 1; e < nt; e++) {
            S[0] = T[a]; S[1] = T[b]; S[2] = T[c]; S[3] = T[e]; S[4] = d;
            if (packable_set(S, 5, Mcur, 2, 7)) return 0;
        }
    }
    return 1;
}

static clock_t lastprog = 0;
static int progress = 0;
static void ext(int *O, int no, const int *cand, int nc) {
    nodes++;
    if (progress && (nodes & 4095) == 0) {
        clock_t now = clock();
        if (now - lastprog > 10 * CLOCKS_PER_SEC) {
            lastprog = now;
            fprintf(stderr, "  [M=%d] nodes %ld cutL3 %ld cutUB %ld residue %ld depth %d first=%d cpu %.0fs\n", Mcur, nodes, cutL3, cutUB, residue, no,
                    no > 0 ? opool[O[0]] : -1, (double)now / CLOCKS_PER_SEC);
        }
    }
    if (no == f0) { emit(O, no); return; }
    int *nc2 = (int *)malloc(sizeof(int) * (nc + 1));
    int lowcount = 0;
    for (int i = 0; i < gsz; i++) lowcount += low_of[Gs[i]];
    for (int i = 0; i < no; i++) lowcount += low_of[opool[O[i]]];
    for (int ci = 0; ci < nc; ci++) {
        int di = cand[ci], d = opool[di];
        if (low_of[d] && lowcount >= 1) continue;
        int T[8], nt = 0;
        for (int i = 0; i < gsz; i++) T[nt++] = Gs[i];
        for (int i = 0; i < no; i++) T[nt++] = opool[O[i]];
        T[nt++] = Mcur;
        if (!l3_ok(T, nt, d)) { cutL3++; continue; }
        int f = f0 - no - 1, bad = 0;
        /* (L4): X = G u R u {d, M}, R subset of O */
        for (int mask = 0; mask < (1 << no) && !bad; mask++) {
            int X[8], nx = 0, r = 0;
            for (int i = 0; i < gsz; i++) nx = sorted_ins(X, nx, Gs[i]);
            for (int i = 0; i < no; i++) if (mask >> i & 1) { nx = sorted_ins(X, nx, opool[O[i]]); r++; }
            nx = sorted_ins(X, nx, d);
            nx = sorted_ins(X, nx, Mcur);
            int need = 10 - 2 * (f + no - r);
            if (need <= 1) continue;
            if (UB(X, nx) < need) bad = 1;
        }
        if (bad) { cutUB++; continue; }
        int m = 0;
        for (int cj = ci + 1; cj < nc; cj++) if (pairok[(long)di * nop + cand[cj]]) nc2[m++] = cand[cj];
        O[no] = di;
        ext(O, no + 1, nc2, m);
    }
    free(nc2);
}

static int gpool[64], ngp;
static long Gsets;

static void gsearch(int start, int depth, int target) {
    if (depth == target) {
        gsz = target;
        /* G-internal checks: pairs (6,3), triples (5,4), 5-sets (2,7), low count */
        int lowc = 0;
        for (int i = 0; i < gsz; i++) lowc += low_of[Gs[i]];
        if (lowc > 1) return;
        int T[8], nt = 0;
        for (int i = 0; i < gsz; i++) T[nt++] = Gs[i];
        T[nt++] = Mcur;
        for (int a = 0; a < nt; a++) for (int b = a + 1; b < nt; b++) {
            int S[2] = {T[a], T[b]};
            if (packable_set(S, 2, Mcur, 6, 3)) return;
        }
        for (int a = 0; a < nt; a++) for (int b = a + 1; b < nt; b++) for (int c = b + 1; c < nt; c++) {
            int S[3] = {T[a], T[b], T[c]};
            if (packable_set(S, 3, Mcur, 5, 4)) return;
        }
        if (use5 && nt >= 5) for (int a = 0; a < nt; a++) for (int b = a + 1; b < nt; b++) for (int c = b + 1; c < nt; c++)
            for (int d = c + 1; d < nt; d++) for (int e = d + 1; e < nt; e++) {
                int S[5] = {T[a], T[b], T[c], T[d], T[e]};
                if (packable_set(S, 5, Mcur, 2, 7)) return;
            }
        f0 = 6 - gsz;
        int base[8], nb = 0;
        for (int i = 0; i < gsz; i++) nb = sorted_ins(base, nb, Gs[i]);
        nb = sorted_ins(base, nb, Mcur);
        if (UB(base, nb) < 10 - 2 * f0) return;
        Gsets++;
        /* candidates: opool elements pair-compatible with all of G */
        int *cand = (int *)malloc(sizeof(int) * (nop + 1)); int nc = 0;
        for (int i = 0; i < nop; i++) {
            int ok = 1;
            for (int g = 0; g < gsz; g++) { int S[2] = {opool[i], Gs[g]}; if (packable_set(S, 2, Mcur, 6, 3)) { ok = 0; break; } }
            if (ok) cand[nc++] = i;
        }
        int O[8];
        ext(O, 0, cand, nc);
        free(cand);
        return;
    }
    for (int i = start; i < ngp; i++) { Gs[depth] = gpool[i]; gsearch(i + 1, depth + 1, target); }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s MLO MHI [STEP OFFSET] [--g3]\n", argv[0]); return 1; }
    int Mlo = atoi(argv[1]), Mhi = atoi(argv[2]), step = 1, off = 0;
    int ai = 3;
    if (argc >= 5 && argv[3][0] != '-') { step = atoi(argv[3]); off = atoi(argv[4]); ai = 5; }
    for (; ai < argc; ai++) { if (!strcmp(argv[ai], "--g3")) GK[3] = 4; if (!strcmp(argv[ai], "--no5")) use5 = 0; if (!strcmp(argv[ai], "--progress")) progress = 1; if (!strcmp(argv[ai], "--keepS")) keepS = 1; }
    sieve();
    ukey = (uint64_t *)calloc(USZ, sizeof(uint64_t)); uval = (int8_t *)calloc(USZ, 1);
    out = stdout;
    printf("# g7f_enum MLO=%d MHI=%d step=%d off=%d g3=%s no5=%d keepS=%d\n", Mlo, Mhi, step, off, GK[3] == 4 ? "literature-on" : "off", !use5, keepS);
    long totres = 0;
    for (int M = Mlo; M <= Mhi; M++) {
        if (step > 1 && M % step != off) continue;
        if (isprm[M] || M < 4) continue;
        clock_t t0 = clock();
        Mcur = M; ub_clear();
        nodes = cutUB = cutL3 = residue = allS = Gsets = 0; ub_new = 0;
        ngp = 0; nop = 0;
        for (int d = M / 9 + 1; d < M; d++) {
            if (isprm[d] || 9 * d <= M) continue;
            low_of[d] = (7 * d <= M);
            int S[2] = {d, M};
            if (packable_set(S, 2, M, 6, 3)) continue;           /* pair with M */
            int one[1] = {d};
            int inGS = !packable_set(one, 1, M, 8, 2);
            if (inGS) gpool[ngp++] = d; else opool[nop++] = d;
        }
        pairok = (unsigned char *)malloc((size_t)nop * nop + 1);
        for (int i = 0; i < nop; i++) for (int j = 0; j < nop; j++) {
            if (j <= i) { pairok[(long)i * nop + j] = (i == j) ? 0 : pairok[(long)j * nop + i]; continue; }
            int S[2] = {opool[i], opool[j]};
            pairok[(long)i * nop + j] = !packable_set(S, 2, M, 6, 3);
        }
        for (int i = 0; i < nop; i++) for (int j = 0; j < i; j++) pairok[(long)i * nop + j] = pairok[(long)j * nop + i];
        for (int t = 0; t <= 6 && t <= ngp; t++) gsearch(0, 0, t);
        free(pairok);
        totres += residue;
        printf("M %d gpool %d opool %d Gsets %ld nodes %ld cutL3 %ld cutUB %ld allS %ld residue %ld ubnew %ld time %.2f\n",
               M, ngp, nop, Gsets, nodes, cutL3, cutUB, allS, residue, ub_new, (double)(clock() - t0) / CLOCKS_PER_SEC);
        fflush(stdout);
    }
    printf("# total residue %ld\n", totres);
    return 0;
}
