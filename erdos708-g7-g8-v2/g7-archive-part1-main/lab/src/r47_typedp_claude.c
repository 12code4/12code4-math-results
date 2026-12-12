/* r47_typedp_claude.c -- referee R47 of Entry 196 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.
 *
 * Independent C implementation of the Theorem ZV dynamic programme (Entries 185/187: Lemma ZK, Lemma ZV, W'/PV
 * peels with |T| = 2..4, base values g(1..6) = 1, 2, 4, 5, 6, 8), written from the statements in
 * notes/g7-partb-lane3-2026-11-claude.md sections 2-3, with the floor oracle of Lemma FL / Lemma TY at the ROOT of
 * the floor tree (Entry 193):
 *   d = c * (band part), c = 2^a 3^b 5^e:
 *     >= 3 band units           F = 0
 *     2 units p_i p_j           F = floor(k0_ij / c), k0_ij = max cofactor on slot (i, j) (0 if the slot is empty)
 *     1 unit                    F = floor(sigma1 / c)
 *     0 units                   F = floor(7 sigma1^2 / c)
 * No code is shared with largeM_types_claude.py / largeM2_fast_claude.py / r45_zvdp_claude.py.
 *
 *   kappa(G, E; h, zk): min over multisets of composite divisors q_1..q_s of G with prod q | G and
 *     sorted-ascending slacks sl_(i) >= i (sl(q) = F(q) - c(q), c(q) = h if zk else min(h, min_p floor(E_p/v_p(q))))
 *     of  s + Omega(G / prod q).     Feasibility tested as: for every t, #{pieces with sl <= t} <= t.
 *   ZK/ZV step at a in S:  max(1, kappa_zk(r_S(a); H(S-a)))  and, if that is > 1,
 *                          min with max(1, max_{0 != D <= v(r)} kappa(D, e(S) - D; H(S-a)))
 *   peel T (|T| in the stage set, T != S): min(kappa_zk(prod T; H(S-T)), max_{0 != D <= v(prod T)} kappa(D, e(S)-D))
 *   Stages: no peels, {2}, {2,3}, {2,3,4}; the code reported is H at the first stage with H <= 9 ("R" if none).
 *
 * usage: r47_typedp_claude COMPACTFILE SIGMA1 MOD RES [MAXN]
 *   processes the types whose idx satisfies hash(idx) % MOD == RES (MOD = 1: all), prints
 *   "idx code H_stage0 stage" per type and a summary line.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define NP 7            /* 0:2 1:3 2:5 3..6: band labels 0..3 */
#define INF 10000

static int SIG1;
static int K0[4][4];
static int el[7][NP];
static int GBASE[7] = {0, 1, 2, 4, 5, 6, 8};

static long long cpart(const int *ex) {
    long long c = 1;
    for (int t = 0; t < ex[0]; t++) c *= 2;
    for (int t = 0; t < ex[1]; t++) c *= 3;
    for (int t = 0; t < ex[2]; t++) c *= 5;
    return c;
}

static long long floorF(const int *ex) {
    int nb = ex[3] + ex[4] + ex[5] + ex[6];
    if (nb >= 3) return 0;
    long long c = cpart(ex);
    if (nb == 2) {
        int a = -1, b = -1;
        for (int j = 0; j < 4; j++) {
            for (int t = 0; t < ex[3 + j]; t++) {
                if (a < 0) a = j; else b = j;
            }
        }
        return K0[a][b] / c;
    }
    if (nb == 1) return SIG1 / c;
    return (7LL * SIG1 * SIG1) / c;
}

/* ------------------------------------------------------------------ kappa with memo ---------------------- */
typedef struct { uint64_t k1, k2; int val; int gen; } Ent;
#define HSIZE (1 << 20)
static Ent *htab;
static int GEN = 1;

static int npc;
static int pex[4096][NP];
static int psl[4096];
static int best;
static int hist[32];

static int omega(const int *v) { int s = 0; for (int j = 0; j < NP; j++) s += v[j]; return s; }

static void search(int start, int *rem, int cnt) {
    int cost = cnt + omega(rem);
    if (cost < best) best = cost;
    if (cnt + 1 >= best) return;
    for (int k = start; k < npc; k++) {
        int ok = 1;
        for (int j = 0; j < NP; j++) if (pex[k][j] > rem[j]) { ok = 0; break; }
        if (!ok) continue;
        int s = psl[k] > 30 ? 30 : psl[k];
        hist[s]++;
        int feas = 1, run = 0;
        for (int t = 1; t <= 30; t++) { run += hist[t]; if (run > t) { feas = 0; break; } }
        if (feas) {
            for (int j = 0; j < NP; j++) rem[j] -= pex[k][j];
            search(k, rem, cnt + 1);
            for (int j = 0; j < NP; j++) rem[j] += pex[k][j];
        }
        hist[s]--;
    }
}

static int kappa(const int *G, const int *E, int h, int zk) {
    uint64_t k1 = 0, k2 = 0;
    for (int j = 0; j < NP; j++) {
        k1 = k1 * 16 + (uint64_t)G[j];
        int e = zk ? 0 : E[j];
        if (e > 255) e = 255;
        k2 = k2 * 256 + (uint64_t)e;
    }
    k1 = k1 * 64 + (uint64_t)h;
    k1 = k1 * 2 + (uint64_t)zk;
    uint64_t hh = (k1 * 0x9E3779B97F4A7C15ULL) ^ (k2 * 0xC2B2AE3D27D4EB4FULL);
    uint32_t pos = (uint32_t)(hh >> 44) & (HSIZE - 1);
    for (;;) {
        Ent *e = &htab[pos];
        if (e->gen != GEN) break;
        if (e->k1 == k1 && e->k2 == k2) return e->val;
        pos = (pos + 1) & (HSIZE - 1);
    }
    /* enumerate divisors */
    int ex[NP];
    npc = 0;
    memset(ex, 0, sizeof ex);
    for (;;) {
        int w = omega(ex);
        if (w >= 2) {
            int c = h;
            if (!zk)
                for (int j = 0; j < NP; j++)
                    if (ex[j]) { int q = E[j] / ex[j]; if (q < c) c = q; }
            long long sl = floorF(ex) - c;
            if (sl >= 1) {
                if (npc >= 4096) { fprintf(stderr, "too many pieces\n"); exit(2); }
                memcpy(pex[npc], ex, sizeof ex);
                psl[npc] = sl > 1000 ? 1000 : (int)sl;
                npc++;
            }
        }
        int j = 0;
        while (j < NP && ex[j] == G[j]) { ex[j] = 0; j++; }
        if (j == NP) break;
        ex[j]++;
    }
    int rem[NP];
    memcpy(rem, G, sizeof rem);
    best = omega(G);
    memset(hist, 0, sizeof hist);
    search(0, rem, 0);
    int v = best;
    Ent *e = &htab[pos];
    e->k1 = k1; e->k2 = k2; e->val = v; e->gen = GEN;
    return v;
}

/* max over 0 != D <= B of kappa(D, eS - D; h) (0 if B = 0) */
static int costV(const int *B, const int *eS, int h) {
    int D[NP], E[NP], worst = 0;
    memset(D, 0, sizeof D);
    for (;;) {
        int j = 0;
        while (j < NP && D[j] == B[j]) { D[j] = 0; j++; }
        if (j == NP) break;
        D[j]++;
        for (int t = 0; t < NP; t++) E[t] = eS[t] - D[t];
        int k = kappa(D, E, h, 0);
        if (k > worst) worst = k;
    }
    return worst;
}

static int Hm[128];

static int dp(int maxpeel) {
    Hm[0] = 0;
    for (int mask = 1; mask < 128; mask++) {
        int idx[7], m = 0;
        for (int i = 0; i < 7; i++) if (mask >> i & 1) idx[m++] = i;
        int bst = (m <= 6) ? GBASE[m] : INF;
        int eS[NP] = {0};
        for (int t = 0; t < m; t++) for (int j = 0; j < NP; j++) eS[j] += el[idx[t]][j];
        for (int t = 0; t < m; t++) {
            int a = idx[t];
            int r[NP];
            for (int j = 0; j < NP; j++) {
                r[j] = 0;
                if (!el[a][j]) continue;
                for (int u = 0; u < m; u++) if (idx[u] != a && el[idx[u]][j]) { r[j] = el[a][j]; break; }
            }
            int hr = Hm[mask & ~(1 << a)];
            int zero[NP] = {0};
            int c = kappa(r, zero, hr, 1);
            if (c < 1) c = 1;
            if (c > 1) {
                int cv = costV(r, eS, hr);
                if (cv < 1) cv = 1;
                if (cv < c) c = cv;
            }
            if (hr + c < bst) bst = hr + c;
        }
        /* peels */
        for (int sub = (mask - 1) & mask; sub > 0; sub = (sub - 1) & mask) {
            int tsz = __builtin_popcount(sub);
            if (tsz < 2 || tsz > maxpeel) continue;
            int hr = Hm[mask & ~sub];
            int G[NP] = {0};
            for (int i = 0; i < 7; i++) if (sub >> i & 1) for (int j = 0; j < NP; j++) G[j] += el[i][j];
            int zero[NP] = {0};
            int c = kappa(G, zero, hr, 1);
            int cv = costV(G, eS, hr);
            if (cv < c) c = cv;
            if (hr + c < bst) bst = hr + c;
        }
        Hm[mask] = bst;
    }
    return Hm[127];
}

static const int SMALL[7][3] = {{0, 0, 0}, {0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {2, 0, 0}, {0, 0, 1}, {1, 1, 0}};

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    FILE *f = fopen(argv[1], "r");
    SIG1 = atoi(argv[2]);
    long long MOD = atoll(argv[3]), RES = atoll(argv[4]);
    long long MAXN = argc > 5 ? atoll(argv[5]) : -1;
    htab = calloc(HSIZE, sizeof(Ent));
    long long idx, n = 0;
    int k, hcount[4][16];
    memset(hcount, 0, sizeof hcount);
    long long nroot_fail = 0;
    char line[512];
    while (fgets(line, sizeof line, f)) {
        int I[7], J[7], S[7];
        if (sscanf(line, "%lld %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d", &idx, &k,
                   &I[0], &J[0], &S[0], &I[1], &J[1], &S[1], &I[2], &J[2], &S[2], &I[3], &J[3], &S[3],
                   &I[4], &J[4], &S[4], &I[5], &J[5], &S[5], &I[6], &J[6], &S[6]) != 23) continue;
        if (MOD > 1) {
            uint64_t z = (uint64_t)idx * 0x9E3779B97F4A7C15ULL;
            z ^= z >> 29;
            z *= 0xBF58476D1CE4E5B9ULL;
            z ^= z >> 32;
            if ((long long)(z % (uint64_t)MOD) != RES) continue;
        }
        memset(K0, 0, sizeof K0);
        for (int t = 0; t < 7; t++) {
            for (int j = 0; j < NP; j++) el[t][j] = 0;
            for (int j = 0; j < 3; j++) el[t][j] = SMALL[S[t]][j];
            el[t][3 + I[t]]++;
            el[t][3 + J[t]]++;
            if (S[t] > K0[I[t]][J[t]]) { K0[I[t]][J[t]] = S[t]; K0[J[t]][I[t]] = S[t]; }
        }
        GEN++;
        int H0 = dp(1), Hs = H0, st = 0;
        if (Hs > 9) for (st = 1; st <= 3; st++) { Hs = dp(st + 1); if (Hs <= 9) break; }
        if (Hs <= 9) {
            printf("%lld %d %d %d\n", idx, Hs, H0, st);
            hcount[st][Hs]++;
        } else {
            printf("%lld R %d %d\n", idx, H0, 4);
            nroot_fail++;
        }
        n++;
        if (MAXN > 0 && n >= MAXN) break;
    }
    printf("# SUMMARY types %lld sigma1 %d root_fail %lld", n, SIG1, nroot_fail);
    for (int st = 0; st < 4; st++)
        for (int h = 0; h < 16; h++)
            if (hcount[st][h]) printf(" stage%d_H%d=%d", st, h, hcount[st][h]);
    printf("\n");
    return 0;
}
