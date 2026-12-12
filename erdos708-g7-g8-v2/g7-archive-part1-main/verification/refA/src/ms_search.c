/* refA: independent implementation of the Lemma MS per-M search, written from the
 * statements in Entries 193, 197, 199, 200 (NF, SM, ST, pair statement).  No lab code used.
 *
 * For each M:
 *   sigma^2 = M/7. band prime p: M/7 < p^2 < 7M (i.e. sigma < p < 7 sigma).
 *   ST form of y: composite, every prime factor is in {2,3,5,7} or band, beta(y) <= 2,
 *                 and if beta(y) = 2 then y / (band part) <= 6.
 *   C(M) = { y : M/7 < y < M, y of ST form }.
 *   pair packable(x,z): xz = d1 d2 d3 (d_i >= 1), each d_i is 1, a prime, or a composite;
 *                 composites sorted decreasingly satisfy c_j <= M/(6+j).   (W' at (6,3))
 *   Z(M) = { y in C(M) : (y, M) not pair packable }.
 *   seeds: beta(M)=2 -> elements of Z with beta <= 1; beta(M) <= 1 -> M itself.
 *   leaves: 6-subsets T of Z, pairwise non packable, T contains a seed, (T u {M}) has <= 1
 *           SM-flagged element (x flagged iff some prime a | x with 9x/M <= a <= sigma).
 *   filters: NF2' (every prime >= 7 dividing an element divides >= 3 elements),
 *            NF0 (r_A(b) composite and > M/9 for all b), NF2 (r_{A\a}(b) composite and > M/7).
 * Output per M: M beta |C| |Z| seeds cl(no SM) leaves(SM) killNF2p killNF0NF2 surv
 * Survivor sets optionally printed.
 *
 * usage: ms_search MLO MHI [step] [printsurv]   or   ms_search -l FILE [printsurv]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define MAXN 70000
static int spf[MAXN + 1];

static void sieve(void) {
    for (int i = 2; i <= MAXN; i++) if (!spf[i]) for (int j = i; j <= MAXN; j += i) if (!spf[j]) spf[j] = i;
}
typedef struct { int np; int p[8]; int e[8]; } fac_t;
static void factor(int n, fac_t *f) {
    f->np = 0;
    while (n > 1) { int p = spf[n], e = 0; while (n % p == 0) { n /= p; e++; } f->p[f->np] = p; f->e[f->np] = e; f->np++; }
}
static int isprime_ll(long long n) {
    if (n < 2) return 0;
    if (n <= MAXN) return spf[n] == n;
    for (long long d = 2; d * d <= n; d++) if (n % d == 0) return 0;
    return 1;
}

static int M_; static double SIG;
static int is_band(int p) { long long pp = (long long)p * p; return 7 * pp > M_ && pp < 7LL * M_; }
static int beta_of(fac_t *f) { int b = 0; for (int i = 0; i < f->np; i++) if (is_band(f->p[i])) b += f->e[i]; return b; }
static int st_form(int y) {
    fac_t f; factor(y, &f);
    int om = 0; for (int i = 0; i < f.np; i++) om += f.e[i];
    if (om < 2) return 0;
    long long bandpart = 1; int b = 0;
    for (int i = 0; i < f.np; i++) {
        int p = f.p[i];
        if (p <= 7) continue;
        if (!is_band(p)) return 0;
        b += f.e[i]; for (int k = 0; k < f.e[i]; k++) bandpart *= p;
    }
    if (b > 2) return 0;
    if (b == 2 && y / bandpart > 6) return 0;
    return 1;
}
static int flagged(int x) {
    fac_t f; factor(x, &f);
    for (int i = 0; i < f.np; i++) { int a = f.p[i]; if ((long long)9 * x <= (long long)a * M_ && (double)a <= SIG) return 1; }
    return 0;
}

/* exact W'-packability of G = x*z at (6,3) with L = M */
static int cap_ok(long long c, int j) { return (long long)(6 + j) * c <= M_; }
static int classify(long long d) { /* 0 = free (1 or prime), 1 = composite */
    if (d == 1) return 0; return isprime_ll(d) ? 0 : 1;
}
static int check3(long long a, long long b, long long c) {
    long long v[3] = {a, b, c}; long long comp[3]; int nc = 0;
    for (int i = 0; i < 3; i++) if (classify(v[i])) comp[nc++] = v[i];
    /* sort desc */
    for (int i = 0; i < nc; i++) for (int j = i + 1; j < nc; j++) if (comp[j] > comp[i]) { long long t = comp[i]; comp[i] = comp[j]; comp[j] = t; }
    for (int j = 0; j < nc; j++) if (!cap_ok(comp[j], j + 1)) return 0;
    return 1;
}
static int gen_divs(fac_t *f, long long *out) {
    int n = 1; out[0] = 1;
    for (int i = 0; i < f->np; i++) {
        int cur = n; long long pk = 1;
        for (int e = 1; e <= f->e[i]; e++) { pk *= f->p[i]; for (int k = 0; k < cur; k++) out[n++] = out[k] * pk; }
    }
    return n;
}
static void merge_fac(fac_t *a, fac_t *b, fac_t *out) {
    out->np = 0;
    for (int i = 0; i < a->np; i++) { out->p[out->np] = a->p[i]; out->e[out->np] = a->e[i]; out->np++; }
    for (int i = 0; i < b->np; i++) {
        int found = 0;
        for (int j = 0; j < out->np; j++) if (out->p[j] == b->p[i]) { out->e[j] += b->e[i]; found = 1; }
        if (!found) { out->p[out->np] = b->p[i]; out->e[out->np] = b->e[i]; out->np++; }
    }
}
static long long divbuf[200000]; static int omb[200000];
static int gen_divs_om(fac_t *f, long long *out, int *om) {
    int n = 1; out[0] = 1; om[0] = 0;
    for (int i = 0; i < f->np; i++) {
        int cur = n; long long pk = 1;
        for (int e = 1; e <= f->e[i]; e++) { pk *= f->p[i]; for (int k = 0; k < cur; k++) { out[n] = out[k] * pk; om[n] = om[k] + e; n++; } }
    }
    return n;
}
/* piece is free iff Omega <= 1; composite iff Omega >= 2 */
static int check3o(long long a, int oa, long long b, int ob, long long c, int oc) {
    long long comp[3]; int nc = 0;
    if (oa >= 2) comp[nc++] = a; if (ob >= 2) comp[nc++] = b; if (oc >= 2) comp[nc++] = c;
    for (int i = 0; i < nc; i++) for (int j = i + 1; j < nc; j++) if (comp[j] > comp[i]) { long long t = comp[i]; comp[i] = comp[j]; comp[j] = t; }
    for (int j = 0; j < nc; j++) if (!cap_ok(comp[j], j + 1)) return 0;
    return 1;
}
static int pair_packable(int x, int z) {
    fac_t fx, fz, g; factor(x, &fx); factor(z, &fz); merge_fac(&fx, &fz, &g);
    long long G = (long long)x * z; int OG = 0; for (int i = 0; i < g.np; i++) OG += g.e[i];
    int nd = gen_divs_om(&g, divbuf, omb);
    static long long val[200000]; static int vo[200000]; int nv = 0;
    for (int i = 0; i < nd; i++) { long long d = divbuf[i]; if (omb[i] <= 1 || cap_ok(d, 1)) { val[nv] = d; vo[nv] = omb[i]; nv++; } }
    for (int i = 0; i < nv; i++) {
        long long d1 = val[i]; long long r1 = G / d1;
        for (int j = i; j < nv; j++) {
            long long d2 = val[j]; if (r1 % d2) continue;
            long long d3 = r1 / d2; int o3 = OG - vo[i] - vo[j];
            if (o3 >= 2 && !cap_ok(d3, 1)) continue;
            if (check3o(d1, vo[i], d2, vo[j], d3, o3)) return 1;
        }
    }
    return 0;
}

/* r_S(b): shared part of b w.r.t. S \ {b} */
static long long shared_part(int b, int *S, int n, int skip1, int skip2) {
    fac_t f; factor(b, &f); long long r = 1;
    for (int i = 0; i < f.np; i++) {
        int p = f.p[i], sh = 0;
        for (int k = 0; k < n; k++) { if (k == skip1 || k == skip2) continue; if (S[k] % p == 0) { sh = 1; break; } }
        if (sh) for (int e = 0; e < f.e[i]; e++) r *= p;
    }
    return r;
}
static int composite_ll(long long r) { return r > 1 && !isprime_ll(r); }
static int nf2p_ok(int *A) {
    for (int i = 0; i < 7; i++) {
        fac_t f; factor(A[i], &f);
        for (int k = 0; k < f.np; k++) { int p = f.p[k]; if (p < 7) continue; int c = 0; for (int j = 0; j < 7; j++) if (A[j] % p == 0) c++; if (c < 3) return 0; }
    }
    return 1;
}
static int nf02_ok(int *A) {
    for (int b = 0; b < 7; b++) {
        long long r = shared_part(A[b], A, 7, b, -1);
        if (!composite_ll(r) || 9 * r <= M_) return 0;
    }
    for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) {
        if (a == b) continue;
        long long r = shared_part(A[b], A, 7, b, a);
        if (!composite_ll(r) || 7 * r <= M_) return 0;
    }
    return 1;
}

/* clique enumeration */
#define MAXZ 4096
#define W ((MAXZ + 63) / 64)
static uint64_t adj[MAXZ][W];
static int Zl[MAXZ], nZ, isseed[MAXZ], isflag[MAXZ];
static int Mflag, needseed, printsurv;
static long long cnt_cl, cnt_sm, kill2p, kill02, surv;
static int stackv[6];
static void leaf(void) {
    int hasseed = !needseed, nfl = Mflag;
    for (int i = 0; i < 6; i++) { if (isseed[stackv[i]]) hasseed = 1; nfl += isflag[stackv[i]]; }
    if (!hasseed) return;
    cnt_cl++;
    if (nfl > 1) return;
    cnt_sm++;
    int A[7]; for (int i = 0; i < 6; i++) A[i] = Zl[stackv[i]]; A[6] = M_;
    if (!nf2p_ok(A)) { kill2p++; return; }
    if (!nf02_ok(A)) { kill02++; return; }
    surv++;
    if (printsurv) { printf("S %d", M_); for (int i = 0; i < 7; i++) printf(" %d", A[i]); printf("\n"); }
}
static int nW;
static void rec(int depth, uint64_t *cand) {
    if (depth == 6) { leaf(); return; }
    uint64_t nc[W];
    for (int w = 0; w < nW; w++) {
        uint64_t bits = cand[w];
        while (bits) {
            int b = __builtin_ctzll(bits); bits &= bits - 1;
            int v = w * 64 + b;
            stackv[depth] = v;
            /* candidates: neighbours of v with index > v */
            int any = 0;
            for (int u = 0; u < nW; u++) {
                uint64_t m = cand[u] & adj[v][u];
                if (u < w) m = 0; else if (u == w) m &= (b == 63) ? 0 : (~0ULL << (b + 1));
                nc[u] = m; if (m) any = 1;
            }
            if (depth == 5) { rec(6, nc); continue; }
            if (!any) continue;
            int pc = 0; for (int u = 0; u < nW; u++) pc += __builtin_popcountll(nc[u]);
            if (pc >= 5 - depth) rec(depth + 1, nc);
        }
    }
}

static void do_M(int M) {
    M_ = M; SIG = sqrt(M / 7.0);
    fac_t fm; factor(M, &fm);
    if (!st_form(M)) { printf("M %d NOSTRUCT\n", M); return; }
    int bM = beta_of(&fm);
    int nC = 0; nZ = 0;
    for (int y = M / 7 + 1; y < M; y++) {
        if (7LL * y <= M) continue;
        if (!st_form(y)) continue;
        nC++;
        if (!pair_packable(y, M)) { if (nZ >= MAXZ) { fprintf(stderr, "MAXZ\n"); exit(1); } Zl[nZ++] = y; }
    }
    int nseed = 0;
    for (int i = 0; i < nZ; i++) { fac_t f; factor(Zl[i], &f); isseed[i] = (beta_of(&f) <= 1); isflag[i] = flagged(Zl[i]); nseed += isseed[i]; }
    Mflag = flagged(M);
    needseed = (bM == 2);
    cnt_cl = cnt_sm = kill2p = kill02 = surv = 0;
    if (needseed && nseed == 0) { printf("M %d beta %d C %d Z %d seeds 0 NOSEED\n", M, bM, nC, nZ); return; }
    if (nZ < 6) { printf("M %d beta %d C %d Z %d seeds %d SMALLZ cl 0 sm 0 k2p 0 k02 0 surv 0\n", M, bM, nC, nZ, needseed ? nseed : -1); return; }
    nW = (nZ + 63) / 64;
    for (int i = 0; i < nZ; i++) memset(adj[i], 0, sizeof(adj[i]));
    for (int i = 0; i < nZ; i++) for (int j = i + 1; j < nZ; j++)
        if (!pair_packable(Zl[i], Zl[j])) { adj[i][j / 64] |= 1ULL << (j % 64); adj[j][i / 64] |= 1ULL << (i % 64); }
    uint64_t cand[W];
    if (!needseed) {
        memset(cand, 0, sizeof(cand));
        for (int i = 0; i < nZ; i++) cand[i / 64] |= 1ULL << (i % 64);
        rec(0, cand);
    } else {
        /* each clique counted once: its smallest-index seed s is fixed first; other members are
           neighbours of s that are non-seeds or seeds with larger index */
        for (int sd = 0; sd < nZ; sd++) {
            if (!isseed[sd]) continue;
            memset(cand, 0, sizeof(cand));
            for (int i = 0; i < nZ; i++) {
                if (i == sd) continue;
                if (isseed[i] && i < sd) continue;
                if (adj[sd][i / 64] >> (i % 64) & 1) cand[i / 64] |= 1ULL << (i % 64);
            }
            stackv[0] = sd;
            rec(1, cand);
        }
    }
    printf("M %d beta %d C %d Z %d seeds %d SEARCH cl %lld sm %lld k2p %lld k02 %lld surv %lld\n",
           M, bM, nC, nZ, needseed ? nseed : -1, cnt_cl, cnt_sm, kill2p, kill02, surv);
    fflush(stdout);
}

int main(int argc, char **argv) {
    sieve();
    if (argc >= 3 && !strcmp(argv[1], "-l")) {
        printsurv = argc > 3 ? atoi(argv[3]) : 0;
        FILE *fp = fopen(argv[2], "r"); int M;
        while (fscanf(fp, "%d", &M) == 1) do_M(M);
        fclose(fp); return 0;
    }
    int lo = atoi(argv[1]), hi = atoi(argv[2]), step = argc > 3 ? atoi(argv[3]) : 1;
    printsurv = argc > 4 ? atoi(argv[4]) : 0;
    for (int M = lo; M <= hi; M += step) do_M(M);
    return 0;
}
