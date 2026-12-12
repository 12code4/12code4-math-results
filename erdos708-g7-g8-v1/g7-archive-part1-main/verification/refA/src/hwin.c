/* refA: exact h(A, I) for given 7-sets on sampled windows I = [x+1, x+L], L = max A.
   Written from the definition only (no lab code). Heuristic evidence for "h <= 9 on every window"
   for MS survivor sets (the lab closes them with its ZV DP, which refA did not check).
   Method: demand vector e_p over primes p | prod A; each t in I gives capped vector v_p(t) (capped at e_p);
   identical vectors are merged with multiplicity capped at max_p e_p; then exact 0/1 knapsack min-count
   over the mixed-radix state space prod (e_p + 1).
   Input lines: "S M a1 ... a7" (other lines ignored). usage: hwin NWIN SEED < file
   Output per set: the max h over windows tried, and the window start achieving it; summary histogram. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef unsigned long long u64;
static u64 rng;
static u64 nxt(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }

#define MAXP 16
static int np, pr[MAXP], ep[MAXP], rad[MAXP];
static long nst;
static unsigned char *best;

static int vk(u64 t, int p, int cap) { int k = 0; while (k < cap && t % p == 0) { t /= p; k++; } return k; }

static int h_window(u64 x, long L) {
    /* collect vectors */
    static int vec[200000][MAXP]; static int mult[200000]; int nv = 0; int maxe = 0;
    for (int i = 0; i < np; i++) if (ep[i] > maxe) maxe = ep[i];
    for (long j = 1; j <= L; j++) {
        u64 t = x + (u64)j; int v[MAXP]; int nz = 0;
        for (int i = 0; i < np; i++) { v[i] = vk(t, pr[i], ep[i]); if (v[i]) nz = 1; }
        if (!nz) continue;
        int f = -1;
        for (int k = 0; k < nv; k++) if (!memcmp(vec[k], v, sizeof(int) * np)) { f = k; break; }
        if (f < 0) { memcpy(vec[nv], v, sizeof(int) * np); mult[nv] = 1; nv++; }
        else if (mult[f] < maxe) mult[f]++;
    }
    memset(best, 255, nst); best[0] = 0;
    int dig[MAXP];
    for (int k = 0; k < nv; k++) for (int c = 0; c < mult[k]; c++) {
        /* 0/1 knapsack, iterate states in decreasing order is not valid with capping; use a copy */
        static unsigned char *cp = NULL; if (!cp) cp = malloc(4000000);
        memcpy(cp, best, nst);
        for (long s = 0; s < nst; s++) {
            if (cp[s] == 255) continue;
            long r = s; for (int i = 0; i < np; i++) { dig[i] = r % rad[i]; r /= rad[i]; }
            long ns = 0, m = 1;
            for (int i = 0; i < np; i++) { int d = dig[i] + vec[k][i]; if (d > ep[i]) d = ep[i]; ns += d * m; m *= rad[i]; }
            if (best[ns] > cp[s] + 1) best[ns] = cp[s] + 1;
        }
    }
    return best[nst - 1];
}

static long modof(int i);
static u64 crt_x(long *res, int k) {
    /* x with x = res[i] mod pr[i]^ep[i]; returns x mod Q (Q assumed < 2^63) */
    __int128 x = 0, Q = 1;
    for (int i = 0; i < k; i++) {
        long m = modof(i);
        /* solve x + Q*t = res mod m */
        long qm = (long)(Q % m), want = (long)(((res[i] - (long)(x % m)) % m + m) % m), t = 0;
        /* inverse of qm mod m by brute ext. gcd */
        long a = qm, b = m, x0 = 1, x1 = 0; while (b) { long q = a / b, tmp = a - q * b; a = b; b = tmp; tmp = x0 - q * x1; x0 = x1; x1 = tmp; }
        x0 = ((x0 % m) + m) % m; t = (long)(((__int128)want * x0) % m);
        x += Q * t; Q *= m;
    }
    return (u64)x;
}
static long Lcur;
/* CRT modulus for prime i: p^c with c = min(e_p, 1 + max{k : p^k <= L}); higher valuations are left to the CRT value */
static int capred[MAXP];
static int capof(int i) { if (capred[i]) return capred[i]; int k = 0; long q = 1; while (q * pr[i] <= Lcur) { q *= pr[i]; k++; } return ep[i] < k + 1 ? ep[i] : k + 1; }
static long modof(int i) { long m = 1; for (int j = 0; j < capof(i); j++) m *= pr[i]; return m; }
/* "hub" residue: x + c0 = 0 mod p, and (x + c0)/p in the middle residues mod p (multiples of p^2 far from c0) */
static long hubres(int i, long c0) {
    long p = pr[i], m = modof(i), r = ((-c0) % m + m) % m;
    if (m > p) { long u = p / 2 - 1 + (long)(nxt() % 3); r = ((-c0 + p * u + p * p * (long)(nxt() % (u64)(m / p))) % m + m) % m; }
    return r;
}

int main(int argc, char **argv) {
    int nwin = atoi(argv[1]); rng = 0x9E3779B97F4A7C15ULL ^ (u64)atoll(argv[2]);
    best = malloc(4000000);
    char line[4096]; int hist[32] = {0}; int nsets = 0;
    while (fgets(line, sizeof line, stdin)) {
        if (line[0] != 'S' || line[1] != ' ') continue;
        long a[16]; int n = 0; char *p = line + 2; long M = strtol(p, &p, 10);
        while (1) { char *q; long v = strtol(p, &q, 10); if (q == p) break; a[n++] = v; p = q; }
        /* dedupe (my S lines may list M twice) */
        long b[16]; int m = 0;
        for (int i = 0; i < n; i++) { int d = 0; for (int j = 0; j < m; j++) if (b[j] == a[i]) d = 1; if (!d) b[m++] = a[i]; }
        np = 0;
        for (int i = 0; i < m; i++) {
            long t = b[i];
            for (long q = 2; q * q <= t; q++) while (t % q == 0) {
                int f = -1; for (int k = 0; k < np; k++) if (pr[k] == q) f = k;
                if (f < 0) { pr[np] = q; ep[np] = 0; f = np++; }
                ep[f]++; t /= q;
            }
            if (t > 1) { int f = -1; for (int k = 0; k < np; k++) if (pr[k] == t) f = k;
                if (f < 0) { pr[np] = t; ep[np] = 0; f = np++; } ep[f]++; }
        }
        nst = 1; for (int i = 0; i < np; i++) { rad[i] = ep[i] + 1; nst *= rad[i]; }
        if (nst > 4000000) { printf("SKIP %ld states\n", nst); continue; }
        int hmax = -1; u64 xarg = 0;
        for (int w = 0; w < nwin; w++) {
            u64 x = (w == 0) ? (getenv("X0") ? strtoull(getenv("X0"), 0, 10) : 0) : (w % 3 == 1 ? nxt() % 1000000ULL : nxt() % 1000000000000ULL);
            int h = h_window(x, M);
            if (h > hmax) { hmax = h; xarg = x; }
        }
        int nls = argc > 3 ? atoi(argv[3]) : 0; Lcur = M;
        for (int i = 0; i < np; i++) capred[i] = 0;
        while (1) { __int128 Q = 1; for (int i = 0; i < np; i++) Q *= modof(i);
            if (Q <= ((__int128)1 << 62)) break;
            /* reduce the cap of the prime with the largest modulus (keep >= 1); if all are 1, give up */
            int bi = -1; long bm = 0; for (int i = 0; i < np; i++) { int c = capof(i); if (c >= 2 && modof(i) > bm) { bm = modof(i); bi = i; } }
            if (bi < 0) { nls = 0; break; }
            capred[bi] = capof(bi) - 1; }
        int red = 0; for (int i = 0; i < np; i++) if (capred[i]) red++;
        for (int rs = 0; rs < nls; rs++) {
            long res[MAXP]; long c0 = 1 + (long)(nxt() % (u64)M);
            for (int i = 0; i < np; i++) res[i] = (rs % 2) ? hubres(i, c0) : (long)(nxt() % (u64)modof(i));
            int cur = h_window(crt_x(res, np), M), improved = 1;
            while (improved) {
                improved = 0;
                for (int i = 0; i < np && !improved; i++) for (int tr = 0; tr < 12 && !improved; tr++) {
                    long old = res[i]; res[i] = (tr % 2) ? hubres(i, 1 + (long)(nxt() % (u64)M)) : (long)(nxt() % (u64)modof(i));
                    int h = h_window(crt_x(res, np), M);
                    if (h > cur) { cur = h; improved = 1; } else if (h < cur) res[i] = old;
                }
            }
            if (cur > hmax) { hmax = cur; xarg = crt_x(res, np); }
        }
        hist[hmax]++; nsets++;
        printf("H M %ld n %d max_h %d at_x %llu capsreduced %d ls %d\n", M, m, hmax, xarg, red, nls);
        fflush(stdout);
    }
    printf("# sets %d windows/set %d max-h histogram:", nsets, nwin);
    for (int i = 0; i < 32; i++) if (hist[i]) printf(" %d:%d", i, hist[i]);
    printf("\n");
    return 0;
}
