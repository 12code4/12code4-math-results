/*
 * loc3_second.c -- second, independent checker for LOC_3 (paper v2, rowsG3.tex, Section r3:LOCK5).
 * Written from the statements (rowsG3 l.546-598; counting-lower note Sections 2-3, 5; below23-plan 2.3),
 * not from the lab's locD_scan.py / loc3scan.py.
 *
 * Statement checked (Prop LOC_{D*} with D* = 3): for the given n and M,
 *   (a) for every k in [n+4, 2n]:  dbound(M,k) <= k - n - 1,
 *   (b) dbound(M, n+3) <= 3,
 * where dbound(M,k) = 1 + N1 + N2(N2+1)/2, N1, N2 = capacity sums at level k-1 over integer partitions of
 * (floor(2M/(k+2)), k-1] and (floor(2M/(k+2)), ceil((k+2)/2)-1].
 * Capacity of an integer bin (x,X] at level l (Lemma CB): least K>=2 with CS(K) >= l or BF(K) >= l, minus 1;
 * X-x if none.  t = ceil(M/X)-1, h = (X-x-1)/(x+1), q = floor(K^2/4).
 *   CS(K) >= l  <=>  K^2 t^2 (x+1) >= l [ (K t + K(K-1))(x+1) + 2 t q (X-x-1) ]
 *   BF(K) >= l  <=>  (2Kt - K(K-1))(x+1) - 2 t q (X-x-1) >= 2 l (x+1)
 * All arithmetic is exact (__int128 integers; magnitudes checked below 2^120).
 *
 * Method (independent of the lab's): per n (no n-blocks), M = ceil(c n^2) with c = cn/cd;
 * k-blocks inside one n: for a block [k1,k2] one bound dbound(M,k2) is valid for every k <= k2
 * (intervals at k2 contain those at k, level k2-1 >= k-1), so the block passes if dbound(M,k2) <= k1-n-1.
 * Partition: (1) a greedy "best width per unit of capacity" partition from the top, with binary search
 * for the widest bin of capacity <= c; (2) if that fails, the exact optimal integer partition by DP
 * (f(X) = min_x cap(x,X) + f(x); optimal over ALL integer partitions).  Any partition is valid, so (1) is
 * only a speed-up; a failure is reported only after the exact DP on single k.
 *
 * usage: loc3_second cn cd n_lo n_hi [verbose] [noblock]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __int128 i128;
typedef long long ll;

static ll M_glob;

static void guard(i128 v) {
    i128 lim = ((i128)1) << 120;
    if (v > lim || v < -lim) { fprintf(stderr, "overflow guard\n"); exit(2); }
}

/* does K values in (x,X] at level l give |U| > l ? */
static int forces(ll x, ll X, ll l, ll K) {
    ll t = (M_glob + X - 1) / X - 1;           /* ceil(M/X) - 1 */
    if (t < 1) return 0;
    i128 q = (i128)((K * K) / 4);
    i128 xp = x + 1, w = X - x - 1;
    i128 Ki = K, ti = t, li = l;
    /* CS */
    i128 lhs = Ki * Ki * ti * ti * xp;
    i128 rhs = li * ((Ki * ti + Ki * (Ki - 1)) * xp + 2 * ti * q * w);
    guard(lhs); guard(rhs);
    if (lhs >= rhs) return 1;
    /* BF */
    i128 bl = (2 * Ki * ti - Ki * (Ki - 1)) * xp - 2 * ti * q * w;
    guard(bl);
    if (bl >= 2 * li * xp) return 1;
    return 0;
}

/* capacity of (x,X] at level l */
static ll cap(ll x, ll X, ll l) {
    ll width = X - x;
    for (ll K = 2; K <= width; K++)
        if (forces(x, X, l, K)) return K - 1;
    return width;
}

/* cap(x,X,l) <= c ?  (i.e. some K <= c+1 forces, or width <= c) */
static int cap_le(ll x, ll X, ll l, ll c) {
    if (X - x <= c) return 1;
    for (ll K = 2; K <= c + 1; K++)
        if (forces(x, X, l, K)) return 1;
    return 0;
}

/* greedy partition of (a,b]: returns total capacity (upper bound for #values) */
static ll greedy_sum(ll a, ll b, ll l) {
    static const ll cs[] = {1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 48, 64, 96, 128};
    const int ncs = sizeof(cs) / sizeof(cs[0]);
    ll total = 0, X = b;
    while (X > a) {
        double best = -1; ll bestx = X - 1, bestc = 1;
        for (int i = 0; i < ncs; i++) {
            ll c = cs[i];
            /* smallest x in [a, X-1] with cap(x,X) <= c ; cap nonincreasing in x */
            if (!cap_le(X - 1, X, l, c)) continue;
            ll lo = a, hi = X - 1;           /* hi satisfies */
            if (cap_le(lo, X, l, c)) hi = lo;
            else {
                while (hi - lo > 1) { ll mid = lo + (hi - lo) / 2; if (cap_le(mid, X, l, c)) hi = mid; else lo = mid; }
            }
            ll cc = cap(hi, X, l);
            double ratio = (double)(X - hi) / (double)(cc > 0 ? cc : 1);
            if (ratio > best) { best = ratio; bestx = hi; bestc = cc; }
            if (hi == a) break;
        }
        total += bestc;
        X = bestx;
    }
    return total;
}

/* exact optimal partition of (a,b] by DP over all integer bins */
static ll *fbuf = NULL; static ll fcap = 0;
static ll dp_sum(ll a, ll b, ll l) {
    ll L = b - a;
    if (L <= 0) return 0;
    if (L + 1 > fcap) { fcap = 2 * (L + 1); fbuf = realloc(fbuf, fcap * sizeof(ll)); }
    ll *f = fbuf;                 /* f[j] = best for (a, a+j] */
    f[0] = 0;
    for (ll j = 1; j <= L; j++) {
        ll X = a + j;
        ll best = f[j - 1] + 1;   /* single integer bin: cap 1 */
        ll K = 2;                 /* least forcing K is nondecreasing as x decreases */
        for (ll x = X - 2; x >= a; x--) {
            ll width = X - x;
            while (K <= width && !forces(x, X, l, K)) K++;
            ll c = (K <= width) ? K - 1 : width;
            ll v = c + f[x - a];
            if (v < best) best = v;
        }
        f[j] = best;
    }
    return f[L];
}

static ll fdiv(ll p, ll q) { return p / q; }  /* p,q > 0 */

/* dbound(M,k); mode 0 greedy, 1 exact DP */
static ll dbound(ll k, int mode) {
    ll a = fdiv(2 * M_glob, k + 2);
    ll b1 = k - 1;
    ll b2 = (k + 2 + 1) / 2 - 1;     /* ceil((k+2)/2) - 1 */
    ll l = k - 1;
    ll N1 = 0, N2 = 0;
    if (b1 > a) N1 = mode ? dp_sum(a, b1, l) : greedy_sum(a, b1, l);
    if (b2 > a) N2 = mode ? dp_sum(a, b2, l) : greedy_sum(a, b2, l);
    return 1 + N1 + N2 * (N2 + 1) / 2;
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    ll cn = atoll(argv[1]), cd = atoll(argv[2]);
    ll nlo = atoll(argv[3]), nhi = atoll(argv[4]);
    int verbose = argc > 5 ? atoi(argv[5]) : 0;
    int noblock = argc > 6 ? atoi(argv[6]) : 0;   /* 1: every k separately (no k-blocks) */
    ll nfail = 0, ndp = 0;
    if (verbose == 9) { /* test mode: print greedy and exact dbound for every k of n = nlo */
        ll n = nlo; M_glob = (cn * n * n + cd - 1) / cd;
        for (ll k = n + 3; k <= 2 * n; k++) printf("%lld %lld %lld %lld\n", n, k, dbound(k, 0), dbound(k, 1));
        return 0;
    }
    for (ll n = nlo; n <= nhi; n++) {
        M_glob = (cn * n * n + cd - 1) / cd;   /* ceil(c n^2) */
        int ok = 1;
        /* (b) */
        ll d3 = dbound(n + 3, 0);
        if (d3 > 3) { d3 = dbound(n + 3, 1); ndp++; }
        if (d3 > 3) { ok = 0; if (verbose) printf("n=%lld FAIL(b) dbound(n+3)=%lld\n", n, d3); }
        /* (a) adaptive k-blocks */
        ll k1 = n + 4;
        ll minslack = 1LL << 60; ll argk = -1;
        while (ok && k1 <= 2 * n) {
            ll w = noblock ? 1 : (k1 - n) / 4; if (w < 1) w = 1;
            ll k2 = k1 + w - 1; if (k2 > 2 * n) k2 = 2 * n;
            ll need = k1 - n - 1;
            ll db = dbound(k2, 0);
            if (db <= need) { if (need - db < minslack) { minslack = need - db; argk = k1; } k1 = k2 + 1; continue; }
            /* split to single k, greedy then exact */
            for (ll k = k1; k <= k2; k++) {
                ll nd = k - n - 1;
                ll d = dbound(k, 0);
                if (d > nd) { d = dbound(k, 1); ndp++; }
                if (d > nd) { ok = 0; if (verbose) printf("n=%lld FAIL(a) k=%lld dbound=%lld need<=%lld\n", n, k, d, nd); break; }
                if (nd - d < minslack) { minslack = nd - d; argk = k; }
            }
            k1 = k2 + 1;
        }
        if (!ok) nfail++;
        if (verbose >= 2 || !ok) printf("n=%lld M=%lld %s dbound(n+3)=%lld min_slack=%lld at k=%lld\n", n, M_glob, ok ? "PASS" : "FAIL", d3, minslack, argk);
        fflush(stdout);
    }
    printf("SUMMARY c=%lld/%lld n=[%lld,%lld] failures=%lld exactDPcalls=%lld\n", cn, cd, nlo, nhi, nfail, ndp);
    return 0;
}
