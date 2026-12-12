/* Referee's own Prop LOC checker (written from note §2-§3 only). Exact integer arithmetic (__int128).
   usage: loc < lines "n M"   -> prints "n M pass minslack worst_k N1 N2 method"
   For every k in [n+2, 2n] with (k-1)(k+2) > 2M: a = floor(2M/(k+2)); N1 = capacity sum over (a, k-1],
   N2 over (a, ceil((k+2)/2)-1], level kk = k-1; need 1 + N1 + N2(N2+1)/2 <= k-n-1. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll; typedef __int128 L;
static ll M; static ll kk;
static ll cap(ll x, ll X) { /* bin (x, X], x < X */
    ll w = X - x; if (w <= 0) return 0;
    ll t = (M + X - 1) / X - 1; if (t < 1) return w;
    for (ll K = 2; K <= w; K++) {
        ll q = K * K / 4;
        L lhs = (L)K * K * t * t * (x + 1);
        L rhs = (L)kk * (((L)K * t + (L)K * (K - 1)) * (x + 1) + (L)2 * t * q * (X - x - 1));
        if (lhs >= rhs) return K - 1;
        L bl = ((L)2 * K * t - (L)K * (K - 1)) * (x + 1) - (L)2 * t * q * (X - x - 1);
        if (bl >= (L)2 * kk * (x + 1)) return K - 1;
    }
    return w;
}
static ll geo(ll a, ll b, double r) { ll s = 0, X = b; while (X > a) { ll x = (ll)floor(X / r); if (x >= X) x = X - 1; if (x < a) x = a; s += cap(x, X); X = x; } return s; }
static ll P[4000]; static ll best[4000];
static ll dp(ll a, ll b, double r) { /* DP over breakpoints: a, b and a geometric grid of ratio r */
    int np = 0; P[np++] = a; double y = a > 0 ? a : 1; 
    while (1) { y *= r; ll z = (ll)ceil(y); if (z >= b) break; if (z > P[np - 1]) P[np++] = z; }
    P[np++] = b;
    best[0] = 0;
    for (int i = 1; i < np; i++) { best[i] = 1LL << 60; for (int j = 0; j < i; j++) { ll v = best[j] + cap(P[j], P[i]); if (v < best[i]) best[i] = v; } }
    return best[np - 1];
}
static const double R[] = {1.003, 1.006, 1.01, 1.015, 1.02, 1.03, 1.05, 1.08, 1.12, 1.2, 1.35, 1.6};
static ll Nhat(ll a, ll b, int *meth) {
    if (b <= a) return 0;
    ll bst = b - a; *meth = 0;
    for (int i = 0; i < 12; i++) { ll v = geo(a, b, R[i]); if (v < bst) bst = v; }
    return bst;
}
static ll Nhat_dp(ll a, ll b) { if (b <= a) return 0; ll bst = b - a; double rr[] = {1.002, 1.005, 1.01}; for (int i = 0; i < 3; i++) { ll v = dp(a, b, rr[i]); if (v < bst) bst = v; } return bst; }
int main(void) {
    ll n;
    while (scanf("%lld %lld", &n, &M) == 2) {
        ll minslack = 1LL << 60, wk = -1, wN1 = 0, wN2 = 0; int pass = 1, usedp = 0;
        for (ll k = n + 2; k <= 2 * n; k++) {
            if ((L)(k - 1) * (k + 2) <= (L)2 * M) continue;
            kk = k - 1; ll a = 2 * M / (k + 2), b1 = k - 1, b2 = (k + 3) / 2 - 1; int m;
            ll N1 = Nhat(a, b1, &m), N2 = Nhat(a, b2, &m);
            ll D = 1 + N1 + N2 * (N2 + 1) / 2, slack = (k - n - 1) - D;
            if (slack < 0) { usedp = 1; N1 = Nhat_dp(a, b1) < N1 ? Nhat_dp(a, b1) : N1; N2 = Nhat_dp(a, b2) < N2 ? Nhat_dp(a, b2) : N2; D = 1 + N1 + N2 * (N2 + 1) / 2; slack = (k - n - 1) - D; }
            if (slack < minslack) { minslack = slack; wk = k; wN1 = N1; wN2 = N2; }
            if (slack < 0) pass = 0;
        }
        printf("%lld %lld %d %lld %lld %lld %lld %d\n", n, M, pass, minslack, wk, wN1, wN2, usedp); fflush(stdout);
    }
}
