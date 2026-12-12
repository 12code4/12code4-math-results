/* Referee brute force: every antichain triple v1<v2<v3<=NMAX (not only primitive), exact integer arithmetic.
   Checks S1: R(V) <= Rhat(sigma(V)) and S2: N(V) - 1/lcm3 <= (9/31) D(V). Tracks max of R/Rhat and Q/(9/31).
   D = sum 1/v, N = sum_{pairs} 1/lcm, R = 2N/D, sigma = v3*D. All scaled by L = lcm(v1,v2,v3). */
#include <stdio.h>
#include <stdlib.h>
typedef long long ll; typedef __int128 I;
static ll g(ll a, ll b) { while (b) { ll t = a % b; a = b; b = t; } return a; }
static ll lc(ll a, ll b) { return a / g(a, b) * b; }
int main(int argc, char **argv) {
    int NMAX = atoi(argv[1]);
    ll cnt = 0, f1 = 0, f2 = 0, prim = 0;
    /* best ratio R/Rhat as fraction bn/bd; Q*31/9 as qn/qd */
    I bn = 0, bd = 1, qn = 0, qd = 1; int bv[3] = {0}, qv[3] = {0};
    ll cnteq1 = 0;
    for (ll v3 = 3; v3 <= NMAX; v3++) for (ll v2 = 2; v2 < v3; v2++) { if (v3 % v2 == 0) continue;
      for (ll v1 = 1; v1 < v2; v1++) { if (v2 % v1 == 0 || v3 % v1 == 0) continue;
        cnt++; if (g(g(v1, v2), v3) == 1) prim++;
        ll l12 = lc(v1, v2), l13 = lc(v1, v3), l23 = lc(v2, v3), L = lc(l12, v3);
        I DL = L / v1 + L / v2 + L / v3, NL = L / l12 + L / l13 + L / l23;
        /* sigma = v3*DL/L ; steps 29/8, 19/4, 31/6 */
        I num, den; /* Rhat */
        if ((I)8 * v3 * DL < (I)29 * L) { num = 11; den = 25; }
        else if ((I)4 * v3 * DL < (I)19 * L) { num = 16; den = 29; }
        else if ((I)6 * v3 * DL < (I)31 * L) { num = 12; den = 19; }
        else { num = 20; den = 31; }
        /* R/Rhat = 2NL*den/(DL*num) */
        I rn = 2 * NL * den, rd = DL * num;
        if (rn > rd) f1++;
        if (rn * bd > bn * rd) { bn = rn; bd = rd; bv[0] = v1; bv[1] = v2; bv[2] = v3; }
        if (rn == rd) cnteq1++;
        /* Q = (NL-1)/DL ; ratio to 9/31: 31(NL-1)/(9 DL) */
        I sn = 31 * (NL - 1), sd = 9 * DL;
        if (sn > sd) f2++;
        if (sn * qd > qn * sd) { qn = sn; qd = sd; qv[0] = v1; qv[1] = v2; qv[2] = v3; }
      } }
    I gg = g((ll)bn, (ll)bd), gq = g((ll)qn, (ll)qd);
    printf("NMAX %d antichain triples %lld (primitive %lld)  S1 fails %lld  S2 fails %lld\n", NMAX, cnt, prim, f1, f2);
    printf("max R/Rhat = %lld/%lld at (%d,%d,%d); triples with equality %lld\n", (ll)(bn / gg), (ll)(bd / gg), bv[0], bv[1], bv[2], cnteq1);
    printf("max Q/(9/31) = %lld/%lld at (%d,%d,%d)\n", (ll)(qn / gq), (ll)(qd / gq), qv[0], qv[1], qv[2]);
    return 0;
}
