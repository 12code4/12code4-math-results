/* refB: soundness check of Lemma FL/TY on random real Gamma_2 sets: H(real floors floor(M/q)) <= H(type, exact k_ij,
   sigma1 = 8 floors) <= H(type, root floors k = max cofactor).  Usage: realg2 NSETS SEED MLO MHI */
#include "zvdp.h"
static long Lw; static long PR[NP];
static long F_real(const unsigned char *q, void *ctx) { (void)ctx; long v = 1;
  for (int p = 0; p < NP; p++) for (int t = 0; t < q[p]; t++) { v *= PR[p]; if (v > Lw) return 0; } return Lw / v; }
static int K[4][4]; static long SIG1 = 8;
static long F_type(const unsigned char *q, void *ctx) { (void)ctx; int u = q[3] + q[4] + q[5] + q[6];
  long c = 1; for (int t = 0; t < q[0]; t++) c *= 2; for (int t = 0; t < q[1]; t++) c *= 3; for (int t = 0; t < q[2]; t++) c *= 5;
  if (u >= 3) return 0;
  if (u == 2) { int i = -1, j = -1; for (int b = 0; b < 4; b++) { if (q[3 + b] == 2) i = j = b; else if (q[3 + b] == 1) { if (i < 0) i = b; else j = b; } } return K[i][j] / c; }
  if (u == 1) return SIG1 / c; return 7 * SIG1 * SIG1 / c; }
static int isprime(long n) { if (n < 2) return 0; for (long d = 2; d * d <= n; d++) if (n % d == 0) return 0; return 1; }
static unsigned long long rs; static unsigned long rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (unsigned long)rs; }
static const int SMALL[7][3] = {{0,0,0},{0,0,0},{1,0,0},{0,1,0},{2,0,0},{0,0,1},{1,1,0}};
int main(int argc, char **argv) {
  int N = atoi(argv[1]); rs = 88172645463325252ULL ^ (unsigned long long)atol(argv[2]); long MLO = atol(argv[3]), MHI = atol(argv[4]);
  long done = 0, bad1 = 0, bad2 = 0, tries = 0; long hist[3][12]; memset(hist, 0, sizeof hist);
  PR[0] = 2; PR[1] = 3; PR[2] = 5;
  while (done < N && tries < 100000000L) {
    tries++;
    long Mt = MLO + (long)(rnd() % (unsigned long)(MHI - MLO + 1));
    double sg = sqrt((double)Mt / 7.0);
    int k = 2 + (int)(rnd() % 3); long pr[4]; int ok = 1;
    for (int i = 0; i < k; i++) { long lo = (long)sg + 1, hi = (long)(7 * sg); long p; int g = 0;
      do { p = lo + (long)(rnd() % (unsigned long)(hi - lo + 1)); g++; } while ((!isprime(p) || (i && (p == pr[0] || (i > 1 && p == pr[1]) || (i > 2 && p == pr[2])))) && g < 1000);
      if (g >= 1000) ok = 0; pr[i] = p; }
    if (!ok) continue;
    /* candidates s p_i p_j <= Mt */
    long cv[64]; int ci[64], cj[64], cs[64], nc = 0;
    for (int i = 0; i < k; i++) for (int j = i; j < k; j++) for (int s = 1; s <= 6; s++) { long v = s * pr[i] * pr[j]; if (v <= Mt) { cv[nc] = v; ci[nc] = i; cj[nc] = j; cs[nc] = s; nc++; } }
    if (nc < 7) continue;
    int pick[7]; for (int t = 0; t < 7; t++) { int x, dup; do { x = (int)(rnd() % nc); dup = 0; for (int u = 0; u < t; u++) if (pick[u] == x) dup = 1; } while (dup); pick[t] = x; }
    int deg[4] = {0}; long M = 0; for (int t = 0; t < 7; t++) { deg[ci[pick[t]]]++; if (cj[pick[t]] != ci[pick[t]]) deg[cj[pick[t]]]++; if (cv[pick[t]] > M) M = cv[pick[t]]; }
    for (int i = 0; i < k; i++) if (deg[i] < 3) ok = 0;
    if (!ok || M < 448) continue;
    double s2 = sqrt((double)M / 7.0); for (int i = 0; i < k; i++) if (!(pr[i] > s2 && pr[i] < 7 * s2)) ok = 0;
    if (!ok) continue;
    vec a[7]; memset(a, 0, sizeof a); memset(K, 0, sizeof K);
    for (int t = 0; t < 7; t++) { int x = pick[t]; a[t].e[0] = SMALL[cs[x]][0]; a[t].e[1] = SMALL[cs[x]][1]; a[t].e[2] = SMALL[cs[x]][2]; a[t].e[3 + ci[x]]++; a[t].e[3 + cj[x]]++; }
    for (int i = 0; i < 4; i++) PR[3 + i] = i < k ? pr[i] : 1000003;
    dpopt o = {1, 1, 1, 1, 1, 2};
    Lw = M; g_F = F_real; memo_clear(); int Hr = zvdp(7, a, o, NULL);
    for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) K[i][j] = (int)(M / (pr[i] * pr[j]));
    g_F = F_type; memo_clear(); int He = zvdp(7, a, o, NULL);
    memset(K, 0, sizeof K); for (int t = 0; t < 7; t++) { int x = pick[t]; if (cs[x] > K[ci[x]][cj[x]]) K[ci[x]][cj[x]] = K[cj[x]][ci[x]] = cs[x]; }
    memo_clear(); int Ht = zvdp(7, a, o, NULL);
    if (Hr > He) bad1++; if (He > Ht) bad2++;
    hist[0][Hr < 11 ? Hr : 11]++; hist[1][He < 11 ? He : 11]++; hist[2][Ht < 11 ? Ht : 11]++;
    done++;
  }
  printf("# realg2 sets %ld (M in [%ld,%ld], tries %ld): real>exacttype %ld, exacttype>root %ld\n", done, MLO, MHI, tries, bad1, bad2);
  const char *nm[3] = {"real", "exact-type s8", "root s8"};
  for (int v = 0; v < 3; v++) { printf("# H %-14s", nm[v]); for (int h = 0; h < 12; h++) if (hist[v][h]) printf(" %d:%ld", h, hist[v][h]); printf("\n"); }
  return 0;
}
