/* refB: exact max-over-windows h for all 7-sets A with max A = M (MLO..MHI), against the independent ZV DP with
   real floors floor(M/q).  Windows: by Entry 0 (f) every combination of per-prime offsets x mod p^{e_p} occurs; for
   each prime only the pointwise-minimal capped valuation patterns are needed (h is antitone in valuations), and
   these are the patterns min(v_p(x+1+i), J), x in [0, p^J), J = min(e_p, least j with p^j >= M) (at most one
   multiple of p^J in the window; its valuation can be made exactly J), then dominated patterns removed.
   Usage: realcheck MLO MHI [ctrl]   (ctrl=1: negative control, slack+1) */
#include "zvdp.h"

static long Lw;
static long F_real(const unsigned char *q, void *ctx) {
  const long *pr = ctx; long v = 1;
  for (int p = 0; p < NP; p++) for (int t = 0; t < q[p]; t++) { v *= pr[p]; if (v > Lw) return 0; }
  return Lw / v;
}
static int isprime(int n) { if (n < 2) return 0; for (int d = 2; d * d <= n; d++) if (n % d == 0) return 0; return 1; }

/* window state */
static int np_, L_; static int dem[NP]; static int val[32][NP];
static int chosen[32];
static int can(int *d, int k) {
  int any = 0, bestp = -1, bestlb = -1, lb = 0;
  for (int p = 0; p < np_; p++) if (d[p] > 0) {
    any = 1; int mx = 0;
    for (int t = 0; t < L_; t++) if (!chosen[t] && val[t][p] > mx) mx = val[t][p];
    if (mx == 0) return 0;
    int need = (d[p] + mx - 1) / mx; if (need > lb) lb = need;
    if (need > bestlb) { bestlb = need; bestp = p; }
  }
  if (!any) return 1;
  if (lb > k) return 0;
  int p = bestp;
  for (int t = 0; t < L_; t++) if (!chosen[t] && val[t][p] > 0) {
    chosen[t] = 1; for (int q = 0; q < np_; q++) d[q] -= val[t][q];
    int ok = can(d, k - 1);
    for (int q = 0; q < np_; q++) d[q] += val[t][q]; chosen[t] = 0;
    if (ok) return 1;
  }
  return 0;
}
static int cover_le(int k) { int d[NP]; memcpy(d, dem, sizeof d); memset(chosen, 0, sizeof chosen); return can(d, k); }

static unsigned char pat[NP][8192][32]; static int npat[NP];
static int vp(long t, int p) { int v = 0; while (t % p == 0) { t /= p; v++; } return v; }

int main(int argc, char **argv) {
  int MLO = atoi(argv[1]), MHI = atoi(argv[2]); if (MHI > 31) { fprintf(stderr, "M <= 31 only\n"); return 2; } g_ctrl = argc > 3 ? atoi(argv[3]) : 0;
  long nsets = 0, nwin = 0, viol[6] = {0}, tight[6] = {0}; long hist_ex[20] = {0};
  const char *vname[6] = {"ZV+base(all,T<=4)", "nobase(all,T<=4)", "nobase ZV-chain only", "nobase ZV+PV(T<=4)", "nobase ZK+W'(T<=4) [ZI]", "base ZK+W'(T<=3) [ZI]"};
  for (int M = MLO; M <= MHI; M++) {
    int cand[64], nc = 0; for (int x = 2; x < M; x++) cand[nc++] = x;
    int idx[6];
    /* all 6-subsets of [2, M-1] */
    for (int a0 = 0; a0 < nc; a0++) for (int a1 = a0 + 1; a1 < nc; a1++) for (int a2 = a1 + 1; a2 < nc; a2++)
    for (int a3 = a2 + 1; a3 < nc; a3++) for (int a4 = a3 + 1; a4 < nc; a4++) for (int a5 = a4 + 1; a5 < nc; a5++) {
      idx[0]=a0; idx[1]=a1; idx[2]=a2; idx[3]=a3; idx[4]=a4; idx[5]=a5;
      int A[7]; for (int t = 0; t < 6; t++) A[t] = cand[idx[t]]; A[6] = M;
      long pr[NP]; int npr = 0;
      for (int p = 2; p <= M; p++) if (isprime(p)) { int u = 0; for (int t = 0; t < 7; t++) if (A[t] % p == 0) u = 1; if (u) { if (npr >= NP) { fprintf(stderr, "too many primes\n"); return 2; } pr[npr++] = p; } }
      for (int t = npr; t < NP; t++) pr[t] = 1000003;
      vec a[7]; memset(a, 0, sizeof a);
      for (int t = 0; t < 7; t++) for (int p = 0; p < npr; p++) a[t].e[p] = (unsigned char)vp(A[t], (int)pr[p]);
      /* ZV DP variants */
      int Hv[6];
      Lw = M; g_F = F_real; g_ctx = pr;
      dpopt opts[6] = { {1,1,1,1,1,4}, {0,1,1,1,1,4}, {0,0,1,0,0,0}, {0,0,1,0,1,4}, {0,1,0,1,0,4}, {1,1,0,1,0,3} };
      for (int v = 0; v < 6; v++) { memo_clear(); Hv[v] = zvdp(7, a, opts[v], NULL); }
      /* exact max over windows */
      np_ = npr; L_ = M;
      for (int p = 0; p < npr; p++) { dem[p] = 0; for (int t = 0; t < 7; t++) dem[p] += a[t].e[p]; }
      for (int p = 0; p < npr; p++) {
        int J = 0; long pw = 1; while (pw < M) { pw *= pr[p]; J++; }
        if (J > dem[p]) { J = dem[p]; }
        long mod = 1; for (int t = 0; t < J; t++) mod *= pr[p];
        int n0 = 0; static unsigned char tmp[8192][32];
        for (long x = 0; x < mod; x++) { for (int i = 0; i < M; i++) { int v = vp(x + 1 + i, (int)pr[p]); tmp[n0][i] = (unsigned char)(v < J ? v : J); } n0++; }
        /* dedupe and remove dominated */
        int k = 0;
        for (int u = 0; u < n0; u++) {
          int dom = 0;
          for (int w = 0; w < n0 && !dom; w++) if (w != u) {
            int le = 1, eq = 1; for (int i = 0; i < M; i++) { if (tmp[w][i] > tmp[u][i]) { le = 0; break; } if (tmp[w][i] != tmp[u][i]) eq = 0; }
            if (le && (!eq || w < u)) dom = 1;   /* strictly smaller, or equal and earlier */
          }
          if (!dom) memcpy(pat[p][k++], tmp[u], 32);
        }
        npat[p] = k;
      }
      int ctr[NP] = {0}; int mx = 0;
      for (;;) {
        for (int i = 0; i < M; i++) for (int p = 0; p < npr; p++) val[i][p] = pat[p][ctr[p]][i];
        nwin++;
        if (!cover_le(mx)) { while (!cover_le(mx)) mx++; }
        int p = 0; while (p < npr && ++ctr[p] == npat[p]) { ctr[p] = 0; p++; }
        if (p == npr) break;
      }
      hist_ex[mx]++;
      nsets++;
      for (int v = 0; v < 6; v++) { if (Hv[v] < mx) { viol[v]++; if (viol[v] <= 5) { printf("VIOL v%d H=%d exact=%d A=", v, Hv[v], mx); for (int t = 0; t < 7; t++) printf("%d ", A[t]); printf("\n"); } } if (Hv[v] == mx) tight[v]++; }
    }
    fprintf(stderr, "M %d done, sets %ld windows %ld\n", M, nsets, nwin);
  }
  printf("# realcheck M=%d..%d ctrl=%d sets %ld windows %ld\n", MLO, MHI, g_ctrl, nsets, nwin);
  printf("# exact max h histogram:"); for (int h = 0; h < 20; h++) if (hist_ex[h]) printf(" %d:%ld", h, hist_ex[h]); printf("\n");
  for (int v = 0; v < 6; v++) printf("# variant %d %-28s violations(H < exact) %ld  tight(H = exact) %ld\n", v, vname[v], viol[v], tight[v]);
  return 0;
}
