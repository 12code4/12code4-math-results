/* Fresh referee (2026-12-04), Erdos #708, c = 0.6 band.  Own window-free, A-free Hall check at (n, M) for the violator
 * types in `mask`, written from the definitions (pilot090 note sections 1-3 read as mathematics; cert.c and ref.py
 * not used as code).  Exact integer arithmetic only.
 *
 * Definitions used.  r = 2n-2, tau = M/(2n).  G+ = {d : M/(2n-1) < d <= M, P+(d) <= r, Omega(d) >= 3,
 * floor(M/(d/P+(d))) <= r}  (contains GS(M; r): these are four of the conditions of is_gs).  For d in G+:
 * beta(d) = least divisor x of d with 2n x > M, c(d) = d/beta; hard pieces: beta, and c if 2n c > M.  A value p is
 * small if p < 2n, big otherwise (c < 2n always).  A violator is a set P of hard-piece instances of an n-set A in G+
 * with |N_I(P)| < |P| on some window I of M consecutive integers; V(P) = its small values.
 * Types (bits): 1 V empty; 2 V = {v}, v^2 > M; 4 V = {v}, v^2 <= M; 8 V = {v, w}, v | w; 16 antichain pair;
 * 32 |V| >= 3.  For each type in mask the program proves |N_I(V u R)| >= D(V u R) for every V of that type, every set
 * R of big values and every window, where D(Q) = min(n, T(Q)) + min(n, E2(Q)) bounds |P| for any A (top-n sum).
 *
 * Per (W, V) the test is:  (S) U_W >= n + min(n,E2(V)) + Etot;  else (C) for some theta in {0,1/4,..,1},
 * eta in {0,1/8,1/4,1/2,1}: min over R' in P of [sum (1+eta) l_i - theta mu_i - e_i  - sum_{i<j} o_ij]
 * + U_W - theta T_V - (1-theta) n - E2' - sum_{Q0}(theta mu_i + e_i) - eta (X* - 1) >= 0   (Bonferroni / Cauchy-Schwarz
 * split at X*; derivation re-done in the referee note).  The minimum is computed exactly by an s-t min cut
 * (own Edmonds-Karp on a capacity matrix).  For |V| >= 3: depth-first search over antichains W of small values with
 * V = U(W) (all present small multiples), U_W = sum_j max(0, floor(M/w_j) - sum_{i<j} ceil(M/lcm(w_i,w_j))), T(V) and
 * E2(V) kept by per-element counters; a subtree below W is skipped when U_W >= n + min(n, E2(V) + Fut) + Etot, where
 * Fut bounds the number of new two-piece elements in any descendant (an element (y <= z) can become fully covered only
 * if each piece is in V or has index >= start, and not both are in V).
 *
 * usage: fcheck file [allmask]   file lines "n M mask"; with allmask=1 every point is also checked with mask 63
 * output per point: n M mask G small big Etot | per type: checked nonS X | nodes | X | (allmask X per bit) | seconds  */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef long long ll;

static ll gcd_(ll a, ll b) { while (b) { ll t = a % b; a = b; b = t; } return a; }
static ll lcm_(ll a, ll b) { return a / gcd_(a, b) * b; }
static ll cdiv(ll a, ll b) { return (a + b - 1) / b; }

static int *primes, nprimes;
static void mkprimes(int N) {
    char *c = calloc(N + 1, 1); primes = malloc(sizeof(int) * (N + 1)); nprimes = 0;
    for (int i = 2; i <= N; i++) { if (c[i]) continue; primes[nprimes++] = i; for (ll j = (ll)i * i; j <= N; j += i) c[j] = 1; }
    free(c);
}
/* factor by trial division; returns number of distinct primes; fills p[], e[] */
static int factor(int d, int *p, int *e) {
    int k = 0;
    for (int i = 0; i < nprimes && (ll)primes[i] * primes[i] <= d; i++) {
        int q = primes[i]; if (d % q) continue;
        int c = 0; while (d % q == 0) { d /= q; c++; } p[k] = q; e[k] = c; k++;
    }
    if (d > 1) { p[k] = d; e[k] = 1; k++; }
    return k;
}

/* ---------------- per-point data ---------------- */
static int n, M;
static int nG;                  /* |G+| */
static int ns;                  /* number of small present values */
static int *sval;               /* sorted small values */
static int *idxof;              /* value -> index, -1 if absent (size 2n) */
static int *T1;                 /* per small index: #elements with that hard piece (element counted once) */
static int *sq;                 /* per small index: 1 if v^2 in G+ with pieces (v, v) */
static int nb; static int bv[4096]; static ll bmu[4096], be[4096]; static ll Etot;
/* elements with at least one small hard piece: pieces as small indices (second = -1 if none / big beta) */
static int nel; static int *ela, *elb;      /* ela: first small piece index, elb: second small piece index or -1 */
static int *occs, *occoff;                  /* for each small index: list of elements having it as a hard piece */
/* two-small-piece elements (edges) y <= z by index: partners */
static int *pcnt, *poff, *plist;            /* partners z (index >= y) of y, sorted */

static void build(void) {
    int r = 2 * n - 2, n2 = 2 * n;
    static int cap = 0;
    if (cap < n2) { cap = n2; idxof = realloc(idxof, sizeof(int) * n2); }
    for (int i = 0; i < n2; i++) idxof[i] = -1;
    /* pass 1: collect elements */
    int maxel = M + 1;
    int *A1 = malloc(sizeof(int) * maxel), *A2 = malloc(sizeof(int) * maxel), *Bb = malloc(sizeof(int) * maxel);
    int cntel = 0; nG = 0; nb = 0; Etot = 0;
    char *present = calloc(n2, 1);
    int p[32], e[32];
    for (int d = M / (r + 1) + 1; d <= M; d++) {
        if ((ll)(r + 1) * d <= M) continue;                       /* d > M/(2n-1)  <=>  (2n-1) d > M */
        int k = factor(d, p, e), om = 0, P = 0;
        for (int i = 0; i < k; i++) { om += e[i]; if (p[i] > P) P = p[i]; }
        if (P > r || om < 3) continue;
        if (M / (d / P) > r) continue;
        nG++;
        /* least divisor x with 2n x > M: enumerate all divisors */
        int best = d; int divs[2048]; int nd = 1; divs[0] = 1;
        for (int i = 0; i < k; i++) { int cur = nd; ll pw = 1; for (int j = 1; j <= e[i]; j++) { pw *= p[i]; for (int t = 0; t < cur; t++) divs[nd++] = divs[t] * (int)pw; } }
        for (int t = 0; t < nd; t++) if ((ll)n2 * divs[t] > M && divs[t] < best) best = divs[t];
        int beta = best, c = d / beta;
        int chard = (ll)n2 * c > M;
        if (beta < n2) present[beta] = 1;
        if (chard) { if (c >= n2) { fprintf(stderr, "c >= 2n ?!\n"); exit(3); } present[c] = 1; }
        A1[cntel] = beta; A2[cntel] = chard ? c : 0; Bb[cntel] = beta >= n2; cntel++;
    }
    ns = 0; sval = realloc(sval, sizeof(int) * n2);
    for (int v = 1; v < n2; v++) if (present[v]) { idxof[v] = ns; sval[ns++] = v; }
    T1 = realloc(T1, sizeof(int) * (ns + 1)); sq = realloc(sq, sizeof(int) * (ns + 1));
    memset(T1, 0, sizeof(int) * (ns + 1)); memset(sq, 0, sizeof(int) * (ns + 1));
    ela = realloc(ela, sizeof(int) * (cntel + 1)); elb = realloc(elb, sizeof(int) * (cntel + 1)); nel = 0;
    for (int t = 0; t < cntel; t++) {
        int beta = A1[t], c = A2[t];
        if (Bb[t]) {                                  /* big beta class */
            int h = -1; for (int i = 0; i < nb; i++) if (bv[i] == beta) { h = i; break; }
            if (h < 0) { if (nb >= 4096) { fprintf(stderr, "too many big\n"); exit(3); } h = nb++; bv[h] = beta; bmu[h] = 0; be[h] = 0; }
            bmu[h]++;
            if (c) { be[h]++; Etot++; ela[nel] = idxof[c]; elb[nel] = -1; nel++; T1[idxof[c]]++; }
        } else {
            int a = idxof[beta];
            if (c) {
                int b2 = idxof[c];
                if (b2 == a) { sq[a] = 1; T1[a]++; ela[nel] = a; elb[nel] = a; nel++; }
                else { T1[a]++; T1[b2]++; int lo = a < b2 ? a : b2, hi = a < b2 ? b2 : a; ela[nel] = lo; elb[nel] = hi; nel++; }
            } else { T1[a]++; ela[nel] = a; elb[nel] = -1; nel++; }
        }
    }
    /* sort big values (insertion) */
    for (int i = 1; i < nb; i++) { int v = bv[i]; ll m = bmu[i], x = be[i]; int j = i - 1;
        while (j >= 0 && bv[j] > v) { bv[j + 1] = bv[j]; bmu[j + 1] = bmu[j]; be[j + 1] = be[j]; j--; } bv[j + 1] = v; bmu[j + 1] = m; be[j + 1] = x; }
    /* occurrence lists */
    occoff = realloc(occoff, sizeof(int) * (ns + 2)); int *oc = calloc(ns + 1, sizeof(int));
    for (int t = 0; t < nel; t++) { oc[ela[t]]++; if (elb[t] >= 0 && elb[t] != ela[t]) oc[elb[t]]++; }
    occoff[0] = 0; for (int i = 0; i < ns; i++) occoff[i + 1] = occoff[i] + oc[i];
    occs = realloc(occs, sizeof(int) * (occoff[ns] + 1)); memset(oc, 0, sizeof(int) * (ns + 1));
    for (int t = 0; t < nel; t++) { int a = ela[t]; occs[occoff[a] + oc[a]++] = t; if (elb[t] >= 0 && elb[t] != a) { int b = elb[t]; occs[occoff[b] + oc[b]++] = t; } }
    /* partner lists (edges with both pieces small), smaller index y -> z */
    pcnt = realloc(pcnt, sizeof(int) * (ns + 1)); poff = realloc(poff, sizeof(int) * (ns + 2));
    memset(pcnt, 0, sizeof(int) * (ns + 1));
    for (int t = 0; t < nel; t++) if (elb[t] >= 0) pcnt[ela[t]]++;
    poff[0] = 0; for (int i = 0; i < ns; i++) poff[i + 1] = poff[i] + pcnt[i];
    plist = realloc(plist, sizeof(int) * (poff[ns] + 1)); memset(oc, 0, sizeof(int) * (ns + 1));
    for (int t = 0; t < nel; t++) if (elb[t] >= 0) plist[poff[ela[t]] + oc[ela[t]]++] = elb[t];
    for (int i = 0; i < ns; i++) { int *a = plist + poff[i], m = pcnt[i];
        for (int x = 1; x < m; x++) { int v = a[x], j = x - 1; while (j >= 0 && a[j] > v) { a[j + 1] = a[j]; j--; } a[j + 1] = v; } }
    free(oc); free(present); free(A1); free(A2); free(Bb);
}

/* ---------------- min over subsets: sum a_i x_i - sum_{i<j} o_ij x_i x_j  (o >= 0), exact via min cut ------------- */
#define MAXB 128
static ll capm[MAXB + 2][MAXB + 2];
static ll minquad(int m, const ll *a, ll o[][MAXB]) {
    /* node i in source side <=> x_i = 1.  -o x_i x_j = -o x_j + o x_j (1 - x_i): edge j->i cap o (cut iff x_j=1, x_i=0).
       linear coefficient a'_j = a_j - sum_{i<j} o_ij:  >= 0: edge j->t cap a'_j;  < 0: const a'_j + edge s->j cap -a'_j. */
    if (m == 0) return 0;
    int S = m, T = m + 1, N = m + 2;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) capm[i][j] = 0;
    ll cst = 0;
    for (int j = 0; j < m; j++) {
        ll aj = a[j];
        for (int i = 0; i < j; i++) { ll w = o[i][j]; if (w) { aj -= w; capm[j][i] += w; } }
        if (aj >= 0) capm[j][T] += aj; else { cst += aj; capm[S][j] += -aj; }
    }
    ll flow = 0; int prev[MAXB + 2], q[MAXB + 2];
    for (;;) {   /* Edmonds-Karp */
        for (int i = 0; i < N; i++) prev[i] = -1;
        int qh = 0, qt = 0; q[qt++] = S; prev[S] = S;
        while (qh < qt && prev[T] < 0) { int u = q[qh++]; for (int v = 0; v < N; v++) if (prev[v] < 0 && capm[u][v] > 0) { prev[v] = u; q[qt++] = v; } }
        if (prev[T] < 0) break;
        ll f = (ll)9e18; for (int v = T; v != S; v = prev[v]) { ll c = capm[prev[v]][v]; if (c < f) f = c; }
        for (int v = T; v != S; v = prev[v]) { capm[prev[v]][v] -= f; capm[v][prev[v]] += f; }
        flow += f;
    }
    return cst + flow;
}

/* ---------------- the per-(W, V) test ---------------- */
static ll oo[MAXB][MAXB];
static int lastth = 2, lastet = 0;
static long long nS, nC, nX;
static char test(int nW, const int *W, ll UW, ll TV, ll E2V) {
    ll E2p = E2V < n ? E2V : n;
    if (UW >= n + E2p + Etot) { nS++; return 'S'; }
    /* classes */
    static ll ell[4096]; static int Pid[MAXB]; int np = 0; ll mQ0 = 0, eQ0 = 0;
    for (int i = 0; i < nb; i++) {
        ll l = M / bv[i];
        for (int k = 0; k < nW; k++) l -= cdiv(M, lcm_(bv[i], W[k]));
        ell[i] = l;
        if (l >= 1) { if (np >= MAXB) { fprintf(stderr, "MAXB\n"); exit(3); } Pid[np++] = i; } else { mQ0 += bmu[i]; eQ0 += be[i]; }
    }
    ll OP = 0;
    for (int x = 0; x < np; x++) for (int y = 0; y < np; y++) if (x != y) OP += cdiv(M, lcm_(bv[Pid[x]], bv[Pid[y]]));
    for (int x = 0; x < np; x++) for (int y = x + 1; y < np; y++) oo[x][y] = 32 * cdiv(M, lcm_(bv[Pid[x]], bv[Pid[y]]));
    ll need = n + E2p + Etot - UW;                     /* > 0 here */
    /* least X >= 1 with X^2 >= need (X + OP): start near the positive root, then correct exactly */
    ll X = (ll)((need + __builtin_sqrt((double)need * need + 4.0 * need * OP)) / 2); if (X < 1) X = 1;
    while (X > 1 && (X - 1) * (X - 1) >= need * (X - 1 + OP)) X--;
    while (X * X < need * (X + OP)) X++;
    static const int TH[5] = {0, 1, 2, 3, 4};           /* theta = th/4 */
    static const int ET[5] = {0, 1, 2, 4, 8};           /* eta = et/8 */
    ll a[MAXB];
    for (int tr = -1; tr < 25; tr++) {
        int th, et;
        if (tr < 0) { th = lastth; et = lastet; } else { th = TH[tr / 5]; et = ET[tr % 5]; if (th == lastth && et == lastet) continue; }
        /* everything times 32: (1+eta) l = (8+et) l / 8 -> 4 (8+et) l;  theta mu -> 8 th mu */
        for (int x = 0; x < np; x++) { int i = Pid[x]; a[x] = 4LL * (8 + et) * ell[i] - 8LL * th * bmu[i] - 32LL * be[i]; }
        ll rest = 32 * UW - 8LL * th * TV - 8LL * (4 - th) * n - 32 * E2p - 8LL * th * mQ0 - 32 * eQ0 - 4LL * et * (X - 1);
        if (minquad(np, a, oo) + rest >= 0) { lastth = th; lastet = et; nC++; return 'C'; }
    }
    nX++; return 'X';
}

/* ---------------- CNT search ---------------- */
static int *cntr;          /* per element: number of its small hard-piece instances in V */
static int *inV, *Vlist, nV, Wl[4096], nWl; static ll curT, curE2;
static long long nodes, cntNonS, cntX_cnt;
static int rootM;
static void addval(int u) {   /* add small index u to V; update T, E2 by element counters */
    inV[u] = 1; Vlist[nV++] = u;
    for (int q = occoff[u]; q < occoff[u + 1]; q++) { int t = occs[q];
        int mult = (elb[t] == ela[t]) ? 2 : 1;        /* square: both instances have value u */
        int before = cntr[t]; cntr[t] += mult; int after = cntr[t];
        int full = (elb[t] >= 0) ? 2 : 1;            /* number of small instances of element t */
        if (before == 0) curT++;
        if (full == 2 && after == 2 && before < 2) curE2++;
    }
}
static void remval(int u) {
    inV[u] = 0;
    for (int q = occoff[u]; q < occoff[u + 1]; q++) { int t = occs[q];
        int mult = (elb[t] == ela[t]) ? 2 : 1; int full = (elb[t] >= 0) ? 2 : 1;
        int before = cntr[t]; cntr[t] -= mult; int after = cntr[t];
        if (after == 0) curT--;
        if (full == 2 && before == 2 && after < 2) curE2--;
    }
}
static ll *sufp;
static void dfs(ll LB, int start) {
    nodes++;
    if (nWl > 0 && nV >= 3) {
        int Wv[4096]; for (int k = 0; k < nWl; k++) Wv[k] = sval[Wl[k]];
        char r = test(nWl, Wv, LB, curT, curE2);
        if (r != 'S') cntNonS++;
        if (r == 'X') { cntX_cnt++; if (cntX_cnt <= 3) { fprintf(stderr, "X CNT n=%d M=%d W:", n, M); for (int k = 0; k < nWl; k++) fprintf(stderr, " %d", Wv[k]); fprintf(stderr, " |V|=%d\n", nV); } }
    }
    /* future bound: partner part over V plus suffix of partner counts */
    ll f = sufp[start];
    for (int k = 0; k < nV; k++) { int y = Vlist[k]; int *a = plist + poff[y], m = pcnt[y];
        int lo = 0, hi = m; while (lo < hi) { int mid = (lo + hi) / 2; if (a[mid] >= start) hi = mid; else lo = mid + 1; }
        f += m - lo; }
    ll capE = curE2 + f; if (capE > n) capE = n;
    if (LB >= n + capE + Etot) return;
    for (int j = start; j < ns; j++) {
        int x = sval[j]; int ok = 1;
        for (int k = 0; k < nWl; k++) if (x % sval[Wl[k]] == 0) { ok = 0; break; }
        if (!ok) continue;
        ll inc = M / x; for (int k = 0; k < nWl; k++) inc -= cdiv(M, lcm_(x, sval[Wl[k]]));
        if (inc < 0) inc = 0;
        int mark = nV;
        for (int y = x; y < 2 * n; y += x) { int u = idxof[y]; if (u < 0 || inV[u]) continue; addval(u); }
        Wl[nWl++] = j;
        dfs(LB + inc, j + 1);
        nWl--;
        while (nV > mark) { int u = Vlist[--nV]; remval(u); }
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: fcheck file [allmask]\n"); return 1; }
    int allmask = argc > 2 ? atoi(argv[2]) : 0;
    FILE *f = fopen(argv[1], "r"); if (!f) { perror("file"); return 1; }
    mkprimes(2000);
    int nn, MM, mask;
    while (fscanf(f, "%d %d %d", &nn, &MM, &mask) == 3) {
        n = nn; M = MM;
        if ((ll)2000 * 2000 < M) { fprintf(stderr, "M too large\n"); return 1; }
        struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
        build();
        if (nb > MAXB) { fprintf(stderr, "nb > MAXB\n"); return 1; }
        int runs = allmask ? 2 : 1; long long res[2][6][3]; long long nodesr[2] = {0, 0};
        for (int run = 0; run < runs; run++) {
            int mk = run == 0 ? mask : 63;
            memset(res[run], 0, sizeof res[run]);
            /* bit 1 */
            if (mk & 1) { nS = nC = nX = 0; test(0, NULL, 0, 0, 0); res[run][0][0] = 1; res[run][0][1] = nC + nX; res[run][0][2] = nX; }
            /* bits 2, 4 */
            for (int i = 0; i < ns; i++) { int v = sval[i]; int b = ((ll)v * v > M) ? 1 : 2;
                if (!(mk & (1 << b))) continue;
                nS = nC = nX = 0; int W[1] = {v}; char r = test(1, W, M / v, T1[i], sq[i]);
                res[run][b][0]++; if (r != 'S') res[run][b][1]++; if (r == 'X') { res[run][b][2]++; fprintf(stderr, "X type%d n=%d M=%d v=%d\n", 1 << b, n, M, v); } }
            /* bit 8 and 16: pairs v < w */
            if (mk & 24) for (int i = 0; i < ns; i++) for (int j = i + 1; j < ns; j++) {
                int v = sval[i], w = sval[j]; int chain = (w % v == 0); int b = chain ? 3 : 4;
                if (!(mk & (1 << b))) continue;
                /* T, E2 of V = {v, w} from element counters */
                ll TV = 0, E2 = 0;
                for (int q = occoff[i]; q < occoff[i + 1]; q++) { int t = occs[q]; TV++; int other = (elb[t] < 0) ? -2 : (ela[t] == i ? elb[t] : ela[t]);
                    if (other == i || other == j) E2++; }
                for (int q = occoff[j]; q < occoff[j + 1]; q++) { int t = occs[q]; int other = (elb[t] < 0) ? -2 : (ela[t] == j ? elb[t] : ela[t]);
                    if (other == i) continue;           /* already counted (and in E2) */
                    TV++; if (other == j) E2++; }
                ll U; int W[2]; int nW;
                if (chain) { U = M / v; W[0] = v; nW = 1; }
                else { ll add = M / w - cdiv(M, lcm_(v, w)); if (add < 0) add = 0; U = M / v + add; W[0] = v; W[1] = w; nW = 2; }
                nS = nC = nX = 0; char r = test(nW, W, U, TV, E2);
                res[run][b][0]++; if (r != 'S') res[run][b][1]++; if (r == 'X') { res[run][b][2]++; fprintf(stderr, "X type%d n=%d M=%d v=%d w=%d\n", 1 << b, n, M, v, w); }
            }
            /* bit 32 */
            if (mk & 32) {
                static int capc = 0;
                if (capc < nel + 1) { capc = nel + 64; cntr = realloc(cntr, sizeof(int) * capc); }
                memset(cntr, 0, sizeof(int) * (nel + 1));
                inV = realloc(inV, sizeof(int) * (ns + 1)); Vlist = realloc(Vlist, sizeof(int) * (ns + 1));
                memset(inV, 0, sizeof(int) * (ns + 1)); nV = 0; nWl = 0; curT = curE2 = 0;
                sufp = realloc(sufp, sizeof(ll) * (ns + 2)); sufp[ns] = 0; for (int i = ns - 1; i >= 0; i--) sufp[i] = sufp[i + 1] + pcnt[i];
                nodes = cntNonS = cntX_cnt = 0; nS = nC = nX = 0;
                dfs(0, 0);
                res[run][5][0] = nodes; res[run][5][1] = cntNonS; res[run][5][2] = cntX_cnt; nodesr[run] = nodes;
            }
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double sec = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        long long X = 0; for (int b = 0; b < 6; b++) X += res[0][b][2];
        printf("%d\t%d\t%d\tG=%d small=%d big=%d Etot=%lld\t", n, M, mask, nG, ns, nb, Etot);
        for (int b = 0; b < 6; b++) printf("%lld/%lld/%lld%c", res[0][b][0], res[0][b][1], res[0][b][2], b < 5 ? ' ' : '\t');
        printf("X=%lld", X);
        if (allmask) { printf("\tall:"); for (int b = 0; b < 6; b++) printf("%c%lld", b ? ',' : ' ', res[1][b][2]); }
        printf("\t%.3f\n", sec); fflush(stdout);
    }
    return 0;
}
